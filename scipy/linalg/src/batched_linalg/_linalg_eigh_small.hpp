/*
 * Small-matrix (1x1, 2x2, 3x3, 4x4) fast paths for standard symmetric/Hermitian
 * eigenproblems (`linalg.eigh` / `linalg.eigvalsh`, default driver).
 *
 * Uses exact 2x2 Jacobi rotation and register-resident cyclic Jacobi for 3x3
 * and 4x4 (with runtime-dispatched AVX2+FMA SoA micro-batching for 3x3 and 4x4
 * real symmetric matrices on x86-64, matching the dispatch idiom in
 * `_linalg_bandwidth.h`). Any non-finite or non-converged slice falls back to
 * LAPACK `syevr`/`heevr`.
 */
#ifndef SCIPY_LINALG_EIGH_SMALL_HPP
#define SCIPY_LINALG_EIGH_SMALL_HPP

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <type_traits>
#include <vector>

#include "_common_array_utils.hpp"

#if !defined(SCIPY_DISABLE_SIMD) && defined(__x86_64__) \
    && (defined(__GNUC__) || defined(__clang__)) && !defined(_MSC_VER)
#include <immintrin.h>
#define SCIPY_EIGH_AVX2_DISPATCH 1
#endif

namespace sp_linalg {
namespace small_eigh {

template <typename R>
inline constexpr R safe_min() {
    if constexpr (std::is_same_v<R, float>) {
        return 1e-14f;
    } else {
        return 1e-100;
    }
}

template <typename R>
inline constexpr R safe_max() {
    if constexpr (std::is_same_v<R, float>) {
        return 1e14f;
    } else {
        return 1e100;
    }
}

template <typename T>
inline bool is_entry_finite(const T& x) {
    if constexpr (is_complex_v<T>) {
        return std::isfinite(x.real()) && std::isfinite(x.imag());
    } else {
        return std::isfinite(x);
    }
}

template <typename R>
inline void scale_two_step(R& x, R sc1, R sc2) {
    x = (x * sc1) * sc2;
}

template <typename R>
inline void scale_two_step(std::complex<R>& x, R sc1, R sc2) {
    x = std::complex<R>((x.real() * sc1) * sc2, (x.imag() * sc1) * sc2);
}

template <typename R>
inline void compute_two_step_scale(R max_abs, R& sc1, R& sc2, R& inv1, R& inv2) {
    int exp_scale = 0;
    std::frexp(max_abs, &exp_scale);
    int e1 = -exp_scale / 2;
    int e2 = -exp_scale - e1;
    sc1 = std::ldexp(R(1), e1);
    sc2 = std::ldexp(R(1), e2);
    inv1 = std::ldexp(R(1), -e1);
    inv2 = std::ldexp(R(1), -e2);
}

// Write sorted n eigenvalues (and optional n x n eigenvectors in V[row][col])
// respecting range ('A', 'I', 'V') and output layout (F-order for overwrite_a,
// C-order with row stride m otherwise).
template <typename T, int N, bool NEED_VECS>
inline void write_solution(const real_of_t<T> w_sorted[N], const T V_sorted[N][N],
                           char range, real_of_t<T> r_vl, real_of_t<T> r_vu,
                           npy_intp il, npy_intp iu, npy_intp m, bool overwrite_a,
                           real_of_t<T>* w_out, T* Z_out, npy_intp* m_found) {
    if (range == 'A') {
        for (int c = 0; c < N; ++c) {
            w_out[c] = w_sorted[c];
        }
        if constexpr (NEED_VECS) {
            if (overwrite_a) {
                for (int c = 0; c < N; ++c) {
                    for (int r = 0; r < N; ++r) {
                        Z_out[c * N + r] = V_sorted[r][c];
                    }
                }
            } else {
                for (int r = 0; r < N; ++r) {
                    for (int c = 0; c < N; ++c) {
                        Z_out[r * N + c] = V_sorted[r][c];
                    }
                }
            }
        }
        *m_found = N;
    } else if (range == 'I') {
        const npy_intp c_lo = (std::max)(npy_intp(0), il);
        const npy_intp c_hi = (std::min)(npy_intp(N - 1), iu);
        npy_intp out_c = 0;
        for (npy_intp c = c_lo; c <= c_hi; ++c, ++out_c) {
            w_out[out_c] = w_sorted[c];
            if constexpr (NEED_VECS) {
                if (overwrite_a) {
                    for (int r = 0; r < N; ++r) {
                        Z_out[out_c * N + r] = V_sorted[r][c];
                    }
                } else {
                    for (int r = 0; r < N; ++r) {
                        Z_out[r * m + out_c] = V_sorted[r][c];
                    }
                }
            }
        }
        *m_found = m;
    } else {
        // range == 'V': half-open interval (r_vl, r_vu], single 2-D matrix
        npy_intp cnt = 0;
        for (int c = 0; c < N; ++c) {
            if (w_sorted[c] > r_vl && w_sorted[c] <= r_vu) {
                w_out[cnt] = w_sorted[c];
                if constexpr (NEED_VECS) {
                    if (overwrite_a) {
                        for (int r = 0; r < N; ++r) {
                            Z_out[cnt * N + r] = V_sorted[r][c];
                        }
                    } else {
                        for (int r = 0; r < N; ++r) {
                            Z_out[r * m + cnt] = V_sorted[r][c];
                        }
                    }
                }
                ++cnt;
            }
        }
        *m_found = cnt;
    }
}

// ============================================================================
// 1x1 solver (all 4 dtypes)
// ============================================================================
template <typename T, bool NEED_VECS>
inline bool solve_1x1(const T* A_ptr, char range, real_of_t<T> r_vl, real_of_t<T> r_vu,
                      npy_intp il, npy_intp iu, npy_intp m, bool overwrite_a,
                      real_of_t<T>* w_out, T* Z_out, npy_intp* m_found) {
    using R = real_of_t<T>;
    R a = std::real(*A_ptr);
    if (!std::isfinite(a)) {
        return false;
    }
    R w[1] = {a};
    T V[1][1] = {{T(1)}};
    write_solution<T, 1, NEED_VECS>(w, V, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
    return true;
}

// ============================================================================
// Exact 2x2 real symmetric / complex Hermitian solver
// ============================================================================
template <typename T, bool NEED_VECS>
inline bool solve_2x2(const T* A_ptr, npy_intp s_row, npy_intp s_col, bool lower,
                      char range, real_of_t<T> r_vl, real_of_t<T> r_vu,
                      npy_intp il, npy_intp iu, npy_intp m, bool overwrite_a,
                      real_of_t<T>* w_out, T* Z_out, npy_intp* m_found) {
    using R = real_of_t<T>;
    const char* base = reinterpret_cast<const char*>(A_ptr);
    auto getA = [&](npy_intp r, npy_intp c) -> T {
        return *reinterpret_cast<const T*>(base + r * s_row + c * s_col);
    };

    R a = std::real(getA(0, 0));
    R c = std::real(getA(1, 1));
    T b_raw = lower ? getA(1, 0) : getA(0, 1);
    if constexpr (is_complex_v<T>) {
        if (lower) {
            b_raw = std::conj(b_raw);
        }
    }
    if (!std::isfinite(a) || !std::isfinite(c) || !is_entry_finite(b_raw)) {
        return false;
    }

    R br, bi = R(0);
    if constexpr (is_complex_v<T>) {
        br = b_raw.real();
        bi = b_raw.imag();
    } else {
        br = b_raw;
    }

    R max_abs = std::max({std::abs(a), std::abs(c), std::abs(br), std::abs(bi)});
    if (max_abs == R(0)) {
        R w[2] = {R(0), R(0)};
        T V[2][2] = {{T(1), T(0)}, {T(0), T(1)}};
        write_solution<T, 2, NEED_VECS>(w, V, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
        return true;
    }

    R sc1 = R(1), sc2 = R(1), inv1 = R(1), inv2 = R(1);
    const bool scaled = (max_abs < safe_min<R>() || max_abs > safe_max<R>());
    if (scaled) {
        compute_two_step_scale(max_abs, sc1, sc2, inv1, inv2);
        scale_two_step(a, sc1, sc2);
        scale_two_step(c, sc1, sc2);
        scale_two_step(br, sc1, sc2);
        if constexpr (is_complex_v<T>) {
            scale_two_step(bi, sc1, sc2);
        }
    }

    R d0, d1;
    T v00 = T(1), v10 = T(0), v01 = T(0), v11 = T(1);

    if constexpr (!is_complex_v<T>) {
        if (br == R(0)) {
            d0 = a;
            d1 = c;
        } else {
            R h = R(0.5) * (c - a);
            R s = std::sqrt(h * h + br * br);
            R t = (h >= R(0)) ? (br / (h + s)) : (br / (h - s));
            d0 = a - t * br;
            d1 = c + t * br;
            if constexpr (NEED_VECS) {
                R cs = R(1) / std::sqrt(R(1) + t * t);
                R sn = t * cs;
                v00 = cs;
                v10 = -sn;
                v01 = sn;
                v11 = cs;
            }
        }
    } else {
        R r = std::sqrt(br * br + bi * bi);
        if (r == R(0)) {
            d0 = a;
            d1 = c;
        } else {
            R h = R(0.5) * (c - a);
            R s = std::sqrt(h * h + r * r);
            R t = (h >= R(0)) ? (r / (h + s)) : (r / (h - s));
            d0 = a - t * r;
            d1 = c + t * r;
            if constexpr (NEED_VECS) {
                R cs = R(1) / std::sqrt(R(1) + t * t);
                R sn = t * cs;
                T u(br / r, bi / r);
                v00 = cs * u;
                v10 = T(-sn, R(0));
                v01 = sn * u;
                v11 = T(cs, R(0));
            }
        }
    }

    if (scaled) {
        scale_two_step(d0, inv1, inv2);
        scale_two_step(d1, inv1, inv2);
    }

    R w_sorted[2];
    T V_sorted[2][2];
    if (d0 <= d1) {
        w_sorted[0] = d0;
        w_sorted[1] = d1;
        if constexpr (NEED_VECS) {
            V_sorted[0][0] = v00; V_sorted[0][1] = v01;
            V_sorted[1][0] = v10; V_sorted[1][1] = v11;
        }
    } else {
        w_sorted[0] = d1;
        w_sorted[1] = d0;
        if constexpr (NEED_VECS) {
            V_sorted[0][0] = v01; V_sorted[0][1] = v00;
            V_sorted[1][0] = v11; V_sorted[1][1] = v10;
        }
    }
    write_solution<T, 2, NEED_VECS>(w_sorted, V_sorted, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
    return true;
}

// ============================================================================
// 3x3 Real Symmetric Cyclic Jacobi (scalar + AVX2+FMA 4/8-wide SoA)
// ============================================================================
template <typename R, bool NEED_VECS>
inline bool finish_3x3_real(R a00, R a11, R a22, R a01, R a02, R a12,
                            R v00, R v10, R v20, R v01, R v11, R v21, R v02, R v12, R v22,
                            R max_abs, bool scaled, R inv1, R inv2,
                            char range, R r_vl, R r_vu, npy_intp il, npy_intp iu, npy_intp m,
                            bool overwrite_a, R* w_out, R* Z_out, npy_intp* m_found) {
    const R eps = std::numeric_limits<R>::epsilon();
    const R eps2 = eps * eps;
    const R tol = eps * max_abs;

    auto rot = [&](R& app, R& aqq, R& apq, R& apr, R& aqr,
                   R& w0p, R& w1p, R& w2p, R& w0q, R& w1q, R& w2q) {
        if (apq == R(0)) {
            return;
        }
        R h = R(0.5) * (aqq - app);
        R s = std::sqrt(h * h + apq * apq);
        R t = (h >= R(0)) ? (apq / (h + s)) : (apq / (h - s));
        R c = R(1) / std::sqrt(R(1) + t * t);
        R sn = t * c;
        app -= t * apq;
        aqq += t * apq;
        apq = R(0);
        R g = apr, hr = aqr;
        apr = c * g - sn * hr;
        aqr = sn * g + c * hr;
        if constexpr (NEED_VECS) {
            R t0 = w0p, t1 = w1p, t2 = w2p;
            w0p = c * t0 - sn * w0q; w0q = sn * t0 + c * w0q;
            w1p = c * t1 - sn * w1q; w1q = sn * t1 + c * w1q;
            w2p = c * t2 - sn * w2q; w2q = sn * t2 + c * w2q;
        }
    };

    bool converged = false;
    for (int sweep = 0; sweep < 50; ++sweep) {
        R off = std::max({std::abs(a01), std::abs(a02), std::abs(a12)});
        if (off <= tol) {
            if (off == R(0) ||
                (a01 * a01 <= eps2 * std::abs(a00 * a11) &&
                 a02 * a02 <= eps2 * std::abs(a00 * a22) &&
                 a12 * a12 <= eps2 * std::abs(a11 * a22))) {
                converged = true;
                break;
            }
        }
        rot(a00, a11, a01, a02, a12, v00, v10, v20, v01, v11, v21);
        rot(a00, a22, a02, a01, a12, v00, v10, v20, v02, v12, v22);
        rot(a11, a22, a12, a01, a02, v01, v11, v21, v02, v12, v22);
    }
    if (!converged) {
        return false;
    }

    if (scaled) {
        scale_two_step(a00, inv1, inv2);
        scale_two_step(a11, inv1, inv2);
        scale_two_step(a22, inv1, inv2);
    }

    R w[3] = {a00, a11, a22};
    int perm[3] = {0, 1, 2};
    if (w[perm[0]] > w[perm[1]]) std::swap(perm[0], perm[1]);
    if (w[perm[1]] > w[perm[2]]) std::swap(perm[1], perm[2]);
    if (w[perm[0]] > w[perm[1]]) std::swap(perm[0], perm[1]);

    R w_sorted[3] = {w[perm[0]], w[perm[1]], w[perm[2]]};
    R V_sorted[3][3];
    if constexpr (NEED_VECS) {
        R V[3][3] = {{v00, v01, v02}, {v10, v11, v12}, {v20, v21, v22}};
        for (int r = 0; r < 3; ++r) {
            V_sorted[r][0] = V[r][perm[0]];
            V_sorted[r][1] = V[r][perm[1]];
            V_sorted[r][2] = V[r][perm[2]];
        }
    }
    write_solution<R, 3, NEED_VECS>(w_sorted, V_sorted, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
    return true;
}

template <typename R, bool NEED_VECS>
inline bool solve_3x3_real_scalar(const R* A_ptr, npy_intp s_row, npy_intp s_col, bool lower,
                                  char range, R r_vl, R r_vu, npy_intp il, npy_intp iu, npy_intp m,
                                  bool overwrite_a, R* w_out, R* Z_out, npy_intp* m_found) {
    const char* base = reinterpret_cast<const char*>(A_ptr);
    auto getA = [&](npy_intp r, npy_intp c) -> R {
        return *reinterpret_cast<const R*>(base + r * s_row + c * s_col);
    };

    R a00 = getA(0, 0), a11 = getA(1, 1), a22 = getA(2, 2);
    R a01 = lower ? getA(1, 0) : getA(0, 1);
    R a02 = lower ? getA(2, 0) : getA(0, 2);
    R a12 = lower ? getA(2, 1) : getA(1, 2);

    if (!std::isfinite(a00) || !std::isfinite(a11) || !std::isfinite(a22) ||
        !std::isfinite(a01) || !std::isfinite(a02) || !std::isfinite(a12)) {
        return false;
    }

    R max_abs = std::max({std::abs(a00), std::abs(a11), std::abs(a22),
                          std::abs(a01), std::abs(a02), std::abs(a12)});
    if (max_abs == R(0)) {
        R w[3] = {R(0), R(0), R(0)};
        R V[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        write_solution<R, 3, NEED_VECS>(w, V, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
        return true;
    }

    R sc1 = R(1), sc2 = R(1), inv1 = R(1), inv2 = R(1);
    const bool scaled = (max_abs < safe_min<R>() || max_abs > safe_max<R>());
    if (scaled) {
        compute_two_step_scale(max_abs, sc1, sc2, inv1, inv2);
        scale_two_step(a00, sc1, sc2); scale_two_step(a11, sc1, sc2); scale_two_step(a22, sc1, sc2);
        scale_two_step(a01, sc1, sc2); scale_two_step(a02, sc1, sc2); scale_two_step(a12, sc1, sc2);
        scale_two_step(max_abs, sc1, sc2);
    }

    return finish_3x3_real<R, NEED_VECS>(
        a00, a11, a22, a01, a02, a12,
        R(1), R(0), R(0), R(0), R(1), R(0), R(0), R(0), R(1),
        max_abs, scaled, inv1, inv2, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
}


// ============================================================================
// 3x3 Complex Hermitian Cyclic Jacobi
// ============================================================================
template <typename R, bool NEED_VECS>
inline bool solve_3x3_complex(const std::complex<R>* A_ptr, npy_intp s_row, npy_intp s_col, bool lower,
                              char range, R r_vl, R r_vu, npy_intp il, npy_intp iu, npy_intp m,
                              bool overwrite_a, R* w_out, std::complex<R>* Z_out, npy_intp* m_found) {
    using C = std::complex<R>;
    const char* base = reinterpret_cast<const char*>(A_ptr);
    auto getA = [&](npy_intp r, npy_intp c) -> C {
        return *reinterpret_cast<const C*>(base + r * s_row + c * s_col);
    };

    R a00 = getA(0, 0).real();
    R a11 = getA(1, 1).real();
    R a22 = getA(2, 2).real();
    C a01 = lower ? std::conj(getA(1, 0)) : getA(0, 1);
    C a02 = lower ? std::conj(getA(2, 0)) : getA(0, 2);
    C a12 = lower ? std::conj(getA(2, 1)) : getA(1, 2);

    if (!std::isfinite(a00) || !std::isfinite(a11) || !std::isfinite(a22) ||
        !is_entry_finite(a01) || !is_entry_finite(a02) || !is_entry_finite(a12)) {
        return false;
    }

    R max_abs = std::max({std::abs(a00), std::abs(a11), std::abs(a22),
                          std::abs(a01.real()), std::abs(a01.imag()),
                          std::abs(a02.real()), std::abs(a02.imag()),
                          std::abs(a12.real()), std::abs(a12.imag())});
    if (max_abs == R(0)) {
        R w[3] = {R(0), R(0), R(0)};
        C V[3][3] = {{C(1), C(0), C(0)}, {C(0), C(1), C(0)}, {C(0), C(0), C(1)}};
        write_solution<C, 3, NEED_VECS>(w, V, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
        return true;
    }

    R sc1 = R(1), sc2 = R(1), inv1 = R(1), inv2 = R(1);
    const bool scaled = (max_abs < safe_min<R>() || max_abs > safe_max<R>());
    if (scaled) {
        compute_two_step_scale(max_abs, sc1, sc2, inv1, inv2);
        scale_two_step(a00, sc1, sc2); scale_two_step(a11, sc1, sc2); scale_two_step(a22, sc1, sc2);
        scale_two_step(a01, sc1, sc2); scale_two_step(a02, sc1, sc2); scale_two_step(a12, sc1, sc2);
        scale_two_step(max_abs, sc1, sc2);
    }

    C V[3][3] = {{C(1), C(0), C(0)}, {C(0), C(1), C(0)}, {C(0), C(0), C(1)}};
    const R eps = std::numeric_limits<R>::epsilon();
    const R eps2 = eps * eps;
    const R tol2 = (eps * max_abs) * (eps * max_abs);

    auto rot_pair = [&](R& app, R& aqq, C& apq, int p, int q, auto update_spec) {
        R r2 = apq.real() * apq.real() + apq.imag() * apq.imag();
        if (r2 == R(0)) {
            return;
        }
        R r = std::sqrt(r2);
        C u(apq.real() / r, apq.imag() / r);
        C uc = std::conj(u);
        R h = R(0.5) * (aqq - app);
        R s = std::sqrt(h * h + r2);
        R t = (h >= R(0)) ? (r / (h + s)) : (r / (h - s));
        R c = R(1) / std::sqrt(R(1) + t * t);
        R sn = t * c;

        app -= t * r;
        aqq += t * r;
        apq = C(0, 0);

        update_spec(c, sn, u, uc);

        if constexpr (NEED_VECS) {
            for (int i = 0; i < 3; ++i) {
                C vp = V[i][p], vq = V[i][q];
                V[i][p] = c * vp - sn * (uc * vq);
                V[i][q] = sn * (u * vp) + c * vq;
            }
        }
    };

    bool converged = false;
    for (int sweep = 0; sweep < 50; ++sweep) {
        R r01_2 = a01.real() * a01.real() + a01.imag() * a01.imag();
        R r02_2 = a02.real() * a02.real() + a02.imag() * a02.imag();
        R r12_2 = a12.real() * a12.real() + a12.imag() * a12.imag();
        R off2 = std::max({r01_2, r02_2, r12_2});
        if (off2 <= tol2) {
            if (off2 == R(0) ||
                (r01_2 <= eps2 * std::abs(a00 * a11) &&
                 r02_2 <= eps2 * std::abs(a00 * a22) &&
                 r12_2 <= eps2 * std::abs(a11 * a22))) {
                converged = true;
                break;
            }
        }
        rot_pair(a00, a11, a01, 0, 1, [&](R c, R sn, C u, C uc) {
            C g = a02, hr = a12;
            a02 = c * g - sn * (u * hr);
            a12 = sn * (uc * g) + c * hr;
        });
        rot_pair(a00, a22, a02, 0, 2, [&](R c, R sn, C u, C /*uc*/) {
            C g = a01, hr = a12;
            a01 = c * g - sn * (u * std::conj(hr));
            a12 = sn * (u * std::conj(g)) + c * hr;
        });
        rot_pair(a11, a22, a12, 1, 2, [&](R c, R sn, C u, C uc) {
            C g = a01, hr = a02;
            a01 = c * g - sn * (uc * hr);
            a02 = sn * (u * g) + c * hr;
        });
    }
    if (!converged) {
        return false;
    }

    if (scaled) {
        scale_two_step(a00, inv1, inv2);
        scale_two_step(a11, inv1, inv2);
        scale_two_step(a22, inv1, inv2);
    }

    R w[3] = {a00, a11, a22};
    int perm[3] = {0, 1, 2};
    if (w[perm[0]] > w[perm[1]]) std::swap(perm[0], perm[1]);
    if (w[perm[1]] > w[perm[2]]) std::swap(perm[1], perm[2]);
    if (w[perm[0]] > w[perm[1]]) std::swap(perm[0], perm[1]);

    R w_sorted[3] = {w[perm[0]], w[perm[1]], w[perm[2]]};
    C V_sorted[3][3];
    if constexpr (NEED_VECS) {
        for (int r = 0; r < 3; ++r) {
            V_sorted[r][0] = V[r][perm[0]];
            V_sorted[r][1] = V[r][perm[1]];
            V_sorted[r][2] = V[r][perm[2]];
        }
    }
    write_solution<C, 3, NEED_VECS>(w_sorted, V_sorted, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
    return true;
}

// ============================================================================
// 4x4 Real Symmetric Cyclic Jacobi (scalar + AVX2+FMA 4/8-wide SoA)
// ============================================================================
template <typename R, bool NEED_VECS>
inline bool finish_4x4_real(R A[4][4], R V[4][4], R max_abs, bool scaled, R inv1, R inv2,
                            char range, R r_vl, R r_vu, npy_intp il, npy_intp iu, npy_intp m,
                            bool overwrite_a, R* w_out, R* Z_out, npy_intp* m_found) {
    const R eps = std::numeric_limits<R>::epsilon();
    const R eps2 = eps * eps;
    const R tol = eps * max_abs;
    static constexpr int pairs[6][2] = {{0, 1}, {2, 3}, {0, 2}, {1, 3}, {0, 3}, {1, 2}};

    bool converged = false;
    for (int sweep = 0; sweep < 50; ++sweep) {
        R off = std::max({std::abs(A[0][1]), std::abs(A[0][2]), std::abs(A[0][3]),
                          std::abs(A[1][2]), std::abs(A[1][3]), std::abs(A[2][3])});
        if (off <= tol) {
            bool rel_ok = true;
            if (off > R(0)) {
                for (int k = 0; k < 6; ++k) {
                    int p = pairs[k][0], q = pairs[k][1];
                    if (A[p][q] * A[p][q] > eps2 * std::abs(A[p][p] * A[q][q])) {
                        rel_ok = false;
                        break;
                    }
                }
            }
            if (rel_ok) {
                converged = true;
                break;
            }
        }
        for (int k = 0; k < 6; ++k) {
            int p = pairs[k][0], q = pairs[k][1];
            R apq = A[p][q];
            if (apq == R(0)) {
                continue;
            }
            R h = R(0.5) * (A[q][q] - A[p][p]);
            R s = std::sqrt(h * h + apq * apq);
            R t = (h >= R(0)) ? (apq / (h + s)) : (apq / (h - s));
            R c = R(1) / std::sqrt(R(1) + t * t);
            R sn = t * c;
            A[p][p] -= t * apq;
            A[q][q] += t * apq;
            A[p][q] = A[q][p] = R(0);
            for (int r = 0; r < 4; ++r) {
                if (r == p || r == q) {
                    continue;
                }
                R g = A[r][p], hr = A[r][q];
                A[r][p] = A[p][r] = c * g - sn * hr;
                A[r][q] = A[q][r] = sn * g + c * hr;
            }
            if constexpr (NEED_VECS) {
                for (int i = 0; i < 4; ++i) {
                    R vp = V[i][p], vq = V[i][q];
                    V[i][p] = c * vp - sn * vq;
                    V[i][q] = sn * vp + c * vq;
                }
            }
        }
    }
    if (!converged) {
        return false;
    }

    if (scaled) {
        for (int i = 0; i < 4; ++i) {
            scale_two_step(A[i][i], inv1, inv2);
        }
    }

    R w[4] = {A[0][0], A[1][1], A[2][2], A[3][3]};
    int perm[4] = {0, 1, 2, 3};
    auto cmp_swap = [&](int a, int b) {
        if (w[perm[a]] > w[perm[b]]) std::swap(perm[a], perm[b]);
    };
    cmp_swap(0, 1); cmp_swap(2, 3); cmp_swap(0, 2); cmp_swap(1, 3); cmp_swap(1, 2);

    R w_sorted[4] = {w[perm[0]], w[perm[1]], w[perm[2]], w[perm[3]]};
    R V_sorted[4][4];
    if constexpr (NEED_VECS) {
        for (int r = 0; r < 4; ++r) {
            for (int c = 0; c < 4; ++c) {
                V_sorted[r][c] = V[r][perm[c]];
            }
        }
    }
    write_solution<R, 4, NEED_VECS>(w_sorted, V_sorted, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
    return true;
}

template <typename R, bool NEED_VECS>
inline bool solve_4x4_real_scalar(const R* A_ptr, npy_intp s_row, npy_intp s_col, bool lower,
                                  char range, R r_vl, R r_vu, npy_intp il, npy_intp iu, npy_intp m,
                                  bool overwrite_a, R* w_out, R* Z_out, npy_intp* m_found) {
    const char* base = reinterpret_cast<const char*>(A_ptr);
    auto getA = [&](npy_intp r, npy_intp c) -> R {
        return *reinterpret_cast<const R*>(base + r * s_row + c * s_col);
    };
    R A[4][4];
    R max_abs = R(0);
    for (int i = 0; i < 4; ++i) {
        A[i][i] = getA(i, i);
        if (!std::isfinite(A[i][i])) return false;
        max_abs = (std::max)(max_abs, std::abs(A[i][i]));
        for (int j = i + 1; j < 4; ++j) {
            R v = lower ? getA(j, i) : getA(i, j);
            if (!std::isfinite(v)) return false;
            A[i][j] = A[j][i] = v;
            max_abs = (std::max)(max_abs, std::abs(v));
        }
    }
    if (max_abs == R(0)) {
        R w[4] = {R(0), R(0), R(0), R(0)};
        R V[4][4] = {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
        write_solution<R, 4, NEED_VECS>(w, V, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
        return true;
    }
    R sc1 = R(1), sc2 = R(1), inv1 = R(1), inv2 = R(1);
    const bool scaled = (max_abs < safe_min<R>() || max_abs > safe_max<R>());
    if (scaled) {
        compute_two_step_scale(max_abs, sc1, sc2, inv1, inv2);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) scale_two_step(A[i][j], sc1, sc2);
        scale_two_step(max_abs, sc1, sc2);
    }
    R V[4][4] = {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
    return finish_4x4_real<R, NEED_VECS>(A, V, max_abs, scaled, inv1, inv2, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
}


// ============================================================================
// 4x4 Complex Hermitian Cyclic Jacobi
// ============================================================================
template <typename R, bool NEED_VECS>
inline bool solve_4x4_complex(const std::complex<R>* A_ptr, npy_intp s_row, npy_intp s_col, bool lower,
                              char range, R r_vl, R r_vu, npy_intp il, npy_intp iu, npy_intp m,
                              bool overwrite_a, R* w_out, std::complex<R>* Z_out, npy_intp* m_found) {
    using C = std::complex<R>;
    const char* base = reinterpret_cast<const char*>(A_ptr);
    auto getA = [&](npy_intp r, npy_intp c) -> C {
        return *reinterpret_cast<const C*>(base + r * s_row + c * s_col);
    };
    R diag[4];
    C A[4][4];
    R max_abs = R(0);
    for (int i = 0; i < 4; ++i) {
        diag[i] = getA(i, i).real();
        if (!std::isfinite(diag[i])) return false;
        A[i][i] = C(diag[i], R(0));
        max_abs = (std::max)(max_abs, std::abs(diag[i]));
        for (int j = i + 1; j < 4; ++j) {
            C v = lower ? std::conj(getA(j, i)) : getA(i, j);
            if (!is_entry_finite(v)) return false;
            A[i][j] = v;
            A[j][i] = std::conj(v);
            max_abs = std::max({max_abs, std::abs(v.real()), std::abs(v.imag())});
        }
    }
    if (max_abs == R(0)) {
        R w[4] = {R(0), R(0), R(0), R(0)};
        C V[4][4];
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) V[i][j] = (i == j) ? C(1) : C(0);
        write_solution<C, 4, NEED_VECS>(w, V, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
        return true;
    }
    R sc1 = R(1), sc2 = R(1), inv1 = R(1), inv2 = R(1);
    const bool scaled = (max_abs < safe_min<R>() || max_abs > safe_max<R>());
    if (scaled) {
        compute_two_step_scale(max_abs, sc1, sc2, inv1, inv2);
        for (int i = 0; i < 4; ++i) {
            scale_two_step(diag[i], sc1, sc2);
            for (int j = 0; j < 4; ++j) scale_two_step(A[i][j], sc1, sc2);
        }
        scale_two_step(max_abs, sc1, sc2);
    }
    C V[4][4];
    if constexpr (NEED_VECS) {
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) V[i][j] = (i == j) ? C(1) : C(0);
    }
    const R eps = std::numeric_limits<R>::epsilon();
    const R eps2 = eps * eps;
    const R tol2 = (eps * max_abs) * (eps * max_abs);
    static constexpr int pairs[6][2] = {{0, 1}, {2, 3}, {0, 2}, {1, 3}, {0, 3}, {1, 2}};

    bool converged = false;
    for (int sweep = 0; sweep < 50; ++sweep) {
        R off2 = R(0);
        for (int k = 0; k < 6; ++k) {
            int p = pairs[k][0], q = pairs[k][1];
            C v = A[p][q];
            off2 = (std::max)(off2, v.real() * v.real() + v.imag() * v.imag());
        }
        if (off2 <= tol2) {
            bool rel_ok = true;
            if (off2 > R(0)) {
                for (int k = 0; k < 6; ++k) {
                    int p = pairs[k][0], q = pairs[k][1];
                    C v = A[p][q];
                    R r2 = v.real() * v.real() + v.imag() * v.imag();
                    if (r2 > eps2 * std::abs(diag[p] * diag[q])) {
                        rel_ok = false;
                        break;
                    }
                }
            }
            if (rel_ok) {
                converged = true;
                break;
            }
        }
        for (int k = 0; k < 6; ++k) {
            int p = pairs[k][0], q = pairs[k][1];
            C apq = A[p][q];
            R r2 = apq.real() * apq.real() + apq.imag() * apq.imag();
            if (r2 == R(0)) continue;
            R r = std::sqrt(r2);
            C u(apq.real() / r, apq.imag() / r);
            C uc = std::conj(u);
            R h = R(0.5) * (diag[q] - diag[p]);
            R s = std::sqrt(h * h + r2);
            R t = (h >= R(0)) ? (r / (h + s)) : (r / (h - s));
            R c = R(1) / std::sqrt(R(1) + t * t);
            R sn = t * c;
            diag[p] -= t * r;
            diag[q] += t * r;
            A[p][q] = A[q][p] = C(0, 0);
            for (int r_i = 0; r_i < 4; ++r_i) {
                if (r_i == p || r_i == q) continue;
                C g = A[r_i][p], hr = A[r_i][q];
                C gp = c * g - sn * (uc * hr);
                C hp = sn * (u * g) + c * hr;
                A[r_i][p] = gp; A[p][r_i] = std::conj(gp);
                A[r_i][q] = hp; A[q][r_i] = std::conj(hp);
            }
            if constexpr (NEED_VECS) {
                for (int i = 0; i < 4; ++i) {
                    C vp = V[i][p], vq = V[i][q];
                    V[i][p] = c * vp - sn * (uc * vq);
                    V[i][q] = sn * (u * vp) + c * vq;
                }
            }
        }
    }
    if (!converged) return false;
    if (scaled) {
        for (int i = 0; i < 4; ++i) scale_two_step(diag[i], inv1, inv2);
    }
    int perm[4] = {0, 1, 2, 3};
    auto cmp_swap = [&](int a, int b) { if (diag[perm[a]] > diag[perm[b]]) std::swap(perm[a], perm[b]); };
    cmp_swap(0, 1); cmp_swap(2, 3); cmp_swap(0, 2); cmp_swap(1, 3); cmp_swap(1, 2);
    R w_sorted[4] = {diag[perm[0]], diag[perm[1]], diag[perm[2]], diag[perm[3]]};
    C V_sorted[4][4];
    if constexpr (NEED_VECS) {
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 4; ++c) V_sorted[r][c] = V[r][perm[c]];
    }
    write_solution<C, 4, NEED_VECS>(w_sorted, V_sorted, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
    return true;
}

// Runtime AVX2+FMA CPU feature flag (resolved once at module load, identical to _linalg_bandwidth.h)
#ifdef SCIPY_EIGH_AVX2_DISPATCH
#include "_linalg_eigh_small_avx2.hpp"
#endif

// ============================================================================
// Top-level dispatcher for standard eigh (b == NULL, n in {1, 2, 3, 4})
// Returns vector of any slice indices that need LAPACK fallback (usually empty).
// ============================================================================
template <typename T>
inline std::vector<npy_intp>
run_small_eigh(char* A_data, int ndim, const npy_intp* shape, const npy_intp* strides,
               npy_intp n, npy_intp m, npy_intp outer_size,
               bool overwrite_a, char jobz, char range, char uplo,
               real_of_t<T> r_vl, real_of_t<T> r_vu, npy_intp il, npy_intp iu,
               real_of_t<T>* ptr_w, T* ptr_Z, npy_intp* m_found) {
    using R = real_of_t<T>;
    std::vector<npy_intp> failed;
    if (outer_size == 0) {
        return failed;
    }

    const bool lower = (uplo == 'L');
    const bool need_vecs = (jobz != 'N');
    const npy_intp s_row = strides[ndim - 2];
    const npy_intp s_col = strides[ndim - 1];
    const bool simple_batch = (ndim == 3);
    const npy_intp s_batch = simple_batch ? strides[0] : 0;

    auto slice_ptr = [&](npy_intp i) -> const T* {
        if (simple_batch) {
            return reinterpret_cast<const T*>(A_data + i * s_batch);
        }
        return compute_slice_ptr<T>(i, A_data, ndim, const_cast<npy_intp*>(shape), const_cast<npy_intp*>(strides));
    };

#ifdef SCIPY_EIGH_AVX2_DISPATCH
    if constexpr (!is_complex_v<T>) {
        if (eigh_has_avx2_fma && !overwrite_a && outer_size >= avx2_traits<R>::LANES) {
            if (n == 3) {
                if (need_vecs) {
                    run_3x3_real_avx2<R, true>(A_data, ndim, shape, strides, outer_size, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, ptr_w, ptr_Z, m_found, failed);
                } else {
                    run_3x3_real_avx2<R, false>(A_data, ndim, shape, strides, outer_size, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, ptr_w, nullptr, m_found, failed);
                }
                return failed;
            }
            if (n == 4) {
                if (need_vecs) {
                    run_4x4_real_avx2<R, true>(A_data, ndim, shape, strides, outer_size, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, ptr_w, ptr_Z, m_found, failed);
                } else {
                    run_4x4_real_avx2<R, false>(A_data, ndim, shape, strides, outer_size, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, ptr_w, nullptr, m_found, failed);
                }
                return failed;
            }
        }
    }
#endif

    for (npy_intp idx = 0; idx < outer_size; ++idx) {
        const T* A_ptr = slice_ptr(idx);
        R* w_out = ptr_w + idx * m;
        T* Z_out = need_vecs ? (overwrite_a ? ptr_Z : ptr_Z + idx * n * m) : nullptr;
        bool ok = false;
        if (n == 1) {
            ok = need_vecs
                ? solve_1x1<T, true>(A_ptr, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)
                : solve_1x1<T, false>(A_ptr, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, nullptr, m_found);
        } else if (n == 2) {
            ok = need_vecs
                ? solve_2x2<T, true>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)
                : solve_2x2<T, false>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, nullptr, m_found);
        } else if (n == 3) {
            if constexpr (!is_complex_v<T>) {
                ok = need_vecs
                    ? solve_3x3_real_scalar<R, true>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)
                    : solve_3x3_real_scalar<R, false>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, nullptr, m_found);
            } else {
                ok = need_vecs
                    ? solve_3x3_complex<R, true>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)
                    : solve_3x3_complex<R, false>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, nullptr, m_found);
            }
        } else if (n == 4) {
            if constexpr (!is_complex_v<T>) {
                ok = need_vecs
                    ? solve_4x4_real_scalar<R, true>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)
                    : solve_4x4_real_scalar<R, false>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, nullptr, m_found);
            } else {
                ok = need_vecs
                    ? solve_4x4_complex<R, true>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)
                    : solve_4x4_complex<R, false>(A_ptr, s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, nullptr, m_found);
            }
        }
        if (!ok) {
            failed.push_back(idx);
        }
    }
    return failed;
}

} // namespace small_eigh
} // namespace sp_linalg

#endif /* SCIPY_LINALG_EIGH_SMALL_HPP */

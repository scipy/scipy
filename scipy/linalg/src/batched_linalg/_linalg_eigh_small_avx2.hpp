/*
 * AVX2+FMA SoA micro-batched cyclic Jacobi kernels for 3x3 and 4x4 real
 * symmetric matrices. Included by `_linalg_eigh_small.hpp` when
 * `SCIPY_EIGH_AVX2_DISPATCH` is defined (x86-64 GCC/Clang, non-MSVC, and
 * `-Duse-simd=true`).
 */
#ifndef SCIPY_LINALG_EIGH_SMALL_AVX2_HPP
#define SCIPY_LINALG_EIGH_SMALL_AVX2_HPP

#ifdef SCIPY_EIGH_AVX2_DISPATCH


template <typename R> struct avx2_traits;

template <> struct avx2_traits<double> {
    using vec = __m256d;
    static constexpr int LANES = 4;
    static constexpr int SWEEPS_3X3 = 5;
    static constexpr int SWEEPS_4X4 = 6;
    __attribute__((target("avx2,fma"))) static inline vec set1(double x) { return _mm256_set1_pd(x); }
    __attribute__((target("avx2,fma"))) static inline vec load(const double* p) { return _mm256_load_pd(p); }
    __attribute__((target("avx2,fma"))) static inline void store(double* p, vec v) { _mm256_store_pd(p, v); }
    __attribute__((target("avx2,fma"))) static inline vec add(vec a, vec b) { return _mm256_add_pd(a, b); }
    __attribute__((target("avx2,fma"))) static inline vec sub(vec a, vec b) { return _mm256_sub_pd(a, b); }
    __attribute__((target("avx2,fma"))) static inline vec mul(vec a, vec b) { return _mm256_mul_pd(a, b); }
    __attribute__((target("avx2,fma"))) static inline vec div(vec a, vec b) { return _mm256_div_pd(a, b); }
    __attribute__((target("avx2,fma"))) static inline vec sqrt(vec a) { return _mm256_sqrt_pd(a); }
    __attribute__((target("avx2,fma"))) static inline vec fmadd(vec a, vec b, vec c) { return _mm256_fmadd_pd(a, b, c); }
    __attribute__((target("avx2,fma"))) static inline vec fnmadd(vec a, vec b, vec c) { return _mm256_fnmadd_pd(a, b, c); }
    __attribute__((target("avx2,fma"))) static inline vec copysign(vec mag, vec sgn) {
        vec mask = _mm256_set1_pd(-0.0);
        return _mm256_or_pd(mag, _mm256_and_pd(sgn, mask));
    }
    __attribute__((target("avx2,fma"))) static inline vec replace_zero_with_one(vec d) {
        vec zero = _mm256_setzero_pd();
        vec one = _mm256_set1_pd(1.0);
        return _mm256_blendv_pd(d, one, _mm256_cmp_pd(d, zero, _CMP_EQ_OQ));
    }
};

template <> struct avx2_traits<float> {
    using vec = __m256;
    static constexpr int LANES = 8;
    static constexpr int SWEEPS_3X3 = 4;
    static constexpr int SWEEPS_4X4 = 5;
    __attribute__((target("avx2,fma"))) static inline vec set1(float x) { return _mm256_set1_ps(x); }
    __attribute__((target("avx2,fma"))) static inline vec load(const float* p) { return _mm256_load_ps(p); }
    __attribute__((target("avx2,fma"))) static inline void store(float* p, vec v) { _mm256_store_ps(p, v); }
    __attribute__((target("avx2,fma"))) static inline vec add(vec a, vec b) { return _mm256_add_ps(a, b); }
    __attribute__((target("avx2,fma"))) static inline vec sub(vec a, vec b) { return _mm256_sub_ps(a, b); }
    __attribute__((target("avx2,fma"))) static inline vec mul(vec a, vec b) { return _mm256_mul_ps(a, b); }
    __attribute__((target("avx2,fma"))) static inline vec div(vec a, vec b) { return _mm256_div_ps(a, b); }
    __attribute__((target("avx2,fma"))) static inline vec sqrt(vec a) { return _mm256_sqrt_ps(a); }
    __attribute__((target("avx2,fma"))) static inline vec fmadd(vec a, vec b, vec c) { return _mm256_fmadd_ps(a, b, c); }
    __attribute__((target("avx2,fma"))) static inline vec fnmadd(vec a, vec b, vec c) { return _mm256_fnmadd_ps(a, b, c); }
    __attribute__((target("avx2,fma"))) static inline vec copysign(vec mag, vec sgn) {
        vec mask = _mm256_set1_ps(-0.0f);
        return _mm256_or_ps(mag, _mm256_and_ps(sgn, mask));
    }
    __attribute__((target("avx2,fma"))) static inline vec replace_zero_with_one(vec d) {
        vec zero = _mm256_setzero_ps();
        vec one = _mm256_set1_ps(1.0f);
        return _mm256_blendv_ps(d, one, _mm256_cmp_ps(d, zero, _CMP_EQ_OQ));
    }
};

template <typename R, bool NEED_VECS>
__attribute__((target("avx2,fma")))
static inline void jacobi_3x3_rot_avx2(
    typename avx2_traits<R>::vec& app, typename avx2_traits<R>::vec& aqq,
    typename avx2_traits<R>::vec& apq, typename avx2_traits<R>::vec& apr,
    typename avx2_traits<R>::vec& aqr,
    typename avx2_traits<R>::vec& v0p, typename avx2_traits<R>::vec& v1p, typename avx2_traits<R>::vec& v2p,
    typename avx2_traits<R>::vec& v0q, typename avx2_traits<R>::vec& v1q, typename avx2_traits<R>::vec& v2q) {
    using A = avx2_traits<R>;
    using vec = typename A::vec;
    vec half = A::set1(R(0.5));
    vec one = A::set1(R(1));
    vec h = A::mul(half, A::sub(aqq, app));
    vec s = A::sqrt(A::fmadd(h, h, A::mul(apq, apq)));
    vec d = A::add(h, A::copysign(s, h));
    vec t = A::div(apq, A::replace_zero_with_one(d));
    vec c = A::div(one, A::sqrt(A::fmadd(t, t, one)));
    vec sn = A::mul(t, c);

    app = A::fnmadd(t, apq, app);
    aqq = A::fmadd(t, apq, aqq);
    apq = A::set1(R(0));

    vec g = apr, hr = aqr;
    apr = A::fnmadd(sn, hr, A::mul(c, g));
    aqr = A::fmadd(sn, g, A::mul(c, hr));

    if constexpr (NEED_VECS) {
        vec t0 = v0p, t1 = v1p, t2 = v2p;
        v0p = A::fnmadd(sn, v0q, A::mul(c, t0)); v0q = A::fmadd(sn, t0, A::mul(c, v0q));
        v1p = A::fnmadd(sn, v1q, A::mul(c, t1)); v1q = A::fmadd(sn, t1, A::mul(c, v1q));
        v2p = A::fnmadd(sn, v2q, A::mul(c, t2)); v2q = A::fmadd(sn, t2, A::mul(c, v2q));
    }
}

template <typename R, bool NEED_VECS>
__attribute__((target("avx2,fma")))
static void run_3x3_real_avx2(char* A_data, int ndim, const npy_intp* shape, const npy_intp* strides,
                              npy_intp outer_size, bool lower, char range, R r_vl, R r_vu,
                              npy_intp il, npy_intp iu, npy_intp m, bool overwrite_a,
                              R* ptr_w, R* ptr_Z, npy_intp* m_found, std::vector<npy_intp>& failed) {
    using A = avx2_traits<R>;
    using vec = typename A::vec;
    constexpr int B = A::LANES;
    const R eps = std::numeric_limits<R>::epsilon();
    const R eps2 = eps * eps;
    const R smin = safe_min<R>();
    const R smax = safe_max<R>();
    const npy_intp s_row = strides[ndim - 2];
    const npy_intp s_col = strides[ndim - 1];
    const bool simple_batch = (ndim == 3);
    const npy_intp s_batch = simple_batch ? strides[0] : 0;

    auto slice_ptr = [&](npy_intp i) -> const R* {
        if (simple_batch) {
            return reinterpret_cast<const R*>(A_data + i * s_batch);
        }
        return compute_slice_ptr<R>(i, A_data, ndim, const_cast<npy_intp*>(shape), const_cast<npy_intp*>(strides));
    };

    npy_intp idx = 0;
    for (; idx + B <= outer_size; idx += B) {
        alignas(32) R a00_b[B], a11_b[B], a22_b[B], a01_b[B], a02_b[B], a12_b[B], max_b[B];
        const R* ptrs[B];
        bool need_scalar[B];
        bool any_fast = false;

        for (int k = 0; k < B; ++k) {
            const R* p = slice_ptr(idx + k);
            ptrs[k] = p;
            const char* base = reinterpret_cast<const char*>(p);
            R x00 = *reinterpret_cast<const R*>(base);
            R x11 = *reinterpret_cast<const R*>(base + s_row + s_col);
            R x22 = *reinterpret_cast<const R*>(base + 2 * s_row + 2 * s_col);
            R x01 = lower ? *reinterpret_cast<const R*>(base + s_row) : *reinterpret_cast<const R*>(base + s_col);
            R x02 = lower ? *reinterpret_cast<const R*>(base + 2 * s_row) : *reinterpret_cast<const R*>(base + 2 * s_col);
            R x12 = lower ? *reinterpret_cast<const R*>(base + 2 * s_row + s_col) : *reinterpret_cast<const R*>(base + s_row + 2 * s_col);
            R mx = std::max({std::abs(x00), std::abs(x11), std::abs(x22),
                             std::abs(x01), std::abs(x02), std::abs(x12)});
            max_b[k] = mx;
            bool ok = (mx >= smin && mx <= smax); // also rejects NaN/Inf/0
            need_scalar[k] = !ok;
            if (ok) {
                any_fast = true;
                a00_b[k] = x00; a11_b[k] = x11; a22_b[k] = x22;
                a01_b[k] = x01; a02_b[k] = x02; a12_b[k] = x12;
            } else {
                a00_b[k] = 1; a11_b[k] = 1; a22_b[k] = 1;
                a01_b[k] = 0; a02_b[k] = 0; a12_b[k] = 0;
            }
        }

        if (!any_fast) {
            for (int k = 0; k < B; ++k) {
                R* w_out = ptr_w + (idx + k) * m;
                R* Z_out = NEED_VECS ? (overwrite_a ? ptr_Z : ptr_Z + (idx + k) * 3 * m) : nullptr;
                if (!solve_3x3_real_scalar<R, NEED_VECS>(ptrs[k], s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)) {
                    failed.push_back(idx + k);
                }
            }
            continue;
        }

        vec a00 = A::load(a00_b), a11 = A::load(a11_b), a22 = A::load(a22_b);
        vec a01 = A::load(a01_b), a02 = A::load(a02_b), a12 = A::load(a12_b);
        vec v00 = A::set1(R(1)), v10 = A::set1(R(0)), v20 = A::set1(R(0));
        vec v01 = A::set1(R(0)), v11 = A::set1(R(1)), v21 = A::set1(R(0));
        vec v02 = A::set1(R(0)), v12 = A::set1(R(0)), v22 = A::set1(R(1));

        for (int sw = 0; sw < A::SWEEPS_3X3; ++sw) {
            jacobi_3x3_rot_avx2<R, NEED_VECS>(a00, a11, a01, a02, a12, v00, v10, v20, v01, v11, v21);
            jacobi_3x3_rot_avx2<R, NEED_VECS>(a00, a22, a02, a01, a12, v00, v10, v20, v02, v12, v22);
            jacobi_3x3_rot_avx2<R, NEED_VECS>(a11, a22, a12, a01, a02, v01, v11, v21, v02, v12, v22);
        }

        A::store(a00_b, a00); A::store(a11_b, a11); A::store(a22_b, a22);
        A::store(a01_b, a01); A::store(a02_b, a02); A::store(a12_b, a12);
        alignas(32) R v00_b[B], v10_b[B], v20_b[B], v01_b[B], v11_b[B], v21_b[B], v02_b[B], v12_b[B], v22_b[B];
        if constexpr (NEED_VECS) {
            A::store(v00_b, v00); A::store(v10_b, v10); A::store(v20_b, v20);
            A::store(v01_b, v01); A::store(v11_b, v11); A::store(v21_b, v21);
            A::store(v02_b, v02); A::store(v12_b, v12); A::store(v22_b, v22);
        }

        for (int k = 0; k < B; ++k) {
            R* w_out = ptr_w + (idx + k) * m;
            R* Z_out = NEED_VECS ? (overwrite_a ? ptr_Z : ptr_Z + (idx + k) * 3 * m) : nullptr;
            if (need_scalar[k]) {
                if (!solve_3x3_real_scalar<R, NEED_VECS>(ptrs[k], s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)) {
                    failed.push_back(idx + k);
                }
                continue;
            }
            R off = std::max({std::abs(a01_b[k]), std::abs(a02_b[k]), std::abs(a12_b[k])});
            bool conv = (off <= eps * max_b[k]) &&
                        (off == R(0) ||
                         (a01_b[k] * a01_b[k] <= eps2 * std::abs(a00_b[k] * a11_b[k]) &&
                          a02_b[k] * a02_b[k] <= eps2 * std::abs(a00_b[k] * a22_b[k]) &&
                          a12_b[k] * a12_b[k] <= eps2 * std::abs(a11_b[k] * a22_b[k])));
            if (!conv) {
                R c_v00 = NEED_VECS ? v00_b[k] : R(1), c_v10 = NEED_VECS ? v10_b[k] : R(0), c_v20 = NEED_VECS ? v20_b[k] : R(0);
                R c_v01 = NEED_VECS ? v01_b[k] : R(0), c_v11 = NEED_VECS ? v11_b[k] : R(1), c_v21 = NEED_VECS ? v21_b[k] : R(0);
                R c_v02 = NEED_VECS ? v02_b[k] : R(0), c_v12 = NEED_VECS ? v12_b[k] : R(0), c_v22 = NEED_VECS ? v22_b[k] : R(1);
                if (!finish_3x3_real<R, NEED_VECS>(
                        a00_b[k], a11_b[k], a22_b[k], a01_b[k], a02_b[k], a12_b[k],
                        c_v00, c_v10, c_v20, c_v01, c_v11, c_v21, c_v02, c_v12, c_v22,
                        max_b[k], false, R(1), R(1), range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)) {
                    failed.push_back(idx + k);
                }
                continue;
            }
            R w[3] = {a00_b[k], a11_b[k], a22_b[k]};
            int perm[3] = {0, 1, 2};
            if (w[perm[0]] > w[perm[1]]) std::swap(perm[0], perm[1]);
            if (w[perm[1]] > w[perm[2]]) std::swap(perm[1], perm[2]);
            if (w[perm[0]] > w[perm[1]]) std::swap(perm[0], perm[1]);
            R w_sorted[3] = {w[perm[0]], w[perm[1]], w[perm[2]]};
            R V_sorted[3][3];
            if constexpr (NEED_VECS) {
                R V[3][3] = {{v00_b[k], v01_b[k], v02_b[k]},
                             {v10_b[k], v11_b[k], v12_b[k]},
                             {v20_b[k], v21_b[k], v22_b[k]}};
                for (int r = 0; r < 3; ++r) {
                    V_sorted[r][0] = V[r][perm[0]];
                    V_sorted[r][1] = V[r][perm[1]];
                    V_sorted[r][2] = V[r][perm[2]];
                }
            }
            write_solution<R, 3, NEED_VECS>(w_sorted, V_sorted, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
        }
    }

    for (; idx < outer_size; ++idx) {
        R* w_out = ptr_w + idx * m;
        R* Z_out = NEED_VECS ? (overwrite_a ? ptr_Z : ptr_Z + idx * 3 * m) : nullptr;
        if (!solve_3x3_real_scalar<R, NEED_VECS>(slice_ptr(idx), s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)) {
            failed.push_back(idx);
        }
    }
}



template <typename R, bool NEED_VECS>
__attribute__((target("avx2,fma")))
static inline void jacobi_4x4_rot_avx2(
    typename avx2_traits<R>::vec& app, typename avx2_traits<R>::vec& aqq, typename avx2_traits<R>::vec& apq,
    typename avx2_traits<R>::vec& apr1, typename avx2_traits<R>::vec& aqr1,
    typename avx2_traits<R>::vec& apr2, typename avx2_traits<R>::vec& aqr2,
    typename avx2_traits<R>::vec V[4][4], int p, int q) {
    using A = avx2_traits<R>;
    using vec = typename A::vec;
    vec half = A::set1(R(0.5));
    vec one = A::set1(R(1));
    vec h = A::mul(half, A::sub(aqq, app));
    vec s = A::sqrt(A::fmadd(h, h, A::mul(apq, apq)));
    vec d = A::add(h, A::copysign(s, h));
    vec t = A::div(apq, A::replace_zero_with_one(d));
    vec c = A::div(one, A::sqrt(A::fmadd(t, t, one)));
    vec sn = A::mul(t, c);

    app = A::fnmadd(t, apq, app);
    aqq = A::fmadd(t, apq, aqq);
    apq = A::set1(R(0));

    vec g1 = apr1, hr1 = aqr1;
    apr1 = A::fnmadd(sn, hr1, A::mul(c, g1));
    aqr1 = A::fmadd(sn, g1, A::mul(c, hr1));

    vec g2 = apr2, hr2 = aqr2;
    apr2 = A::fnmadd(sn, hr2, A::mul(c, g2));
    aqr2 = A::fmadd(sn, g2, A::mul(c, hr2));

    if constexpr (NEED_VECS) {
        for (int i = 0; i < 4; ++i) {
            vec vp = V[i][p], vq = V[i][q];
            V[i][p] = A::fnmadd(sn, vq, A::mul(c, vp));
            V[i][q] = A::fmadd(sn, vp, A::mul(c, vq));
        }
    }
}

template <typename R, bool NEED_VECS>
__attribute__((target("avx2,fma")))
static void run_4x4_real_avx2(char* A_data, int ndim, const npy_intp* shape, const npy_intp* strides,
                              npy_intp outer_size, bool lower, char range, R r_vl, R r_vu,
                              npy_intp il, npy_intp iu, npy_intp m, bool overwrite_a,
                              R* ptr_w, R* ptr_Z, npy_intp* m_found, std::vector<npy_intp>& failed) {
    using A = avx2_traits<R>;
    using vec = typename A::vec;
    constexpr int B = A::LANES;
    const R eps = std::numeric_limits<R>::epsilon();
    const R eps2 = eps * eps;
    const R smin = safe_min<R>();
    const R smax = safe_max<R>();
    const npy_intp s_row = strides[ndim - 2];
    const npy_intp s_col = strides[ndim - 1];
    const bool simple_batch = (ndim == 3);
    const npy_intp s_batch = simple_batch ? strides[0] : 0;

    auto slice_ptr = [&](npy_intp i) -> const R* {
        if (simple_batch) {
            return reinterpret_cast<const R*>(A_data + i * s_batch);
        }
        return compute_slice_ptr<R>(i, A_data, ndim, const_cast<npy_intp*>(shape), const_cast<npy_intp*>(strides));
    };

    npy_intp idx = 0;
    for (; idx + B <= outer_size; idx += B) {
        alignas(32) R a00_b[B], a11_b[B], a22_b[B], a33_b[B];
        alignas(32) R a01_b[B], a02_b[B], a03_b[B], a12_b[B], a13_b[B], a23_b[B], max_b[B];
        const R* ptrs[B];
        bool need_scalar[B];
        bool any_fast = false;

        for (int k = 0; k < B; ++k) {
            const R* p = slice_ptr(idx + k);
            ptrs[k] = p;
            const char* base = reinterpret_cast<const char*>(p);
            auto getA = [&](npy_intp r, npy_intp c) -> R {
                return *reinterpret_cast<const R*>(base + r * s_row + c * s_col);
            };
            R x00 = getA(0, 0), x11 = getA(1, 1), x22 = getA(2, 2), x33 = getA(3, 3);
            R x01 = lower ? getA(1, 0) : getA(0, 1);
            R x02 = lower ? getA(2, 0) : getA(0, 2);
            R x03 = lower ? getA(3, 0) : getA(0, 3);
            R x12 = lower ? getA(2, 1) : getA(1, 2);
            R x13 = lower ? getA(3, 1) : getA(1, 3);
            R x23 = lower ? getA(3, 2) : getA(2, 3);
            R mx = std::max({std::abs(x00), std::abs(x11), std::abs(x22), std::abs(x33),
                             std::abs(x01), std::abs(x02), std::abs(x03),
                             std::abs(x12), std::abs(x13), std::abs(x23)});
            max_b[k] = mx;
            bool ok = (mx >= smin && mx <= smax);
            need_scalar[k] = !ok;
            if (ok) {
                any_fast = true;
                a00_b[k] = x00; a11_b[k] = x11; a22_b[k] = x22; a33_b[k] = x33;
                a01_b[k] = x01; a02_b[k] = x02; a03_b[k] = x03;
                a12_b[k] = x12; a13_b[k] = x13; a23_b[k] = x23;
            } else {
                a00_b[k] = a11_b[k] = a22_b[k] = a33_b[k] = 1;
                a01_b[k] = a02_b[k] = a03_b[k] = a12_b[k] = a13_b[k] = a23_b[k] = 0;
            }
        }

        if (!any_fast) {
            for (int k = 0; k < B; ++k) {
                R* w_out = ptr_w + (idx + k) * m;
                R* Z_out = NEED_VECS ? (overwrite_a ? ptr_Z : ptr_Z + (idx + k) * 4 * m) : nullptr;
                if (!solve_4x4_real_scalar<R, NEED_VECS>(ptrs[k], s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)) {
                    failed.push_back(idx + k);
                }
            }
            continue;
        }

        vec a00 = A::load(a00_b), a11 = A::load(a11_b), a22 = A::load(a22_b), a33 = A::load(a33_b);
        vec a01 = A::load(a01_b), a02 = A::load(a02_b), a03 = A::load(a03_b);
        vec a12 = A::load(a12_b), a13 = A::load(a13_b), a23 = A::load(a23_b);
        vec V[4][4];
        if constexpr (NEED_VECS) {
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) V[i][j] = A::set1(i == j ? R(1) : R(0));
        }

        for (int sw = 0; sw < A::SWEEPS_4X4; ++sw) {
            jacobi_4x4_rot_avx2<R, NEED_VECS>(a00, a11, a01, a02, a12, a03, a13, V, 0, 1);
            jacobi_4x4_rot_avx2<R, NEED_VECS>(a22, a33, a23, a02, a03, a12, a13, V, 2, 3);
            jacobi_4x4_rot_avx2<R, NEED_VECS>(a00, a22, a02, a01, a12, a03, a23, V, 0, 2);
            jacobi_4x4_rot_avx2<R, NEED_VECS>(a11, a33, a13, a01, a03, a12, a23, V, 1, 3);
            jacobi_4x4_rot_avx2<R, NEED_VECS>(a00, a33, a03, a01, a13, a02, a23, V, 0, 3);
            jacobi_4x4_rot_avx2<R, NEED_VECS>(a11, a22, a12, a01, a02, a13, a23, V, 1, 2);
        }

        A::store(a00_b, a00); A::store(a11_b, a11); A::store(a22_b, a22); A::store(a33_b, a33);
        A::store(a01_b, a01); A::store(a02_b, a02); A::store(a03_b, a03);
        A::store(a12_b, a12); A::store(a13_b, a13); A::store(a23_b, a23);
        alignas(32) R V_b[4][4][B];
        if constexpr (NEED_VECS) {
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) A::store(V_b[i][j], V[i][j]);
        }

        for (int k = 0; k < B; ++k) {
            R* w_out = ptr_w + (idx + k) * m;
            R* Z_out = NEED_VECS ? (overwrite_a ? ptr_Z : ptr_Z + (idx + k) * 4 * m) : nullptr;
            if (need_scalar[k]) {
                if (!solve_4x4_real_scalar<R, NEED_VECS>(ptrs[k], s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)) {
                    failed.push_back(idx + k);
                }
                continue;
            }
            R off = std::max({std::abs(a01_b[k]), std::abs(a02_b[k]), std::abs(a03_b[k]),
                              std::abs(a12_b[k]), std::abs(a13_b[k]), std::abs(a23_b[k])});
            bool conv = (off <= eps * max_b[k]) &&
                        (off == R(0) ||
                         (a01_b[k]*a01_b[k] <= eps2 * std::abs(a00_b[k]*a11_b[k]) &&
                          a02_b[k]*a02_b[k] <= eps2 * std::abs(a00_b[k]*a22_b[k]) &&
                          a03_b[k]*a03_b[k] <= eps2 * std::abs(a00_b[k]*a33_b[k]) &&
                          a12_b[k]*a12_b[k] <= eps2 * std::abs(a11_b[k]*a22_b[k]) &&
                          a13_b[k]*a13_b[k] <= eps2 * std::abs(a11_b[k]*a33_b[k]) &&
                          a23_b[k]*a23_b[k] <= eps2 * std::abs(a22_b[k]*a33_b[k])));
            if (!conv) {
                R As[4][4] = {{a00_b[k], a01_b[k], a02_b[k], a03_b[k]},
                              {a01_b[k], a11_b[k], a12_b[k], a13_b[k]},
                              {a02_b[k], a12_b[k], a22_b[k], a23_b[k]},
                              {a03_b[k], a13_b[k], a23_b[k], a33_b[k]}};
                R Vs[4][4];
                if constexpr (NEED_VECS) {
                    for (int i = 0; i < 4; ++i)
                        for (int j = 0; j < 4; ++j) Vs[i][j] = V_b[i][j][k];
                }
                if (!finish_4x4_real<R, NEED_VECS>(As, Vs, max_b[k], false, R(1), R(1), range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)) {
                    failed.push_back(idx + k);
                }
                continue;
            }
            R w[4] = {a00_b[k], a11_b[k], a22_b[k], a33_b[k]};
            int perm[4] = {0, 1, 2, 3};
            auto cmp_swap = [&](int a, int b) { if (w[perm[a]] > w[perm[b]]) std::swap(perm[a], perm[b]); };
            cmp_swap(0, 1); cmp_swap(2, 3); cmp_swap(0, 2); cmp_swap(1, 3); cmp_swap(1, 2);
            R w_sorted[4] = {w[perm[0]], w[perm[1]], w[perm[2]], w[perm[3]]};
            R V_sorted[4][4];
            if constexpr (NEED_VECS) {
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c) V_sorted[r][c] = V_b[r][perm[c]][k];
            }
            write_solution<R, 4, NEED_VECS>(w_sorted, V_sorted, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found);
        }
    }

    for (; idx < outer_size; ++idx) {
        R* w_out = ptr_w + idx * m;
        R* Z_out = NEED_VECS ? (overwrite_a ? ptr_Z : ptr_Z + idx * 4 * m) : nullptr;
        if (!solve_4x4_real_scalar<R, NEED_VECS>(slice_ptr(idx), s_row, s_col, lower, range, r_vl, r_vu, il, iu, m, overwrite_a, w_out, Z_out, m_found)) {
            failed.push_back(idx);
        }
    }
}


static bool eigh_has_avx2_fma = false;

__attribute__((constructor))
static void eigh_small_resolve(void) {
    __builtin_cpu_init();
    eigh_has_avx2_fma = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
}

#endif /* SCIPY_EIGH_AVX2_DISPATCH */

#endif /* SCIPY_LINALG_EIGH_SMALL_AVX2_HPP */

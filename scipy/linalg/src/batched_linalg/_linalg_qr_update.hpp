/*
 * Templated kernels and slice loops for `linalg.qr_delete`, `linalg.qr_insert` and
 * `linalg.qr_update`: updating a QR decomposition after deleting or inserting rows or columns,
 * or after a rank-p modification.
 *
 * References. 1, 2 and 3 cover updates of full decompositions (Q square), 4 and 5 updates of thin
 * (economic) decompositions (R square). 3 also covers complete orthogonal factorizations and
 * Cholesky decompositions (updating R alone).
 *
 * 1. Golub, G. H. & Van Loan, C. F. Matrix Computations, 3rd Ed.
 *    (Johns Hopkins University Press, 1996).
 * 2. Hammarling, S. & Lucas, C. Updating the QR factorization and the least squares problem.
 *    1-73 (The University of Manchester, 2008). http://eprints.ma.man.ac.uk/1192/
 * 3. Gill, P. E., Golub, G. H., Murray, W. & Saunders, M. A. Methods for modifying matrix
 *    factorizations. Math. Comp. 28, 505-535 (1974).
 * 4. Daniel, J. W., Gragg, W. B., Kaufman, L. & Stewart, G. W. Reorthogonalization and stable
 *    algorithms for updating the Gram-Schmidt QR factorization. Math. Comput. 30, 772-795 (1976).
 * 5. Reichel, L. & Gragg, W. B. Algorithm 686: FORTRAN Subroutines for Updating the QR
 *    Decomposition. ACM Trans. Math. Softw. 16, 369-377 (1990).
 *
 * Matrices are addressed through element strides: element (i, j) of a matrix `a` with strides
 * `as` is `a[i*as[0] + j*as[1]]`; a vector has `as[1] == 0`. Offsets are computed in npy_intp.
 * Scalars that the algorithms keep as norms or cosines have the element type T, also for complex
 * T, so that every BLAS and LAPACK routine receives the same arguments for every element type.
 */
#pragma once

namespace sp_linalg {

// Kernel tags; the python side (scipy/linalg/_decomp_update.py) maps to these values
enum class QRDeleteKernel : Py_ssize_t
{
    ROW_THIN = 0,
    ROW_FULL = 1,
    COL = 2,
    COL_BLOCK = 3
};

enum class QRInsertKernel : Py_ssize_t
{
    ROW_THIN = 0,
    ROW_THIN_BLOCK = 1,
    ROW_FULL = 2,
    ROW_FULL_BLOCK = 3,
    COL_THIN = 4,
    COL_FULL = 5,
    COL_FULL_BLOCK = 6
};

enum class QRUpdateKernel : Py_ssize_t
{
    THIN_RANK_1 = 0,
    THIN_RANK_P = 1,
    FULL_RANK_1 = 2,
    FULL_RANK_P = 3,
    FORM_QTU = 4
};


/**
 * @brief Geometry of one array operand of the QR update entry points.
 *
 * The entry points fill it after checking the array, so the slice loops need no Python API.
 */
struct QRUpdateOperand {
    char *data = nullptr;              ///< PyArray_BYTES of the array.
    const npy_intp *strides = nullptr; ///< Byte strides of the array, batch dimensions first.
    npy_intp rows = 0;                 ///< Rows of a slice; the length for a vector.
    npy_intp cols = 0;                 ///< Columns of a slice; 1 for a vector.
    bool is_vector = false;            ///< The slices are vectors (one core dimension).
    bool f_contiguous = false;         ///< A slice is F-contiguous by NumPy's rules.
    bool c_contiguous = false;         ///< A slice is C-contiguous by NumPy's rules.
    CBLAS_INT s[2] = {0, 0};           ///< Element strides of a slice; s[1] is 0 for a vector.
};


namespace qr_update_detail {

// ---------------------------------------------------------------------------------------------
// Addressing
// ---------------------------------------------------------------------------------------------

template<typename T>
inline T* index2(T *a, const CBLAS_INT *as, const npy_intp i, const npy_intp j) noexcept
{
    return a + i * as[0] + j * as[1];
}

template<typename T>
inline T* index1(T *a, const CBLAS_INT *as, const npy_intp i) noexcept
{
    return a + i * as[0];
}

template<typename T>
inline T* row(T *a, const CBLAS_INT *as, const npy_intp i) noexcept
{
    return a + i * as[0];
}

template<typename T>
inline T* col(T *a, const CBLAS_INT *as, const npy_intp j) noexcept
{
    return a + j * as[1];
}


// ---------------------------------------------------------------------------------------------
// Scalar helpers
// ---------------------------------------------------------------------------------------------

/// Complex conjugate of @p x, of type T also for real T (std::conj of a real is a std::complex).
template<typename T>
inline T conj_scalar(const T x) noexcept
{
    if constexpr (is_complex_v<T>) { return std::conj(x); } else { return x; }
}

/// Square root of the real part of @p x, taken in double precision, as a value of type T.
template<typename T>
inline T sqrt_real_part(const T x) noexcept
{
    return static_cast<real_of_t<T>>(std::sqrt(static_cast<double>(std::real(x))));
}

/// Whether the real part of @p x is less than the real part of @p y.
template<typename T>
inline bool real_less(const T x, const T y) noexcept
{
    return std::real(x) < std::real(y);
}

/// Whether the real part of @p x is less than or equal to the real part of @p y.
template<typename T>
inline bool real_less_equal(const T x, const T y) noexcept
{
    return std::real(x) <= std::real(y);
}

/**
 * @brief Conjugate a strided vector in place; no-op for real T.
 *
 * @param n   Length.
 * @param x   First element.
 * @param xs  Pointer to the element stride of @p x.
 */
template<typename T>
inline void conj_vector(const CBLAS_INT n, T *x, const CBLAS_INT *xs) noexcept
{
    if constexpr (is_complex_v<T>) {
        for (CBLAS_INT j = 0; j < n; j++) {
            *index1(x, xs, j) = std::conj(*index1(x, xs, j));
        }
    }
}

/**
 * @brief Conjugate a strided m-by-n matrix in place; no-op for real T.
 *
 * @param m   Rows.
 * @param n   Columns.
 * @param x   First element.
 * @param xs  Element strides of @p x.
 */
template<typename T>
inline void conj_matrix(const CBLAS_INT m, const CBLAS_INT n, T *x, const CBLAS_INT *xs) noexcept
{
    if constexpr (is_complex_v<T>) {
        for (CBLAS_INT i = 0; i < m; i++) {
            for (CBLAS_INT j = 0; j < n; j++) {
                *index2(x, xs, i, j) = std::conj(*index2(x, xs, i, j));
            }
        }
    }
}


// ---------------------------------------------------------------------------------------------
// BLAS/LAPACK calls whose real and complex flavors differ
// ---------------------------------------------------------------------------------------------

/**
 * @brief Generate a plane rotation with ?lartg, in the style of BLAS ?rotg.
 *
 * On return `*a` holds r and `*b` is zero. For complex T the cosine is stored as a complex
 * number with zero imaginary part.
 *
 * @param a  First component f; receives r.
 * @param b  Second component g; receives zero.
 * @param c  Receives the cosine.
 * @param s  Receives the sine.
 */
template<typename T>
inline void lartg(T *a, T *b, T *c, T *s) noexcept
{
    T g;
    if constexpr (is_complex_v<T>) {
        *c = T(0);
        lapack::lartg(*a, *b, reinterpret_cast<real_of_t<T> *>(c), s, &g);
    } else {
        lapack::lartg(*a, *b, c, s, &g);
    }
    *a = g;
    *b = T(0);
}

/**
 * @brief Apply a plane rotation: BLAS ?rot for real T, LAPACK ?rot (real cosine, complex sine)
 *        for complex T.
 *
 * @param n     Length of the vectors.
 * @param x     First vector.
 * @param incx  Element stride of @p x.
 * @param y     Second vector.
 * @param incy  Element stride of @p y.
 * @param c     Cosine; only its real part is used.
 * @param s     Sine.
 */
template<typename T>
inline void rot(const CBLAS_INT n, T *x, const CBLAS_INT incx, T *y, const CBLAS_INT incy, const T c, const T s) noexcept
{
    if constexpr (is_complex_v<T>) {
        lapack::rot(n, x, incx, y, incy, std::real(c), s);
    } else {
        blas::rot(n, x, incx, y, incy, c, s);
    }
}

/// Rank-1 update a += alpha x y^T: ?ger for real T, ?geru (no conjugation) for complex T.
template<typename T>
inline void ger(const CBLAS_INT m, const CBLAS_INT n, const T alpha, T *x, const CBLAS_INT incx, T *y, const CBLAS_INT incy, T *a, const CBLAS_INT lda) noexcept
{
    if constexpr (is_complex_v<T>) {
        blas::geru(m, n, alpha, x, incx, y, incy, a, lda);
    } else {
        blas::ger(m, n, alpha, x, incx, y, incy, a, lda);
    }
}

/// Apply the Q of ?geqrf: ?ormqr for real T, ?unmqr for complex T. Returns LAPACK's info.
template<typename T>
inline CBLAS_INT ormqr(const char side, const char trans, const CBLAS_INT m, const CBLAS_INT n, const CBLAS_INT k, T *a, const CBLAS_INT lda, T *tau, T *c, const CBLAS_INT ldc, T *work, const CBLAS_INT lwork) noexcept
{
    CBLAS_INT info = 0;
    if constexpr (is_complex_v<T>) {
        lapack::unmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, &info);
    } else {
        lapack::ormqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, &info);
    }
    return info;
}

/// ?geqrf; returns LAPACK's info.
template<typename T>
inline CBLAS_INT geqrf(const CBLAS_INT m, const CBLAS_INT n, T *a, const CBLAS_INT lda, T *tau, T *work, const CBLAS_INT lwork) noexcept
{
    CBLAS_INT info;
    lapack::geqrf(m, n, a, lda, tau, work, lwork, &info);
    return info;
}

/// Name of the ?ormqr/?unmqr routine for T, without its s/d/c/z prefix.
template<typename T>
constexpr const char* ormqr_name() noexcept { return is_complex_v<T> ? "unmqr" : "ormqr"; }


// ---------------------------------------------------------------------------------------------
// QR update kernels
// ---------------------------------------------------------------------------------------------

/**
 * @brief Write the unit vector e_j as a combination of the columns of q and a unit vector
 *        orthogonal to them.
 *
 * @param m     Rows of q; at least 2.
 * @param n     Columns of q.
 * @param q     m-by-n matrix with orthonormal columns, F- or C-contiguous.
 * @param qs    Element strides of @p q.
 * @param qisF  @p q is F-contiguous (else C-contiguous).
 * @param j     Index of the unit vector.
 * @param u     Vector of length m, zero on entry; receives the orthogonal unit vector.
 * @param s     Vector of length 2n + 1; s[0:n+1] receives the coefficients and the norm.
 * @return true on success; false if e_j lies in the span of q or a zero norm was found.
 */
template<typename T>
bool reorthx(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, const bool qisF, const CBLAS_INT j, T *u, T *s) noexcept
{
    const CBLAS_INT ss = 1;
    const T inv_root2 = T(0.70710678118654752440);   // 1/sqrt(2)
    T wnorm, wpnorm;

    // u starts out as the jth basis vector.
    u[j] = T(1);

    // s = Q.T.dot(u) = jth row of Q.
    blas::copy(n, row(q, qs, j), qs[1], s, 1);
    conj_vector(n, s, &ss);

    // make u be the part of u that is not in span(q), i.e. u -= q.dot(s)
    if (qisF) {
        blas::gemv('N', m, n, T(-1), q, qs[1], s, 1, T(1), u, 1);
    } else {
        blas::gemv('T', n, m, T(-1), q, n, s, 1, T(1), u, 1);
    }
    wnorm = blas::nrm2(m, u, 1);

    if (real_less(inv_root2, wnorm)) {
        blas::scal(m, T(1) / wnorm, u, 1);
        s[n] = wnorm;
        return true;
    }

    // if the above check failed, try one reorthogonalization
    if (qisF) {
        blas::gemv(is_complex_v<T> ? 'C' : 'T', m, n, T(1), q, qs[1], u, 1, T(0), s + n, 1);
        blas::gemv('N', m, n, T(-1), q, qs[1], s + n, 1, T(1), u, 1);
    } else {
        if constexpr (!is_complex_v<T>) {
            blas::gemv('N', n, m, T(1), q, n, u, 1, T(0), s + n, 1);
        } else {
            conj_vector(m, u, &ss);
            blas::gemv('N', n, m, T(1), q, n, u, 1, T(0), s + n, 1);
            conj_vector(m, u, &ss);
            conj_vector(n, s + n, &ss);
        }
        blas::gemv('T', n, m, T(-1), q, n, s + n, 1, T(1), u, 1);
    }
    wpnorm = blas::nrm2(m, u, 1);

    if (real_less(wpnorm, wnorm * inv_root2)) { // u lies in span(q)
        blas::scal(m, T(0), u, 1);
        blas::axpy(n, T(1), s, 1, s + n, 1);
        s[n] = T(0);
        return false;
    }

    if (wpnorm == T(0)) { return false; }
    blas::scal(m, T(1) / wpnorm, u, 1);
    blas::axpy(n, T(1), s, 1, s + n, 1);
    s[n] = wpnorm;
    return true;
}


/**
 * @brief Given an m-by-n matrix q with orthonormal columns and a vector u, find s, a unit vector
 *        w orthogonal to the columns of q and a scalar p with u = q s + p w.
 *
 * @param m      Rows of q.
 * @param n      Columns of q.
 * @param q      Matrix with orthonormal columns, dense F- or C-contiguous.
 * @param qisF   @p q is F-contiguous (else C-contiguous).
 * @param u      Vector of length m; receives w.
 * @param us     Element strides of @p u (us[0] is used).
 * @param s      Vector of length 2n + 1; s[0:n+1] receives [s; p].
 * @param RCOND  Lower bound for the reciprocal condition number of [q, u/||u||]; receives the
 *               reciprocal condition number found.
 * @return 0 on success or if u is zero, 1 if u lies in the span of q, 2 if the reciprocal
 *         condition number is below @p RCOND.
 */
template<typename T>
CBLAS_INT reorth(const CBLAS_INT m, const CBLAS_INT n, T *q, const bool qisF, T *u, const CBLAS_INT *us, T *s, T *RCOND) noexcept
{
    const CBLAS_INT ss = 1;
    const T inv_root2 = T(0.70710678118654752440);   // 1/sqrt(2)
    T unorm, snorm, wnorm, wpnorm, sigma_max, sigma_min, rc;

    // normalize u
    unorm = blas::nrm2(m, u, us[0]);
    if (unorm == T(0)) { return 0; }
    blas::scal(m, T(1) / unorm, u, us[0]);

    // decompose u into q's columns.
    if (qisF) {
        blas::gemv(is_complex_v<T> ? 'C' : 'T', m, n, T(1), q, m, u, us[0], T(0), s, 1);
    } else {
        if constexpr (!is_complex_v<T>) {
            blas::gemv('N', n, m, T(1), q, n, u, us[0], T(0), s, 1);
        } else {
            conj_vector(m, u, us);
            blas::gemv('N', n, m, T(1), q, n, u, us[0], T(0), s, 1);
            conj_vector(m, u, us);
            conj_vector(n, s, &ss);
        }
    }

    // sigma_max is the largest singular value of q augmented with u/unorm
    snorm = blas::nrm2(n, s, 1);
    sigma_max = sqrt_real_part(T(1) + snorm);

    // make u be the part of u that is not in span(q), i.e. u -= q.dot(s)
    if (qisF) {
        blas::gemv('N', m, n, T(-1), q, m, s, 1, T(1), u, us[0]);
    } else {
        blas::gemv('T', n, m, T(-1), q, n, s, 1, T(1), u, us[0]);
    }
    wnorm = blas::nrm2(m, u, us[0]);

    // sigma_min is the smallest singular value of q augmented with u/unorm;
    // the others are 1, since q is orthonormal.
    sigma_min = wnorm / sigma_max;
    rc = sigma_min / sigma_max;

    // check the conditioning of the problem.
    if (real_less(rc, *RCOND)) {
        *RCOND = rc;
        return 2;
    }
    *RCOND = rc;

    if (real_less(inv_root2, wnorm)) {
        blas::scal(m, T(1) / wnorm, u, us[0]);
        blas::scal(n, unorm, s, 1);
        s[n] = unorm * wnorm;
        return 0;
    }

    // u does not yet contain the orthogonal vector; one reorthogonalization is enough (Reichel).
    if (qisF) {
        blas::gemv(is_complex_v<T> ? 'C' : 'T', m, n, T(1), q, m, u, us[0], T(0), s + n, 1);
        blas::gemv('N', m, n, T(-1), q, m, s + n, 1, T(1), u, us[0]);
    } else {
        if constexpr (!is_complex_v<T>) {
            blas::gemv('N', n, m, T(1), q, n, u, us[0], T(0), s + n, 1);
        } else {
            conj_vector(m, u, us);
            blas::gemv('N', n, m, T(1), q, n, u, us[0], T(0), s + n, 1);
            conj_vector(m, u, us);
            conj_vector(n, s + n, &ss);
        }
        blas::gemv('T', n, m, T(-1), q, n, s + n, 1, T(1), u, us[0]);
    }

    wpnorm = blas::nrm2(m, u, us[0]);

    if (real_less_equal(wpnorm, wnorm * inv_root2)) { // u lies in span(q)
        blas::scal(m, T(0), u, us[0]);
        blas::axpy(n, T(1), s, 1, s + n, 1);
        blas::scal(n, unorm, s, 1);
        s[n] = T(0);
        return 1;
    }

    blas::scal(m, T(1) / wpnorm, u, us[0]);
    blas::axpy(n, T(1), s, 1, s + n, 1);
    blas::scal(n, unorm, s, 1);
    s[n] = wpnorm * unorm;
    return 0;
}


/**
 * @brief Reduce an upper Hessenberg matrix r to upper triangular form from column k on with
 *        Givens rotations, applying them to q. Full and economic decompositions.
 *
 * @param m   Rows of q and r.
 * @param n   Columns of r.
 * @param q   m-by-m (full) or m-by-n (economic) matrix.
 * @param qs  Element strides of @p q.
 * @param r   Upper Hessenberg matrix.
 * @param rs  Element strides of @p r.
 * @param k   First column to reduce.
 */
template<typename T>
void hessenberg_qr(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k) noexcept
{
    T c, s;
    const CBLAS_INT limit = std::min(m - 1, n);

    for (CBLAS_INT j = k; j < limit; j++) {
        lartg(index2(r, rs, j, j), index2(r, rs, j + 1, j), &c, &s);

        // update the rest of r
        if (j + 1 < m) {
            rot(n - j - 1, index2(r, rs, j, j + 1), rs[1], index2(r, rs, j + 1, j + 1), rs[1], c, s);
        }

        // update q
        rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(s));
    }
}


/**
 * @brief Reduce r to upper triangular form by eliminating its lower p subdiagonals from column k
 *        on with Householder reflectors, applying them to q. Full and economic decompositions.
 *
 * @param m     Rows of q.
 * @param o     Columns of q and rows of r.
 * @param n     Columns of r.
 * @param q     m-by-o matrix, F-contiguous.
 * @param qs    Element strides of @p q.
 * @param r     o-by-n matrix, F-contiguous.
 * @param rs    Element strides of @p r.
 * @param k     First column to reduce.
 * @param p     Number of subdiagonals.
 * @param work  Workspace of at least max(m, n) elements.
 */
template<typename T>
void p_subdiag_qr(const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k, const CBLAS_INT p, T *work) noexcept
{
    T tau, rjj;
    const CBLAS_INT limit = std::min(m - 1, n);

    // R now has p subdiagonal values to be removed starting from col k.
    for (CBLAS_INT j = k; j < limit; j++) {
        // length of the reflector
        const CBLAS_INT last = std::min(p + 1, o - j);
        rjj = *index2(r, rs, j, j);
        lapack::larfg(last, &rjj, index2(r, rs, j + 1, j), rs[0], &tau);
        *index2(r, rs, j, j) = T(1);

        // apply the reflector to r if necessary
        if (j + 1 < n) {
            lapack::larf('L', last, n - j - 1, index2(r, rs, j, j), rs[0], conj_scalar(tau), index2(r, rs, j, j + 1), rs[1], work);
        }

        // apply the reflector to q
        lapack::larf('R', m, last, index2(r, rs, j, j), rs[0], tau, index2(q, qs, 0, j), qs[1], work);

        // rezero the householder vector we no longer need.
        std::fill_n(index2(r, rs, j + 1, j), last - 1, T(0));

        // restore the rjj element
        *index2(r, rs, j, j) = rjj;
    }
}


/**
 * @brief Delete p_eco rows of an economic decomposition, then p_full more as a full one.
 *
 * @param m       Rows of q.
 * @param n       Columns of q and the order of r.
 * @param q       m-by-n matrix, dense F- or C-contiguous.
 * @param qs      Element strides of @p q.
 * @param qisF    @p q is F-contiguous (else C-contiguous).
 * @param r       n-by-n matrix.
 * @param rs      Element strides of @p r.
 * @param k       First row to delete.
 * @param p_eco   Rows deleted with the economic algorithm.
 * @param p_full  Rows deleted afterwards with the full algorithm.
 * @return 1 on success, 0 if the reorthogonalization failed.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
CBLAS_INT thin_qr_row_delete(CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, const bool qisF, T *r, const CBLAS_INT *rs, const CBLAS_INT k, const CBLAS_INT p_eco, const CBLAS_INT p_full);

template<typename T>
void qr_block_row_delete(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k, const CBLAS_INT p) noexcept;

template<typename T>
CBLAS_INT thin_qr_row_delete(CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, const bool qisF, T *r, const CBLAS_INT *rs, const CBLAS_INT k, const CBLAS_INT p_eco, const CBLAS_INT p_full)
{
    T c, sn, min_row_norm, row_norm;
    CBLAS_INT argmin_row_norm;
    const std::uint64_t usize = (std::uint64_t)m + 3 * (std::uint64_t)n + 1;
    const CBLAS_INT us[2] = {1, 0};
    const CBLAS_INT ss[2] = {1, 0};

    auto buffer = alloc_workspace<T>(usize);
    T *u = buffer.get();
    T *s = u + m;

    for (CBLAS_INT i = 0; i < p_eco; i++) {
        std::fill_n(u, usize, T(0));
        // permute q such that row k is the last row.
        if (k != m - 1) {
            for (CBLAS_INT j = k; j < m - 1; j++) {
                blas::swap(n, row(q, qs, j), qs[1], row(q, qs, j + 1), qs[1]);
            }
        }

        if (!reorthx(m, n, q, qs, qisF, m - 1, u, s)) {
            // this basis vector lies in span(q). s[:n+1] is still usable but a vector into
            // null(q) is needed: try the row of q with the smallest norm (Daniel, p785).
            min_row_norm = blas::nrm2(n, row(q, qs, 0), qs[1]);
            argmin_row_norm = 0;
            for (CBLAS_INT j = 1; j < m; j++) {
                row_norm = blas::nrm2(n, row(q, qs, j), qs[1]);
                if (real_less(row_norm, min_row_norm)) {
                    min_row_norm = row_norm;
                    argmin_row_norm = j;
                }
            }
            std::fill_n(u, m, T(0));
            if (!reorthx(m, n, q, qs, qisF, argmin_row_norm, u, s)) {
                return 0;
            }
            s[n] = T(0);
        }

        std::fill_n(s + 2 * n, n, T(0));

        for (CBLAS_INT j = n - 1; j > -1; j--) {
            lartg(index1(s, ss, n), index1(s, ss, j), &c, &sn);
            rot(n - j, index1(s + 2 * n, ss, j), ss[0], index2(r, rs, j, j), rs[1], c, sn);
            rot(m - 1, u, us[0], col(q, qs, j), qs[0], c, conj_scalar(sn));
        }
        m -= 1;
    }

    if (p_full) {
        qr_block_row_delete(m, n, q, qs, r, rs, k, p_full);
    }
    return 1;
}


/**
 * @brief Delete p rows of a full decomposition, starting at row k.
 *
 * @param m   Order of q and rows of r.
 * @param n   Columns of r.
 * @param q   m-by-m matrix.
 * @param qs  Element strides of @p q.
 * @param r   m-by-n matrix.
 * @param rs  Element strides of @p r.
 * @param k   First row to delete.
 * @param p   Number of rows.
 */
template<typename T>
void qr_block_row_delete(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k, const CBLAS_INT p) noexcept
{
    T c, s;

    if (k != 0) {
        for (CBLAS_INT j = k; j > 0; j--) {
            blas::swap(m, row(q, qs, j + p - 1), qs[1], row(q, qs, j - 1), qs[1]);
        }
    }

    // W is the block of rows to be removed from q, has shape (p, m)
    T *W = q;
    const CBLAS_INT *ws = qs;

    for (CBLAS_INT j = 0; j < p; j++) {
        conj_vector(m, row(W, ws, j), &ws[1]);
    }

    for (CBLAS_INT i = 0; i < p; i++) {
        for (CBLAS_INT j = m - 2; j > i - 1; j--) {
            lartg(index2(W, ws, i, j), index2(W, ws, i, j + 1), &c, &s);

            // update W
            if (i + 1 < p) {
                rot(p - i - 1, index2(W, ws, i + 1, j), ws[0], index2(W, ws, i + 1, j + 1), ws[0], c, s);
            }

            // update r if there is a nonzero row.
            if (j - i < n) {
                rot(n - j + i, index2(r, rs, j, j - i), rs[1], index2(r, rs, j + 1, j - i), rs[1], c, s);
            }

            // update q
            rot(m - p, index2(q, qs, p, j), qs[0], index2(q, qs, p, j + 1), qs[0], c, conj_scalar(s));
        }
    }
}


/**
 * @brief Delete column k; full (q is m-by-m, r m-by-n) and economic (q m-by-n, r n-by-n).
 *
 * @param m   Rows of q.
 * @param o   Columns of q and rows of r.
 * @param n   Columns of r.
 * @param q   m-by-o matrix.
 * @param qs  Element strides of @p q.
 * @param r   o-by-n matrix.
 * @param rs  Element strides of @p r.
 * @param k   Column to delete.
 */
template<typename T>
void qr_col_delete(const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k) noexcept
{
    const CBLAS_INT limit = std::min(o, n);

    for (CBLAS_INT j = k; j < n - 1; j++) {
        blas::copy(limit, col(r, rs, j + 1), rs[0], col(r, rs, j), rs[0]);
    }

    hessenberg_qr(m, n - 1, q, qs, r, rs, k);
}


/**
 * @brief Delete p columns starting at column k; full and economic decompositions.
 *
 * @param m   Rows of q.
 * @param o   Columns of q and rows of r.
 * @param n   Columns of r.
 * @param q   m-by-o matrix, F-contiguous.
 * @param qs  Element strides of @p q.
 * @param r   o-by-n matrix, F-contiguous.
 * @param rs  Element strides of @p r.
 * @param k   First column to delete.
 * @param p   Number of columns.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
void qr_block_col_delete(const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k, const CBLAS_INT p)
{
    const CBLAS_INT limit = std::min(o, n);
    auto work = alloc_workspace<T>(std::max(m, n));

    // move the columns to removed to the end
    for (CBLAS_INT j = k; j < n - p; j++) {
        blas::copy(limit, col(r, rs, j + p), rs[0], col(r, rs, j), rs[0]);
    }

    p_subdiag_qr(m, o, n - p, q, qs, r, rs, k, p, work.get());
}


/**
 * @brief Insert one row into an economic decomposition.
 *
 * @param m   Rows of q after the insertion.
 * @param n   Order of r.
 * @param q   m-by-(n+1) matrix: the old q padded with a zero row and column and a 1 at (m-1, n).
 * @param qs  Element strides of @p q.
 * @param r   n-by-n matrix.
 * @param rs  Element strides of @p r.
 * @param u   The new row, addressed with the stride us[0].
 * @param us  Element strides of @p u.
 * @param k   Index of the new row.
 */
template<typename T>
void thin_qr_row_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, T *u, const CBLAS_INT *us, const CBLAS_INT k) noexcept
{
    T c, s;

    for (CBLAS_INT j = 0; j < n; j++) {
        lartg(index2(r, rs, j, j), index1(u, us, j), &c, &s);
        if (j + 1 < n) {
            rot(n - j - 1, index2(r, rs, j, j + 1), rs[1], index1(u, us, j + 1), us[0], c, s);
        }
        rot(m, col(q, qs, j), qs[0], col(q, qs, n), qs[0], c, conj_scalar(s));
    }

    // permute q
    for (CBLAS_INT j = m - 1; j > k; j--) {
        blas::swap(n, row(q, qs, j), qs[1], row(q, qs, j - 1), qs[1]);
    }
}


/**
 * @brief Insert one row into a full decomposition.
 *
 * @param m   Order of q and rows of r after the insertion; the new row is the last row of r.
 * @param n   Columns of r.
 * @param q   m-by-m matrix: the old q padded with a zero row and column and a 1 at (m-1, m-1).
 * @param qs  Element strides of @p q.
 * @param r   m-by-n matrix.
 * @param rs  Element strides of @p r.
 * @param k   Index of the new row.
 */
template<typename T>
void qr_row_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k) noexcept
{
    T c, s;
    const CBLAS_INT limit = std::min(m - 1, n);

    for (CBLAS_INT j = 0; j < limit; j++) {
        lartg(index2(r, rs, j, j), index2(r, rs, m - 1, j), &c, &s);
        rot(n - j - 1, index2(r, rs, j, j + 1), rs[1], index2(r, rs, m - 1, j + 1), rs[1], c, s);
        rot(m, col(q, qs, j), qs[0], col(q, qs, m - 1), qs[0], c, conj_scalar(s));
    }

    // permute q
    for (CBLAS_INT j = m - 1; j > k; j--) {
        blas::swap(m, row(q, qs, j), qs[1], row(q, qs, j - 1), qs[1]);
    }
}


/**
 * @brief Insert p rows into an economic decomposition with Householder reflectors.
 *
 * @param m   Rows of q after the insertion.
 * @param n   Order of r.
 * @param q   m-by-(n+p) matrix, F-contiguous: the old q padded with p zero rows and columns and
 *            an identity block.
 * @param qs  Element strides of @p q.
 * @param r   n-by-n matrix.
 * @param rs  Element strides of @p r.
 * @param u   p-by-n matrix of the new rows, F-contiguous.
 * @param us  Element strides of @p u.
 * @param k   Index of the first new row.
 * @param p   Number of rows.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
void thin_qr_block_row_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, T *u, const CBLAS_INT *us, const CBLAS_INT k, const CBLAS_INT p)
{
    T rjj, tau;
    auto buffer = alloc_workspace<T>(m);
    T *work = buffer.get();

    for (CBLAS_INT j = 0; j < n; j++) {
        rjj = *index2(r, rs, j, j);
        lapack::larfg(p + 1, &rjj, col(u, us, j), us[0], &tau);

        // apply the reflector by hand instead of calling larf: it acts on a stack of r atop u,
        // which are separate arrays, and it is always p+1 long rather than up to n+p.
        if (j + 1 < n) {
            blas::copy(n - j - 1, index2(r, rs, j, j + 1), rs[1], work, 1);
            conj_vector(p, col(u, us, j), &us[0]);
            blas::gemv('T', p, n - j - 1, T(1), index2(u, us, 0, j + 1), p, col(u, us, j), us[0], T(1), work, 1);
            conj_vector(p, col(u, us, j), &us[0]);
            ger(p, n - j - 1, -conj_scalar(tau), col(u, us, j), us[0], work, 1, index2(u, us, 0, j + 1), p);
            blas::axpy(n - j - 1, -conj_scalar(tau), work, 1, index2(r, rs, j, j + 1), rs[1]);
        }
        *index2(r, rs, j, j) = rjj;

        // now apply this reflector to q
        blas::copy(m, col(q, qs, j), qs[0], work, 1);
        blas::gemv('N', m, p, T(1), index2(q, qs, 0, n), m, col(u, us, j), us[0], T(1), work, 1);
        conj_vector(p, col(u, us, j), &us[0]);
        ger(m, p, -tau, work, 1, col(u, us, j), us[0], index2(q, qs, 0, n), m);
        blas::axpy(m, -tau, work, 1, col(q, qs, j), qs[0]);
    }

    // permute the rows of q, columnwise since q is F-contiguous
    if (k != m - p) {
        for (CBLAS_INT j = 0; j < n; j++) {
            blas::copy(m - k, index2(q, qs, k, j), qs[0], work, 1);
            blas::copy(p, work + (m - k - p), 1, index2(q, qs, k, j), qs[0]);
            blas::copy(m - k - p, work, 1, index2(q, qs, k + p, j), qs[0]);
        }
    }
}


/**
 * @brief Insert p rows into a full decomposition with Householder reflectors.
 *
 * @param m   Order of q and rows of r after the insertion; the new rows are the last p rows of r.
 * @param n   Columns of r.
 * @param q   m-by-m matrix, F-contiguous: the old q padded with p zero rows and columns and an
 *            identity block.
 * @param qs  Element strides of @p q.
 * @param r   m-by-n matrix, F-contiguous.
 * @param rs  Element strides of @p r.
 * @param k   Index of the first new row.
 * @param p   Number of rows.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
void qr_block_row_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k, const CBLAS_INT p)
{
    T rjj, tau;
    // for tall or square + rows this is n, for fat + rows the new m
    const CBLAS_INT limit = std::min(m, n);
    auto buffer = alloc_workspace<T>(std::max(m, n));
    T *work = buffer.get();

    for (CBLAS_INT j = 0; j < limit; j++) {
        rjj = *index2(r, rs, j, j);
        const CBLAS_INT hlen = m - j;
        lapack::larfg(hlen, &rjj, index2(r, rs, j + 1, j), rs[0], &tau);
        *index2(r, rs, j, j) = T(1);
        if (j + 1 < n) {
            lapack::larf('L', hlen, n - j - 1, index2(r, rs, j, j), rs[0], conj_scalar(tau), index2(r, rs, j, j + 1), rs[1], work);
        }
        lapack::larf('R', m, hlen, index2(r, rs, j, j), rs[0], tau, index2(q, qs, 0, j), qs[1], work);
        std::fill_n(index2(r, rs, j, j), hlen, T(0));
        *index2(r, rs, j, j) = rjj;
    }

    // permute the rows, columnwise since q is F-contiguous
    if (k != m - p) {
        for (CBLAS_INT j = 0; j < m; j++) {
            blas::copy(m - k, index2(q, qs, k, j), qs[0], work, 1);
            blas::copy(p, work + (m - k - p), 1, index2(q, qs, k, j), qs[0]);
            blas::copy(m - k - p, work, 1, index2(q, qs, k + p, j), qs[0]);
        }
    }
}


/**
 * @brief Insert p columns into a full decomposition, starting at column k.
 *
 * On entry the new columns of r hold q^H u.
 *
 * @param m     Order of q and rows of r.
 * @param n     Columns of r after the insertion.
 * @param q     m-by-m matrix, F-contiguous if m >= n.
 * @param qs    Element strides of @p q.
 * @param r     m-by-n matrix, F-contiguous if m >= n.
 * @param rs    Element strides of @p r.
 * @param k     Index of the first new column.
 * @param p     Number of columns.
 * @return An error status if ?geqrf, ?ormqr/?unmqr or the workspace size fails, else ok.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
BatchStatus qr_block_col_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k, const CBLAS_INT p)
{
    T c, s;
    T *tau = nullptr;
    CBLAS_INT info;

    if (m >= n) {
        // First zero the lower part of the new columns using a qr.

        // query the workspace; tau points at something to keep new MKL working.
        tau = &c;
        info = geqrf(m - n + p, p, index2(r, rs, n - p, k), m, tau, &c, -1);
        if (info < 0) { return {BatchCode::lapack_error, "geqrf", info}; }
        info = ormqr('R', 'N', m, m - (n - p), p, index2(r, rs, n - p, k), m, tau, index2(q, qs, 0, n - p), m, &s, -1);
        if (info < 0) { return {BatchCode::lapack_error, ormqr_name<T>(), info}; }

        // one allocation, so use the larger
        int64_t size_c = 0, size_s = 0;
        const CBLAS_INT lwork_c = _calc_lwork(c, 1.0, &size_c);
        const CBLAS_INT lwork_s = _calc_lwork(s, 1.0, &size_s);
        if (lwork_c < 0) { return {BatchCode::too_large, "geqrf", size_c}; }
        if (lwork_s < 0) { return {BatchCode::too_large, ormqr_name<T>(), size_s}; }
        const CBLAS_INT lwork = std::max(lwork_c, lwork_s);

        // workspace + tau
        auto buffer = alloc_workspace<T>((std::uint64_t)lwork + std::min(m - n + p, p));
        T *work = buffer.get();
        tau = work + lwork;

        // qr
        info = geqrf(m - n + p, p, index2(r, rs, n - p, k), m, tau, work, lwork);
        if (info < 0) { return {BatchCode::lapack_error, "geqrf", info}; }

        // apply the Q from this small qr to the last (m-(n-p)) columns of q.
        info = ormqr('R', 'N', m, m - (n - p), p, index2(r, rs, n - p, k), m, tau, index2(q, qs, 0, n - p), m, work, lwork);
        if (info < 0) { return {BatchCode::lapack_error, ormqr_name<T>(), info}; }

        // zero the reflectors; r is F-contiguous
        for (CBLAS_INT j = 0; j < p; j++) {
            std::fill_n(index2(r, rs, n - p + 1 + j, k + j), m - (n - p + 1 + j), T(0));
        }

        // the rest of the columns are eliminated with rotations.
        for (CBLAS_INT i = 0; i < p; i++) {
            for (CBLAS_INT j = n - p + i - 1; j > k + i - 1; j--) {
                lartg(index2(r, rs, j, k + i), index2(r, rs, j + 1, k + i), &c, &s);
                if (j + 1 < n) {
                    rot(n - k - i - 1, index2(r, rs, j, k + i + 1), rs[1], index2(r, rs, j + 1, k + i + 1), rs[1], c, s);
                }
                rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(s));
            }
        }
    } else {
        // only Givens rotations in this case.
        for (CBLAS_INT i = 0; i < p; i++) {
            for (CBLAS_INT j = m - 2; j > k + i - 1; j--) {
                lartg(index2(r, rs, j, k + i), index2(r, rs, j + 1, k + i), &c, &s);
                if (j + 1 < n) {
                    rot(n - k - i - 1, index2(r, rs, j, k + i + 1), rs[1], index2(r, rs, j + 1, k + i + 1), rs[1], c, s);
                }
                rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(s));
            }
        }
    }
    return {};
}


/**
 * @brief Insert p_eco columns into an economic decomposition, then p_full more as a full one.
 *
 * @param m       Rows of q.
 * @param n       Order of r before the insertion.
 * @param q       m-by-(n+p_eco) matrix, F-contiguous: the old q padded with zero columns.
 * @param qs      Element strides of @p q.
 * @param r       (n+p_eco)-by-(n+p_eco+p_full) matrix, F-contiguous: the old r with zero columns
 *                at k..k+p_eco+p_full-1 and zero rows at the bottom.
 * @param rs      Element strides of @p r.
 * @param u       m-by-(p_eco+p_full) matrix (or a vector) of the new columns; F-contiguous if
 *                p_full > 0. Normalized in place.
 * @param us      Element strides of @p u.
 * @param k       Index of the first new column.
 * @param p_eco   Columns inserted with the economic algorithm.
 * @param p_full  Columns inserted afterwards with the full algorithm.
 * @param rcond   Lower bound for the reciprocal condition number of q augmented with u/||u||;
 *                receives the condition number found when it is below the bound.
 * @return 0 on success, 2 if a column of u lies (nearly) in the span of q.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
CBLAS_INT thin_qr_col_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, T *u, const CBLAS_INT *us, const CBLAS_INT k, const CBLAS_INT p_eco, const CBLAS_INT p_full, T *rcond)
{
    T c, sn, rc;
    const char TC = is_complex_v<T> ? 'C' : 'T';

    // On entry q has been padded with columns of zeros and r with columns and rows of zeros:
    // the new columns of r are k..k+p, the new rows at the bottom. m and n refer to the size of
    // the original system.
    auto buffer = alloc_workspace<T>(2 * ((std::uint64_t)n + p_eco));
    T *s = buffer.get();

    for (CBLAS_INT j = 0; j < p_eco; j++) {
        rc = *rcond;
        const CBLAS_INT info = reorth(m, n + j, q, true, col(u, us, j), us, s, &rc);
        if (info == 2) {
            *rcond = std::real(rc);
            return info;
        }
        blas::copy(m, col(u, us, j), us[0], col(q, qs, n + j), qs[0]);
        blas::copy(n + j + 1, s, 1, col(r, rs, k + j), rs[0]);

        for (CBLAS_INT i = n - 2 + 1; i > k - 1; i--) {
            lartg(index2(r, rs, i + j, k + j), index2(r, rs, i + j + 1, k + j), &c, &sn);
            rot(n - i, index2(r, rs, i + j, i + p_eco + p_full), rs[1], index2(r, rs, i + j + 1, i + p_eco + p_full), rs[1], c, sn);
            rot(m, col(q, qs, i + j), qs[0], col(q, qs, i + j + 1), qs[0], c, conj_scalar(sn));
        }
    }

    if (p_full > 0) {
        // u is F-contiguous here.
        blas::gemm(TC, 'N', m, p_full, m, T(1), q, m, col(u, us, p_eco), m, T(0), col(r, rs, k + p_eco), m);
        // n + p_eco + p_full > m, so only the Givens branch runs and no LAPACK call can fail.
        (void)qr_block_col_insert(m, n + p_eco + p_full, q, qs, r, rs, k + p_eco, p_full);
    }

    return 0;
}


/**
 * @brief Insert one column into a full decomposition, at column k.
 *
 * On entry column k of r holds q^H u.
 *
 * @param m   Order of q and rows of r.
 * @param n   Columns of r after the insertion.
 * @param q   m-by-m matrix.
 * @param qs  Element strides of @p q.
 * @param r   m-by-n matrix.
 * @param rs  Element strides of @p r.
 * @param k   Index of the new column.
 */
template<typename T>
void qr_col_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, const CBLAS_INT k) noexcept
{
    T c, s;

    for (CBLAS_INT j = m - 2; j > k - 1; j--) {
        lartg(index2(r, rs, j, k), index2(r, rs, j + 1, k), &c, &s);

        // update r if j is a nonzero row
        if (j + 1 < n) {
            rot(n - j - 1, index2(r, rs, j, j + 1), rs[1], index2(r, rs, j + 1, j + 1), rs[1], c, s);
        }

        // update the columns of q
        rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(s));
    }
}


/**
 * @brief Rank-1 update of an economic decomposition: q r + u v^H.
 *
 * @param m     Rows of q.
 * @param n     Columns of q and the order of r.
 * @param q     m-by-n matrix, dense F- or C-contiguous.
 * @param qs    Element strides of @p q.
 * @param qisF  @p q is F-contiguous (else C-contiguous).
 * @param r     n-by-n matrix.
 * @param rs    Element strides of @p r.
 * @param u     Vector of length m; overwritten.
 * @param us    Element strides of @p u.
 * @param v     Vector of length n; conjugated in place.
 * @param vs    Element strides of @p v.
 * @param s     Work vector of at least 2n + 1 elements.
 * @param ss    Element strides of @p s.
 */
template<typename T>
void thin_qr_rank_1_update(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, const bool qisF, T *r, const CBLAS_INT *rs, T *u, const CBLAS_INT *us, T *v, const CBLAS_INT *vs, T *s, const CBLAS_INT *ss) noexcept
{
    T c, sn, rlast, t;
    T rcond = T(0);

    (void)reorth(m, n, q, qisF, u, us, s, &rcond);

    // reduce s with givens, using u as the n+1 column of q;
    // the first rotation is different from the others.
    lartg(index1(s, ss, n - 1), index1(s, ss, n), &c, &sn);
    t = *index2(r, rs, n - 1, n - 1);
    rlast = -t * conj_scalar(sn);
    *index2(r, rs, n - 1, n - 1) = t * c;
    rot(m, col(q, qs, n - 1), qs[0], u, us[0], c, conj_scalar(sn));

    for (CBLAS_INT j = n - 2; j > -1; j--) {
        lartg(index1(s, ss, j), index1(s, ss, j + 1), &c, &sn);
        rot(n - j, index2(r, rs, j, j), rs[1], index2(r, rs, j + 1, j), rs[1], c, sn);
        rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(sn));
    }

    // add v to the first row of r
    conj_vector(n, v, vs);
    blas::axpy(n, s[0], v, vs[0], row(r, rs, 0), rs[1]);

    // now r is upper Hessenberg with the only value in the last row stored in rlast
    // (like hessenberg_qr, but this loop ends at n-1 instead of n)
    for (CBLAS_INT j = 0; j < n - 1; j++) {
        lartg(index2(r, rs, j, j), index2(r, rs, j + 1, j), &c, &sn);
        rot(n - j - 1, index2(r, rs, j, j + 1), rs[1], index2(r, rs, j + 1, j + 1), rs[1], c, sn);
        rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(sn));
    }

    // handle the extra value in rlast
    lartg(index2(r, rs, n - 1, n - 1), &rlast, &c, &sn);
    rot(m, col(q, qs, n - 1), qs[0], u, us[0], c, conj_scalar(sn));
}


/**
 * @brief Rank-p update of an economic decomposition, as p rank-1 updates.
 *
 * @param m     Rows of q.
 * @param n     Columns of q and the order of r.
 * @param p     Rank of the update.
 * @param q     m-by-n matrix, dense F- or C-contiguous.
 * @param qs    Element strides of @p q.
 * @param qisF  @p q is F-contiguous (else C-contiguous).
 * @param r     n-by-n matrix.
 * @param rs    Element strides of @p r.
 * @param u     m-by-p matrix; overwritten.
 * @param us    Element strides of @p u.
 * @param v     n-by-p matrix; conjugated in place.
 * @param vs    Element strides of @p v.
 * @param s     Work vector of at least 2n + 1 elements.
 * @param ss    Element strides of @p s.
 */
template<typename T>
void thin_qr_rank_p_update(const CBLAS_INT m, const CBLAS_INT n, const CBLAS_INT p, T *q, const CBLAS_INT *qs, const bool qisF, T *r, const CBLAS_INT *rs, T *u, const CBLAS_INT *us, T *v, const CBLAS_INT *vs, T *s, const CBLAS_INT *ss) noexcept
{
    for (CBLAS_INT j = 0; j < p; j++) {
        thin_qr_rank_1_update(m, n, q, qs, qisF, r, rs, col(u, us, j), us, col(v, vs, j), vs, s, ss);
    }
}


/**
 * @brief Rank-1 update of a full decomposition, given q^H u rather than u.
 *
 * @param m   Order of q and rows of r.
 * @param n   Columns of r.
 * @param q   m-by-m matrix.
 * @param qs  Element strides of @p q.
 * @param r   m-by-n matrix.
 * @param rs  Element strides of @p r.
 * @param u   q^H u, a vector of length m; overwritten.
 * @param us  Element strides of @p u.
 * @param v   Vector of length n; conjugated in place.
 * @param vs  Element strides of @p v.
 */
template<typename T>
void qr_rank_1_update(const CBLAS_INT m, const CBLAS_INT n, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, T *u, const CBLAS_INT *us, T *v, const CBLAS_INT *vs) noexcept
{
    T c, s;

    // Reduce u to a scalar times e_1 with Givens rotations, applying them to r. Adding v scaled
    // by that scalar to the first row of r leaves r upper Hessenberg, which is then reduced.
    for (CBLAS_INT j = m - 2; j > -1; j--) {
        lartg(index1(u, us, j), index1(u, us, j + 1), &c, &s);

        // update jth and (j+1)th rows of r.
        if (n - j > 0) {
            rot(n - j, index2(r, rs, j, j), rs[1], index2(r, rs, j + 1, j), rs[1], c, s);
        }

        // update jth and (j+1)th cols of q.
        rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(s));
    }

    // add v to the first row
    conj_vector(n, v, vs);
    blas::axpy(n, u[0], v, vs[0], row(r, rs, 0), rs[1]);

    // return to q, r form
    hessenberg_qr(m, n, q, qs, r, rs, 0);
}


/**
 * @brief Rank-p update of a full decomposition, given q^H u rather than u.
 *
 * @param m   Order of q and rows of r.
 * @param n   Columns of r.
 * @param p   Rank of the update.
 * @param q   m-by-m matrix, F-contiguous.
 * @param qs  Element strides of @p q.
 * @param r   m-by-n matrix, F-contiguous.
 * @param rs  Element strides of @p r.
 * @param u   q^H u, an m-by-p F-contiguous matrix; overwritten.
 * @param us  Element strides of @p u.
 * @param v   p-by-n F-contiguous matrix v^T; conjugated and overwritten.
 * @param vs  Element strides of @p v.
 * @return An error status if ?geqrf, ?ormqr/?unmqr or the workspace size fails, else ok.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
BatchStatus qr_rank_p_update(const CBLAS_INT m, const CBLAS_INT n, const CBLAS_INT p, T *q, const CBLAS_INT *qs, T *r, const CBLAS_INT *rs, T *u, const CBLAS_INT *us, T *v, const CBLAS_INT *vs)
{
    T c, s;
    T *tau = nullptr;
    CBLAS_INT info;
    Workspace<T> buffer;
    T *work = nullptr;

    if (m > n) {
        // query the workspace; p_subdiag_qr below needs m elements, which is also the minimum
        // of ?ormqr. tau points at something to keep new MKL working.
        tau = &c;
        info = geqrf(m - n, p, index2(u, us, n, 0), m, tau, &c, -1);
        if (info < 0) { return {BatchCode::lapack_error, "geqrf", info}; }
        info = ormqr('R', 'N', m, m - n, p, index2(u, us, n, 0), m, tau, index2(q, qs, 0, n), m, &s, -1);
        if (info < 0) { return {BatchCode::lapack_error, ormqr_name<T>(), info}; }

        // one allocation, so use the larger
        int64_t size_c = 0, size_s = 0;
        const CBLAS_INT lwork_c = _calc_lwork(c, 1.0, &size_c);
        const CBLAS_INT lwork_s = _calc_lwork(s, 1.0, &size_s);
        if (lwork_c < 0) { return {BatchCode::too_large, "geqrf", size_c}; }
        if (lwork_s < 0) { return {BatchCode::too_large, ormqr_name<T>(), size_s}; }
        const CBLAS_INT lwork = std::max(lwork_c, lwork_s);

        // workspace + tau
        buffer = alloc_workspace<T>((std::uint64_t)lwork + std::min(m - n, p));
        work = buffer.get();
        tau = work + lwork;

        // qr
        info = geqrf(m - n, p, index2(u, us, n, 0), m, tau, work, lwork);
        if (info < 0) { return {BatchCode::lapack_error, "geqrf", info}; }

        // apply the Q from this small qr to the last (m-n) columns of q.
        info = ormqr('R', 'N', m, m - n, p, index2(u, us, n, 0), m, tau, index2(q, qs, 0, n), m, work, lwork);
        if (info < 0) { return {BatchCode::lapack_error, ormqr_name<T>(), info}; }

        // reduce u the rest of the way to upper triangular using givens.
        for (CBLAS_INT i = 0; i < p; i++) {
            for (CBLAS_INT j = n + i - 1; j > i - 1; j--) {
                lartg(index2(u, us, j, i), index2(u, us, j + 1, i), &c, &s);
                if (p - i - 1 != 0) {
                    rot(p - i - 1, index2(u, us, j, i + 1), us[1], index2(u, us, j + 1, i + 1), us[1], c, s);
                }
                rot(n, row(r, rs, j), rs[1], row(r, rs, j + 1), rs[1], c, s);
                rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(s));
            }
        }
    } else {
        // m == n or m < n: reduce u to upper triangular using givens.
        for (CBLAS_INT i = 0; i < p; i++) {
            for (CBLAS_INT j = m - 2; j > i - 1; j--) {
                lartg(index2(u, us, j, i), index2(u, us, j + 1, i), &c, &s);
                if (p - i - 1 != 0) {
                    rot(p - i - 1, index2(u, us, j, i + 1), us[1], index2(u, us, j + 1, i + 1), us[1], c, s);
                }
                rot(n, row(r, rs, j), rs[1], row(r, rs, j + 1), rs[1], c, s);
                rot(m, col(q, qs, j), qs[0], col(q, qs, j + 1), qs[0], c, conj_scalar(s));
            }
        }

        buffer = alloc_workspace<T>(n);
        work = buffer.get();
    }

    // now form U V^H and add it to R; this fills in no more of R than is already filled.
    conj_matrix(p, n, v, vs);
    blas::trmm('L', 'U', 'N', 'N', p, n, T(1), u, m, v, p);

    for (CBLAS_INT j = 0; j < p; j++) {
        blas::axpy(n, T(1), row(v, vs, j), vs[1], row(r, rs, j), rs[1]);
    }

    // now r has p subdiagonals, eliminate them with reflectors.
    p_subdiag_qr(m, m, n, q, qs, r, rs, 0, p, work);

    return {};
}


/**
 * @brief Write q^H u into the columns k, k+1, ... of qTu.
 *
 * @param m         Order of q.
 * @param n         Columns of q (equal to m).
 * @param q         Matrix, dense F- or C-contiguous.
 * @param q_is_f    @p q is F-contiguous (else C-contiguous).
 * @param u         Vector of length m or m-by-p matrix; conjugated in place if @p q is
 *                  C-contiguous and T is complex.
 * @param us        Element strides of @p u.
 * @param p         Columns of @p u; 0 for a vector.
 * @param u_is_f    A matrix @p u is F-contiguous (else C-contiguous).
 * @param ldu       Leading dimension of a matrix @p u.
 * @param qTu       Output matrix, or a vector for a vector @p u; an output matrix is
 *                  F-contiguous with leading dimension m.
 * @param qTus      Element strides of @p qTu.
 * @param k         First output column.
 */
template<typename T>
void form_qTu(const CBLAS_INT m, const CBLAS_INT n, T *q, const bool q_is_f, T *u, const CBLAS_INT *us, const CBLAS_INT p, const bool u_is_f, const CBLAS_INT ldu, T *qTu, const CBLAS_INT *qTus, const CBLAS_INT k) noexcept
{
    const char utrans = u_is_f ? 'N' : 'T';
    if (q_is_f) {
        if (p == 0) {
            blas::gemv(is_complex_v<T> ? 'C' : 'T', m, n, T(1), q, m, u, us[0], T(0), col(qTu, qTus, k), qTus[0]);
        } else {
            blas::gemm(is_complex_v<T> ? 'C' : 'T', utrans, m, p, m, T(1), q, m, u, ldu, T(0), col(qTu, qTus, k), m);
        }
    } else {
        if (p == 0) {
            conj_vector(m, u, us);
            blas::gemv('N', m, n, T(1), q, n, u, us[0], T(0), col(qTu, qTus, k), qTus[0]);
            conj_vector(m, col(qTu, qTus, k), qTus);
        } else {
            conj_matrix(m, p, u, us);
            blas::gemm('N', utrans, m, p, m, T(1), q, n, u, ldu, T(0), col(qTu, qTus, k), m);
            conj_matrix(m, p, col(qTu, qTus, k), qTus);
        }
    }
}

}  // namespace qr_update_detail


// ---------------------------------------------------------------------------------------------
// Slice loops
// ---------------------------------------------------------------------------------------------

/**
 * @brief Pointer to the slice @p idx of an operand.
 *
 * @param op     The operand.
 * @param idx    Slice index in C order over the batch dimensions.
 * @param nbatch Number of batch dimensions.
 * @param bshape Batch shape.
 * @return Pointer to the first element of the slice.
 */
template<typename T>
inline T* qr_update_slice(const QRUpdateOperand &op, const npy_intp idx, const int nbatch, const npy_intp *bshape)
{
    // compute_slice_ptr reads the first ndim - 2 entries of the shape and the strides
    return compute_slice_ptr<T>(idx, op.data, nbatch + 2, bshape, op.strides);
}


/**
 * @brief Slice loop of `qr_delete`.
 *
 * The operands are checked by the caller: Q is m-by-o, R is o-by-n, the layouts are those
 * required by the kernel and every k is within range.
 *
 * @param kernel   The kernel to run.
 * @param Q        Q, overwritten.
 * @param R        R, overwritten.
 * @param k        First row or column to delete, one per slice.
 * @param p        Number of rows or columns.
 * @param p_eco    ROW_THIN: rows deleted with the economic algorithm.
 * @param qisF     ROW_THIN: Q is F-contiguous (else C-contiguous).
 * @param nbatch   Number of batch dimensions.
 * @param bshape   Batch shape.
 * @param outer    Number of slices.
 * @param failed   Receives the first slice whose reorthogonalization failed, or -1.
 * @return ok, or the failure of the call.
 */
template<typename T>
BatchStatus
_qr_delete(const QRDeleteKernel kernel, const QRUpdateOperand &Q, const QRUpdateOperand &R, const int64_t *k, const CBLAS_INT p, const CBLAS_INT p_eco, const bool qisF, const int nbatch, const npy_intp *bshape, const npy_intp outer, npy_intp *failed)
{
    using namespace qr_update_detail;
    const CBLAS_INT m = (CBLAS_INT)Q.rows, o = (CBLAS_INT)Q.cols, n = (CBLAS_INT)R.cols;
    *failed = -1;

    for (npy_intp idx = 0; idx < outer; idx++) {
        T *q = qr_update_slice<T>(Q, idx, nbatch, bshape);
        T *r = qr_update_slice<T>(R, idx, nbatch, bshape);
        const CBLAS_INT kk = (CBLAS_INT)k[idx];

        switch (kernel) {
            case QRDeleteKernel::ROW_THIN:
                if (thin_qr_row_delete(m, n, q, Q.s, qisF, r, R.s, kk, p_eco, p - p_eco) != 1) {
                    *failed = idx;
                    return {};
                }
                break;
            case QRDeleteKernel::ROW_FULL:
                qr_block_row_delete(m, n, q, Q.s, r, R.s, kk, p);
                break;
            case QRDeleteKernel::COL:
                qr_col_delete(m, o, n, q, Q.s, r, R.s, kk);
                break;
            case QRDeleteKernel::COL_BLOCK:
                qr_block_col_delete(m, o, n, q, Q.s, r, R.s, kk, p);
                break;
        }
    }
    return {};
}


/**
 * @brief Slice loop of `qr_insert`.
 *
 * The operands are checked by the caller, including the layouts required by the kernel and
 * the range of every k.
 *
 * @param kernel   The kernel to run.
 * @param Q        Q of the result: the padded Q, or for COL_FULL[_BLOCK] the Q to update.
 * @param Qform    COL_FULL[_BLOCK]: the Q whose conjugate transpose multiplies u, F- or
 *                 C-contiguous; Q itself or an F-contiguous copy of it. Else unused.
 * @param R        R of the result, overwritten.
 * @param u        The new rows or columns; unused for ROW_FULL[_BLOCK].
 * @param k        Index of the first new row or column, one per slice.
 * @param p        Number of rows or columns.
 * @param p_eco    COL_THIN: columns inserted with the economic algorithm.
 * @param rcond    COL_THIN: lower bound for the reciprocal condition number.
 * @param nbatch   Number of batch dimensions.
 * @param bshape   Batch shape.
 * @param outer    Number of slices.
 * @param failed   COL_THIN: receives the first slice whose condition number is below rcond, or -1.
 * @param rc_found COL_THIN: receives that condition number.
 * @return ok, or the failure of the call.
 */
template<typename T>
BatchStatus
_qr_insert(const QRInsertKernel kernel, const QRUpdateOperand &Q, const QRUpdateOperand &Qform, const QRUpdateOperand &R, const QRUpdateOperand &u, const int64_t *k, const CBLAS_INT p, const CBLAS_INT p_eco, const double rcond, const int nbatch, const npy_intp *bshape, const npy_intp outer, npy_intp *failed, double *rc_found)
{
    using namespace qr_update_detail;
    *failed = -1;
    *rc_found = 0.0;

    for (npy_intp idx = 0; idx < outer; idx++) {
        T *q = qr_update_slice<T>(Q, idx, nbatch, bshape);
        T *r = qr_update_slice<T>(R, idx, nbatch, bshape);
        const CBLAS_INT kk = (CBLAS_INT)k[idx];

        switch (kernel) {
            case QRInsertKernel::ROW_THIN: {
                // q is (m+1)-by-(n+1), r is n-by-n
                T *uu = qr_update_slice<T>(u, idx, nbatch, bshape);
                thin_qr_row_insert((CBLAS_INT)Q.rows, (CBLAS_INT)R.cols, q, Q.s, r, R.s, uu, u.s, kk);
                break;
            }
            case QRInsertKernel::ROW_THIN_BLOCK: {
                // q is (m+p)-by-(n+p), r is n-by-n, u is p-by-n
                T *uu = qr_update_slice<T>(u, idx, nbatch, bshape);
                thin_qr_block_row_insert((CBLAS_INT)Q.rows, (CBLAS_INT)R.cols, q, Q.s, r, R.s, uu, u.s, kk, p);
                break;
            }
            case QRInsertKernel::ROW_FULL:
                qr_row_insert((CBLAS_INT)Q.rows, (CBLAS_INT)R.cols, q, Q.s, r, R.s, kk);
                break;
            case QRInsertKernel::ROW_FULL_BLOCK:
                qr_block_row_insert((CBLAS_INT)Q.rows, (CBLAS_INT)R.cols, q, Q.s, r, R.s, kk, p);
                break;
            case QRInsertKernel::COL_THIN: {
                // q is m-by-(n+p_eco), r is (n+p_eco)-by-(n+p)
                T *uu = qr_update_slice<T>(u, idx, nbatch, bshape);
                T rc = T(static_cast<real_of_t<T>>(rcond));
                const CBLAS_INT n = (CBLAS_INT)R.cols - p;
                if (thin_qr_col_insert((CBLAS_INT)Q.rows, n, q, Q.s, r, R.s, uu, u.s, kk, p_eco, p - p_eco, &rc) == 2) {
                    *failed = idx;
                    *rc_found = static_cast<double>(std::real(rc));
                    return {};
                }
                break;
            }
            case QRInsertKernel::COL_FULL:
            case QRInsertKernel::COL_FULL_BLOCK: {
                // r is m-by-(n+p) and F-contiguous, u is m or m-by-p
                const CBLAS_INT m = (CBLAS_INT)Q.rows;
                T *qf = qr_update_slice<T>(Qform, idx, nbatch, bshape);
                T *uu = qr_update_slice<T>(u, idx, nbatch, bshape);
                const bool qf_is_f = Qform.f_contiguous;
                const bool u_is_f = u.is_vector || u.f_contiguous;
                const CBLAS_INT ldu = u.is_vector ? 0 : (u_is_f ? (CBLAS_INT)u.rows : (CBLAS_INT)u.cols);
                form_qTu(m, (CBLAS_INT)Qform.cols, qf, qf_is_f, uu, u.s, u.is_vector ? 0 : (CBLAS_INT)u.cols, u_is_f, ldu, r, R.s, kk);
                if (kernel == QRInsertKernel::COL_FULL) {
                    qr_col_insert(m, (CBLAS_INT)R.cols, q, Q.s, r, R.s, kk);
                } else {
                    BatchStatus st = qr_block_col_insert(m, (CBLAS_INT)R.cols, q, Q.s, r, R.s, kk, p);
                    if (st.code != BatchCode::ok) { return st; }
                }
                break;
            }
        }
    }
    return {};
}


/**
 * @brief Slice loop of `qr_update`.
 *
 * The operands are checked by the caller, including the layouts required by the kernel.
 *
 * @param kernel   The kernel to run.
 * @param Q        Q, overwritten (read only for FORM_QTU).
 * @param R        R, overwritten; unused for FORM_QTU.
 * @param u        u (m or m-by-p), overwritten.
 * @param v        THIN_*, FULL_RANK_1: v (n or n-by-p); FULL_RANK_P: v^T (p-by-n). Conjugated.
 * @param aux      THIN_*: the zeroed work vector s of 2n elements; FULL_*, FORM_QTU: the zeroed
 *                 output q^H u, shaped like u.
 * @param qisF     THIN_*: Q is F-contiguous (else C-contiguous).
 * @param nbatch   Number of batch dimensions.
 * @param bshape   Batch shape.
 * @param outer    Number of slices.
 * @return ok, or the failure of the call.
 */
template<typename T>
BatchStatus
_qr_update(const QRUpdateKernel kernel, const QRUpdateOperand &Q, const QRUpdateOperand &R, const QRUpdateOperand &u, const QRUpdateOperand &v, const QRUpdateOperand &aux, const bool qisF, const int nbatch, const npy_intp *bshape, const npy_intp outer)
{
    using namespace qr_update_detail;
    const CBLAS_INT m = (CBLAS_INT)Q.rows;

    for (npy_intp idx = 0; idx < outer; idx++) {
        T *q = qr_update_slice<T>(Q, idx, nbatch, bshape);
        T *uu = qr_update_slice<T>(u, idx, nbatch, bshape);
        T *a = qr_update_slice<T>(aux, idx, nbatch, bshape);

        if (kernel == QRUpdateKernel::FORM_QTU || kernel == QRUpdateKernel::FULL_RANK_1 || kernel == QRUpdateKernel::FULL_RANK_P) {
            const bool q_is_f = Q.f_contiguous;
            const bool u_is_f = u.is_vector || u.f_contiguous;
            const CBLAS_INT ldu = u.is_vector ? 0 : (u_is_f ? (CBLAS_INT)u.rows : (CBLAS_INT)u.cols);
            form_qTu(m, (CBLAS_INT)Q.cols, q, q_is_f, uu, u.s, u.is_vector ? 0 : (CBLAS_INT)u.cols, u_is_f, ldu, a, aux.s, 0);
            if (kernel == QRUpdateKernel::FORM_QTU) { continue; }
        }

        T *r = qr_update_slice<T>(R, idx, nbatch, bshape);
        T *vv = qr_update_slice<T>(v, idx, nbatch, bshape);
        const CBLAS_INT n = (CBLAS_INT)R.cols;

        switch (kernel) {
            case QRUpdateKernel::THIN_RANK_1:
                thin_qr_rank_1_update(m, n, q, Q.s, qisF, r, R.s, uu, u.s, vv, v.s, a, aux.s);
                break;
            case QRUpdateKernel::THIN_RANK_P:
                thin_qr_rank_p_update(m, n, (CBLAS_INT)u.cols, q, Q.s, qisF, r, R.s, uu, u.s, vv, v.s, a, aux.s);
                break;
            case QRUpdateKernel::FULL_RANK_1:
                qr_rank_1_update(m, n, q, Q.s, r, R.s, a, aux.s, vv, v.s);
                break;
            case QRUpdateKernel::FULL_RANK_P: {
                BatchStatus st = qr_rank_p_update(m, n, (CBLAS_INT)u.cols, q, Q.s, r, R.s, a, aux.s, vv, v.s);
                if (st.code != BatchCode::ok) { return st; }
                break;
            }
            case QRUpdateKernel::FORM_QTU:
                break;
        }
    }
    return {};
}

} // namespace sp_linalg

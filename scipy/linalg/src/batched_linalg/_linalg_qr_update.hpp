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
 * A matrix `a` comes with its element strides `as`, npy_intp so that offsets are computed in 64
 * bits: element (i, j) is `a[i*as[0] + j*as[1]]`. Every matrix is contiguous in one of two
 * layouts: F, strides {1, ld}, or C, strides {ld, 1} with ld > 1; a matrix with one row or one
 * column has F strides. A stride is 1 or a dimension, so it also fits the CBLAS_INT leading
 * dimension or increment of a BLAS or LAPACK routine, which is always taken from the strides; a
 * C-ordered matrix is passed as its F-ordered transpose. A row or column of a matrix is passed as
 * the address of its first element and an element stride, as in BLAS. Vector operands and
 * workspaces are contiguous.
 * Scalars that the algorithms keep as norms or cosines have the element type T, also for complex
 * T, so that every BLAS and LAPACK routine receives the same arguments for every element type.
 */
#pragma once

namespace sp_linalg {

namespace qr_update_detail {

// ---------------------------------------------------------------------------------------------
// Scalar helpers
// ---------------------------------------------------------------------------------------------

/// Complex conjugate of @p x, of type T also for real T (std::conj of a real is a std::complex).
template<typename T>
inline T conj_scalar(const T x) noexcept
{
    if constexpr (is_complex_v<T>) { return std::conj(x); } else { return x; }
}


/**
 * @brief Conjugate a strided vector in place; no-op for real T.
 *
 * @param n     Length.
 * @param x     First element.
 * @param incx  Element stride of @p x.
 */
template<typename T>
inline void conj_vector(const CBLAS_INT n, T *x, const CBLAS_INT incx) noexcept
{
    if constexpr (is_complex_v<T>) {
        for (npy_intp j = 0; j < n; j++) {
            x[j * incx] = std::conj(x[j * incx]);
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
inline void conj_matrix(const CBLAS_INT m, const CBLAS_INT n, T *x, const npy_intp *xs) noexcept
{
    if constexpr (is_complex_v<T>) {
        for (CBLAS_INT i = 0; i < m; i++) {
            for (CBLAS_INT j = 0; j < n; j++) {
                x[i*xs[0] + j*xs[1]] = std::conj(x[i*xs[0] + j*xs[1]]);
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
        real_of_t<T> cr;
        lapack::lartg(*a, *b, &cr, s, &g);
        *c = T(cr);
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
// Products with a matrix in either layout
// ---------------------------------------------------------------------------------------------

/// Whether a matrix with element strides @p as has F strides {1, ld}; otherwise C strides {ld, 1}.
inline bool f_layout(const npy_intp *as) noexcept { return as[0] == 1; }

/**
 * @brief y = alpha q x + beta y.
 *
 * @param m, n   Rows and columns of q.
 * @param alpha  Scale of the product.
 * @param q      Matrix in either layout.
 * @param qs     Element strides of @p q.
 * @param x      Vector of length n.
 * @param incx   Element stride of @p x.
 * @param beta   Scale of @p y.
 * @param y      Vector of length m.
 * @param incy   Element stride of @p y.
 */
template<typename T>
inline void gemv_n(const CBLAS_INT m, const CBLAS_INT n, const T alpha, T *q, const npy_intp *qs, T *x, const CBLAS_INT incx, const T beta, T *y, const CBLAS_INT incy) noexcept
{
    if (f_layout(qs)) {
        blas::gemv('N', m, n, alpha, q, qs[1], x, incx, beta, y, incy);
    } else {
        blas::gemv('T', n, m, alpha, q, qs[0], x, incx, beta, y, incy);
    }
}

/**
 * @brief y = q^H x.
 *
 * @param m, n  Rows and columns of q.
 * @param q     Matrix in either layout.
 * @param qs    Element strides of @p q.
 * @param x     Vector of length m; conjugated and restored for a complex C-ordered q.
 * @param incx  Element stride of @p x.
 * @param y     Vector of length n.
 * @param incy  Element stride of @p y.
 */
template<typename T>
inline void gemv_h(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *x, const CBLAS_INT incx, T *y, const CBLAS_INT incy) noexcept
{
    if (f_layout(qs)) {
        blas::gemv(is_complex_v<T> ? 'C' : 'T', m, n, T(1), q, qs[1], x, incx, T(0), y, incy);
        return;
    }
    // q^T is F-ordered, and q^H x = conj(q^T conj(x))
    conj_vector(m, x, incx);
    blas::gemv('N', n, m, T(1), q, qs[0], x, incx, T(0), y, incy);
    conj_vector(m, x, incx);
    conj_vector(n, y, incy);
}

/**
 * @brief Multiply the m-by-nq matrix q from the right by the Q of ?geqrf, or query the workspace.
 *
 * @param m, nq   Rows and columns of q.
 * @param k       Number of reflectors.
 * @param a       The reflectors as returned by ?geqrf, F-ordered.
 * @param lda     Leading dimension of @p a.
 * @param tau     Scalar factors of the reflectors.
 * @param q       Matrix in either layout; overwritten with q Q.
 * @param qs      Element strides of @p q.
 * @param work    Workspace, or the receiver of the optimal size if @p lwork is -1.
 * @param lwork   Size of @p work, or -1.
 * @return LAPACK's info.
 */
template<typename T>
inline CBLAS_INT ormqr_right(const CBLAS_INT m, const CBLAS_INT nq, const CBLAS_INT k, T *a, const CBLAS_INT lda, T *tau, T *q, const npy_intp *qs, T *work, const CBLAS_INT lwork) noexcept
{
    if (f_layout(qs)) {
        return ormqr('R', 'N', m, nq, k, a, lda, tau, q, qs[1], work, lwork);
    }
    // a C-ordered q is the F-ordered q^T in memory, so updating q^T in place updates q, and
    // (q Q)^T = Q^T q^T = conj(Q^H conj(q^T))
    const bool conj = is_complex_v<T> && lwork != -1;
    if (conj) { conj_matrix(m, nq, q, qs); }
    const CBLAS_INT info = ormqr('L', is_complex_v<T> ? 'C' : 'T', nq, m, k, a, lda, tau, q, qs[0], work, lwork);
    if (conj) { conj_matrix(m, nq, q, qs); }
    return info;
}


// ---------------------------------------------------------------------------------------------
// QR update kernels
// ---------------------------------------------------------------------------------------------

/**
 * @brief Write the unit vector e_j as a combination of the columns of q and a unit vector
 *        orthogonal to them.
 *
 * @param m     Rows of q; at least 2.
 * @param n     Columns of q.
 * @param q     m-by-n matrix with orthonormal columns, in either layout.
 * @param qs    Element strides of @p q.
 * @param j     Index of the unit vector.
 * @param u     Vector of length m, zero on entry; receives the orthogonal unit vector.
 * @param s     Vector of length 2n + 1; s[0:n+1] receives the coefficients and the norm.
 * @return true on success; false if e_j lies in the span of q or a zero norm was found.
 */
template<typename T>
bool reorthx(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, const CBLAS_INT j, T *u, T *s) noexcept
{
    const T inv_root2 = T(0.70710678118654752440);   // 1/sqrt(2)
    T wnorm, wpnorm;

    // u starts out as the jth basis vector.
    u[j] = T(1);

    // s = Q.T.dot(u) = jth row of Q.
    blas::copy(n, &q[j*qs[0]], qs[1], s, 1);
    conj_vector(n, s, 1);

    // make u be the part of u that is not in span(q), i.e. u -= q.dot(s)
    gemv_n(m, n, T(-1), q, qs, s, 1, T(1), u, 1);
    wnorm = blas::nrm2(m, u, 1);

    if (std::real(inv_root2) < std::real(wnorm)) {
        blas::scal(m, T(1) / wnorm, u, 1);
        s[n] = wnorm;
        return true;
    }

    // if the above check failed, try one reorthogonalization. Its coefficients go to s[n:2n]
    // and are added to those of the first pass below.
    gemv_h(m, n, q, qs, u, 1, &s[n], 1);
    gemv_n(m, n, T(-1), q, qs, &s[n], 1, T(1), u, 1);
    wpnorm = blas::nrm2(m, u, 1);

    if (std::real(wpnorm) < std::real(wnorm * inv_root2)) { // u lies in span(q)
        blas::scal(m, T(0), u, 1);
        blas::axpy(n, T(1), &s[n], 1, s, 1);
        s[n] = T(0);
        return false;
    }

    if (wpnorm == T(0)) { return false; }
    blas::scal(m, T(1) / wpnorm, u, 1);
    blas::axpy(n, T(1), &s[n], 1, s, 1);
    s[n] = wpnorm;
    return true;
}


/**
 * @brief Find a unit vector orthogonal to the columns of q, from the unit vector e_j of the row of
 *        q with the smallest norm (Daniel, p785).
 *
 * @param m     Rows of q; at least 2.
 * @param n     Columns of q; fewer than m.
 * @param q     m-by-n matrix with orthonormal columns, in either layout.
 * @param qs    Element strides of @p q.
 * @param u     Vector of length m, zero on entry; receives the unit vector.
 * @param work  Workspace of 2n + 1 elements.
 * @return true on success; false if the reorthogonalization failed.
 */
template<typename T>
bool orthogonal_unit_vector(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *u, T *work) noexcept
{
    real_of_t<T> min_row_norm = blas::nrm2(n, q, qs[1]);
    CBLAS_INT argmin_row_norm = 0;
    for (CBLAS_INT j = 1; j < m; j++) {
        const real_of_t<T> row_norm = blas::nrm2(n, &q[j*qs[0]], qs[1]);
        if (row_norm < min_row_norm) {
            min_row_norm = row_norm;
            argmin_row_norm = j;
        }
    }
    return reorthx(m, n, q, qs, argmin_row_norm, u, work);
}


/**
 * @brief Given an m-by-n matrix q with orthonormal columns and a vector u, find s, a unit vector
 *        w orthogonal to the columns of q and a scalar p with u = q s + p w.
 *
 * @param m      Rows of q.
 * @param n      Columns of q.
 * @param q      Matrix with orthonormal columns, in either layout.
 * @param qs     Element strides of @p q.
 * @param u      Vector of length m; receives w, or zero if u lies in the span of q.
 * @param s      Vector of length 2n + 1; s[0:n+1] receives [s; p].
 * @param RCOND  Lower bound for the reciprocal condition number of [q, u/||u||]; receives the
 *               reciprocal condition number found, 0 if u is zero.
 * @return 0 on success, 1 if u lies in the span of q (a zero u included), 2 if the reciprocal
 *         condition number is below @p RCOND.
 */
template<typename T>
CBLAS_INT reorth(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *u, T *s, T *RCOND) noexcept
{
    const T inv_root2 = T(0.70710678118654752440);   // 1/sqrt(2)
    T unorm, snorm, wnorm, wpnorm, sigma_max, sigma_min, rc;

    // normalize u; a zero u is q 0 + 0 w for any w, and ill-conditioned for a positive RCOND
    unorm = blas::nrm2(m, u, 1);
    if (unorm == T(0)) {
        std::fill_n(s, n + 1, T(0));
        const bool below = 0 < std::real(*RCOND);
        *RCOND = T(0);
        return below ? 2 : 1;
    }
    blas::scal(m, T(1) / unorm, u, 1);

    // decompose u into q's columns.
    gemv_h(m, n, q, qs, u, 1, s, 1);

    // The singular values of [q, v], with v = u/unorm and s = q^H v, are the square roots of the
    // eigenvalues of its Gram matrix [[I, s], [s^H, 1]]: 1 (n - 1 times) and 1 +- ||s||. So
    // sigma_max = sqrt(1 + ||s||) and sigma_min = sqrt(1 - ||s||) = ||w|| / sigma_max, where
    // w = v - q s has ||w||^2 = 1 - ||s||^2; the last form avoids the cancellation in 1 - ||s||.
    snorm = blas::nrm2(n, s, 1);
    sigma_max = static_cast<real_of_t<T>>(std::sqrt(static_cast<double>(std::real(T(1) + snorm))));   // in double precision

    // make u be the part of u that is not in span(q), i.e. u -= q.dot(s)
    gemv_n(m, n, T(-1), q, qs, s, 1, T(1), u, 1);
    wnorm = blas::nrm2(m, u, 1);

    // sigma_min = ||w|| / sigma_max, see above
    sigma_min = wnorm / sigma_max;
    rc = sigma_min / sigma_max;

    // check the conditioning of the problem.
    if (std::real(rc) < std::real(*RCOND)) {
        *RCOND = rc;
        return 2;
    }
    *RCOND = rc;

    if (std::real(inv_root2) < std::real(wnorm)) {
        blas::scal(m, T(1) / wnorm, u, 1);
        blas::scal(n, unorm, s, 1);
        s[n] = unorm * wnorm;
        return 0;
    }

    // u does not yet contain the orthogonal vector; one reorthogonalization is enough (Reichel).
    // Its coefficients go to s[n:2n] and are added to those of the first pass below.
    gemv_h(m, n, q, qs, u, 1, &s[n], 1);
    gemv_n(m, n, T(-1), q, qs, &s[n], 1, T(1), u, 1);

    wpnorm = blas::nrm2(m, u, 1);

    if (std::real(wpnorm) <= std::real(wnorm * inv_root2)) { // u lies in span(q)
        blas::scal(m, T(0), u, 1);
        blas::axpy(n, T(1), &s[n], 1, s, 1);
        blas::scal(n, unorm, s, 1);
        s[n] = T(0);
        return 1;
    }

    blas::scal(m, T(1) / wpnorm, u, 1);
    blas::axpy(n, T(1), &s[n], 1, s, 1);
    blas::scal(n, unorm, s, 1);
    s[n] = wpnorm * unorm;
    return 0;
}


/**
 * @brief Reduce an upper Hessenberg matrix r to upper triangular form from column k on with
 *        Givens rotations, applying them to q. Full and economic decompositions.
 *
 * The rotations act on rows of r and columns of q, which are strided vectors in either layout,
 * so no code depends on the layout. p_subdiag_qr has such code because ?larf takes a matrix.
 *
 * @param m   Rows of q.
 * @param n   Columns of r.
 * @param q   m-by-m (full) or m-by-(n + 1) (economic) matrix.
 * @param qs  Element strides of @p q.
 * @param r   Upper Hessenberg matrix with as many rows as q has columns.
 * @param rs  Element strides of @p r.
 * @param k   First column to reduce.
 */
template<typename T>
void hessenberg_qr(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k) noexcept
{
    T c, s;
    const CBLAS_INT limit = std::min(m - 1, n);

    for (CBLAS_INT j = k; j < limit; j++) {
        lartg(&r[j*rs[0] + j*rs[1]], &r[(j + 1)*rs[0] + j*rs[1]], &c, &s);

        // update the rest of r
        if (j + 1 < n) {
            rot(n - j - 1, &r[j*rs[0] + (j + 1)*rs[1]], rs[1], &r[(j + 1)*rs[0] + (j + 1)*rs[1]], rs[1], c, s);
        }

        // update q
        rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(s));
    }
}


/**
 * @brief Reduce r to upper triangular form by eliminating its lower p subdiagonals from column k
 *        on with Householder reflectors, applying them to q. Full and economic decompositions.
 *
 * @param m     Rows of q.
 * @param o     Columns of q and rows of r.
 * @param n     Columns of r.
 * @param q     m-by-o matrix in either layout.
 * @param qs    Element strides of @p q.
 * @param r     o-by-n matrix in either layout.
 * @param rs    Element strides of @p r.
 * @param k     First column to reduce.
 * @param p     Number of subdiagonals.
 * @param work  Workspace of at least max(m, n) elements.
 */
template<typename T>
void p_subdiag_qr(const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k, const CBLAS_INT p, T *work) noexcept
{
    T tau, rjj;
    const CBLAS_INT limit = std::min(m - 1, n);
    const bool r_f_layout = f_layout(rs), q_f_layout = f_layout(qs);

    // R now has p subdiagonal values to be removed starting from col k.
    for (CBLAS_INT j = k; j < limit; j++) {
        // length of the reflector
        const CBLAS_INT last = std::min(p + 1, o - j);
        T *v = &r[j*rs[0] + j*rs[1]];
        rjj = *v;
        lapack::larfg(last, &rjj, &r[(j + 1)*rs[0] + j*rs[1]], rs[0], &tau);
        *v = T(1);

        // apply H^H to r from the left if necessary; for a C-ordered r, apply conj(H) to r^T
        // from the right, with the conjugated reflector
        if (j + 1 < n) {
            if (r_f_layout) {
                lapack::larf('L', last, n - j - 1, v, rs[0], conj_scalar(tau), &r[j*rs[0] + (j + 1)*rs[1]], rs[1], work);
            } else {
                conj_vector(last, v, rs[0]);
                lapack::larf('R', n - j - 1, last, v, rs[0], conj_scalar(tau), &r[j*rs[0] + (j + 1)*rs[1]], rs[0], work);
                conj_vector(last, v, rs[0]);
            }
        }

        // apply H to q from the right; for a C-ordered q, apply H^T to q^T from the left
        if (q_f_layout) {
            lapack::larf('R', m, last, v, rs[0], tau, &q[j*qs[1]], qs[1], work);
        } else {
            conj_vector(last, v, rs[0]);
            lapack::larf('L', last, m, v, rs[0], tau, &q[j*qs[1]], qs[0], work);
        }

        // rezero the householder vector we no longer need.
        for (CBLAS_INT i = 1; i < last; i++) { r[(j + i)*rs[0] + j*rs[1]] = T(0); }

        // restore the rjj element
        *v = rjj;
    }
}


// defined further down; thin_qr_row_delete ends with it
template<typename T>
void qr_block_row_delete(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k, const CBLAS_INT p) noexcept;


/**
 * @brief Delete p_eco rows of an economic decomposition, then p_full more as a full one.
 *
 * @param m       Rows of q.
 * @param n       Columns of q and the order of r.
 * @param q       m-by-n matrix in either layout.
 * @param qs      Element strides of @p q.
 * @param r       n-by-n matrix.
 * @param rs      Element strides of @p r.
 * @param k       First row to delete.
 * @param p_eco   Rows deleted with the economic algorithm.
 * @param p_full  Rows deleted afterwards with the full algorithm.
 * @return 1 on success, 0 if the reorthogonalization failed.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
CBLAS_INT thin_qr_row_delete(CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k, const CBLAS_INT p_eco, const CBLAS_INT p_full)
{
    T c, sn;
    const std::uint64_t usize = (std::uint64_t)m + 3 * (std::uint64_t)n + 1;

    auto buffer = alloc_workspace<T>(usize);
    T *cursor = buffer.get();
    T *u = cursor; cursor += m;
    T *s = cursor;

    for (CBLAS_INT i = 0; i < p_eco; i++) {
        std::fill_n(u, usize, T(0));
        // permute q such that row k is the last row.
        if (k != m - 1) {
            for (CBLAS_INT j = k; j < m - 1; j++) {
                blas::swap(n, &q[j*qs[0]], qs[1], &q[(j + 1)*qs[0]], qs[1]);
            }
        }

        if (!reorthx(m, n, q, qs, m - 1, u, s)) {
            // e_{m-1} lies in span(q): s[:n] holds its coefficients and p is 0, but w is still
            // needed; s[n:3n+1] is the workspace, so that s[:n] is kept
            std::fill_n(u, m, T(0));
            if (!orthogonal_unit_vector(m, n, q, qs, u, &s[n])) {
                return 0;
            }
            s[n] = T(0);
        }

        std::fill_n(&s[2 * n], n, T(0));

        for (CBLAS_INT j = n - 1; j > -1; j--) {
            lartg(&s[n], &s[j], &c, &sn);
            rot(n - j, &s[2 * n + j], 1, &r[j*rs[0] + j*rs[1]], rs[1], c, sn);
            rot(m - 1, u, 1, &q[j*qs[1]], qs[0], c, conj_scalar(sn));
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
void qr_block_row_delete(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k, const CBLAS_INT p) noexcept
{
    T c, s;

    if (k != 0) {
        for (CBLAS_INT j = k; j > 0; j--) {
            blas::swap(m, &q[(j + p - 1)*qs[0]], qs[1], &q[(j - 1)*qs[0]], qs[1]);
        }
    }

    // W is the block of rows to be removed from q, has shape (p, m)
    T *W = q;
    const npy_intp *ws = qs;

    for (CBLAS_INT j = 0; j < p; j++) {
        conj_vector(m, &W[j*ws[0]], ws[1]);
    }

    for (CBLAS_INT i = 0; i < p; i++) {
        for (CBLAS_INT j = m - 2; j > i - 1; j--) {
            lartg(&W[i*ws[0] + j*ws[1]], &W[i*ws[0] + (j + 1)*ws[1]], &c, &s);

            // update W
            if (i + 1 < p) {
                rot(p - i - 1, &W[(i + 1)*ws[0] + j*ws[1]], ws[0], &W[(i + 1)*ws[0] + (j + 1)*ws[1]], ws[0], c, s);
            }

            // update r if there is a nonzero row.
            if (j - i < n) {
                rot(n - j + i, &r[j*rs[0] + (j - i)*rs[1]], rs[1], &r[(j + 1)*rs[0] + (j - i)*rs[1]], rs[1], c, s);
            }

            // update q
            rot(m - p, &q[p*qs[0] + j*qs[1]], qs[0], &q[p*qs[0] + (j + 1)*qs[1]], qs[0], c, conj_scalar(s));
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
void qr_col_delete(const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k) noexcept
{
    const CBLAS_INT limit = std::min(o, n);

    for (CBLAS_INT j = k; j < n - 1; j++) {
        blas::copy(limit, &r[(j + 1)*rs[1]], rs[0], &r[j*rs[1]], rs[0]);
    }

    hessenberg_qr(m, n - 1, q, qs, r, rs, k);
}


/**
 * @brief Delete p columns starting at column k; full and economic decompositions.
 *
 * @param m   Rows of q.
 * @param o   Columns of q and rows of r.
 * @param n   Columns of r.
 * @param q   m-by-o matrix in either layout.
 * @param qs  Element strides of @p q.
 * @param r   o-by-n matrix in either layout.
 * @param rs  Element strides of @p r.
 * @param k   First column to delete.
 * @param p   Number of columns.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
void qr_block_col_delete(const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k, const CBLAS_INT p)
{
    const CBLAS_INT limit = std::min(o, n);
    auto work = alloc_workspace<T>(std::max(m, n));

    // shift the columns after the deleted ones p places to the left
    for (CBLAS_INT j = k; j < n - p; j++) {
        blas::copy(limit, &r[(j + p)*rs[1]], rs[0], &r[j*rs[1]], rs[0]);
    }

    p_subdiag_qr(m, o, n - p, q, qs, r, rs, k, p, work.get());
}


/**
 * @brief Insert one row into a full or economic decomposition with Givens rotations.
 *
 * The new row u is passed apart from r, as in qr_block_row_insert. For a full decomposition it
 * is the last row of the array that holds r.
 *
 * @param m     Rows of q after the insertion.
 * @param o     Rows of the old r: n if economic, m - 1 if full.
 * @param n     Columns of r.
 * @param q     m-by-(o+1) matrix: the old q padded with a zero row and column and a 1 at
 *              (m-1, o).
 * @param qs    Element strides of @p q.
 * @param r     o-by-n upper triangular matrix: the old r.
 * @param rs    Element strides of @p r.
 * @param u     The new row, a vector of length n. Receives the row of the new r below its first
 *              o rows, which is zero unless n > o.
 * @param incu  Element stride of @p u.
 * @param k     Index of the new row.
 */
template<typename T>
void qr_row_insert(const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, T *u, const npy_intp incu, const CBLAS_INT k) noexcept
{
    T c, s;
    const CBLAS_INT limit = std::min(o, n);

    for (CBLAS_INT j = 0; j < limit; j++) {
        lartg(&r[j*rs[0] + j*rs[1]], &u[j*incu], &c, &s);
        if (j + 1 < n) {
            rot(n - j - 1, &r[j*rs[0] + (j + 1)*rs[1]], rs[1], &u[(j + 1)*incu], incu, c, s);
        }
        rot(m, &q[j*qs[1]], qs[0], &q[o*qs[1]], qs[0], c, conj_scalar(s));
    }

    // move the new row of q from the bottom to row k
    for (CBLAS_INT j = m - 1; j > k; j--) {
        blas::swap(o + 1, &q[j*qs[0]], qs[1], &q[(j - 1)*qs[0]], qs[1]);
    }
}


/**
 * @brief Insert p rows into a full or economic decomposition with Householder reflectors.
 *
 * The new rows u are passed apart from r. A reflector then spans one row of r and the p rows of
 * u, however many rows r has. For a full decomposition u is the last p rows of the array that
 * holds r.
 *
 * @param m   Rows of q after the insertion.
 * @param o   Rows of the old r: n if economic, m - p if full.
 * @param n   Columns of r.
 * @param q   m-by-(o+p) matrix, F-contiguous: the old q padded with p zero rows and columns and
 *            an identity block.
 * @param qs  Element strides of @p q.
 * @param r   o-by-n upper triangular matrix in either layout: the old r.
 * @param rs  Element strides of @p r.
 * @param u   p-by-n matrix of the new rows, F-contiguous. Receives the rows of the new r below
 *            its first o rows, which are zero unless n > o.
 * @param us  Element strides of @p u.
 * @param k   Index of the first new row.
 * @param p   Number of rows.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
void qr_block_row_insert(const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, T *u, const npy_intp *us, const CBLAS_INT k, const CBLAS_INT p)
{
    T rjj, tau;
    const CBLAS_INT qcols = o + p, limit = std::min(o, n);
    auto buffer = alloc_workspace<T>(std::max(m, n));
    T *work = buffer.get();
    T *q_new = &q[o*qs[1]];

    // eliminate column j of u against the diagonal of r
    for (CBLAS_INT j = 0; j < limit; j++) {
        T *uj = &u[j*us[1]];
        rjj = r[j*rs[0] + j*rs[1]];
        lapack::larfg(p + 1, &rjj, uj, us[0], &tau);
        r[j*rs[0] + j*rs[1]] = rjj;

        // The reflector is [1; uj], on row j of r and the rows of u. They are not adjacent in
        // memory as ?larf needs, so it is applied by hand.
        if (j + 1 < n) {
            T *rj = &r[j*rs[0] + (j + 1)*rs[1]], *u_right = &u[(j + 1)*us[1]];
            blas::copy(n - j - 1, rj, rs[1], work, 1);
            conj_vector(p, uj, us[0]);
            blas::gemv('T', p, n - j - 1, T(1), u_right, us[1], uj, us[0], T(1), work, 1);
            conj_vector(p, uj, us[0]);
            ger(p, n - j - 1, -conj_scalar(tau), uj, us[0], work, 1, u_right, us[1]);
            blas::axpy(n - j - 1, -conj_scalar(tau), work, 1, rj, rs[1]);
        }

        // apply it to q from the right: to column j and the p columns of the new rows
        blas::copy(m, &q[j*qs[1]], qs[0], work, 1);
        blas::gemv('N', m, p, T(1), q_new, qs[1], uj, us[0], T(1), work, 1);
        conj_vector(p, uj, us[0]);
        ger(m, p, -tau, work, 1, uj, us[0], q_new, qs[1]);
        blas::axpy(m, -tau, work, 1, &q[j*qs[1]], qs[0]);

        for (CBLAS_INT i = 0; i < p; i++) { uj[i*us[0]] = T(0); }
    }

    // r has fewer rows than columns, which only a full decomposition can have: reduce the
    // columns of u to the right of r, a dense p-by-(n-o) block
    for (CBLAS_INT j = o; j < std::min(qcols, n); j++) {
        const CBLAS_INT len = qcols - j;
        T *v = &u[(j - o)*us[0] + j*us[1]];
        rjj = *v;
        lapack::larfg(len, &rjj, v + us[0], us[0], &tau);
        *v = T(1);
        if (j + 1 < n) {
            lapack::larf('L', len, n - j - 1, v, us[0], conj_scalar(tau), v + us[1], us[1], work);
        }
        lapack::larf('R', m, len, v, us[0], tau, &q[j*qs[1]], qs[1], work);
        for (CBLAS_INT i = 1; i < len; i++) { v[i*us[0]] = T(0); }
        *v = rjj;
    }

    // move the new rows of q from the bottom to row k, columnwise since q is F-contiguous
    if (k != m - p) {
        for (CBLAS_INT j = 0; j < qcols; j++) {
            blas::copy(m - k, &q[k*qs[0] + j*qs[1]], qs[0], work, 1);
            blas::copy(p, &work[m - k - p], 1, &q[k*qs[0] + j*qs[1]], qs[0]);
            blas::copy(m - k - p, work, 1, &q[(k + p)*qs[0] + j*qs[1]], qs[0]);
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
 * @param q     m-by-m matrix in either layout.
 * @param qs    Element strides of @p q.
 * @param r     m-by-n matrix, F-contiguous if m >= n.
 * @param rs    Element strides of @p r.
 * @param k     Index of the first new column.
 * @param p     Number of columns.
 * @return An error status if ?geqrf, ?ormqr/?unmqr or the workspace size fails, else ok.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
BatchStatus qr_block_col_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k, const CBLAS_INT p)
{
    T c, s;
    T *tau = nullptr;
    CBLAS_INT info;

    if (m >= n) {
        // First zero the lower part of the new columns using a qr.

        // query the workspace; tau points at something to keep new MKL working.
        tau = &c;
        info = geqrf(m - n + p, p, &r[(n - p)*rs[0] + k*rs[1]], rs[1], tau, &c, -1);
        if (info < 0) { return {BatchCode::lapack_error, "geqrf", info}; }
        info = ormqr_right(m, m - (n - p), p, &r[(n - p)*rs[0] + k*rs[1]], rs[1], tau, &q[(n - p)*qs[1]], qs, &s, -1);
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
        T *cursor = buffer.get();
        T *work = cursor; cursor += lwork;
        tau = cursor;

        // qr
        info = geqrf(m - n + p, p, &r[(n - p)*rs[0] + k*rs[1]], rs[1], tau, work, lwork);
        if (info < 0) { return {BatchCode::lapack_error, "geqrf", info}; }

        // apply the Q from this small qr to the last (m-(n-p)) columns of q.
        info = ormqr_right(m, m - (n - p), p, &r[(n - p)*rs[0] + k*rs[1]], rs[1], tau, &q[(n - p)*qs[1]], qs, work, lwork);
        if (info < 0) { return {BatchCode::lapack_error, ormqr_name<T>(), info}; }

        // zero the reflectors; r is F-contiguous
        for (CBLAS_INT j = 0; j < p; j++) {
            std::fill_n(&r[(n - p + 1 + j)*rs[0] + (k + j)*rs[1]], m - (n - p + 1 + j), T(0));
        }

        // the rest of the columns are eliminated with rotations.
        for (CBLAS_INT i = 0; i < p; i++) {
            for (CBLAS_INT j = n - p + i - 1; j > k + i - 1; j--) {
                lartg(&r[j*rs[0] + (k + i)*rs[1]], &r[(j + 1)*rs[0] + (k + i)*rs[1]], &c, &s);
                if (j + 1 < n) {
                    rot(n - k - i - 1, &r[j*rs[0] + (k + i + 1)*rs[1]], rs[1], &r[(j + 1)*rs[0] + (k + i + 1)*rs[1]], rs[1], c, s);
                }
                rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(s));
            }
        }
    } else {
        // only Givens rotations in this case.
        for (CBLAS_INT i = 0; i < p; i++) {
            for (CBLAS_INT j = m - 2; j > k + i - 1; j--) {
                lartg(&r[j*rs[0] + (k + i)*rs[1]], &r[(j + 1)*rs[0] + (k + i)*rs[1]], &c, &s);
                if (j + 1 < n) {
                    rot(n - k - i - 1, &r[j*rs[0] + (k + i + 1)*rs[1]], rs[1], &r[(j + 1)*rs[0] + (k + i + 1)*rs[1]], rs[1], c, s);
                }
                rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(s));
            }
        }
    }
    return {};
}


/**
 * @brief Insert p_eco columns into an economic decomposition, then p_full more as a full one.
 *
 * A column that lies in the span of q and passes the @p rcond check, as with @p rcond <= 0,
 * adds a unit vector orthogonal to q to q and a zero to the diagonal of r.
 *
 * @param m       Rows of q.
 * @param n       Order of r before the insertion.
 * @param q       m-by-(n+p_eco) matrix, F-contiguous: the old q padded with zero columns.
 * @param qs      Element strides of @p q.
 * @param r       (n+p_eco)-by-(n+p_eco+p_full) matrix, F-contiguous: the old r with zero columns
 *                at k..k+p_eco+p_full-1 and zero rows at the bottom.
 * @param rs      Element strides of @p r.
 * @param u       m-by-(p_eco+p_full) matrix of the new columns, F-contiguous. Normalized in
 *                place.
 * @param us      Element strides of @p u.
 * @param k       Index of the first new column.
 * @param p_eco   Columns inserted with the economic algorithm.
 * @param p_full  Columns inserted afterwards with the full algorithm.
 * @param rcond   Lower bound for the reciprocal condition number of q augmented with u/||u||;
 *                receives the condition number found when it is below the bound, or 0 if no
 *                unit vector orthogonal to q was found.
 * @return 0 on success; 2 if the reciprocal condition number for a column of u is below the
 *         bound, or if no unit vector orthogonal to q was found.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
CBLAS_INT thin_qr_col_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, T *u, const npy_intp *us, const CBLAS_INT k, const CBLAS_INT p_eco, const CBLAS_INT p_full, T *rcond)
{
    T c, sn, rc;
    const char TC = is_complex_v<T> ? 'C' : 'T';

    // On entry q has been padded with columns of zeros and r with columns and rows of zeros:
    // the new columns of r are k..k+p, the new rows at the bottom. m and n refer to the size of
    // the original system.
    // s holds the coefficients of the column in s[0:n+j+1], and s[n+j:3(n+j)+1] is the workspace
    // of orthogonal_unit_vector
    auto buffer = alloc_workspace<T>(3 * ((std::uint64_t)n + p_eco));
    T *s = buffer.get();

    for (CBLAS_INT j = 0; j < p_eco; j++) {
        rc = *rcond;
        const CBLAS_INT info = reorth(m, n + j, q, qs, &u[j*us[1]], s, &rc);
        if (info == 2) {
            *rcond = std::real(rc);
            return info;
        }
        if (info == 1) {
            // u is zero now, and s[n+j] = 0: any unit vector orthogonal to q completes q
            if (!orthogonal_unit_vector(m, n + j, q, qs, &u[j*us[1]], &s[n + j])) {
                *rcond = T(0);
                return 2;
            }
            s[n + j] = T(0);
        }
        blas::copy(m, &u[j*us[1]], us[0], &q[(n + j)*qs[1]], qs[0]);
        blas::copy(n + j + 1, s, 1, &r[(k + j)*rs[1]], rs[0]);

        for (CBLAS_INT i = n - 1; i > k - 1; i--) {
            lartg(&r[(i + j)*rs[0] + (k + j)*rs[1]], &r[(i + j + 1)*rs[0] + (k + j)*rs[1]], &c, &sn);
            rot(n - i, &r[(i + j)*rs[0] + (i + p_eco + p_full)*rs[1]], rs[1], &r[(i + j + 1)*rs[0] + (i + p_eco + p_full)*rs[1]], rs[1], c, sn);
            rot(m, &q[(i + j)*qs[1]], qs[0], &q[(i + j + 1)*qs[1]], qs[0], c, conj_scalar(sn));
        }
    }

    if (p_full > 0) {
        blas::gemm(TC, 'N', m, p_full, m, T(1), q, qs[1], &u[p_eco*us[1]], us[1], T(0), &r[(k + p_eco)*rs[1]], rs[1]);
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
void qr_col_insert(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, const CBLAS_INT k) noexcept
{
    T c, s;

    for (CBLAS_INT j = m - 2; j > k - 1; j--) {
        lartg(&r[j*rs[0] + k*rs[1]], &r[(j + 1)*rs[0] + k*rs[1]], &c, &s);

        // update r if j is a nonzero row
        if (j + 1 < n) {
            rot(n - j - 1, &r[j*rs[0] + (j + 1)*rs[1]], rs[1], &r[(j + 1)*rs[0] + (j + 1)*rs[1]], rs[1], c, s);
        }

        // update the columns of q
        rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(s));
    }
}


/**
 * @brief Rank-1 update of an economic decomposition: q r + u v^H.
 *
 * @param m     Rows of q.
 * @param n     Columns of q and the order of r.
 * @param q     m-by-n matrix in either layout.
 * @param qs    Element strides of @p q.
 * @param r     n-by-n matrix.
 * @param rs    Element strides of @p r.
 * @param u     Vector of length m; overwritten.
 * @param v     Vector of length n; conjugated in place.
 * @param s     Work vector of at least 2n + 1 elements.
 */
template<typename T>
void thin_qr_rank_1_update(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, T *u, T *v, T *s) noexcept
{
    T c, sn, rlast, t;
    T rcond = T(0);

    (void)reorth(m, n, q, qs, u, s, &rcond);

    // reduce s with givens, using u as the n+1 column of q;
    // the first rotation is different from the others.
    lartg(&s[n - 1], &s[n], &c, &sn);
    t = r[(n - 1)*rs[0] + (n - 1)*rs[1]];
    rlast = -t * conj_scalar(sn);
    r[(n - 1)*rs[0] + (n - 1)*rs[1]] = t * c;
    rot(m, &q[(n - 1)*qs[1]], qs[0], u, 1, c, conj_scalar(sn));

    for (CBLAS_INT j = n - 2; j > -1; j--) {
        lartg(&s[j], &s[j + 1], &c, &sn);
        rot(n - j, &r[j*rs[0] + j*rs[1]], rs[1], &r[(j + 1)*rs[0] + j*rs[1]], rs[1], c, sn);
        rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(sn));
    }

    // add v to the first row of r
    conj_vector(n, v, 1);
    blas::axpy(n, s[0], v, 1, r, rs[1]);

    // now r is upper Hessenberg with the only value in the last row stored in rlast
    // (like hessenberg_qr, but this loop ends at n-1 instead of n)
    for (CBLAS_INT j = 0; j < n - 1; j++) {
        lartg(&r[j*rs[0] + j*rs[1]], &r[(j + 1)*rs[0] + j*rs[1]], &c, &sn);
        rot(n - j - 1, &r[j*rs[0] + (j + 1)*rs[1]], rs[1], &r[(j + 1)*rs[0] + (j + 1)*rs[1]], rs[1], c, sn);
        rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(sn));
    }

    // handle the extra value in rlast
    lartg(&r[(n - 1)*rs[0] + (n - 1)*rs[1]], &rlast, &c, &sn);
    rot(m, &q[(n - 1)*qs[1]], qs[0], u, 1, c, conj_scalar(sn));
}


/**
 * @brief Rank-p update of an economic decomposition, as p rank-1 updates.
 *
 * @param m     Rows of q.
 * @param n     Columns of q and the order of r.
 * @param p     Rank of the update.
 * @param q     m-by-n matrix in either layout.
 * @param qs    Element strides of @p q.
 * @param r     n-by-n matrix.
 * @param rs    Element strides of @p r.
 * @param u     m-by-p matrix, F-contiguous; overwritten.
 * @param us    Element strides of @p u.
 * @param v     n-by-p matrix, F-contiguous; conjugated in place.
 * @param vs    Element strides of @p v.
 * @param s     Work vector of at least 2n + 1 elements.
 */
template<typename T>
void thin_qr_rank_p_update(const CBLAS_INT m, const CBLAS_INT n, const CBLAS_INT p, T *q, const npy_intp *qs, T *r, const npy_intp *rs, T *u, const npy_intp *us, T *v, const npy_intp *vs, T *s) noexcept
{
    for (CBLAS_INT j = 0; j < p; j++) {
        thin_qr_rank_1_update(m, n, q, qs, r, rs, &u[j*us[1]], &v[j*vs[1]], s);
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
 * @param v   Vector of length n; conjugated in place.
 */
template<typename T>
void qr_rank_1_update(const CBLAS_INT m, const CBLAS_INT n, T *q, const npy_intp *qs, T *r, const npy_intp *rs, T *u, T *v) noexcept
{
    T c, s;

    // Reduce u to a scalar times e_1 with Givens rotations, applying them to r. Adding v scaled
    // by that scalar to the first row of r leaves r upper Hessenberg, which is then reduced.
    for (CBLAS_INT j = m - 2; j > -1; j--) {
        lartg(&u[j], &u[j + 1], &c, &s);

        // update jth and (j+1)th rows of r.
        if (n - j > 0) {
            rot(n - j, &r[j*rs[0] + j*rs[1]], rs[1], &r[(j + 1)*rs[0] + j*rs[1]], rs[1], c, s);
        }

        // update jth and (j+1)th cols of q.
        rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(s));
    }

    // add v to the first row
    conj_vector(n, v, 1);
    blas::axpy(n, u[0], v, 1, r, rs[1]);

    // return to q, r form
    hessenberg_qr(m, n, q, qs, r, rs, 0);
}


/**
 * @brief Rank-p update of a full decomposition, given q^H u rather than u.
 *
 * @param m   Order of q and rows of r.
 * @param n   Columns of r.
 * @param p   Rank of the update.
 * @param q   m-by-m matrix in either layout.
 * @param qs  Element strides of @p q.
 * @param r   m-by-n matrix in either layout.
 * @param rs  Element strides of @p r.
 * @param u   q^H u, an m-by-p F-contiguous matrix; overwritten.
 * @param us  Element strides of @p u.
 * @param v   p-by-n F-contiguous matrix v^T; conjugated and overwritten.
 * @param vs  Element strides of @p v.
 * @return An error status if ?geqrf, ?ormqr/?unmqr or the workspace size fails, else ok.
 * @throws std::bad_alloc if the workspace cannot be allocated.
 */
template<typename T>
BatchStatus qr_rank_p_update(const CBLAS_INT m, const CBLAS_INT n, const CBLAS_INT p, T *q, const npy_intp *qs, T *r, const npy_intp *rs, T *u, const npy_intp *us, T *v, const npy_intp *vs)
{
    T c, s;
    T *tau = nullptr;
    CBLAS_INT info;
    Workspace<T> buffer;
    T *work = nullptr;

    if (m > n) {
        // the qr of the last m - n rows of u has min(m - n, p) reflectors
        const CBLAS_INT nref = std::min(m - n, p);

        // query the workspace; p_subdiag_qr below needs m elements, which is also the minimum
        // of ?ormqr. tau points at something to keep new MKL working.
        tau = &c;
        info = geqrf(m - n, p, &u[n*us[0]], us[1], tau, &c, -1);
        if (info < 0) { return {BatchCode::lapack_error, "geqrf", info}; }
        info = ormqr_right(m, m - n, nref, &u[n*us[0]], us[1], tau, &q[n*qs[1]], qs, &s, -1);
        if (info < 0) { return {BatchCode::lapack_error, ormqr_name<T>(), info}; }

        // one allocation, so use the larger
        int64_t size_c = 0, size_s = 0;
        const CBLAS_INT lwork_c = _calc_lwork(c, 1.0, &size_c);
        const CBLAS_INT lwork_s = _calc_lwork(s, 1.0, &size_s);
        if (lwork_c < 0) { return {BatchCode::too_large, "geqrf", size_c}; }
        if (lwork_s < 0) { return {BatchCode::too_large, ormqr_name<T>(), size_s}; }
        const CBLAS_INT lwork = std::max(lwork_c, lwork_s);

        // workspace + tau
        buffer = alloc_workspace<T>((std::uint64_t)lwork + nref);
        T *cursor = buffer.get();
        work = cursor; cursor += lwork;
        tau = cursor;

        // qr
        info = geqrf(m - n, p, &u[n*us[0]], us[1], tau, work, lwork);
        if (info < 0) { return {BatchCode::lapack_error, "geqrf", info}; }

        // apply the Q from this small qr to the last (m-n) columns of q.
        info = ormqr_right(m, m - n, nref, &u[n*us[0]], us[1], tau, &q[n*qs[1]], qs, work, lwork);
        if (info < 0) { return {BatchCode::lapack_error, ormqr_name<T>(), info}; }

        // reduce u the rest of the way to upper triangular using givens; column i is zero below
        // row n + i, or below the last row
        for (CBLAS_INT i = 0; i < p; i++) {
            for (CBLAS_INT j = std::min(n + i, m - 1) - 1; j > i - 1; j--) {
                lartg(&u[j*us[0] + i*us[1]], &u[(j + 1)*us[0] + i*us[1]], &c, &s);
                if (p - i - 1 != 0) {
                    rot(p - i - 1, &u[j*us[0] + (i + 1)*us[1]], us[1], &u[(j + 1)*us[0] + (i + 1)*us[1]], us[1], c, s);
                }
                rot(n, &r[j*rs[0]], rs[1], &r[(j + 1)*rs[0]], rs[1], c, s);
                rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(s));
            }
        }
    } else {
        // m == n or m < n: reduce u to upper triangular using givens.
        for (CBLAS_INT i = 0; i < p; i++) {
            for (CBLAS_INT j = m - 2; j > i - 1; j--) {
                lartg(&u[j*us[0] + i*us[1]], &u[(j + 1)*us[0] + i*us[1]], &c, &s);
                if (p - i - 1 != 0) {
                    rot(p - i - 1, &u[j*us[0] + (i + 1)*us[1]], us[1], &u[(j + 1)*us[0] + (i + 1)*us[1]], us[1], c, s);
                }
                rot(n, &r[j*rs[0]], rs[1], &r[(j + 1)*rs[0]], rs[1], c, s);
                rot(m, &q[j*qs[1]], qs[0], &q[(j + 1)*qs[1]], qs[0], c, conj_scalar(s));
            }
        }

        buffer = alloc_workspace<T>(n);
        work = buffer.get();
    }

    // now form U V^H and add it to R; this fills in no more of R than is already filled.
    conj_matrix(p, n, v, vs);
    blas::trmm('L', 'U', 'N', 'N', p, n, T(1), u, us[1], v, vs[1]);

    for (CBLAS_INT j = 0; j < p; j++) {
        blas::axpy(n, T(1), &v[j*vs[0]], vs[1], &r[j*rs[0]], rs[1]);
    }

    // now r has p subdiagonals, eliminate them with reflectors.
    p_subdiag_qr(m, m, n, q, qs, r, rs, 0, p, work);

    return {};
}


/**
 * @brief Write q^H u into the columns k, k+1, ... of qTu.
 *
 * @param m     Order of q.
 * @param q     m-by-m matrix in either layout.
 * @param qs    Element strides of @p q.
 * @param u     Vector of length m, or m-by-p matrix, F-contiguous; conjugated and restored for a
 *              complex C-ordered q.
 * @param us    Element strides of @p u.
 * @param p     Columns of @p u; 0 for a vector.
 * @param qTu   F-contiguous output; the result goes to column k, or columns k..k+p-1.
 * @param qTus  Element strides of @p qTu.
 * @param k     First output column.
 */
template<typename T>
void form_qTu(const CBLAS_INT m, T *q, const npy_intp *qs, T *u, const npy_intp *us, const CBLAS_INT p, T *qTu, const npy_intp *qTus, const CBLAS_INT k) noexcept
{
    T *out = &qTu[k*qTus[1]];
    if (p == 0) {
        gemv_h(m, m, q, qs, u, us[0], out, qTus[0]);
    } else if (f_layout(qs)) {
        blas::gemm(is_complex_v<T> ? 'C' : 'T', 'N', m, p, m, T(1), q, qs[1], u, us[1], T(0), out, qTus[1]);
    } else {
        // q^T is F-ordered, and q^H u = conj(q^T conj(u))
        for (CBLAS_INT j = 0; j < p; j++) { conj_vector(m, &u[j*us[1]], us[0]); }
        blas::gemm('N', 'N', m, p, m, T(1), q, qs[0], u, us[1], T(0), out, qTus[1]);
        for (CBLAS_INT j = 0; j < p; j++) {
            conj_vector(m, &u[j*us[1]], us[0]);
            conj_vector(m, &qTu[(k + j)*qTus[1]], qTus[0]);
        }
    }
}


/**
 * @brief Delete p rows, starting at row k, of an economic decomposition with one column.
 *
 * The remaining rows of the column are renormalized and the norm moves into r. If they are zero,
 * the column becomes the first unit vector and r zero.
 *
 * @param m  Rows of q.
 * @param q  Column of length m; its first m - p entries receive the result.
 * @param r  The 1-by-1 r.
 * @param k  First row to delete.
 * @param p  Number of rows.
 */
template<typename T>
void qr_row_delete_one_column(const CBLAS_INT m, T *q, T *r, const CBLAS_INT k, const CBLAS_INT p) noexcept
{
    for (CBLAS_INT i = k; i + p < m; i++) { q[i] = q[i + p]; }
    const T norm = blas::nrm2(m - p, q, 1);
    if (norm == T(0)) {
        if (m - p > 0) { q[0] = T(1); }
        *r = T(0);
        return;
    }
    for (CBLAS_INT i = 0; i < m - p; i++) { q[i] = q[i] / norm; }
    *r = *r * norm;
}


/**
 * @brief Rank-1 update of a decomposition with one row: r += conj(q) u conj(v)^T.
 *
 * @param n     Columns of r.
 * @param q     The 1-by-1 q.
 * @param r     The single row of r.
 * @param incr  Element stride of @p r.
 * @param u     The single entry of u.
 * @param v     Vector of length n.
 */
template<typename T>
void qr_rank_1_update_one_row(const CBLAS_INT n, const T q, T *r, const CBLAS_INT incr, const T u, const T *v) noexcept
{
    const T cqu = conj_scalar(q) * u;
    for (npy_intp j = 0; j < n; j++) { r[j * incr] = r[j * incr] + cqu * conj_scalar(v[j]); }
}

}  // namespace qr_update_detail


// ---------------------------------------------------------------------------------------------
// Slice loops
// ---------------------------------------------------------------------------------------------

/**
 * @brief Element strides of the slices of an output of the slice loops.
 *
 * The slices are C- or F-contiguous. A slice with a single row or column gets F strides, as NumPy
 * leaves the stride of a dimension of length 1 unspecified.
 *
 * @param ap  The output, with rows-by-cols slices.
 * @param s   Receives {cols, 1} for C-contiguous slices, else {1, rows}.
 */
template<typename T>
inline void qr_strides(PyArrayObject *ap, npy_intp *s) noexcept
{
    const int nd = PyArray_NDIM(ap);
    const npy_intp rows = PyArray_DIM(ap, nd - 2), cols = PyArray_DIM(ap, nd - 1);
    const bool c_order = rows > 1 && cols > 1 && PyArray_STRIDE(ap, nd - 1) == (npy_intp)sizeof(T);
    s[0] = c_order ? cols : 1;
    s[1] = c_order ? 1 : rows;
}


/// k of slice @p idx with a negative value counted from @p lim.
inline CBLAS_INT qr_k(const int64_t *k, const npy_intp idx, const CBLAS_INT lim) noexcept
{
    return (CBLAS_INT)(k[idx] < 0 ? k[idx] + lim : k[idx]);
}


/**
 * @brief Slice loop of `qr_delete`.
 *
 * Q is m-by-o and R is o-by-n; the decomposition is economic if m != o. Every k is within
 * range.
 *
 * @param ap_Q, ap_R  Q and R, with C- or F-contiguous slices; overwritten with the downdated
 *                    factors.
 * @param k           First row or column to delete, one per slice; may be negative.
 * @param p           Number of rows or columns.
 * @param which_col   Delete columns (else rows).
 * @param m, o, n     Dimensions.
 * @param failed      Receives the first slice whose reorthogonalization failed, or -1.
 * @return ok, or the failure of the call.
 * @throws std::bad_alloc if a workspace cannot be allocated.
 */
template<typename T>
BatchStatus
_qr_delete(PyArrayObject *ap_Q, PyArrayObject *ap_R, const int64_t *k, const CBLAS_INT p, const bool which_col, const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, npy_intp *failed)
{
    using namespace qr_update_detail;
    const int ndim = PyArray_NDIM(ap_Q);
    const npy_intp *shape = PyArray_SHAPE(ap_Q);
    npy_intp outer_size = 1;
    for (int i = 0; i < ndim - 2; i++) { outer_size *= shape[i]; }
    char *Q_data = PyArray_BYTES(ap_Q), *R_data = PyArray_BYTES(ap_R);
    const npy_intp *strides_Q = PyArray_STRIDES(ap_Q), *strides_R = PyArray_STRIDES(ap_R);

    const bool economic = (m != o);
    npy_intp qs[2], rs[2];
    qr_strides<T>(ap_Q, qs);
    qr_strides<T>(ap_R, rs);
    const CBLAS_INT p_eco = (m - p >= n) ? p : m - n;
    *failed = -1;

    for (npy_intp idx = 0; idx < outer_size; idx++) {
        T *q = compute_slice_ptr<T>(idx, Q_data, ndim, shape, strides_Q);
        T *r = compute_slice_ptr<T>(idx, R_data, ndim, shape, strides_R);
        const CBLAS_INT kk = qr_k(k, idx, which_col ? n : m);

        if (which_col) {
            if (p == 1) {
                qr_col_delete(m, o, n, q, qs, r, rs, kk);
            } else {
                qr_block_col_delete(m, o, n, q, qs, r, rs, kk, p);
            }
        } else if (!economic) {
            qr_block_row_delete(m, n, q, qs, r, rs, kk, p);
        } else if (n == 1) {
            qr_row_delete_one_column(m, q, r, kk, p);
        } else if (thin_qr_row_delete(m, n, q, qs, r, rs, kk, p_eco, p - p_eco) != 1) {
            *failed = idx;
            return {};
        }
    }
    return {};
}


/**
 * @brief Slice loop of `qr_insert`.
 *
 * Q is m-by-o and R is o-by-n; the decomposition is economic if m != o. u is p new rows
 * (n, or p-by-n) or p new columns (m, or m-by-p). Every k is within range. The outputs have
 * the shapes of the result before the Python layer trims it, and F-contiguous slices except the
 * two of the input shape, which may be C-contiguous. They hold the old factors:
 *   - rows, economic: Q (m+p)-by-(n+p), zero but for Q in its top left corner; R n-by-n (C or F);
 *   - rows, full:     Q (m+p)-by-(m+p), zero but for Q in its top left corner; R (m+p)-by-n with
 *                     R in its top m rows;
 *   - columns, economic: Q m-by-(n+p_eco) with Q in its first n columns, zero after; R
 *                        (n+p_eco)-by-(n+p), zero but for the columns of R in its top n rows
 *                        before and after the p columns starting at k;
 *   - columns, full:     Q m-by-m (C or F); R m-by-(n+p), the columns of R before and after the p
 *                        zero columns starting at k.
 *
 * @param ap_u        The new rows or columns.
 * @param u_vector    u has one core dimension.
 * @param ap_Q, ap_R  The outputs; overwritten with the updated factors.
 * @param k           Index of the first new row or column, one per slice; may be negative.
 * @param which_col   Insert columns (else rows).
 * @param m, o, n, p  Dimensions.
 * @param rcond       Columns, economic: lower bound for the reciprocal condition number of Q
 *                    augmented with u/||u||.
 * @param failed      Receives the first slice whose condition number is below rcond, or -1.
 * @param rc_found    Receives that condition number.
 * @return ok, or the failure of the call.
 * @throws std::bad_alloc if a workspace cannot be allocated.
 */
template<typename T>
BatchStatus
_qr_insert(PyArrayObject *ap_u, const bool u_vector, PyArrayObject *ap_Q, PyArrayObject *ap_R, const int64_t *k, const bool which_col, const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, const CBLAS_INT p, const double rcond, npy_intp *failed, double *rc_found)
{
    using namespace qr_update_detail;
    const int ndim = PyArray_NDIM(ap_Q);
    const npy_intp *shape = PyArray_SHAPE(ap_Q);
    npy_intp outer_size = 1;
    for (int i = 0; i < ndim - 2; i++) { outer_size *= shape[i]; }
    char *Q_data = PyArray_BYTES(ap_Q), *R_data = PyArray_BYTES(ap_R), *u_data = PyArray_BYTES(ap_u);
    const npy_intp *strides_Q = PyArray_STRIDES(ap_Q), *strides_R = PyArray_STRIDES(ap_R), *strides_u = PyArray_STRIDES(ap_u);

    // byte strides of a slice of u as a p-by-n or m-by-p matrix; a vector is its single row or column
    const npy_intp us0 = strides_u[ndim - 2];
    const npy_intp su[2] = {u_vector ? (which_col ? us0 : 0) : us0, u_vector ? (which_col ? 0 : us0) : strides_u[ndim - 1]};

    const bool economic = (m != o);
    npy_intp qs[2], rs[2];
    qr_strides<T>(ap_Q, qs);
    qr_strides<T>(ap_R, rs);
    *failed = -1;
    *rc_found = 0.0;

    // u is copied for every slice, F-ordered: the kernels rotate, scale or conjugate it
    auto buffer = alloc_workspace<T>((std::uint64_t)p * (which_col ? m : n));
    T *u = buffer.get();

    if (!which_col) {
        const CBLAS_INT mp = m + p, qcols = economic ? n + p : m + p;
        const npy_intp us[2] = {1, p};
        for (npy_intp idx = 0; idx < outer_size; idx++) {
            T *q = compute_slice_ptr<T>(idx, Q_data, ndim, shape, strides_Q);
            T *r = compute_slice_ptr<T>(idx, R_data, ndim, shape, strides_R);
            const T *u_in = compute_slice_ptr<const T>(idx, u_data, ndim, shape, strides_u);
            // an identity block for the new rows, next to the old Q in the top left corner
            for (CBLAS_INT j = 0; j < p; j++) { q[(m + j)*qs[0] + (qcols - p + j)*qs[1]] = T(1); }
            const CBLAS_INT kk = qr_k(k, idx, m);
            if (economic) {
                copy_strided_to_f(u, u_in, p, n, su[0], su[1], p);
                if (p == 1) { qr_row_insert(mp, n, n, q, qs, r, rs, u, us[1], kk); }
                else        { qr_block_row_insert(mp, n, n, q, qs, r, rs, u, us, kk, p); }
            } else {
                // the new rows below the old R
                T *r_new = &r[m*rs[0]];
                copy_strided_to_f(r_new, u_in, p, n, su[0], su[1], rs[1]);
                if (p == 1) { qr_row_insert(mp, m, n, q, qs, r, rs, r_new, rs[1], kk); }
                else        { qr_block_row_insert(mp, m, n, q, qs, r, rs, r_new, rs, kk, p); }
            }
        }
        return {};
    }

    // columns
    const CBLAS_INT p_eco = economic ? ((n + p <= m) ? p : m - n) : 0;
    const npy_intp us[2] = {1, m};
    // rcond as T. Beyond the range of T it becomes the largest finite value, which converts
    // without overflow and which no reciprocal condition number reaches either.
    const double rmax = static_cast<double>(std::numeric_limits<real_of_t<T>>::max());
    const T rc0 = T(static_cast<real_of_t<T>>(std::max(-rmax, std::min(rcond, rmax))));
    for (npy_intp idx = 0; idx < outer_size; idx++) {
        T *q = compute_slice_ptr<T>(idx, Q_data, ndim, shape, strides_Q);
        T *r = compute_slice_ptr<T>(idx, R_data, ndim, shape, strides_R);
        const T *u_in = compute_slice_ptr<const T>(idx, u_data, ndim, shape, strides_u);
        const CBLAS_INT kk = qr_k(k, idx, n);
        copy_strided_to_f(u, u_in, m, p, su[0], su[1], m);

        if (m == 1) {
            // Q is 1-by-1 with |q| = 1, or economic and 1-by-0, and then the new Q is [1]: the new
            // columns of R are conj(q) u
            if (economic) {
                // the rcond check of thin_qr_col_insert: [u/|u|] has the reciprocal condition
                // number 1, and a zero u has 0
                const real_of_t<T> rc = (u[0] == T(0)) ? 0 : 1;
                if (rc < std::real(rc0)) {
                    *failed = idx;
                    *rc_found = rc;
                    return {};
                }
                q[0] = T(1);
            }
            for (CBLAS_INT j = 0; j < p; j++) { r[(kk + j)*rs[1]] = conj_scalar(q[0]) * u[j*us[1]]; }
        } else if (economic) {
            T rc = rc0;
            if (thin_qr_col_insert(m, n, q, qs, r, rs, u, us, kk, p_eco, p - p_eco, &rc) == 2) {
                *failed = idx;
                *rc_found = static_cast<double>(std::real(rc));
                return {};
            }
        } else {
            form_qTu(m, q, qs, u, us, u_vector ? 0 : p, r, rs, kk);
            if (p == 1) {
                qr_col_insert(m, n + p, q, qs, r, rs, kk);
            } else {
                BatchStatus st = qr_block_col_insert(m, n + p, q, qs, r, rs, kk, p);
                if (st.code != BatchCode::ok) { return st; }
            }
        }
    }
    return {};
}


/**
 * @brief Slice loop of `qr_update`.
 *
 * Q is m-by-o and R is o-by-n; the decomposition is economic if m != o. u is m (rank 1) or
 * m-by-p, v is n or n-by-p, with p >= 1.
 *
 * @param ap_u, ap_v  The update vectors.
 * @param rank_1      u and v are vectors (a 2-D u with one column counts as a vector).
 * @param ap_Q, ap_R  Q and R, with C- or F-contiguous slices; overwritten with the updated factors.
 * @param m, o, n, p  Dimensions.
 * @return ok, or the failure of the call.
 * @throws std::bad_alloc if a workspace cannot be allocated.
 */
template<typename T>
BatchStatus
_qr_update(PyArrayObject *ap_u, PyArrayObject *ap_v, const bool rank_1, PyArrayObject *ap_Q, PyArrayObject *ap_R, const CBLAS_INT m, const CBLAS_INT o, const CBLAS_INT n, const CBLAS_INT p)
{
    using namespace qr_update_detail;
    const int ndim = PyArray_NDIM(ap_Q);
    const npy_intp *shape = PyArray_SHAPE(ap_Q);
    npy_intp outer_size = 1;
    for (int i = 0; i < ndim - 2; i++) { outer_size *= shape[i]; }
    char *Q_data = PyArray_BYTES(ap_Q), *R_data = PyArray_BYTES(ap_R);
    char *u_data = PyArray_BYTES(ap_u), *v_data = PyArray_BYTES(ap_v);
    const npy_intp *strides_Q = PyArray_STRIDES(ap_Q), *strides_R = PyArray_STRIDES(ap_R);
    const npy_intp *strides_u = PyArray_STRIDES(ap_u), *strides_v = PyArray_STRIDES(ap_v);

    // byte strides of the slices of u and v; a vector is a single column
    const npy_intp su[2] = {strides_u[ndim - 2], rank_1 ? 0 : strides_u[ndim - 1]};
    const npy_intp sv[2] = {strides_v[ndim - 2], rank_1 ? 0 : strides_v[ndim - 1]};

    const bool economic = (m != o);
    npy_intp qs[2], rs[2];
    qr_strides<T>(ap_Q, qs);
    qr_strides<T>(ap_R, rs);

    // u, v and the kernels' work vectors, all F-ordered; u and v are rotated or conjugated.
    // u is m-by-p. v is n-by-p if economic, where the kernel reads it one column at a time. If
    // full it is v^T, p-by-n: the kernel turns it into U V^H in place and adds its rows to R.
    const std::uint64_t mp = (std::uint64_t)m * p, np = (std::uint64_t)n * p;
    const std::uint64_t aux = economic ? 2 * (std::uint64_t)n + 1 : mp;   // s, or q^H u
    auto buffer = alloc_workspace<T>(mp + np + aux);
    T *cursor = buffer.get();
    T *u = cursor; cursor += mp;
    T *v = cursor; cursor += np;
    T *a = cursor;
    const npy_intp us[2] = {1, m}, vs[2] = {1, economic ? n : p};

    for (npy_intp idx = 0; idx < outer_size; idx++) {
        T *q = compute_slice_ptr<T>(idx, Q_data, ndim, shape, strides_Q);
        T *r = compute_slice_ptr<T>(idx, R_data, ndim, shape, strides_R);
        const T *u_in = compute_slice_ptr<const T>(idx, u_data, ndim, shape, strides_u);
        const T *v_in = compute_slice_ptr<const T>(idx, v_data, ndim, shape, strides_v);
        copy_strided_to_f(u, u_in, m, p, su[0], su[1], m);
        if (economic) { copy_strided_to_f(v, v_in, n, p, sv[0], sv[1], n); }
        else          { copy_strided_to_f(v, v_in, p, n, sv[1], sv[0], p); }

        if (m == 1) {
            qr_rank_1_update_one_row(n, q[0], r, rs[1], u[0], v);
        } else if (economic) {
            std::fill_n(a, aux, T(0));
            if (rank_1) { thin_qr_rank_1_update(m, n, q, qs, r, rs, u, v, a); }
            else        { thin_qr_rank_p_update(m, n, p, q, qs, r, rs, u, us, v, vs, a); }
        } else {
            std::fill_n(a, aux, T(0));
            form_qTu(m, q, qs, u, us, rank_1 ? 0 : p, a, us, 0);
            if (rank_1) {
                qr_rank_1_update(m, n, q, qs, r, rs, a, v);
            } else {
                BatchStatus st = qr_rank_p_update(m, n, p, q, qs, r, rs, a, us, v, vs);
                if (st.code != BatchCode::ok) { return st; }
            }
        }
    }
    return {};
}

} // namespace sp_linalg

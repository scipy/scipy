#include "../include/propack/propack.h"
#include <float.h>
#include <math.h>
#include <string.h>

#include "common.h"
#include "getu0.h"
#include "lanbpro.h"
#include "ritzvec.h"
#include "blaslapack_declarations.h"

// References for the comments below:
//
// - J. Baglama and L. Reichel (2005), "Augmented implicitly restarted Lanczos
//   bidiagonalization methods", SIAM J. Sci. Comput. 27(1), 19-42.
// - V. Hernandez, J. E. Roman and A. Tomas (2008), "A robust and efficient parallel SVD solver
//   based on restarted Lanczos bidiagonalization", Electron. Trans. Numer. Anal. 31, 68-85.
// - R. B. Lehoucq and D. C. Sorensen (1996), "Deflation techniques for an implicitly restarted
//   Arnoldi iteration", SIAM J. Matrix Anal. Appl. 17(4), 789-821.
// - R. B. Morgan (1996), "On restarting the Arnoldi method for large nonsymmetric eigenvalue
//   problems", Math. Comp. 65(215), 1213-1230.
// - D. C. Sorensen (1992), "Implicit application of polynomial filters in a k-step Arnoldi
//   method", SIAM J. Matrix Anal. Appl. 13(1), 357-385.
// - K. Wu and H. Simon (2000), "Thick-restart Lanczos method for large symmetric eigenvalue
//   problems", SIAM J. Matrix Anal. Appl. 22(2), 602-616.
//
// Each of the four drivers below repeats these steps:
//
// 1. Extend A * V = U * B from `kold` to `dim` columns (lanbpro).
// 2. Compute the singular values of B, and their error bounds.
// 3. Count the wanted values that have converged. Stop if all of them have.
// 4. Restart: apply `dim - k` implicit shifts, which move the wanted part of the subspace into
//    its first `k` columns, and discard the rest. For the smallest singular values:
//    - {s,d}num_keep chooses `k`, unless the caller gave the number of shifts;
//    - if {s,d}is_split finds that shifts cannot work, start again from the one vector that
//      {s,d}sum_smallest computes, unless {s,d}num_purge finds that it is enough to discard
//      the first columns.

static inline CBLAS_INT int_min(const CBLAS_INT a, const CBLAS_INT b) { return a < b ? a : b; }
static inline CBLAS_INT int_max(const CBLAS_INT a, const CBLAS_INT b) { return a > b ? a : b; }


/**
 * @brief Check whether a negligible element splits the bidiagonal matrix B.
 *
 * B then consists of two independent blocks, and implicit shifts act only on the first.
 *
 * @param dim    Number of columns of B.
 * @param alpha  Diagonal of B.
 * @param beta   Subdiagonal of B.
 * @param tol    Elements up to this size are negligible.
 */
static int sis_split(const CBLAS_INT dim, const float* alpha, const float* beta, const float tol)
{
    for (CBLAS_INT i = 0; i < dim - 1; i++)
    {
        if ((fabsf(alpha[i]) <= tol) || (fabsf(beta[i]) <= tol)) { return 1; }
    }
    return 0;
}


// Move `count` columns of a matrix, from column `first` on, to its start.
static void move_columns(void* X, const size_t itemsize, const CBLAS_INT ld, const CBLAS_INT first, const CBLAS_INT count)
{
    const size_t column = itemsize * (size_t)ld;
    memmove(X, (char*)X + column * (size_t)first, column * (size_t)count);
}


/**
 * @brief Count the leading columns of the factorization that a restart can discard.
 *
 * If beta[i] is negligible, the first i + 1 columns of U and V span a pair of invariant
 * subspaces, and the singular values of the leading block of B are singular values of A. This
 * happens, for example, when the largest singular value of A is far from the others. The
 * columns that follow are then a Lanczos bidiagonalization of their own, so PROPACK can
 * continue from them without the first i + 1. Lehoucq and Sorensen (1996, section 4) call this
 * "purging".
 *
 * Purging is safe only if the block has none of the wanted values. The singular values of B
 * are never below the corresponding smallest singular values of A. So if all the values of the
 * block are above the `neig` smallest values of B, they are not wanted.
 *
 * @param dim    Number of columns of B.
 * @param neig   Number of wanted singular values.
 * @param alpha  Diagonal of B.
 * @param beta   Subdiagonal of B.
 * @param theta  Singular values of B, in descending order.
 * @param tol    Elements up to this size are negligible.
 * @param D      Workspace of size dim.
 * @param E      Workspace of size dim.
 * @param work   Workspace of size 4 * dim.
 * @return       Number of columns to discard, or 0 if there are none.
 */
static CBLAS_INT snum_purge(const CBLAS_INT dim, const CBLAS_INT neig, const float* alpha, const float* beta,
                            const float* theta, const float tol, float* D, float* E, float* work)
{
    CBLAS_INT int0 = 0, int1 = 1, lapinfo, size = 0;
    float unused = 0.0f;

    // Find the leading block. A negligible element of alpha makes a block of another form.
    do
    {
        if (fabsf(alpha[size]) <= tol) { return 0; }
        D[size] = alpha[size];
        E[size] = beta[size];
        size++;
    } while ((size < dim) && (fabsf(beta[size - 1]) > tol));
    if (size == dim) { return 0; }

    BLAS_FUNC(sbdsqr)("L", &size, &int0, &int0, &int0, D, E, &unused, &int1, &unused, &int1, &unused, &int1, work, &lapinfo);
    // The margin allows for rounding error, if theta contains the same value.
    return ((lapinfo == 0) && (D[size - 1] > theta[dim - neig] + dim * tol)) ? size : 0;
}


/**
 * @brief Compute the sum of the left singular vectors of B for its smallest singular values.
 *
 * U * y is then the sum of the wanted left Ritz vectors of A.
 *
 * @param ignorelast  Whether the last row of B is zero.
 * @param dim         Number of columns of B; it has dim + 1 rows.
 * @param neig        Number of singular vectors to add up.
 * @param D           Diagonal of B; overwritten.
 * @param E           Subdiagonal of B; overwritten.
 * @param Qt          Workspace of size (dim + 1) * (dim + 1).
 * @param X           Workspace of size dim * dim.
 * @param work        Workspace of size 4 * dim.
 * @param y           Output, of size dim + 1.
 */
static void ssum_smallest(const int ignorelast, CBLAS_INT dim, const CBLAS_INT neig, float* D, float* E,
                          float* Qt, float* X, float* work, float* y)
{
    CBLAS_INT int0 = 0, int1 = 1, lapinfo;
    float c1, c2, unused = 0.0f;

    // B = Q * [R; 0], and R = X * S * Y^T.
    sbdqr(ignorelast, 1, dim, D, E, &c1, &c2, Qt, dim + 1);
    for (CBLAS_INT i = 0; i < dim * dim; i++) { X[i] = 0.0f; }
    for (CBLAS_INT i = 0; i < dim; i++) { X[i * (dim + 1)] = 1.0f; }
    BLAS_FUNC(sbdsqr)("U", &dim, &int0, &dim, &int0, D, E, &unused, &int1, X, &dim, &unused, &int1, work, &lapinfo);

    // y = Q * [s; 0], where s is the sum of the last `neig` columns of X.
    for (CBLAS_INT i = 0; i < dim + 1; i++) { y[i] = 0.0f; }
    for (CBLAS_INT l = 0; l < dim; l++)
    {
        float s = 0.0f;
        for (CBLAS_INT j = int_max(dim - neig, 0); j < dim; j++) { s += X[l + j * dim]; }
        for (CBLAS_INT i = 0; i < dim + 1; i++) { y[i] += Qt[l + i * (dim + 1)] * s; }
    }
}


/**
 * @brief Check whether a negligible element splits the bidiagonal matrix B.
 *
 * B then consists of two independent blocks, and implicit shifts act only on the first.
 *
 * @param dim    Number of columns of B.
 * @param alpha  Diagonal of B.
 * @param beta   Subdiagonal of B.
 * @param tol    Elements up to this size are negligible.
 */
static int dis_split(const CBLAS_INT dim, const double* alpha, const double* beta, const double tol)
{
    for (CBLAS_INT i = 0; i < dim - 1; i++)
    {
        if ((fabs(alpha[i]) <= tol) || (fabs(beta[i]) <= tol)) { return 1; }
    }
    return 0;
}


/**
 * @brief Count the leading columns of the factorization that a restart can discard.
 *
 * If beta[i] is negligible, the first i + 1 columns of U and V span a pair of invariant
 * subspaces, and the singular values of the leading block of B are singular values of A. This
 * happens, for example, when the largest singular value of A is far from the others. The
 * columns that follow are then a Lanczos bidiagonalization of their own, so PROPACK can
 * continue from them without the first i + 1. Lehoucq and Sorensen (1996, section 4) call this
 * "purging".
 *
 * Purging is safe only if the block has none of the wanted values. The singular values of B
 * are never below the corresponding smallest singular values of A. So if all the values of the
 * block are above the `neig` smallest values of B, they are not wanted.
 *
 * @param dim    Number of columns of B.
 * @param neig   Number of wanted singular values.
 * @param alpha  Diagonal of B.
 * @param beta   Subdiagonal of B.
 * @param theta  Singular values of B, in descending order.
 * @param tol    Elements up to this size are negligible.
 * @param D      Workspace of size dim.
 * @param E      Workspace of size dim.
 * @param work   Workspace of size 4 * dim.
 * @return       Number of columns to discard, or 0 if there are none.
 */
static CBLAS_INT dnum_purge(const CBLAS_INT dim, const CBLAS_INT neig, const double* alpha, const double* beta,
                            const double* theta, const double tol, double* D, double* E, double* work)
{
    CBLAS_INT int0 = 0, int1 = 1, lapinfo, size = 0;
    double unused = 0.0;

    // Find the leading block. A negligible element of alpha makes a block of another form.
    do
    {
        if (fabs(alpha[size]) <= tol) { return 0; }
        D[size] = alpha[size];
        E[size] = beta[size];
        size++;
    } while ((size < dim) && (fabs(beta[size - 1]) > tol));
    if (size == dim) { return 0; }

    BLAS_FUNC(dbdsqr)("L", &size, &int0, &int0, &int0, D, E, &unused, &int1, &unused, &int1, &unused, &int1, work, &lapinfo);
    // The margin allows for rounding error, if theta contains the same value.
    return ((lapinfo == 0) && (D[size - 1] > theta[dim - neig] + dim * tol)) ? size : 0;
}


/**
 * @brief Compute the sum of the left singular vectors of B for its smallest singular values.
 *
 * U * y is then the sum of the wanted left Ritz vectors of A.
 *
 * @param ignorelast  Whether the last row of B is zero.
 * @param dim         Number of columns of B; it has dim + 1 rows.
 * @param neig        Number of singular vectors to add up.
 * @param D           Diagonal of B; overwritten.
 * @param E           Subdiagonal of B; overwritten.
 * @param Qt          Workspace of size (dim + 1) * (dim + 1).
 * @param X           Workspace of size dim * dim.
 * @param work        Workspace of size 4 * dim.
 * @param y           Output, of size dim + 1.
 */
static void dsum_smallest(const int ignorelast, CBLAS_INT dim, const CBLAS_INT neig, double* D, double* E,
                          double* Qt, double* X, double* work, double* y)
{
    CBLAS_INT int0 = 0, int1 = 1, lapinfo;
    double c1, c2, unused = 0.0;

    // B = Q * [R; 0], and R = X * S * Y^T.
    dbdqr(ignorelast, 1, dim, D, E, &c1, &c2, Qt, dim + 1);
    for (CBLAS_INT i = 0; i < dim * dim; i++) { X[i] = 0.0; }
    for (CBLAS_INT i = 0; i < dim; i++) { X[i * (dim + 1)] = 1.0; }
    BLAS_FUNC(dbdsqr)("U", &dim, &int0, &dim, &int0, D, E, &unused, &int1, X, &dim, &unused, &int1, work, &lapinfo);

    // y = Q * [s; 0], where s is the sum of the last `neig` columns of X.
    for (CBLAS_INT i = 0; i < dim + 1; i++) { y[i] = 0.0; }
    for (CBLAS_INT l = 0; l < dim; l++)
    {
        double s = 0.0;
        for (CBLAS_INT j = int_max(dim - neig, 0); j < dim; j++) { s += X[l + j * dim]; }
        for (CBLAS_INT i = 0; i < dim + 1; i++) { y[i] += Qt[l + i * (dim + 1)] * s; }
    }
}


/**
 * @brief Choose the number of smallest singular triplets to keep at a restart.
 *
 * There is a balance: if a restart keeps more triplets, each later step reduces the error
 * more, but there are fewer steps before the next restart. With q triplets kept, there are
 * dim - q steps, and each reduces the error by a factor that depends on exp(-sqrt(gamma)),
 * where
 *
 *     gamma = (next^2 - wanted^2) / (largest^2 - wanted^2)
 *
 * is the effective gap ratio. `wanted` is the largest of the wanted singular values, and
 * `next` is the smallest one that is not kept. The squares are the eigenvalues of A * A^T. So
 * this function returns the q that maximizes
 *
 *     xi = (dim - q) * sqrt(gamma)
 *
 * This is the strategy "maximize xi" in section 4 of Wu and Simon (2000), including their
 * upper limit for q; Morgan (1996, section 5) explains the estimate, with a similar gamma.
 *
 * There is one difference from the paper: the upper limit is at least neig + 1, if that leaves
 * two or more steps. The limit in the paper is neig for a small subspace (dim less than about
 * 5 * (neig + 1) / 3), and a restart that keeps only the wanted vectors can then lose one of
 * them.
 *
 * @param dim    Number of singular values of B.
 * @param neig   Number of wanted singular values.
 * @param nconv  Number of converged singular values.
 * @param theta  Singular values of B, in descending order.
 */
static CBLAS_INT snum_keep(const CBLAS_INT dim, const CBLAS_INT neig, const CBLAS_INT nconv, const float* theta)
{
    const CBLAS_INT paper_limit = (3 * dim + 2 * nconv) / 5;
    const CBLAS_INT limit = int_min(int_max(neig + 1, paper_limit), dim - 2);
    const float largest = theta[0];
    const float wanted = theta[dim - neig] / largest;
    CBLAS_INT keep = neig;
    float best = 0.0f;

    for (CBLAS_INT q = neig; q <= limit; q++)
    {
        const float next = theta[dim - 1 - q] / largest;
        // Without the denominator of gamma, which is the same for every q
        const float xi = (dim - q) * sqrtf((next - wanted) * (next + wanted));
        if (xi > best) { best = xi; keep = q; }
    }
    return keep;
}


/**
 * @brief Choose the number of smallest singular triplets to keep at a restart.
 *
 * There is a balance: if a restart keeps more triplets, each later step reduces the error
 * more, but there are fewer steps before the next restart. With q triplets kept, there are
 * dim - q steps, and each reduces the error by a factor that depends on exp(-sqrt(gamma)),
 * where
 *
 *     gamma = (next^2 - wanted^2) / (largest^2 - wanted^2)
 *
 * is the effective gap ratio. `wanted` is the largest of the wanted singular values, and
 * `next` is the smallest one that is not kept. The squares are the eigenvalues of A * A^T. So
 * this function returns the q that maximizes
 *
 *     xi = (dim - q) * sqrt(gamma)
 *
 * This is the strategy "maximize xi" in section 4 of Wu and Simon (2000), including their
 * upper limit for q; Morgan (1996, section 5) explains the estimate, with a similar gamma.
 *
 * There is one difference from the paper: the upper limit is at least neig + 1, if that leaves
 * two or more steps. The limit in the paper is neig for a small subspace (dim less than about
 * 5 * (neig + 1) / 3), and a restart that keeps only the wanted vectors can then lose one of
 * them.
 *
 * @param dim    Number of singular values of B.
 * @param neig   Number of wanted singular values.
 * @param nconv  Number of converged singular values.
 * @param theta  Singular values of B, in descending order.
 */
static CBLAS_INT dnum_keep(const CBLAS_INT dim, const CBLAS_INT neig, const CBLAS_INT nconv, const double* theta)
{
    const CBLAS_INT paper_limit = (3 * dim + 2 * nconv) / 5;
    const CBLAS_INT limit = int_min(int_max(neig + 1, paper_limit), dim - 2);
    const double largest = theta[0];
    const double wanted = theta[dim - neig] / largest;
    CBLAS_INT keep = neig;
    double best = 0.0;

    for (CBLAS_INT q = neig; q <= limit; q++)
    {
        const double next = theta[dim - 1 - q] / largest;
        // Without the denominator of gamma, which is the same for every q
        const double xi = (dim - q) * sqrt((next - wanted) * (next + wanted));
        if (xi > best) { best = xi; keep = q; }
    }
    return keep;
}


void slansvd_irl(int which, int jobu, int jobv, CBLAS_INT m, CBLAS_INT n, CBLAS_INT dim, CBLAS_INT p, CBLAS_INT *neig, CBLAS_INT maxiter,
                 PROPACK_aprod_s aprod, float* U, CBLAS_INT ldu, float* sigma, float* bnd, float* V, CBLAS_INT ldv,
                 float tolin, float* work, CBLAS_INT lwork, CBLAS_INT* iwork, float* doption, CBLAS_INT* ioption,
                 CBLAS_INT* info, float* dparm, CBLAS_INT* iparm, uint64_t* rng_state)
{
    // Parameters
    CBLAS_INT int1 = 1, int0 = 0;

    // Local variables
    CBLAS_INT k, i, ibnd, iwrk, ierr, ip, iq, nconv, lwrk, kold;
    CBLAS_INT ialpha, ibeta, ialpha1, ibeta1, ishift, nshft, lapinfo;
    float eps, eps34, epsn2, epsn, sfmin, anorm, rnorm, tol;
    float shift, relgap;
    CBLAS_INT iter;

    // Set machine dependent constants
    eps = FLT_EPSILON;
    eps34 = powf(eps, 3.0f/4.0f);
    epsn = (float)int_max(m, n) * eps / 2.0f;
    epsn2 = sqrtf((float)int_max(m, n)) * eps / 2.0f;
    sfmin = FLT_MIN;

    // Guard against absurd arguments
    dim = int_min(int_min(dim, n + 1), m + 1);
    // A restart keeps k columns. If p is negative, num_keep chooses k at each restart.
    k = (p < 0) ? *neig : dim - p;
    tol = fminf(1.0f, fmaxf(16.0f * eps, tolin));
    anorm = 0.0f;

    // Set pointers into work array
    ibnd = 0;
    ialpha = ibnd + dim + 1;
    ibeta = ialpha + dim;
    ialpha1 = ibeta + dim;
    ibeta1 = ialpha1 + dim;
    ishift = ibeta1 + dim;
    ip = ishift + dim;
    iq = ip + (dim + 1) * (dim + 1);
    iwrk = iq + dim * dim;
    lwrk = lwork - iwrk;

    // Zero out work array sections
    for (i = 0; i < 8 * dim + 3 + 2 * dim * dim; i++) { work[i] = 0.0f; }

    // Set up random starting vector if none is provided by the user
    rnorm = BLAS_FUNC(snrm2)(&m, &U[0], &int1);
    if (rnorm == 0.0f)
    {
        sgetu0(0, m, n, -1, 1, &U[0], &rnorm, U, ldu, aprod, dparm, iparm, &ierr, ioption[0], &anorm, &work[iwrk], rng_state);
    }

    iter = 0;
    *info = 0;
    nconv = 0;
    kold = 0;

    // Iterate until convergence...
    while ((nconv < *neig) && (iter < maxiter))
    {
        // Compute bidiagonalization A*V_{j} = U_{j+1}*B_{j}
        slanbpro(m, n, kold, &dim, aprod, U, ldu, V, ldv, &work[ialpha], dim, &rnorm,
                 &doption[0], &ioption[0], &work[iwrk], iwork, dparm, iparm, &ierr, rng_state);
        kold = k;

        // Compute and analyze SVD(B) and error bounds
        BLAS_FUNC(scopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
        BLAS_FUNC(scopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);

        // Zero out bounds array
        for (i = 0; i < dim + 1; i++) { work[ibnd + i] = 0.0f; }

        // QR factorization of bidiagonal matrix. If U has m columns, its span is complete,
        // and the last row of B is zero.
        sbdqr((dim == m), 0, dim, &work[ialpha1], &work[ibeta1],
              &work[ibnd + dim - 1], &work[ibnd + dim], &work[ip], dim + 1);

        // SVD of bidiagonal matrix
        BLAS_FUNC(sbdsqr)("U", &dim, &int0, &int1, &int0, &work[ialpha1], &work[ibeta1], work, &int1,
                &work[ibnd], &int1, work, &int1, &work[iwrk], &lapinfo);

        // Update anorm estimate
        if (dim > 5)
        {
            anorm = work[ialpha1];
        } else {
            anorm = fmaxf(anorm, work[ialpha1]);
        }

        // Scale error bounds by rnorm. If V has n columns, its span is complete, and the
        // singular values of B are exact.
        for (i = 0; i < dim; i++)
        {
            work[ibnd + i] = (dim == n) ? 0.0f : fabsf(rnorm * work[ibnd + i]);
        }

        // Refine error bounds using the "Gap theorem", but not for the smallest singular values.
        // The theorem needs the gap to every other singular value of A. A value that B does not
        // contain yet, such as the second copy of a repeated value, can make that gap much
        // smaller than it seems. The bounds without refinement are the residual norms; Baglama
        // and Reichel (2005, eq. 2.13) also test these.
        if (which != 0)
        {
            srefinebounds(int_min(m, n), int_min(dim, *neig), &work[ialpha1], &work[ibnd], epsn * anorm, eps34);
        }

        // Determine the number of converged singular values
        if (which == 0)  // smallest singular values
        {
            // An invariant subspace can have fewer than `neig` dimensions.
            i = int_max(dim - *neig, 0);
            nconv = 0;
            while (i < dim)
            {
                if (work[ibnd + i] <= tol * work[ialpha1])
                {
                    nconv++;
                    sigma[nconv - 1] = work[ialpha1 + i];
                    bnd[nconv - 1] = work[ibnd + i];
                }
                i++;
            }
        } else {  // largest singular values
            i = 0;
            nconv = 0;
            while (i < int_min(dim, *neig))
            {
                if (work[ibnd + i] <= tol * work[ialpha1 + i])
                {
                    sigma[nconv] = work[ialpha1 + i];
                    bnd[nconv] = work[ibnd + i];
                    nconv++;
                    i++;
                } else {
                    i = k + 1;
                }
            }
        }

        // Test if an invariant subspace has been found
        if (ierr < 0)
        {
            if (dim < k)
            {
                *info = dim;
            }
            break;
        }

        if (nconv < *neig)
        {
            // If a negligible element splits B, the shifts below act only on the first block
            // (Sorensen 1992, Remark 3; Lehoucq and Sorensen 1996, section 4.3), so restarts can
            // keep the wrong vectors forever. If the first block has no wanted values, discard
            // it, and extend the rest of the factorization.
            const CBLAS_INT purge = (which != 0) ? 0 : snum_purge(
                dim, *neig, &work[ialpha], &work[ibeta], &work[ialpha1], eps * anorm, &work[ip], &work[iq], &work[iwrk]);
            if (purge > 0)
            {
                kold = dim - purge;
                move_columns(U, sizeof(*U), ldu, purge, kold + 1);
                move_columns(V, sizeof(*V), ldv, purge, kold);
                move_columns(&work[ialpha], sizeof(*work), 1, purge, kold);
                move_columns(&work[ibeta], sizeof(*work), 1, purge, kold);
                rnorm = work[ibeta + kold - 1];
                doption[0] = 0.0f;  // Use full reorthogonalization, as after a restart below
                iter++;
                continue;
            }

            // Otherwise, start again from one vector, the sum of the wanted left Ritz vectors.
            // Exact shifts, if they worked, would also give a combination of these vectors
            // (Morgan 1996).
            if ((which == 0) && sis_split(dim, &work[ialpha], &work[ibeta], eps * anorm))
            {
                BLAS_FUNC(scopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
                BLAS_FUNC(scopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);
                ssum_smallest((dim == m), dim, *neig, &work[ialpha1], &work[ibeta1], &work[ip], &work[iq],
                              &work[iwrk], &work[ibnd]);
                sgemm_ovwr_left(0, m, 1, dim + 1, 1.0f, U, ldu, &work[ibnd], dim + 1, &work[iwrk], lwrk);
                rnorm = BLAS_FUNC(snrm2)(&m, U, &int1);
                kold = 0;  // Keep no columns
                iter++;
                continue;
            }

            if (p < 0)
            {
                k = snum_keep(dim, *neig, nconv, &work[ialpha1]);
                kold = k;
            }

            // Implicit restart:
            // Apply shifts mu_1, mu_2,...,mu_p to "back up" the
            // bidiagonalization (dim-k) steps to
            //
            //      A V_{k}^{+} = U_{k+1}^{+} B_{k}^{+}
            // corresponding to starting vector
            //      u_1^{+} = \prod_{i=1}^{p} (A A^T - mu_i^2) u_1
            //
            // We use exact shifts mu_i for which the relative gap between mu_i
            // and the lower bound on the k'th Ritzvalue is larger than doption[3]

            // Zero out shift array
            for (i = 0; i < dim - k; i++) { work[ishift + i] = 0.0f; }

            nshft = 0;
            if (which == 0)  // smallest
            {
                for (i = 0; i < dim - k; i++)
                {
                    relgap = (work[ialpha1 + i] - work[ibnd + i] - work[ialpha1 + dim - *neig - 1]);
                    if (relgap > doption[3] * work[ialpha1 + dim - *neig - 1])
                    {
                        work[ishift + nshft] = work[ialpha1 + i];
                    } else {
                        work[ishift + nshft] = work[ialpha1];
                    }
                    nshft++;
                }
            } else {  // largest
                for (i = dim - 1; i >= k; i--)
                {
                    relgap = work[ialpha1 + k - 1] - (work[ialpha1 + i] + work[ibnd + i]);
                    if (relgap > doption[3] * work[ialpha1 + k - 1])
                    {
                        work[ishift + nshft] = work[ialpha1 + i];
                    } else {
                        work[ishift + nshft] = 0.0f;
                    }
                    nshft++;
                }
            }

            // Apply shifts and accumulate rotations such that
            //   B_{dim}^{+} = P * B_{dim} * Q^T

            // Zero out rotation matrices and set to identity
            for (i = 0; i < (dim + 1) * (dim + 1); i++) { work[ip + i] = 0.0f; }
            for (i = 0; i < dim * dim; i++) { work[iq + i] = 0.0f; }

            // Set diagonal elements to 1 (identity matrices)
            for (i = 0; i < dim + 1; i++)
            {
                work[ip + i * (dim + 2)] = 1.0f;
            }
            for (i = 0; i < dim; i++)
            {
                work[iq + i * (dim + 1)] = 1.0f;
            }

            // Apply shifts
            for (i = dim - 1; i >= k; i--)
            {
                shift = work[ishift + dim - 1 - i];
                sbsvdstep(1, 1, dim + 1, dim, i + 1, shift, &work[ialpha], &work[ibeta],
                         &work[ip], dim + 1, &work[iq], dim);
            }

            // Compute first k+1 left and first k right updated Lanczos vectors
            //   U_{dim+1}^{+} = U_{dim+1} * P(:,1:k+1)
            //   V_{dim}^{+} = V_{dim} * Q(:,1:k)

            sgemm_ovwr_left(0, m, k + 1, dim + 1, 1.0f, U, ldu, &work[ip], dim + 1, &work[iwrk], lwrk / (k + 1));
            sgemm_ovwr_left(0, n, k, dim, 1.0f, V, ldv, &work[iq], dim, &work[iwrk], lwrk / k);

            rnorm = work[ibeta + k - 1];

            // Use full reorthogonalization from now on. After a restart, A * V = U * B is not
            // true to working precision, so the mu and nu recurrences in lanbpro estimate too
            // small a loss of orthogonality. Hernandez, Roman and Tomas (2008, section 3) also
            // found this necessary.
            doption[0] = 0.0f;
        }
        iter++;
    }

    // Not enough triplets converged within the allowed restarts
    if ((*info == 0) && (nconv < *neig)) { *info = -1; }

    // Calculate singular vectors if requested
    if ((nconv >= *neig || *info > 0) && (jobu || jobv))
    {
        BLAS_FUNC(scopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
        BLAS_FUNC(scopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);
        lwrk = lwrk + dim * dim + (dim + 1) * (dim + 1);
        sritzvec(which, jobu, jobv, m, n, nconv, dim, &work[ialpha1], &work[ibeta1], U, ldu, V, ldv, &work[ip], lwrk, iwork);
    }

    *neig = nconv;
}


void dlansvd_irl(int which, int jobu, int jobv, CBLAS_INT m, CBLAS_INT n, CBLAS_INT dim, CBLAS_INT p, CBLAS_INT *neig, CBLAS_INT maxiter,
                 PROPACK_aprod_d aprod, double* U, CBLAS_INT ldu, double* sigma, double* bnd, double* V, CBLAS_INT ldv,
                 double tolin, double* work, CBLAS_INT lwork, CBLAS_INT* iwork, double* doption, CBLAS_INT* ioption,
                 CBLAS_INT* info, double* dparm, CBLAS_INT* iparm, uint64_t* rng_state)
{
    // Parameters
    CBLAS_INT int1 = 1, int0 = 0;

    // Local variables
    CBLAS_INT k, i, ibnd, iwrk, ierr, ip, iq, nconv, lwrk, kold;
    CBLAS_INT ialpha, ibeta, ialpha1, ibeta1, ishift, nshft, lapinfo;
    double eps, eps34, epsn2, epsn, sfmin, anorm, rnorm, tol;
    double shift, relgap;
    CBLAS_INT iter;

    // Set machine dependent constants
    eps = DBL_EPSILON;
    eps34 = pow(eps, 3.0/4.0);
    epsn = (double)fmax(m, n) * eps / 2.0;
    epsn2 = sqrt((double)fmax(m, n)) * eps / 2.0;
    sfmin = DBL_MIN;

    // Guard against absurd arguments
    dim = int_min(int_min(dim, n + 1), m + 1);
    // A restart keeps k columns. If p is negative, num_keep chooses k at each restart.
    k = (p < 0) ? *neig : dim - p;
    tol = fmin(1.0, fmax(16.0 * eps, tolin));
    anorm = 0.0;

    // Set pointers into work array
    ibnd = 0;
    ialpha = ibnd + dim + 1;
    ibeta = ialpha + dim;
    ialpha1 = ibeta + dim;
    ibeta1 = ialpha1 + dim;
    ishift = ibeta1 + dim;
    ip = ishift + dim;
    iq = ip + (dim + 1) * (dim + 1);
    iwrk = iq + dim * dim;
    lwrk = lwork - iwrk;

    // Zero out work array sections
    for (i = 0; i < 8 * dim + 3 + 2 * dim * dim; i++) { work[i] = 0.0; }

    // Set up random starting vector if none is provided by the user
    rnorm = BLAS_FUNC(dnrm2)(&m, &U[0], &int1);
    if (rnorm == 0.0)
    {
        dgetu0(0, m, n, -1, 1, &U[0], &rnorm, U, ldu, aprod, dparm, iparm, &ierr, ioption[0], &anorm, &work[iwrk], rng_state);
    }

    iter = 0;
    *info = 0;
    nconv = 0;
    kold = 0;

    // Iterate until convergence...
    while ((nconv < *neig) && (iter < maxiter))
    {
        // Compute bidiagonalization A*V_{j} = U_{j+1}*B_{j}
        dlanbpro(m, n, kold, &dim, aprod, U, ldu, V, ldv, &work[ialpha], dim, &rnorm, &doption[0], &ioption[0], &work[iwrk], iwork, dparm, iparm, &ierr, rng_state);
        kold = k;

        // Compute and analyze SVD(B) and error bounds
        BLAS_FUNC(dcopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
        BLAS_FUNC(dcopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);

        // Zero out bounds array
        for (i = 0; i < dim + 1; i++) { work[ibnd + i] = 0.0; }

        // QR factorization of bidiagonal matrix. If U has m columns, its span is complete,
        // and the last row of B is zero.
        dbdqr((dim == m), 0, dim, &work[ialpha1], &work[ibeta1], &work[ibnd + dim - 1], &work[ibnd + dim], &work[ip], dim + 1);

        // SVD of bidiagonal matrix
        BLAS_FUNC(dbdsqr)("U", &dim, &int0, &int1, &int0, &work[ialpha1], &work[ibeta1], work, &int1, &work[ibnd], &int1, work, &int1, &work[iwrk], &lapinfo);

        // Update anorm estimate
        if (dim > 5)
        {
            anorm = work[ialpha1];
        } else {
            anorm = fmax(anorm, work[ialpha1]);
        }

        // Scale error bounds by rnorm. If V has n columns, its span is complete, and the
        // singular values of B are exact.
        for (i = 0; i < dim; i++)
        {
            work[ibnd + i] = (dim == n) ? 0.0 : fabs(rnorm * work[ibnd + i]);
        }

        // Refine error bounds using the "Gap theorem", but not for the smallest singular values.
        // The theorem needs the gap to every other singular value of A. A value that B does not
        // contain yet, such as the second copy of a repeated value, can make that gap much
        // smaller than it seems. The bounds without refinement are the residual norms; Baglama
        // and Reichel (2005, eq. 2.13) also test these.
        if (which != 0)
        {
            drefinebounds(int_min(m, n), int_min(dim, *neig), &work[ialpha1], &work[ibnd], epsn * anorm, eps34);
        }

        // Determine the number of converged singular values
        if (which == 0)  // smallest singular values
        {
            // An invariant subspace can have fewer than `neig` dimensions.
            i = int_max(dim - *neig, 0);
            nconv = 0;
            while (i < dim)
            {
                if (work[ibnd + i] <= tol * work[ialpha1])
                {
                    nconv++;
                    sigma[nconv - 1] = work[ialpha1 + i];
                    bnd[nconv - 1] = work[ibnd + i];
                }
                i++;
            }
        } else {  // largest singular values
            i = 0;
            nconv = 0;
            while (i < int_min(dim, *neig))
            {
                if (work[ibnd + i] <= tol * work[ialpha1 + i])
                {
                    sigma[nconv] = work[ialpha1 + i];
                    bnd[nconv] = work[ibnd + i];
                    nconv++;
                    i++;
                } else {
                    i = k + 1;
                }
            }
        }

        // Test if an invariant subspace has been found
        if (ierr < 0)
        {
            if (dim < k)
            {
                *info = dim;
            }
            break;
        }

        if (nconv < *neig)
        {
            // If a negligible element splits B, the shifts below act only on the first block
            // (Sorensen 1992, Remark 3; Lehoucq and Sorensen 1996, section 4.3), so restarts can
            // keep the wrong vectors forever. If the first block has no wanted values, discard
            // it, and extend the rest of the factorization.
            const CBLAS_INT purge = (which != 0) ? 0 : dnum_purge(
                dim, *neig, &work[ialpha], &work[ibeta], &work[ialpha1], eps * anorm, &work[ip], &work[iq], &work[iwrk]);
            if (purge > 0)
            {
                kold = dim - purge;
                move_columns(U, sizeof(*U), ldu, purge, kold + 1);
                move_columns(V, sizeof(*V), ldv, purge, kold);
                move_columns(&work[ialpha], sizeof(*work), 1, purge, kold);
                move_columns(&work[ibeta], sizeof(*work), 1, purge, kold);
                rnorm = work[ibeta + kold - 1];
                doption[0] = 0.0;  // Use full reorthogonalization, as after a restart below
                iter++;
                continue;
            }

            // Otherwise, start again from one vector, the sum of the wanted left Ritz vectors.
            // Exact shifts, if they worked, would also give a combination of these vectors
            // (Morgan 1996).
            if ((which == 0) && dis_split(dim, &work[ialpha], &work[ibeta], eps * anorm))
            {
                BLAS_FUNC(dcopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
                BLAS_FUNC(dcopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);
                dsum_smallest((dim == m), dim, *neig, &work[ialpha1], &work[ibeta1], &work[ip], &work[iq],
                              &work[iwrk], &work[ibnd]);
                dgemm_ovwr_left(0, m, 1, dim + 1, 1.0, U, ldu, &work[ibnd], dim + 1, &work[iwrk], lwrk);
                rnorm = BLAS_FUNC(dnrm2)(&m, U, &int1);
                kold = 0;  // Keep no columns
                iter++;
                continue;
            }

            if (p < 0)
            {
                k = dnum_keep(dim, *neig, nconv, &work[ialpha1]);
                kold = k;
            }

            // Implicit restart:
            // Apply shifts mu_1, mu_2,...,mu_p to "back up" the
            // bidiagonalization (dim-k) steps to
            //
            //      A V_{k}^{+} = U_{k+1}^{+} B_{k}^{+}
            // corresponding to starting vector
            //      u_1^{+} = \prod_{i=1}^{p} (A A^T - mu_i^2) u_1
            //
            // We use exact shifts mu_i for which the relative gap between mu_i
            // and the lower bound on the k'th Ritzvalue is larger than doption[3]

            // Zero out shift array
            for (i = 0; i < dim - k; i++) { work[ishift + i] = 0.0; }

            nshft = 0;
            if (which == 0)  // smallest
            {
                for (i = 0; i < dim - k; i++)
                {
                    relgap = (work[ialpha1 + i] - work[ibnd + i] - work[ialpha1 + dim - *neig - 1]);
                    if (relgap > doption[3] * work[ialpha1 + dim - *neig - 1])
                    {
                        work[ishift + nshft] = work[ialpha1 + i];
                    } else {
                        work[ishift + nshft] = work[ialpha1];
                    }
                    nshft++;
                }
            } else {  // largest
                for (i = dim - 1; i >= k; i--)
                {
                    relgap = work[ialpha1 + k - 1] - (work[ialpha1 + i] + work[ibnd + i]);
                    if (relgap > doption[3] * work[ialpha1 + k - 1])
                    {
                        work[ishift + nshft] = work[ialpha1 + i];
                    } else {
                        work[ishift + nshft] = 0.0;
                    }
                    nshft++;
                }
            }

            // Apply shifts and accumulate rotations such that
            //   B_{dim}^{+} = P * B_{dim} * Q^T

            // Zero out rotation matrices and set to identity
            for (i = 0; i < (dim + 1) * (dim + 1); i++) { work[ip + i] = 0.0; }
            for (i = 0; i < dim * dim; i++) { work[iq + i] = 0.0; }

            // Set diagonal elements to 1 (identity matrices)
            for (i = 0; i < dim + 1; i++)
            {
                work[ip + i * (dim + 2)] = 1.0;
            }
            for (i = 0; i < dim; i++)
            {
                work[iq + i * (dim + 1)] = 1.0;
            }

            // Apply shifts
            for (i = dim - 1; i >= k; i--)
            {
                shift = work[ishift + dim - 1 - i];
                dbsvdstep(1, 1, dim + 1, dim, i + 1, shift, &work[ialpha], &work[ibeta],
                         &work[ip], dim + 1, &work[iq], dim);
            }

            // Compute first k+1 left and first k right updated Lanczos vectors
            //   U_{dim+1}^{+} = U_{dim+1} * P(:,1:k+1)
            //   V_{dim}^{+} = V_{dim} * Q(:,1:k)

            dgemm_ovwr_left(0, m, k + 1, dim + 1, 1.0, U, ldu, &work[ip], dim + 1, &work[iwrk], lwrk / (k + 1));
            dgemm_ovwr_left(0, n, k, dim, 1.0, V, ldv, &work[iq], dim, &work[iwrk], lwrk / k);

            rnorm = work[ibeta + k - 1];

            // Use full reorthogonalization from now on. After a restart, A * V = U * B is not
            // true to working precision, so the mu and nu recurrences in lanbpro estimate too
            // small a loss of orthogonality. Hernandez, Roman and Tomas (2008, section 3) also
            // found this necessary.
            doption[0] = 0.0;
        }
        iter++;
    }

    // Not enough triplets converged within the allowed restarts
    if ((*info == 0) && (nconv < *neig)) { *info = -1; }

    // Calculate singular vectors if requested
    if ((nconv >= *neig || *info > 0) && (jobu || jobv))
    {
        BLAS_FUNC(dcopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
        BLAS_FUNC(dcopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);
        lwrk = lwrk + dim * dim + (dim + 1) * (dim + 1);
        dritzvec(which, jobu, jobv, m, n, nconv, dim, &work[ialpha1], &work[ibeta1], U, ldu, V, ldv, &work[ip], lwrk, iwork);
    }

    *neig = nconv;
}


void clansvd_irl(int which, int jobu, int jobv, CBLAS_INT m, CBLAS_INT n, CBLAS_INT dim, CBLAS_INT p, CBLAS_INT *neig, CBLAS_INT maxiter,
                 PROPACK_aprod_c aprod, PROPACK_CPLXF_TYPE* U, CBLAS_INT ldu, float* sigma, float* bnd,
                 PROPACK_CPLXF_TYPE* V, CBLAS_INT ldv, float tolin, float* work, CBLAS_INT lwork,
                 PROPACK_CPLXF_TYPE* cwork, CBLAS_INT lcwork, CBLAS_INT* iwork, float* soption,
                 CBLAS_INT* ioption, CBLAS_INT* info, PROPACK_CPLXF_TYPE* cparm, CBLAS_INT* iparm, uint64_t* rng_state)
{
    // Parameters
    CBLAS_INT int1 = 1, int0 = 0;

    // Local variables
    CBLAS_INT k, i, ibnd, iwrk, ierr, ip, iq, nconv, lwrk, kold;
    CBLAS_INT ialpha, ibeta, ialpha1, ibeta1, ishift, nshft, lapinfo;
    float eps, eps34, epsn2, epsn, sfmin, anorm, rnorm, tol;
    float shift, relgap;
    CBLAS_INT iter;

    // Set machine dependent constants
    eps = FLT_EPSILON;
    eps34 = powf(eps, 3.0f/4.0f);
    epsn = (float)int_max(m, n) * eps / 2.0f;
    epsn2 = sqrtf((float)int_max(m, n)) * eps / 2.0f;
    sfmin = FLT_MIN;

    // Guard against absurd arguments
    dim = int_min(int_min(dim, n + 1), m + 1);
    // A restart keeps k columns. If p is negative, num_keep chooses k at each restart.
    k = (p < 0) ? *neig : dim - p;
    tol = fminf(1.0f, fmaxf(16.0f * eps, tolin));
    anorm = 0.0f;

    // Set pointers into work array
    ibnd = 0;
    ialpha = ibnd + dim + 1;
    ibeta = ialpha + dim;
    ialpha1 = ibeta + dim;
    ibeta1 = ialpha1 + dim;
    ishift = ibeta1 + dim;
    ip = ishift + dim;
    iq = ip + (dim + 1) * (dim + 1);
    iwrk = iq + dim * dim;
    lwrk = lwork - iwrk;

    // Zero out work array sections
    for (i = 0; i < 8 * dim + 3 + 2 * dim * dim; i++) { work[i] = 0.0f; }

    // Set up random starting vector if none is provided by the user
    rnorm = BLAS_FUNC(scnrm2)(&m, U, &int1);
    if (rnorm == 0.0f)
    {
        cgetu0(0, m, n, -1, 1, U, &rnorm, U, ldu, aprod, cparm, iparm, &ierr, ioption[0], &anorm, cwork, rng_state);
    }

    iter = 0;
    *info = 0;
    nconv = 0;
    kold = 0;

    // Iterate until convergence...
    while ((nconv < *neig) && (iter < maxiter))
    {
        // Compute bidiagonalization A*V_{j} = U_{j+1}*B_{j}
        clanbpro(m, n, kold, &dim, aprod, U, ldu, V, ldv, &work[ialpha], dim, &rnorm, &soption[0], &ioption[0], &work[iwrk], cwork, iwork, cparm, iparm, &ierr, rng_state);
        kold = k;

        // Compute and analyze SVD(B) and error bounds
        BLAS_FUNC(scopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
        BLAS_FUNC(scopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);

        // Zero out bounds array
        for (i = 0; i < dim + 1; i++) { work[ibnd + i] = 0.0f; }

        // QR factorization of bidiagonal matrix. If U has m columns, its span is complete,
        // and the last row of B is zero.
        sbdqr((dim == m), 0, dim, &work[ialpha1], &work[ibeta1], &work[ibnd + dim - 1], &work[ibnd + dim], &work[ip], dim + 1);

        // SVD of bidiagonal matrix
        BLAS_FUNC(sbdsqr)("U", &dim, &int0, &int1, &int0, &work[ialpha1], &work[ibeta1], work, &int1, &work[ibnd], &int1, work, &int1, &work[iwrk], &lapinfo);

        // Update anorm estimate
        if (dim > 5)
        {
            anorm = work[ialpha1];
        } else {
            anorm = fmaxf(anorm, work[ialpha1]);
        }

        // Scale error bounds by rnorm. If V has n columns, its span is complete, and the
        // singular values of B are exact.
        for (i = 0; i < dim; i++) { work[ibnd + i] = (dim == n) ? 0.0f : fabsf(rnorm * work[ibnd + i]); }

        // Refine error bounds using the "Gap theorem", but not for the smallest singular values.
        // The theorem needs the gap to every other singular value of A. A value that B does not
        // contain yet, such as the second copy of a repeated value, can make that gap much
        // smaller than it seems. The bounds without refinement are the residual norms; Baglama
        // and Reichel (2005, eq. 2.13) also test these.
        if (which != 0)
        {
            srefinebounds(int_min(m, n), int_min(dim, *neig), &work[ialpha1], &work[ibnd], epsn * anorm, eps34);
        }

        // Determine the number of converged singular values
        if (which == 0)  // smallest singular values
        {
            // An invariant subspace can have fewer than `neig` dimensions.
            i = int_max(dim - *neig, 0);
            nconv = 0;
            while (i < dim)
            {
                if (work[ibnd + i] <= tol * work[ialpha1])
                {
                    nconv++;
                    sigma[nconv - 1] = work[ialpha1 + i];
                    bnd[nconv - 1] = work[ibnd + i];
                }
                i++;
            }
        } else {  // largest singular values
            i = 0;
            nconv = 0;
            while (i < int_min(dim, *neig))
            {
                if (work[ibnd + i] <= tol * work[ialpha1 + i])
                {
                    sigma[nconv] = work[ialpha1 + i];
                    bnd[nconv] = work[ibnd + i];
                    nconv++;
                    i++;
                } else {
                    i = k + 1;
                }
            }
        }

        // Test if an invariant subspace has been found
        if (ierr < 0)
        {
            if (dim < k)
            {
                *info = dim;
            }
            break;
        }

        if (nconv < *neig)
        {
            // If a negligible element splits B, the shifts below act only on the first block
            // (Sorensen 1992, Remark 3; Lehoucq and Sorensen 1996, section 4.3), so restarts can
            // keep the wrong vectors forever. If the first block has no wanted values, discard
            // it, and extend the rest of the factorization.
            const CBLAS_INT purge = (which != 0) ? 0 : snum_purge(
                dim, *neig, &work[ialpha], &work[ibeta], &work[ialpha1], eps * anorm, &work[ip], &work[iq], &work[iwrk]);
            if (purge > 0)
            {
                kold = dim - purge;
                move_columns(U, sizeof(*U), ldu, purge, kold + 1);
                move_columns(V, sizeof(*V), ldv, purge, kold);
                move_columns(&work[ialpha], sizeof(*work), 1, purge, kold);
                move_columns(&work[ibeta], sizeof(*work), 1, purge, kold);
                rnorm = work[ibeta + kold - 1];
                soption[0] = 0.0f;  // Use full reorthogonalization, as after a restart below
                iter++;
                continue;
            }

            // Otherwise, start again from one vector, the sum of the wanted left Ritz vectors.
            // Exact shifts, if they worked, would also give a combination of these vectors
            // (Morgan 1996).
            if ((which == 0) && sis_split(dim, &work[ialpha], &work[ibeta], eps * anorm))
            {
                BLAS_FUNC(scopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
                BLAS_FUNC(scopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);
                ssum_smallest((dim == m), dim, *neig, &work[ialpha1], &work[ibeta1], &work[ip], &work[iq],
                              &work[iwrk], &work[ibnd]);
                csgemm_ovwr_left(0, m, 1, dim + 1, U, ldu, &work[ibnd], dim + 1, cwork, lcwork);
                rnorm = BLAS_FUNC(scnrm2)(&m, U, &int1);
                kold = 0;  // Keep no columns
                iter++;
                continue;
            }

            if (p < 0)
            {
                k = snum_keep(dim, *neig, nconv, &work[ialpha1]);
                kold = k;
            }

            // Implicit restart:
            // Apply shifts mu_1, mu_2,...,mu_p to "back up" the
            // bidiagonalization (dim-k) steps to
            //
            //      A V_{k}^{+} = U_{k+1}^{+} B_{k}^{+}
            // corresponding to starting vector
            //      u_1^{+} = \prod_{i=1}^{p} (A A^T - mu_i^2) u_1
            //
            // We use exact shifts mu_i for which the relative gap between mu_i
            // and the lower bound on the k'th Ritzvalue is larger than soption[3]

            // Zero out shift array
            for (i = 0; i < dim - k; i++) { work[ishift + i] = 0.0f; }

            nshft = 0;
            if (which == 0)  // smallest
            {
                for (i = 0; i < dim - k; i++)
                {
                    relgap = (work[ialpha1 + i] - work[ibnd + i] - work[ialpha1 + dim - *neig - 1]);
                    if (relgap > soption[3] * work[ialpha1 + dim - *neig - 1])
                    {
                        work[ishift + nshft] = work[ialpha1 + i];
                    } else {
                        work[ishift + nshft] = work[ialpha1];
                    }
                    nshft++;
                }
            } else {  // largest
                for (i = dim - 1; i >= k; i--)
                {
                    relgap = work[ialpha1 + k - 1] - (work[ialpha1 + i] + work[ibnd + i]);
                    if (relgap > soption[3] * work[ialpha1 + k - 1])
                    {
                        work[ishift + nshft] = work[ialpha1 + i];
                    } else {
                        work[ishift + nshft] = 0.0f;
                    }
                    nshft++;
                }
            }

            // Apply shifts and accumulate rotations such that
            //   B_{dim}^{+} = P * B_{dim} * Q^T

            // Zero out rotation matrices and set to identity
            for (i = 0; i < (dim + 1) * (dim + 1); i++) { work[ip + i] = 0.0f; }
            for (i = 0; i < dim * dim; i++) { work[iq + i] = 0.0f; }

            // Set diagonal elements to 1 (identity matrices)
            for (i = 0; i < dim + 1; i++)
            {
                work[ip + i * (dim + 2)] = 1.0f;
            }
            for (i = 0; i < dim; i++)
            {
                work[iq + i * (dim + 1)] = 1.0f;
            }

            // Apply shifts
            for (i = dim - 1; i >= k; i--)
            {
                shift = work[ishift + dim - 1 - i];
                sbsvdstep(1, 1, dim + 1, dim, i + 1, shift, &work[ialpha], &work[ibeta],
                         &work[ip], dim + 1, &work[iq], dim);
            }

            // Compute first k+1 left and first k right updated Lanczos vectors
            //   U_{dim+1}^{+} = U_{dim+1} * P(:,1:k+1)
            //   V_{dim}^{+} = V_{dim} * Q(:,1:k)

            csgemm_ovwr_left(0, m, k + 1, dim + 1, U, ldu, &work[ip], dim + 1, cwork, lcwork / (k + 1));
            csgemm_ovwr_left(0, n, k, dim, V, ldv, &work[iq], dim, cwork, lcwork / k);

            rnorm = work[ibeta + k - 1];

            // Use full reorthogonalization from now on. After a restart, A * V = U * B is not
            // true to working precision, so the mu and nu recurrences in lanbpro estimate too
            // small a loss of orthogonality. Hernandez, Roman and Tomas (2008, section 3) also
            // found this necessary.
            soption[0] = 0.0f;
        }
        iter++;
    }

    // Not enough triplets converged within the allowed restarts
    if ((*info == 0) && (nconv < *neig)) { *info = -1; }

    // Calculate singular vectors if requested
    if ((nconv >= *neig || *info > 0) && (jobu || jobv))
    {
        BLAS_FUNC(scopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
        BLAS_FUNC(scopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);
        lwrk = lwrk + dim * dim + (dim + 1) * (dim + 1);
        critzvec(which, jobu, jobv, m, n, nconv, dim, &work[ialpha1], &work[ibeta1], U, ldu, V, ldv, &work[ip], lwrk, cwork, lcwork, iwork);
    }

    *neig = nconv;
}


void zlansvd_irl(int which, int jobu, int jobv, CBLAS_INT m, CBLAS_INT n, CBLAS_INT dim, CBLAS_INT p, CBLAS_INT *neig, CBLAS_INT maxiter,
                 PROPACK_aprod_z aprod, PROPACK_CPLX_TYPE* U, CBLAS_INT ldu, double* sigma, double* bnd,
                 PROPACK_CPLX_TYPE* V, CBLAS_INT ldv, double tolin, double* work, CBLAS_INT lwork,
                 PROPACK_CPLX_TYPE* zwork, CBLAS_INT lzwork, CBLAS_INT* iwork, double* doption,
                 CBLAS_INT* ioption, CBLAS_INT* info, PROPACK_CPLX_TYPE* zparm, CBLAS_INT* iparm, uint64_t* rng_state)
{
    // Parameters
    CBLAS_INT int1 = 1, int0 = 0;

    // Local variables
    CBLAS_INT k, i, ibnd, iwrk, ierr, ip, iq, nconv, lwrk, kold;
    CBLAS_INT ialpha, ibeta, ialpha1, ibeta1, ishift, nshft, lapinfo;
    double eps, eps34, epsn2, epsn, sfmin, anorm, rnorm, tol;
    double shift, relgap;
    CBLAS_INT iter;

    // Set machine dependent constants
    eps = DBL_EPSILON;
    eps34 = pow(eps, 3.0/4.0);
    epsn = (double)int_max(m, n) * eps / 2.0;
    epsn2 = sqrt((double)int_max(m, n)) * eps / 2.0;
    sfmin = DBL_MIN;

    // Guard against absurd arguments
    dim = int_min(int_min(dim, n + 1), m + 1);
    // A restart keeps k columns. If p is negative, num_keep chooses k at each restart.
    k = (p < 0) ? *neig : dim - p;
    tol = fmin(1.0, fmax(16.0 * eps, tolin));
    anorm = 0.0;

    // Set pointers into work array
    ibnd = 0;
    ialpha = ibnd + dim + 1;
    ibeta = ialpha + dim;
    ialpha1 = ibeta + dim;
    ibeta1 = ialpha1 + dim;
    ishift = ibeta1 + dim;
    ip = ishift + dim;
    iq = ip + (dim + 1) * (dim + 1);
    iwrk = iq + dim * dim;
    lwrk = lwork - iwrk;

    // Zero out work array sections
    for (i = 0; i < 8 * dim + 3 + 2 * dim * dim; i++) { work[i] = 0.0; }

    // Set up random starting vector if none is provided by the user
    rnorm = BLAS_FUNC(dznrm2)(&m, U, &int1);
    if (rnorm == 0.0)
    {
        zgetu0(0, m, n, -1, 1, U, &rnorm, U, ldu, aprod, zparm, iparm, &ierr, ioption[0], &anorm, zwork, rng_state);
    }

    iter = 0;
    *info = 0;
    nconv = 0;
    kold = 0;

    // Iterate until convergence...
    while ((nconv < *neig) && (iter < maxiter))
    {
        // Compute bidiagonalization A*V_{j} = U_{j+1}*B_{j}
        zlanbpro(m, n, kold, &dim, aprod, U, ldu, V, ldv, &work[ialpha], dim, &rnorm, &doption[0], &ioption[0], &work[iwrk], zwork, iwork, zparm, iparm, &ierr, rng_state);
        kold = k;

        // Compute and analyze SVD(B) and error bounds
        BLAS_FUNC(dcopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
        BLAS_FUNC(dcopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);

        // Zero out bounds array
        for (i = 0; i < dim + 1; i++) { work[ibnd + i] = 0.0; }

        // QR factorization of bidiagonal matrix. If U has m columns, its span is complete,
        // and the last row of B is zero.
        dbdqr((dim == m), 0, dim, &work[ialpha1], &work[ibeta1], &work[ibnd + dim - 1], &work[ibnd + dim], &work[ip], dim + 1);

        // SVD of bidiagonal matrix
        BLAS_FUNC(dbdsqr)("U", &dim, &int0, &int1, &int0, &work[ialpha1], &work[ibeta1], work, &int1, &work[ibnd], &int1, work, &int1, &work[iwrk], &lapinfo);

        // Update anorm estimate
        if (dim > 5)
        {
            anorm = work[ialpha1];
        } else {
            anorm = fmax(anorm, work[ialpha1]);
        }

        // Scale error bounds by rnorm. If V has n columns, its span is complete, and the
        // singular values of B are exact.
        for (i = 0; i < dim; i++)
        {
            work[ibnd + i] = (dim == n) ? 0.0 : fabs(rnorm * work[ibnd + i]);
        }

        // Refine error bounds using the "Gap theorem", but not for the smallest singular values.
        // The theorem needs the gap to every other singular value of A. A value that B does not
        // contain yet, such as the second copy of a repeated value, can make that gap much
        // smaller than it seems. The bounds without refinement are the residual norms; Baglama
        // and Reichel (2005, eq. 2.13) also test these.
        if (which != 0)
        {
            drefinebounds(int_min(m, n), int_min(dim, *neig), &work[ialpha1], &work[ibnd], epsn * anorm, eps34);
        }

        // Determine the number of converged singular values
        if (which == 0)  // smallest singular values
        {
            // An invariant subspace can have fewer than `neig` dimensions.
            i = int_max(dim - *neig, 0);
            nconv = 0;
            while (i < dim)
            {
                if (work[ibnd + i] <= tol * work[ialpha1])
                {
                    nconv++;
                    sigma[nconv - 1] = work[ialpha1 + i];
                    bnd[nconv - 1] = work[ibnd + i];
                }
                i++;
            }
        } else {  // largest singular values
            i = 0;
            nconv = 0;
            while (i < int_min(dim, *neig))
            {
                if (work[ibnd + i] <= tol * work[ialpha1 + i])
                {
                    sigma[nconv] = work[ialpha1 + i];
                    bnd[nconv] = work[ibnd + i];
                    nconv++;
                    i++;
                } else {
                    i = k + 1;
                }
            }
        }

        // Test if an invariant subspace has been found
        if (ierr < 0)
        {
            if (dim < k)
            {
                *info = dim;
            }
            break;
        }

        if (nconv < *neig)
        {
            // If a negligible element splits B, the shifts below act only on the first block
            // (Sorensen 1992, Remark 3; Lehoucq and Sorensen 1996, section 4.3), so restarts can
            // keep the wrong vectors forever. If the first block has no wanted values, discard
            // it, and extend the rest of the factorization.
            const CBLAS_INT purge = (which != 0) ? 0 : dnum_purge(
                dim, *neig, &work[ialpha], &work[ibeta], &work[ialpha1], eps * anorm, &work[ip], &work[iq], &work[iwrk]);
            if (purge > 0)
            {
                kold = dim - purge;
                move_columns(U, sizeof(*U), ldu, purge, kold + 1);
                move_columns(V, sizeof(*V), ldv, purge, kold);
                move_columns(&work[ialpha], sizeof(*work), 1, purge, kold);
                move_columns(&work[ibeta], sizeof(*work), 1, purge, kold);
                rnorm = work[ibeta + kold - 1];
                doption[0] = 0.0;  // Use full reorthogonalization, as after a restart below
                iter++;
                continue;
            }

            // Otherwise, start again from one vector, the sum of the wanted left Ritz vectors.
            // Exact shifts, if they worked, would also give a combination of these vectors
            // (Morgan 1996).
            if ((which == 0) && dis_split(dim, &work[ialpha], &work[ibeta], eps * anorm))
            {
                BLAS_FUNC(dcopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
                BLAS_FUNC(dcopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);
                dsum_smallest((dim == m), dim, *neig, &work[ialpha1], &work[ibeta1], &work[ip], &work[iq],
                              &work[iwrk], &work[ibnd]);
                zdgemm_ovwr_left(0, m, 1, dim + 1, U, ldu, &work[ibnd], dim + 1, zwork, lzwork);
                rnorm = BLAS_FUNC(dznrm2)(&m, U, &int1);
                kold = 0;  // Keep no columns
                iter++;
                continue;
            }

            if (p < 0)
            {
                k = dnum_keep(dim, *neig, nconv, &work[ialpha1]);
                kold = k;
            }

            // Implicit restart:
            // Apply shifts mu_1, mu_2,...,mu_p to "back up" the
            // bidiagonalization (dim-k) steps to
            //
            //      A V_{k}^{+} = U_{k+1}^{+} B_{k}^{+}
            // corresponding to starting vector
            //      u_1^{+} = \prod_{i=1}^{p} (A A^T - mu_i^2) u_1
            //
            // We use exact shifts mu_i for which the relative gap between mu_i
            // and the lower bound on the k'th Ritzvalue is larger than doption[3]

            // Zero out shift array
            for (i = 0; i < dim - k; i++) { work[ishift + i] = 0.0; }

            nshft = 0;
            if (which == 0)  // smallest
            {
                for (i = 0; i < dim - k; i++)
                {
                    relgap = (work[ialpha1 + i] - work[ibnd + i] - work[ialpha1 + dim - *neig - 1]);
                    if (relgap > doption[3] * work[ialpha1 + dim - *neig - 1])
                    {
                        work[ishift + nshft] = work[ialpha1 + i];
                    } else {
                        work[ishift + nshft] = work[ialpha1];
                    }
                    nshft++;
                }
            } else {  // largest
                for (i = dim - 1; i >= k; i--)
                {
                    relgap = work[ialpha1 + k - 1] - (work[ialpha1 + i] + work[ibnd + i]);
                    if (relgap > doption[3] * work[ialpha1 + k - 1])
                    {
                        work[ishift + nshft] = work[ialpha1 + i];
                    } else {
                        work[ishift + nshft] = 0.0;
                    }
                    nshft++;
                }
            }

            // Apply shifts and accumulate rotations such that
            //   B_{dim}^{+} = P * B_{dim} * Q^T

            // Zero out rotation matrices and set to identity
            for (i = 0; i < (dim + 1) * (dim + 1); i++) { work[ip + i] = 0.0; }
            for (i = 0; i < dim * dim; i++) { work[iq + i] = 0.0; }

            // Set diagonal elements to 1 (identity matrices)
            for (i = 0; i < dim + 1; i++)
            {
                work[ip + i * (dim + 2)] = 1.0;
            }
            for (i = 0; i < dim; i++)
            {
                work[iq + i * (dim + 1)] = 1.0;
            }

            // Apply shifts
            for (i = dim - 1; i >= k; i--)
            {
                shift = work[ishift + dim - 1 - i];
                dbsvdstep(1, 1, dim + 1, dim, i + 1, shift, &work[ialpha], &work[ibeta],
                         &work[ip], dim + 1, &work[iq], dim);
            }

            // Compute first k+1 left and first k right updated Lanczos vectors
            //   U_{dim+1}^{+} = U_{dim+1} * P(:,1:k+1)
            //   V_{dim}^{+} = V_{dim} * Q(:,1:k)

            zdgemm_ovwr_left(0, m, k + 1, dim + 1, U, ldu, &work[ip], dim + 1, zwork, lzwork / (k + 1));
            zdgemm_ovwr_left(0, n, k, dim, V, ldv, &work[iq], dim, zwork, lzwork / k);

            rnorm = work[ibeta + k - 1];

            // Use full reorthogonalization from now on. After a restart, A * V = U * B is not
            // true to working precision, so the mu and nu recurrences in lanbpro estimate too
            // small a loss of orthogonality. Hernandez, Roman and Tomas (2008, section 3) also
            // found this necessary.
            doption[0] = 0.0;
        }
        iter++;
    }

    // Not enough triplets converged within the allowed restarts
    if ((*info == 0) && (nconv < *neig)) { *info = -1; }

    // Calculate singular vectors if requested
    if ((nconv >= *neig || *info > 0) && (jobu || jobv))
    {
        BLAS_FUNC(dcopy)(&dim, &work[ialpha], &int1, &work[ialpha1], &int1);
        BLAS_FUNC(dcopy)(&dim, &work[ibeta], &int1, &work[ibeta1], &int1);
        lwrk = lwrk + dim * dim + (dim + 1) * (dim + 1);
        zritzvec(which, jobu, jobv, m, n, nconv, dim, &work[ialpha1], &work[ibeta1], U, ldu, V, ldv, &work[ip], lwrk, zwork, lzwork, iwork);
    }

    *neig = nconv;
}

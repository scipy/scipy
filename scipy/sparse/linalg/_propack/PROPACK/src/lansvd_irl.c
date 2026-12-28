#include "../include/propack/propack.h"
#include <float.h>
#include <math.h>

#include "common.h"
#include "getu0.h"
#include "lanbpro.h"
#include "ritzvec.h"
#include "blaslapack_declarations.h"

/*
 * References for the comments in this file:
 *
 * J. Baglama and L. Reichel (2005), "Augmented implicitly restarted Lanczos bidiagonalization
 *     methods", SIAM J. Sci. Comput. 27(1), 19-42.
 * A. Breuer (2016), "New filtering strategies for implicitly restarted Lanczos iteration",
 *     Electron. Trans. Numer. Anal. 45, 16-32.
 * D. Calvetti, L. Reichel and D. C. Sorensen (1994), "An implicitly restarted Lanczos method for
 *     large symmetric eigenvalue problems", Electron. Trans. Numer. Anal. 2, 1-21.
 * V. Hernandez, J. E. Roman and A. Tomas (2008), "A robust and efficient parallel SVD solver based
 *     on restarted Lanczos bidiagonalization", Electron. Trans. Numer. Anal. 31, 68-85.
 * M. Stoll (2012), "A Krylov-Schur approach to the truncated SVD", Linear Algebra Appl. 436(8),
 *     2795-2806.
 * K. Wu and H. Simon (2000), "Thick-restart Lanczos method for large symmetric eigenvalue
 *     problems", SIAM J. Matrix Anal. Appl. 22(2), 602-616.
 */


static inline CBLAS_INT int_min(const CBLAS_INT a, const CBLAS_INT b) { return a < b ? a : b; }
static inline CBLAS_INT int_max(const CBLAS_INT a, const CBLAS_INT b) { return a > b ? a : b; }


/**
 * @brief Keep k singular triplets of the lower bidiagonal matrix B for a restart.
 *
 * Computes P and Q with orthonormal columns such that P^T * B * Q is lower bidiagonal, of size
 * (k + 1, k), and its singular values are the k largest or smallest ones of B. The last row of P
 * is zero except in the last column, so the Lanczos process can continue with that vector.
 *
 * In exact arithmetic, dim - k implicit QR sweeps with the other singular values as shifts give
 * the same result. With rounding errors, a sweep can fail to remove a value that has converged.
 * See M. Stoll, "A Krylov-Schur approach to the truncated SVD", Linear Algebra and its
 * Applications 436 (2012).
 *
 * @param which   Which singular values to keep, 0 for the smallest, 1 for the largest
 * @param dim     Number of columns of B
 * @param k       Number of singular triplets to keep
 * @param alpha   Diagonal of B, of size dim. Overwritten with the new one, of size k
 * @param beta    Subdiagonal of B, of size dim. Overwritten with the new one, of size k
 * @param Pt      Output array of size (dim + 1, dim + 1). The first k + 1 rows are P^T
 * @param Qt      Output array of size (dim, dim). The first k rows are Q^T
 * @param work    Real workspace array
 * @param lwork   Length of work, at least (k + 1) * (k + 5) + 4 * dim
 * @return        0 if successful, otherwise the error code of the LAPACK routine for the SVD
 */
static CBLAS_INT srestart(
    const int which, CBLAS_INT dim, CBLAS_INT k, float* alpha, float* beta, float* Pt, float* Qt,
    float* work, CBLAS_INT lwork)
{
    CBLAS_INT i, j, info, int0 = 0, int1 = 1, dimp1 = dim + 1, kp1 = k + 1;
    const CBLAS_INT first = (which == 0 ? dim - k : 0);
    float c1, c2, tmp, zero = 0.0f, one = 1.0f, minus_one = -1.0f;

    // Set pointers into work array
    float* G = work;
    float* d = &G[kp1 * kp1];
    float* e = &d[kp1];
    float* tauq = &e[kp1];
    float* taup = &tauq[kp1];
    float* wrk = &taup[kp1];
    CBLAS_INT lwrk = lwork - kp1 * (kp1 + 4);

    // B = P * diag(sigma) * Q^T, and the last row of Pt is the left null vector of B.
    BLAS_FUNC(slaset)("A", &dim, &dim, &zero, &one, Qt, &dim);
    sbdqr(0, 1, dim, alpha, beta, &c1, &c2, Pt, dimp1);
    BLAS_FUNC(sbdsqr)("U", &dim, &dim, &int0, &dimp1, alpha, beta, Qt, &dim, work, &int1, Pt, &dimp1, wrk, &info);
    if (info != 0) { return info; }

    // Move the wanted triplets to the first k rows, followed by the null vector.
    for (j = 0; j < dimp1; j++)
    {
        for (i = 0; i < k; i++) { Pt[i + j * dimp1] = Pt[first + i + j * dimp1]; }
        Pt[k + j * dimp1] = Pt[dim + j * dimp1];
    }
    for (j = 0; j < dim; j++)
    {
        for (i = 0; i < k; i++) { Qt[i + j * dim] = Qt[first + i + j * dim]; }
    }

    // Reduce G = [g, diag(sigma)] to upper bidiagonal form, where g is the last row of P.
    // This makes all entries of g zero except the first, and does not mix g with sigma.
    BLAS_FUNC(slaset)("A", &kp1, &kp1, &zero, &zero, G, &kp1);
    for (i = 0; i < kp1; i++) { G[i] = Pt[i + dim * dimp1]; }
    for (i = 0; i < k; i++) { G[i + (i + 1) * kp1] = alpha[first + i]; }
    BLAS_FUNC(sgebrd)(&kp1, &kp1, G, &kp1, d, e, tauq, taup, wrk, &lwrk, &info);
    BLAS_FUNC(sormbr)("Q", "L", "T", &kp1, &dimp1, &kp1, G, &kp1, tauq, Pt, &dimp1, wrk, &lwrk, &info);
    BLAS_FUNC(sormlq)("L", "N", &k, &dim, &k, &G[kp1], &kp1, taup, Qt, &dim, wrk, &lwrk, &info);

    // Reverse the order of the vectors to get a lower bidiagonal matrix.
    for (j = 0; j < dimp1; j++)
    {
        for (i = 0; i < k - i; i++)
        {
            tmp = Pt[i + j * dimp1];
            Pt[i + j * dimp1] = Pt[k - i + j * dimp1];
            Pt[k - i + j * dimp1] = tmp;
        }
    }
    for (j = 0; j < dim; j++)
    {
        for (i = 0; i < k - 1 - i; i++)
        {
            tmp = Qt[i + j * dim];
            Qt[i + j * dim] = Qt[k - 1 - i + j * dim];
            Qt[k - 1 - i + j * dim] = tmp;
        }
    }

    // Change the signs of the vectors such that alpha and beta are nonnegative, as they are
    // in the Lanczos process.
    int flip = 0;
    for (i = 0; i < k; i++)
    {
        j = k - 1 - i;
        if (e[i] < 0.0f) { flip = !flip; }
        if (flip) { BLAS_FUNC(sscal)(&dim, &minus_one, &Qt[j], &dim); }
        beta[j] = fabsf(e[i]);
        if (d[i + 1] < 0.0f) { flip = !flip; }
        if (flip) { BLAS_FUNC(sscal)(&dimp1, &minus_one, &Pt[j], &dimp1); }
        alpha[j] = fabsf(d[i + 1]);
    }

    return 0;
}


// See srestart.
static CBLAS_INT drestart(
    const int which, CBLAS_INT dim, CBLAS_INT k, double* alpha, double* beta, double* Pt, double* Qt,
    double* work, CBLAS_INT lwork)
{
    CBLAS_INT i, j, info, int0 = 0, int1 = 1, dimp1 = dim + 1, kp1 = k + 1;
    const CBLAS_INT first = (which == 0 ? dim - k : 0);
    double c1, c2, tmp, zero = 0.0, one = 1.0, minus_one = -1.0;

    // Set pointers into work array
    double* G = work;
    double* d = &G[kp1 * kp1];
    double* e = &d[kp1];
    double* tauq = &e[kp1];
    double* taup = &tauq[kp1];
    double* wrk = &taup[kp1];
    CBLAS_INT lwrk = lwork - kp1 * (kp1 + 4);

    // B = P * diag(sigma) * Q^T, and the last row of Pt is the left null vector of B.
    BLAS_FUNC(dlaset)("A", &dim, &dim, &zero, &one, Qt, &dim);
    dbdqr(0, 1, dim, alpha, beta, &c1, &c2, Pt, dimp1);
    BLAS_FUNC(dbdsqr)("U", &dim, &dim, &int0, &dimp1, alpha, beta, Qt, &dim, work, &int1, Pt, &dimp1, wrk, &info);
    if (info != 0) { return info; }

    // Move the wanted triplets to the first k rows, followed by the null vector.
    for (j = 0; j < dimp1; j++)
    {
        for (i = 0; i < k; i++) { Pt[i + j * dimp1] = Pt[first + i + j * dimp1]; }
        Pt[k + j * dimp1] = Pt[dim + j * dimp1];
    }
    for (j = 0; j < dim; j++)
    {
        for (i = 0; i < k; i++) { Qt[i + j * dim] = Qt[first + i + j * dim]; }
    }

    // Reduce G = [g, diag(sigma)] to upper bidiagonal form, where g is the last row of P.
    // This makes all entries of g zero except the first, and does not mix g with sigma.
    BLAS_FUNC(dlaset)("A", &kp1, &kp1, &zero, &zero, G, &kp1);
    for (i = 0; i < kp1; i++) { G[i] = Pt[i + dim * dimp1]; }
    for (i = 0; i < k; i++) { G[i + (i + 1) * kp1] = alpha[first + i]; }
    BLAS_FUNC(dgebrd)(&kp1, &kp1, G, &kp1, d, e, tauq, taup, wrk, &lwrk, &info);
    BLAS_FUNC(dormbr)("Q", "L", "T", &kp1, &dimp1, &kp1, G, &kp1, tauq, Pt, &dimp1, wrk, &lwrk, &info);
    BLAS_FUNC(dormlq)("L", "N", &k, &dim, &k, &G[kp1], &kp1, taup, Qt, &dim, wrk, &lwrk, &info);

    // Reverse the order of the vectors to get a lower bidiagonal matrix.
    for (j = 0; j < dimp1; j++)
    {
        for (i = 0; i < k - i; i++)
        {
            tmp = Pt[i + j * dimp1];
            Pt[i + j * dimp1] = Pt[k - i + j * dimp1];
            Pt[k - i + j * dimp1] = tmp;
        }
    }
    for (j = 0; j < dim; j++)
    {
        for (i = 0; i < k - 1 - i; i++)
        {
            tmp = Qt[i + j * dim];
            Qt[i + j * dim] = Qt[k - 1 - i + j * dim];
            Qt[k - 1 - i + j * dim] = tmp;
        }
    }

    // Change the signs of the vectors such that alpha and beta are nonnegative, as they are
    // in the Lanczos process.
    int flip = 0;
    for (i = 0; i < k; i++)
    {
        j = k - 1 - i;
        if (e[i] < 0.0) { flip = !flip; }
        if (flip) { BLAS_FUNC(dscal)(&dim, &minus_one, &Qt[j], &dim); }
        beta[j] = fabs(e[i]);
        if (d[i + 1] < 0.0) { flip = !flip; }
        if (flip) { BLAS_FUNC(dscal)(&dimp1, &minus_one, &Pt[j], &dimp1); }
        alpha[j] = fabs(d[i + 1]);
    }

    return 0;
}


/**
 * @brief Choose how many of the smallest singular triplets to keep at a restart.
 *
 * If a restart keeps more triplets, then each later step reduces the error more, but there are
 * fewer steps before the next restart. With q triplets kept, there are dim - q steps, and each
 * reduces the residual by a factor proportional to exp(-sqrt(gamma)), where
 *
 *     gamma = (next^2 - wanted^2) / (largest^2 - wanted^2)
 *
 * `wanted` is the largest of the wanted singular values, and `next` is the smallest one that is
 * not kept. So the best q maximizes xi = (dim - q) * sqrt(gamma). This strategy, and the limit
 * (3 * dim + 2 * nconv) / 5 for q, are from Wu and Simon (2000), section 4. The eigenvalues in
 * that paper are the squares of the singular values here.
 *
 * In a small subspace, the restarts can fall into a cycle: every second one removes almost the
 * same values, and there is little progress. Calvetti et al. (1994), section 3, and Breuer
 * (2016), section 2, describe this for eigenvalues, and use other shifts to prevent it. A
 * thick restart has no shifts, so instead, every 16th restart keeps only half of the extra
 * triplets, those that are not wanted. The number 16 is empirical.
 *
 * @param dim     Number of singular values of B
 * @param neig    Number of wanted singular values
 * @param nconv   Number of converged singular values
 * @param theta   Singular values of B, in descending order
 * @param iter    Number of earlier restarts
 * @return        Number of triplets to keep, at least neig
 */
static CBLAS_INT snum_keep(const CBLAS_INT dim, const CBLAS_INT neig, const CBLAS_INT nconv, const float* theta,
                           const CBLAS_INT iter)
{
    const CBLAS_INT limit = int_min((3 * dim + 2 * nconv) / 5, dim - 2);
    const float wanted = theta[dim - neig] / theta[0];
    CBLAS_INT keep = neig;
    float best = 0.0f;

    for (CBLAS_INT q = neig; q <= limit; q++)
    {
        const float next = theta[dim - 1 - q] / theta[0];
        // Leave out the denominator of gamma, because it is the same for every q.
        const float xi = (dim - q) * sqrtf((next - wanted) * (next + wanted));
        if (xi > best) { best = xi; keep = q; }
    }

    if (iter % 16 == 15) { keep = (neig + keep) / 2; }  // Break a possible cycle
    return keep;
}


// See snum_keep.
static CBLAS_INT dnum_keep(const CBLAS_INT dim, const CBLAS_INT neig, const CBLAS_INT nconv, const double* theta,
                           const CBLAS_INT iter)
{
    const CBLAS_INT limit = int_min((3 * dim + 2 * nconv) / 5, dim - 2);
    const double wanted = theta[dim - neig] / theta[0];
    CBLAS_INT keep = neig;
    double best = 0.0;

    for (CBLAS_INT q = neig; q <= limit; q++)
    {
        const double next = theta[dim - 1 - q] / theta[0];
        // Leave out the denominator of gamma, because it is the same for every q.
        const double xi = (dim - q) * sqrt((next - wanted) * (next + wanted));
        if (xi > best) { best = xi; keep = q; }
    }

    if (iter % 16 == 15) { keep = (neig + keep) / 2; }  // Break a possible cycle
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
    CBLAS_INT ialpha, ibeta, ialpha1, ibeta1, lapinfo;
    float eps, eps34, epsn2, epsn, sfmin, anorm, rnorm, tol;
    CBLAS_INT iter;

    // Set machine dependent constants
    eps = FLT_EPSILON;
    eps34 = powf(eps, 3.0f/4.0f);
    epsn = (float)int_max(m, n) * eps / 2.0f;
    epsn2 = sqrtf((float)int_max(m, n)) * eps / 2.0f;
    sfmin = FLT_MIN;

    // Guard against absurd arguments
    dim = int_min(int_min(dim, n + 1), m + 1);
    // If p is negative, [sd]num_keep chooses k at each restart.
    k = (p < 0) ? *neig : dim - p;
    tol = fminf(1.0f, fmaxf(16.0f * eps, tolin));
    anorm = 0.0f;

    // Set pointers into work array
    ibnd = 0;
    ialpha = ibnd + dim + 1;
    ibeta = ialpha + dim;
    ialpha1 = ibeta + dim;
    ibeta1 = ialpha1 + dim;
    ip = ibeta1 + dim;
    iq = ip + (dim + 1) * (dim + 1);
    iwrk = iq + dim * dim;
    lwrk = lwork - iwrk;

    // Zero out work array sections
    for (i = 0; i < iwrk; i++) { work[i] = 0.0f; }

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

        // QR factorization of bidiagonal matrix. Its last row is zero only if U is square.
        sbdqr((dim == m), 0, dim, &work[ialpha1], &work[ibeta1],
              &work[ibnd + dim - 1], &work[ibnd + dim], &work[ip], dim + 1);

        // SVD of bidiagonal matrix
        BLAS_FUNC(sbdsqr)("U", &dim, &int0, &int1, &int0, &work[ialpha1], &work[ibeta1], work, &int1,
                &work[ibnd], &int1, work, &int1, &work[iwrk], &lapinfo);

        // Update anorm estimate. For the smallest values, keep the maximum, because a restart
        // removes the largest values from B.
        if ((dim > 5) && (which != 0))
        {
            anorm = work[ialpha1];
        } else {
            anorm = fmaxf(anorm, work[ialpha1]);
        }

        // Scale error bounds by rnorm. If V is square, then the singular values are exact.
        for (i = 0; i < dim; i++)
        {
            work[ibnd + i] = (dim == n) ? 0.0f : fabsf(rnorm * work[ibnd + i]);
        }

        // Refine error bounds using the "Gap theorem", but not for the smallest singular values. The
        // theorem needs the gap to every singular value of A, and B has only those found so far. The
        // second copy of a repeated value appears late, and until then the gap seems too large.
        // Baglama and Reichel (2005), equation 2.13, also test the bounds without refinement.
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
                if (work[ibnd + i] <= fmaxf(tol * work[ialpha1 + i], 16.0f * eps * anorm))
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
            if (p < 0)
            {
                k = snum_keep(dim, *neig, nconv, &work[ialpha1], iter);
                kold = k;
            }

            // After a restart, the relation A * V = U * B has larger rounding errors than [sdcz]lanbpro
            // assumes, so its estimates of the loss of orthogonality are too small. From now on, use full
            // reorthogonalization (delta = 0). The cost is acceptable, because a search with restarts has
            // few vectors; see Stoll (2012), section 6. That paper and Hernandez et al. (2008) also
            // combine restarts with full reorthogonalization, but of only one of U and V.
            doption[0] = 0.0f;

            // Restart: replace the basis by U_{dim+1} * P and V_{dim} * Q, which keeps the k
            // wanted singular triplets of B.
            lapinfo = srestart(which, dim, k, &work[ialpha], &work[ibeta], &work[ip], &work[iq], &work[iwrk], lwrk);
            if (lapinfo != 0) { break; }

            sgemm_ovwr_left(1, m, k + 1, dim + 1, 1.0f, U, ldu, &work[ip], dim + 1, &work[iwrk], lwrk / (k + 1));
            sgemm_ovwr_left(1, n, k, dim, 1.0f, V, ldv, &work[iq], dim, &work[iwrk], lwrk / k);

            rnorm = work[ibeta + k - 1];
        }
        iter++;
    }

    // Report values that did not converge within maxiter restarts.
    if ((nconv < *neig) && (*info == 0)) { *info = -1; }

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
    CBLAS_INT ialpha, ibeta, ialpha1, ibeta1, lapinfo;
    double eps, eps34, epsn2, epsn, sfmin, anorm, rnorm, tol;
    CBLAS_INT iter;

    // Set machine dependent constants
    eps = DBL_EPSILON;
    eps34 = pow(eps, 3.0/4.0);
    epsn = (double)fmax(m, n) * eps / 2.0;
    epsn2 = sqrt((double)fmax(m, n)) * eps / 2.0;
    sfmin = DBL_MIN;

    // Guard against absurd arguments
    dim = int_min(int_min(dim, n + 1), m + 1);
    // If p is negative, [sd]num_keep chooses k at each restart.
    k = (p < 0) ? *neig : dim - p;
    tol = fmin(1.0, fmax(16.0 * eps, tolin));
    anorm = 0.0;

    // Set pointers into work array
    ibnd = 0;
    ialpha = ibnd + dim + 1;
    ibeta = ialpha + dim;
    ialpha1 = ibeta + dim;
    ibeta1 = ialpha1 + dim;
    ip = ibeta1 + dim;
    iq = ip + (dim + 1) * (dim + 1);
    iwrk = iq + dim * dim;
    lwrk = lwork - iwrk;

    // Zero out work array sections
    for (i = 0; i < iwrk; i++) { work[i] = 0.0; }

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

        // QR factorization of bidiagonal matrix. Its last row is zero only if U is square.
        dbdqr((dim == m), 0, dim, &work[ialpha1], &work[ibeta1], &work[ibnd + dim - 1], &work[ibnd + dim], &work[ip], dim + 1);

        // SVD of bidiagonal matrix
        BLAS_FUNC(dbdsqr)("U", &dim, &int0, &int1, &int0, &work[ialpha1], &work[ibeta1], work, &int1, &work[ibnd], &int1, work, &int1, &work[iwrk], &lapinfo);

        // Update anorm estimate. For the smallest values, keep the maximum, because a restart
        // removes the largest values from B.
        if ((dim > 5) && (which != 0))
        {
            anorm = work[ialpha1];
        } else {
            anorm = fmax(anorm, work[ialpha1]);
        }

        // Scale error bounds by rnorm. If V is square, then the singular values are exact.
        for (i = 0; i < dim; i++)
        {
            work[ibnd + i] = (dim == n) ? 0.0 : fabs(rnorm * work[ibnd + i]);
        }

        // Refine error bounds using the "Gap theorem", but not for the smallest singular values. The
        // theorem needs the gap to every singular value of A, and B has only those found so far. The
        // second copy of a repeated value appears late, and until then the gap seems too large.
        // Baglama and Reichel (2005), equation 2.13, also test the bounds without refinement.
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
                if (work[ibnd + i] <= fmax(tol * work[ialpha1 + i], 16.0 * eps * anorm))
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
            if (p < 0)
            {
                k = dnum_keep(dim, *neig, nconv, &work[ialpha1], iter);
                kold = k;
            }

            // After a restart, the relation A * V = U * B has larger rounding errors than [sdcz]lanbpro
            // assumes, so its estimates of the loss of orthogonality are too small. From now on, use full
            // reorthogonalization (delta = 0). The cost is acceptable, because a search with restarts has
            // few vectors; see Stoll (2012), section 6. That paper and Hernandez et al. (2008) also
            // combine restarts with full reorthogonalization, but of only one of U and V.
            doption[0] = 0.0;

            // Restart: replace the basis by U_{dim+1} * P and V_{dim} * Q, which keeps the k
            // wanted singular triplets of B.
            lapinfo = drestart(which, dim, k, &work[ialpha], &work[ibeta], &work[ip], &work[iq], &work[iwrk], lwrk);
            if (lapinfo != 0) { break; }

            dgemm_ovwr_left(1, m, k + 1, dim + 1, 1.0, U, ldu, &work[ip], dim + 1, &work[iwrk], lwrk / (k + 1));
            dgemm_ovwr_left(1, n, k, dim, 1.0, V, ldv, &work[iq], dim, &work[iwrk], lwrk / k);

            rnorm = work[ibeta + k - 1];
        }
        iter++;
    }

    // Report values that did not converge within maxiter restarts.
    if ((nconv < *neig) && (*info == 0)) { *info = -1; }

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
    CBLAS_INT ialpha, ibeta, ialpha1, ibeta1, lapinfo;
    float eps, eps34, epsn2, epsn, sfmin, anorm, rnorm, tol;
    CBLAS_INT iter;

    // Set machine dependent constants
    eps = FLT_EPSILON;
    eps34 = powf(eps, 3.0f/4.0f);
    epsn = (float)int_max(m, n) * eps / 2.0f;
    epsn2 = sqrtf((float)int_max(m, n)) * eps / 2.0f;
    sfmin = FLT_MIN;

    // Guard against absurd arguments
    dim = int_min(int_min(dim, n + 1), m + 1);
    // If p is negative, [sd]num_keep chooses k at each restart.
    k = (p < 0) ? *neig : dim - p;
    tol = fminf(1.0f, fmaxf(16.0f * eps, tolin));
    anorm = 0.0f;

    // Set pointers into work array
    ibnd = 0;
    ialpha = ibnd + dim + 1;
    ibeta = ialpha + dim;
    ialpha1 = ibeta + dim;
    ibeta1 = ialpha1 + dim;
    ip = ibeta1 + dim;
    iq = ip + (dim + 1) * (dim + 1);
    iwrk = iq + dim * dim;
    lwrk = lwork - iwrk;

    // Zero out work array sections
    for (i = 0; i < iwrk; i++) { work[i] = 0.0f; }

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

        // QR factorization of bidiagonal matrix. Its last row is zero only if U is square.
        sbdqr((dim == m), 0, dim, &work[ialpha1], &work[ibeta1], &work[ibnd + dim - 1], &work[ibnd + dim], &work[ip], dim + 1);

        // SVD of bidiagonal matrix
        BLAS_FUNC(sbdsqr)("U", &dim, &int0, &int1, &int0, &work[ialpha1], &work[ibeta1], work, &int1, &work[ibnd], &int1, work, &int1, &work[iwrk], &lapinfo);

        // Update anorm estimate. For the smallest values, keep the maximum, because a restart
        // removes the largest values from B.
        if ((dim > 5) && (which != 0))
        {
            anorm = work[ialpha1];
        } else {
            anorm = fmaxf(anorm, work[ialpha1]);
        }

        // Scale error bounds by rnorm. If V is square, then the singular values are exact.
        for (i = 0; i < dim; i++)
        {
            work[ibnd + i] = (dim == n) ? 0.0f : fabsf(rnorm * work[ibnd + i]);
        }

        // Refine error bounds using the "Gap theorem", but not for the smallest singular values. The
        // theorem needs the gap to every singular value of A, and B has only those found so far. The
        // second copy of a repeated value appears late, and until then the gap seems too large.
        // Baglama and Reichel (2005), equation 2.13, also test the bounds without refinement.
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
                if (work[ibnd + i] <= fmaxf(tol * work[ialpha1 + i], 16.0f * eps * anorm))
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
            if (p < 0)
            {
                k = snum_keep(dim, *neig, nconv, &work[ialpha1], iter);
                kold = k;
            }

            // After a restart, the relation A * V = U * B has larger rounding errors than [sdcz]lanbpro
            // assumes, so its estimates of the loss of orthogonality are too small. From now on, use full
            // reorthogonalization (delta = 0). The cost is acceptable, because a search with restarts has
            // few vectors; see Stoll (2012), section 6. That paper and Hernandez et al. (2008) also
            // combine restarts with full reorthogonalization, but of only one of U and V.
            soption[0] = 0.0f;

            // Restart: replace the basis by U_{dim+1} * P and V_{dim} * Q, which keeps the k
            // wanted singular triplets of B.
            lapinfo = srestart(which, dim, k, &work[ialpha], &work[ibeta], &work[ip], &work[iq], &work[iwrk], lwrk);
            if (lapinfo != 0) { break; }

            csgemm_ovwr_left(1, m, k + 1, dim + 1, U, ldu, &work[ip], dim + 1, cwork, lcwork / (k + 1));
            csgemm_ovwr_left(1, n, k, dim, V, ldv, &work[iq], dim, cwork, lcwork / k);

            rnorm = work[ibeta + k - 1];
        }
        iter++;
    }

    // Report values that did not converge within maxiter restarts.
    if ((nconv < *neig) && (*info == 0)) { *info = -1; }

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
    CBLAS_INT ialpha, ibeta, ialpha1, ibeta1, lapinfo;
    double eps, eps34, epsn2, epsn, sfmin, anorm, rnorm, tol;
    CBLAS_INT iter;

    // Set machine dependent constants
    eps = DBL_EPSILON;
    eps34 = pow(eps, 3.0/4.0);
    epsn = (double)int_max(m, n) * eps / 2.0;
    epsn2 = sqrt((double)int_max(m, n)) * eps / 2.0;
    sfmin = DBL_MIN;

    // Guard against absurd arguments
    dim = int_min(int_min(dim, n + 1), m + 1);
    // If p is negative, [sd]num_keep chooses k at each restart.
    k = (p < 0) ? *neig : dim - p;
    tol = fmin(1.0, fmax(16.0 * eps, tolin));
    anorm = 0.0;

    // Set pointers into work array
    ibnd = 0;
    ialpha = ibnd + dim + 1;
    ibeta = ialpha + dim;
    ialpha1 = ibeta + dim;
    ibeta1 = ialpha1 + dim;
    ip = ibeta1 + dim;
    iq = ip + (dim + 1) * (dim + 1);
    iwrk = iq + dim * dim;
    lwrk = lwork - iwrk;

    // Zero out work array sections
    for (i = 0; i < iwrk; i++) { work[i] = 0.0; }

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

        // QR factorization of bidiagonal matrix. Its last row is zero only if U is square.
        dbdqr((dim == m), 0, dim, &work[ialpha1], &work[ibeta1], &work[ibnd + dim - 1], &work[ibnd + dim], &work[ip], dim + 1);

        // SVD of bidiagonal matrix
        BLAS_FUNC(dbdsqr)("U", &dim, &int0, &int1, &int0, &work[ialpha1], &work[ibeta1], work, &int1, &work[ibnd], &int1, work, &int1, &work[iwrk], &lapinfo);

        // Update anorm estimate. For the smallest values, keep the maximum, because a restart
        // removes the largest values from B.
        if ((dim > 5) && (which != 0))
        {
            anorm = work[ialpha1];
        } else {
            anorm = fmax(anorm, work[ialpha1]);
        }

        // Scale error bounds by rnorm. If V is square, then the singular values are exact.
        for (i = 0; i < dim; i++)
        {
            work[ibnd + i] = (dim == n) ? 0.0 : fabs(rnorm * work[ibnd + i]);
        }

        // Refine error bounds using the "Gap theorem", but not for the smallest singular values. The
        // theorem needs the gap to every singular value of A, and B has only those found so far. The
        // second copy of a repeated value appears late, and until then the gap seems too large.
        // Baglama and Reichel (2005), equation 2.13, also test the bounds without refinement.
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
                if (work[ibnd + i] <= fmax(tol * work[ialpha1 + i], 16.0 * eps * anorm))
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
            if (p < 0)
            {
                k = dnum_keep(dim, *neig, nconv, &work[ialpha1], iter);
                kold = k;
            }

            // After a restart, the relation A * V = U * B has larger rounding errors than [sdcz]lanbpro
            // assumes, so its estimates of the loss of orthogonality are too small. From now on, use full
            // reorthogonalization (delta = 0). The cost is acceptable, because a search with restarts has
            // few vectors; see Stoll (2012), section 6. That paper and Hernandez et al. (2008) also
            // combine restarts with full reorthogonalization, but of only one of U and V.
            doption[0] = 0.0;

            // Restart: replace the basis by U_{dim+1} * P and V_{dim} * Q, which keeps the k
            // wanted singular triplets of B.
            lapinfo = drestart(which, dim, k, &work[ialpha], &work[ibeta], &work[ip], &work[iq], &work[iwrk], lwrk);
            if (lapinfo != 0) { break; }

            zdgemm_ovwr_left(1, m, k + 1, dim + 1, U, ldu, &work[ip], dim + 1, zwork, lzwork / (k + 1));
            zdgemm_ovwr_left(1, n, k, dim, V, ldv, &work[iq], dim, zwork, lzwork / k);

            rnorm = work[ibeta + k - 1];
        }
        iter++;
    }

    // Report values that did not converge within maxiter restarts.
    if ((nconv < *neig) && (*info == 0)) { *info = -1; }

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

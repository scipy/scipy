cdef extern from "blaslapack_declarations.h" nogil:
    # The C header selects the integer width used by the linked LAPACK.
    ctypedef int CBLAS_INT
    const CBLAS_INT CBLAS_INT_MAX

    void dsterf "BLAS_FUNC(dsterf)"(CBLAS_INT *n, double *d, double *e,
                                   CBLAS_INT *info) noexcept
    void dstevr "BLAS_FUNC(dstevr)"(
        char *jobz, char *range, CBLAS_INT *n, double *d, double *e,
        double *vl, double *vu, CBLAS_INT *il, CBLAS_INT *iu, double *abstol,
        CBLAS_INT *m, double *w, double *z, CBLAS_INT *ldz, CBLAS_INT *isuppz,
        double *work, CBLAS_INT *lwork, CBLAS_INT *iwork, CBLAS_INT *liwork,
        CBLAS_INT *info) noexcept

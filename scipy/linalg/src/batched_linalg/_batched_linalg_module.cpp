#include "Python.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <new>
#include <tuple>
#include <type_traits>
#include <vector>
#include "numpy/arrayobject.h"
#include "numpy/npy_math.h"

#include "scipy_blas_defines.h"
#include "blas_calls.hpp"
#include "lapack_calls.hpp"
#include "wrapper_types.hpp"
#include "_linalg_bandwidth.h"
#include "_common_array_utils.hpp"

#include "_linalg_cholesky.hpp"
#include "_linalg_eig.hpp"
#include "_linalg_inv.hpp"
#include "_linalg_lstsq.hpp"
#include "_linalg_lu_det.hpp"
#include "_linalg_qr.hpp"
#include "_linalg_qr_update.hpp"
#include "_linalg_solve.hpp"
#include "_linalg_svd.hpp"


using namespace sp_linalg;


PyObject*
convert_vec_status(SliceStatusVec& vec_status);


/*
 * Minimal checks for an input array:
 *   - ndim >= 2
 *   - LAPACK-compatible dtype
 *   - aligned, in native byte order
 *
 * Sets an error if any of these is violated (users to bail out immediately).
 */
int _check_dtype_and_flags(PyArrayObject *ap_Am, const char *func) {
    int typenum = PyArray_TYPE(ap_Am);
    bool dtype_ok = (typenum == NPY_FLOAT32)
                     || (typenum == NPY_FLOAT64)
                     || (typenum == NPY_COMPLEX64)
                     || (typenum == NPY_COMPLEX128);

    if (!dtype_ok) {
        PyErr_Format(PyExc_TypeError, "scipy.linalg.%s: Expected an array of float32, float64, "
                     "complex64 or complex128.", func);
        return 0;
    }
    if (!PyArray_ISBEHAVED_RO(ap_Am)) {
        PyErr_Format(PyExc_TypeError, "scipy.linalg.%s: Expected an aligned array in native "
                     "byte order.", func);
        return 0;
    }

    int ndim = PyArray_NDIM(ap_Am);
    if (ndim < 2) {
        PyErr_Format(PyExc_ValueError, "scipy.linalg.%s: Expected at least a 2D array.", func);
        return 0;
    }

    return 1;
}


/// The real type number of the same precision: float32 for complex64, float64 for complex128.
static int
real_typenum(const int typenum) {
    return (typenum == NPY_COMPLEX64) ? NPY_FLOAT32 : (typenum == NPY_COMPLEX128) ? NPY_FLOAT64 : typenum;
}


/**
 * @brief Raise the Python exception for a failed batched call.
 *
 * @param status   The failure; any code except BatchCode::ok.
 * @param func     Public function name used in the message, e.g. "solve".
 * @param typenum  NumPy type number of the input; selects the s/d/c/z prefix of the routine.
 * @return NULL, with the exception set.
 */
static PyObject*
set_batch_error(const BatchStatus status, const char *func, const int typenum) {
    const char flavor = (typenum == NPY_FLOAT32) ? 's' : (typenum == NPY_FLOAT64) ? 'd' :
                        (typenum == NPY_COMPLEX64) ? 'c' : 'z';
    const int bits = (int)(8 * sizeof(CBLAS_INT));
    const char *ilp64 = sizeof(CBLAS_INT) < 8 ? ", hence an ILP64-enabled LAPACK is required" : "";
    switch (status.code) {
        case BatchCode::no_memory:
            return PyErr_Format(PyExc_MemoryError, "scipy.linalg.%s: could not allocate memory.", func);
        case BatchCode::too_large:
            if (status.routine && status.value < 0) {
                return PyErr_Format(PyExc_ValueError,
                    "scipy.linalg.%s: the workspace of %c%s exceeds the range of the %d-bit integers "
                    "of the LAPACK library%s.", func, flavor, status.routine, bits, ilp64);
            }
            if (status.routine) {
                return PyErr_Format(PyExc_ValueError,
                    "scipy.linalg.%s: the %lld-element workspace of %c%s exceeds the range of the "
                    "%d-bit integers of the LAPACK library%s.", func, (long long)status.value, flavor,
                    status.routine, bits, ilp64);
            }
            return PyErr_Format(PyExc_ValueError,
                "scipy.linalg.%s: the dimension %lld exceeds the range of the %d-bit integers of the "
                "LAPACK library%s.", func, (long long)status.value, bits, ilp64);
        case BatchCode::lapack_error:
            if (status.routine) {
                return PyErr_Format(PyExc_RuntimeError,
                    "scipy.linalg.%s: the LAPACK routine %c%s rejected its argument %lld.", func, flavor,
                    status.routine, -(long long)status.value);
            }
            return PyErr_Format(PyExc_RuntimeError,
                "scipy.linalg.%s: a LAPACK routine rejected one of its arguments.", func);
        case BatchCode::bad_dtype:
            return PyErr_Format(PyExc_TypeError, "scipy.linalg.%s: unsupported array dtype.", func);
        case BatchCode::unexpected_exception:
            return PyErr_Format(PyExc_RuntimeError,
                "scipy.linalg.%s: internal error, an unexpected C++ exception was thrown.", func);
        case BatchCode::ok:
            break;
        // no default label, so that the compiler warns about a missing code; see BatchCode
    }
    return PyErr_Format(PyExc_SystemError,
        "scipy.linalg.%s: internal error, a failure was signalled without an error code.", func);
}


static PyObject*
_linalg_inv(PyObject* Py_UNUSED(dummy), PyObject* args) {

    PyArrayObject* ap_Am = NULL;
    SliceStatusVec vec_status;
    St structure = St::NONE;
    int overwrite_a = 0;
    int lower = 0;

    // Get the input array
    if (!PyArg_ParseTuple(args, ("O!|npp"), &PyArray_Type, (PyObject **)&ap_Am, &structure, &overwrite_a, &lower)) {
        return NULL;
    }

    // Sanity check the input array
    if (!_check_dtype_and_flags(ap_Am, "inv")) {
        return NULL;
    }

    int typenum = PyArray_TYPE(ap_Am);
    int ndim = PyArray_NDIM(ap_Am);              // Number of dimensions
    npy_intp* shape = PyArray_SHAPE(ap_Am);      // Array shape
    npy_intp n = shape[ndim - 1];                // Slice size
    if (n != shape[ndim - 2]) {
        PyErr_SetString(PyExc_ValueError, "Last two dimensions of the input must be the same.");
        return NULL;
    }
    overwrite_a = overwrite_a && usable_in_place(ap_Am);

    // The output: a new array, or the input array itself when overwriting it
    OwnedArray ap_Ainv;
    if (overwrite_a) {
        Py_INCREF(ap_Am);
        ap_Ainv.reset(ap_Am);
    }
    else {
        ap_Ainv.reset((PyArrayObject *)PyArray_SimpleNew(ndim, shape, typenum));
        if (!ap_Ainv) { return NULL; }
    }

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _inverse<T>(ap_Am, ap_Ainv.get(), structure, lower, overwrite_a, vec_status);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "inv", typenum); }

    PyObject *ret_lst = convert_vec_status(vec_status);
    if (!ret_lst) { return NULL; }
    return Py_BuildValue("NN", PyArray_Return(ap_Ainv.release()), ret_lst);
}



static PyObject*
_linalg_solve(PyObject* Py_UNUSED(dummy), PyObject* args) {

    PyArrayObject *ap_Am = NULL;
    PyArrayObject *ap_b = NULL;
    SliceStatusVec vec_status;
    St structure = St::NONE;
    int overwrite_a = 0;
    int overwrite_b = 0;
    int transposed = 0;
    int lower=0;

    // Get the input array
    if (!PyArg_ParseTuple(args, "O!O!|npppp",
        &PyArray_Type, (PyObject **)&ap_Am,
        &PyArray_Type, (PyObject **)&ap_b,
        &structure,
        &lower, &transposed,
        &overwrite_a, &overwrite_b)
    ){
        return NULL;
    }

    // Sanity check the input array
    if (!_check_dtype_and_flags(ap_Am, "solve")) {
        return NULL;
    }
    if (!_check_dtype_and_flags(ap_b, "solve")) { return NULL; }

    // Sanity check shapes
    int typenum = PyArray_TYPE(ap_Am);
    if (PyArray_TYPE(ap_b) != typenum) {
        PyErr_SetString(PyExc_ValueError, "`a` and `b` must have the same dtype.");
        return NULL;
    }
    int ndim = PyArray_NDIM(ap_Am);
    npy_intp* shape = PyArray_SHAPE(ap_Am);
    if (shape[ndim - 1] != shape[ndim - 2]) {
        PyErr_SetString(PyExc_ValueError, "Last two dimensions of `a` must be the same.");
        return NULL;
    }

    // At the python call site,
    // 1) 1D `b` must have been converted in to 2D, and
    // 2) batch dimensions of `a` and `b` have been broadcast
    // Therefore, if `a.shape == (s, p, r, n, n)`, then `b.shape == (s, p, r, n, k)`
    // where `k` is the number of right-hand-sides.
    npy_intp ndim_b = PyArray_NDIM(ap_b);
    npy_intp *shape_b = PyArray_SHAPE(ap_b);

    if (ndim_b != ndim || !std::equal(shape, shape + ndim - 1, shape_b)) {
        PyErr_SetString(PyExc_ValueError, "`a` and `b` shape mismatch.");
        return NULL;
    }
    overwrite_a = overwrite_a && usable_in_place(ap_Am);
    overwrite_b = overwrite_b && usable_in_place(ap_b);

    // The output: a new array, or the input array `b` itself when overwriting it
    OwnedArray ap_x;
    if (overwrite_b) {
        Py_INCREF(ap_b);
        ap_x.reset(ap_b);
    }
    else {
        ap_x.reset((PyArrayObject *)PyArray_SimpleNew(ndim_b, shape_b, typenum));
        if (!ap_x) { return NULL; }
    }

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _solve<T>(ap_Am, ap_b, ap_x.get(), structure, lower, transposed, overwrite_a, overwrite_b, vec_status);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "solve", typenum); }

    PyObject *ret_lst = convert_vec_status(vec_status);
    if (!ret_lst) { return NULL; }
    return Py_BuildValue("NN", PyArray_Return(ap_x.release()), ret_lst);
}



static PyObject*
_linalg_qr(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_A = NULL;

    SliceStatusVec vec_status;
    int overwrite_a = 0;
    QR_mode mode = QR_mode::FULL;
    int pivoting = 0;

    // Get the input array
    if (!PyArg_ParseTuple(args, "O!|pnp", &PyArray_Type, (PyObject **)&ap_A, &overwrite_a, &mode, &pivoting)) {
        return NULL;
    }

    // Sanity check the input array
    if (!_check_dtype_and_flags(ap_A, "qr")) {
        return NULL;
    }

    int typenum = PyArray_TYPE(ap_A);
    int ndim = PyArray_NDIM(ap_A);
    npy_intp* shape = PyArray_SHAPE(ap_A);
    overwrite_a = overwrite_a && usable_in_place(ap_A);

    // -------------------------------------------------------------------
    // Conditionally allocate return objects
    // -------------------------------------------------------------------
    npy_intp M = shape[ndim-2], N = shape[ndim-1];
    npy_intp K = std::min(M, N);

    npy_intp shape_Q[NPY_MAXDIMS];
    npy_intp shape_R[NPY_MAXDIMS];
    std::copy(shape, shape + ndim, shape_Q);
    std::copy(shape, shape + ndim, shape_R);

    switch (mode) {
        case QR_mode::FULL:
        {
            shape_Q[ndim-1] = M;
            shape_R[ndim-1] = N;
            break;
        }

        case QR_mode::R:
        {
            // shape of `Q` irrelevant here
            shape_R[ndim-1] = N;
            break; // shape of `Q` irrelevant here
        }

        case QR_mode::RAW_MODE:
        {
            shape_Q[ndim-1] = N;
            shape_R[ndim-2] = K;
            shape_R[ndim-1] = N;
            break;
        }

        case QR_mode::ECONOMIC:
        {
            shape_Q[ndim-1] = K;
            shape_R[ndim-2] = K;
            shape_R[ndim-1] = N;
            break;
        }

        default:
            // an unknown mode would leave the output shapes unset
            return PyErr_Format(PyExc_ValueError, "scipy.linalg.qr: unknown mode index %zd.", (Py_ssize_t)mode);
    }

    /*
     * Allocation strategy:
     *
     * - Q: always needed except if `mode == r`. In the case that `mode == economic` or `mode == raw`
     *      the input buffer can be re-used if `overwrite_a` is set. (Albeit that it is possible that
     *      if M < N `Q` will have to be shrunk down at the python side to become `M x M`.)
     *
     *      An additional comment is that `Q` is returned with F-ordered slices for `mode == raw` as its
     *      output is destined to be fed into LAPACK, allowing fast-paths in memory copies.
     *
     * - R: always needed. If `mode == raw` or `mode == economic` a new array is always allocated for this.
     *      For the other two modes the input buffer can be re-used if `overwrite_a` is set.
     *
     * - tau: only allocated if `mode == raw`. Else a temporary buffer is allocated in the main loop as the
     *        reflectors shouldn't be stored anyways.
     *
     * - jpvt: only allocated if `pivoting` is set.
     */
    OwnedArray ap_Q, ap_R, ap_tau, ap_jpvt;

    if (mode != QR_mode::R) {
        if (!overwrite_a || mode == QR_mode::FULL) {
            ap_Q.reset((PyArrayObject *)PyArray_SimpleNew(ndim, shape_Q, typenum));
            if (!ap_Q) { return NULL; }
        } else {
            Py_INCREF(ap_A);
            ap_Q.reset(ap_A);
        }
    }

    if (mode == QR_mode::RAW_MODE || mode == QR_mode::ECONOMIC || (!overwrite_a && (mode == QR_mode::R || mode == QR_mode::FULL))) {
        // Return C-ordered object, hence `0` flag. Already pre-fill with zeros for efficiency.
        ap_R.reset((PyArrayObject *)PyArray_ZEROS(ndim, shape_R, typenum, 0));
        if (!ap_R) { return NULL; }
    } else {
        Py_INCREF(ap_A);
        ap_R.reset(ap_A);
    }

    if (mode == QR_mode::RAW_MODE) {
        shape_Q[ndim-2] = K; // Just reuse `shape_Q`; not used any longer.
        ap_tau.reset((PyArrayObject *)PyArray_SimpleNew(ndim-1, shape_Q, typenum)); // Just a vector, so `ndim-1`.
        if (!ap_tau) { return NULL; }

        /*
         * Since the point of the `Q` returned if `mode="raw"` is mostly to call other LAPACK routines (e.g. `qr_multiply`),
         * set the strides of `Q` to return F-ordered slices.
         *
         * Dimensions other than the last two are not affected so slice computation etc. stays intact.
         *
         * Since `overwrite_a` is only enabled when the input has F-ordered slices, this is not necessary in that case.
         */
        if (!overwrite_a) {
            npy_intp *strides_Q = PyArray_STRIDES(ap_Q.get());
            int sizeof_T = PyArray_ITEMSIZE(ap_Q.get());

            strides_Q[ndim-2] = sizeof_T;
            strides_Q[ndim-1] = M * sizeof_T;

            PyArray_UpdateFlags(ap_Q.get(), NPY_ARRAY_C_CONTIGUOUS | NPY_ARRAY_F_CONTIGUOUS);
        }
    }

    // Set all elements to 0 immediately as the pivots are also used as inputs in `geqp3`.
    // Allocate a C-ordered array, (hence the `0` magic number).
    if (pivoting) {
        shape_Q[ndim-2] = N;
        ap_jpvt.reset((PyArrayObject *)PyArray_ZEROS(ndim-1, shape_Q, (sizeof(CBLAS_INT) == 8) ? NPY_INT64 : NPY_INT32, 0));
        if (!ap_jpvt) { return NULL; }
    }

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _qr<T>(ap_A, ap_Q.get(), ap_R.get(), ap_tau.get(), ap_jpvt.get(), overwrite_a, mode, pivoting, vec_status);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "qr", typenum); }

    PyObject *ret_lst = convert_vec_status(vec_status);
    if (!ret_lst) { return NULL; }
    PyObject *ret_Q = (mode != QR_mode::R) ? PyArray_Return(ap_Q.release()) : Py_NewRef(Py_None);
    PyObject *ret_tau = (mode == QR_mode::RAW_MODE) ? PyArray_Return(ap_tau.release()) : Py_NewRef(Py_None);
    PyObject *ret_jpvt = pivoting ? PyArray_Return(ap_jpvt.release()) : Py_NewRef(Py_None);
    return Py_BuildValue("NNNNN", ret_Q, PyArray_Return(ap_R.release()), ret_tau, ret_jpvt, ret_lst);
}



static PyObject*
_linalg_svd(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_Am = NULL;
    const char *lapack_driver = NULL;
    int compute_uv = 1;
    int full_matrices = 1;
    int overwrite_a = 0;
    SliceStatusVec vec_status;

    // Get the input array
    if (!PyArg_ParseTuple(args, "O!s|ppp", &PyArray_Type, (PyObject **)&ap_Am,  &lapack_driver, &compute_uv, &full_matrices, &overwrite_a)) {
        return NULL;
    }

    // Sanity check the input array
    if (!_check_dtype_and_flags(ap_Am, "svd")) {
        return NULL;
    }

    bool use_gesdd = (strcmp(lapack_driver, "gesdd") == 0);
    if (!use_gesdd && (strcmp(lapack_driver, "gesvd") != 0)) {
        return PyErr_Format(PyExc_ValueError, "scipy.linalg.svd: unknown lapack_driver '%s'.", lapack_driver);
    }

    int typenum = PyArray_TYPE(ap_Am);
    int ndim = PyArray_NDIM(ap_Am);
    npy_intp *shape = PyArray_SHAPE(ap_Am);

    npy_intp m = shape[ndim - 2];
    npy_intp n = shape[ndim - 1];
    npy_intp k = m < n ? m : n;
    overwrite_a = overwrite_a && usable_in_place(ap_Am);

    // Allocate the output(s)

    // S.dtype is real if A.dtype is complex
    int typenum_S = real_typenum(typenum);

    // S.shape = (..., k)
    npy_intp shape_1[NPY_MAXDIMS];
    for(int i=0; i<PyArray_NDIM(ap_Am); i++) {
        shape_1[i] = PyArray_DIM(ap_Am, i);
    }
    shape_1[ndim - 2] = k;
    OwnedArray ap_S((PyArrayObject *)PyArray_SimpleNew(ndim-1, shape_1, typenum_S));
    if (!ap_S) { return NULL; }

    const SvdJob job = compute_uv ? (full_matrices ? SvdJob::full : SvdJob::economic) : SvdJob::none;

    // U.shape = (..., m, m) or (..., m, k) or not referenced (for SvdJob::none)
    // Vh.shape = (..., n, n) or (..., k, n) or not referenced (for SvdJob::none)
    OwnedArray ap_U, ap_Vh;
    if (job != SvdJob::none) {
        npy_intp u_shape0, u_shape1, vh_shape0, vh_shape1;
        u_vh_shapes(m, n, job, &u_shape0, &u_shape1, &vh_shape0, &vh_shape1);

        shape_1[ndim-2] = u_shape0;
        shape_1[ndim-1] = u_shape1;
        ap_U.reset((PyArrayObject *)PyArray_SimpleNew(ndim, shape_1, typenum));
        if (!ap_U) { return NULL; }

        shape_1[ndim-2] = vh_shape0;
        shape_1[ndim-1] = vh_shape1;
        ap_Vh.reset((PyArrayObject *)PyArray_SimpleNew(ndim, shape_1, typenum));
        if (!ap_Vh) { return NULL; }
    }

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _svd<T>(ap_Am, ap_U.get(), ap_S.get(), ap_Vh.get(), job, use_gesdd, overwrite_a, vec_status);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "svd", typenum); }

    PyObject *ret_lst = convert_vec_status(vec_status);
    if (!ret_lst) { return NULL; }
    if (compute_uv) {
        return Py_BuildValue("NNNN", PyArray_Return(ap_U.release()),
                                     PyArray_Return(ap_S.release()),
                                     PyArray_Return(ap_Vh.release()), ret_lst);
    }
    return Py_BuildValue("NN", PyArray_Return(ap_S.release()), ret_lst);
}



static PyObject*
_linalg_lstsq(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_Am = NULL;
    PyArrayObject *ap_b = NULL;
    double rcond;
    const char *driver_name = NULL;
    int overwrite_a = 0;
    int overwrite_b = 0;
    SliceStatusVec vec_status;

    if (!PyArg_ParseTuple(args, "O!O!ds|pp", &PyArray_Type, (PyObject **)&ap_Am,  &PyArray_Type, (PyObject **)&ap_b, &rcond, &driver_name, &overwrite_a, &overwrite_b)) {
        return NULL;
    }
    if (!_check_dtype_and_flags(ap_Am, "lstsq")) { return NULL; }
    if (!_check_dtype_and_flags(ap_b, "lstsq")) { return NULL; }
    if (PyArray_TYPE(ap_b) != PyArray_TYPE(ap_Am)) {
        PyErr_SetString(PyExc_ValueError, "`a` and `b` must have the same dtype.");
        return NULL;
    }
    if (rcond < 0) {
        PyErr_SetString(PyExc_ValueError, "Expected rcond >= 0.");
        return NULL;
    }

    LstsqDriver driver;
    if (strcmp(driver_name, "gelsd") == 0) { driver = LstsqDriver::gelsd; }
    else if (strcmp(driver_name, "gelsy") == 0) { driver = LstsqDriver::gelsy; }
    else if (strcmp(driver_name, "gelss") == 0) { driver = LstsqDriver::gelss; }
    else { return PyErr_Format(PyExc_ValueError, "scipy.linalg.lstsq: unknown lapack_driver '%s'.", driver_name); }

    int typenum = PyArray_TYPE(ap_Am);
    int ndim = PyArray_NDIM(ap_Am);
    npy_intp *shape = PyArray_SHAPE(ap_Am);
    npy_intp *shape_b = PyArray_SHAPE(ap_b);

    // The Python layer made b at least 2-D and broadcast the batch dimensions of a and b, so
    // a is (..., m, n) and b is (..., m, nrhs) with the same leading dimensions.
    if (PyArray_NDIM(ap_b) != ndim || !std::equal(shape, shape + ndim - 1, shape_b)) {
        PyErr_SetString(PyExc_ValueError, "`a` and `b` shape mismatch.");
        return NULL;
    }

    npy_intp m = shape[ndim - 2], n = shape[ndim - 1], nrhs = shape_b[ndim - 1];
    const auto [min_mn, max_mn] = std::minmax(m, n);

    // x is (..., max(1, m, n), nrhs): the solvers write x over the first n rows of b
    npy_intp shape_1[NPY_MAXDIMS];
    std::copy(shape, shape + ndim, shape_1);
    shape_1[ndim - 2] = max_mn > 1 ? max_mn : 1;
    shape_1[ndim - 1] = nrhs;
    overwrite_a = overwrite_a && usable_in_place(ap_Am);
    // b can receive x in place only if it has the rows of x
    overwrite_b = overwrite_b && usable_in_place(ap_b) && (m == shape_1[ndim - 2]);
    OwnedArray ap_x;
    if (overwrite_b) {
        // b is 2-D, F-contiguous with m >= n: the solution is computed in place
        Py_INCREF(ap_b);
        ap_x.reset(ap_b);
    } else {
        ap_x.reset((PyArrayObject *)PyArray_SimpleNew(ndim, shape_1, typenum));
        if (!ap_x) { return NULL; }
    }

    // S is real and (..., min(m, n)); gelsy computes no singular values
    OwnedArray ap_S;
    if (driver != LstsqDriver::gelsy) {
        int typenum_S = real_typenum(typenum);
        shape_1[ndim - 2] = min_mn;
        ap_S.reset((PyArrayObject *)PyArray_SimpleNew(ndim - 1, shape_1, typenum_S));
        if (!ap_S) { return NULL; }
    }

    // rank has the batch shape
    OwnedArray ap_rank((PyArrayObject *)PyArray_SimpleNew(ndim - 2, shape_1, NPY_INT64));
    if (!ap_rank) { return NULL; }

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _lstsq<T>(ap_Am, ap_b, ap_S.get(), ap_x.get(), ap_rank.get(), rcond, driver, overwrite_a, overwrite_b, vec_status);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "lstsq", typenum); }

    PyObject *ret_lst = convert_vec_status(vec_status);
    if (!ret_lst) { return NULL; }
    PyObject *ret_S = ap_S ? PyArray_Return(ap_S.release()) : Py_NewRef(Py_None);
    return Py_BuildValue("NNNN", PyArray_Return(ap_x.release()), PyArray_Return(ap_rank.release()), ret_S, ret_lst);
}



static PyObject*
_linalg_eig(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_Am = NULL;
    PyArrayObject *ap_Bm = NULL;
    int compute_vl = 0;
    int compute_vr = 1;
    int overwrite_a = 0;
    int overwrite_b = 0;
    SliceStatusVec vec_status;

    if (!PyArg_ParseTuple(args, "O!pppp|O!",
            &PyArray_Type, (PyObject **)&ap_Am,
            &compute_vl, &compute_vr,
            &overwrite_a, &overwrite_b,
            &PyArray_Type, (PyObject **)&ap_Bm)
    ) {
        return NULL;
    }
    if (!_check_dtype_and_flags(ap_Am, "eig")) { return NULL; }
    if (ap_Bm && !_check_dtype_and_flags(ap_Bm, "eig")) { return NULL; }

    int typenum = PyArray_TYPE(ap_Am);
    int ndim = PyArray_NDIM(ap_Am);
    npy_intp *shape = PyArray_SHAPE(ap_Am);
    npy_intp n = shape[ndim - 1];
    if (shape[ndim - 2] != n) {
        PyErr_SetString(PyExc_ValueError, "Expected a square matrix");
        return NULL;
    }
    // the Python layer broadcast a and b to a common shape and dtype
    if (ap_Bm && (PyArray_TYPE(ap_Bm) != typenum || PyArray_NDIM(ap_Bm) != ndim
                  || !std::equal(shape, shape + ndim, PyArray_SHAPE(ap_Bm)))) {
        PyErr_SetString(PyExc_ValueError, "`a` and `b` must have the same shape and dtype.");
        return NULL;
    }
    overwrite_a = overwrite_a && usable_in_place(ap_Am);
    overwrite_b = overwrite_b && ap_Bm && usable_in_place(ap_Bm);

    // Eigenvalues and eigenvectors are complex even for real input; the Python wrapper casts
    // them back to real when every eigenvalue is real. w and beta are (..., n), vl and vr (..., n, n).
    int w_typenum = (typenum == NPY_FLOAT32) ? NPY_COMPLEX64 : (typenum == NPY_FLOAT64) ? NPY_COMPLEX128 : typenum;
    OwnedArray ap_w((PyArrayObject *)PyArray_SimpleNew(ndim - 1, shape, w_typenum));
    if (!ap_w) { return NULL; }
    OwnedArray ap_beta, ap_vl, ap_vr;
    if (ap_Bm) {
        ap_beta.reset((PyArrayObject *)PyArray_SimpleNew(ndim - 1, shape, typenum));
        if (!ap_beta) { return NULL; }
    }
    if (compute_vl) {
        ap_vl.reset((PyArrayObject *)PyArray_SimpleNew(ndim, shape, w_typenum));
        if (!ap_vl) { return NULL; }
    }
    if (compute_vr) {
        ap_vr.reset((PyArrayObject *)PyArray_SimpleNew(ndim, shape, w_typenum));
        if (!ap_vr) { return NULL; }
    }

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _eig<T>(ap_Am, ap_Bm, ap_w.get(), ap_beta.get(), ap_vl.get(), ap_vr.get(), overwrite_a, overwrite_b, vec_status);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "eig", typenum); }

    PyObject *ret_lst = convert_vec_status(vec_status);
    if (!ret_lst) { return NULL; }
    PyObject *ret_beta = ap_beta ? PyArray_Return(ap_beta.release()) : Py_NewRef(Py_None);
    PyObject *ret_vl = ap_vl ? PyArray_Return(ap_vl.release()) : Py_NewRef(Py_None);
    PyObject *ret_vr = ap_vr ? PyArray_Return(ap_vr.release()) : Py_NewRef(Py_None);
    return Py_BuildValue("NNNNN", PyArray_Return(ap_w.release()), ret_beta, ret_vl, ret_vr, ret_lst);
}



static PyObject*
_linalg_eigh(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_Am = NULL;
    PyArrayObject *ap_Bm = NULL;
    int overwrite_a = 0;
    int overwrite_b = 0;
    int eigvals_only = 0;
    int lower = 0;
    int vals_range = 0;
    double vl = -std::numeric_limits<double>::infinity();
    double vu = std::numeric_limits<double>::infinity();
    Py_ssize_t il = -1;
    Py_ssize_t iu = -1;
    Py_ssize_t driver_index = 0;
    int itype = 1;
    SliceStatusVec vec_status;

    if (!PyArg_ParseTuple(args, "O!ppipddnnn|O!pi",
        &PyArray_Type, (PyObject **)&ap_Am, &overwrite_a,
        &eigvals_only, &vals_range, &lower,
        &vl, &vu, &il, &iu, &driver_index,
        &PyArray_Type, (PyObject **)&ap_Bm, &overwrite_b, &itype)
    ) {
        return NULL;
    }

    Eigh_driver driver = (Eigh_driver)driver_index;
    bool generalized;
    switch (driver) {
        case Eigh_driver::EV: case Eigh_driver::EVD: case Eigh_driver::EVR: case Eigh_driver::EVX:
            generalized = false; break;
        case Eigh_driver::GV: case Eigh_driver::GVD: case Eigh_driver::GVX:
            generalized = true; break;
        default:
            return PyErr_Format(PyExc_ValueError, "scipy.linalg.eigh: unknown driver index %zd.", driver_index);
    }
    if (generalized != (ap_Bm != NULL)) {
        PyErr_SetString(PyExc_ValueError, "scipy.linalg.eigh: the gv, gvd and gvx drivers need `b` and the others take none.");
        return NULL;
    }

    /*
     * - `uplo`: the triangle of the matrix to use
     * - `jobz`: whether to compute eigenvectors
     * - `range`, for the evr, evx and gvx drivers:
     *      - 'A': all n eigenvalues; il, iu, vl and vu are sentinels
     *      - 'V': the eigenvalues w_i with vl < w_i <= vu; their number is unknown beforehand, so
     *             room for all n is allocated and the number found, m, is returned to Python
     *      - 'I': in ascending order, the 0-based indices il to iu inclusive, m = iu - il + 1
     */
    const char uplo = lower ? 'L' : 'U';
    const char jobz = eigvals_only ? 'N' : 'V';
    const char range = (vals_range == 0) ? 'A' : (vals_range == 1) ? 'V' : 'I';

    if (!_check_dtype_and_flags(ap_Am, "eigh")) { return NULL; }
    if (ap_Bm && !_check_dtype_and_flags(ap_Bm, "eigh")) { return NULL; }

    int typenum = PyArray_TYPE(ap_Am);
    int ndim = PyArray_NDIM(ap_Am);
    npy_intp *shape = PyArray_SHAPE(ap_Am);
    npy_intp n = shape[ndim - 1];
    if (shape[ndim - 2] != n) {
        PyErr_SetString(PyExc_ValueError, "Expected a square matrix");
        return NULL;
    }
    // the Python layer broadcast a and b to a common shape and dtype
    if (ap_Bm && (PyArray_TYPE(ap_Bm) != typenum || PyArray_NDIM(ap_Bm) != ndim
                  || !std::equal(shape, shape + ndim, PyArray_SHAPE(ap_Bm)))) {
        PyErr_SetString(PyExc_ValueError, "`a` and `b` must have the same shape and dtype.");
        return NULL;
    }
    // the output shapes below depend on the range arguments
    if (range != 'A' && driver != Eigh_driver::EVR && driver != Eigh_driver::EVX && driver != Eigh_driver::GVX) {
        PyErr_SetString(PyExc_ValueError, "scipy.linalg.eigh: the ev, evd, gv and gvd drivers compute all eigenvalues.");
        return NULL;
    }
    if (range == 'I' && !(0 <= il && il <= iu && iu < n)) {
        PyErr_Format(PyExc_ValueError, "scipy.linalg.eigh: eigenvalue indices %zd to %zd are not in [0, %zd].",
                     il, iu, (Py_ssize_t)(n - 1));
        return NULL;
    }
    if (range == 'V' && ndim > 2) {
        // the number of eigenvalues found differs per slice
        PyErr_SetString(PyExc_ValueError, "scipy.linalg.eigh: a value range needs a single matrix.");
        return NULL;
    }
    overwrite_a = overwrite_a && usable_in_place(ap_Am);
    overwrite_b = overwrite_b && ap_Bm && usable_in_place(ap_Bm);

    // w is real and (..., m); Z is (..., n, m), or the F-contiguous input itself when overwriting
    int w_typenum = real_typenum(typenum);
    // eigenvalues per slice: iu - il + 1 for range 'I', otherwise n, which for range 'V' is only
    // the room reserved
    npy_intp m = (range == 'I') ? iu - il + 1 : n;
    npy_intp shape_1[NPY_MAXDIMS];
    std::copy(shape, shape + ndim, shape_1);
    shape_1[ndim - 2] = m;
    OwnedArray ap_w((PyArrayObject *)PyArray_SimpleNew(ndim - 1, shape_1, w_typenum));
    if (!ap_w) { return NULL; }
    OwnedArray ap_Z;
    if (jobz != 'N') {
        if (overwrite_a) {
            Py_INCREF(ap_Am);
            ap_Z.reset(ap_Am);
        } else {
            shape_1[ndim - 2] = n;
            shape_1[ndim - 1] = m;
            ap_Z.reset((PyArrayObject *)PyArray_SimpleNew(ndim, shape_1, typenum));
            if (!ap_Z) { return NULL; }
        }
    }

    // the number of eigenvalues found, which the driver sets; less than m only for range 'V'
    npy_intp m_found = m;
    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _eigh<T>(ap_Am, ap_Bm, ap_w.get(), ap_Z.get(), &m_found, overwrite_a, overwrite_b, itype,
                        jobz, range, uplo, vl, vu, il, iu, driver, vec_status);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "eigh", typenum); }

    PyObject *ret_lst = convert_vec_status(vec_status);
    if (!ret_lst) { return NULL; }
    PyObject *ret_Z = ap_Z ? PyArray_Return(ap_Z.release()) : Py_NewRef(Py_None);
    return Py_BuildValue("NNnN", PyArray_Return(ap_w.release()), ret_Z, (Py_ssize_t)m_found, ret_lst);
}



static PyObject*
_linalg_cholesky(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_Am = NULL;
    int lower=0, overwrite_a=0, clean=1;
    SliceStatusVec vec_status;

    // Get input
    if (!PyArg_ParseTuple(args, "O!|ppp", &PyArray_Type, (PyObject **)&ap_Am, &lower, &overwrite_a, &clean)) {
        return NULL;
    }

    // Sanity check the input array
    if (!_check_dtype_and_flags(ap_Am, "cholesky")) {
        return NULL;
    }

    int typenum = PyArray_TYPE(ap_Am);
    int ndim = PyArray_NDIM(ap_Am);
    npy_intp *shape = PyArray_SHAPE(ap_Am);
    npy_intp n = shape[ndim - 1];
    if (PyArray_DIM(ap_Am, ndim-2) != n) {
        PyErr_SetString(PyExc_ValueError, "Expected a square matrix");
        return NULL;
    }
    // potrf works on either order, with the triangle swapped for C order
    overwrite_a = overwrite_a && usable_in_place(ap_Am, true);

    // The output: a new zero-filled C-ordered array, or the input array itself when overwriting it
    OwnedArray ap_Cm;
    if (overwrite_a) {
        Py_INCREF(ap_Am);
        ap_Cm.reset(ap_Am);
    }
    else {
        ap_Cm.reset((PyArrayObject *)PyArray_ZEROS(ndim, shape, typenum, 0));
        if (!ap_Cm) { return NULL; }
    }

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _cholesky<T>(ap_Am, ap_Cm.get(), lower, overwrite_a, clean, vec_status);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "cholesky", typenum); }

    PyObject *ret_lst = convert_vec_status(vec_status);
    if (!ret_lst) { return NULL; }
    return Py_BuildValue("NN", PyArray_Return(ap_Cm.release()), ret_lst);
}


/*
 * Helper: convert a vector of slice error statuses to list of dicts
 */
PyObject*
convert_vec_status(SliceStatusVec& vec_status) {
    PyObject *ret_lst = PyList_New(0);
    if (!ret_lst) { return NULL; }

    for (const SliceStatus &status : vec_status) {
        PyObject *ret_dct = Py_BuildValue(
            "{s:n,s:n,s:i,s:i,s:d,s:n}",
            "num", status.slice_num,
            "structure", status.structure,
            "is_singular", status.is_singular,
            "is_ill_conditioned", status.is_ill_conditioned,
            "rcond", status.rcond,
            "lapack_info", status.lapack_info
        );
        if (!ret_dct || PyList_Append(ret_lst, ret_dct) < 0) {
            Py_XDECREF(ret_dct);
            Py_DECREF(ret_lst);
            return NULL;
        }
        Py_DECREF(ret_dct);
    }
    return ret_lst;
}



static PyObject*
_linalg_lu(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_a = NULL;
    int permute_l = 0;
    int overwrite_a = 0;

    if (!PyArg_ParseTuple(args, "O!pp", &PyArray_Type, (PyObject **)&ap_a, &permute_l, &overwrite_a)) {
        return NULL;
    }
    if (!_check_dtype_and_flags(ap_a, "lu")) { return NULL; }

    int typenum = PyArray_TYPE(ap_a);
    int ndim = PyArray_NDIM(ap_a);
    npy_intp *shape = PyArray_SHAPE(ap_a);
    npy_intp m = shape[ndim - 2], n = shape[ndim - 1], minmn = m < n ? m : n;

    // perm (..., m); L (..., m, minmn); U (..., minmn, n)
    OwnedArray ap_perm((PyArrayObject *)PyArray_SimpleNew(ndim - 1, shape, (sizeof(CBLAS_INT) == 8) ? NPY_INT64 : NPY_INT32));
    if (!ap_perm) { return NULL; }
    npy_intp l_shape[NPY_MAXDIMS], u_shape[NPY_MAXDIMS];
    std::copy(shape, shape + ndim, l_shape);
    std::copy(shape, shape + ndim, u_shape);
    l_shape[ndim - 1] = minmn;
    u_shape[ndim - 2] = minmn;
    OwnedArray ap_l((PyArrayObject *)PyArray_ZEROS(ndim, l_shape, typenum, 0));
    if (!ap_l) { return NULL; }
    OwnedArray ap_u((PyArrayObject *)PyArray_ZEROS(ndim, u_shape, typenum, 0));
    if (!ap_u) { return NULL; }

    // A 2-D F-contiguous writeable input is the getrf workspace itself: no copy is made.
    overwrite_a = overwrite_a && usable_in_place(ap_a);

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _lu<T>(ap_a, ap_l.get(), ap_u.get(), ap_perm.get(), permute_l, overwrite_a);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "lu", typenum); }

    if (permute_l) {
        // P is already applied to L. Return an empty array of the same integer type rather
        // than None so the return type is always three arrays.
        npy_intp zero = 0;
        ap_perm.reset((PyArrayObject *)PyArray_EMPTY(1, &zero, (sizeof(CBLAS_INT) == 8) ? NPY_INT64 : NPY_INT32, 0));
        if (!ap_perm) { return NULL; }
    }
    return Py_BuildValue("NNN", PyArray_Return(ap_perm.release()),
                                PyArray_Return(ap_l.release()),
                                PyArray_Return(ap_u.release()));
}


// ========================================================================
// Determinant
// ========================================================================

static PyObject*
_linalg_det(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_a = NULL;
    int overwrite_a = 0;

    if (!PyArg_ParseTuple(args, "O!p", &PyArray_Type, (PyObject **)&ap_a, &overwrite_a)) {
        return NULL;
    }
    if (!_check_dtype_and_flags(ap_a, "det")) { return NULL; }

    int typenum = PyArray_TYPE(ap_a);
    int ndim = PyArray_NDIM(ap_a);
    npy_intp *shape = PyArray_SHAPE(ap_a);
    if (shape[ndim - 2] != shape[ndim - 1]) {
        PyErr_SetString(PyExc_ValueError, "scipy.linalg.det: Last two dimensions must be square.");
        return NULL;
    }

    // one determinant per slice, so the batch dimensions only; double precision for single precision input
    int det_typenum = (typenum == NPY_FLOAT32) ? NPY_FLOAT64 : (typenum == NPY_COMPLEX64) ? NPY_COMPLEX128 : typenum;
    OwnedArray ap_det((PyArrayObject *)PyArray_SimpleNew(ndim - 2, shape, det_typenum));
    if (!ap_det) { return NULL; }

    // A 2-D contiguous writeable input is the getrf workspace itself; det(A^T) = det(A), so
    // either order works.
    overwrite_a = overwrite_a && usable_in_place(ap_a, true);

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _det<T>(ap_a, ap_det.get(), overwrite_a);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "det", typenum); }

    return PyArray_Return(ap_det.release());
}


// ========================================================================
// Bandwidth
// ========================================================================

static PyObject*
_linalg_bandwidth(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_a = NULL;

    if (!PyArg_ParseTuple(args, "O!", &PyArray_Type, (PyObject **)&ap_a)) {
        return NULL;
    }

    int ndim = PyArray_NDIM(ap_a);
    if (ndim < 2) {
        PyErr_SetString(PyExc_ValueError, "Input array must have at least 2 dimensions.");
        return NULL;
    }
    if (!PyArray_ISBEHAVED_RO(ap_a)) {
        PyErr_SetString(PyExc_TypeError, "Input array must be aligned and in native byte order.");
        return NULL;
    }

    npy_intp *shape = PyArray_SHAPE(ap_a);
    npy_intp *strides = PyArray_STRIDES(ap_a);
    int64_t m = shape[ndim - 2], n = shape[ndim - 1];
    int64_t s0 = strides[ndim - 2], s1 = strides[ndim - 1];

    // Normalize platform-dependent integer typenums to canonical
    // case labels. On Windows sizeof(int)==sizeof(long)==4 but
    // NPY_INT != NPY_LONG, and NPY_INT32 is only one of them.
    // Map all integer typenums to canonical NPY_INTxx by itemsize.
    int typenum = PyArray_TYPE(ap_a);
    if (PyTypeNum_ISINTEGER(typenum) && !PyTypeNum_ISBOOL(typenum)) {
        bool is_unsigned = PyTypeNum_ISUNSIGNED(typenum);
        switch (PyArray_ITEMSIZE(ap_a)) {
            case 1: typenum = is_unsigned ? NPY_UINT8  : NPY_INT8;  break;
            case 2: typenum = is_unsigned ? NPY_UINT16 : NPY_INT16; break;
            case 4: typenum = is_unsigned ? NPY_UINT32 : NPY_INT32; break;
            case 8: typenum = is_unsigned ? NPY_UINT64 : NPY_INT64; break;
        }
    }

    int batch_ndim = ndim - 2;
    npy_intp num_slices = 1;
    for (int i = 0; i < batch_ndim; i++) { num_slices *= shape[i]; }

    OwnedArray ap_lb((PyArrayObject *)PyArray_SimpleNew(batch_ndim, shape, NPY_INT64));
    OwnedArray ap_ub((PyArrayObject *)PyArray_SimpleNew(batch_ndim, shape, NPY_INT64));
    if (!ap_lb || !ap_ub) { return NULL; }

    int64_t *lb_data = static_cast<int64_t *>(PyArray_DATA(ap_lb.get()));
    int64_t *ub_data = static_cast<int64_t *>(PyArray_DATA(ap_ub.get()));
    char *a_data = PyArray_BYTES(ap_a);

    auto each_slice = [&](auto tag) {
        using T = decltype(tag);
        for (npy_intp idx = 0; idx < num_slices; idx++) {
            const T *slice_ptr = compute_slice_ptr<const T>(idx, a_data, ndim, shape, strides);
            bandwidth_slice(slice_ptr, m, n, s0, s1, &lb_data[idx], &ub_data[idx]);
        }
    };

    // longdouble/clongdouble are rejected by the Python wrapper in _misc.py
    switch (typenum) {
        case NPY_BOOL:        each_slice(npy_bool{});   break;
        case NPY_INT8:        each_slice(npy_int8{});   break;
        case NPY_INT16:       each_slice(npy_int16{});  break;
        case NPY_INT32:       each_slice(npy_int32{});  break;
        case NPY_INT64:       each_slice(npy_int64{});  break;
        case NPY_UINT8:       each_slice(npy_uint8{});  break;
        case NPY_UINT16:      each_slice(npy_uint16{}); break;
        case NPY_UINT32:      each_slice(npy_uint32{}); break;
        case NPY_UINT64:      each_slice(npy_uint64{}); break;
        case NPY_FLOAT:       each_slice(f32{});        break;
        case NPY_DOUBLE:      each_slice(f64{});        break;
        case NPY_COMPLEX64:   each_slice(c64{});        break;
        case NPY_COMPLEX128:  each_slice(c128{});       break;
        default:
            PyErr_SetString(PyExc_TypeError, "Unsupported dtype.");
            return NULL;
    }

    // 2D: return tuple of int scalars; N-d: return tuple of int64 arrays
    if (ndim == 2) {
        // TODO: use PyLong_FromInt64 from py314+
        PyObject *lb_obj = PyLong_FromSsize_t((Py_ssize_t)lb_data[0]);
        PyObject *ub_obj = PyLong_FromSsize_t((Py_ssize_t)ub_data[0]);
        return Py_BuildValue("NN", lb_obj, ub_obj);
    }

    return Py_BuildValue("NN", (PyObject *)ap_lb.release(), (PyObject *)ap_ub.release());
}


/*
 * QR updates: qr_delete, qr_insert, qr_update
 *
 * The Python layer (scipy/linalg/_decomp_update.py) converts the arguments to aligned
 * native-byte-order arrays, checks finiteness and broadcasts the batch dimensions; k comes as
 * an int64 array of the batch shape. Everything else is checked here.
 */


/**
 * @brief Geometry of the Q and R of a QR update call: Q is m-by-o and R is o-by-n.
 */
struct QRCall {
    int typenum = 0;
    QRBatch batch;
    npy_intp m = 0, o = 0, n = 0;
    bool economic = false;          ///< Q is m-by-n with m > n and R is n-by-n.
};


/// The array operand view of the slice loops for @p ap; @p c_order is the layout of an output.
static QRArray
qr_array(PyArrayObject *ap, const bool c_order = false)
{
    QRArray a;
    a.data = PyArray_BYTES(ap);
    a.strides = PyArray_STRIDES(ap);
    a.c_order = c_order;
    return a;
}


/// Whether the slices of @p ap are C-contiguous with more than one row and column.
static bool
qr_c_slices(PyArrayObject *ap, const int nbatch)
{
    const npy_intp rows = PyArray_DIM(ap, nbatch), cols = PyArray_DIM(ap, nbatch + 1);
    const npy_intp item = PyArray_ITEMSIZE(ap);
    return rows > 1 && cols > 1 && PyArray_STRIDE(ap, nbatch + 1) == item && PyArray_STRIDE(ap, nbatch) == cols * item;
}


/**
 * @brief New array of shape batch + (rows, cols) whose slices are C- or F-contiguous.
 *
 * @param b        Batch geometry.
 * @param rows     Rows of a slice.
 * @param cols     Columns of a slice.
 * @param typenum  NumPy type number.
 * @param zeros    Zero-fill the array.
 * @param c_order  C-contiguous slices, else F-contiguous.
 * @return A new reference, or NULL with an exception set.
 */
static PyArrayObject*
qr_new_slices(const QRBatch &b, const npy_intp rows, const npy_intp cols, const int typenum, const bool zeros, const bool c_order)
{
    npy_intp dims[NPY_MAXDIMS];
    std::copy(b.shape, b.shape + b.nbatch, dims);
    if (b.nbatch == 0 || c_order) {
        dims[b.nbatch] = rows;
        dims[b.nbatch + 1] = cols;
        const int nd = b.nbatch + 2, fortran = (b.nbatch == 0 && !c_order);
        return (PyArrayObject *)(zeros ? PyArray_ZEROS(nd, dims, typenum, fortran) : PyArray_EMPTY(nd, dims, typenum, fortran));
    }
    // a C-ordered batch of transposed slices, viewed with the last two axes swapped
    dims[b.nbatch] = cols;
    dims[b.nbatch + 1] = rows;
    PyObject *c = zeros ? PyArray_ZEROS(b.nbatch + 2, dims, typenum, 0) : PyArray_EMPTY(b.nbatch + 2, dims, typenum, 0);
    if (!c) { return NULL; }
    PyObject *f = PyArray_SwapAxes((PyArrayObject *)c, b.nbatch, b.nbatch + 1);
    Py_DECREF(c);
    return (PyArrayObject *)f;
}


/**
 * @brief A view of a block of @p base.
 *
 * @param base   The array viewed.
 * @param data   First element of the block.
 * @param nd     Number of dimensions of the block.
 * @param dims   Shape of the block; its strides are those of the last @p nd dimensions of @p base.
 * @param flags  NPY_ARRAY_WRITEABLE, or 0 for a read-only view.
 * @return A new reference, or NULL with an exception set.
 */
static PyArrayObject*
qr_view(PyArrayObject *base, char *data, const int nd, const npy_intp *dims, const int flags)
{
    PyArray_Descr *descr = PyArray_DESCR(base);
    Py_INCREF(descr);
    OwnedArray v((PyArrayObject *)PyArray_NewFromDescr(&PyArray_Type, descr, nd, dims, PyArray_STRIDES(base) + PyArray_NDIM(base) - nd,
                                                       data, flags, NULL));
    if (!v) { return NULL; }
    Py_INCREF(base);
    if (PyArray_SetBaseObject(v.get(), (PyObject *)base) < 0) { return NULL; }
    return v.release();
}


/**
 * @brief Copy a block of @p src into a block of @p dst with NumPy.
 *
 * @param dst       Destination array.
 * @param dst_data  First element of the destination block.
 * @param src       Source array, of the dtype of @p dst.
 * @param src_data  First element of the source block.
 * @param nd        Number of dimensions of the blocks.
 * @param dims      Shape of the blocks; their strides are those of the last @p nd dimensions of
 *                  their arrays.
 * @return true on success; false with an exception set.
 */
static bool
qr_copy_block(PyArrayObject *dst, char *dst_data, PyArrayObject *src, char *src_data, const int nd, const npy_intp *dims)
{
    OwnedArray d(qr_view(dst, dst_data, nd, dims, NPY_ARRAY_WRITEABLE));
    OwnedArray s(d ? qr_view(src, src_data, nd, dims, 0) : NULL);
    return s && PyArray_CopyInto(d.get(), s.get()) == 0;
}


/**
 * @brief Check that an operand has the dtype of Q, is aligned in native byte order and has the
 *        batch shape of Q.
 *
 * @param ap       The operand.
 * @param call     The call, for the dtype and the batch shape.
 * @param func     Public function name for messages.
 * @param dtype_message  ValueError message when the dtype differs.
 * @return The number of core dimensions, or -1 with an exception set.
 */
static int
qr_check_operand(PyArrayObject *ap, const QRCall &call, const char *func, const char *dtype_message)
{
    if (PyArray_TYPE(ap) != call.typenum) {
        PyErr_SetString(PyExc_ValueError, dtype_message);
        return -1;
    }
    if (!PyArray_ISBEHAVED_RO(ap)) {
        PyErr_Format(PyExc_TypeError, "scipy.linalg.%s: Expected an aligned array in native byte order.", func);
        return -1;
    }
    const int core = PyArray_NDIM(ap) - call.batch.nbatch;
    if (core < 0 || !std::equal(call.batch.shape, call.batch.shape + call.batch.nbatch, PyArray_SHAPE(ap))) {
        PyErr_Format(PyExc_ValueError, "scipy.linalg.%s: internal error, batch shape of an operand.", func);
        return -1;
    }
    return core;
}


/**
 * @brief Check Q and R of a QR update call and fill in its geometry.
 *
 * Raises the messages of the former Cython implementation, in its order.
 *
 * @param ap_Q, ap_R  The arrays.
 * @param nbatch      Number of batch dimensions, leading in both.
 * @param func        Public function name for messages.
 * @param call        Receives the geometry.
 * @return true on success; false with an exception set.
 */
static bool
qr_check_q_and_r(PyArrayObject *ap_Q, PyArrayObject *ap_R, const int nbatch, const char *func, QRCall *call)
{
    if (nbatch < 0 || PyArray_NDIM(ap_Q) - nbatch != 2 || PyArray_NDIM(ap_R) - nbatch != 2) {
        PyErr_SetString(PyExc_ValueError, "Q and R must be 2-D");
        return false;
    }
    const int typenum = PyArray_TYPE(ap_Q);
    if (typenum != PyArray_TYPE(ap_R)) {
        PyErr_SetString(PyExc_ValueError, "Q and R must have the same dtype");
        return false;
    }
    if (typenum != NPY_FLOAT32 && typenum != NPY_FLOAT64 && typenum != NPY_COMPLEX64 && typenum != NPY_COMPLEX128) {
        PyErr_SetString(PyExc_ValueError, "Only arrays with dtypes float32, float64, complex64, and complex128 are supported.");
        return false;
    }
    if (!PyArray_ISBEHAVED_RO(ap_Q) || !PyArray_ISBEHAVED_RO(ap_R)) {
        PyErr_Format(PyExc_TypeError, "scipy.linalg.%s: Expected an aligned array in native byte order.", func);
        return false;
    }
    const npy_intp *sq = PyArray_SHAPE(ap_Q), *sr = PyArray_SHAPE(ap_R);
    if (!std::equal(sq, sq + nbatch, sr)) {
        PyErr_Format(PyExc_ValueError, "scipy.linalg.%s: internal error, batch shapes of Q and R.", func);
        return false;
    }
    const npy_intp m = sq[nbatch], o = sq[nbatch + 1], o2 = sr[nbatch], n = sr[nbatch + 1];
    if (o != o2) {
        PyErr_Format(PyExc_ValueError, "Q and R do not have compatible shapes. Expected (M,M) (M,N) or "
                     "(M,N) (N,N) but found (%zd, %zd) (%zd, %zd) for Q and R respectively", m, o, o2, n);
        return false;
    }
    // either Q is square, or Q is m-by-n with m > n and R is n-by-n
    const bool economic = (m != o);
    if (economic && (o2 != n || m < o)) {
        PyErr_Format(PyExc_ValueError, "Expected (M,M) (M,N) or (M,N) (N,N) but found (%zd, %zd) "
                     "(%zd, %zd) for Q and R respectively", m, o, o2, n);
        return false;
    }
    if (m > CBLAS_INT_MAX || n > CBLAS_INT_MAX || o > CBLAS_INT_MAX) {
        set_batch_error({BatchCode::too_large, nullptr, std::max(std::max(m, n), o)}, func, typenum);
        return false;
    }
    call->typenum = typenum;
    call->batch.nbatch = nbatch;
    call->batch.shape = sq;
    call->batch.size = 1;
    for (int i = 0; i < nbatch; i++) { call->batch.size *= sq[i]; }
    call->m = m;
    call->o = o;
    call->n = n;
    call->economic = economic;
    return true;
}


/**
 * @brief The per-slice k: an int64 C-contiguous array of the batch shape.
 *
 * @return The values, or NULL with an exception set.
 */
static const int64_t*
qr_check_k(PyArrayObject *ap_k, const QRCall &call, const char *func)
{
    if (PyArray_TYPE(ap_k) != NPY_INT64 || !PyArray_IS_C_CONTIGUOUS(ap_k) || !PyArray_ISALIGNED(ap_k)
        || PyArray_NDIM(ap_k) != call.batch.nbatch
        || !std::equal(call.batch.shape, call.batch.shape + call.batch.nbatch, PyArray_SHAPE(ap_k))) {
        PyErr_Format(PyExc_ValueError, "scipy.linalg.%s: internal error, k.", func);
        return NULL;
    }
    return static_cast<const int64_t *>(PyArray_DATA(ap_k));
}


/// Whether @p ap is the 2-D C- or F-contiguous writeable input of an unbatched call that may be updated in place.
static bool
qr_in_place(PyArrayObject *ap, const QRCall &call, const bool overwrite)
{
    return overwrite && call.batch.nbatch == 0 && usable_in_place(ap, true);
}


static PyObject*
_linalg_qr_delete(PyObject* Py_UNUSED(dummy), PyObject* args) {
    const char *func = "qr_delete";
    PyArrayObject *ap_Q = NULL, *ap_R = NULL, *ap_k = NULL;
    int nbatch = 0, cols = 0, overwrite = 0;
    Py_ssize_t p_in = 0;

    if (!PyArg_ParseTuple(args, "O!O!O!inpp", &PyArray_Type, (PyObject **)&ap_Q, &PyArray_Type, (PyObject **)&ap_R,
                          &PyArray_Type, (PyObject **)&ap_k, &nbatch, &p_in, &cols, &overwrite)) {
        return NULL;
    }
    QRCall call;
    if (!qr_check_q_and_r(ap_Q, ap_R, nbatch, func, &call)) { return NULL; }
    const int64_t *k = qr_check_k(ap_k, call, func);
    if (!k) { return NULL; }

    // the first slice, in C order, that fails a check raises
    const npy_intp lim = cols ? call.n : call.m;
    for (npy_intp idx = 0; idx < call.batch.size; idx++) {
        if (k[idx] < -lim || k[idx] >= lim) {
            PyErr_SetString(PyExc_ValueError, "'k' is out of bounds");
            return NULL;
        }
        const int64_t kk = k[idx] < 0 ? k[idx] + lim : k[idx];
        if (p_in <= 0 || kk + p_in > lim) {
            PyErr_SetString(PyExc_ValueError, "'p' is out of range");
            return NULL;
        }
    }

    // outputs take the layout of the input slices
    const bool q_c = qr_c_slices(ap_Q, nbatch), r_c = qr_c_slices(ap_R, nbatch);
    OwnedArray ap_Qout, ap_Rout;
    if (qr_in_place(ap_Q, call, overwrite)) {
        Py_INCREF(ap_Q);
        ap_Qout.reset(ap_Q);
    } else {
        ap_Qout.reset(qr_new_slices(call.batch, call.m, call.o, call.typenum, false, q_c));
        if (!ap_Qout || PyArray_CopyInto(ap_Qout.get(), ap_Q) < 0) { return NULL; }
    }
    if (qr_in_place(ap_R, call, overwrite)) {
        Py_INCREF(ap_R);
        ap_Rout.reset(ap_R);
    } else {
        ap_Rout.reset(qr_new_slices(call.batch, call.o, call.n, call.typenum, false, r_c));
        if (!ap_Rout || PyArray_CopyInto(ap_Rout.get(), ap_R) < 0) { return NULL; }
    }

    const QRArray Qout = qr_array(ap_Qout.get(), q_c), Rout = qr_array(ap_Rout.get(), r_c);
    npy_intp failed = -1;
    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(call.typenum, [&](auto tag) {
        using T = decltype(tag);
        return _qr_delete<T>(Qout, Rout, k, (CBLAS_INT)p_in, cols,
                             (CBLAS_INT)call.m, (CBLAS_INT)call.o, (CBLAS_INT)call.n, call.batch, &failed);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, func, call.typenum); }

    return Py_BuildValue("NNn", PyArray_Return(ap_Qout.release()), PyArray_Return(ap_Rout.release()), failed);
}


static PyObject*
_linalg_qr_insert(PyObject* Py_UNUSED(dummy), PyObject* args) {
    const char *func = "qr_insert";
    PyArrayObject *ap_Q = NULL, *ap_R = NULL, *ap_u = NULL, *ap_k = NULL;
    PyObject *ob_rcond = NULL;
    int nbatch = 0, cols = 0, overwrite = 0;

    if (!PyArg_ParseTuple(args, "O!O!O!O!ipOp", &PyArray_Type, (PyObject **)&ap_Q, &PyArray_Type, (PyObject **)&ap_R,
                          &PyArray_Type, (PyObject **)&ap_u, &PyArray_Type, (PyObject **)&ap_k, &nbatch, &cols,
                          &ob_rcond, &overwrite)) {
        return NULL;
    }
    QRCall call;
    if (!qr_check_q_and_r(ap_Q, ap_R, nbatch, func, &call)) { return NULL; }
    const int u_core = qr_check_operand(ap_u, call, func, cols ? "'u' must have the same type as Q and R"
                                                                : "'u' must have the same type as 'Q' and 'R'");
    if (u_core < 0) { return NULL; }
    const int64_t *k = qr_check_k(ap_k, call, func);
    if (!k) { return NULL; }

    const npy_intp m = call.m, o = call.o, n = call.n;
    const npy_intp lim = cols ? n : m;
    for (npy_intp idx = 0; idx < call.batch.size; idx++) {
        if (k[idx] < -lim || k[idx] > lim) {
            PyErr_SetString(PyExc_ValueError, "'k' is out of bounds");
            return NULL;
        }
    }

    // u: p new rows of length n, or p new columns of length m
    const npy_intp *su = PyArray_SHAPE(ap_u) + nbatch;
    const npy_intp len = cols ? m : n;
    npy_intp p = 0;
    if (u_core == 2 || u_core == 1) {
        const npy_intp u_len = (u_core == 1) ? su[0] : (cols ? su[0] : su[1]);
        p = (u_core == 1) ? 1 : (cols ? su[1] : su[0]);
        if (u_len != len || p < 1) {
            if (u_core == 1) {
                PyErr_Format(PyExc_ValueError, cols ? "'u' should be either (M,) or (M,p) when inserting columns. Found (%zd,)."
                                                    : "'u' should be either (N,) or (p,N) when inserting rows. Found (%zd,).", su[0]);
            } else {
                PyErr_Format(PyExc_ValueError, cols ? "'u' should be either (M,) or (M,p) when inserting columns. Found (%zd, %zd)."
                                                    : "'u' should be either (N,) or (p,N) when inserting rows. Found (%zd, %zd).", su[0], su[1]);
            }
            return NULL;
        }
    } else {
        PyErr_SetString(PyExc_ValueError, "'u' must be either 1- or 2-D");
        return NULL;
    }
    if (p > CBLAS_INT_MAX - std::max(m, n)) {
        return set_batch_error({BatchCode::too_large, nullptr, p}, func, call.typenum);
    }

    // rcond: the bound for the reciprocal condition number of economic column inserts
    double rcond = -1.0;
    if (cols && ob_rcond != Py_None) {
        if (!call.economic) {
            PyErr_SetString(PyExc_ValueError, "'rcond' is not used when updating full, (M,M) (M,N) "
                            "decompositions and must be None.");
            return NULL;
        }
        rcond = PyFloat_AsDouble(ob_rcond);
        if (rcond == -1.0 && PyErr_Occurred()) { return NULL; }
    }
    if (ob_rcond == Py_None) {
        // machine epsilon of the precision
        rcond = (call.typenum == NPY_FLOAT32 || call.typenum == NPY_COMPLEX64)
                ? (double)std::numeric_limits<float>::epsilon() : std::numeric_limits<double>::epsilon();
    }

    // outputs; see _qr_insert for their shapes
    npy_intp q_rows, q_cols, r_rows, r_cols;
    bool q_zeros = true, r_zeros = false;
    if (!cols) {
        q_rows = m + p;
        q_cols = call.economic ? n + p : m + p;
        r_rows = call.economic ? n : m + p;
        r_cols = n;
    } else {
        const npy_intp p_eco = call.economic ? ((n + p <= m) ? p : m - n) : 0;
        q_rows = m;
        q_cols = call.economic ? n + p_eco : m;
        r_rows = call.economic ? n + p_eco : m;
        r_cols = n + p;
        q_zeros = call.economic;
        r_zeros = true;
    }
    // the outputs of the input shape (Q of full column inserts, R of economic row inserts) take
    // the layout of the input slices; the others are F-ordered
    const bool q_same = cols && !call.economic, r_same = !cols && call.economic;
    const bool q_c = q_same && qr_c_slices(ap_Q, nbatch), r_c = r_same && qr_c_slices(ap_R, nbatch);
    // the old factors go to the top left corner of the new ones, but for the columns of R, which
    // go around the p columns starting at k
    OwnedArray ap_Qout, ap_Rout;
    if (q_same && qr_in_place(ap_Q, call, overwrite)) {
        Py_INCREF(ap_Q);
        ap_Qout.reset(ap_Q);
    } else {
        ap_Qout.reset(qr_new_slices(call.batch, q_rows, q_cols, call.typenum, q_zeros, q_c));
        if (!ap_Qout || !qr_copy_block(ap_Qout.get(), PyArray_BYTES(ap_Qout.get()), ap_Q, PyArray_BYTES(ap_Q),
                                       nbatch + 2, PyArray_SHAPE(ap_Q))) {
            return NULL;
        }
    }
    if (r_same && qr_in_place(ap_R, call, overwrite)) {
        Py_INCREF(ap_R);
        ap_Rout.reset(ap_R);
    } else {
        ap_Rout.reset(qr_new_slices(call.batch, r_rows, r_cols, call.typenum, r_zeros, r_c));
        if (!ap_Rout) { return NULL; }
        PyArrayObject *Rout = ap_Rout.get();
        if (!cols) {
            if (!qr_copy_block(Rout, PyArray_BYTES(Rout), ap_R, PyArray_BYTES(ap_R), nbatch + 2, PyArray_SHAPE(ap_R))) { return NULL; }
        } else {
            // slice by slice, as k may differ between slices
            const npy_intp in_col = PyArray_STRIDE(ap_R, nbatch + 1), out_col = PyArray_STRIDE(Rout, nbatch + 1);
            for (npy_intp idx = 0; idx < call.batch.size; idx++) {
                const npy_intp kk = qr_k(k, idx, (CBLAS_INT)n);
                char *rin = compute_slice_ptr<char>(idx, PyArray_BYTES(ap_R), nbatch + 2, PyArray_SHAPE(ap_R), PyArray_STRIDES(ap_R));
                char *rout = compute_slice_ptr<char>(idx, PyArray_BYTES(Rout), nbatch + 2, PyArray_SHAPE(Rout), PyArray_STRIDES(Rout));
                const npy_intp before[2] = {o, kk}, after[2] = {o, n - kk};
                if (!qr_copy_block(Rout, rout, ap_R, rin, 2, before)
                    || !qr_copy_block(Rout, rout + (kk + p) * out_col, ap_R, rin + kk * in_col, 2, after)) {
                    return NULL;
                }
            }
        }
    }

    const QRArray uin = qr_array(ap_u);
    const QRArray Qout = qr_array(ap_Qout.get(), q_c), Rout = qr_array(ap_Rout.get(), r_c);
    npy_intp failed = -1;
    double rc_found = 0.0;
    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(call.typenum, [&](auto tag) {
        using T = decltype(tag);
        return _qr_insert<T>(uin, u_core == 1, Qout, Rout, k, cols,
                             (CBLAS_INT)m, (CBLAS_INT)o, (CBLAS_INT)n, (CBLAS_INT)p, rcond, call.batch,
                             &failed, &rc_found);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, func, call.typenum); }

    return Py_BuildValue("NNnd", PyArray_Return(ap_Qout.release()), PyArray_Return(ap_Rout.release()),
                         failed, rc_found);
}


static PyObject*
_linalg_qr_update(PyObject* Py_UNUSED(dummy), PyObject* args) {
    const char *func = "qr_update";
    PyArrayObject *ap_Q = NULL, *ap_R = NULL, *ap_u = NULL, *ap_v = NULL;
    int nbatch = 0, overwrite = 0;

    if (!PyArg_ParseTuple(args, "O!O!O!O!ip", &PyArray_Type, (PyObject **)&ap_Q, &PyArray_Type, (PyObject **)&ap_R,
                          &PyArray_Type, (PyObject **)&ap_u, &PyArray_Type, (PyObject **)&ap_v, &nbatch, &overwrite)) {
        return NULL;
    }
    QRCall call;
    if (!qr_check_q_and_r(ap_Q, ap_R, nbatch, func, &call)) { return NULL; }
    const char *dtype_message = "u and v must have the same type as Q and R";
    const int u_core = qr_check_operand(ap_u, call, func, dtype_message);
    if (u_core < 0) { return NULL; }
    const int v_core = qr_check_operand(ap_v, call, func, dtype_message);
    if (v_core < 0) { return NULL; }

    if (u_core < 1 || u_core > 2) {
        PyErr_SetString(PyExc_ValueError, "u must be either 1- or 2-D.");
        return NULL;
    }
    if (v_core < 1 || v_core > 2) {
        PyErr_SetString(PyExc_ValueError, "v must be either 1- or 2-D.");
        return NULL;
    }
    const npy_intp *su = PyArray_SHAPE(ap_u) + nbatch, *sv = PyArray_SHAPE(ap_v) + nbatch;
    if (su[0] != call.m) {
        PyErr_SetString(PyExc_ValueError, "u.shape[0] must equal Q.shape[0]");
        return NULL;
    }
    if (sv[0] != call.n) {
        PyErr_SetString(PyExc_ValueError, "v.shape[0] must equal R.shape[1]");
        return NULL;
    }
    if (u_core != v_core) {
        PyErr_SetString(PyExc_ValueError, "u and v must have the same number of dimensions");
        return NULL;
    }
    if (u_core == 2 && su[1] != sv[1]) {
        PyErr_SetString(PyExc_ValueError, "Second dimension of u and v must be the same");
        return NULL;
    }
    // u and v with one column are a rank-1 update
    const bool rank_1 = (u_core == 1) || (su[1] == 1);
    const npy_intp p = rank_1 ? 1 : su[1];
    if (p > call.n || p > call.m) {
        PyErr_SetString(PyExc_ValueError, "Update rank larger than np.dot(Q, R).");
        return NULL;
    }

    // outputs take the layout of the input slices
    const bool q_c = qr_c_slices(ap_Q, nbatch), r_c = qr_c_slices(ap_R, nbatch);
    OwnedArray ap_Qout, ap_Rout;
    if (qr_in_place(ap_Q, call, overwrite)) {
        Py_INCREF(ap_Q);
        ap_Qout.reset(ap_Q);
    } else {
        ap_Qout.reset(qr_new_slices(call.batch, call.m, call.o, call.typenum, false, q_c));
        if (!ap_Qout || PyArray_CopyInto(ap_Qout.get(), ap_Q) < 0) { return NULL; }
    }
    if (qr_in_place(ap_R, call, overwrite)) {
        Py_INCREF(ap_R);
        ap_Rout.reset(ap_R);
    } else {
        ap_Rout.reset(qr_new_slices(call.batch, call.o, call.n, call.typenum, false, r_c));
        if (!ap_Rout || PyArray_CopyInto(ap_Rout.get(), ap_R) < 0) { return NULL; }
    }

    const QRArray uin = qr_array(ap_u), vin = qr_array(ap_v);
    const QRArray Qout = qr_array(ap_Qout.get(), q_c), Rout = qr_array(ap_Rout.get(), r_c);
    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(call.typenum, [&](auto tag) {
        using T = decltype(tag);
        return _qr_update<T>(uin, vin, rank_1, Qout, Rout,
                             (CBLAS_INT)call.m, (CBLAS_INT)call.o, (CBLAS_INT)call.n, (CBLAS_INT)p, call.batch);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, func, call.typenum); }

    return Py_BuildValue("NN", PyArray_Return(ap_Qout.release()), PyArray_Return(ap_Rout.release()));
}


static PyObject*
_linalg_qr_form_qTu(PyObject* Py_UNUSED(dummy), PyObject* args) {
    PyArrayObject *ap_q = NULL, *ap_u = NULL;
    if (!PyArg_ParseTuple(args, "O!O!", &PyArray_Type, (PyObject **)&ap_q, &PyArray_Type, (PyObject **)&ap_u)) {
        return NULL;
    }
    const int typenum = PyArray_TYPE(ap_q);
    const int u_core = PyArray_NDIM(ap_u);
    if (PyArray_TYPE(ap_u) != typenum || PyArray_NDIM(ap_q) != 2
        || PyArray_DIM(ap_q, 0) != PyArray_DIM(ap_q, 1) || (u_core != 1 && u_core != 2)
        || PyArray_DIM(ap_u, 0) != PyArray_DIM(ap_q, 0) || PyArray_DIM(ap_q, 0) > CBLAS_INT_MAX
        || (u_core == 2 && PyArray_DIM(ap_u, 1) > CBLAS_INT_MAX)) {
        PyErr_SetString(PyExc_ValueError, "scipy.linalg._form_qTu: q must be square and u of matching length.");
        return NULL;
    }
    // a copy of q in its own layout, an F-ordered copy of u, and the zero-filled output shaped like u
    OwnedArray q((PyArrayObject *)PyArray_NewCopy(ap_q, NPY_KEEPORDER));
    OwnedArray u(q ? (PyArrayObject *)PyArray_NewCopy(ap_u, NPY_FORTRANORDER) : NULL);
    OwnedArray out(u ? (PyArrayObject *)PyArray_ZEROS(u_core, PyArray_SHAPE(ap_u), typenum, 1) : NULL);
    if (!out) { return NULL; }

    const CBLAS_INT m = (CBLAS_INT)PyArray_DIM(ap_q, 0);
    const CBLAS_INT p = (u_core == 1) ? 0 : (CBLAS_INT)PyArray_DIM(ap_u, 1);
    const bool q_c = qr_c_slices(q.get(), 0);
    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _qr_form_qTu<T>(m, static_cast<T *>(PyArray_DATA(q.get())), q_c, static_cast<T *>(PyArray_DATA(u.get())),
                               p, static_cast<T *>(PyArray_DATA(out.get())));
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, "_form_qTu", typenum); }
    return PyArray_Return(out.release());
}


static char doc_det[] = (
    "_linalg_det(a, overwrite_a, /)\n"
    "\n"
    "Compute the determinant of a square matrix via LU factorization.\n"
    "\n"
    "Parameters\n"
    "----------\n"
    "a : (..., N, N) ndarray\n"
    "    Input array of type float32, float64, complex64, or complex128.\n"
    "overwrite_a : bool\n"
    "    If True and the input is 2D contiguous and writable, the input\n"
    "    buffer is used directly as the getrf workspace (destroyed on exit).\n"
    "\n"
    "Returns\n"
    "-------\n"
    "det : (...) ndarray\n"
    "    Determinant values, in double precision also for single precision input.\n"
);

static char doc_lu[] = (
    "_linalg_lu(a, permute_l, overwrite_a, /)\n"
    "\n"
    "LU factorization with partial pivoting.\n"
    "\n"
    "Computes P, L, U such that ``A = P @ L @ U`` where P is a permutation,\n"
    "L is unit lower triangular, and U is upper triangular.\n"
    "\n"
    "Parameters\n"
    "----------\n"
    "a : (..., M, N) ndarray\n"
    "    Input array of type float32, float64, complex64, or complex128.\n"
    "permute_l : bool\n"
    "    If True, L is returned already permuted (P @ L) and P is empty.\n"
    "overwrite_a : bool\n"
    "    If True and the input is 2D, F-contiguous, and writable, the input\n"
    "    buffer is reused as the larger factor (destroyed on exit).\n"
    "\n"
    "Returns\n"
    "-------\n"
    "p : (..., M) ndarray of int\n"
    "    Permutation indices. Empty array when permute_l is True.\n"
    "l : (..., M, K) ndarray\n"
    "    Lower triangular factor with unit diagonal, K = min(M, N).\n"
    "u : (..., K, N) ndarray\n"
    "    Upper triangular factor.\n"
);

static char doc_bandwidth[] = (
    "_bandwidth(a, /)\n"
    "\n"
    "Compute the lower and upper bandwidth of a 2D array.\n"
    "\n"
    "Scans the array for the outermost nonzero entries below and above the\n"
    "main diagonal. For C- or F-contiguous arrays an AVX2-accelerated path\n"
    "is used when available; non-contiguous arrays fall back to a strided\n"
    "scalar scan.\n"
    "\n"
    "Parameters\n"
    "----------\n"
    "a : (N, M) ndarray\n"
    "    Input array of type float32, float64, complex64, or complex128.\n"
    "\n"
    "Returns\n"
    "-------\n"
    "lower : int\n"
    "    Lower bandwidth. 0 means no subdiagonal entries, N-1 means full.\n"
    "upper : int\n"
    "    Upper bandwidth. 0 means no superdiagonal entries, M-1 means full.\n"
);
static char doc_inv[] = ("Compute the matrix inverse.");
static char doc_solve[] = ("Solve the linear system of equations.");
static char doc_svd[] = ("SVD factorization.");
static char doc_lstsq[] = ("linear least squares.");
static char doc_eig[] = ("eigenvalue solver.");
static char doc_eigh[] = ("eigenvalue solver for symmetric/hermitian matrices.");
static char doc_cholesky[] = ("Cholesky factorization.");
static char doc_qr[] = ("Compute the qr decomposition.");
static char doc_qr_delete[] = ("Update a QR decomposition after deleting rows or columns.");
static char doc_qr_insert[] = ("Update a QR decomposition after inserting rows or columns.");
static char doc_qr_update[] = ("Update a QR decomposition after a rank-p modification.");
static char doc_qr_form_qTu[] = ("q^H u, for testing the QR update kernels.");

static struct PyMethodDef module_methods[] = {
  {"_bandwidth", _linalg_bandwidth, METH_VARARGS, doc_bandwidth},
  {"_det", _linalg_det, METH_VARARGS, doc_det},
  {"_lu", _linalg_lu, METH_VARARGS, doc_lu},
  {"_inv", _linalg_inv, METH_VARARGS, doc_inv},
  {"_solve", _linalg_solve, METH_VARARGS, doc_solve},
  {"_svd", _linalg_svd, METH_VARARGS, doc_svd},
  {"_lstsq", _linalg_lstsq, METH_VARARGS, doc_lstsq},
  {"_eig", _linalg_eig, METH_VARARGS, doc_eig},
  {"_eigh", _linalg_eigh, METH_VARARGS, doc_eigh},
  {"_cholesky", _linalg_cholesky, METH_VARARGS, doc_cholesky},
  {"_qr", _linalg_qr, METH_VARARGS, doc_qr},
  {"_qr_delete", _linalg_qr_delete, METH_VARARGS, doc_qr_delete},
  {"_qr_insert", _linalg_qr_insert, METH_VARARGS, doc_qr_insert},
  {"_qr_update", _linalg_qr_update, METH_VARARGS, doc_qr_update},
  {"_qr_form_qTu", _linalg_qr_form_qTu, METH_VARARGS, doc_qr_form_qTu},
  {NULL, NULL, 0, NULL}
};


static int module_exec(PyObject *Py_UNUSED(module)) {
    if (_import_array() < 0) { return -1; }
    return 0;
}

static PyModuleDef_Slot module_slots[] = {
    {Py_mod_exec, (void *)module_exec},
    {Py_mod_multiple_interpreters, Py_MOD_PER_INTERPRETER_GIL_SUPPORTED},
#if PY_VERSION_HEX >= 0x030d00f0
    {Py_mod_gil, Py_MOD_GIL_NOT_USED},
#endif
    {0, NULL}
};



// No designated initializers under /std:c++17.
static struct PyModuleDef moduledef = {
    PyModuleDef_HEAD_INIT,                        /* m_base */
    "_batched_linalg",                            /* m_name */
    "Linear algebra extension module for SciPy",  /* m_doc */
    0,                                            /* m_size */
    module_methods,                               /* m_methods */
    module_slots,                                 /* m_slots */
    NULL,                                         /* m_traverse */
    NULL,                                         /* m_clear */
    NULL                                          /* m_free */
};

PyMODINIT_FUNC
PyInit__batched_linalg(void)
{
    return PyModuleDef_Init(&moduledef);
}

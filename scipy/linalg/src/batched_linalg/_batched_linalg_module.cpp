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
 * The Python layer (scipy/linalg/_decomp_update.py) validates the arguments, broadcasts the
 * batch dimensions and prepares every operand in the memory layout its kernel works on. The
 * checks here repeat what memory safety depends on and raise "internal error" otherwise.
 */


/**
 * @brief Whether a slice is F- or C-contiguous by NumPy's rules: dimensions of length 1 are
 *        skipped and a slice with a dimension of length 0 is both.
 *
 * @param rows      Rows of the slice; the length for a vector.
 * @param cols      Columns of the slice; 1 for a vector.
 * @param s0        Byte stride between rows.
 * @param s1        Byte stride between columns.
 * @param itemsize  Size of an element in bytes.
 * @param fortran   Test F-contiguity (else C-contiguity).
 * @return Whether the slice is contiguous in that order.
 */
static bool
qr_update_slice_contiguous(const npy_intp rows, const npy_intp cols, const npy_intp s0, const npy_intp s1, const npy_intp itemsize, const bool fortran)
{
    if (rows == 0 || cols == 0) { return true; }
    const npy_intp dims[2] = {fortran ? rows : cols, fortran ? cols : rows};
    const npy_intp strides[2] = {fortran ? s0 : s1, fortran ? s1 : s0};
    npy_intp expected = itemsize;
    for (int i = 0; i < 2; i++) {
        if (dims[i] != 1) {
            if (strides[i] != expected) { return false; }
            expected *= dims[i];
        }
    }
    return true;
}


/// Raise the ValueError for a violated precondition of a QR update entry point; returns false.
static bool
qr_update_internal_error(const char *func, const char *what)
{
    PyErr_Format(PyExc_ValueError, "scipy.linalg.%s: internal error, %s.", func, what);
    return false;
}


/**
 * @brief Check an operand of the QR update entry points and describe its slices.
 *
 * @param ap         The array.
 * @param func       Public function name for messages.
 * @param what       Message used when a check fails.
 * @param typenum    Required NumPy type number.
 * @param nbatch     Number of batch dimensions.
 * @param bshape     Required batch shape.
 * @param core_ndim  Number of core dimensions, 1 or 2.
 * @param written    The kernel writes into the array, so it has to be writeable.
 * @param op         Receives the description.
 * @return true on success; false with a ValueError set.
 */
static bool
qr_update_operand(PyArrayObject *ap, const char *func, const char *what, const int typenum, const int nbatch, const npy_intp *bshape, const int core_ndim, const bool written, QRUpdateOperand *op)
{
    if (PyArray_TYPE(ap) != typenum || !PyArray_ISBEHAVED_RO(ap) || (written && !PyArray_ISWRITEABLE(ap))
        || PyArray_NDIM(ap) != nbatch + core_ndim) {
        return qr_update_internal_error(func, what);
    }
    const npy_intp *shape = PyArray_SHAPE(ap);
    const npy_intp *strides = PyArray_STRIDES(ap);
    for (int i = 0; i < nbatch; i++) {
        if (shape[i] != bshape[i]) { return qr_update_internal_error(func, what); }
    }
    const npy_intp itemsize = PyArray_ITEMSIZE(ap);
    op->data = PyArray_BYTES(ap);
    op->strides = strides;
    op->is_vector = (core_ndim == 1);
    op->rows = shape[nbatch];
    op->cols = op->is_vector ? 1 : shape[nbatch + 1];
    CBLAS_INT unused;
    if (!checked_narrow<CBLAS_INT>(op->rows, &unused) || !checked_narrow<CBLAS_INT>(op->cols, &unused)) {
        return qr_update_internal_error(func, what);
    }
    const npy_intp len[2] = {op->rows, op->cols};
    const npy_intp bytes[2] = {strides[nbatch], op->is_vector ? 0 : strides[nbatch + 1]};
    for (int i = 0; i < core_ndim; i++) {
        // element strides as the kernels address them; a dimension of length <= 1 is never stepped
        const npy_intp elem = bytes[i] / itemsize;
        const npy_intp mag = elem < 0 ? -elem : elem;
        if (bytes[i] % itemsize != 0 || (len[i] > 1 && elem <= 0) || mag > (npy_intp)CBLAS_INT_MAX) {
            return qr_update_internal_error(func, what);
        }
        op->s[i] = (CBLAS_INT)elem;
    }
    op->s[1] = op->is_vector ? 0 : op->s[1];
    op->f_contiguous = qr_update_slice_contiguous(op->rows, op->cols, bytes[0], bytes[1], itemsize, true);
    op->c_contiguous = qr_update_slice_contiguous(op->rows, op->cols, bytes[0], bytes[1], itemsize, false);
    return true;
}


/**
 * @brief Check the per-slice index array k and return its data.
 *
 * @param ap      int64 array of the batch shape, C-contiguous.
 * @param func    Public function name for messages.
 * @param nbatch  Number of batch dimensions.
 * @param bshape  Batch shape.
 * @param outer   Receives the number of slices.
 * @return The values, or NULL with a ValueError set.
 */
static const int64_t*
qr_update_k(PyArrayObject *ap, const char *func, const int nbatch, const npy_intp *bshape, npy_intp *outer)
{
    *outer = 1;
    for (int i = 0; i < nbatch; i++) { *outer *= bshape[i]; }
    if (PyArray_TYPE(ap) != NPY_INT64 || !PyArray_IS_C_CONTIGUOUS(ap) || !PyArray_ISALIGNED(ap)
        || PyArray_NDIM(ap) != nbatch || PyArray_SIZE(ap) != *outer) {
        qr_update_internal_error(func, "k");
        return NULL;
    }
    for (int i = 0; i < nbatch; i++) {
        if (PyArray_SHAPE(ap)[i] != bshape[i]) { qr_update_internal_error(func, "k"); return NULL; }
    }
    return static_cast<const int64_t *>(PyArray_DATA(ap));
}


/// Whether every k[idx] satisfies lo <= k[idx] <= hi.
static bool
qr_update_k_in_range(const int64_t *k, const npy_intp outer, const int64_t lo, const int64_t hi)
{
    for (npy_intp idx = 0; idx < outer; idx++) {
        if (k[idx] < lo || k[idx] > hi) { return false; }
    }
    return true;
}


static PyObject*
_linalg_qr_delete(PyObject* Py_UNUSED(dummy), PyObject* args) {
    const char *func = "qr_delete";
    PyArrayObject *ap_Q = NULL, *ap_R = NULL, *ap_k = NULL;
    Py_ssize_t kernel_idx = 0, p_in = 0;

    if (!PyArg_ParseTuple(args, "O!O!O!nn", &PyArray_Type, (PyObject **)&ap_Q, &PyArray_Type, (PyObject **)&ap_R,
                          &PyArray_Type, (PyObject **)&ap_k, &kernel_idx, &p_in)) {
        return NULL;
    }
    if (PyArray_NDIM(ap_Q) < 2) { qr_update_internal_error(func, "Q"); return NULL; }
    const int typenum = PyArray_TYPE(ap_Q);
    const int nbatch = PyArray_NDIM(ap_Q) - 2;
    const npy_intp *bshape = PyArray_SHAPE(ap_Q);

    QRUpdateOperand Q, R;
    npy_intp outer = 0;
    if (!qr_update_operand(ap_Q, func, "Q", typenum, nbatch, bshape, 2, true, &Q)
        || !qr_update_operand(ap_R, func, "R", typenum, nbatch, bshape, 2, true, &R)) {
        return NULL;
    }
    const int64_t *k = qr_update_k(ap_k, func, nbatch, bshape, &outer);
    if (!k) { return NULL; }

    const npy_intp m = Q.rows, o = Q.cols, n = R.cols;
    if (R.rows != o || p_in < 1 || p_in > CBLAS_INT_MAX) { qr_update_internal_error(func, "shapes"); return NULL; }
    const CBLAS_INT p = (CBLAS_INT)p_in;
    const QRDeleteKernel kernel = static_cast<QRDeleteKernel>(kernel_idx);
    CBLAS_INT p_eco = 0;
    bool qisF = false;

    switch (kernel) {
        case QRDeleteKernel::ROW_THIN:
            // economic: Q is m-by-n, R is n-by-n; the rows beyond m - n are deleted as from a
            // full decomposition. Q is read with leading dimension m or n.
            p_eco = (m - p >= n) ? p : (CBLAS_INT)(m - n);
            if (m < 2 || n < 1 || p_eco < 0 || !(Q.f_contiguous || Q.c_contiguous)
                || !qr_update_k_in_range(k, outer, 0, m - p)) {
                qr_update_internal_error(func, "ROW_THIN operands");
                return NULL;
            }
            qisF = Q.f_contiguous;
            break;
        case QRDeleteKernel::ROW_FULL:
            if (o != m || !qr_update_k_in_range(k, outer, 0, m - p)) {
                qr_update_internal_error(func, "ROW_FULL operands");
                return NULL;
            }
            break;
        case QRDeleteKernel::COL:
            if (p != 1 || n < 1 || !qr_update_k_in_range(k, outer, 0, n - 1)) {
                qr_update_internal_error(func, "COL operands");
                return NULL;
            }
            break;
        case QRDeleteKernel::COL_BLOCK:
            // Householder reflectors through ?larf: Q and R with leading dimensions m and o
            if (!Q.f_contiguous || !R.f_contiguous || !qr_update_k_in_range(k, outer, 0, n - p)) {
                qr_update_internal_error(func, "COL_BLOCK operands");
                return NULL;
            }
            break;
        default:
            qr_update_internal_error(func, "unknown kernel");
            return NULL;
    }

    npy_intp failed = -1;
    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _qr_delete<T>(kernel, Q, R, k, p, p_eco, qisF, nbatch, bshape, outer, &failed);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, func, typenum); }

    return PyLong_FromSsize_t(failed);
}


static PyObject*
_linalg_qr_insert(PyObject* Py_UNUSED(dummy), PyObject* args) {
    const char *func = "qr_insert";
    PyArrayObject *ap_Q = NULL, *ap_R = NULL, *ap_k = NULL;
    PyObject *ob_Qform = NULL, *ob_u = NULL;
    Py_ssize_t kernel_idx = 0, p_in = 0;
    double rcond = 0.0;

    if (!PyArg_ParseTuple(args, "O!OO!OO!nnd", &PyArray_Type, (PyObject **)&ap_Q, &ob_Qform,
                          &PyArray_Type, (PyObject **)&ap_R, &ob_u, &PyArray_Type, (PyObject **)&ap_k,
                          &kernel_idx, &p_in, &rcond)) {
        return NULL;
    }
    if (PyArray_NDIM(ap_Q) < 2) { qr_update_internal_error(func, "Q"); return NULL; }
    const int typenum = PyArray_TYPE(ap_Q);
    const int nbatch = PyArray_NDIM(ap_Q) - 2;
    const npy_intp *bshape = PyArray_SHAPE(ap_Q);
    const QRInsertKernel kernel = static_cast<QRInsertKernel>(kernel_idx);
    const bool col_full = (kernel == QRInsertKernel::COL_FULL || kernel == QRInsertKernel::COL_FULL_BLOCK);
    const bool row_full = (kernel == QRInsertKernel::ROW_FULL || kernel == QRInsertKernel::ROW_FULL_BLOCK);

    QRUpdateOperand Q, Qform, R, u;
    npy_intp outer = 0;
    if (!qr_update_operand(ap_Q, func, "Q", typenum, nbatch, bshape, 2, true, &Q)
        || !qr_update_operand(ap_R, func, "R", typenum, nbatch, bshape, 2, true, &R)) {
        return NULL;
    }
    if (col_full) {
        if (!PyArray_Check(ob_Qform)) { qr_update_internal_error(func, "Qform"); return NULL; }
        if (!qr_update_operand((PyArrayObject *)ob_Qform, func, "Qform", typenum, nbatch, bshape, 2, false, &Qform)) {
            return NULL;
        }
    }
    if (!row_full) {
        if (!PyArray_Check(ob_u)) { qr_update_internal_error(func, "u"); return NULL; }
        PyArrayObject *ap_u = (PyArrayObject *)ob_u;
        const int u_core = PyArray_NDIM(ap_u) - nbatch;
        if (u_core != 1 && u_core != 2) { qr_update_internal_error(func, "u"); return NULL; }
        if (!qr_update_operand(ap_u, func, "u", typenum, nbatch, bshape, u_core, true, &u)) { return NULL; }
    }
    const int64_t *k = qr_update_k(ap_k, func, nbatch, bshape, &outer);
    if (!k) { return NULL; }
    if (p_in < 1 || p_in > CBLAS_INT_MAX) { qr_update_internal_error(func, "p"); return NULL; }
    const CBLAS_INT p = (CBLAS_INT)p_in;
    CBLAS_INT p_eco = 0;
    bool ok = true;

    switch (kernel) {
        case QRInsertKernel::ROW_THIN: {
            // Q is (m+1)-by-(n+1), R is n-by-n, u is a row of length n; the kernel steps along u
            // with its first stride, which addresses the row only for a vector or equal strides
            const npy_intp n = R.cols;
            ok = p == 1 && R.rows == n && Q.cols == n + 1 && Q.rows >= 1
                 && (u.is_vector ? u.rows == n : (u.rows == 1 && u.cols == n && (n <= 1 || u.s[0] == u.s[1])))
                 && qr_update_k_in_range(k, outer, 0, Q.rows - 1);
            break;
        }
        case QRInsertKernel::ROW_THIN_BLOCK: {
            // Q is (m+p)-by-(n+p) with leading dimension m+p, u is p-by-n with leading dimension p
            const npy_intp n = R.cols;
            ok = R.rows == n && Q.cols == n + p && Q.rows >= p && Q.f_contiguous
                 && !u.is_vector && u.rows == p && u.cols == n && u.f_contiguous
                 && qr_update_k_in_range(k, outer, 0, Q.rows - p);
            break;
        }
        case QRInsertKernel::ROW_FULL:
            ok = p == 1 && Q.rows == Q.cols && R.rows == Q.rows && Q.rows >= 1
                 && qr_update_k_in_range(k, outer, 0, Q.rows - 1);
            break;
        case QRInsertKernel::ROW_FULL_BLOCK:
            // reflectors through ?larf and contiguous column zeroing: F-contiguous Q and R
            ok = Q.rows == Q.cols && R.rows == Q.rows && Q.rows >= p && Q.f_contiguous && R.f_contiguous
                 && qr_update_k_in_range(k, outer, 0, Q.rows - p);
            break;
        case QRInsertKernel::COL_THIN: {
            // Q is m-by-(n+p_eco) and R (n+p_eco)-by-(n+p), both read with leading dimension m;
            // u is m or m-by-p, F-contiguous when columns are also inserted as into a full one
            const npy_intp m = Q.rows, n = R.cols - p;
            p_eco = (n + p <= m) ? p : (CBLAS_INT)(m - n);
            ok = m >= 1 && n >= 0 && p_eco >= 1 && Q.cols == n + p_eco && R.rows == n + p_eco
                 && Q.f_contiguous && R.f_contiguous
                 && (u.is_vector ? (p == 1 && u.rows == m) : (u.rows == m && u.cols == p))
                 && (p - p_eco == 0 || u.f_contiguous)
                 && qr_update_k_in_range(k, outer, 0, n);
            break;
        }
        case QRInsertKernel::COL_FULL:
        case QRInsertKernel::COL_FULL_BLOCK: {
            // Qform is m-by-m, F- or C-contiguous; R is m-by-(n+p), F-contiguous; u is m or
            // m-by-p, F- or C-contiguous when a matrix; COL_FULL_BLOCK also needs an F-contiguous Q
            const npy_intp m = Q.rows, n = R.cols - p;
            ok = Q.cols == m && Qform.rows == m && Qform.cols == m && R.rows == m && n >= 0
                 && (Qform.f_contiguous || Qform.c_contiguous) && R.f_contiguous
                 && (u.is_vector ? (p == 1 && u.rows == m) : (u.rows == m && u.cols == p && (u.f_contiguous || u.c_contiguous)))
                 && (kernel == QRInsertKernel::COL_FULL ? p == 1 : Q.f_contiguous)
                 && qr_update_k_in_range(k, outer, 0, n);
            break;
        }
        default:
            ok = false;
    }
    if (!ok) { qr_update_internal_error(func, "kernel operands"); return NULL; }

    npy_intp failed = -1;
    double rc_found = 0.0;
    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _qr_insert<T>(kernel, Q, Qform, R, u, k, p, p_eco, rcond, nbatch, bshape, outer, &failed, &rc_found);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, func, typenum); }

    return Py_BuildValue("nd", (Py_ssize_t)failed, rc_found);
}


static PyObject*
_linalg_qr_update(PyObject* Py_UNUSED(dummy), PyObject* args) {
    const char *func = "qr_update";
    PyArrayObject *ap_Q = NULL, *ap_u = NULL, *ap_aux = NULL;
    PyObject *ob_R = NULL, *ob_v = NULL;
    Py_ssize_t kernel_idx = 0;

    if (!PyArg_ParseTuple(args, "O!OO!OO!n", &PyArray_Type, (PyObject **)&ap_Q, &ob_R,
                          &PyArray_Type, (PyObject **)&ap_u, &ob_v, &PyArray_Type, (PyObject **)&ap_aux,
                          &kernel_idx)) {
        return NULL;
    }
    if (PyArray_NDIM(ap_Q) < 2) { qr_update_internal_error(func, "Q"); return NULL; }
    const int typenum = PyArray_TYPE(ap_Q);
    const int nbatch = PyArray_NDIM(ap_Q) - 2;
    const npy_intp *bshape = PyArray_SHAPE(ap_Q);
    const QRUpdateKernel kernel = static_cast<QRUpdateKernel>(kernel_idx);
    const bool form_only = (kernel == QRUpdateKernel::FORM_QTU);
    npy_intp outer = 1;
    for (int i = 0; i < nbatch; i++) { outer *= bshape[i]; }

    QRUpdateOperand Q, R, u, v, aux;
    const int u_core = PyArray_NDIM(ap_u) - nbatch;
    if (u_core != 1 && u_core != 2) { qr_update_internal_error(func, "u"); return NULL; }
    if (!qr_update_operand(ap_Q, func, "Q", typenum, nbatch, bshape, 2, !form_only, &Q)
        || !qr_update_operand(ap_u, func, "u", typenum, nbatch, bshape, u_core, true, &u)
        || !qr_update_operand(ap_aux, func, "aux", typenum, nbatch, bshape, PyArray_NDIM(ap_aux) - nbatch, true, &aux)) {
        return NULL;
    }
    if (!form_only) {
        if (!PyArray_Check(ob_R) || !PyArray_Check(ob_v)) { qr_update_internal_error(func, "R or v"); return NULL; }
        PyArrayObject *ap_v = (PyArrayObject *)ob_v;
        const int v_core = PyArray_NDIM(ap_v) - nbatch;
        if ((v_core != 1 && v_core != 2)
            || !qr_update_operand((PyArrayObject *)ob_R, func, "R", typenum, nbatch, bshape, 2, true, &R)
            || !qr_update_operand(ap_v, func, "v", typenum, nbatch, bshape, v_core, true, &v)) {
            return NULL;
        }
    }

    const npy_intp m = Q.rows;
    bool ok = true, qisF = false;
    // form_qTu reads Q with leading dimension m or n and a matrix u with its own; a matrix
    // output is written with leading dimension m
    const bool qtu_ok = Q.rows == Q.cols && (Q.f_contiguous || Q.c_contiguous)
                        && (u.is_vector ? (aux.is_vector && aux.rows == m)
                                        : (u.f_contiguous || u.c_contiguous) && !aux.is_vector
                                          && aux.rows == m && aux.cols == u.cols && aux.f_contiguous)
                        && u.rows == m;

    switch (kernel) {
        case QRUpdateKernel::THIN_RANK_1:
        case QRUpdateKernel::THIN_RANK_P: {
            // Q is m-by-n, dense, read with leading dimension m or n; s holds 2n elements
            const npy_intp n = Q.cols;
            const bool rank_1 = (kernel == QRUpdateKernel::THIN_RANK_1);
            ok = n >= 1 && R.rows == n && R.cols == n && (Q.f_contiguous || Q.c_contiguous)
                 && u.rows == m && v.rows == n && u.is_vector == rank_1 && v.is_vector == rank_1
                 && (rank_1 || u.cols == v.cols)
                 && aux.is_vector && aux.rows == 2 * n && aux.s[0] == 1;
            qisF = Q.f_contiguous;
            break;
        }
        case QRUpdateKernel::FULL_RANK_1:
            ok = qtu_ok && u.is_vector && v.is_vector && R.rows == m && v.rows == R.cols;
            break;
        case QRUpdateKernel::FULL_RANK_P:
            // v holds v^T, p-by-n with leading dimension p; Q and R are read through ?larf
            ok = qtu_ok && !u.is_vector && !v.is_vector && R.rows == m && Q.f_contiguous && R.f_contiguous
                 && v.rows == u.cols && v.cols == R.cols && v.f_contiguous && u.cols <= m;
            break;
        case QRUpdateKernel::FORM_QTU:
            ok = qtu_ok;
            break;
        default:
            ok = false;
    }
    if (!ok) { qr_update_internal_error(func, "kernel operands"); return NULL; }

    BatchStatus status;
    Py_BEGIN_ALLOW_THREADS
    status = dispatch_dtype(typenum, [&](auto tag) {
        using T = decltype(tag);
        return _qr_update<T>(kernel, Q, R, u, v, aux, qisF, nbatch, bshape, outer);
    });
    Py_END_ALLOW_THREADS
    if (status.code != BatchCode::ok) { return set_batch_error(status, func, typenum); }

    Py_RETURN_NONE;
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

#pragma once

namespace sp_linalg {


using wrapper::f32;
using wrapper::f64;
using wrapper::c64;
using wrapper::c128;
using wrapper::real_of_t;
using wrapper::complex_of_t;
using wrapper::is_complex_v;
using lapack::irwork_t;


/**
 * @brief Kind of failure of a whole batched call.
 *
 * The switch in set_batch_error lists every code and has no default label, so the compiler
 * warns when a code is added but not handled. ok and unknown values raise a SystemError there.
 */
enum class BatchCode {
    ok,
    no_memory,            ///< A workspace allocation failed.
    too_large,            ///< A dimension or workspace size passed to LAPACK does not fit CBLAS_INT.
    lapack_error,         ///< A LAPACK routine rejected an argument (info < 0).
    bad_dtype,            ///< The array dtype is not float32, float64, complex64 or complex128.
    unexpected_exception, ///< A driver threw a C++ exception other than std::bad_alloc.
};


/**
 * @brief Outcome of a whole batched call, as opposed to the per-slice SliceStatus.
 *
 * too_large means a number passed to LAPACK does not fit CBLAS_INT, a limit of the LAPACK build.
 * no_memory means an allocation failed. A count that only sizes an allocation, such as n * n for
 * the copy of a slice, never goes to LAPACK and can only end in no_memory.
 *
 * A slice for which LAPACK returns info > 0, such as a singular matrix, does not fail the call.
 * The driver records it in the SliceStatusVec and returns ok, and the Python layer raises from it.
 */
struct BatchStatus {
    BatchCode code = BatchCode::ok;
    const char *routine = nullptr;   ///< LAPACK routine without its s/d/c/z prefix; nullptr for a dimension.
    int64_t value = 0;               ///< too_large: the size that does not fit, -1 if unknown; lapack_error: info.
};


/**
 * @brief The deleter of Workspace: returns the memory with PyMem_RawFree.
 */
struct WorkspaceDeleter {
    void operator()(void *p) const noexcept { PyMem_RawFree(p); }
};


/**
 * @brief Owning pointer to an uninitialized workspace array obtained from PyMem_RawMalloc.
 */
template <class T>
using Workspace = std::unique_ptr<T[], WorkspaceDeleter>;


/*
 * Workspace counts are std::uint64_t and do not overflow. Each is a sum of a few small multiples
 * of matrix sizes taken from existing arrays, which are below 2**61 because NumPy keeps the size
 * in bytes of any array within npy_intp, and of values that fit CBLAS_INT.
 */


/*
 * Workspace sizes that LAPACK computes itself
 *
 * Some LAPACK routines compute their workspace sizes in CBLAS_INT, already in the query, and on
 * LP64 builds this can overflow into a size that is too small. checked_narrow cannot see that,
 * so for these routines the drivers evaluate the Reference-LAPACK formulas in 64 bits first and
 * return too_large if the result does not fit.
 *
 * A LAPACK library that asks for more than Reference-LAPACK, for example with larger block
 * sizes, can still overflow for sizes just below this limit.
 */


/**
 * @brief Allocate an uninitialized workspace array.
 *
 * @param count  Number of elements of type T; 0 gives a valid pointer to no elements.
 * @return An owning pointer to the array, never empty.
 * @throws std::bad_alloc if `count * sizeof(T)` exceeds SIZE_MAX or the allocation fails.
 */
template <class T>
Workspace<T> alloc_workspace(const std::uint64_t count)
{
    if (count > SIZE_MAX / sizeof(T)) { throw std::bad_alloc(); }
    T *p = static_cast<T *>(PyMem_RawMalloc(static_cast<std::size_t>(count) * sizeof(T)));
    if (!p) { throw std::bad_alloc(); }
    return Workspace<T>(p);
}


/**
 * @brief The deleter of OwnedArray: releases the reference with Py_XDECREF.
 */
struct OwnedArrayDeleter {
    void operator()(PyArrayObject *p) const noexcept { Py_XDECREF(p); }
};


/**
 * @brief Owning reference to a NumPy array; `release()` hands the reference to the caller.
 *
 * Pass it to the "N" format of Py_BuildValue with `release()`, not `get()`, because "N" takes
 * over the reference.
 *
 * For the same reason a missing output goes to "N" as Py_NewRef(Py_None). None is immortal since
 * Python 3.12, but code built with the limited API against Python 3.11 or older headers still
 * decrements its reference count, and None can become mortal again:
 * https://github.com/python/cpython/issues/158401
 */
using OwnedArray = std::unique_ptr<PyArrayObject, OwnedArrayDeleter>;


/**
 * @brief Whether a driver may work on an input array in place instead of on a copy.
 *
 * The drivers hand such an array to LAPACK as it is, so it has to be 2-D, writeable and
 * F-contiguous. The Python layer checks this too, but memory safety depends on it.
 *
 * @param ap            The input array.
 * @param c_order_too   Also accept a C-contiguous array, for drivers that can work on the transpose.
 */
inline bool
usable_in_place(PyArrayObject *ap, const bool c_order_too = false) {
    if (PyArray_NDIM(ap) != 2 || !PyArray_ISWRITEABLE(ap)) { return false; }
    return PyArray_IS_F_CONTIGUOUS(ap) || (c_order_too && PyArray_IS_C_CONTIGUOUS(ap));
}


/**
 * @brief Convert a nonnegative size to a narrower integer type, detecting loss.
 *
 * @param v    The size; negative values are rejected.
 * @param out  Receives `v` converted to To; written only on success.
 * @return true if `v` is nonnegative and representable in To.
 */
template <class To, class From>
bool checked_narrow(const From v, To *out) noexcept
{
    static_assert(std::is_integral_v<To> && std::is_integral_v<From>);
    if constexpr (std::is_signed_v<From>) {
        if (v < 0) { return false; }
    }
    using UFrom = std::make_unsigned_t<From>;
    using UTo = std::make_unsigned_t<To>;
    if (static_cast<UFrom>(v) > static_cast<UTo>(std::numeric_limits<To>::max())) { return false; }
    *out = static_cast<To>(v);
    return true;
}


/**
 * @brief Call a generic callable with a value of the C++ type matching a NumPy dtype.
 *
 * Callers run this with the thread state detached (Py_BEGIN_ALLOW_THREADS), so @p f may read
 * PyArrayObject fields (PyArray_DATA, PyArray_SHAPE, ...) but must not create objects, change
 * reference counts or set exceptions.
 *
 * Meanwhile other threads run. Keeping them away from the arrays the call reads, or writes with
 * overwrite_a or overwrite_b, is up to the caller, as with NumPy functions that write into
 * `out=` without the GIL.
 *
 * @param typenum  NumPy type number; NPY_FLOAT32, NPY_FLOAT64, NPY_COMPLEX64 and NPY_COMPLEX128 are
 *                 dispatched.
 * @param f        Callable invoked as `f(f32{})`, `f(f64{})`, `f(c64{})` or `f(c128{})`, returning a
 *                 BatchStatus; it may throw std::bad_alloc, e.g. from alloc_workspace.
 * @return The result of @p f; BatchCode::bad_dtype for any other @p typenum;
 *         BatchCode::no_memory if @p f throws std::bad_alloc; BatchCode::unexpected_exception
 *         if it throws anything else, since an exception must not leave this function.
 */
template <class F>
BatchStatus dispatch_dtype(const int typenum, F &&f) noexcept
{
    try {
        switch (typenum) {
            case NPY_FLOAT32:    return f(f32{});
            case NPY_FLOAT64:    return f(f64{});
            case NPY_COMPLEX64:  return f(c64{});
            case NPY_COMPLEX128: return f(c128{});
            default:             return {BatchCode::bad_dtype};
        }
    } catch (const std::bad_alloc &) {
        return {BatchCode::no_memory};
    } catch (...) {
        return {BatchCode::unexpected_exception};
    }
}


// Structure tags; python side maps assume_a strings to these values
enum class St : Py_ssize_t
{
    NONE = -1,
    GENERAL = 0,
    DIAGONAL = 11,
    TRIDIAGONAL = 31,
    BANDED = 41,
    UPPER_TRIANGULAR = 21,
    LOWER_TRIANGULAR = 22,
    POS_DEF = 101,
    SYM = 201,
    HER = 211
};


/*
 * Rich return object
 */
struct SliceStatus {
    Py_ssize_t slice_num;
    Py_ssize_t structure;
    int is_singular;
    int is_ill_conditioned;
    double rcond;
    Py_ssize_t lapack_info;
};


inline void init_status(SliceStatus& slice_status, const npy_intp idx, const St slice_structure) {
    slice_status.slice_num = idx;
    slice_status.structure = (Py_ssize_t)slice_structure;
    slice_status.is_singular = 0;
    slice_status.is_ill_conditioned = 0;
    slice_status.rcond = 0;
    slice_status.lapack_info = 0;
}


typedef std::vector<SliceStatus> SliceStatusVec;


/*
 * When looping over slices, each `solve_slice_XYZ` return the `status` struct,
 * which records one of three possible outcomes:
 *
 *  - the slice is singular or LAPACK returned non-zero `info`
 *  - the slice is detected to be ill-conditioned
 *  - all is well
 *
 * In the first two cases, we record the `status` in `vec_status`.
 * For non-recoverable errors (singularity of non-zero info), we terminate the loop over the slices.
 */
inline int
_detect_problems(const SliceStatus& slice_status, SliceStatusVec& vec_status) {
    if ((slice_status.lapack_info < 0) || (slice_status.is_singular)) {
        vec_status.push_back(slice_status);
        return 1;
    }
    else if (slice_status.is_ill_conditioned) {
        vec_status.push_back(slice_status);
    }
    return 0;
}


/*
 * lwork defensive handler :
 *  cf https://github.com/scipy/scipy/blob/v1.15.2/scipy/linalg/lapack.py#L1004
 *
 *  Round floating-point lwork returned by lapack to integer.
 *
 *  Several LAPACK routines compute optimal values for LWORK, which
 *  they return in a floating-point variable. However, for large
 *  values of LWORK, single-precision floating point is not sufficient
 *  to hold the exact value --- some LAPACK versions (<= 3.5.0 at
 *  least) truncate the returned integer to single precision and in
 *  some cases this can be smaller than the required value.
 *
 *  The fudge_factor comes from
 *  https://github.com/scipy/scipy/blob/v1.15.2/scipy/linalg/_basic.py#L1154
 *
 *  A fudge factor of 1% was added in commit https://github.com/scipy/scipy/commit/dfb543c147c
 *  to avoid a "curious segfault with 500x500 matrices and OpenBLAS".
 *
 *  Returns -1 when the size does not fit CBLAS_INT. If `size` is not null it then receives the
 *  refused size: INT64_MAX for values beyond it, -1 for NaN or negative values, whose size is
 *  unknown.
 */
template<typename T>
CBLAS_INT _calc_lwork(const T _lwrk, const f64 fudge_factor=1.0, int64_t *size=nullptr) {
    // 2**digits is one above the largest CBLAS_INT and exact in either precision, so the values
    // strictly below it, and only those, convert to CBLAS_INT without overflow
    const f64 limit = std::ldexp(1.0, std::numeric_limits<CBLAS_INT>::digits);

    // In double, so that the fudge factor cannot push a float out of range. Every value outside
    // [0, limit), NaN and infinities included, is refused before any conversion.
    f64 value = static_cast<f64>(std::real(_lwrk)) * fudge_factor;
    if constexpr (std::is_same_v<real_of_t<T>, f32>) {
        // Single-precision routine -- take next fp value to work
        // around possible truncation in LAPACK code
        if (value >= 0 && value < limit) {
            value = std::nextafter(static_cast<f32>(value), std::numeric_limits<f32>::infinity());
        }
    }
    if (!(value >= 0 && value < limit)) {
        if (size) { *size = !(value >= 0) ? -1 : (value < std::ldexp(1.0, 63)) ? static_cast<int64_t>(value) : INT64_MAX; }
        return -1;
    }
    return value > 0 ? static_cast<CBLAS_INT>(value) : 1;
}


/**
 * @brief Pointer to the first element of the idx-th 2-D slice of an array of ndim >= 2.
 *
 * The caller's arrays are addressed in bytes, because their strides need not be multiples of
 * the item size. Arrays this module allocates, and inputs the Python layer passes to be
 * overwritten, are contiguous and aligned, so they are used as T* directly.
 *
 * @tparam T       Element type; may be const.
 * @param idx      Slice index in C order over the leading ndim - 2 dimensions.
 * @param data     The array's PyArray_BYTES.
 * @param ndim     Number of dimensions.
 * @param shape    Shape of the array.
 * @param strides  Byte strides of the array.
 * @return @p data advanced by the byte offset of the slice, as a pointer to T.
 */
template<typename T>
T* compute_slice_ptr(const npy_intp idx, char *data, const npy_intp ndim, const npy_intp *shape, const npy_intp *strides) {
    npy_intp offset = 0;
    npy_intp temp_idx = idx;
    for (int i = ndim - 3; i >= 0; i--) {
        offset += (temp_idx % shape[i]) * strides[i];
        temp_idx /= shape[i];
    }
    return reinterpret_cast<T *>(data + offset);
}


/**
 * @brief Copy a strided m-by-n matrix into a column-major buffer.
 *
 * @param dst  Column-major destination; element (i, j) is written to `dst[i + j*ld]`.
 * @param src  First element of the source matrix.
 * @param m    Number of rows.
 * @param n    Number of columns.
 * @param s0   Byte stride between consecutive rows of @p src; may be negative.
 * @param s1   Byte stride between consecutive columns of @p src; may be negative.
 * @param ld   Leading dimension of @p dst, at least @p m.
 */
template<typename T>
void copy_strided_to_f(T *dst, const T *src, const npy_intp m, const npy_intp n, const npy_intp s0, const npy_intp s1, const npy_intp ld) noexcept
{
    // For larger matrices (n >= 8), the array is partitioned as:
    // [       |   ]
    // [   A   |   ]
    // [       | C ]
    // [-------|   ]
    // [   B   |   ]
    //
    // where A is the largest (k*8)x(k*8) block, for some k <= n/8
    // and if exist, B is the bottom edge, C is the right pane.
    // Perform strided reads and sequential writes.
    const char *base = reinterpret_cast<const char *>(src);

    // Walk along the smallest stride, account for strides possibly being negative
    std::uint64_t abs_s0 = s0 < 0 ? 0 - static_cast<uint64_t>(s0) : s0;
    std::uint64_t abs_s1 = s1 < 0 ? 0 - static_cast<uint64_t>(s1) : s1;

    const npy_intp block_size = 8;
    const npy_intp m_max = m & ~(block_size - 1); // Round down to multiple of 8
    const npy_intp n_max = n & ~(block_size - 1);

    // Main 8x8 blocks: reverse pattern (sequential writes, strided reads)
    if (abs_s1 <= abs_s0) { // Walk along rows
        for (npy_intp cb = 0; cb < n_max; cb += block_size) {
            for (npy_intp rb = 0; rb < m_max; rb += block_size) {
                const char *src_origin = base + rb * s0 + cb * s1;
                T *dst_origin = dst + rb + cb * ld; // F-ordered; row + ldb * column

                for (npy_intp i = 0; i < block_size; i++) {
                    const char *src_row = src_origin + i * s0;
                    for (npy_intp j = 0; j < block_size; j++) {
                        dst_origin[i + j * ld] = *reinterpret_cast<const T *>(src_row + j * s1);
                    }
                }
            }
        }
    } else { // Walk along columns
        for (npy_intp rb = 0; rb < m_max; rb += block_size) {
            for (npy_intp cb = 0; cb < n_max; cb += block_size) {
                const char *src_origin = base + rb * s0 + cb * s1;
                T *dst_origin = dst + rb + cb * ld; // F-ordered; row + ldb * column

                for (npy_intp i = 0; i < block_size; i++) {
                    const char *src_col = src_origin + i * s1;
                    T *dst_col = dst_origin + i * ld;
                    for (npy_intp j = 0; j < block_size; j++) {
                        dst_col[j] = *reinterpret_cast<const T *>(src_col + j * s0);
                    }
                }
            }
        }
    }

    // Handle B and C blocks if present
    if (m_max < m) {
        // Bottom edge (remainder rows, columns of A)
        const npy_intp m_remain = m - m_max;
        const char *src_origin = base + m_max * s0;
        T *dst_origin = dst + m_max;

        if (abs_s1 <= abs_s0) { // Walk along rows
            for (npy_intp cb = 0; cb < n_max; cb += block_size) {
                const char *src_block_origin = src_origin + cb * s1;
                T *dst_block_origin = dst_origin + cb * ld;

                for (npy_intp i = 0; i < m_remain; i++) {
                    const char *src_row = src_block_origin + i * s0;
                    for (npy_intp j = 0; j < block_size; j++) {
                        dst_block_origin[i + j * ld] =
                            *reinterpret_cast<const T *>(src_row + j * s1);
                    }
                }
            }
        } else { // Walk along columns
            for (npy_intp cb = 0; cb < n_max; cb += block_size) {
                const char *src_block_origin = src_origin + cb * s1;
                T *dst_block_origin = dst_origin + cb * ld;

                for (npy_intp i = 0; i < block_size; i++) {
                    const char *src_col = src_block_origin + i * s1;
                    T *dst_col = dst_block_origin + i * ld;
                    for (npy_intp j = 0; j < m_remain; j++) {
                        dst_col[j] = *reinterpret_cast<const T *>(src_col + j * s0);
                    }
                }
            }
        }
    }

    if (n_max < n) {
        // Right edge + corner (remainder columns, all rows)
        const npy_intp n_remain = n - n_max;
        const char *src_origin = base + n_max * s1;
        T *dst_origin = dst + n_max * ld;

        if (abs_s1 <= abs_s0) { // Walk along rows
            for (npy_intp i = 0; i < m; i++) {
                const char *src_row = src_origin + i * s0;
                for (npy_intp j = 0; j < n_remain; j++) {
                    dst_origin[i + j * ld] = *reinterpret_cast<const T *>(src_row + j * s1);
                }
            }
        } else { // Walk along columns
            for (npy_intp i = 0; i < n_remain; i++) {
                const char *src_col = src_origin + i * s1;
                T *dst_col = dst_origin + i * ld;
                for (npy_intp j = 0; j < m; j++) {
                    dst_col[j] = *reinterpret_cast<const T *>(src_col + j * s0);
                }
            }
        }
    }
}


/*
 * Copy m-by-n F-ordered `src` to C-ordered `dst`.
 *
 * `src` is ldb-by-n, F-ordered
 * `dst` is m-by-n, C-ordered
 *
 * The default is to have src and dst of the same size (ldb=-1 means ldb=m)
 *
 * See `copy_strided_to_f` for an explanation about the blocking performed
 * in this function.
 */
template<typename T>
void copy_slice_F_to_C(T* dst, const T* src, const npy_intp m, const npy_intp n, npy_intp ldb=-1) {
    if (ldb == -1) { ldb = m; }

    const npy_intp block_size = 8;
    const npy_intp m_max = m & ~(block_size - 1); // Round down to multiple of 8
    const npy_intp n_max = n & ~(block_size - 1);

    // Main block
    for (npy_intp rb = 0; rb < m_max; rb += block_size) {
        for (npy_intp cb = 0; cb < n_max; cb += block_size) {
            const T *src_origin = src + rb + cb * ldb;
            T *dst_origin = dst + n * rb + cb;

            for (npy_intp i = 0; i < block_size; i++) { // row index
                for (npy_intp j = 0; j < block_size; j++) { // column index
                    dst_origin[i * n + j] = src_origin[i + j * ldb];
                }
            }
        }
    }

    // Bottom rows
    if (m_max < m) {
        const npy_intp m_remain = m - m_max;
        for (npy_intp cb = 0; cb < n_max; cb += block_size) {
            const T *src_origin = src + m_max + cb * ldb;
            T *dst_origin = dst + n * m_max + cb;

            for (npy_intp i = 0; i < m_remain; i++) {
                for (npy_intp j = 0; j < block_size; j++) {
                    dst_origin[i * n + j] = src_origin[i + j * ldb];
                }
            }
        }
    }

    // Remaining columns
    if (n_max < n) {
        const npy_intp n_remain = n - n_max;
        for (npy_intp i = 0; i < m; i++) {
            const T *src_row = src + i + n_max * ldb;
            T *dst_row = dst + n * i + n_max;

            for (npy_intp j = 0; j < n_remain; j++) {
                dst_row[j] = src_row[j * ldb];
            }
        }
    }
}


/*
 * Copy one triangle of a strided m-by-n `src` to C-ordered `dst`.
 * Note that by specifying m and/or n smaller than the input array `src`
 * it is possible to only copy a subset of the triangle.
 *
 * Only elements in the `uplo` triangle are copied;
 * `dst` is assumed zero-initialized for the other triangle.
 *
 * The function does not use the symmetry of `src` — it reads exactly the
 * triangle specified by `uplo`. The caller is responsible for ensuring
 * that the correct triangle is populated in `src`.
 *
 * `s0` and `s1` are the byte strides between rows and between columns of `src`.
 *
 * Examples (matrix dimension m x n, element size sz):
 *   C-contiguous src (s0=n*sz, s1=sz): src[i*n + j] -> dst[i*n + j]
 *      both sequential in the inner loop - effectively a partial memcpy.
 *   F-contiguous src (s0=sz, s1=m*sz): src[i + j*m] -> dst[i*n + j],
 *      column-sequential reads, row-sequential writes.
 */
template<typename T>
void copy_triangle_to_C(T *dst, const T *src, const npy_intp m, const npy_intp n, const npy_intp s0, const npy_intp s1, const char uplo) {
    const char *base = reinterpret_cast<const char *>(src);
    auto at = [&](npy_intp i, npy_intp j) { return *reinterpret_cast<const T *>(base + i * s0 + j * s1); };
    if (uplo == 'L') {
        for (npy_intp i = 0; i < m; i++) {
            npy_intp stop = std::min(i + 1, n);
            for (npy_intp j = 0; j < stop; j++) {
                dst[i * n + j] = at(i, j);
            }
        }
    } else {
        for (npy_intp i = 0; i < m; i++) {
            for (npy_intp j = i; j < n; j++) {
                dst[i * n + j] = at(i, j);
            }
        }
    }
}


/*
 * 1-norm of a matrix
 */

template<typename T>
real_of_t<T>
norm1_(T* A, const npy_intp n)
{
    using real_type = real_of_t<T>;

    real_type norm = 0.0;
    for (CBLAS_INT i = 0; i < n; i++) {
        real_type tmp = 0.0;
        for (CBLAS_INT j = 0; j < n; j++) {
            tmp += std::abs(A[i * n + j]);
        }

        if (tmp > norm) { norm = tmp; }
    }

    return norm;
}


template<typename T>
real_of_t<T>
norm1_sym_herm_lower(T* A, T* work, const npy_intp n)
{
    using real_type = real_of_t<T>;

    Py_ssize_t i, j;
    real_type temp = 0.0;
    real_type *rwork = (real_type *)work;

    for (i = 0; i < n; i++) { rwork[i] = 0.0; }

    for (i = 0; i < n; i++) {
        // F order: A[i*n + j] is the (j, i) entry, so j > i is the lower triangle
        rwork[i] += std::abs(A[i*n + i]);
        for (j = i+1; j < n; j++) {
            temp = std::abs(A[i*n + j]);
            rwork[j] += temp;
            rwork[i] += temp;
        }
    }
    temp = 0.0;
    for (i = 0; i < n; i++) { if (rwork[i] > temp) { temp = rwork[i]; } }
    return temp;
}


template<typename T>
real_of_t<T>
norm1_sym_herm_upper(T* A, T* work, const npy_intp n)
{
    using real_type = real_of_t<T>;

    Py_ssize_t i, j;
    real_type temp = 0.0;
    real_type *rwork = (real_type *)work;

    for (i = 0; i < n; i++) { rwork[i] = 0.0; }

    for (i=0; i < n; i++) {
        // F order: A[i*n + j] is the (j, i) entry, so j < i is the upper triangle
        rwork[i] += std::abs(A[i*n + i]);
        for (j=0; j < i; j++) {
            temp = std::abs(A[i*n + j]);
            rwork[j] += temp;
            rwork[i] += temp;
        }
    }

    temp = 0.0;
    for (i = 0; i < n; i++) { if (rwork[i] > temp) { temp = rwork[i]; } }
    return temp;
}


template<typename T>
real_of_t<T>
norm1_sym_herm(const char uplo, T *A, T *work, const npy_intp n) {
    // A is F-ordered; uplo is 'U' or 'L' by construction
    return (uplo == 'U') ? norm1_sym_herm_upper(A, work, n) : norm1_sym_herm_lower(A, work, n);
}


template<typename T>
real_of_t<T>
norm1_tridiag(T* dl, T *d, T *du, T *work, const npy_intp n) {
    using real_type = real_of_t<T>;

    real_type *rwork = (real_type *)work;

    npy_intp i;
    for (i=0; i<n; i++) {
        rwork[i] = std::abs(d[i]);
    }
    for (i=0; i<n-1; i++) {
        rwork[i] += std::abs(dl[i]);
    }
    for (i=1; i<n; i++) {
        rwork[i] += std::abs(du[i-1]);
    }

    real_type temp = 0.0;
    for (i = 0; i < n; i++) { if (rwork[i] > temp) { temp = rwork[i]; } }
    return temp;
}

/*
 * Compute the 1 norm of a matrix `A`, but assume it is already in its banded
 * form `ab` as constructed by `to_banded`. It is assumed that the size of `ab`
 * is always such that its number of rows is `2 * kl + ku + 1`.
 */
template <typename T>
real_of_t<T>
norm1_banded(T* ab, const npy_intp kl, const npy_intp ku, T* work, const npy_intp n) {
    using real_type = real_of_t<T>;

    real_type *rwork = (real_type *)work;

    npy_intp i, j;
    npy_intp ldab = 2 * kl + ku + 1;

    for (i = 0; i < n; i++) {
        rwork[i] = std::abs(ab[i * ldab + kl + ku]);
    }

    for (i = 0; i < kl; i++) { // run over lower bands
        for (j = 0; j < n - i - 1; j++) {
            rwork[j] += std::abs(ab[j * ldab + kl + ku + i + 1]);
        }
    }


    for (i = 0; i < ku; i++) { // run over upper bands
        for (j = i + 1; j < n; j++) {
            rwork[j] += std::abs(ab[j * ldab + kl + ku - i - 1]);
        }
    }

    real_type temp = 0.0;
    for (i = 0; i < n; i++) {if (rwork[i] > temp) {temp = rwork[i];} }
    return temp;
}


/***************************
 ***  Structure detection
 ***************************/

/**
 * @brief Lower and upper bandwidth of a strided m-by-n matrix of any numeric type.
 *
 * @param data   First element of the matrix.
 * @param m      Number of rows.
 * @param n      Number of columns.
 * @param s0     Byte stride between consecutive rows; may be negative.
 * @param s1     Byte stride between consecutive columns; may be negative.
 * @param lower  Receives the largest r - c over the nonzero entries (r, c), or 0.
 * @param upper  Receives the largest c - r over the nonzero entries (r, c), or 0.
 */
template<typename T>
void
bandwidth_strided(const T *data, const int64_t m, const int64_t n, const int64_t s0, const int64_t s1, int64_t *lower, int64_t *upper) noexcept
{
    const char *base = reinterpret_cast<const char *>(data);
    auto at = [&](int64_t r, int64_t c) { return *reinterpret_cast<const T *>(base + r * s0 + c * s1); };
    const T zero = T(0);
    int64_t lb = 0, ub = 0;

    for (int64_t r = m - 1; r > 0; r--) {
        int64_t ncols = r - lb;
        if (ncols > n) { ncols = n; }
        for (int64_t c = 0; c < ncols; c++) {
            if (at(r, c) != zero) { lb = r - c; break; }
        }
        if (r <= lb) { break; }
    }

    for (int64_t r = 0; r < m; r++) {
        for (int64_t c = n - 1; c > r + ub; c--) {
            if (at(r, c) != zero) { ub = c - r; break; }
        }
        if (r + ub + 1 > n) { break; }
    }

    *lower = lb;
    *upper = ub;
}


/**
 * @brief Lower and upper bandwidth of one m-by-n matrix slice.
 *
 * float32, float64, complex64 and complex128 slices that are contiguous in C or F order use the
 * bandwidth_{s,d,c,z} kernels of _linalg_bandwidth.h; every other slice uses bandwidth_strided.
 *
 * @param data   First element of the slice.
 * @param m      Number of rows.
 * @param n      Number of columns.
 * @param s0     Byte stride between consecutive rows; may be negative.
 * @param s1     Byte stride between consecutive columns; may be negative.
 * @param lower  Receives the largest r - c over the nonzero entries (r, c), or 0.
 * @param upper  Receives the largest c - r over the nonzero entries (r, c), or 0.
 */
template<typename T>
void
bandwidth_slice(const T *data, const int64_t m, const int64_t n, const int64_t s0, const int64_t s1, int64_t *lower, int64_t *upper) noexcept
{
    if constexpr (std::is_same_v<T, f32> || std::is_same_v<T, f64> ||
                  std::is_same_v<T, c64> || std::is_same_v<T, c128>) {
        constexpr int64_t size = sizeof(T);
        const bool c_order = (s1 == size) && (s0 == n * size);
        const bool f_order = (s0 == size) && (s1 == m * size);
        if (c_order || f_order) {
            // an F-ordered m-by-n slice is the C-ordered n-by-m transpose: swap the outputs
            const int64_t rows = c_order ? m : n, cols = c_order ? n : m;
            int64_t *lo = c_order ? lower : upper, *up = c_order ? upper : lower;
            if constexpr (std::is_same_v<T, f32>)      { bandwidth_s(data, rows, cols, lo, up); }
            else if constexpr (std::is_same_v<T, f64>) { bandwidth_d(data, rows, cols, lo, up); }
            else if constexpr (std::is_same_v<T, c64>) { bandwidth_c(data, rows, cols, lo, up); }
            else                                       { bandwidth_z(data, rows, cols, lo, up); }
            return;
        }
    }
    bandwidth_strided(data, m, n, s0, s1, lower, upper);
}


template<typename T>
void
detect_bandwidths(char *data, const npy_intp ndim, const npy_intp outer_size, npy_intp *shape, npy_intp *strides, int64_t *kl, int64_t *ku, int64_t *ldab_max) {
    for (npy_intp idx = 0; idx < outer_size; idx++) {
        T* slice_ptr = compute_slice_ptr<T>(idx, data, ndim, shape, strides);

        bandwidth_slice(slice_ptr, shape[ndim-2], shape[ndim-1], strides[ndim-2], strides[ndim-1], &kl[idx], &ku[idx]);
        if (2 * kl[idx] + ku[idx] + 1 > *ldab_max) {
            *ldab_max = 2 * kl[idx] + ku[idx] + 1;
        }
    }
}


template<typename T>
std::tuple<bool, bool>
is_sym_or_herm(const T *data, const npy_intp n) {
    // Return a pair of (is_symmetric, is_hermitian)
    bool all_sym = true, all_herm = true;

    for (npy_intp i=0; i < n; i++) {
        for (npy_intp j=0; j < n; j++) {
            T elem1 = data[i*n + j];
            T elem2 = data[i + j*n];
            all_sym = all_sym && (elem1 == elem2);
            all_herm = all_herm && (elem1 == std::conj(elem2));
            if(!(all_sym || all_herm)) {
                // short-circuit : it's neither symmetric not hermitian
                return std::make_tuple(false, false);
            }
        }
    }
    return std::make_tuple(all_sym, all_herm);
}


/*
 * Common matrices
 */

// fill np.triu(a) from np.tril(a) or np.tril(a) from np.triu(a)
template<typename T>
inline void
fill_other_triangle(const char uplo, T *data, const npy_intp n) {
    if (uplo == 'U') {
        for (npy_intp i=0; i<n; i++) {
            for (npy_intp j=i+1; j<n; j++){
                if constexpr(is_complex_v<T>) {
                    data[j + i*n] = std::conj(data[i + j*n]);
                } else {
                    data[j + i*n] = data[i + j*n];
                }
            }
        }
    } else {
        for (npy_intp i=0; i<n; i++) {
            for (npy_intp j=0; j<i+1; j++){
                if constexpr(is_complex_v<T>) {
                    data[j + i*n] = std::conj(data[i + j*n]);
                } else {
                    data[j + i*n] = data[i + j*n];
                }
            }
        }
    }
}

// XXX deduplicate (conj or noconj)
template<typename T>
inline void
fill_other_triangle_noconj(const char uplo, T *data, const npy_intp n) {
    if (uplo == 'U') {
        for (npy_intp i=0; i<n; i++) {
            for (npy_intp j=i+1; j<n; j++){
                data[j + i*n] = data[i + j*n];
            }
        }
    } else {
        for (npy_intp i=0; i<n; i++) {
            for (npy_intp j=0; j<i+1; j++){
                data[j + i*n] = data[i + j*n];
            }
        }
    }
}


/*
 * Helper for converting an NxN matrix to tridiagonal form:
 * extract the diagonals of `data` (a full NxN matrix) into du, d, dl
 *
 * the upper and lower subdiagonals, `dl` and `du`, are have length N-1
 * the main diagonal, `d`, has length N
 *
 */
template<typename T>
inline void
to_tridiag(const T *data, const npy_intp N, T *du, T *d, T *dl) {
    for (npy_intp i=0; i<N; i++) {
        d[i] = data[i + i*N];
    }
    for (npy_intp i=0; i<N-1; i++) {
        dl[i] = data[i*N + i + 1];
    }
    for (npy_intp i=0; i<N-1; i++) {
        du[i] = data[(i+1)*N + i];
    }
}


/*
 * Helper function for reshuffling a banded slice into the appropriate
 * structure for ?gbcon and ?gbtrf. `s0` and `s1` are the byte strides between
 * rows and between columns of `data`. The result is stored in `ab` in Fortran order.
 *
 * It is assumed that `ab` provides at least `ldab` x `n` memory elements,
 * where ldab >= 2 * `kl` + `ku` + 1
 *
 * Reference: https://www.netlib.org/lapack/explore-html/df/dd6/group__gbtrf_ga682f53142f0398f83f5461c277d23ba2.html#ga682f53142f0398f83f5461c277d23ba2
 */
template<typename T>
inline void
to_banded(const T *data, const npy_intp n, const npy_intp kl, const npy_intp ku, const npy_intp ldab, T *ab, const npy_intp s0, const npy_intp s1) {
    const char *base = reinterpret_cast<const char *>(data);
    auto at = [&](npy_intp r, npy_intp c) { return *reinterpret_cast<const T *>(base + r * s0 + c * s1); };
    npy_intp i, j;

    // main diagonal
    for (i = 0; i < n; i++) {
        ab[(i + 1) * ldab - kl - 1] = at(i, i);
    }

    // lower bands
    for (i = 0; i < kl; i++) {
        for (j = 0; j < n - i - 1; j++) {
            ab[(j + 1) * ldab - kl + i] = at(j + i + 1, j);
        }
    }

    // upper bands
    for (i = 0; i < ku; i++) {
        for (j = i + 1; j < n; j++) {
            ab[(j + 1) * ldab - kl - i - 2] = at(j - i - 1, j);
        }
    }
}


template<typename T>
inline void
zero_other_triangle(const char uplo, T *data, const npy_intp m, npy_intp n = -1, npy_intp lda = -1) {
    if (n == -1) { n = m; }
    if (lda == -1) { lda = m; }

    if (uplo == 'U') {
        for (npy_intp i=0; i<n; i++) {
            for (npy_intp j=i+1; j<m; j++){
                data[j + i*lda] = 0.0;
            }
        }
    } else {
        for (npy_intp i=0; i<n; i++) {
            npy_intp stop = std::min(i, m);
            for (npy_intp j=0; j < stop; j++){
                data[j + i*lda] = 0.0;
            }
        }
    }
}

} // namespace sp_linalg

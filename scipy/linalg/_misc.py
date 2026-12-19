import numpy as np
from numpy.linalg import LinAlgError
from .blas import get_blas_funcs
from .lapack import (
    get_lapack_funcs, _ensure_aligned_and_native, _normalize_lapack_dtype, HAS_ILP64
)
from ._batched_linalg import _bandwidth, _vector_norm, _matrix_norm
from scipy._lib._array_api import (
    enter_numpy_sandwich, exit_numpy_sandwich, xp_capabilities,
)
from scipy._lib._util import _asarray_validated, _deprecate_dtypes

__all__ = [
    'LinAlgError', 'LinAlgWarning', 'bandwidth', 'norm', 'matrix_norm', 'vector_norm'
]


class LinAlgWarning(RuntimeWarning):
    """
    The warning emitted when a linear algebra related operation is close
    to fail conditions of the algorithm or loss of accuracy is expected.
    """
    pass


@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def norm(a, ord=None, axis=None, keepdims=False, check_finite=True):
    """
    Matrix or vector norm.

    This function is able to return one of eight different matrix norms,
    or one of an infinite number of vector norms (described below), depending
    on the value of the ``ord`` parameter. For tensors with rank different from
    1 or 2, only `ord=None` is supported.

    Parameters
    ----------
    a : array_like
        Input array. If `axis` is None, `a` must be 1-D or 2-D, unless `ord`
        is None. If both `axis` and `ord` are None, the 2-norm of
        ``a.ravel`` will be returned.
    ord : {int, inf, -inf, 'fro', 'nuc', None}, optional
        Order of the norm (see table under ``Notes``). inf means NumPy's
        `inf` object.
    axis : {int, 2-tuple of ints, None}, optional
        If `axis` is an integer, it specifies the axis of `a` along which to
        compute the vector norms. If `axis` is a 2-tuple, it specifies the
        axes that hold 2-D matrices, and the matrix norms of these matrices
        are computed. If `axis` is None then either a vector norm (when `a`
        is 1-D) or a matrix norm (when `a` is 2-D) is returned.
    keepdims : bool, optional
        If this is set to True, the axes which are normed over are left in the
        result as dimensions with size one. With this option the result will
        broadcast correctly against the original `a`.
    check_finite : bool, optional
        Whether to check that the input matrix contains only finite numbers.
        Disabling may give a performance gain, but may result in problems
        (crashes, non-termination) if the inputs do contain infinities or NaNs.

    Returns
    -------
    n : float or ndarray
        Norm of the matrix or vector(s).

    Notes
    -----
    For values of ``ord <= 0``, the result is, strictly speaking, not a
    mathematical 'norm', but it may still be useful for various numerical
    purposes.

    The following norms can be calculated:

    =====  ============================  ==========================
    ord    norm for matrices             norm for vectors
    =====  ============================  ==========================
    None   Frobenius norm                2-norm
    'fro'  Frobenius norm                --
    'nuc'  nuclear norm                  --
    inf    max(sum(abs(a), axis=1))      max(abs(a))
    -inf   min(sum(abs(a), axis=1))      min(abs(a))
    0      --                            sum(a != 0)
    1      max(sum(abs(a), axis=0))      as below
    -1     min(sum(abs(a), axis=0))      as below
    2      2-norm (largest sing. value)  as below
    -2     smallest singular value       as below
    other  --                            sum(abs(a)**ord)**(1./ord)
    =====  ============================  ==========================

    The Frobenius norm is given by [1]_:

        :math:`||A||_F = [\\sum_{i,j} abs(a_{i,j})^2]^{1/2}`

    The nuclear norm is the sum of the singular values.

    Both the Frobenius and nuclear norm orders are only defined for
    matrices.

    References
    ----------
    .. [1] G. H. Golub and C. F. Van Loan, *Matrix Computations*,
           Baltimore, MD, Johns Hopkins University Press, 1985, pg. 15

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.linalg import norm
    >>> a = np.arange(9) - 4.0
    >>> a
    array([-4., -3., -2., -1.,  0.,  1.,  2.,  3.,  4.])
    >>> b = a.reshape((3, 3))
    >>> b
    array([[-4., -3., -2.],
           [-1.,  0.,  1.],
           [ 2.,  3.,  4.]])

    >>> norm(a)
    7.745966692414834
    >>> norm(b)
    7.745966692414834
    >>> norm(b, 'fro')
    7.745966692414834
    >>> norm(a, np.inf)
    4.0
    >>> norm(b, np.inf)
    9.0
    >>> norm(a, -np.inf)
    0.0
    >>> norm(b, -np.inf)
    2.0

    >>> norm(a, 1)
    20.0
    >>> norm(b, 1)
    7.0
    >>> norm(a, -1)
    -4.6566128774142013e-010
    >>> norm(b, -1)
    6.0
    >>> norm(a, 2)
    7.745966692414834
    >>> norm(b, 2)
    7.3484692283495345

    >>> norm(a, -2)
    0.0
    >>> norm(b, -2)
    1.8570331885190563e-016
    >>> norm(a, 3)
    5.8480354764257312
    >>> norm(a, -3)
    0.0

    """
    (a,), xp, device = enter_numpy_sandwich(a)

    # Differs from numpy only in non-finite handling and the use of blas.
    if check_finite:
        a = np.asarray_chkfinite(a)
    else:
        a = np.asarray(a)
    _deprecate_dtypes('norm', a)

    if a.size and a.dtype.char in 'fdFD' and axis is None and not keepdims:

        if ord in (None, 2) and (a.ndim == 1):
            # use blas for fast and stable euclidean norm
            nrm2 = get_blas_funcs('nrm2', dtype=a.dtype, ilp64='preferred')
            return exit_numpy_sandwich(nrm2(a), xp, device)
        if a.ndim == 2:
            # Use lapack for a couple fast matrix norms.
            # For some reason the *lange frobenius norm is slow.
            lange_args = None
            # Make sure this works if the user uses the axis keywords
            # to apply the norm to the transpose.
            if ord == 1:
                if a.flags.fnc:
                    lange_args = '1', a
                elif a.T.flags.fnc:
                    lange_args = 'i', a.T
            elif ord == np.inf:
                if a.flags.fnc:
                    lange_args = 'i', a
                elif a.T.flags.fnc:
                    lange_args = '1', a.T
            if lange_args:
                lange = get_lapack_funcs('lange', dtype=a.dtype, ilp64='preferred')
                return exit_numpy_sandwich(lange(*lange_args), xp, device)
    # fall back to numpy in every other case
    return exit_numpy_sandwich(
        np.linalg.norm(a, ord=ord, axis=axis, keepdims=keepdims), xp, device
    )


@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def vector_norm(a, axis=None, keepdims=False, ord=2, check_finite=True):
    """
    Specialized implementation of vector norm.

    Parameters
    ----------
    a : array_like
        The input array, should be at least 1D. The axes over which the norm
        is computed is determined by the `axis` argument.

    axis : {int, tuple of ints, None}, optional
        The axes of the input array to treat as one single vector. `None`
        implies the entire array is treated as a single vector.

    keepdims : bool, optional
        If this is set to True, the axes over which the norms are computed over
        are left in the result as dimensions with size one. With this option
        the result will broadcast correctly against the original `a`.

    ord : {inf, -inf, int, float}, optional
        Which order of the norm to compute, see also the table under ``Notes``.

    check_finite : bool, optional
        Whether to check that the input matrix contains only finite numbers.
        Disabling may give a performance gain, but may result in problems
        (crashes, non-termination) if the inputs do contain infinities or NaNs.

    Returns
    -------
    n : float or ndarray
        Vector norm of the input array, dimensions of the output are determined
        by the option keepdims.

    Raises
    ------
    ValueError
        When the input array is less than 1D, or when the axis argument is
        invalid.

    See also
    --------
    norm : general norm computation
    matrix_norm : specialized matrix norm computation

    Notes
    -----
    For values of ``ord <= 0``, the result is, strictly speaking, not a
    mathematical 'norm', but it may still be useful for various numerical
    purposes.

    =====  ==========================
    ord    norm for vectors
    =====  ==========================
    None   2-norm
    inf    max(abs(a))
    -inf   min(abs(a))
    0      sum(a != 0)
    other  sum(abs(a)**ord)**(1./ord)
    =====  ============================
    """
    (a,), xp, device = enter_numpy_sandwich(a)

    a1 = _asarray_validated(a, check_finite=check_finite)
    _deprecate_dtypes("vector_norm", a1)
    a1, _ = _normalize_lapack_dtype(a1, False)
    a1, _ = _ensure_aligned_and_native(a1, False)

    if a1.ndim < 1:
        raise ValueError(f"Expected at least a 1D array, got a.ndim={a1.ndim}")

    if axis is None:
        res_shape = () if not keepdims else tuple([1 for _ in range(a1.ndim)])
    else:
        axis = np.array(axis).reshape((-1,))
        if np.any((axis >= a1.ndim) | (axis < -a1.ndim)):
            raise ValueError(
                "Axis argument should contain valid indices into the shape, got a.shape"
                f"={a1.shape} and axis={axis.tolist()}"
            )

        res_shape = np.array(a1.shape)
        if keepdims:
            res_shape[axis] = 1
        else:
            mask = np.ones((a1.ndim,), dtype=bool)
            mask[axis] = False
            res_shape = res_shape[mask]

    if a1.size == 0:
        res_dtype = np.finfo(a1.dtype).dtype if ord != 0 else (
            np.dtype("int64") if HAS_ILP64 else np.dtype("int32")
        )
        res = res_dtype.type(0) if len(res_shape) == 0 else (
            np.zeros(res_shape, dtype=res_dtype)
        )
        return exit_numpy_sandwich(res, xp, device)

    # Low level routine expects the data along the trailing (single) axis
    if axis is None:
        a1 = a1.reshape((-1,))
    else:
        axis = axis % a1.ndim
        core_dims = tuple(i for i in range(a1.ndim) if i not in axis)
        core_shape = tuple(a1.shape[i] for i in core_dims)
        a1 = a1.transpose(core_dims + tuple(axis)).reshape(core_shape + (-1,))

    if ord == 0:
        res = np.sum(a1 != 0, axis=-1).astype(np.int64 if HAS_ILP64 else np.int32)
    else:
        res = _vector_norm(a1, ord)
    return exit_numpy_sandwich(res.reshape(res_shape), xp, device)


@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def matrix_norm(a, keepdims=False, ord="fro", check_finite=True):
    """
    Specialized implementation of matrix norm.

    Parameters
    ----------
    a : array_like
        The input array, should be at least 2D. The two last dimensions are
        assumed to be the matrix dimensions.

    keepdims : bool, optional
        If this is set to True, the axes which are normed over are left in the
        result as dimensions with size one. With this option the result will
        broadcast correctly against the original `a`.

    ord : {inf, -inf, int, float, "fro", "nuc"}, optional
        Which order of the norm to compute, see also the table under ``Notes``.

    check_finite : bool, optional
        Whether to check that the input matrix contains only finite numbers.
        Disabling may give a performance gain, but may result in problems
        (crashes, non-termination) if the inputs do contain infinities or NaNs.

    Returns
    -------
    n : float or ndarray
        Vector norm of the input array, dimensions of the output are determined by
        the option keepdims.

    Raises
    ------
    ValueError
        When the input is not 2D, an unsupported order is passed in, or when an
        internal LAPACK error occurred.

    See also
    --------
    norm : general norm computation
    vector_norm : specialized vector norm computation

    Notes
    -----
    The following norms are supported


    =====  ===============================
    ord    norm for matrices
    =====  ===============================
    None   Frobenius norm
    'fro'  Frobenius norm
    'nuc'  nuclear norm
    inf    max(sum(abs(a), axis=-1))
    -inf   min(sum(abs(a), axis=-1))
    1      max(sum(abs(a), axis=-2))
    -1     min(sum(abs(a), axis=-2))
    2      2-norm (largest singular value)
    -2     smallest singular value
    =====  ===============================

    The Frobenius norm is given by [1]_:

        :math:`||A||_F = [\\sum_{i,j} abs(a_{i,j})^2]^{1/2}`

    The nuclear norm is the sum of the singular values.

    References
    ----------
    .. [1] G. H. Golub and C. F. Van Loan, *Matrix Computations*,
           Baltimore, MD, Johns Hopkins University Press, 1985, pg. 15
    """
    # keep in sync with the C++ side
    ord_mapping = {
        "fro"   : 0,
        "nuc"   : 1,
        1       : 10,
        -1      : 11,
        2       : 20,
        -2      : 21,
        np.inf  : 30,
        -np.inf : 31,
    }
    order = ord_mapping.get(ord, None)

    if order is None:
        raise ValueError(
            f"Unknown matrix norm, supported norms are {ord_mapping.keys()}"
        )

    (a,), xp, device = enter_numpy_sandwich(a)
    a1 = _asarray_validated(a, check_finite=check_finite)
    _deprecate_dtypes("matrix_norm", a1)
    a1, _ = _normalize_lapack_dtype(a1, False)
    a1, _ = _ensure_aligned_and_native(a1, False)
    res_shape = a1.shape[:-2] + (() if not keepdims else (1, 1))

    if a1.ndim < 2:
        raise ValueError(f"Expected at least a 2D array, got a.ndim = {a1.ndim}")

    if a1.size == 0:
        res_dtype = np.finfo(a1.dtype).dtype
        res = res_dtype.type(0) if len(res_shape) == 0 else (
            np.zeros(res_shape, dtype=np.finfo(a1.dtype).dtype)
        )
        return exit_numpy_sandwich(res, xp, device)

    res, err_lst = _matrix_norm(a1, order)
    if err_lst:
        msgs = [
            f"Slice {i} returned LAPACK info {dct["lapack_info"]}"
            for i, dct in enumerate(err_lst)
        ]
        raise ValueError(", ".join(msgs))

    return exit_numpy_sandwich(res.reshape(res_shape), xp, device)


def _datacopied(arr, original):
    """
    Strict check for `arr` not sharing any data with `original`,
    under the assumption that arr = asarray(original)

    """
    if arr is original:
        return False
    if not isinstance(original, np.ndarray) and hasattr(original, '__array__'):
        return False
    return arr.base is None


# "np.isdtype" lookup is 20x-25x slower than the set lookup and for smaller
# arrays creates a large overhead;
# np.isdtype: 0.69-1.25 us, set lookup 0.04-0.05 us for a _bandwidth call
# that takes around 0.2-0.3 us for small n. Hence types are collected here
# for a set lookup.
_BANDWIDTH_SUPPORTED_DTYPES = {
    np.bool_,
    np.int8, np.int16, np.int32, np.int64,
    np.uint8, np.uint16, np.uint32, np.uint64,
    np.float32, np.float64,
    np.complex64, np.complex128,
}


@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def bandwidth(a):
    """Return the lower and upper bandwidth of a numeric array.

    Parameters
    ----------
    a : (..., N, M) array_like
        Input array of at least 2 dimensions.

    Returns
    -------
    lower : int | ndarray
        Lower bandwidth. A scalar ``np.int64`` is assigned per
        2D slice of the input array of last two dimensions. A value of 0
        means the slice is upper triangular; ``N - 1`` means the lower part
        is full. If the input array is 2D then an :class:`int` is returned.
    upper : int | ndarray
        Upper bandwidth. Same shape rules as `lower`. A value of 0
        means the slice is lower triangular; ``M - 1`` means the upper
        part is full. If the input array is 2D then a scalar :class:`int` is returned.

    Raises
    ------
    TypeError
        If the dtype of the array is not supported, in particular, for NumPy
        float16, float128 and complex256 and other NumPy non-numeric types.

    Notes
    -----
    This helper function simply runs over the array looking for the nonzero
    entries whether there exists a banded structure in the array or not. Hence,
    the performance depends on the density of nonzero entries and also
    memory-layout. Fortran- or C- contiguous arrays are handled best and
    otherwise suffers from extra random memory access cost.

    The strategy is to look for only untested band elements in the upper
    and lower triangular parts separately; depending on the memory layout
    we scan row-wise or column-wise. Moreover, say we are scanning rows
    and in the 6th row, 4th entry is nonzero then, on the succeeding rows
    the horizontal search is done only up to that band entries since we know
    that band is occupied. Therefore, a completely dense matrix scan cost is
    in the order of n.

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.linalg import bandwidth
    >>> A = np.array([[3., 0., 0., 0., 0.],
    ...               [0., 4., 0., 0., 0.],
    ...               [0., 0., 5., 1., 0.],
    ...               [8., 0., 0., 6., 2.],
    ...               [0., 9., 0., 0., 7.]])
    >>> bandwidth(A)
    (3, 1)

    """
    (a,), xp, device = enter_numpy_sandwich(a)
    a = np.asarray(a)
    if a.ndim < 2:
        raise ValueError('Input array must be at least 2D.')

    if a.dtype.type not in _BANDWIDTH_SUPPORTED_DTYPES:
        raise TypeError(f'Input array with {a.dtype} dtype is not supported.')

    # Empty array bandwidth is defined to be zero.
    if a.size == 0:
        if a.ndim == 2:
            result = (np.int64(0), np.int64(0))
        else:
            batch_shape = a.shape[:-2]
            result = (
                np.zeros(batch_shape, dtype=np.int64),
                np.zeros(batch_shape, dtype=np.int64)
            )
    else:
        a, _ = _ensure_aligned_and_native(a, False)
        result = _bandwidth(a)

    return exit_numpy_sandwich(result, xp, device=device)

import math

import numpy as np
from numpy.lib.stride_tricks import as_strided
from scipy._lib._util import _apply_over_batch, _validate_int
from scipy._lib._array_api import (
    array_namespace, is_lazy_array, is_numpy, xp_capabilities, xp_compat_namespace,
    xp_promote, xp_device, xp_arange
)
import scipy._external.array_api_extra as xpx


__all__ = ['toeplitz', 'circulant', 'hankel',
           'hadamard', 'leslie', 'block_diag', 'companion',
           'helmert', 'hilbert', 'invhilbert', 'pascal', 'invpascal', 'dft',
           'fiedler', 'fiedler_companion', 'convolution_matrix']


# -----------------------------------------------------------------------------
#  matrix construction functions
# -----------------------------------------------------------------------------


def _concat(a, b, xp):
    if a.shape[:-1] != b.shape[:-1]:
        batch_shape = np.broadcast_shapes(a.shape[:-1], b.shape[:-1])
        a = xp.broadcast_to(a, batch_shape + a.shape[-1:])
        b = xp.broadcast_to(b, batch_shape + b.shape[-1:])
    return xp.concat((a, b), axis=-1)


def _windows(vals, start, step, m, n, xp):
    # Return A with A[..., i, j] = vals[..., start + i*step + j].
    shape = vals.shape[:-1] + (m, n)
    if is_numpy(xp):
        # A strided view avoids allocating an (m, n) index array.
        s = vals.strides[-1]
        return as_strided(vals[..., start:], shape=shape,
                          strides=vals.strides[:-1] + (step*s, s)).copy()
    device = xp_device(vals)
    i = start + step*xp.arange(m, device=device)
    idx = i[:, xp.newaxis] + xp.arange(n, device=device)
    A = xp.take(vals, xp.reshape(idx, (-1,)), axis=-1)
    return xp.reshape(A, shape)


@xp_capabilities()
def toeplitz(c, r=None):
    r"""
    Construct a Toeplitz matrix.

    The Toeplitz matrix has constant diagonals, with c as its first column
    and r as its first row. If r is not given, ``r == conjugate(c)`` is
    assumed.

    The documentation is written assuming array arguments are of specified
    "core" shapes. However, array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.

    Parameters
    ----------
    c : array_like
        First column of the matrix.
    r : array_like, optional
        First row of the matrix. If None, ``r = conjugate(c)`` is assumed;
        in this case, if c[0] is real, the result is a Hermitian matrix.
        r[0] is ignored; the first row of the returned matrix is
        ``[c[0], r[1:]]``.

    Returns
    -------
    A : (len(c), len(r)) ndarray
        The Toeplitz matrix. Dtype is the same as ``(c[0] + r[0]).dtype``.

    See Also
    --------
    circulant : circulant matrix
    hankel : Hankel matrix
    solve_toeplitz : Solve a Toeplitz system.

    Notes
    -----
    The behavior when `c` or `r` is a scalar, or when `c` is complex and
    `r` is None, was changed in version 0.8.0. The behavior in previous
    versions was undocumented and is no longer supported.

    Examples
    --------
    >>> from scipy.linalg import toeplitz
    >>> toeplitz([1,2,3], [1,4,5,6])
    array([[1, 4, 5, 6],
           [2, 1, 4, 5],
           [3, 2, 1, 4]])
    >>> toeplitz([1.0, 2+3j, 4-1j])
    array([[ 1.+0.j,  2.-3.j,  4.+1.j],
           [ 2.+3.j,  1.+0.j,  2.-3.j],
           [ 4.-1.j,  2.+3.j,  1.+0.j]])

    """
    xp = array_namespace(c, r)
    c, r = xp_promote(c, r, xp=xp)
    c = xpx.atleast_nd(c, ndim=1, xp=xp)
    if r is None:
        r = xp.conj(c) if xp.isdtype(c.dtype, 'complex floating') else c
    else:
        r = xpx.atleast_nd(r, ndim=1, xp=xp)
    m, n = c.shape[-1], r.shape[-1]
    # Form an array containing a reversed c followed by r[1:] (r may be
    # empty) that could be strided to give us toeplitz matrix.
    vals = _concat(xp.flip(c, axis=-1), r[..., min(1, n):], xp)
    return _windows(vals, m - 1, -1, m, n, xp)


@xp_capabilities()
def circulant(c):
    """
    Construct a circulant matrix.

    Array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.

    Parameters
    ----------
    c : (..., N,)  array_like
        The first column(s) of the matrix. Multidimensional arrays are treated as a
        batch: each slice along the last axis is the first column of an output matrix.

    Returns
    -------
    A : (..., N, N) ndarray
        A circulant matrix whose first column is given by `c`.  For batch input, each
        slice of shape ``(N, N)`` along the last two dimensions of the output
        corresponds with a slice of shape ``(N,)`` along the last dimension of the
        input.


    See Also
    --------
    toeplitz : Toeplitz matrix
    hankel : Hankel matrix
    solve_circulant : Solve a circulant system.

    Notes
    -----
    .. versionadded:: 0.8.0

    Examples
    --------
    >>> from scipy.linalg import circulant
    >>> circulant([1, 2, 3])
    array([[1, 3, 2],
           [2, 1, 3],
           [3, 2, 1]])

    >>> circulant([[1, 2, 3], [4, 5, 6]])
    array([[[1, 3, 2],
            [2, 1, 3],
            [3, 2, 1]],
           [[4, 6, 5],
            [5, 4, 6],
            [6, 5, 4]]])
    """
    xp = array_namespace(c)
    c = xpx.atleast_nd(xp.asarray(c), ndim=1, xp=xp)
    n = c.shape[-1]
    c = xp.flip(c, axis=-1)
    vals = xp.concat((c, c[..., :max(0, n - 1)]), axis=-1)
    return _windows(vals, n - 1, -1, n, n, xp)


@xp_capabilities()
def hankel(c, r=None):
    r"""
    Construct a Hankel matrix.

    The Hankel matrix has constant anti-diagonals, with `c` as its
    first column and `r` as its last row. If the first element of `r`
    differs from the last element of `c`, the first element of `r` is
    replaced by the last element of `c` to ensure that anti-diagonals
    remain constant. If `r` is not given, then `r = zeros_like(c)` is
    assumed.

    The documentation is written assuming array arguments are of specified
    "core" shapes. However, array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.

    Parameters
    ----------
    c : array_like
        First column of the matrix.
    r : array_like, optional
        Last row of the matrix. If None, ``r = zeros_like(c)`` is assumed.
        r[0] is ignored; the last row of the returned matrix is
        ``[c[-1], r[1:]]``.

    Returns
    -------
    A : (len(c), len(r)) ndarray
        The Hankel matrix. Dtype is the same as ``(c[0] + r[0]).dtype``.

    See Also
    --------
    toeplitz : Toeplitz matrix
    circulant : circulant matrix

    Examples
    --------
    >>> from scipy.linalg import hankel
    >>> hankel([1, 17, 99])
    array([[ 1, 17, 99],
           [17, 99,  0],
           [99,  0,  0]])
    >>> hankel([1,2,3,4], [4,7,7,8,9])
    array([[1, 2, 3, 4, 7],
           [2, 3, 4, 7, 7],
           [3, 4, 7, 7, 8],
           [4, 7, 7, 8, 9]])

    """
    xp = array_namespace(c, r)
    c, r = xp_promote(c, r, xp=xp)
    if r is None:
        r = xp.zeros_like(c)

    m, n = c.shape[-1], r.shape[-1]
    # Form an array of values to be used in the matrix, containing `c`
    # followed by r[1:] (r may be empty).
    vals = _concat(c, r[..., min(1, n):], xp)
    return _windows(vals, 0, 1, m, n, xp)


@xp_capabilities()
def hadamard(n, dtype=int, *, xp=None, device=None):
    """
    Construct a Hadamard matrix.

    Constructs an n-by-n Hadamard matrix, using Sylvester's
    construction. `n` must be a power of 2.

    Parameters
    ----------
    n : int
        The order of the matrix. `n` must be a power of 2.
    dtype : dtype, optional
        The data type of the array to be constructed.
    xp : array_namespace, optional
        Optional array namespace.
        Should be compatible with the array API standard, or supported by
        array-api-compat. Default: ``numpy``
    device : any
        optional device specification for output. Should match one of the
        supported device specification in ``xp``.

    Returns
    -------
    H : (n, n) ndarray
        The Hadamard matrix.

    Notes
    -----
    .. versionadded:: 0.8.0

    Examples
    --------
    >>> from scipy.linalg import hadamard
    >>> hadamard(2, dtype=complex)
    array([[ 1.+0.j,  1.+0.j],
           [ 1.+0.j, -1.-0.j]])
    >>> hadamard(4)
    array([[ 1,  1,  1,  1],
           [ 1, -1,  1, -1],
           [ 1,  1, -1, -1],
           [ 1, -1, -1,  1]])

    """

    # This function is a slightly modified version of the
    # function contributed by Ivo in ticket #675.
    xp = xp_compat_namespace(xp)
    if dtype is int:
        dtype = xpx.default_dtype(xp, "integral")

    n = _validate_int(n, 'n', minimum=1)
    lg2 = int(math.log(n, 2))
    if 2 ** lg2 != n:
        raise ValueError("n must be a positive integer, and n must be a power of 2")

    H = xp.asarray([[1]], dtype=dtype, device=device)

    # Sylvester's construction
    for _ in range(0, lg2):
        top = xp.concat((H, H), axis=1)
        bottom = xp.concat((H, -H), axis=1)
        H = xp.concat((top, bottom), axis=0)

    return H


@xp_capabilities()
@_apply_over_batch(("f", 1), ("s", 1), signature="(i),(j)->(i,i)", zero_size_fill=None)
def leslie(f, s):
    """
    Create a Leslie matrix.

    Given the length ``n`` array of fecundity coefficients `f` and the length
    ``n - 1`` array of survival coefficients `s`, return the associated Leslie
    matrix.

    Parameters
    ----------
    f : (N,) array_like
        The "fecundity" coefficients.
    s : (N-1,) array_like
        The "survival" coefficients. The length of `s` must be one less
        than the length of `f`, and it must be at least 1.

    Returns
    -------
    L : (N, N) ndarray
        The array is zero except for the first row,
        which is `f`, and the first sub-diagonal, which is `s`.
        The data-type of the array will be the data-type of
        ``f[0]+s[0]``.

    Notes
    -----
    The Leslie matrix is used to model discrete-time, age-structured
    population growth [1]_ [2]_. In a population with ``n`` age classes, two sets
    of parameters define a Leslie matrix: the ``n`` "fecundity coefficients",
    which give the number of offspring per-capita produced by each age
    class, and the ``n - 1`` "survival coefficients", which give the
    per-capita survival rate of each age class.

    References
    ----------
    .. [1] P. H. Leslie, On the use of matrices in certain population
           mathematics, Biometrika, Vol. 33, No. 3, 183--212 (Nov. 1945)
    .. [2] P. H. Leslie, Some further notes on the use of matrices in
           population mathematics, Biometrika, Vol. 35, No. 3/4, 213--245
           (Dec. 1948)

    Examples
    --------
    >>> from scipy.linalg import leslie
    >>> leslie([0.1, 2.0, 1.0, 0.1], [0.2, 0.8, 0.7])
    array([[ 0.1,  2. ,  1. ,  0.1],
           [ 0.2,  0. ,  0. ,  0. ],
           [ 0. ,  0.8,  0. ,  0. ],
           [ 0. ,  0. ,  0.7,  0. ]])

    """
    xp = array_namespace(f, s)
    f, s = xp_promote(f, s, xp=xp)
    f = xpx.atleast_nd(f, ndim=1, xp=xp)
    s = xpx.atleast_nd(s, ndim=1, xp=xp)

    if f.shape[-1] != s.shape[-1] + 1:
        raise ValueError("Incorrect lengths for f and s. The length of s along "
                         "the last axis must be one less than the length of f.")
    if s.shape[-1] == 0:
        raise ValueError("The length of s must be at least 1.")

    n = f.shape[-1]
    a = xp.zeros((n, n), dtype=f.dtype, device=xp_device(f))
    a = xpx.at(a)[0, :].set(f)
    a += xpx.create_diagonal(s, offset=-1, xp=xp)
    return a


@xp_capabilities(allow_dask_compute=2)
def block_diag(*arrs):
    """
    Create a block diagonal array from provided arrays.

    For example, given 2-D inputs `A`, `B` and `C`, the output will have these
    arrays arranged on the diagonal::

        [[A, 0, 0],
         [0, B, 0],
         [0, 0, C]]

    The documentation is written assuming array arguments are of specified
    "core" shapes. However, array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.

    Parameters
    ----------
    *arrs : array_like
        Input arrays ``A, B, C, ...``. A 1-D array or array_like sequence of length
        ``n`` is treated as a 2-D array with shape ``(1, n)``.

    Returns
    -------
    D : ndarray
        Array with `A`, `B`, `C`, ... on the diagonal of the last two
        dimensions. `D` has the same dtype as the result type of the
        inputs.

    Notes
    -----
    If all the input arrays are square, the output is known as a
    block diagonal matrix.

    Empty sequences (i.e., array-likes of zero size) will not be ignored.
    Noteworthy, both ``[]`` and ``[[]]`` are treated as matrices with shape
    ``(1,0)``.

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.linalg import block_diag
    >>> A = [[1, 0],
    ...      [0, 1]]
    >>> B = [[3, 4, 5],
    ...      [6, 7, 8]]
    >>> C = [[7]]
    >>> P = np.zeros((2, 0), dtype='int32')
    >>> block_diag(A, B, C)
    array([[1, 0, 0, 0, 0, 0],
           [0, 1, 0, 0, 0, 0],
           [0, 0, 3, 4, 5, 0],
           [0, 0, 6, 7, 8, 0],
           [0, 0, 0, 0, 0, 7]])
    >>> block_diag(A, P, B, C)
    array([[1, 0, 0, 0, 0, 0],
           [0, 1, 0, 0, 0, 0],
           [0, 0, 0, 0, 0, 0],
           [0, 0, 0, 0, 0, 0],
           [0, 0, 3, 4, 5, 0],
           [0, 0, 6, 7, 8, 0],
           [0, 0, 0, 0, 0, 7]])
    >>> block_diag(1.0, [2, 3], [[4, 5], [6, 7]])
    array([[ 1.,  0.,  0.,  0.,  0.],
           [ 0.,  2.,  3.,  0.,  0.],
           [ 0.,  0.,  0.,  4.,  5.],
           [ 0.,  0.,  0.,  6.,  7.]])

    """
    xp = array_namespace(*arrs)

    if arrs == ():
        arrs = ([],)
    arrs = [xpx.atleast_nd(xp.asarray(a), ndim=2) for a in arrs]

    batch_shapes = [a.shape[:-2] for a in arrs]
    batch_shape = np.broadcast_shapes(*batch_shapes)
    arrs = [xp.broadcast_to(a, batch_shape + a.shape[-2:]) for a in arrs]
    out_dtype = xp.result_type(*arrs)
    block_shapes = [a.shape[-2:] for a in arrs]
    out = xp.zeros(batch_shape + tuple(sum(s) for s in zip(*block_shapes)),
                   dtype=out_dtype, device=xp_device(arrs[0]))

    r, c = 0, 0
    for i, (rr, cc) in enumerate(block_shapes):
        out = xpx.at(out)[..., r:r+rr, c:c+cc].set(arrs[i])
        r += rr
        c += cc
    return out


@xp_capabilities(extra_note="With JAX and Dask, a zero leading coefficient "
                            "gives NaN in the first row instead of raising.")
def companion(a):
    """
    Create a companion matrix.

    Create the companion matrix [1]_ associated with the polynomial whose
    coefficients are given in `a`.

    Array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.

    Parameters
    ----------
    a : (..., N) array_like
        1-D array of polynomial coefficients. The length of `a` must be
        at least two, and ``a[0]`` must not be zero.
        M-dimensional arrays are treated as a batch: each slice along the last
        axis is a 1-D array of polynomial coefficients.

    Returns
    -------
    c : (..., N-1, N-1) ndarray
        For 1-D input, the first row of `c` is ``-a[1:]/a[0]``, and the first
        sub-diagonal is all ones.  The data-type of the array is the same
        as the data-type of ``1.0*a[0]``.
        For batch input, each slice of shape ``(N-1, N-1)`` along the last two
        dimensions of the output corresponds with a slice of shape ``(N,)``
        along the last dimension of the input.

    Raises
    ------
    ValueError
        If any of the following are true: a) ``a.shape[-1] < 2``; b) ``a[..., 0] == 0``.

    Notes
    -----
    .. versionadded:: 0.8.0

    References
    ----------
    .. [1] R. A. Horn & C. R. Johnson, *Matrix Analysis*.  Cambridge, UK:
        Cambridge University Press, 1999, pp. 146-7.

    Examples
    --------
    >>> from scipy.linalg import companion
    >>> companion([1, -10, 31, -30])
    array([[ 10., -31.,  30.],
           [  1.,   0.,   0.],
           [  0.,   1.,   0.]])

    """
    xp = array_namespace(a)
    a = xp_promote(a, force_floating=True, xp=xp)
    a = xpx.atleast_nd(a, ndim=1, xp=xp)
    n = a.shape[-1]

    if n < 2:
        raise ValueError("The length of `a` along the last axis must be at least 2.")

    a0 = a[..., :1]
    invalid = a0 == 0
    if is_lazy_array(invalid):
        # Lazy backends can't raise based on values; return NaN instead.
        a0 = xp.where(invalid, xp.nan, a0)
    elif xp.any(invalid):
        raise ValueError("The first coefficient(s) of `a` (i.e. elements "
                         "of `a[..., 0]`) must not be zero.")

    first_row = -a[..., 1:] / a0
    m = n - 1
    batch_shape = a.shape[:-1]
    shape = batch_shape + (m, m)
    device = xp_device(a)

    if 0 in batch_shape:
        # Avoid setting items of size-0 arrays (dask/dask#11800).
        return xp.empty(shape, dtype=first_row.dtype, device=device)

    c = xp.zeros(batch_shape + (m * m,), dtype=first_row.dtype, device=device)
    c = xpx.at(c)[..., m::m + 1].set(1)
    c = xp.reshape(c, shape)
    return xpx.at(c)[..., 0, :].set(first_row)


@xp_capabilities()
def helmert(n, full=False, *, xp=None, device=None):
    """
    Create a Helmert matrix of order `n`.

    This has applications in statistics, compositional or simplicial analysis,
    and in Aitchison geometry.

    Parameters
    ----------
    n : int
        The size of the array to create.
    full : bool, optional
        If True the (n, n) ndarray will be returned.
        Otherwise the submatrix that does not include the first
        row will be returned.
        Default: False.
    xp : array_namespace, optional
        Optional array namespace.
        Should be compatible with the array API standard, or supported by
        array-api-compat. Default: ``numpy``
    device : any
        optional device specification for output. Should match one of the
        supported device specification in ``xp``.

    Returns
    -------
    M : ndarray
        The Helmert matrix.
        The shape is (n, n) or (n-1, n) depending on the `full` argument.

    Examples
    --------
    >>> from scipy.linalg import helmert
    >>> helmert(5, full=True)
    array([[ 0.4472136 ,  0.4472136 ,  0.4472136 ,  0.4472136 ,  0.4472136 ],
           [ 0.70710678, -0.70710678,  0.        ,  0.        ,  0.        ],
           [ 0.40824829,  0.40824829, -0.81649658,  0.        ,  0.        ],
           [ 0.28867513,  0.28867513,  0.28867513, -0.8660254 ,  0.        ],
           [ 0.2236068 ,  0.2236068 ,  0.2236068 ,  0.2236068 , -0.89442719]])

    """
    xp = xp_compat_namespace(xp)
    n = _validate_int(n, 'n', minimum=1)

    H = xp.tril(xp.ones((n, n), device=device), k=-1)
    i = xp.arange(n, dtype=H.dtype, device=device)
    H = H - xpx.create_diagonal(i, xp=xp)
    d = i * (i + 1)
    H = xpx.at(H)[0, :].set(1)
    d = xpx.at(d)[0].set(n)
    H_full = H / xp.sqrt(d)[:, xp.newaxis]
    if full:
        return H_full
    return H_full[1:, :] if n > 1 else H_full[:0, :]


@xp_capabilities()
def hilbert(n, *, xp=None, device=None):
    """
    Create a Hilbert matrix of order `n`.

    Returns the `n` by `n` array with entries `h[i,j] = 1 / (i + j + 1)`.

    Parameters
    ----------
    n : int
        The size of the array to create. If zero, return an empty (0, 0) array.
    xp : array_namespace, optional
        Optional array namespace.
        Should be compatible with the array API standard, or supported by
        array-api-compat. Default: ``numpy``
    device : any
        optional device specification for output. Should match one of the
        supported device specification in ``xp``.

    Returns
    -------
    h : (n, n) ndarray
        The Hilbert matrix.

    See Also
    --------
    invhilbert : Compute the inverse of a Hilbert matrix.

    Notes
    -----
    .. versionadded:: 0.10.0

    Examples
    --------
    >>> from scipy.linalg import hilbert
    >>> hilbert(3)
    array([[ 1.        ,  0.5       ,  0.33333333],
           [ 0.5       ,  0.33333333,  0.25      ],
           [ 0.33333333,  0.25      ,  0.2       ]])

    """
    xp = xp_compat_namespace(xp)
    n = _validate_int(n, 'n', minimum=0)
    dtype = xpx.default_dtype(xp)
    if n == 0:
        return xp.empty((0, 0), dtype=dtype, device=device)

    values = 1.0 / (1.0 + xp_arange(2 * n - 1, dtype=dtype, device=device, xp=xp))
    return hankel(values[:n], r=values[n - 1:])


@xp_capabilities(
    extra_note="``exact=True`` with ``n > 14`` requires ``object`` dtype, "
               "which is only supported for NumPy."
)
def invhilbert(n, exact=False, *, xp=None, device=None):
    """
    Compute the inverse of the Hilbert matrix of order `n`.

    The entries in the inverse of a Hilbert matrix are integers. When `n`
    is greater than 14, some entries in the inverse exceed the upper limit
    of 64 bit integers. The `exact` argument provides two options for
    dealing with these large integers.

    Parameters
    ----------
    n : int
        The order of the Hilbert matrix. If zero, return an empty (0, 0) array.
    exact : bool, optional
        If False, the data type of the array that is returned is the default
        floating-point dtype (``np.float64`` for NumPy), and the array is an
        approximation of the inverse.
        If True, the array is the exact integer inverse array. To represent
        the exact inverse when n > 14, the returned array is an object array
        of long integers (NumPy only). For n <= 14, the exact inverse is
        returned as an array with data type int64.
    xp : array_namespace, optional
        Optional array namespace. Should be compatible with the array API standard,
        or supported by array-api-compat. Default: ``numpy``.
    device : any, optional
        Device specification for output. Should match one of the supported device
        specifications in ``xp``.

    Returns
    -------
    invh : (n, n) ndarray
        The data type of the array is the default floating-point dtype if `exact`
        is False. If `exact` is True, the data type is either int64 (for n <= 14)
        or object (for n > 14, NumPy only). In the latter case, the objects in the
        array will be long integers.

    See Also
    --------
    hilbert : Create a Hilbert matrix.

    Notes
    -----
    .. versionadded:: 0.10.0

    Examples
    --------
    >>> from scipy.linalg import invhilbert
    >>> invhilbert(4)
    array([[   16.,  -120.,   240.,  -140.],
           [ -120.,  1200., -2700.,  1680.],
           [  240., -2700.,  6480., -4200.],
           [ -140.,  1680., -4200.,  2800.]])
    >>> invhilbert(4, exact=True)
    array([[   16,  -120,   240,  -140],
           [ -120,  1200, -2700,  1680],
           [  240, -2700,  6480, -4200],
           [ -140,  1680, -4200,  2800]], dtype=int64)
    >>> invhilbert(16)[7,7]
    4.2475099528537506e+19
    >>> invhilbert(16, exact=True)[7,7]
    42475099528537378560

    """
    xp = xp_compat_namespace(xp)
    n = _validate_int(n, 'n', minimum=0)
    from scipy.special import comb
    if exact:
        if n > 14:
            if not is_numpy(xp):
                raise ValueError(
                    "`exact=True` with `n > 14` requires object dtype, "
                    "which is only supported for NumPy."
                )
            dtype = object
        else:
            dtype = xp.int64
    else:
        dtype = xpx.default_dtype(xp, "real floating", device=device)

    if n == 0:
        return xp.empty((0, 0), dtype=dtype, device=device)

    if is_numpy(xp):
        invh = np.empty((n, n), dtype=dtype)
        for i in range(n):
            for j in range(0, i + 1):
                s = i + j
                invh[i, j] = ((-1) ** s * (s + 1) *
                              comb(n + i, n - j - 1, exact=exact) *
                              comb(n + j, n - i - 1, exact=exact) *
                              comb(s, i, exact=exact) ** 2)
                if i != j:
                    invh[j, i] = invh[i, j]
        return invh

    rows = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(0, i + 1):
            s = i + j
            val = ((-1) ** s * (s + 1) *
                   comb(n + i, n - j - 1, exact=exact) *
                   comb(n + j, n - i - 1, exact=exact) *
                   comb(s, i, exact=exact) ** 2)
            if not exact:
                val = float(val)
            rows[i][j] = val
            if i != j:
                rows[j][i] = val
    return xp.asarray(rows, dtype=dtype, device=device)


@xp_capabilities(
    extra_note="``exact=True`` with ``n >= 35`` requires ``object`` dtype, "
               "which is only supported for NumPy. For backends without "
               "``uint64`` support (such as PyTorch), ``exact=True`` returns "
               "``int64`` instead of ``uint64``."
)
def pascal(n, kind='symmetric', exact=True, *, xp=None, device=None):
    """
    Returns the n x n Pascal matrix.

    The Pascal matrix is a matrix containing the binomial coefficients as
    its elements.

    Parameters
    ----------
    n : int
        The size of the matrix to create; that is, the result is an n x n
        matrix. If zero, return an empty (0, 0) array.
    kind : str, optional
        Must be one of 'symmetric', 'lower', or 'upper'.
        Default is 'symmetric'.
    exact : bool, optional
        If `exact` is True, the result is either an array of type
        uint64 (or int64 for backends without uint64 support) if n < 35, or
        an object array of Python long integers (NumPy only).
        If `exact` is False, the coefficients in the matrix are computed using
        `scipy.special.comb` with ``exact=False``. The result will be a floating
        point array, and the values in the array will not be the exact
        coefficients, but this version is much faster than ``exact=True``.
    xp : array_namespace, optional
        Optional array namespace. Should be compatible with the array API standard,
        or supported by array-api-compat. Default: ``numpy``.
    device : any, optional
        Device specification for output. Should match one of the supported device
        specifications in ``xp``.

    Returns
    -------
    p : (n, n) ndarray
        The Pascal matrix.

    See Also
    --------
    invpascal

    Notes
    -----
    See https://en.wikipedia.org/wiki/Pascal_matrix for more information
    about Pascal matrices.

    .. versionadded:: 0.11.0

    Examples
    --------
    >>> from scipy.linalg import pascal
    >>> pascal(4)
    array([[ 1,  1,  1,  1],
           [ 1,  2,  3,  4],
           [ 1,  3,  6, 10],
           [ 1,  4, 10, 20]], dtype=uint64)
    >>> pascal(4, kind='lower')
    array([[1, 0, 0, 0],
           [1, 1, 0, 0],
           [1, 2, 1, 0],
           [1, 3, 3, 1]], dtype=uint64)
    >>> pascal(50)[-1, -1]
    25477612258980856902730428600
    >>> from scipy.special import comb
    >>> comb(98, 49, exact=True)
    25477612258980856902730428600

    """
    xp = xp_compat_namespace(xp)
    n = _validate_int(n, 'n', minimum=0)
    from scipy.special import comb
    if kind not in ['symmetric', 'lower', 'upper']:
        raise ValueError("kind must be 'symmetric', 'lower', or 'upper'")

    if exact:
        if n >= 35:
            if not is_numpy(xp):
                raise ValueError(
                    "`exact=True` with `n >= 35` requires object dtype, "
                    "which is only supported for NumPy."
                )
            dtype = object
        elif is_numpy(xp):
            dtype = np.uint64
        else:
            unsigned_dtypes = xp.__array_namespace_info__().dtypes(
                kind="unsigned integer", device=device
            )
            dtype = unsigned_dtypes.get("uint64", xp.int64)
    else:
        dtype = xpx.default_dtype(xp, "real floating", device=device)

    if n == 0:
        return xp.empty((0, 0), dtype=dtype, device=device)

    if is_numpy(xp):
        if exact:
            if n >= 35:
                L_n = np.empty((n, n), dtype=object)
                L_n.fill(0)
            else:
                L_n = np.zeros((n, n), dtype=np.uint64)
            for i in range(n):
                for j in range(i + 1):
                    L_n[i, j] = comb(i, j, exact=True)
        else:
            L_n = comb(*np.ogrid[:n, :n])

        if kind == 'lower':
            return L_n
        elif kind == 'upper':
            return L_n.T
        else:
            return np.dot(L_n, L_n.T)

    if exact:
        if kind == 'lower':
            rows = [
                [comb(i, j, exact=True) if j <= i else 0 for j in range(n)]
                for i in range(n)
            ]
        elif kind == 'upper':
            rows = [
                [comb(j, i, exact=True) if i <= j else 0 for j in range(n)]
                for i in range(n)
            ]
        else:
            rows = [
                [comb(i + j, i, exact=True) for j in range(n)]
                for i in range(n)
            ]
        return xp.asarray(rows, dtype=dtype, device=device)

    L_n_np = comb(*np.ogrid[:n, :n])
    L_n = xp.asarray(L_n_np.tolist(), dtype=dtype, device=device)
    if kind == 'lower':
        return L_n
    elif kind == 'upper':
        return L_n.T
    else:
        return L_n @ L_n.T


@xp_capabilities(
    extra_note="``exact=True`` with ``n > 34`` requires ``object`` dtype, "
               "which is only supported for NumPy."
)
def invpascal(n, kind='symmetric', exact=True, *, xp=None, device=None):
    """
    Returns the inverse of the n x n Pascal matrix.

    The Pascal matrix is a matrix containing the binomial coefficients as
    its elements.

    Parameters
    ----------
    n : int
        The size of the matrix to create; that is, the result is an n x n
        matrix. If zero, return an empty (0, 0) array.
    kind : str, optional
        Must be one of 'symmetric', 'lower', or 'upper'.
        Default is 'symmetric'.
    exact : bool, optional
        If `exact` is True, the result is either an array of type
        int64 (if `n` <= 34) or an object array of Python integers (NumPy only).
        If `exact` is False, the coefficients in the matrix are computed using
        `scipy.special.comb` with `exact=False`. The result will be a floating
        point array, and for large `n`, the values in the array will not be the
        exact coefficients.
    xp : array_namespace, optional
        Optional array namespace. Should be compatible with the array API standard,
        or supported by array-api-compat. Default: ``numpy``.
    device : any, optional
        Device specification for output. Should match one of the supported device
        specifications in ``xp``.

    Returns
    -------
    invp : (n, n) ndarray
        The inverse of the Pascal matrix.

    See Also
    --------
    pascal

    Notes
    -----

    .. versionadded:: 0.16.0

    References
    ----------
    .. [1] "Pascal matrix", https://en.wikipedia.org/wiki/Pascal_matrix
    .. [2] Cohen, A. M., "The inverse of a Pascal matrix", Mathematical
           Gazette, 59(408), pp. 111-112, 1975.

    Examples
    --------
    >>> from scipy.linalg import invpascal, pascal
    >>> invp = invpascal(5)
    >>> invp
    array([[  5, -10,  10,  -5,   1],
           [-10,  30, -35,  19,  -4],
           [ 10, -35,  46, -27,   6],
           [ -5,  19, -27,  17,  -4],
           [  1,  -4,   6,  -4,   1]])

    >>> p = pascal(5)
    >>> p.dot(invp)
    array([[ 1.,  0.,  0.,  0.,  0.],
           [ 0.,  1.,  0.,  0.,  0.],
           [ 0.,  0.,  1.,  0.,  0.],
           [ 0.,  0.,  0.,  1.,  0.],
           [ 0.,  0.,  0.,  0.,  1.]])

    An example of the use of `kind` and `exact`:

    >>> invpascal(5, kind='lower', exact=False)
    array([[ 1., -0.,  0., -0.,  0.],
           [-1.,  1., -0.,  0., -0.],
           [ 1., -2.,  1., -0.,  0.],
           [-1.,  3., -3.,  1., -0.],
           [ 1., -4.,  6., -4.,  1.]])

    """
    xp = xp_compat_namespace(xp)
    n = _validate_int(n, 'n', minimum=0)
    from scipy.special import comb

    if kind not in ['symmetric', 'lower', 'upper']:
        raise ValueError("'kind' must be 'symmetric', 'lower' or 'upper'.")

    if exact and n > 34 and not is_numpy(xp):
        raise ValueError(
            "`exact=True` with `n > 34` requires object dtype, "
            "which is only supported for NumPy."
        )

    if kind == 'symmetric':
        if exact:
            if n > 34:
                dt = object
            else:
                dt = xp.int64
        else:
            dt = xpx.default_dtype(xp, "real floating", device=device)

        if n == 0:
            return xp.empty((0, 0), dtype=dt, device=device)

        if is_numpy(xp):
            invp = np.empty((n, n), dtype=dt)
            for i in range(n):
                for j in range(0, i + 1):
                    v = 0
                    for k in range(n - i):
                        v += comb(i + k, k, exact=exact) * comb(i + k, i + k - j,
                                                                exact=exact)
                    invp[i, j] = (-1)**(i - j) * v
                    if i != j:
                        invp[j, i] = invp[i, j]
            return invp

        rows = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(0, i + 1):
                v = 0
                for k in range(n - i):
                    v += comb(i + k, k, exact=exact) * comb(i + k, i + k - j,
                                                            exact=exact)
                val = (-1)**(i - j) * v
                if not exact:
                    val = float(val)
                rows[i][j] = val
                if i != j:
                    rows[j][i] = val
        return xp.asarray(rows, dtype=dt, device=device)
    else:
        # For the 'lower' and 'upper' cases, we compute the inverse by
        # changing the sign of every other diagonal of the pascal matrix.
        invp = pascal(n, kind=kind, exact=exact, xp=xp, device=device)
        if is_numpy(xp):
            if invp.dtype == np.uint64:
                # This cast from np.uint64 to int64 OK, because if `kind` is not
                # "symmetric", the values in invp are all much less than 2**63.
                invp = invp.view(np.int64)

            # The toeplitz matrix has alternating bands of 1 and -1.
            invp *= toeplitz((-1)**np.arange(n)).astype(invp.dtype)
            return invp

        if exact:
            invp = xp.astype(invp, xp.int64, copy=False)
        if n == 0:
            return invp
        signs = 1 - 2 * (xp_arange(n, device=device, xp=xp) % 2)
        return invp * toeplitz(xp.astype(signs, invp.dtype))


@xp_capabilities()
def dft(n, scale=None, *, xp=None, device=None):
    """
    Discrete Fourier transform matrix.

    Create the matrix that computes the discrete Fourier transform of a
    sequence [1]_. The nth primitive root of unity used to generate the
    matrix is exp(-2*pi*i/n), where i = sqrt(-1).

    Parameters
    ----------
    n : int
        Size of the matrix to create. If zero, return an empty (0, 0) array.
    scale : str, optional
        Must be None, 'sqrtn', or 'n'.
        If `scale` is 'sqrtn', the matrix is divided by `sqrt(n)`.
        If `scale` is 'n', the matrix is divided by `n`.
        If `scale` is None (the default), the matrix is not normalized, and the
        return value is simply the Vandermonde matrix of the roots of unity.
    xp : array_namespace, optional
        Optional array namespace. Should be compatible with the array API standard,
        or supported by array-api-compat. Default: ``numpy``.
    device : any, optional
        Device specification for output. Should match one of the supported device
        specifications in ``xp``.

    Returns
    -------
    m : (n, n) ndarray
        The DFT matrix.

    Notes
    -----
    When `scale` is None, multiplying a vector by the matrix returned by
    `dft` is mathematically equivalent to (but much less efficient than)
    the calculation performed by `scipy.fft.fft`.

    .. versionadded:: 0.14.0

    References
    ----------
    .. [1] "DFT matrix", https://en.wikipedia.org/wiki/DFT_matrix

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.linalg import dft
    >>> np.set_printoptions(precision=2, suppress=True)  # for compact output
    >>> m = dft(5)
    >>> m
    array([[ 1.  +0.j  ,  1.  +0.j  ,  1.  +0.j  ,  1.  +0.j  ,  1.  +0.j  ],
           [ 1.  +0.j  ,  0.31-0.95j, -0.81-0.59j, -0.81+0.59j,  0.31+0.95j],
           [ 1.  +0.j  , -0.81-0.59j,  0.31+0.95j,  0.31-0.95j, -0.81+0.59j],
           [ 1.  +0.j  , -0.81+0.59j,  0.31-0.95j,  0.31+0.95j, -0.81-0.59j],
           [ 1.  +0.j  ,  0.31+0.95j, -0.81+0.59j, -0.81-0.59j,  0.31-0.95j]])
    >>> x = np.array([1, 2, 3, 0, 3])
    >>> m @ x  # Compute the DFT of x
    array([ 9.  +0.j  ,  0.12-0.81j, -2.12+3.44j, -2.12-3.44j,  0.12+0.81j])

    Verify that ``m @ x`` is the same as ``fft(x)``.

    >>> from scipy.fft import fft
    >>> fft(x)     # Same result as m @ x
    array([ 9.  +0.j  ,  0.12-0.81j, -2.12+3.44j, -2.12-3.44j,  0.12+0.81j])
    """
    n = _validate_int(n, 'n', minimum=0)
    if scale not in [None, 'sqrtn', 'n']:
        raise ValueError("scale must be None, 'sqrtn', or 'n'; "
                         f"{scale!r} is not valid.")

    xp = xp_compat_namespace(xp)
    dtype = xpx.default_dtype(xp, "complex floating", device=device)
    if n == 0:
        return xp.empty((0, 0), dtype=dtype, device=device)

    k = xp_arange(0, n, device=device, dtype=dtype, xp=xp)
    omegas = xp.exp(-2j * xp.pi * k / n)
    m = omegas[:, xp.newaxis] ** k
    if scale == 'sqrtn':
        m /= math.sqrt(n)
    elif scale == 'n':
        m /= n
    return m


@xp_capabilities()
def fiedler(a):
    """Returns a symmetric Fiedler matrix.

    Given an sequence of numbers `a`, Fiedler matrices have the structure
    ``F[i, j] = np.abs(a[i] - a[j])``, and hence zero diagonals and nonnegative
    entries. A Fiedler matrix has a dominant positive eigenvalue and other
    eigenvalues are negative. Although not valid generally, for certain inputs,
    the inverse and the determinant can be derived explicitly as given in [1]_.

    Array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.

    Parameters
    ----------
    a : (..., n,) array_like
        Coefficient array. N-dimensional arrays are treated as a batch:
        each slice along the last axis is a 1-D coefficient array.

    Returns
    -------
    F : (..., n, n) ndarray
        Fiedler matrix. For batch input, each slice of shape ``(n, n)``
        along the last two dimensions of the output corresponds with a
        slice of shape ``(n,)`` along the last dimension of the input.

    See Also
    --------
    circulant, toeplitz

    Notes
    -----

    .. versionadded:: 1.3.0

    References
    ----------
    .. [1] J. Todd, "Basic Numerical Mathematics: Vol.2 : Numerical Algebra",
        1977, Birkhauser, :doi:`10.1007/978-3-0348-7286-7`

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.linalg import det, inv, fiedler
    >>> a = [1, 4, 12, 45, 77]
    >>> n = len(a)
    >>> A = fiedler(a)
    >>> A
    array([[ 0,  3, 11, 44, 76],
           [ 3,  0,  8, 41, 73],
           [11,  8,  0, 33, 65],
           [44, 41, 33,  0, 32],
           [76, 73, 65, 32,  0]])

    The explicit formulas for determinant and inverse seem to hold only for
    monotonically increasing/decreasing arrays. Note the tridiagonal structure
    and the corners.

    >>> Ai = inv(A)
    >>> Ai[np.abs(Ai) < 1e-12] = 0.  # cleanup the numerical noise for display
    >>> Ai
    array([[-0.16008772,  0.16666667,  0.        ,  0.        ,  0.00657895],
           [ 0.16666667, -0.22916667,  0.0625    ,  0.        ,  0.        ],
           [ 0.        ,  0.0625    , -0.07765152,  0.01515152,  0.        ],
           [ 0.        ,  0.        ,  0.01515152, -0.03077652,  0.015625  ],
           [ 0.00657895,  0.        ,  0.        ,  0.015625  , -0.00904605]])
    >>> det(A)
    15409151.999999998
    >>> (-1)**(n-1) * 2**(n-2) * np.diff(a).prod() * (a[-1] - a[0])
    15409152

    """
    xp = array_namespace(a)
    a = xpx.atleast_nd(xp.asarray(a), ndim=1)

    return xp.abs(a[..., :, xp.newaxis] - a[..., xp.newaxis, :])


@xp_capabilities(extra_note="With JAX and Dask, a zero leading coefficient "
                            "gives NaN entries instead of raising.")
def fiedler_companion(a):
    """Returns a Fiedler companion matrix.

    Given a polynomial coefficient array ``a``, this function forms a
    pentadiagonal matrix with a special structure whose eigenvalues coincides
    with the roots of ``a``.

    Array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.

    Parameters
    ----------
    a : (..., N) array_like
        1-D array of polynomial coefficients in descending order with a nonzero
        leading coefficient. For ``N < 2``, an empty array is returned.
        N-dimensional arrays are treated as a batch: each slice along the last
        axis is a 1-D array of polynomial coefficients.

    Returns
    -------
    c : (..., N-1, N-1) ndarray
        Resulting companion matrix. For batch input, each slice of shape
        ``(N-1, N-1)`` along the last two dimensions of the output corresponds
        with a slice of shape ``(N,)`` along the last dimension of the input.

    See Also
    --------
    companion

    Notes
    -----
    Similar to `companion`, each leading coefficient along the last axis of the
    input should be nonzero.
    If the leading coefficient is not 1, other coefficients are rescaled before
    the array generation. To avoid numerical issues, it is best to provide a
    monic polynomial.

    .. versionadded:: 1.3.0

    References
    ----------
    .. [1] M. Fiedler, " A note on companion matrices", Linear Algebra and its
        Applications, 2003, :doi:`10.1016/S0024-3795(03)00548-2`

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.linalg import fiedler_companion, eigvals
    >>> p = np.poly(np.arange(1, 9, 2))  # [1., -16., 86., -176., 105.]
    >>> fc = fiedler_companion(p)
    >>> fc
    array([[  16.,  -86.,    1.,    0.],
           [   1.,    0.,    0.,    0.],
           [   0.,  176.,    0., -105.],
           [   0.,    1.,    0.,    0.]])
    >>> eigvals(fc)
    array([7.+0.j, 5.+0.j, 3.+0.j, 1.+0.j])

    """
    xp = array_namespace(a)
    a = xp_promote(a, force_floating=True, xp=xp)
    a = xpx.atleast_nd(a, ndim=1, xp=xp)
    n = a.shape[-1] - 1
    batch_shape = a.shape[:-1]
    device = xp_device(a)

    if n == 0:
        return xp.empty(batch_shape + (0, 0), dtype=a.dtype, device=device)
    if n < 0:
        return xp.empty(batch_shape + (0,), dtype=a.dtype, device=device)

    a0 = a[..., :1]
    invalid = a0 == 0
    if is_lazy_array(invalid):
        # Lazy backends can't raise based on values; return NaN instead.
        a0 = xp.where(invalid, xp.nan, a0)
    elif xp.any(invalid):
        raise ValueError('Leading coefficient is zero.')

    shape = batch_shape + (n, n)
    if 0 in batch_shape:
        # Avoid setting items of size-0 arrays (dask/dask#11800).
        return xp.empty(shape, dtype=a.dtype, device=device)

    if n == 1:
        return xp.reshape(-(a[..., 1:] / a0), shape)

    a = -(a / a0)
    c = xp.zeros(batch_shape + (n*n,), dtype=a.dtype, device=device)

    # In the flattened matrix, (i, j) is at index i*n + j, so every other
    # element of a diagonal is a slice with step 2*(n + 1).
    step = 2*(n + 1)
    # subdiagonals
    if n > 3:
        c = xpx.at(c)[..., 3*n + 1::step].set(1., xp=xp)
    if n > 2:
        c = xpx.at(c)[..., 2*n + 1::step].set(a[..., 3::2], xp=xp)
    # superdiagonals
    c = xpx.at(c)[..., 2:(n - 2)*n:step].set(1., xp=xp)
    c = xpx.at(c)[..., 1::step].set(a[..., 2::2], xp=xp)
    c = xpx.at(c)[..., 0].set(a[..., 1], xp=xp)
    c = xpx.at(c)[..., n].set(1., xp=xp)

    return xp.reshape(c, shape)


@xp_capabilities()
def convolution_matrix(a, n, mode='full'):
    """
    Construct a convolution matrix.

    Constructs the Toeplitz matrix representing one-dimensional
    convolution [1]_.  See the notes below for details.

    Array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.

    Parameters
    ----------
    a : (..., m) array_like
        The 1-D array to convolve. N-dimensional arrays are treated as a
        batch: each slice along the last axis is a 1-D array to convolve.
    n : int
        The number of columns in the resulting matrix.  It gives the length
        of the input to be convolved with `a`.  This is analogous to the
        length of `v` in ``numpy.convolve(a, v)``.
    mode : str
        This is analogous to `mode` in ``numpy.convolve(v, a, mode)``.
        It must be one of ('full', 'valid', 'same').
        See below for how `mode` determines the shape of the result.

    Returns
    -------
    A : (..., k, n) ndarray
        The convolution matrix whose row count `k` depends on `mode`::

            =======  =========================
             mode    k
            =======  =========================
            'full'   m + n -1
            'same'   max(m, n)
            'valid'  max(m, n) - min(m, n) + 1
            =======  =========================

        For batch input, each slice of shape ``(k, n)`` along the last two
        dimensions of the output corresponds with a slice of shape ``(m,)``
        along the last dimension of the input.

    See Also
    --------
    toeplitz : Toeplitz matrix

    Notes
    -----
    The code::

        A = convolution_matrix(a, n, mode)

    creates a Toeplitz matrix `A` such that ``A @ v`` is equivalent to
    using ``convolve(a, v, mode)``.  The returned array always has `n`
    columns.  The number of rows depends on the specified `mode`, as
    explained above.

    In the default 'full' mode, the entries of `A` are given by::

        A[i, j] == (a[i-j] if (0 <= (i-j) < m) else 0)

    where ``m = len(a)``.  Suppose, for example, the input array is
    ``[x, y, z]``.  The convolution matrix has the form::

        [x, 0, 0, ..., 0, 0]
        [y, x, 0, ..., 0, 0]
        [z, y, x, ..., 0, 0]
        ...
        [0, 0, 0, ..., x, 0]
        [0, 0, 0, ..., y, x]
        [0, 0, 0, ..., z, y]
        [0, 0, 0, ..., 0, z]

    In 'valid' mode, the entries of `A` are given by::

        d = min(m, n) - 1
        A[i, j] == (a[i-j+d] if (0 <= (i-j+d) < m) else 0)

    This corresponds to a matrix whose rows are the subset of those from
    the 'full' case where ``min(m, n)`` coefficients of `a` are contained in
    the row.  For input ``[x, y, z]``, this array looks like::

        [z, y, x, 0, 0, ..., 0, 0, 0]
        [0, z, y, x, 0, ..., 0, 0, 0]
        [0, 0, z, y, x, ..., 0, 0, 0]
        ...
        [0, 0, 0, 0, 0, ..., x, 0, 0]
        [0, 0, 0, 0, 0, ..., y, x, 0]
        [0, 0, 0, 0, 0, ..., z, y, x]

    In the 'same' mode, the entries of `A` are given by::

        d = (min(m, n) - 1) // 2
        A[i, j] == (a[i-j+d] if (0 <= (i-j+d) < m) else 0)

    The typical application of the 'same' mode is when one has a signal of
    length `n` (with `n` greater than ``len(a)``), and the desired output
    is a filtered signal that is still of length `n`.

    For input ``[x, y, z]``, this array looks like::

        [y, x, 0, 0, ..., 0, 0, 0]
        [z, y, x, 0, ..., 0, 0, 0]
        [0, z, y, x, ..., 0, 0, 0]
        [0, 0, z, y, ..., 0, 0, 0]
        ...
        [0, 0, 0, 0, ..., y, x, 0]
        [0, 0, 0, 0, ..., z, y, x]
        [0, 0, 0, 0, ..., 0, z, y]

    .. versionadded:: 1.5.0

    References
    ----------
    .. [1] "Convolution", https://en.wikipedia.org/wiki/Convolution

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.linalg import convolution_matrix
    >>> A = convolution_matrix([-1, 4, -2], 5, mode='same')
    >>> A
    array([[ 4, -1,  0,  0,  0],
           [-2,  4, -1,  0,  0],
           [ 0, -2,  4, -1,  0],
           [ 0,  0, -2,  4, -1],
           [ 0,  0,  0, -2,  4]])

    Compare multiplication by `A` with the use of `numpy.convolve`.

    >>> x = np.array([1, 2, 0, -3, 0.5])
    >>> A @ x
    array([  2. ,   6. ,  -1. , -12.5,   8. ])

    Verify that ``A @ x`` produced the same result as applying the
    convolution function.

    >>> np.convolve([-1, 4, -2], x, mode='same')
    array([  2. ,   6. ,  -1. , -12.5,   8. ])

    For comparison to the case ``mode='same'`` shown above, here are the
    matrices produced by ``mode='full'`` and ``mode='valid'`` for the
    same coefficients and size.

    >>> convolution_matrix([-1, 4, -2], 5, mode='full')
    array([[-1,  0,  0,  0,  0],
           [ 4, -1,  0,  0,  0],
           [-2,  4, -1,  0,  0],
           [ 0, -2,  4, -1,  0],
           [ 0,  0, -2,  4, -1],
           [ 0,  0,  0, -2,  4],
           [ 0,  0,  0,  0, -2]])

    >>> convolution_matrix([-1, 4, -2], 5, mode='valid')
    array([[-2,  4, -1,  0,  0],
           [ 0, -2,  4, -1,  0],
           [ 0,  0, -2,  4, -1]])
    """
    n = _validate_int(n, 'n', minimum=1)

    xp = array_namespace(a)
    a = xp.asarray(a)
    m = a.shape[-1]

    if m == 0:
        raise ValueError('len(a) must be at least 1.')

    if mode not in ('full', 'valid', 'same'):
        raise ValueError(
            "'mode' argument must be one of ('full', 'valid', 'same')")

    # create zero padded versions of the array
    zeros = xp.zeros(a.shape[:-1] + (n-1,), dtype=a.dtype, device=xp_device(a))
    az = xp.concat((a, zeros), axis=-1)
    raz = xp.concat((xp.flip(a, axis=-1), zeros), axis=-1)

    if mode == 'same':
        trim = min(n, m) - 1
        tb = trim//2
        te = trim - tb
        col0 = az[..., tb:az.shape[-1]-te]
        row0 = raz[..., -n-tb:raz.shape[-1]-tb]
    elif mode == 'valid':
        tb = min(n, m) - 1
        te = tb
        col0 = az[..., tb:az.shape[-1]-te]
        row0 = raz[..., -n-tb:raz.shape[-1]-tb]
    else:  # 'full'
        col0 = az
        row0 = raz[..., -n:]
    return toeplitz(col0, row0)

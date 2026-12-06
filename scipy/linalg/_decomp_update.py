"""
Routines for updating QR decompositions

.. versionadded:: 0.16.0

"""
#
# Copyright (C) 2014 Eric Moore
#
# The algorithms are implemented in src/batched_linalg/_linalg_qr_update.hpp,
# together with the references for updating QR factorizations.
#
# The functions here validate the arguments, broadcast the batch dimensions and
# prepare every array in the memory layout its kernel works on. Each step mirrors one
# step of the former Cython implementation on every 2-D slice, so the kernels receive
# the same strides for every input. The slices of a batched call are read-only views,
# so they are always copied.
import math
import operator

import numpy as np
from numpy.linalg import LinAlgError

from scipy._lib._array_api import (
    xp_capabilities, enter_numpy_sandwich, is_numpy, tuple_aware_to_xp
)
from scipy._lib._util import _deprecate_dtypes
from . import _batched_linalg

__all__ = ['qr_delete', 'qr_insert', 'qr_update']


# The kernels take dimensions and element strides as C ints.
_INT_MAX = 2**31 - 1
_INT_MIN = -2**31
_FLT_EPSILON = float(np.finfo(np.float32).eps)
_DBL_EPSILON = float(np.finfo(np.float64).eps)

# Kernel tags; must match the enums in src/batched_linalg/_linalg_qr_update.hpp
_DELETE = {'row_thin': 0, 'row_full': 1, 'col': 2, 'col_block': 3}
_INSERT = {'row_thin': 0, 'row_thin_block': 1, 'row_full': 2, 'row_full_block': 3,
           'col_thin': 4, 'col_full': 5, 'col_full_block': 6}
_UPDATE = {'thin_rank_1': 0, 'thin_rank_p': 1, 'full_rank_1': 2, 'full_rank_p': 3,
           'form_qTu': 4}


# --------------------------------------------------------------------------------------
# Batch dimensions
# --------------------------------------------------------------------------------------

def _batch(fname, args):
    """Split the arguments into batch and core dimensions and broadcast the batches.

    `args` holds (array, core) pairs where core is the number of core dimensions, or
    '1|2' for 2 if the array has at least 2 dimensions, else 1. Returns the arrays,
    the batch shape and its length. Arrays of a batched call, or of a call with an empty
    core dimension, are returned as read-only broadcast views.
    """
    arrays, batch_shapes, core_shapes = [], [], []
    for a, core in args:
        a = np.asarray(a)
        if core == '1|2':
            core = 2 if a.ndim >= 2 else 1
        arrays.append(a)
        batch_shapes.append(a.shape[:-core] if core > 0 else a.shape)
        core_shapes.append(a.shape[-core:] if core > 0 else ())

    _deprecate_dtypes(fname, *arrays)
    bshape = np.broadcast_shapes(*batch_shapes)
    if math.prod(bshape) == 0:
        raise ValueError(f'`{fname}` does not support zero-size batches.')

    zero_size_core = any(math.prod(shape) == 0 for shape in core_shapes)
    if any(batch_shapes) or zero_size_core:
        arrays = [np.broadcast_to(a, bshape + core)
                  for a, core in zip(arrays, core_shapes)]
    return arrays, bshape, len(bshape)


def _first_slice(a, nb):
    """The first slice of `a`, whose flags and strides all slices share."""
    return a[(0,) * nb] if nb else a


def _new_slices(shape, dtype, fortran, nb, zeros=True):
    """A new array of `shape` whose 2-D slices are F- or C-contiguous."""
    alloc = np.zeros if zeros else np.empty
    if fortran and len(shape) - nb == 2:
        if nb == 0:
            return alloc(shape, dtype=dtype, order='F')
        return alloc(shape[:-2] + shape[:-3:-1], dtype=dtype).swapaxes(-1, -2)
    return alloc(shape, dtype=dtype)


def _copy_slices(a, nb, order):
    """Copy of `a` in native byte order with every slice laid out as
    ``np.array(slice, copy=True, order=order)`` lays out the slice."""
    dt = a.dtype.newbyteorder('=')
    if nb == 0:
        return np.array(a, dtype=dt, copy=True, order=order)
    proto = np.empty_like(_first_slice(a, nb), dtype=dt, order=order)
    fortran = proto.strides != np.empty(proto.shape, dtype=dt).strides
    out = _new_slices(a.shape, dt, fortran, nb, zeros=False)
    out[...] = a
    return out


def _from_array_order(a, nb, order):
    """``PyArray_FromArray(a, NULL, NPY_ARRAY_{F,C}_CONTIGUOUS)`` for every slice:
    copy only the slices that are not contiguous in that order."""
    s = _first_slice(a, nb)
    contiguous = s.flags.f_contiguous if order == 'F' else s.flags.c_contiguous
    return a if contiguous else _copy_slices(a, nb, order)


def _is_one_segment(a, nb):
    s = _first_slice(a, nb)
    return s.ndim == 0 or s.flags.c_contiguous or s.flags.f_contiguous


# --------------------------------------------------------------------------------------
# Argument conversion and validation
# --------------------------------------------------------------------------------------

def _c_int(x):
    """Convert `x` like a Cython ``int`` argument does."""
    if isinstance(x, int):
        v = int(x)
    else:
        to_int = getattr(type(x), '__int__', None)
        if to_int is None:
            raise TypeError('an integer is required')
        v = to_int(x)
    if not _INT_MIN <= v <= _INT_MAX:
        raise OverflowError('value too large to convert to int')
    return v


def _c_int_slices(k):
    """Convert every 0-d slice of `k` like ``cdef int k1 = k`` does, to int64."""
    if k.ndim == 0:
        return np.array(_c_int(int(k[...])), dtype=np.int64)
    if k.dtype.kind in 'biu':
        out_of_range = (k < _INT_MIN) | (k > _INT_MAX)
        if out_of_range.any():
            raise OverflowError('value too large to convert to int')
        return k.astype(np.int64, order='C')
    out = np.empty(k.shape, dtype=np.int64)
    for idx in np.ndindex(k.shape):
        out[idx] = _c_int(int(k[(*idx, ...)]))
    return out


def _c_double(x):
    """Convert `x` like a Cython ``double`` assignment does."""
    if isinstance(x, float):
        return float(x)
    to_float = getattr(type(x), '__float__', None)
    if to_float is not None:
        return to_float(x)
    if getattr(type(x), '__index__', None) is not None:
        return float(operator.index(x))
    raise TypeError(f'must be real number, not {type(x).__name__}')


def _normalize_k(k, n, inclusive, p=None):
    """Check every k against -n <= k < n, or k <= n if `inclusive`, count negative ones
    from n and, if `p` is given, check k + p <= n and p > 0.

    Raises the error of the first slice, in C order, that fails a check; within a slice
    the checks are made in that order.
    """
    if k.ndim == 0:
        kk = int(k)
        if not (-n <= kk < n or (inclusive and kk == n)):
            raise ValueError("'k' is out of bounds")
        if kk < 0:
            kk += n
        if p is not None and (kk + p > n or p <= 0):
            raise ValueError("'p' is out of range")
        return np.array(kk, dtype=np.int64)
    upper = (k <= n) if inclusive else (k < n)
    checks = [(~((-n <= k) & upper), "'k' is out of bounds")]
    k = np.where(k < 0, k + n, k)
    if p is not None:
        checks.append(((k + p > n) | (p <= 0), "'p' is out of range"))
    _raise_first(*checks)
    return k


def _raise_first(*checks):
    """Raise the error of the first slice, in C order, that fails one of the checks.

    `checks` holds (mask, message) pairs, ordered as the checks are made on a slice.
    """
    failed = np.zeros(np.shape(checks[0][0]), dtype=bool)
    for mask, _ in checks:
        failed |= mask
    if not failed.any():
        return
    idx = np.unravel_index(np.argmax(failed), failed.shape)
    for mask, message in checks:
        if mask[idx]:
            raise ValueError(message)


def _check_from_any(a, nb, ensure_copy, fortran=False):
    """``PyArray_CheckFromAny(a, NULL, 0, 0, flags)`` for every slice, with flags
    BEHAVED_NS | ELEMENTSTRIDES [| ENSURECOPY] [| F_CONTIGUOUS]."""
    s = _first_slice(a, nb)
    keep = (not ensure_copy and s.flags.writeable and s.flags.aligned
            and a.dtype.isnative
            and all(st % a.itemsize == 0 for st in a.strides[nb:])
            and (not fortran or s.flags.f_contiguous))
    return a if keep else _copy_slices(a, nb, 'F' if fortran else 'K')


def _validate_array(a, nb, chkfinite):
    """Copy slices with nonpositive or huge strides to F order; check the size and,
    optionally, the finiteness."""
    copy = False
    for dim, stride in zip(a.shape[nb:], a.strides[nb:]):
        if stride <= 0:
            copy = True
        if stride / a.itemsize >= _INT_MAX:
            copy = True
        if dim >= _INT_MAX:
            raise ValueError('Input array too large for use with BLAS')

    if chkfinite:
        if not np.isfinite(a).all():
            raise ValueError('array must not contain infs or NaNs')

    if copy:
        return _from_array_order(a, nb, 'F')
    return a


def _validate_qr(q0, r0, nb, overwrite_q, q_fortran, overwrite_r, r_fortran, chkfinite):
    Q = _check_from_any(q0, nb, not overwrite_q, q_fortran)
    R = _check_from_any(r0, nb, not overwrite_r, r_fortran)
    q_shape, r_shape = Q.shape[nb:], R.shape[nb:]

    if len(q_shape) != 2 or len(r_shape) != 2:
        raise ValueError('Q and R must be 2-D')

    typecode = Q.dtype.num

    if typecode != R.dtype.num:
        raise ValueError('Q and R must have the same dtype')

    if Q.dtype.char not in 'fdFD':
        raise ValueError('Only arrays with dtypes float32, float64, '
                         'complex64, and complex128 are supported.')

    # we support MxM MxN and MxN NxN
    if q_shape[1] != r_shape[0]:
        raise ValueError('Q and R do not have compatible shapes. Expected '
                         '(M,M) (M,N) or (M,N) (N,N) but found '
                         f'{str(q_shape)} {str(r_shape)} for Q and R respectively')

    # so one or the other or both should be square.
    economic = False
    if q_shape[0] != q_shape[1] and r_shape[0] == r_shape[1]:
        economic = True
    elif q_shape[0] != q_shape[1]:
        raise ValueError('Expected (M,M) (M,N) or (M,N) (N,N) but found '
                         f'{str(q_shape)} {str(r_shape)} for Q and R respectively')

    Q = _validate_array(Q, nb, chkfinite)
    R = _validate_array(R, nb, chkfinite)

    return Q, R, typecode, q_shape[0], r_shape[1], economic


def _apply_slices(f, bshape, *args):
    """`f` over the slices of `args`, stacked like `_apply_over_batch` stacks them."""
    if not bshape:
        return f(*args)
    results = [f(*(a[idx] for a in args)) for idx in np.ndindex(bshape)]
    return tuple(np.stack(r).reshape(bshape + r[0].shape) for r in zip(*results))


def _insert_gap(dst, src, k, p):
    """Copy the columns of `src` into `dst`, leaving the p columns from k[i] on of
    slice i free: ``dst[:, :k] = src[:, :k]; dst[:, k+p:] = src[:, k:]``."""
    k0 = int(k.flat[0])
    if k.ndim == 0 or (k == k0).all():
        dst[..., :, :k0] = src[..., :, :k0]
        dst[..., :, k0 + p:] = src[..., :, k0:]
        return
    for kk in np.unique(k):
        kk = int(kk)
        sel = (k == kk)
        dst[sel, :, :kk] = src[sel, :, :kk]
        dst[sel, :, kk + p:] = src[sel, :, kk:]


def _exit_numpy(res, xp, device):
    return res if is_numpy(xp) else tuple_aware_to_xp(res, xp, device=device)



# --------------------------------------------------------------------------------------
# qr_delete
# --------------------------------------------------------------------------------------

@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def qr_delete(Q, R, k, p=1, which='row', overwrite_qr=False, check_finite=True):
    """
    QR downdate on row or column deletions.

    If ``A = Q R`` is the QR factorization of ``A``, return the QR
    factorization of ``A`` where ``p`` rows or columns have been removed
    starting at row or column ``k``.

    The documentation is written assuming array arguments are of specified
    "core" shapes. However, array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.
    Note that calls with zero-size batches are unsupported and will raise a
    ``ValueError``.

    Parameters
    ----------
    Q : (M, M) or (M, N) array_like
        Unitary/orthogonal matrix from QR decomposition.
    R : (M, N) or (N, N) array_like
        Upper triangular matrix from QR decomposition.
    k : int
        Index of the first row or column to delete.
    p : int, optional
        Number of rows or columns to delete, defaults to 1.
    which : {'row', 'col'}, optional
        Determines if rows or columns will be deleted, defaults to 'row'
    overwrite_qr : bool, optional
        If True, consume Q and R, overwriting their contents with their
        downdated versions, and returning appropriately sized views.
        Defaults to False.
    check_finite : bool, optional
        Whether to check that the input matrix contains only finite numbers.
        Disabling may give a performance gain, but may result in problems
        (crashes, non-termination) if the inputs do contain infinities or NaNs.
        Default is True.

    Returns
    -------
    Q1 : ndarray
        Updated unitary/orthogonal factor
    R1 : ndarray
        Updated upper triangular factor

    See Also
    --------
    qr, qr_multiply, qr_insert, qr_update

    Notes
    -----
    This routine does not guarantee that the diagonal entries of ``R1`` are
    positive.

    .. versionadded:: 0.16.0

    References
    ----------
    .. [1] Golub, G. H. & Van Loan, C. F. Matrix Computations, 3rd Ed.
           (Johns Hopkins University Press, 1996).

    .. [2] Daniel, J. W., Gragg, W. B., Kaufman, L. & Stewart, G. W.
           Reorthogonalization and stable algorithms for updating the
           Gram-Schmidt QR factorization. Math. Comput. 30, 772-795 (1976).

    .. [3] Reichel, L. & Gragg, W. B. Algorithm 686: FORTRAN Subroutines for
           Updating the QR Decomposition. ACM Trans. Math. Softw. 16, 369-377
           (1990).

    Examples
    --------
    >>> import numpy as np
    >>> from scipy import linalg
    >>> a = np.array([[  3.,  -2.,  -2.],
    ...               [  6.,  -9.,  -3.],
    ...               [ -3.,  10.,   1.],
    ...               [  6.,  -7.,   4.],
    ...               [  7.,   8.,  -6.]])
    >>> q, r = linalg.qr(a)

    Given this QR decomposition, update q and r when 2 rows are removed.

    >>> q1, r1 = linalg.qr_delete(q, r, 2, 2, 'row', False)
    >>> q1
    array([[ 0.30942637,  0.15347579,  0.93845645],  # may vary (signs)
           [ 0.61885275,  0.71680171, -0.32127338],
           [ 0.72199487, -0.68017681, -0.12681844]])
    >>> r1
    array([[  9.69535971,  -0.4125685 ,  -6.80738023],  # may vary (signs)
           [  0.        , -12.19958144,   1.62370412],
           [  0.        ,   0.        ,  -0.15218213]])

    The update is equivalent, but faster than the following.

    >>> a1 = np.delete(a, slice(2,4), 0)
    >>> a1
    array([[ 3., -2., -2.],
           [ 6., -9., -3.],
           [ 7.,  8., -6.]])
    >>> q_direct, r_direct = linalg.qr(a1)

    Check that we have equivalent results:

    >>> np.dot(q1, r1)
    array([[ 3., -2., -2.],
           [ 6., -9., -3.],
           [ 7.,  8., -6.]])
    >>> np.allclose(np.dot(q1, r1), a1)
    True

    And the updated Q is still unitary:

    >>> np.allclose(np.dot(q1.T, q1), np.eye(3))
    True

    """
    (Q, R, k), xp, device = enter_numpy_sandwich(Q, R, k)
    res = _qr_delete(Q, R, k, p, which, overwrite_qr, check_finite)
    return _exit_numpy(res, xp, device)


def _qr_delete(Q, R, k, p, which, overwrite_qr, check_finite):
    (Q, R, k), bshape, nb = _batch('qr_delete', ((Q, 2), (R, 2), (k, 0)))
    p = _c_int(p)
    k1 = _c_int_slices(k)
    chkfinite = bool(check_finite)
    overwrite = bool(overwrite_qr)

    if which == 'row':
        q1, r1, typecode, m, n, economic = _validate_qr(
            Q, R, nb, overwrite, False, overwrite, False, chkfinite)
        k1 = _normalize_k(k1, m, False, p)
        if economic:
            # handle the special case of (M,1), (1,1)
            if n == 1:
                def delete(q1, r1, k1):
                    qnew = np.delete(q1, slice(k1, k1 + p), 0)
                    norm = np.linalg.norm(qnew)
                    return qnew / norm, r1 * norm
                return _apply_slices(delete, bshape, q1, r1, k1)
            if not _is_one_segment(q1, nb):
                q1 = _copy_slices(q1, nb, 'F')
            if m - p >= n:
                p_eco, p_full = p, 0
            else:
                p_eco = m - n
                p_full = p - p_eco
            failed = _batched_linalg._qr_delete(q1, r1, k1, _DELETE['row_thin'], p)
            if failed == -1:
                return q1[..., p_full:-p_eco, p_full:], r1[..., p_full:, :]
            raise ValueError('Reorthogonalization Failed, unable to perform row '
                             'deletion.')
        else:
            _batched_linalg._qr_delete(q1, r1, k1, _DELETE['row_full'], p)
            return q1[..., p:, p:], r1[..., p:, :]
    elif which == 'col':
        # Special case single column removal to be more accepting of C ordered
        # inputs and to avoid allocating a work array for that case.
        q1, r1, typecode, m, n, economic = _validate_qr(
            Q, R, nb, overwrite, p > 1, overwrite, p > 1, chkfinite)
        k1 = _normalize_k(k1, n, False, p)

        kernel = _DELETE['col'] if p == 1 else _DELETE['col_block']
        _batched_linalg._qr_delete(q1, r1, k1, kernel, p)
        if economic:
            return q1[..., :, :-p], r1[..., :-p, :-p]
        else:
            return q1, r1[..., :, :-p]
    else:
        raise ValueError("'which' must be either 'row' or 'col'")


# --------------------------------------------------------------------------------------
# qr_insert
# --------------------------------------------------------------------------------------

@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def qr_insert(Q, R, u, k, which='row', rcond=None, overwrite_qru=False,
              check_finite=True):
    """
    QR update on row or column insertions.

    If ``A = Q R`` is the QR factorization of ``A``, return the QR
    factorization of ``A`` where rows or columns have been inserted starting
    at row or column ``k``.

    The documentation is written assuming array arguments are of specified
    "core" shapes. However, array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.
    Note that calls with zero-size batches are unsupported and will raise a
    ``ValueError``.

    Parameters
    ----------
    Q : (M, M) array_like
        Unitary/orthogonal matrix from the QR decomposition of A.
    R : (M, N) array_like
        Upper triangular matrix from the QR decomposition of A.
    u : (N,), (p, N), (M,), or (M, p) array_like
        Rows or columns to insert
    k : int
        Index before which `u` is to be inserted.
    which : {'row', 'col'}, optional
        Determines if rows or columns will be inserted, defaults to 'row'
    rcond : float
        Lower bound on the reciprocal condition number of ``Q`` augmented with
        ``u/||u||`` Only used when updating economic mode (thin, (M,N) (N,N))
        decompositions.  If None, machine precision is used.  Defaults to
        None.
    overwrite_qru : bool, optional
        If True, consume Q, R, and u, if possible, while performing the update,
        otherwise make copies as necessary. Defaults to False.
    check_finite : bool, optional
        Whether to check that the input matrices contain only finite numbers.
        Disabling may give a performance gain, but may result in problems
        (crashes, non-termination) if the inputs do contain infinities or NaNs.
        Default is True.

    Returns
    -------
    Q1 : ndarray
        Updated unitary/orthogonal factor
    R1 : ndarray
        Updated upper triangular factor

    Raises
    ------
    LinAlgError :
        If updating a (M,N) (N,N) factorization and the reciprocal condition
        number of Q augmented with ``u/||u||`` is smaller than rcond.

    See Also
    --------
    qr, qr_multiply, qr_delete, qr_update

    Notes
    -----
    This routine does not guarantee that the diagonal entries of ``R1`` are
    positive.

    .. versionadded:: 0.16.0

    References
    ----------

    .. [1] Golub, G. H. & Van Loan, C. F. Matrix Computations, 3rd Ed.
           (Johns Hopkins University Press, 1996).

    .. [2] Daniel, J. W., Gragg, W. B., Kaufman, L. & Stewart, G. W.
           Reorthogonalization and stable algorithms for updating the
           Gram-Schmidt QR factorization. Math. Comput. 30, 772-795 (1976).

    .. [3] Reichel, L. & Gragg, W. B. Algorithm 686: FORTRAN Subroutines for
           Updating the QR Decomposition. ACM Trans. Math. Softw. 16, 369-377
           (1990).

    Examples
    --------
    >>> import numpy as np
    >>> from scipy import linalg
    >>> a = np.array([[  3.,  -2.,  -2.],
    ...               [  6.,  -7.,   4.],
    ...               [  7.,   8.,  -6.]])
    >>> q, r = linalg.qr(a)

    Given this QR decomposition, update q and r when 2 rows are inserted.

    >>> u = np.array([[  6.,  -9.,  -3.],
    ...               [ -3.,  10.,   1.]])
    >>> q1, r1 = linalg.qr_insert(q, r, u, 2, 'row')
    >>> q1  # may vary (signs)
    array([[-0.25445668,  0.02246245,  0.18146236, -0.72798806,  0.60979671],
           [-0.50891336,  0.23226178, -0.82836478, -0.02837033, -0.00828114],
           [-0.50891336,  0.35715302,  0.38937158,  0.58110733,  0.35235345],
           [ 0.25445668, -0.52202743, -0.32165498,  0.36263239,  0.65404509],
           [-0.59373225, -0.73856549,  0.16065817, -0.0063658 , -0.27595554]])
    >>> r1
    array([[-11.78982612,   6.44623587,   3.81685018],  # may vary (signs)
           [  0.        , -16.01393278,   3.72202865],
           [  0.        ,   0.        ,  -6.13010256],
           [  0.        ,   0.        ,   0.        ],
           [  0.        ,   0.        ,   0.        ]])

    The update is equivalent, but faster than the following.

    >>> a1 = np.insert(a, 2, u, 0)
    >>> a1
    array([[  3.,  -2.,  -2.],
           [  6.,  -7.,   4.],
           [  6.,  -9.,  -3.],
           [ -3.,  10.,   1.],
           [  7.,   8.,  -6.]])
    >>> q_direct, r_direct = linalg.qr(a1)

    Check that we have equivalent results:

    >>> np.dot(q1, r1)
    array([[  3.,  -2.,  -2.],
           [  6.,  -7.,   4.],
           [  6.,  -9.,  -3.],
           [ -3.,  10.,   1.],
           [  7.,   8.,  -6.]])

    >>> np.allclose(np.dot(q1, r1), a1)
    True

    And the updated Q is still unitary:

    >>> np.allclose(np.dot(q1.T, q1), np.eye(5))
    True

    """
    (Q, R, u, k), xp, device = enter_numpy_sandwich(Q, R, u, k)
    res = _qr_insert(Q, R, u, k, which, rcond, overwrite_qru, check_finite)
    return _exit_numpy(res, xp, device)


def _qr_insert(Q, R, u, k, which, rcond, overwrite_qru, check_finite):
    (Q, R, u, k), bshape, nb = _batch('qr_insert',
                                       ((Q, 2), (R, 2), (u, '1|2'), (k, 0)))
    chkfinite = bool(check_finite)
    overwrite = bool(overwrite_qru)
    k1 = _c_int_slices(k)

    if which == 'row':
        if rcond is not None:
            raise ValueError("'rcond' is unused when inserting rows and "
                             "must be None")
        return _qr_insert_row(Q, R, u, k1, overwrite, chkfinite, nb)
    elif which == 'col':
        return _qr_insert_col(Q, R, u, k1, rcond, overwrite, chkfinite, nb, bshape)
    else:
        raise ValueError("'which' must be either 'row' or 'col'")


def _qr_insert_row(Q, R, u, k, overwrite_qru, check_finite, nb):
    q1, r1, typecode, m, n, economic = _validate_qr(
        Q, R, nb, True, False, True, False, check_finite)
    u1 = _check_from_any(u, nb, False)
    u_shape = u1.shape[nb:]

    if u1.dtype.num != typecode:
        raise ValueError("'u' must have the same type as 'Q' and 'R'")

    k = _normalize_k(k, m, True)

    if len(u_shape) == 2:
        p = u_shape[0]
        if u_shape[1] != n:
            raise ValueError("'u' should be either (N,) or (p,N) when "
                             f"inserting rows. Found {str(u_shape)}.")
    elif len(u_shape) == 1:
        p = 1
        if u_shape[0] != n:
            raise ValueError("'u' should be either (N,) or (p,N) when "
                             f"inserting rows. Found {str(u_shape)}.")
    else:
        raise ValueError("'u' must be either 1- or 2-D")

    u1 = _validate_array(u1, nb, check_finite)
    bshape = q1.shape[:nb]
    dtype = q1.dtype

    if economic:
        if not overwrite_qru:
            r1 = _copy_slices(r1, nb, 'F')
            u1 = _copy_slices(u1, nb, 'F')

        qnew = _new_slices(bshape + (m + p, n + p), dtype, True, nb)
        qnew[..., :-p, :-p] = q1
        for j in range(p):
            qnew[..., m + j, n + j] = 1

        if p == 1:
            _batched_linalg._qr_insert(qnew, None, r1, u1, k, _INSERT['row_thin'],
                                       p, 0.0)
        else:
            # only copies if necessary.
            r1 = _from_array_order(r1, nb, 'F')
            u1 = _from_array_order(u1, nb, 'F')
            _batched_linalg._qr_insert(qnew, None, r1, u1, k,
                                       _INSERT['row_thin_block'], p, 0.0)
        return qnew[..., :, :-p], r1
    else:
        qnew = _new_slices(bshape + (m + p, m + p), dtype, True, nb)
        rnew = _new_slices(bshape + (m + p, n), dtype, True, nb)

        rnew[..., :m, :] = r1
        rnew[..., m:, :] = u1 if len(u_shape) == 2 else u1[..., np.newaxis, :]
        qnew[..., :-p, :-p] = q1
        for j in range(m, m + p):
            qnew[..., j, j] = 1

        kernel = _INSERT['row_full'] if p == 1 else _INSERT['row_full_block']
        _batched_linalg._qr_insert(qnew, None, rnew, None, k, kernel, p, 0.0)
        return qnew, rnew


def _qr_insert_col(Q, R, u, k, rcond, overwrite_qru, check_finite, nb, bshape):
    q1, r1, typecode, m, n, economic = _validate_qr(
        Q, R, nb, True, False, True, False, check_finite)
    u1 = _check_from_any(u, nb, not overwrite_qru, not overwrite_qru)
    u_shape = u1.shape[nb:]

    if u1.dtype.num != typecode:
        raise ValueError("'u' must have the same type as Q and R")
    k = _normalize_k(k, n, True)

    if len(u_shape) == 2:
        p = u_shape[1]
        if u_shape[0] != m:
            raise ValueError("'u' should be either (M,) or (M,p) when "
                             f"inserting columns. Found {str(u_shape)}.")
    elif len(u_shape) == 1:
        p = 1
        if u_shape[0] != m:
            raise ValueError("'u' should be either (M,) or (M,p) when "
                             f"inserting columns. Found {str(u_shape)}.")
    else:
        raise ValueError("'u' must be either 1- or 2-D")

    # The bound for the reciprocal condition number, per dtype, and the value the
    # LinAlgError reports.
    char = q1.dtype.char
    frc, drc = _FLT_EPSILON, _DBL_EPSILON
    rc_bound = {'f': _FLT_EPSILON, 'd': _DBL_EPSILON,
                'F': _FLT_EPSILON, 'D': _DBL_EPSILON}
    if rcond is not None and economic:
        if char in 'dD':
            drc = _c_double(rcond)
        else:
            frc = _c_double(rcond)
        rc_bound['f'], rc_bound['d'] = frc, drc
    elif rcond is not None:
        raise ValueError("'rcond' is not used when updating full, (M,M) (M,N) "
                         "decompositions and must be None.")

    # special case 1xN
    # if m == 1, Q is always 1x1 and abs(Q[0,0]) == 1.0
    if m == 1:
        def insert(q1, r1, u1, k):
            rnew = np.insert(r1, np.full(p, k, np.intp), q1.conjugate()*u1, 1)
            return q1.copy(), rnew
        return _apply_slices(insert, bshape, q1, r1, u1, k)

    dtype = q1.dtype
    if economic:
        # the kernel inserts p_eco columns as into an economic decomposition and the
        # remaining ones, if any, as into a full one; those need an F-contiguous u
        if n + p <= m:
            p_eco = p
        else:
            p_eco = m - n
            if not _first_slice(u1, nb).flags.f_contiguous:
                u1 = _from_array_order(u1, nb, 'F')
        qnew = _new_slices(bshape + (m, n + p_eco), dtype, True, nb)
        qnew[..., :, :-p_eco] = q1

        rnew = _new_slices(bshape + (n + p_eco, n + p), dtype, True, nb)
        _insert_gap(rnew[..., :n, :], r1, k, p)
        u1 = _validate_array(u1, nb, check_finite)
        failed, rc = _batched_linalg._qr_insert(
            qnew, None, rnew, u1, k, _INSERT['col_thin'], p, rc_bound[char])
        if failed != -1:
            if char == 'd':
                drc = rc
            raise LinAlgError("One of the columns of u lies in the span of Q. "
                              f"Found reciprocal condition number of {str(drc)} for "
                              "Q augmented with u/||u||.")
        return qnew, rnew
    else:
        if (not _is_one_segment(q1, nb)) or len(u_shape) == 2:
            q1 = _from_array_order(q1, nb, 'F')
        if (not overwrite_qru and _first_slice(q1, nb).flags.c_contiguous
                and char in 'FD'):
            u1 = _copy_slices(u1, nb, 'F')

        rnew = _new_slices(bshape + (m, n + p), dtype, True, nb)
        _insert_gap(rnew, r1, k, p)

        u1 = _validate_array(u1, nb, check_finite)
        u_form = _form_qTu_u(u1, nb)
        q_form = q1
        if not overwrite_qru:
            q1 = _copy_slices(q1, nb, 'F')

        kernel = _INSERT['col_full'] if p == 1 else _INSERT['col_full_block']
        _batched_linalg._qr_insert(q1, q_form, rnew, u_form, k, kernel, p, 0.0)
        return q1, rnew


def _form_qTu_u(u, nb):
    """The u form_qTu multiplies: a matrix that is neither F- nor C-contiguous is
    copied to F order first."""
    s = _first_slice(u, nb)
    if s.ndim == 2 and not (s.flags.f_contiguous or s.flags.c_contiguous):
        return _copy_slices(u, nb, 'F')
    return u


def _form_qTu(a, b):
    """ this function only exists to expose the cdef version below for testing
        purposes. Here we perform minimal input validation to ensure that the
        inputs meet the requirements below.
    """
    if not isinstance(a, np.ndarray) or not isinstance(b, np.ndarray):
        raise ValueError('Inputs must be arrays')

    q = a
    u = b

    if u.dtype.num != q.dtype.num:
        raise ValueError('q and u must have the same type.')

    if q.dtype.char not in 'fdFD':
        raise ValueError('q and u must be a blas compatible type: f d F or D')

    q = _validate_array(q, 0, True)
    u = _validate_array(u, 0, True)

    qTu = _new_slices(u.shape, q.dtype, True, 0)
    if not (q.flags.f_contiguous or q.flags.c_contiguous):
        raise ValueError('q must be either F or C contiguous')
    if not q.flags.f_contiguous and u.ndim not in (1, 2):
        raise ValueError('Shape of u is incorrect, should be 1 <= u.ndim <= 2')
    if u.ndim in (1, 2):
        _batched_linalg._qr_update(q, None, _form_qTu_u(u, 0), None, qTu,
                                   _UPDATE['form_qTu'])
    return qTu


# --------------------------------------------------------------------------------------
# qr_update
# --------------------------------------------------------------------------------------

@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def qr_update(Q, R, u, v, overwrite_qruv=False, check_finite=True):
    """
    Rank-k QR update.

    If ``A = Q R`` is the QR factorization of ``A``, return the QR
    factorization of ``A + u v**T`` for real ``A`` or ``A + u v**H``
    for complex ``A``.

    The documentation is written assuming array arguments are of specified
    "core" shapes. However, array argument(s) of this function may have additional
    "batch" dimensions prepended to the core shape. In this case, the array is treated
    as a batch of lower-dimensional slices; see :ref:`linalg_batch` for details.
    Note that calls with zero-size batches are unsupported and will raise a
    ``ValueError``.

    Parameters
    ----------
    Q : (M, M) or (M, N) array_like
        Unitary/orthogonal matrix from the qr decomposition of A.
    R : (M, N) or (N, N) array_like
        Upper triangular matrix from the qr decomposition of A.
    u : (M,) or (M, k) array_like
        Left update vector
    v : (N,) or (N, k) array_like
        Right update vector
    overwrite_qruv : bool, optional
        If True, consume Q, R, u, and v, if possible, while performing the
        update, otherwise make copies as necessary. Defaults to False.
    check_finite : bool, optional
        Whether to check that the input matrix contains only finite numbers.
        Disabling may give a performance gain, but may result in problems
        (crashes, non-termination) if the inputs do contain infinities or NaNs.
        Default is True.

    Returns
    -------
    Q1 : ndarray
        Updated unitary/orthogonal factor
    R1 : ndarray
        Updated upper triangular factor

    See Also
    --------
    qr, qr_multiply, qr_delete, qr_insert

    Notes
    -----
    This routine does not guarantee that the diagonal entries of `R1` are
    real or positive.

    .. versionadded:: 0.16.0

    References
    ----------
    .. [1] Golub, G. H. & Van Loan, C. F. Matrix Computations, 3rd Ed.
           (Johns Hopkins University Press, 1996).

    .. [2] Daniel, J. W., Gragg, W. B., Kaufman, L. & Stewart, G. W.
           Reorthogonalization and stable algorithms for updating the
           Gram-Schmidt QR factorization. Math. Comput. 30, 772-795 (1976).

    .. [3] Reichel, L. & Gragg, W. B. Algorithm 686: FORTRAN Subroutines for
           Updating the QR Decomposition. ACM Trans. Math. Softw. 16, 369-377
           (1990).

    Examples
    --------
    >>> import numpy as np
    >>> from scipy import linalg
    >>> a = np.array([[  3.,  -2.,  -2.],
    ...               [  6.,  -9.,  -3.],
    ...               [ -3.,  10.,   1.],
    ...               [  6.,  -7.,   4.],
    ...               [  7.,   8.,  -6.]])
    >>> q, r = linalg.qr(a)

    Given this q, r decomposition, perform a rank 1 update.

    >>> u = np.array([7., -2., 4., 3., 5.])
    >>> v = np.array([1., 3., -5.])
    >>> q_up, r_up = linalg.qr_update(q, r, u, v, False)
    >>> q_up  # may vary (signs)
    array([[ 0.54073807,  0.18645997,  0.81707661, -0.02136616,  0.06902409],
           [ 0.21629523, -0.63257324,  0.06567893,  0.34125904, -0.65749222],
           [ 0.05407381,  0.64757787, -0.12781284, -0.20031219, -0.72198188],
           [ 0.48666426, -0.30466718, -0.27487277, -0.77079214,  0.0256951 ],
           [ 0.64888568,  0.23001   , -0.4859845 ,  0.49883891,  0.20253783]])
    >>> r_up
    array([[ 18.49324201,  24.11691794, -44.98940746],  # may vary (signs)
           [  0.        ,  31.95894662, -27.40998201],
           [  0.        ,   0.        ,  -9.25451794],
           [  0.        ,   0.        ,   0.        ],
           [  0.        ,   0.        ,   0.        ]])

    The update is equivalent, but faster than the following.

    >>> a_up = a + np.outer(u, v)
    >>> q_direct, r_direct = linalg.qr(a_up)

    Check that we have equivalent results:

    >>> np.allclose(np.dot(q_up, r_up), a_up)
    True

    And the updated Q is still unitary:

    >>> np.allclose(np.dot(q_up.T, q_up), np.eye(5))
    True

    Updating economic (reduced, thin) decompositions is also possible:

    >>> qe, re = linalg.qr(a, mode='economic')
    >>> qe_up, re_up = linalg.qr_update(qe, re, u, v, False)
    >>> qe_up
    array([[ 0.54073807,  0.18645997,  0.81707661],  # may vary (signs)
           [ 0.21629523, -0.63257324,  0.06567893],
           [ 0.05407381,  0.64757787, -0.12781284],
           [ 0.48666426, -0.30466718, -0.27487277],
           [ 0.64888568,  0.23001   , -0.4859845 ]])
    >>> re_up
    array([[ 18.49324201,  24.11691794, -44.98940746],  # may vary (signs)
           [  0.        ,  31.95894662, -27.40998201],
           [  0.        ,   0.        ,  -9.25451794]])
    >>> np.allclose(np.dot(qe_up, re_up), a_up)
    True
    >>> np.allclose(np.dot(qe_up.T, qe_up), np.eye(3))
    True

    Similarly to the above, perform a rank 2 update.

    >>> u2 = np.array([[ 7., -1,],
    ...                [-2.,  4.],
    ...                [ 4.,  2.],
    ...                [ 3., -6.],
    ...                [ 5.,  3.]])
    >>> v2 = np.array([[ 1., 2.],
    ...                [ 3., 4.],
    ...                [-5., 2]])
    >>> q_up2, r_up2 = linalg.qr_update(q, r, u2, v2, False)
    >>> q_up2  # may vary (signs)
    array([[-0.33626508, -0.03477253,  0.61956287, -0.64352987, -0.29618884],
           [-0.50439762,  0.58319694, -0.43010077, -0.33395279,  0.33008064],
           [-0.21016568, -0.63123106,  0.0582249 , -0.13675572,  0.73163206],
           [ 0.12609941,  0.49694436,  0.64590024,  0.31191919,  0.47187344],
           [-0.75659643, -0.11517748,  0.10284903,  0.5986227 , -0.21299983]])
    >>> r_up2
    array([[-23.79075451, -41.1084062 ,  24.71548348],  # may vary (signs)
           [  0.        , -33.83931057,  11.02226551],
           [  0.        ,   0.        ,  48.91476811],
           [  0.        ,   0.        ,   0.        ],
           [  0.        ,   0.        ,   0.        ]])

    This update is also a valid qr decomposition of ``A + U V**T``.

    >>> a_up2 = a + np.dot(u2, v2.T)
    >>> np.allclose(a_up2, np.dot(q_up2, r_up2))
    True
    >>> np.allclose(np.dot(q_up2.T, q_up2), np.eye(5))
    True

    """
    (Q, R, u, v), xp, device = enter_numpy_sandwich(Q, R, u, v)
    res = _qr_update(Q, R, u, v, overwrite_qruv, check_finite)
    return _exit_numpy(res, xp, device)


def _qr_update(Q, R, u, v, overwrite_qruv, check_finite):
    (Q, R, u, v), bshape, nb = _batch('qr_update',
                                       ((Q, 2), (R, 2), (u, '1|2'), (v, '1|2')))
    chkfinite = bool(check_finite)
    overwrite = bool(overwrite_qruv)

    # Rather than overspecify our order requirements on Q and R, let anything
    # through then adjust.
    q1, r1, typecode, m, n, economic = _validate_qr(
        Q, R, nb, overwrite, False, overwrite, False, chkfinite)

    u1 = _check_from_any(u, nb, not overwrite)
    v1 = _check_from_any(v, nb, not overwrite)
    u_ndim, v_ndim = u1.ndim - nb, v1.ndim - nb

    if u1.dtype.num != typecode or v1.dtype.num != typecode:
        raise ValueError('u and v must have the same type as Q and R')

    if u_ndim < 1 or u_ndim > 2:
        raise ValueError('u must be either 1- or 2-D.')

    if v_ndim < 1 or v_ndim > 2:
        raise ValueError('v must be either 1- or 2-D.')

    if u1.shape[nb] != m:
        raise ValueError('u.shape[0] must equal Q.shape[0]')

    if v1.shape[nb] != n:
        raise ValueError('v.shape[0] must equal R.shape[1]')

    if u_ndim != v_ndim:
        raise ValueError('u and v must have the same number of dimensions')

    if u_ndim == 2:
        if u1.shape[-1] != v1.shape[-1]:
            raise ValueError('Second dimension of u and v must be the same')
        elif u1.shape[-1] == 1:
            u1 = u1[..., :, 0]
            v1 = v1[..., :, 0]
            u_ndim = v_ndim = 1

    p = 1 if u_ndim == 1 else u1.shape[-1]

    # limit p to at most max(n, m)
    if p > n or p > m:
        raise ValueError('Update rank larger than np.dot(Q, R).')

    u1 = _validate_array(u1, nb, chkfinite)
    v1 = _validate_array(v1, nb, chkfinite)

    # special case 1xN
    # if m == 1, Q is always 1x1 and abs(Q[0,0]) == 1.0
    # we only need consider rank 1 updates, since we have
    # limited p to max(m,n) above.
    if m == 1:
        def update(q1, r1, u1, v1):
            rnew = r1 + q1.conjugate()*u1.ravel()*v1.conjugate().ravel()
            return q1.copy(), rnew
        return _apply_slices(update, bshape, q1, r1, u1, v1)

    dtype = q1.dtype
    if economic:
        s = np.zeros(bshape + (2*n,), dtype=dtype)
        if not _is_one_segment(q1, nb):
            q1 = _copy_slices(q1, nb, 'F')
        kernel = _UPDATE['thin_rank_1'] if p == 1 else _UPDATE['thin_rank_p']
        _batched_linalg._qr_update(q1, r1, u1, v1, s, kernel)
    else:
        qTu = _new_slices(u1.shape, dtype, True, nb)
        if p == 1:
            if not _is_one_segment(q1, nb):
                q1 = _copy_slices(q1, nb, 'F')
            _batched_linalg._qr_update(q1, r1, u1, v1, qTu, _UPDATE['full_rank_1'])
        else:
            q1 = _from_array_order(q1, nb, 'F')
            r1 = _from_array_order(r1, nb, 'F')
            if not _is_one_segment(u1, nb):
                u1 = _copy_slices(u1, nb, 'F')
            # v.T must be F contiguous --> v must be C contiguous
            v1 = _from_array_order(v1, nb, 'C')
            v1 = v1.swapaxes(-1, -2)
            _batched_linalg._qr_update(q1, r1, u1, v1, qTu, _UPDATE['full_rank_p'])
    return q1, r1

"""
Routines for updating QR decompositions

.. versionadded:: 0.16.0

"""
#
# Copyright (C) 2014 Eric Moore
#
# The algorithms are implemented in src/batched_linalg/_linalg_qr_update.hpp,
# together with the references for updating QR factorizations. This module converts
# the arguments to arrays, broadcasts their batch dimensions and checks their shapes
# and dtypes; the compiled entry points check the per-slice k and p.
import operator

import numpy as np
from numpy.linalg import LinAlgError

from scipy._lib._array_api import (
    xp_capabilities, enter_numpy_sandwich, exit_numpy_sandwich
)
from scipy._lib._util import _asarray_validated
from .lapack import _ensure_aligned_and_native
from . import _batched_linalg

__all__ = ['qr_delete', 'qr_insert', 'qr_update']

# the `k` of a function that has none; None is a value a caller can pass
_NO_K = object()


def _batched_arrays(args, k, check_finite):
    """Convert the array arguments and broadcast their batch dimensions.

    `args` holds (array, core) pairs, core being the number of core dimensions, or
    '1|2' for 2 if the array has at least 2 dimensions, else 1. `k`, unless it is
    `_NO_K`, is the per-slice index, whose dimensions are all batch dimensions.

    Returns the arrays, aligned and in native byte order, k as an int64 array of the
    batch shape (or `_NO_K`), and the number of batch dimensions.
    """
    arrays, batch_shapes, core_shapes = [], [], []
    for a, core in args:
        a = _asarray_validated(a, check_finite=check_finite)
        a, _ = _ensure_aligned_and_native(a, False)
        if core == '1|2':
            core = 2 if a.ndim >= 2 else 1
        split = max(a.ndim - core, 0)
        arrays.append(a)
        batch_shapes.append(a.shape[:split])
        core_shapes.append(a.shape[split:])

    if k is not _NO_K:
        k = np.asarray(k)
        # integers beyond int64, which NumPy keeps as Python ints or as uint64, index no
        # array
        if k.dtype.kind == 'O' and all(isinstance(x, int) for x in k.flat):
            raise ValueError("'k' is out of bounds")
        if k.dtype.kind not in 'biu':
            raise TypeError("'k' must be an integer or an array of integers")
        if k.dtype.kind == 'u' and k.size and k.max() > np.iinfo(np.int64).max:
            raise ValueError("'k' is out of bounds")
        batch_shapes.append(k.shape)

    bshape = np.broadcast_shapes(*batch_shapes)
    arrays = [a if a.shape[:len(a.shape) - len(c)] == bshape
              else np.broadcast_to(a, bshape + c)
              for a, c in zip(arrays, core_shapes)]
    if k is not _NO_K:
        k = np.array(k if k.shape == bshape else np.broadcast_to(k, bshape),
                     dtype=np.int64, order='C')
    return arrays, k, len(bshape)


def _check_qr(Q, R, nb):
    """Check that Q and R, with `nb` batch dimensions, are the factors of a full,
    (M,M) (M,N), or economic, (M,N) (N,N), QR decomposition of a supported dtype.

    Returns M and N.
    """
    if Q.ndim - nb != 2 or R.ndim - nb != 2:
        raise ValueError('Q and R must have at least 2 dimensions')
    # dtypes compare by char: where long double is double, longdouble == float64
    if Q.dtype.char != R.dtype.char:
        raise ValueError('Q and R must have the same dtype')
    if Q.dtype.char not in 'fdFD':
        raise ValueError('Only arrays with dtypes float32, float64, complex64, and '
                         'complex128 are supported.')
    (m, o), (o2, n) = Q.shape[nb:], R.shape[nb:]
    if o != o2 or (m != o and (o2 != n or m < o)):
        raise ValueError(f'Q and R do not have compatible shapes. Expected (M,M) (M,N) '
                         f'or (M,N) (N,N) but found {Q.shape[nb:]} {R.shape[nb:]} '
                         'for Q and R respectively')
    return m, n


def _check_k(k, lim, end):
    """Check the per-slice `k` against `lim` rows or columns; `end` allows k == lim."""
    if np.any((k < -lim) | (k > lim) if end else (k < -lim) | (k >= lim)):
        raise ValueError("'k' is out of bounds")


def _empty_qr(Q, nb, m, n, economic):
    """The factors that `qr` returns for an M-by-N matrix without elements, with the
    batch shape of the first `nb` dimensions of `Q`.
    """
    batch_shape = Q.shape[:nb]
    if economic:
        k = min(m, n)
        return (np.empty_like(Q, shape=batch_shape + (m, k)),
                np.empty_like(Q, shape=batch_shape + (k, n)))
    Q1 = np.empty_like(Q, shape=batch_shape + (m, m))
    Q1[...] = np.identity(m)
    return Q1, np.empty_like(Q, shape=batch_shape + (m, n))


@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def qr_delete(Q, R, k, p=1, which='row', overwrite_qr=False, check_finite=True):
    """
    QR downdate on row or column deletions.

    If ``A = Q R`` is the QR factorization of ``A``, return the QR
    factorization of ``A`` where ``p`` rows or columns have been removed
    starting at row or column ``k``.

    Q, R and `k` may have leading batch dimensions, which are broadcast against
    each other; each slice is downdated separately. See :ref:`linalg_batch`.

    Parameters
    ----------
    Q : (..., M, M) or (..., M, N) array_like
        Unitary/orthogonal matrix from QR decomposition, or a batch of them.
    R : (..., M, N) or (..., N, N) array_like
        Upper triangular matrix from QR decomposition, or a batch of them.
    k : int or array_like of int
        Index of the first row or column to delete, or an array of indices,
        one per slice.
    p : int, optional
        Number of rows or columns to delete, defaults to 1.
    which : {'row', 'col'}, optional
        Determines if rows or columns will be deleted, defaults to 'row'
    overwrite_qr : bool, optional
        If True, consume Q and R, if possible, overwriting their contents with
        their downdated versions and returning appropriately sized views,
        otherwise make copies as necessary. Defaults to False.
    check_finite : bool, optional
        Whether to check that the input matrix contains only finite numbers.
        Disabling may give a performance gain, but may result in problems
        (crashes, non-termination) if the inputs do contain infinities or NaNs.
        Default is True.

    Returns
    -------
    Q1 : ndarray
        Updated unitary/orthogonal factor, or a batch of them, with the
        broadcast batch shape of the arguments.
    R1 : ndarray
        Updated upper triangular factor, or a batch of them.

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
    p = operator.index(p)
    if which not in ('row', 'col'):
        raise ValueError("'which' must be either 'row' or 'col'")
    (Q, R), k, nb = _batched_arrays(((Q, 2), (R, 2)), k, check_finite)
    m, n = _check_qr(Q, R, nb)
    lim = m if which == 'row' else n
    # out of range for any k, and beyond lim p need not fit in a C ssize_t
    if p <= 0 or p > lim:
        raise ValueError("'p' is out of range")

    # accommodate empty arrays, with the checks of k and p of the compiled code
    if 0 in Q.shape[:nb] or p == lim or (n if which == 'row' else m) == 0:
        _check_k(k, lim, False)
        if np.any(p > lim - np.where(k < 0, k + lim, k)):
            raise ValueError("'p' is out of range")
        m1, n1 = (m - p, n) if which == 'row' else (m, n - p)
        res = _empty_qr(Q, nb, m1, n1, Q.shape[-1] != m)
        return exit_numpy_sandwich(res, xp, device)

    Q1, R1, failed = _batched_linalg._qr_delete(Q, R, k, nb, p, which == 'col',
                                                bool(overwrite_qr))
    if failed >= 0:
        raise ValueError('Reorthogonalization Failed, unable to perform row deletion.')

    # the compiled code moves what it deletes out of the way: rows to the front of a
    # full Q and to the end of an economic one, columns to the end
    m, n = Q1.shape[-2], R1.shape[-1]
    economic = Q1.shape[-1] != m
    if which == 'row':
        if not economic:
            res = Q1[..., p:, p:], R1[..., p:, :]
        elif n == 1:
            res = Q1[..., :m - p, :], R1
        else:
            # p_eco rows deleted as from the economic decomposition, the rest as from
            # a full one
            p_eco = p if m - p >= n else m - n
            p_full = p - p_eco
            res = Q1[..., p_full:m - p_eco, p_full:], R1[..., p_full:, :]
    elif economic:
        res = Q1[..., :, :-p], R1[..., :-p, :-p]
    else:
        res = Q1, R1[..., :, :-p]
    return exit_numpy_sandwich(res, xp, device)


@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def qr_insert(Q, R, u, k, which='row', rcond=None, overwrite_qru=False,
              check_finite=True):
    """
    QR update on row or column insertions.

    If ``A = Q R`` is the QR factorization of ``A``, return the QR
    factorization of ``A`` where rows or columns have been inserted starting
    at row or column ``k``.

    Q, R, `u` and `k` may have leading batch dimensions, which are broadcast
    against each other; each slice is updated separately. See :ref:`linalg_batch`.

    Parameters
    ----------
    Q : (..., M, M) or (..., M, N) array_like
        Unitary/orthogonal matrix from the QR decomposition of A, or a batch
        of them.
    R : (..., M, N) or (..., N, N) array_like
        Upper triangular matrix from the QR decomposition of A, or a batch of
        them.
    u : (N,), (..., p, N), (M,), or (..., M, p) array_like
        Rows or columns to insert. A 1-D `u` is inserted into every slice.
    k : int or array_like of int
        Index before which `u` is to be inserted, or an array of indices, one
        per slice.
    which : {'row', 'col'}, optional
        Determines if rows or columns will be inserted, defaults to 'row'
    rcond : float
        Lower bound on the reciprocal condition number of ``Q`` augmented with
        ``u/||u||``. Only used when updating economic mode (thin, (M,N) (N,N))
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
        Updated unitary/orthogonal factor, or a batch of them, with the
        broadcast batch shape of the arguments.
    R1 : ndarray
        Updated upper triangular factor, or a batch of them.

    Raises
    ------
    LinAlgError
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
    if which == 'row':
        if rcond is not None:
            raise ValueError("'rcond' is unused when inserting rows and "
                             "must be None")
    elif which != 'col':
        raise ValueError("'which' must be either 'row' or 'col'")
    (Q, R, u), k, nb = _batched_arrays(((Q, 2), (R, 2), (u, '1|2')), k, check_finite)
    m, n = _check_qr(Q, R, nb)
    if u.dtype.char != Q.dtype.char:
        raise ValueError("'u' must have the same type as Q and R")
    u_core = u.shape[nb:]
    if len(u_core) not in (1, 2):
        raise ValueError("'u' must be either 1- or 2-D")
    if which == 'col':
        if u_core[0] != m or u_core[1:] == (0,):
            raise ValueError("'u' should be either (M,) or (M,p) when inserting "
                             f"columns. Found {u_core}.")
        if rcond is not None and Q.shape[-1] == m:
            raise ValueError("'rcond' is not used when updating full, (M,M) (M,N) "
                             "decompositions and must be None.")
    elif u_core[-1] != n or u_core[:-1] == (0,):
        raise ValueError("'u' should be either (N,) or (p,N) when inserting rows. "
                         f"Found {u_core}.")

    # accommodate empty arrays, with the check of k of the compiled code
    if 0 in Q.shape[:nb] or (m if which == 'col' else n) == 0:
        _check_k(k, m if which == 'row' else n, True)
        if which == 'row':
            p = 1 if len(u_core) == 1 else u_core[0]
            res = _empty_qr(Q, nb, m + p, n, Q.shape[-1] != m)
        else:
            p = 1 if len(u_core) == 1 else u_core[1]
            res = _empty_qr(Q, nb, m, n + p, Q.shape[-1] != m)
        return exit_numpy_sandwich(res, xp, device)

    Q1, R1, failed, rc = _batched_linalg._qr_insert(Q, R, u, k, nb, which == 'col',
                                                    rcond, bool(overwrite_qru))
    if failed >= 0:
        raise LinAlgError("One of the columns of u lies in the span of Q. Found "
                          f"reciprocal condition number of {rc} for Q augmented "
                          "with u/||u||.")
    if which == 'row' and Q.shape[-2] != Q.shape[-1]:
        # economic: the new Q has the p columns of the identity block too many
        res = Q1[..., :, :R1.shape[-1]], R1
    else:
        res = Q1, R1
    return exit_numpy_sandwich(res, xp, device)


@xp_capabilities(cpu_only=True, jax_jit=False, allow_dask_compute=True)
def qr_update(Q, R, u, v, overwrite_qruv=False, check_finite=True):
    """
    Rank-k QR update.

    If ``A = Q R`` is the QR factorization of ``A``, return the QR
    factorization of ``A + u v**T`` for real ``A`` or ``A + u v**H``
    for complex ``A``.

    Q, R, `u` and `v` may have leading batch dimensions, which are broadcast
    against each other; each slice is updated separately. See :ref:`linalg_batch`.

    Parameters
    ----------
    Q : (..., M, M) or (..., M, N) array_like
        Unitary/orthogonal matrix from the qr decomposition of A, or a batch of
        them.
    R : (..., M, N) or (..., N, N) array_like
        Upper triangular matrix from the qr decomposition of A, or a batch of
        them.
    u : (M,) or (..., M, k) array_like
        Left update vector. A 1-D `u` is used for every slice.
    v : (N,) or (..., N, k) array_like
        Right update vector. A 1-D `v` is used for every slice.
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
        Updated unitary/orthogonal factor, or a batch of them, with the
        broadcast batch shape of the arguments.
    R1 : ndarray
        Updated upper triangular factor, or a batch of them.

    See Also
    --------
    qr, qr_multiply, qr_delete, qr_insert

    Notes
    -----
    The rank of the update, ``k``, can be at most ``min(M, N)``; a larger one
    raises a `ValueError`.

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
    (Q, R, u, v), _, nb = _batched_arrays(
        ((Q, 2), (R, 2), (u, '1|2'), (v, '1|2')), _NO_K, check_finite)
    m, n = _check_qr(Q, R, nb)
    if u.dtype.char != Q.dtype.char or v.dtype.char != Q.dtype.char:
        raise ValueError('u and v must have the same type as Q and R')
    u_core, v_core = u.shape[nb:], v.shape[nb:]
    if len(u_core) not in (1, 2):
        raise ValueError('u must be either 1- or 2-D.')
    if len(v_core) not in (1, 2):
        raise ValueError('v must be either 1- or 2-D.')
    if u_core[0] != m:
        raise ValueError('u.shape[0] must equal Q.shape[0]')
    if v_core[0] != n:
        raise ValueError('v.shape[0] must equal R.shape[1]')
    if len(u_core) != len(v_core):
        raise ValueError('u and v must have the same number of dimensions')
    if len(u_core) == 2 and u_core[1] != v_core[1]:
        raise ValueError('Second dimension of u and v must be the same')
    if (u_core[1] if len(u_core) == 2 else 1) > min(m, n):
        raise ValueError('Update rank larger than np.dot(Q, R).')

    # accommodate empty arrays
    if 0 in Q.shape[:nb] or m == 0 or n == 0:
        return exit_numpy_sandwich(_empty_qr(Q, nb, m, n, Q.shape[-1] != m), xp, device)

    res = _batched_linalg._qr_update(Q, R, u, v, nb, bool(overwrite_qruv))
    return exit_numpy_sandwich(res, xp, device)

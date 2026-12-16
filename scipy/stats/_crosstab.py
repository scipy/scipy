import math
import numpy as np
from scipy._external.array_api_compat import is_array_api_obj
from scipy._lib._array_api import (
    array_namespace, is_numpy, xp_arange, xp_capabilities, xp_promote,
    xp_result_device, xp_size,
)
from scipy.sparse import coo_array
from scipy._lib._bunch import _make_tuple_bunch


CrosstabResult = _make_tuple_bunch(
    "CrosstabResult", ["elements", "count"]
)


@xp_capabilities(
    jax_jit=False,
    skip_backends=[("dask.array", "no `unique_inverse`")],
    extra_note="``sparse=True`` is only supported for NumPy arrays.",
)
def crosstab(*args, levels=None, sparse=False):
    """
    Return table of counts for each possible unique combination in ``*args``.

    When ``len(args) > 1``, the array computed by this function is
    often referred to as a *contingency table* [1]_.

    The arguments must be sequences with the same length.  The second return
    value, `count`, is an integer array with ``len(args)`` dimensions.  If
    `levels` is None, the shape of `count` is ``(n0, n1, ...)``, where ``nk``
    is the number of unique elements in ``args[k]``.

    Parameters
    ----------
    *args : sequences
        A sequence of sequences whose unique aligned elements are to be
        counted.  The sequences in args must all be the same length.
    levels : sequence, optional
        If `levels` is given, it must be a sequence that is the same length as
        `args`.  Each element in `levels` is either a sequence or None.  If it
        is a sequence, it gives the values in the corresponding sequence in
        `args` that are to be counted.  If any value in the sequences in `args`
        does not occur in the corresponding sequence in `levels`, that value
        is ignored and not counted in the returned array `count`.  The default
        value of `levels` for ``args[i]`` is ``np.unique(args[i])``
    sparse : bool, optional
        If True, return a sparse array.  The array will be an instance of
        the `scipy.sparse.coo_array` class.
        Default is False.

    Returns
    -------
    res : CrosstabResult
        An object containing the following attributes:

        elements : tuple of numpy.ndarrays.
            Tuple of length ``len(args)`` containing the arrays of elements
            that are counted in `count`.  These can be interpreted as the
            labels of the corresponding dimensions of `count`. If `levels` was
            given, then if ``levels[i]`` is not None, ``elements[i]`` will
            hold the values given in ``levels[i]``.
        count : numpy.ndarray or scipy.sparse.coo_array
            Counts of the unique elements in ``zip(*args)``, stored in an
            array. Also known as a *contingency table* when ``len(args) > 1``.

    See Also
    --------
    numpy.unique

    Notes
    -----
    .. versionadded:: 1.7.0

    References
    ----------
    .. [1] "Contingency table", http://en.wikipedia.org/wiki/Contingency_table

    Examples
    --------
    >>> from scipy.stats.contingency import crosstab

    Given the lists `a` and `x`, create a contingency table that counts the
    frequencies of the corresponding pairs.

    >>> a = ['A', 'B', 'A', 'A', 'B', 'B', 'A', 'A', 'B', 'B']
    >>> x = ['X', 'X', 'X', 'Y', 'Z', 'Z', 'Y', 'Y', 'Z', 'Z']
    >>> res = crosstab(a, x)
    >>> avals, xvals = res.elements
    >>> avals
    array(['A', 'B'], dtype='<U1')
    >>> xvals
    array(['X', 'Y', 'Z'], dtype='<U1')
    >>> res.count
    array([[2, 3, 0],
           [1, 0, 4]])

    So ``('A', 'X')`` occurs twice, ``('A', 'Y')`` occurs three times, etc.

    Higher dimensional contingency tables can be created.

    >>> p = [0, 0, 0, 0, 1, 1, 1, 0, 0, 1]
    >>> res = crosstab(a, x, p)
    >>> res.count
    array([[[2, 0],
            [2, 1],
            [0, 0]],
           [[1, 0],
            [0, 0],
            [1, 3]]])
    >>> res.count.shape
    (2, 3, 2)

    The values to be counted can be set by using the `levels` argument.
    It allows the elements of interest in each input sequence to be
    given explicitly instead finding the unique elements of the sequence.

    For example, suppose one of the arguments is an array containing the
    answers to a survey question, with integer values 1 to 4.  Even if the
    value 1 does not occur in the data, we want an entry for it in the table.

    >>> q1 = [2, 3, 3, 2, 4, 4, 2, 3, 4, 4, 4, 3, 3, 3, 4]  # 1 does not occur.
    >>> q2 = [4, 4, 2, 2, 2, 4, 1, 1, 2, 2, 4, 2, 2, 2, 4]  # 3 does not occur.
    >>> options = [1, 2, 3, 4]
    >>> res = crosstab(q1, q2, levels=(options, options))
    >>> res.count
    array([[0, 0, 0, 0],
           [1, 1, 0, 1],
           [1, 4, 0, 1],
           [0, 3, 0, 3]])

    If `levels` is given, but an element of `levels` is None, the unique values
    of the corresponding argument are used. For example,

    >>> res = crosstab(q1, q2, levels=(None, options))
    >>> res.elements
    [array([2, 3, 4]), [1, 2, 3, 4]]
    >>> res.count
    array([[1, 1, 0, 1],
           [1, 4, 0, 1],
           [0, 3, 0, 3]])

    If we want to ignore the pairs where 4 occurs in ``q2``, we can
    give just the values [1, 2] to `levels`, and the 4 will be ignored:

    >>> res = crosstab(q1, q2, levels=(None, [1, 2]))
    >>> res.elements
    [array([2, 3, 4]), [1, 2]]
    >>> res.count
    array([[1, 1],
           [1, 4],
           [0, 3]])

    Finally, let's repeat the first example, but return a sparse array:

    >>> res = crosstab(a, x, sparse=True)
    >>> res.count
    <COOrdinate sparse array of dtype 'int64'
        with 4 stored elements and shape (2, 3)>
    >>> res.count.toarray()
    array([[2, 3, 0],
           [1, 0, 4]])

    """
    nargs = len(args)
    if nargs == 0:
        raise TypeError("At least one input sequence is required.")

    check_objs = list(args)
    if levels is not None:
        check_objs.extend(lv for lv in levels if lv is not None)
    use_xp = any(
        is_array_api_obj(obj) and not isinstance(obj, np.ndarray)
        for obj in check_objs
    )
    if use_xp:
        return _crosstab_xp(args, levels=levels, sparse=sparse)

    len0 = len(args[0])
    if not all(len(a) == len0 for a in args[1:]):
        raise ValueError("All input sequences must have the same length.")

    if levels is None:
        # Call np.unique with return_inverse=True on each argument.
        actual_levels, indices = zip(*[np.unique(a, return_inverse=True)
                                       for a in args])
    else:
        # `levels` is not None...
        if len(levels) != nargs:
            raise ValueError('len(levels) must equal the number of input '
                             'sequences')

        args = [np.asarray(arg) for arg in args]
        mask = np.zeros((nargs, len0), dtype=np.bool_)
        inv = np.zeros((nargs, len0), dtype=np.intp)
        actual_levels = []
        for k, (levels_list, arg) in enumerate(zip(levels, args)):
            if levels_list is None:
                levels_list, inv[k, :] = np.unique(arg, return_inverse=True)
                mask[k, :] = True
            else:
                lv_arr = np.asarray(levels_list)
                if lv_arr.ndim != 1:
                    raise ValueError(
                        "Each element of `levels` must be 1-dimensional."
                    )
                q = arg == lv_arr.reshape(-1, 1)
                mask[k, :] = np.any(q, axis=0)
                qnz = q.T.nonzero()
                inv[k, qnz[0]] = qnz[1]
            actual_levels.append(levels_list)

        mask_all = mask.all(axis=0)
        indices = tuple(inv[:, mask_all])

    if sparse:
        count = coo_array((np.ones(len(indices[0]), dtype=int), indices))
        count.sum_duplicates()
    else:
        shape = [len(u) for u in actual_levels]
        count = np.zeros(shape, dtype=int)
        np.add.at(count, indices, 1)

    return CrosstabResult(actual_levels, count)


def _crosstab_xp(args, *, levels=None, sparse=False):
    nargs = len(args)
    if levels is not None and len(levels) != nargs:
        raise ValueError('len(levels) must equal the number of input '
                         'sequences')
    ns_objs = list(args)
    if levels is not None:
        ns_objs.extend(lv for lv in levels if lv is not None)
    array_objs = [obj for obj in ns_objs if is_array_api_obj(obj)]
    xp = array_namespace(*array_objs)

    if sparse and not is_numpy(xp):
        raise NotImplementedError(
            "`sparse=True` is only supported for NumPy arrays."
        )

    device = xp_result_device(*array_objs)
    args = [xp.asarray(arg, device=device) for arg in args]
    len0 = args[0].shape[0]
    if not all(a.shape[0] == len0 for a in args[1:]):
        raise ValueError("All input sequences must have the same length.")

    if levels is None:
        actual_levels, indices = zip(*(xp.unique_inverse(a) for a in args))
    else:
        actual_levels = []
        inv_list = []
        mask_all = xp.ones((len0,), dtype=xp.bool, device=device)
        for levels_list, arg in zip(levels, args):
            if levels_list is None:
                lv, inv_k = xp.unique_inverse(arg)
            else:
                lv = xp.asarray(levels_list, device=device)
                if lv.ndim != 1:
                    raise ValueError(
                        "Each element of `levels` must be 1-dimensional."
                    )
                if lv.shape[0] == 0:
                    mask_all = xp.zeros((len0,), dtype=xp.bool, device=device)
                    inv_k = xp.zeros((len0,), dtype=xp.int64, device=device)
                else:
                    arg_flt = xp.isdtype(arg.dtype, "real floating")
                    lv_flt = xp.isdtype(lv.dtype, "real floating")
                    if (arg_flt and xp.isdtype(lv.dtype, "integral")) or (
                        lv_flt and xp.isdtype(arg.dtype, "integral")
                    ):
                        flt_dt, int_dt = (
                            (arg.dtype, lv.dtype) if arg_flt else (lv.dtype, arg.dtype)
                        )
                        real_dtypes = xp.__array_namespace_info__().dtypes(
                            kind="real floating", device=device
                        )
                        if (flt_dt == xp.float32
                                and xp.iinfo(int_dt).max > 2**24
                                and "float64" in real_dtypes):
                            cmp_dt = real_dtypes["float64"]
                        else:
                            cmp_dt = flt_dt
                        arg_cmp = xp.astype(arg, cmp_dt, copy=False)
                        lv_cmp = xp.astype(lv, cmp_dt, copy=False)
                    else:
                        arg_cmp, lv_cmp = xp_promote(arg, lv, xp=xp)
                    q = arg_cmp == xp.reshape(lv_cmp, (-1, 1))
                    mask_all = mask_all & xp.any(q, axis=0)
                    # Match NumPy: last matching level index wins on duplicates.
                    n_lv = lv.shape[0]
                    inv_k = (n_lv - 1) - xp.argmax(
                        xp.astype(xp.flip(q, axis=0), xp.int64), axis=0
                    )
            actual_levels.append(lv)
            inv_list.append(inv_k)
        indices = tuple(inv_k[mask_all] for inv_k in inv_list)
        actual_levels = tuple(actual_levels)

    shape = tuple(u.shape[0] for u in actual_levels)
    total_bins = math.prod(shape)
    if total_bins == 0 or xp_size(indices[0]) == 0:
        count = xp.zeros(shape, dtype=xp.int64, device=device)
    else:
        flat = xp.astype(indices[0], xp.int64)
        for idx_k, dim_k in zip(indices[1:], shape[1:]):
            flat = flat * dim_k + xp.astype(idx_k, xp.int64)
        edges = xp_arange(total_bins + 1, dtype=xp.int64, device=device, xp=xp)
        bounds = xp.searchsorted(xp.sort(flat), edges, side='left')
        count = xp.reshape(bounds[1:] - bounds[:-1], shape)

    return CrosstabResult(actual_levels, count)

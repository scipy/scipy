import warnings

import numpy as np
from numpy.testing import assert_array_almost_equal, assert_, assert_array_equal
from scipy.sparse import csr_matrix, csc_matrix, csr_array, csc_array, hstack
from scipy import sparse
from scipy._lib._testutils import assert_mem_gain_limit
import pytest


@pytest.mark.filterwarnings("ignore:.*_matrix is being replaced:DeprecationWarning")
def test_csr_rowslice():
    N = 10
    np.random.seed(0)
    X = np.random.random((N, N))
    X[X > 0.7] = 0
    Xcsr = csr_matrix(X)

    slices = [slice(None, None, None),
              slice(None, None, -1),
              slice(1, -2, 2),
              slice(-2, 1, -2)]

    for i in range(N):
        for sl in slices:
            np_slice = X[i, sl]
            csr_slice = Xcsr[i, sl]
            assert_array_almost_equal(np_slice, csr_slice.toarray()[0])
            assert_(type(csr_slice) is csr_matrix)


@pytest.mark.filterwarnings("ignore:.*_matrix is being replaced:DeprecationWarning")
def test_csr_getrow():
    N = 10
    np.random.seed(0)
    X = np.random.random((N, N))
    X[X > 0.7] = 0
    Xcsr = csr_matrix(X)

    for i in range(N):
        arr_row = X[i:i + 1, :]
        csr_row = Xcsr.getrow(i)

        assert_array_almost_equal(arr_row, csr_row.toarray())
        assert_(type(csr_row) is csr_matrix)


@pytest.mark.filterwarnings("ignore:.*_matrix is being replaced:DeprecationWarning")
def test_csr_getcol():
    N = 10
    np.random.seed(0)
    X = np.random.random((N, N))
    X[X > 0.7] = 0
    Xcsr = csr_matrix(X)

    for i in range(N):
        arr_col = X[:, i:i + 1]
        csr_col = Xcsr.getcol(i)

        assert_array_almost_equal(arr_col, csr_col.toarray())
        assert_(type(csr_col) is csr_matrix)

@pytest.mark.parametrize("matrix_input, axis, expected_shape",
        [(csr_array([[1, 0, 0, 0], [0, 0, 0, 0], [0, 2, 3, 0]]), 0, (0, 4)),
         (csr_array([[1, 0, 0, 0], [0, 0, 0, 0], [0, 2, 3, 0]]), 1, (3, 0)),
         (csr_array([[1, 0, 0, 0], [0, 0, 0, 0], [0, 2, 3, 0]]), 'both', (0, 0)),
         (csr_array([[0, 1, 0, 0, 0], [0, 0, 0, 0, 0], [0, 0, 2, 3, 0]]), 0, (0, 5))])
def test_csr_empty_slices(matrix_input, axis, expected_shape):
    # see gh-11127 for related discussion
    slice_1 = matrix_input.toarray().shape[0] - 1
    slice_2 = slice_1
    slice_3 = slice_2 - 1

    if axis == 0:
        actual_shape_1 = matrix_input[slice_1:slice_2, :].toarray().shape
        actual_shape_2 = matrix_input[slice_1:slice_3, :].toarray().shape
    elif axis == 1:
        actual_shape_1 = matrix_input[:, slice_1:slice_2].toarray().shape
        actual_shape_2 = matrix_input[:, slice_1:slice_3].toarray().shape
    elif axis == 'both':
        actual_shape_1 = matrix_input[slice_1:slice_2, slice_1:slice_2].toarray().shape
        actual_shape_2 = matrix_input[slice_1:slice_3, slice_1:slice_3].toarray().shape

    assert actual_shape_1 == expected_shape
    assert actual_shape_1 == actual_shape_2


@pytest.mark.filterwarnings("ignore:.*_matrix is being replaced:DeprecationWarning")
def test_csr_bool_indexing():
    data = csr_array([[0, 1, 2], [3, 4, 5], [6, 7, 8]])
    list_indices1 = [False, True, False]
    array_indices1 = np.array(list_indices1)
    list_indices2 = [[False, True, False], [False, True, False], [False, True, False]]
    array_indices2 = np.array(list_indices2)
    list_indices3 = ([False, True, False], [False, True, False])
    array_indices3 = (np.array(list_indices3[0]), np.array(list_indices3[1]))
    slice_list1 = data[list_indices1].toarray()
    slice_array1 = data[array_indices1].toarray()
    slice_list2 = data[list_indices2]
    slice_array2 = data[array_indices2]
    slice_list3 = data[list_indices3]
    slice_array3 = data[array_indices3]
    assert (slice_list1 == slice_array1).all()
    assert (slice_list2 == slice_array2).all()
    assert (slice_list3 == slice_array3).all()


@pytest.mark.filterwarnings("ignore:.*_matrix is being replaced:DeprecationWarning")
@pytest.mark.xfail_on_32bit("Can't create large array for test")
@pytest.mark.timeout(2)  # only slow when broken (conversion to 2d index arrays)
@pytest.mark.parametrize("cls", [csr_matrix, csr_array, csc_matrix, csc_array])
def test_fancy_indexing_broadcasts_without_making_dense_2d(cls):
    # Fixes Issue gh-24339
    J = np.arange(100_000)
    I = J.reshape((100_000, 1))
    S = cls((100_000, 100_000))
    # checking nnz, but really testing indexing.
    assert S[I, J].nnz == 0  # 1D row array for columns -> broadcasts to 2D
    assert S[I, J.reshape(1, -1)].nnz == 0  # 2D row array as index for columns


@pytest.mark.filterwarnings("ignore:.*_matrix is being replaced:DeprecationWarning")
def test_csr_hstack_int64():
    """
    Tests if hstack properly promotes to indices and indptr arrays to np.int64
    when using np.int32 during concatenation would result in either array
    overflowing.
    """
    max_int32 = np.iinfo(np.int32).max

    # First case: indices would overflow with int32
    data = [1.0]
    row = np.array([0], dtype=np.int32)

    max_indices_1 = max_int32 - 1
    max_indices_2 = 3

    # Individual indices arrays are representable with int32
    col_1 = np.array([max_indices_1 - 1], dtype=np.int32)
    col_2 = np.array([max_indices_2 - 1], dtype=np.int32)

    X_1 = csr_array((data, (row, col_1)))
    X_2 = csr_array((data, (row, col_2)))

    assert max(max_indices_1 - 1, max_indices_2 - 1) < max_int32
    assert X_1.indices.dtype == X_1.indptr.dtype == np.int32
    assert X_2.indices.dtype == X_2.indptr.dtype == np.int32

    # ... but when concatenating their CSR matrices, the resulting indices
    # array can't be represented with int32 and must be promoted to int64.
    X_hs = hstack([X_1, X_2], format="csr")

    assert X_hs.indices.max() == max_indices_1 + max_indices_2 - 1
    assert max_indices_1 + max_indices_2 - 1 > max_int32
    assert X_hs.indices.dtype == X_hs.indptr.dtype == np.int64

    # Even if the matrices are empty, we must account for their size
    # contribution so that we may safely set the final elements.
    X_1_empty = csr_array(X_1.shape)
    X_2_empty = csr_array(X_2.shape)
    X_hs_empty = hstack([X_1_empty, X_2_empty], format="csr")

    assert X_hs_empty.shape == X_hs.shape
    assert X_hs_empty.indices.dtype == np.int64

    # Should be just small enough to stay in int32 after stack. Note that
    # we theoretically could support indices.max() == max_int32, but due to an
    # edge-case in the underlying sparsetools code
    # (namely the `coo_tocsr` routine),
    # we require that max(X_hs_32.shape) < max_int32 as well.
    # Hence we can only support max_int32 - 1.
    col_3 = np.array([max_int32 - max_indices_1 - 1], dtype=np.int32)
    X_3 = csr_array((data, (row, col_3)))
    X_hs_32 = hstack([X_1, X_3], format="csr")
    assert X_hs_32.indices.dtype == np.int32
    assert X_hs_32.indices.max() == max_int32 - 1


@pytest.mark.filterwarnings("ignore:.* is being repl:DeprecationWarning")
@pytest.mark.parametrize("cls", [csr_matrix, csr_array, csc_matrix, csc_array])
def test_mixed_index_dtype_int_indexing(cls):
    # https://github.com/scipy/scipy/issues/20182
    rng = np.random.default_rng(0)
    base_mtx = cls(sparse.random(50, 50, rng=rng, density=0.1))
    indptr_64bit = base_mtx.copy()
    indices_64bit = base_mtx.copy()
    indptr_64bit.indptr = base_mtx.indptr.astype(np.int64)
    indices_64bit.indices = base_mtx.indices.astype(np.int64)

    for mtx in [base_mtx, indptr_64bit, indices_64bit]:
        np.testing.assert_array_equal(
            mtx[[1,2], :].toarray(),
            base_mtx[[1, 2], :].toarray()
        )
        np.testing.assert_array_equal(
            mtx[:, [1, 2]].toarray(),
            base_mtx[:, [1, 2]].toarray()
        )


def test_broadcast_to():
    a = np.array([1, 0, 2])
    b = np.array([3])
    e = np.zeros((0,))
    res_a = csr_array(a)._broadcast_to((2,3))
    res_b = csr_array(b)._broadcast_to((4,))
    res_c = csr_array(b)._broadcast_to((2,4))
    res_d = csr_array(b)._broadcast_to((1,))
    res_e = csr_array(e)._broadcast_to((4,0))
    assert_array_equal(res_a.toarray(), np.broadcast_to(a, (2,3)))
    assert_array_equal(res_b.toarray(), np.broadcast_to(b, (4,)))
    assert_array_equal(res_c.toarray(), np.broadcast_to(b, (2,4)))
    assert_array_equal(res_d.toarray(), np.broadcast_to(b, (1,)))
    assert_array_equal(res_e.toarray(), np.broadcast_to(e, (4,0)))

    with pytest.raises(ValueError, match="cannot be broadcast"):
        csr_array([[1, 2, 0], [3, 0, 1]])._broadcast_to(shape=(2, 1))

    with pytest.raises(ValueError, match="cannot be broadcast"):
        csr_array([[0, 1, 2]])._broadcast_to(shape=(3, 2))

    with pytest.raises(ValueError, match="cannot be broadcast"):
        csr_array([0, 1, 2])._broadcast_to(shape=(3, 2))


@pytest.mark.thread_unsafe(reason="tracemalloc is thread_unsafe")
def test_set_arrayXarray_memory_dense():
    # Check copies of data made for setitem with arrayXarray index and sparse rhs
    A = csr_array((100, 100), dtype=np.int8)
    N = 30
    rhs = csr_array(np.ones((N, N), dtype=np.int8))
    index_N = np.arange(40, 40 + N)

    # scale max_bytes to 10x net gain to allow for copying and avoid spurious failures
    scale = 11
    # N x N x (8(int64) + 1(int8)) only indices and data change size
    exp_net_mem_chg = N * N * 9

    warn_msg = "Changing the sparsity structure"
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", warn_msg, sparse.SparseEfficiencyWarning)
        with assert_mem_gain_limit(scale * exp_net_mem_chg):
            A[index_N[:, None], index_N] = rhs


@pytest.mark.thread_unsafe(reason="tracemalloc is thread_unsafe")
def test_set_arrayXarray_memory_scalar():
    # Check copies of data made for setitem with arrayXarray index and scalar rhs
    A = csr_array((100, 100), dtype=np.int8)
    N = 30
    index_N = np.arange(40, 40 + N)

    # scale max_bytes to 10x net gain to allow for copying and avoid spurious failures
    scale = 9
    # N x N x (8(int64) + 1(int8)) only indices and data change size
    exp_net_mem_chg = N * N * 9

    warn_msg = "Changing the sparsity structure"
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", warn_msg, sparse.SparseEfficiencyWarning)
        with assert_mem_gain_limit(scale * exp_net_mem_chg):
            A[index_N[:, None], index_N] = 1


@pytest.mark.thread_unsafe(
    reason="monkeypatches np.empty, csr_row_index, and csr_column_index1"
)
def test_fancy_indexing_int32_overflow_promotes_to_int64(monkeypatch):
    # gh-19205: promote index arrays to int64 when output nnz exceeds int32 max
    # (2**31 - 1) instead of overflowing cumsum / csr_column_index1.
    from scipy.sparse import _compressed

    class _StopAllocation(Exception):
        pass

    n = 2**15  # 32_768
    m = 2**16  # 65_536; m * n == 2**31 == int32 max + 1
    int32_max = np.iinfo(np.int32).max

    data = np.zeros((3, n), dtype=np.int8)
    data[0, :] = 1
    data[1, :-1] = 1
    a_csr = csr_array(data)
    a_csc = csc_array(data.T)
    assert a_csr.indptr.dtype == a_csr.indices.dtype == np.int32
    assert a_csc.indptr.dtype == a_csc.indices.dtype == np.int32

    idx_exact = np.zeros(m, dtype=np.int64)
    idx_exact[-1] = 1  # (m - 1) * n + (n - 1) == 2**31 - 1
    idx_over = np.zeros(m, dtype=np.int64)  # 2**31 (wraps negative in int32)
    idx_wrap0 = np.zeros(2 * m, dtype=np.int32)  # 2**32 (wraps to 0 in int32)
    cases = [
        (idx_exact, int32_max, np.int32),
        (idx_over, int32_max + 1, np.int64),
        (idx_wrap0, 2**32, np.int64),
    ]

    # Major-axis boundary (CSR rows, CSC cols): verify both allocation and csr_row_index
    orig_empty = np.empty
    for idx, expected_nnz, expected_dtype in cases:
        for op in (lambda i=idx: a_csr[i, :], lambda i=idx: a_csc[:, i]):
            allocs = []
            arg_dtypes = []

            def spy_empty(shape, dtype=float, *args, **kwargs):
                if shape == expected_nnz:
                    allocs.append((int(shape), np.dtype(dtype)))
                    return orig_empty(0, dtype=dtype)
                return orig_empty(shape, dtype=dtype, *args, **kwargs)

            def spy_row_index(n_row, rows, Ap, Aj, Ax, Bj, Bx):
                arg_dtypes.extend(arr.dtype for arr in (rows, Ap, Aj, Bj))
                raise _StopAllocation()

            with monkeypatch.context() as mp:
                mp.setattr(np, "empty", spy_empty)
                mp.setattr(_compressed, "csr_row_index", spy_row_index)
                with pytest.raises(_StopAllocation):
                    op()
            assert allocs == [
                (expected_nnz, np.dtype(expected_dtype)),
                (expected_nnz, np.dtype(np.int8)),
            ]
            assert set(arg_dtypes) == {np.dtype(expected_dtype)}

    # Major-axis upper bound exceeds int32 max, but selected row is empty -> stays int32
    idx_empty = np.full(m, 2, dtype=np.int32)
    empty_major = a_csr[idx_empty, :]
    assert empty_major.indptr.dtype == empty_major.indices.dtype == np.int32
    assert empty_major.shape == (m, n)
    assert empty_major.nnz == 0

    # Minor-axis boundary: N <= nnz (CSR cols, CSC rows) and N > nnz (wide CSR cols)
    b_csr = csr_array(data.T)
    b_csc = csc_array(data)
    b_wide = csr_array(
        (np.ones(n, dtype=np.int8),
         np.zeros(n, dtype=np.int32),
         np.arange(n + 1, dtype=np.int32)),
        shape=(n, 2 * n),
    )
    minor_cases = [
        (op, expected_dtype)
        for idx, _, expected_dtype in cases
        for op in (lambda i=idx: b_csr[:, i], lambda i=idx: b_csc[i, :])
    ] + [(lambda: b_wide[:, idx_over], np.int64)]
    for op, expected_dtype in minor_cases:
        arg_dtypes = []

        def spy_col_index1(k, col_idx, M, N, indptr, indices, col_off, res_indptr):
            arg_dtypes.extend(
                a.dtype for a in (col_idx, indptr, indices, col_off, res_indptr)
            )
            raise _StopAllocation()

        with monkeypatch.context() as mp:
            mp.setattr(_compressed, "csr_column_index1", spy_col_index1)
            with pytest.raises(_StopAllocation):
                op()
        assert set(arg_dtypes) == {np.dtype(expected_dtype)}

    # Minor-axis upper bound exceeds int32 max, but selected col is empty -> stays int32
    empty_minor = b_csr[:, idx_empty]
    assert empty_minor.indptr.dtype == empty_minor.indices.dtype == np.int32
    assert empty_minor.shape == (n, m)
    assert empty_minor.nnz == 0

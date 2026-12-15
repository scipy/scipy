import operator
import sys
import platform
import warnings

import numpy as np
from numpy.testing import assert_array_almost_equal, assert_, assert_equal
from scipy.sparse import csr_matrix, csc_matrix, lil_array, csr_array, csc_array
from scipy.sparse import SparseEfficiencyWarning
from scipy._lib._testutils import assert_mem_gain_limit

import pytest

LINUX_INTEL = (sys.platform == 'linux') and (platform.machine() == 'x86_64')


@pytest.mark.filterwarnings("ignore:.*_matrix is being replaced:DeprecationWarning")
def test_csc_getrow():
    N = 10
    np.random.seed(0)
    X = np.random.random((N, N))
    X[X > 0.7] = 0
    Xcsc = csc_matrix(X)

    for i in range(N):
        arr_row = X[i:i + 1, :]
        csc_row = Xcsc.getrow(i)

        assert_array_almost_equal(arr_row, csc_row.toarray())
        assert_(type(csc_row) is csr_matrix)

@pytest.mark.filterwarnings("ignore:.*_matrix is being replaced:DeprecationWarning")
def test_csc_getcol():
    N = 10
    np.random.seed(0)
    X = np.random.random((N, N))
    X[X > 0.7] = 0
    Xcsc = csc_matrix(X)

    for i in range(N):
        arr_col = X[:, i:i + 1]
        csc_col = Xcsc.getcol(i)

        assert_array_almost_equal(arr_col, csc_col.toarray())
        assert_(type(csc_col) is csc_matrix)

@pytest.mark.parametrize("matrix_input, axis, expected_shape",
        [(csc_array([[1, 0], [0, 0], [0, 2]]), 0, (0, 2)),
         (csc_array([[1, 0], [0, 0], [0, 2]]), 1, (3, 0)),
         (csc_array([[1, 0], [0, 0], [0, 2]]), 'both', (0, 0)),
         (csc_array([[0, 1, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [0, 0, 2, 3, 0, 1]]),
          0, (0, 6))])
def test_csc_empty_slices(matrix_input, axis, expected_shape):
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


@pytest.mark.parametrize('ax', (-2, -1, 0, 1, None))
def test_argmax_overflow(ax):
    # See gh-13646: Windows integer overflow for large sparse matrices.
    dim = (100000, 100000)
    A = lil_array(dim)
    A[-2, -2] = 42
    A[-3, -3] = 0.1234
    A = csc_array(A)
    idx = A.argmax(axis=ax)

    if ax is None:
        # idx is a single flattened index
        # that we need to convert to a 2d index pair;
        # can't do this with np.unravel_index because
        # the dimensions are too large
        ii = idx % dim[0]
        jj = idx // dim[0]
    else:
        # idx is an array of size of A.shape[ax];
        # check the max index to make sure no overflows
        # we encountered
        assert np.count_nonzero(idx) == A.nnz
        ii, jj = np.max(idx), np.argmax(idx)

    assert A[ii, jj] == A[-2, -2]


@pytest.mark.skipif(not LINUX_INTEL, reason="avoid variations due to OS, see gh-23826")
@pytest.mark.timeout(2)  # only slow when broken (when spurious conversion occurs)
@pytest.mark.parametrize("op", (operator.ne, operator.lt, operator.gt,
                                operator.add, operator.sub, operator.mul,
                                # truediv, eq, ge, le make dense output so not tested
                                lambda x, y: x.minimum(y), lambda x, y: x.maximum(y)))
def test_compressed_rc_conversion_mixup(op):
    # see gh-23826 for related discussion
    num_minor_axis = np.iinfo(np.uint32).max + 1
    minor_axis_index = np.array([num_minor_axis - 1])
    major_axis_index = np.array([10])
    row_cols = (minor_axis_index, major_axis_index)
    col_rows = (major_axis_index, minor_axis_index)

    X = csc_array((np.array([10]), row_cols), shape=(num_minor_axis, 20))
    X_2 = X.copy()
    # causes timeout error upon large memory alloc only if conversion to CSR occurs
    op(X_2, X)

    Z = csr_array((np.array([10]), col_rows), shape=(20, num_minor_axis))
    Z_2 = Z.copy()
    # causes timeout error upon large memory alloc only if conversion to CSC occurs
    op(Z_2, Z)


@pytest.mark.thread_unsafe(reason="tracemalloc is thread_unsafe")
def test_set_arrayXarray_memory_dense():
    # Check copies of data made for setitem with arrayXarray index and sparse rhs
    A = csc_array((100, 100), dtype=np.int8)
    N = 30
    rhs = csc_array(np.ones((N, N), dtype=np.int8))
    index_N = np.arange(40, 40 + N)

    scale = 11
    # N x N x (8(int64) + 1(int8)) only indices and data change size
    exp_net_mem_chg = N * N * 9

    warn_msg = "Changing the sparsity structure"
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", warn_msg, SparseEfficiencyWarning)
        with assert_mem_gain_limit(scale * exp_net_mem_chg):
            A[index_N[:, None], index_N] = rhs


@pytest.mark.thread_unsafe(reason="tracemalloc is thread_unsafe")
def test_set_arrayXarray_memory_scalar():
    # Check copies of data made for setitem with arrayXarray index and scalar rhs
    A = csc_array((100, 100), dtype=np.int8)
    N = 30
    index_N = np.arange(40, 40 + N)

    scale = 9
    # N x N x (8(int64) + 1(int8)) only indices and data change size
    exp_net_mem_chg = N * N * 9

    warn_msg = "Changing the sparsity structure"
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", warn_msg, SparseEfficiencyWarning)
        with assert_mem_gain_limit(scale * exp_net_mem_chg):
            A[index_N[:, None], index_N] = 1


@pytest.mark.parametrize("cls", [csc_array, csr_array])
def test_binopt_large_minor_noncanonical(cls):
    # gh-19984: large minor-axis non-canonical binops must match small-axis path
    pos = np.array([3, 20_000, 50_000, 99_999])

    def make(data, ind, indptr, n):
        n_major = len(indptr) - 1
        shape = (n, n_major) if cls is csc_array else (n_major, n)
        return cls((data, pos[ind] if n > 4 else ind, indptr), shape=shape)

    # unsorted order-sensitive dups (1e16 - 1e16 + 1 == 1), cancelling dups,
    # -0.0, NaN, empty row, complex, and int8 + int64 upcasting
    a = ([1e16, 2.0, -1e16, 4.0, 1.0, 5.0, -5.0, np.nan, -0.0],
         [1, 0, 1, 3, 1, 2, 2, 0, 3], [0, 7, 7, 9])
    b = ([-0.0, 3.0, 1.0, 7.0, 1.0, 0.0],
         [1, 3, 0, 2, 0, 3], [0, 3, 4, 6])
    c = (np.int8([100, 100, 5]), [2, 2, 0], [0, 3])
    d = (np.int64([1, 2]), [2, 1], [0, 2])
    z1 = (np.complex128([1 + 2j, -1 - 2j, 3 - 4j]), [1, 1, 0], [0, 3])
    z2 = (np.complex128([2 + 1j, 0j]), [0, 1], [0, 2])
    for x, y, ops in [
        (a, b, ["__add__", "__sub__", "__ne__", "__lt__", "__gt__",
                "__truediv__", "multiply", "maximum", "minimum"]),
        (b, a, ["__add__", "__sub__", "__ne__", "__lt__", "__gt__",
                "__truediv__", "multiply", "maximum", "minimum"]),
        (a, a, ["__add__", "__sub__", "multiply", "maximum"]),
        (c, d, ["__add__", "__sub__", "__ne__", "__lt__", "multiply", "maximum"]),
        (z1, z2, ["__add__", "__sub__", "__ne__", "multiply"]),
    ]:
        for op in ops:
            expected = getattr(make(*x, 4), op)(make(*y, 4))
            res = getattr(make(*x, 100_000), op)(make(*y, 100_000))
            if op == "__truediv__":
                idx = np.concatenate([pos + 100_000 * r for r in range(len(x[2]) - 1)])
                res = (res.T if cls is csc_array else res).ravel()[idx]
                expected = (expected.T if cls is csc_array else expected).ravel()
            else:
                expected.sort_indices()
                res.sort_indices()
                assert_equal(res.indptr, expected.indptr)
                assert_equal(res.indices, pos[expected.indices])
                expected, res = expected.data, res.data
            assert res.dtype == expected.dtype
            assert res.tobytes() == expected.tobytes()


@pytest.mark.xfail_on_32bit("Can't create large array for test")
def test_binopt_huge_minor_noncanonical():
    # gh-19984: must not allocate O(minor) memory for huge minor axis
    n = 2**62
    for cls, shape in [(csc_array, (n, 1)), (csr_array, (1, n)), (csr_array, (n,))]:
        X = cls(([1.0, 2.0, 4.0], [n - 1, 0, n - 1], [0, 3]), shape=shape)
        Y = cls(([3.0, -2.0], [5, 0], [0, 2]), shape=shape)
        res = X + Y
        res.sort_indices()
        assert_equal((res.indices, res.data), ([5, n - 1], [3.0, 5.0]))

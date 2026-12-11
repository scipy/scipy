import operator
import sys
import platform

import numpy as np
from numpy.testing import assert_array_almost_equal, assert_, assert_equal
from scipy.sparse import csr_matrix, csc_matrix, lil_array, csr_array, csc_array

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


@pytest.mark.parametrize("cls", [csc_array, csr_array])
def test_binopt_large_minor_noncanonical(cls):
    # gh-19984: results for a large minor axis must match a small one bit for bit
    pos = np.array([3, 20_000, 50_000, 99_999])
    def make(data, ind, n):
        shape = (n, 1) if cls is csc_array else (1, n)
        X = cls((data, pos[ind] if n > 4 else ind, [0, len(ind)]), shape=shape)
        for arr in (X.indptr, X.indices, X.data):
            arr.flags.writeable = False
        return X
    # unsorted duplicates (1e16 - 1e16 + 1 == 1), -0.0 and int8 + int64 upcasting
    a = ([1e16, 2.0, -1e16, 4.0, 1.0] + [0.0] * 59, [1, 0, 1, 3, 1] + [2] * 59)
    b = ([-0.0, 3.0, 1.0], [1, 3, 0])
    c, d = (np.int8([100, 100, 5]), [2, 2, 0]), (np.int64([1, 2]), [2, 1])
    for x, y in [(a, b), (b, a), (a, a), (c, d), (d, c)]:
        for op in ["__add__", "__sub__", "__ne__", "__lt__", "__truediv__",
                   "multiply", "maximum"]:
            expected = getattr(make(*x, 4), op)(make(*y, 4))
            res = getattr(make(*x, 100_000), op)(make(*y, 100_000))
            if op == "__truediv__":  # dense result
                expected, res = expected.ravel(), res.ravel()[pos]
            else:
                assert_equal(res.indices, pos[expected.indices])
                expected, res = expected.data, res.data
            assert res.dtype == expected.dtype
            assert res.tobytes() == expected.tobytes()
    # the canonical format check must not be cached on the inputs
    A = make([1.0, 2.0], [0, 1], 100_000)
    A + A
    A.indices = A.indices[[0, 0]]
    assert not A.has_canonical_format


@pytest.mark.xfail_on_32bit("Can't create large array for test")
def test_binopt_huge_minor_noncanonical():
    # this used to allocate O(minor) memory, which fails for 2**62
    n = 2**62
    for cls, shape in [(csc_array, (n, 1)), (csr_array, (n,))]:
        X = cls(([1.0, 2.0, 4.0], [n - 1, 0, n - 1], [0, 3]), shape=shape)
        res = X + cls(([3.0], [5], [0, 1]), shape=shape)
        res.sort_indices()
        assert_equal((res.indices, res.data), ([0, 5, n - 1], [2.0, 3.0, 5.0]))

import sys
import os
import gc
import threading

import numpy as np
from numpy.testing import assert_equal, assert_allclose
from scipy.sparse import (_sparsetools, coo_array, csr_array, csc_array,
                          bsr_array, dia_array)
from scipy.sparse._sputils import supported_dtypes
from scipy._lib._testutils import check_free_memory, IS_WASM

import pytest
from pytest import raises as assert_raises


def int_to_int8(n):
    """
    Wrap an integer to the interval [-128, 127].
    """
    return (n + 128) % 256 - 128


def test_exception():
    assert_raises(MemoryError, _sparsetools.test_throw_error)


@pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
def test_threads():
    # Smoke test for parallel threaded execution; doesn't actually
    # check that code runs in parallel, but just that it produces
    # expected results.
    nthreads = 10
    niter = 100

    n = 20
    a = csr_array(np.ones([n, n]))
    bres = []

    class Worker(threading.Thread):
        def run(self):
            b = a.copy()
            for j in range(niter):
                _sparsetools.csr_plus_csr(n, n,
                                          a.indptr, a.indices, a.data,
                                          a.indptr, a.indices, a.data,
                                          b.indptr, b.indices, b.data)
            bres.append(b)

    threads = [Worker() for _ in range(nthreads)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()

    for b in bres:
        assert np.all(b.toarray() == 2)


def test_regression_std_vector_dtypes():
    # Regression test for gh-3780, checking the std::vector typemaps
    # in sparsetools.cxx are complete.
    for dtype in supported_dtypes:
        ad = np.array([[1, 2], [3, 4]]).astype(dtype)
        a = csr_array(ad, dtype=dtype)

        # a[:,:1] uses functions with std::vector typemaps, and should not fail
        assert_equal(a[:, :1].toarray(), ad[:, :1])


@pytest.mark.slow
@pytest.mark.xfail_on_32bit("Can't create large array for test")
def test_nnz_overflow():
    # Regression test for gh-7230 / gh-7871, checking that coo_toarray
    # with nnz > int32max doesn't overflow.
    nnz = np.iinfo(np.int32).max + 1
    # Ensure ~20 GB of RAM is free to run this test.
    check_free_memory((4 + 4 + 1) * nnz / 1e6 + 0.5)

    # Use nnz duplicate entries to keep the dense version small.
    row = np.zeros(nnz, dtype=np.int32)
    col = np.zeros(nnz, dtype=np.int32)
    data = np.zeros(nnz, dtype=np.int8)
    data[-1] = 4
    s = coo_array((data, (row, col)), shape=(1, 1), copy=False)
    # Sums nnz duplicates to produce a 1x1 array containing 4.
    d = s.toarray()

    assert_allclose(d, [[4]])


@pytest.mark.skipif(
    not (sys.platform.startswith('linux') and np.dtype(np.intp).itemsize >= 8),
    reason="test requires 64-bit Linux"
)
class TestInt32Overflow:
    """
    Some of the sparsetools routines use dense 2D matrices whose
    total size is not bounded by the nnz of the sparse matrix. These
    routines used to suffer from int32 wraparounds; here, we try to
    check that the wraparounds don't occur any more.
    """
    # choose n large enough
    n = 50000

    def setup_method(self):
        assert self.n**2 > np.iinfo(np.int32).max

        # check there's enough memory even if everything is run at the
        # same time
        try:
            parallel_count = int(os.environ.get('PYTEST_XDIST_WORKER_COUNT', '1'))
        except ValueError:
            parallel_count = np.inf

        check_free_memory(3000 * parallel_count)

    def teardown_method(self):
        gc.collect()

    @pytest.mark.fail_slow(2)  # keep in fast set, only non-slow test
    def test_coo_toarray(self):
        # Check *_toarray routines (cf. gh-2179)
        #
        # All of them in the end call coo_array.toarray

        n = self.n

        i = np.array([0, n-1])
        j = np.array([0, n-1])
        data = np.array([1, 2], dtype=np.int8)
        m = coo_array((data, (i, j)))

        r = m.toarray()
        assert_equal(r[0,0], 1)
        assert_equal(r[-1,-1], 2)
        del r
        gc.collect()

    @pytest.mark.slow
    def test_matvecs(self):
        # Check *_matvecs routines
        n = self.n

        i = np.array([0, n-1])
        j = np.array([0, n-1])
        data = np.array([1, 2], dtype=np.int8)
        m = coo_array((data, (i, j)))

        b = np.ones((n, n), dtype=np.int8)
        for sptype in (csr_array, csc_array, bsr_array):
            m2 = sptype(m)
            r = m2.dot(b)
            assert_equal(r[0,0], 1)
            assert_equal(r[-1,-1], 2)
            del r
            gc.collect()

        del b
        gc.collect()

    @pytest.mark.slow
    def test_dia_matvec(self):
        # Check: huge dia_array _matvec
        n = self.n
        data = np.ones((n, n), dtype=np.int8)
        offsets = np.arange(n)
        m = dia_array((data, offsets), shape=(n, n))
        v = np.ones(m.shape[1], dtype=np.int8)
        r = m.dot(v)
        assert_equal(r[0], int_to_int8(n))
        del data, offsets, m, v, r
        gc.collect()

    _bsr_ops = [pytest.param("matmat", marks=pytest.mark.xslow),
                pytest.param("matvecs", marks=pytest.mark.xslow),
                "matvec",
                "diagonal",
                "sort_indices",
                pytest.param("transpose", marks=pytest.mark.xslow)]

    @pytest.mark.slow
    @pytest.mark.parametrize("op", _bsr_ops)
    def test_bsr_1_block(self, op):
        # Check: huge bsr_array (1-block)
        #
        # The point here is that indices inside a block may overflow.

        def get_matrix():
            n = self.n
            data = np.ones((1, n, n), dtype=np.int8)
            indptr = np.array([0, 1], dtype=np.int32)
            indices = np.array([0], dtype=np.int32)
            m = bsr_array((data, indices, indptr), blocksize=(n, n), copy=False)
            del data, indptr, indices
            return m

        gc.collect()
        try:
            getattr(self, "_check_bsr_" + op)(get_matrix)
        finally:
            gc.collect()

    @pytest.mark.slow
    @pytest.mark.parametrize("op", _bsr_ops)
    def test_bsr_n_block(self, op):
        # Check: huge bsr_array (n-block)
        #
        # The point here is that while indices within a block don't
        # overflow, accumulators across many block may.

        def get_matrix():
            n = self.n
            data = np.ones((n, n, 1), dtype=np.int8)
            indptr = np.array([0, n], dtype=np.int32)
            indices = np.arange(n, dtype=np.int32)
            m = bsr_array((data, indices, indptr), blocksize=(n, 1), copy=False)
            del data, indptr, indices
            return m

        gc.collect()
        try:
            getattr(self, "_check_bsr_" + op)(get_matrix)
        finally:
            gc.collect()

    def _check_bsr_matvecs(self, m):  # skip name check
        m = m()
        n = self.n

        # _matvecs
        r = m.dot(np.ones((n, 2), dtype=np.int8))
        assert_equal(r[0, 0], int_to_int8(n))

    def _check_bsr_matvec(self, m):  # skip name check
        m = m()
        n = self.n

        # _matvec
        r = m.dot(np.ones((n,), dtype=np.int8))
        assert_equal(r[0], int_to_int8(n))

    def _check_bsr_diagonal(self, m):  # skip name check
        m = m()
        n = self.n

        # _diagonal
        r = m.diagonal()
        assert_equal(r, np.ones(n))

    def _check_bsr_sort_indices(self, m):  # skip name check
        # _sort_indices
        m = m()
        m.sort_indices()

    def _check_bsr_transpose(self, m):  # skip name check
        # _transpose
        m = m()
        m.transpose()

    def _check_bsr_matmat(self, m):  # skip name check
        m = m()
        n = self.n

        # _bsr_matmat
        m2 = bsr_array(np.ones((n, 2), dtype=np.int8), blocksize=(m.blocksize[1], 2))
        m.dot(m2)  # shouldn't SIGSEGV
        del m2

        # _bsr_matmat
        m2 = bsr_array(np.ones((2, n), dtype=np.int8), blocksize=(2, m.blocksize[0]))
        m2.dot(m)  # shouldn't SIGSEGV


@pytest.mark.skip(reason="64-bit indices in sparse matrices not available")
def test_csr_matmat_int64_overflow():
    n = 3037000500
    assert n**2 > np.iinfo(np.int64).max

    # the test would take crazy amounts of memory
    check_free_memory(n * (8*2 + 1) * 3 / 1e6)

    # int64 overflow
    data = np.ones((n,), dtype=np.int8)
    indptr = np.arange(n+1, dtype=np.int64)
    indices = np.zeros(n, dtype=np.int64)
    a = csr_array((data, indices, indptr))
    b = a.T

    assert_raises(RuntimeError, a.dot, b)


def test_upcast():
    a0 = csr_array([[np.pi, np.pi*1j], [3, 4]], dtype=complex)
    b0 = np.array([256+1j, 2**32], dtype=complex)

    for a_dtype in supported_dtypes:
        for b_dtype in supported_dtypes:
            msg = f"({a_dtype!r}, {b_dtype!r})"

            if np.issubdtype(a_dtype, np.complexfloating):
                a = a0.copy().astype(a_dtype)
            else:
                a = a0.real.copy().astype(a_dtype)

            if np.issubdtype(b_dtype, np.complexfloating):
                b = b0.copy().astype(b_dtype)
            else:
                with np.errstate(invalid="ignore"):
                    # Casting a large value (2**32) to int8 causes a warning
                    b = b0.real.copy().astype(b_dtype)

            if not (a_dtype == np.bool_ and b_dtype == np.bool_):
                c = np.zeros((2,), dtype=np.bool_)
                assert_raises(ValueError, _sparsetools.csr_matvec,
                              2, 2, a.indptr, a.indices, a.data, b, c)

            if ((np.issubdtype(a_dtype, np.complexfloating) and
                 not np.issubdtype(b_dtype, np.complexfloating)) or
                (not np.issubdtype(a_dtype, np.complexfloating) and
                 np.issubdtype(b_dtype, np.complexfloating))):
                c = np.zeros((2,), dtype=np.float64)
                assert_raises(ValueError, _sparsetools.csr_matvec,
                              2, 2, a.indptr, a.indices, a.data, b, c)

            c = np.zeros((2,), dtype=np.result_type(a_dtype, b_dtype))
            _sparsetools.csr_matvec(2, 2, a.indptr, a.indices, a.data, b, c)
            assert_allclose(c, np.dot(a.toarray(), b), err_msg=msg)


def test_endianness():
    d = np.ones((3,4))
    offsets = [-1,0,1]

    a = dia_array((d.astype('<f8'), offsets), (4, 4))
    b = dia_array((d.astype('>f8'), offsets), (4, 4))
    v = np.arange(4)

    assert_allclose(a.dot(v), [1, 3, 6, 5])
    assert_allclose(b.dot(v), [1, 3, 6, 5])


def test_large_shape_scalars_int32_indices():
    # Regression test for gh-20311: sparsetools shape/size scalars must not be
    # constrained to int32 when index arrays have dtype int32.
    big = 2**33

    # COO: coo_tocsr and coo_todense
    row = np.zeros(3, dtype=np.int32)
    col = np.array([0, 1, 2], dtype=np.int32)
    data = np.array([3.0, 4.0, 5.0])
    indptr = np.empty(2, dtype=np.int32)
    indices = np.empty(3, dtype=np.int32)
    out_data = np.empty(3, dtype=np.float64)
    _sparsetools.coo_tocsr(1, big, 3, row, col, data, indptr, indices, out_data)
    assert_equal(indptr, [0, 3])
    assert_equal(indices, [0, 1, 2])
    assert_equal(out_data, [3.0, 4.0, 5.0])

    empty_i32 = np.empty(0, dtype=np.int32)
    empty_f64 = np.empty(0, dtype=np.float64)
    _sparsetools.coo_todense(0, big, 0, empty_i32, empty_i32, empty_f64, empty_f64, 0)
    _sparsetools.coo_todense(big, 0, 0, empty_i32, empty_i32, empty_f64, empty_f64, 1)

    # CSR high-level operations with int32 index arrays and shape > int32max
    a = csr_array([[1.0, 2.0]])
    a.resize((1, big))
    assert a.indptr.dtype == np.int32
    assert a.indices.dtype == np.int32
    assert_equal((a + a).data, [2.0, 4.0])
    assert_equal(a.diagonal(), [1.0])
    assert_equal(a.diagonal(k=1), [2.0])
    assert_equal(a.diagonal(k=big - 1), [0.0])
    a.eliminate_zeros()
    a.sum_duplicates()
    assert a[0, 0] == 1.0
    assert a[0, 1] == 2.0
    assert a[0, big - 1] == 0.0
    assert_equal(a[:, :2].toarray(), [[1.0, 2.0]])
    assert_equal(a[:, 1:big].data, [2.0])
    assert_equal(a[[0, 0, 0], [0, 1, -1]], [1.0, 2.0, 0.0])
    a[0, 1] = 5.0
    assert a[0, 1] == 5.0

    # Zero-row CSR with large column dimension
    zero_indptr = np.zeros(1, dtype=np.int32)
    zero_rows = csr_array((empty_f64, empty_i32, zero_indptr), shape=(0, big))
    assert zero_rows.indptr.dtype == np.int32
    assert (zero_rows + zero_rows).shape == (0, big)
    zero_left = csr_array((empty_f64, empty_i32, zero_indptr), shape=(0, 1))
    assert (zero_left @ a).shape == (0, big)
    if np.dtype(np.intp).itemsize >= 8:
        assert zero_rows.toarray().shape == (0, big)

    # Direct CSR sparsetools calls with int32 index arrays
    _sparsetools.csr_todense(
        0, big, zero_indptr, empty_i32, empty_f64, empty_f64
    )
    assert _sparsetools.csr_count_blocks(1, big, 1, big, a.indptr, a.indices) == 1
    assert _sparsetools.csr_matmat_maxnnz(
        0, big, zero_indptr, empty_i32, a.indptr, a.indices
    ) == 0
    out_cp = np.empty(1, dtype=np.int32)
    _sparsetools.csr_matmat(
        0, big, zero_indptr, empty_i32, empty_f64,
        a.indptr, a.indices, a.data, out_cp, empty_i32, empty_f64,
    )
    assert_equal(out_cp, [0])
    _sparsetools.csr_tobsr(
        0, big, 1, big, zero_indptr, empty_i32, empty_f64,
        out_cp, empty_i32, empty_f64,
    )
    assert_equal(out_cp, [0])

    y = np.zeros(1)
    _sparsetools.csr_matvec(
        1, big, a.indptr, a.indices, a.data, np.array([10.0, 20.0]), y
    )
    assert_equal(y, [110.0])

    y2 = np.zeros((1, 2))
    _sparsetools.csr_matvecs(
        1, big, 2, a.indptr, a.indices, a.data,
        np.array([[1.0, 2.0], [3.0, 4.0]]).ravel(), y2.ravel(),
    )
    assert_equal(y2, [[16.0, 22.0]])

    scaled = a.data.copy()
    _sparsetools.csr_scale_rows(1, big, a.indptr, a.indices, scaled, np.array([2.0]))
    assert_equal(scaled, [2.0, 10.0])
    _sparsetools.csr_scale_columns(
        1, big, a.indptr, a.indices, scaled, np.array([3.0, 4.0])
    )
    assert_equal(scaled, [6.0, 40.0])

    out_j = np.empty(2, dtype=np.int32)
    out_x = np.empty(2, dtype=np.float64)
    _sparsetools.csr_row_slice(0, 1, big, a.indptr, a.indices, a.data, out_j, out_x)
    assert_equal(out_j, [0, 1])
    assert_equal(out_x, [1.0, 5.0])

    # CSC matvec / matvecs with large n_row
    y_csc = np.zeros(2)
    _sparsetools.csc_matvec(
        big, 1, np.array([0, 2], dtype=np.int32), np.array([0, 1], dtype=np.int32),
        np.array([2.0, 3.0]), np.array([4.0]), y_csc,
    )
    assert_equal(y_csc, [8.0, 12.0])

    y_csc2 = np.zeros((2, 2))
    _sparsetools.csc_matvecs(
        big, 1, 2, np.array([0, 2], dtype=np.int32), np.array([0, 1], dtype=np.int32),
        np.array([2.0, 3.0]), np.array([4.0, 5.0]), y_csc2.ravel(),
    )
    assert_equal(y_csc2, [[8.0, 10.0], [12.0, 15.0]])

    # BSR high-level and direct calls with int32 indices
    b = bsr_array(np.array([[1.0, 2.0], [3.0, 4.0]]), blocksize=(2, 2))
    b.resize((2, 2 * big))
    assert b.indptr.dtype == np.int32
    assert b.indices.dtype == np.int32
    assert_equal((b + b).data, [[[2.0, 4.0], [6.0, 8.0]]])
    assert_equal(b.diagonal(), [1.0, 4.0])
    assert_equal(b.diagonal(k=big), [0.0, 0.0])
    y_bsr = np.zeros(2)
    _sparsetools.bsr_matvec(
        1, big, 2, 2, b.indptr, b.indices, b.data.ravel(), np.array([1.0, 2.0]), y_bsr
    )
    assert_equal(y_bsr, [5.0, 11.0])

    y_bsr2 = np.zeros((2, 2))
    _sparsetools.bsr_matvecs(
        1, big, 2, 2, 2, b.indptr, b.indices, b.data.ravel(),
        np.array([[1.0, 2.0], [3.0, 4.0]]).ravel(), y_bsr2.ravel(),
    )
    assert_equal(y_bsr2, [[7.0, 10.0], [15.0, 22.0]])

    bsr_csr_p = np.empty(3, dtype=np.int32)
    bsr_csr_j = np.empty(4, dtype=np.int32)
    bsr_csr_x = np.empty(4, dtype=np.float64)
    _sparsetools.bsr_tocsr(
        1, big, 2, 2, b.indptr, b.indices, b.data.ravel(),
        bsr_csr_p, bsr_csr_j, bsr_csr_x,
    )
    assert_equal(bsr_csr_p, [0, 2, 4])
    assert_equal(bsr_csr_j, [0, 1, 0, 1])
    assert_equal(bsr_csr_x, [1.0, 2.0, 3.0, 4.0])

    _sparsetools.bsr_matmat(
        0, 0, big, 2, 2, 2, zero_indptr, empty_i32, empty_f64,
        b.indptr, b.indices, b.data.ravel(), out_cp, empty_i32, empty_f64,
    )
    assert_equal(out_cp, [0])

    # DIA matmat, matvec, matvecs, and tocsr with int32 offsets
    d1 = dia_array(
        (np.array([[2.0, 3.0]]), np.array([0], dtype=np.int32)), shape=(2, 2)
    )
    d1.resize((2, big))
    d2 = dia_array(
        (np.array([[4.0, 5.0]]), np.array([0], dtype=np.int32)), shape=(2, 2)
    )
    d2.resize((big, 2))
    assert d1.offsets.dtype == np.int32
    assert_equal((d1 @ d2).toarray(), [[8.0, 0.0], [0.0, 15.0]])

    y_dia = np.zeros(2)
    _sparsetools.dia_matvec(
        2, big, 1, 2, d1.offsets, d1.data.ravel(), np.array([10.0, 20.0]), y_dia
    )
    assert_equal(y_dia, [20.0, 60.0])

    y_dia2 = np.zeros((2, 2))
    _sparsetools.dia_matvecs(
        2, big, 1, 2, d1.offsets, d1.data.ravel(), 2,
        np.array([[1.0, 2.0], [3.0, 4.0]]).ravel(), y_dia2.ravel(),
    )
    assert_equal(y_dia2, [[2.0, 4.0], [9.0, 12.0]])

    csr_d = np.empty(2)
    csr_j = np.empty(2, dtype=np.int32)
    csr_p = np.empty(3, dtype=np.int32)
    nnz_dia = _sparsetools.dia_tocsr(
        2, big, 1, 2, d1.offsets, d1.data.ravel(), np.array([0], dtype=np.int32),
        csr_d, csr_j, csr_p,
    )
    assert nnz_dia == 2
    assert_equal(csr_p, [0, 1, 2])
    assert_equal(csr_j, [0, 1])
    assert_equal(csr_d, [2.0, 3.0])

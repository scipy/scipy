from functools import partial
import gc
import queue
import sys
import threading
import warnings

import numpy as np
from numpy import array, finfo, arange, eye, all, unique, ones, dot
from numpy.testing import (
        assert_array_almost_equal, assert_almost_equal,
        assert_equal, assert_array_equal, assert_, assert_allclose)
import pytest
from pytest import raises as assert_raises, warns as assert_warns

import scipy.linalg
from scipy.linalg import norm, inv
from scipy.sparse import (dia_array, diags_array, SparseEfficiencyWarning, csc_array,
        csr_array, eye_array, issparse, dok_array, lil_array, bsr_array,
        coo_array, random_array, tril, triu, kron)
from scipy.sparse.linalg import SuperLU
from scipy.sparse.linalg._dsolve import (spsolve, splu, spilu,
        _superlu, spsolve_triangular, factorized,
        is_sptriangular, spbandwidth)
import scipy.sparse

from scipy._lib._testutils import check_free_memory, IS_WASM, _run_concurrent_barrier


# sksparse.umfpack is not a SciPy dependency but it is optionally used in
# dsolve, so check whether it's available
try:
    from sksparse.umfpack import (
        UMFPACKOutOfMemoryError,
        UMFPACKSingularMatrixError,
        UMFPACKSingularMatrixWarning,
    )
    has_umfpack = True
except ImportError:
    has_umfpack = False


def toarray(a):
    if issparse(a):
        return a.toarray()
    else:
        return a


def setup_bug_8278():
    N = 2 ** 6
    h = 1/N
    Ah1D = diags_array([-1, 2, -1], offsets=[-1, 0, 1], shape=(N-1, N-1))/(h**2)
    eyeN = eye_array(N - 1)
    A = (kron(eyeN, kron(eyeN, Ah1D))
         + kron(eyeN, kron(Ah1D, eyeN))
         + kron(Ah1D, kron(eyeN, eyeN)))
    b = np.random.rand((N-1)**3)
    return A, b


class TestFactorized:
    def setup_method(self):
        n = 5
        d = arange(n) + 1
        self.n = n
        self.A = dia_array(((d, 2*d, d[::-1]), (-3, 0, 5)), shape=(n,n)).tocsc()

    def _check_singular(self, use_umfpack=False):
        A = csc_array((5,5), dtype='d')
        b = ones(5)
        assert_array_almost_equal(0. * b, factorized(A, use_umfpack)(b))

    def _check_non_singular(self, use_umfpack=False):
        # Make a diagonal dominant, to make sure it is not singular
        n = 5
        rng = np.random.default_rng(14332)
        a = csc_array(rng.random((n, n)))
        b = ones(n)

        expected = splu(a).solve(b)
        assert_array_almost_equal(factorized(a, use_umfpack)(b), expected)

    def test_singular_without_umfpack(self):
        with assert_raises(RuntimeError, match="Factor is exactly singular"):
            self._check_singular(use_umfpack=False)

    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    def test_singular_with_umfpack(self):
        # NOTE umf_factor (called by factorized) will warn with
        # UMFPACKSingularMatrixWarning, but then the solve will raise
        # UMFPACKSingularMatrixError for an exactly singular matrix.
        #   * SuperLU raises a RuntimeError on factorization.
        #   * scipy.linalg.lu(A) does not raise or warn
        #   * scipy.linalg.solve(A, b) raises a LinAlgError on solve.
        # Returning the factors is helpful for debugging, so keep the current
        # behavior for now... but might want to filter within dsolve so only
        # one of these is raised?
        with assert_warns(UMFPACKSingularMatrixWarning, match="Matrix is singular"):
            with assert_raises(
                UMFPACKSingularMatrixError,
                match="indefinite or singular to working precision"
            ):
                self._check_singular(use_umfpack=True)

    def test_non_singular_without_umfpack(self):
        self._check_non_singular(use_umfpack=False)

    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    def test_non_singular_with_umfpack(self):
        self._check_non_singular(use_umfpack=True)

    def test_cannot_factorize_nonsquare_matrix_without_umfpack(self):
        msg = "can only factor square matrices"
        with assert_raises(ValueError, match=msg):
            factorized(self.A[:, :4], use_umfpack=False)

    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    def test_factorizes_nonsquare_matrix_with_umfpack(self):
        # does not raise
        factorized(self.A[:,:4], use_umfpack=True)

    def test_call_with_incorrectly_sized_matrix_without_umfpack(self):
        solve = factorized(self.A, use_umfpack=False)

        rng = np.random.default_rng(230498)
        b = rng.random(4)
        B = rng.random((4, 3))
        BB = rng.random((self.n, 3, 9))

        with assert_raises(ValueError, match="is of incompatible size"):
            solve(b)
        with assert_raises(ValueError, match="is of incompatible size"):
            solve(B)
        with assert_raises(ValueError,
                           match="object too deep for desired array"):
            solve(BB)

    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    def test_call_with_incorrectly_sized_matrix_with_umfpack(self):
        solve = factorized(self.A, use_umfpack=True)

        rng = np.random.default_rng(643095823)
        b = rng.random(4)
        B = rng.random((4, 3))
        BB = rng.random((self.n, 3, 9))

        msg = "Right-hand side b must have the same number of rows as A"
        with assert_raises(ValueError, match=msg):
            solve(b)
        with assert_raises(ValueError, match=msg):
            solve(B)
        with assert_raises(ValueError, match="b must be a 1D or 2D array"):
            solve(BB)

    def test_call_with_cast_to_complex_without_umfpack(self):
        solve = factorized(self.A, use_umfpack=False)
        rng = np.random.default_rng(23454)
        b = rng.random(5)
        for t in [np.complex64, np.complex128]:
            with assert_raises(TypeError, match="Cannot cast array data"):
                solve(b.astype(t))

    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    def test_call_with_cast_to_complex_with_umfpack(self):
        solve = factorized(self.A, use_umfpack=True)
        rng = np.random.default_rng(23454)
        b = rng.random(5)
        for t in [np.complex64, np.complex128]:
            with assert_raises(TypeError, match="Cannot safely cast"):
                solve(b.astype(t))

    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    @pytest.mark.parametrize("func", ["factorized", "spsolve"])
    def test_unsorted_indices(self, func):
        # UMFPACK requires sorted indices; unsorted input must still work
        unsorted_inds = np.array([2, 0, 1, 0])
        data = np.array([10, 16, 5, 0.4])
        indptr = np.array([0, 1, 2, 4])
        A = csc_array((data, unsorted_inds, indptr), (3, 3))
        b = ones(3)
        expected = splu(A.copy()).solve(b)

        assert not A.has_sorted_indices
        if func == "factorized":
            x = factorized(A, use_umfpack=True)(b)
        else:
            x = spsolve(A, b, use_umfpack=True)
        assert_array_almost_equal(x, expected)

    @pytest.mark.slow
    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    def test_bug_8278(self):
        A, b = setup_bug_8278()
        A = A.tocsc()
        assert A.indices.dtype == np.int32
        with pytest.raises(UMFPACKOutOfMemoryError):
            factorized(A, use_umfpack=True)

        # The documented workaround: int64 indices make UMFPACK succeed.
        check_free_memory(8000)
        A.indptr = A.indptr.astype(np.int64)
        A.indices = A.indices.astype(np.int64)
        x = factorized(A, use_umfpack=True)(b)
        assert_array_almost_equal(A @ x, b)


def test_public_names():
    # deprecated, but still public until they are removed
    import scipy.sparse.linalg as sla
    for name in ("use_solver", "MatrixRankWarning"):
        assert name in sla.__all__
        assert hasattr(sla, name)


@pytest.mark.thread_unsafe(reason="monkeypatches sksparse.umfpack")
@pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
def test_use_solver_disables_umfpack(monkeypatch):
    # `use_solver` is deprecated but must keep working until it is removed
    from sksparse import umfpack
    from scipy.sparse.linalg import use_solver
    calls = []
    for name in ("umf_solve", "umf_factor"):
        orig = getattr(umfpack, name)
        def spy(*args, _orig=orig, _name=name, **kwargs):
            calls.append(_name)
            return _orig(*args, **kwargs)
        monkeypatch.setattr(umfpack, name, spy)

    A = csc_array([[4.0, 1.0], [2.0, 3.0]])
    b = np.array([1.0, 2.0])
    try:
        with pytest.deprecated_call():
            use_solver(useUmfpack=False)
        assert_allclose(A @ spsolve(A, b), b)
        assert_allclose(A @ factorized(A)(b), b)
        assert calls == []
    finally:
        with pytest.deprecated_call():
            use_solver(useUmfpack=True)
    assert_allclose(A @ spsolve(A, b), b)
    assert_allclose(A @ factorized(A)(b), b)
    assert calls == ["umf_solve", "umf_factor"]


class TestLinsolve:
    def setup_method(self):
        self.spsolve = partial(spsolve, use_umfpack=False)

    @pytest.mark.filterwarnings(
        "ignore:.*_matrix is being replaced:DeprecationWarning"
    )
    @pytest.mark.parametrize("use_umfpack", [False, True])
    @pytest.mark.parametrize("A_matrix", [False, True])
    @pytest.mark.parametrize("b_matrix", [False, True])
    def test_sparse_result_container(self, use_umfpack, A_matrix, b_matrix):
        # A sparse result follows A: a sparse matrix if A is a sparse matrix,
        # since `*` means matrix multiplication for those.
        from scipy.sparse import csc_matrix
        A = [[2.0, 0.0], [1.0, 3.0]]
        b = [[1.0, 0.0], [0.0, 1.0]]
        A = csc_matrix(A) if A_matrix else csc_array(A)
        b = csc_matrix(b) if b_matrix else csc_array(b)
        x = spsolve(A, b, use_umfpack=use_umfpack)
        assert isinstance(x, csc_matrix if A_matrix else csc_array)
        assert_allclose((A @ x).toarray(), np.eye(2), atol=1e-14)

    @pytest.mark.filterwarnings(
        "ignore:.*_matrix is being replaced:DeprecationWarning"
    )
    def test_inv_matrix_stays_matrix(self):
        from scipy.sparse import csc_matrix
        from scipy.sparse.linalg import inv
        A = csc_matrix([[2.0, 0.0], [1.0, 3.0]])
        Ainv = inv(A)
        assert isinstance(Ainv, csc_matrix)
        # `*` is matrix multiplication for sparse matrices
        assert_allclose((A * Ainv).toarray(), np.eye(2), atol=1e-14)

    @pytest.mark.parametrize("use_umfpack", [False, True])
    def test_positional_args(self, use_umfpack):
        # `permc_spec` and `use_umfpack` keep their positions; the newer
        # `trans` and `rhs_block_size` are keyword-only.
        A = csc_array([[4.0, 1.0], [2.0, 3.0]])
        b = np.array([1.0, 2.0])
        x = spsolve(A, b, None, use_umfpack)
        assert_allclose(A @ x, b)
        with assert_raises(TypeError):
            spsolve(A, b, None, use_umfpack, 'T')

    def test_singular(self):
        A = csc_array((5,5), dtype='d')
        b = array([1, 2, 3, 4, 5],dtype='d')
        with assert_raises(scipy.linalg.LinAlgError, match="A is singular"):
            self.spsolve(A, b)

    def test_singular_gh_3312(self):
        # "Bad" test case that leads SuperLU to call LAPACK with invalid
        # arguments. Check that it fails moderately gracefully.
        ij = np.array([(17, 0), (17, 6), (17, 12), (10, 13)], dtype=np.int32)
        v = np.array([0.284213, 0.94933781, 0.15767017, 0.38797296])
        A = csc_array((v, ij.T), shape=(20, 20))
        b = np.arange(20)

        try:
            # should either raise a runtime error or return value
            # appropriate for singular input (which yields the warning)
            with assert_raises(scipy.linalg.LinAlgError, match="A is singular"):
                self.spsolve(A, b)
        except RuntimeError:
            pass

    @pytest.mark.parametrize('idx_dtype', [np.int32, np.int64])
    def test_twodiags(self, idx_dtype: np.dtype):
        A = dia_array(([[1, 2, 3, 4, 5], [6, 5, 8, 9, 10]], [0, 1]),
                        shape=(5, 5)).tocsc()
        b = array([1, 2, 3, 4, 5])

        # condition number of A
        cond_A = norm(A.toarray(), 2) * norm(inv(A.toarray()), 2)

        for t in ['f','d','F','D']:
            eps = finfo(t).eps  # floating point epsilon
            b = b.astype(t)
            Asp = A.astype(t)
            Asp.indices = Asp.indices.astype(idx_dtype, copy=False)
            Asp.indptr = Asp.indptr.astype(idx_dtype, copy=False)

            x = self.spsolve(Asp, b)
            assert_(norm(b - Asp@x) < 10 * cond_A * eps)

    def test_bvector_smoketest(self):
        Adense = array([[0., 1., 1.],
                        [1., 0., 1.],
                        [0., 0., 1.]])
        As = csc_array(Adense)
        rng = np.random.default_rng(1234)
        x = rng.standard_normal(3)
        b = As@x
        x2 = self.spsolve(As, b)

        assert_array_almost_equal(x, x2)

    def test_bmatrix_smoketest(self):
        Adense = array([[0., 1., 1.],
                        [1., 0., 1.],
                        [0., 0., 1.]])
        As = csc_array(Adense)
        rng = np.random.default_rng(1234)
        x = rng.standard_normal((3, 4))
        Bdense = As.dot(x)
        Bs = csc_array(Bdense)
        x2 = self.spsolve(As, Bs)
        assert_array_almost_equal(x, x2.toarray())

    def test_non_square(self):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', SparseEfficiencyWarning)
            # A is not square.
            A = ones((3, 4))
            b = ones((4, 1))
            assert_raises(ValueError, self.spsolve, A, b)
            # A2 and b2 have incompatible shapes.
            A2 = csc_array(eye(3))
            b2 = array([1.0, 2.0])
            assert_raises(ValueError, self.spsolve, A2, b2)

    def test_example_comparison(self):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', SparseEfficiencyWarning)
            row = array([0,0,1,2,2,2])
            col = array([0,2,2,0,1,2])
            data = array([1,2,3,-4,5,6])
            sM = csr_array((data,(row,col)), shape=(3,3), dtype=float)
            M = sM.toarray()

            row = array([0,0,1,1,0,0])
            col = array([0,2,1,1,0,0])
            data = array([1,1,1,1,1,1])
            sN = csr_array((data, (row,col)), shape=(3,3), dtype=float)
            N = sN.toarray()

            sX = self.spsolve(sM, sN)
            X = scipy.linalg.solve(M, N)

            assert_array_almost_equal(X, sX.toarray())

    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    def test_shape_compatibility(self):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', SparseEfficiencyWarning)
            A = csc_array([[1., 0], [0, 2]])
            bs = [
                [1, 6],
                array([1, 6]),
                dok_array([1, 6]),
                [[1], [6]],
                array([[1], [6]]),
                csc_array([[1], [6]]),
                csr_array([[1], [6]]),
                dok_array([[1], [6]]),
                bsr_array([[1], [6]]),
                array([[1., 2., 3.], [6., 8., 10.]]),
                csc_array([[1., 2., 3.], [6., 8., 10.]]),
                csr_array([[1., 2., 3.], [6., 8., 10.]]),
                dok_array([[1., 2., 3.], [6., 8., 10.]]),
                bsr_array([[1., 2., 3.], [6., 8., 10.]]),
            ]

        for b in bs:
            x = np.linalg.solve(A.toarray(), toarray(b))
            for spmattype in [csc_array, csr_array, dok_array, lil_array]:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', SparseEfficiencyWarning)
                    x1 = self.spsolve(spmattype(A), b, use_umfpack=True)
                    x2 = self.spsolve(spmattype(A), b, use_umfpack=False)

                assert_array_almost_equal(toarray(x1), x,
                                          err_msg=repr((b, spmattype, 1)))
                assert_array_almost_equal(toarray(x2), x,
                                          err_msg=repr((b, spmattype, 2)))

                # dense vs. sparse output
                if issparse(b):
                    assert_(issparse(x1), repr((b, spmattype, 1)))
                    assert_(issparse(x2), repr((b, spmattype, 2)))
                else:
                    assert_(isinstance(x1, np.ndarray), repr((b, spmattype, 1)))
                    assert_(isinstance(x2, np.ndarray), repr((b, spmattype, 2)))

                # check output shape
                assert_equal(x1.shape, x.shape)
                assert_equal(x2.shape, x.shape)

        A = csc_array((3, 3))
        b = csc_array((1, 3))
        assert_raises(ValueError, self.spsolve, A, b)

    def test_ndarray_support(self):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', SparseEfficiencyWarning)
            A = array([[1., 2.], [2., 0.]])
            x = array([[1., 1.], [0.5, -0.5]])
            b = array([[2., 0.], [2., 2.]])

            assert_array_almost_equal(x, self.spsolve(A, b))

    def test_gssv_badinput(self):
        N = 10
        d = arange(N) + 1.0
        A = dia_array(((d, 2*d, d[::-1]), (-3, 0, 5)), shape=(N, N))

        for container in (csc_array, csr_array):
            A = container(A)
            b = np.arange(N)

            def not_c_contig(x):
                return x.repeat(2)[::2]

            def not_1dim(x):
                return x[:,None]

            def bad_type(x):
                return x.astype(bool)

            def too_short(x):
                return x[:-1]

            badops = [not_c_contig, not_1dim, bad_type, too_short]

            for badop in badops:
                msg = f"{container!r} {badop!r}"
                # Not C-contiguous
                assert_raises((ValueError, TypeError), _superlu.gssv,
                              N, A.nnz, badop(A.data), A.indices, A.indptr,
                              b, int(A.format == 'csc'), err_msg=msg)
                assert_raises((ValueError, TypeError), _superlu.gssv,
                              N, A.nnz, A.data, badop(A.indices), A.indptr,
                              b, int(A.format == 'csc'), err_msg=msg)
                assert_raises((ValueError, TypeError), _superlu.gssv,
                              N, A.nnz, A.data, A.indices, badop(A.indptr),
                              b, int(A.format == 'csc'), err_msg=msg)

    def test_sparsity_preservation(self):
        ident = csc_array([
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1]])
        b = csc_array([
            [0, 1],
            [1, 0],
            [0, 0]])
        x = self.spsolve(ident, b)
        assert_equal(ident.nnz, 3)
        assert_equal(b.nnz, 2)
        assert_equal(x.nnz, 2)
        assert_allclose(x.toarray(), b.toarray(), atol=1e-12, rtol=1e-12)

    def test_dtype_cast(self):
        A_real = scipy.sparse.csc_array([[1, 2, 0],
                                          [0, 0, 3],
                                          [4, 0, 5]])
        A_complex = scipy.sparse.csc_array([[1, 2, 0],
                                             [0, 0, 3],
                                             [4, 0, 5 + 1j]])
        b_real = np.array([1,1,1])
        b_complex = np.array([1,1,1]) + 1j*np.array([1,1,1])
        x = self.spsolve(A_real, b_real)
        assert_(np.issubdtype(x.dtype, np.floating))
        x = self.spsolve(A_real, b_complex)
        assert_(np.issubdtype(x.dtype, np.complexfloating))
        x = self.spsolve(A_complex, b_real)
        assert_(np.issubdtype(x.dtype, np.complexfloating))
        x = self.spsolve(A_complex, b_complex)
        assert_(np.issubdtype(x.dtype, np.complexfloating))

    @pytest.mark.parametrize("fmt", ["csc", "csr"])
    @pytest.mark.parametrize("kind", ["lower", "upper", "diag"])
    @pytest.mark.parametrize("b_kind", ["1d", "col", "2d", "sparse_col"])
    @pytest.mark.parametrize("dtype", [np.float32, np.float64, np.complex128])
    def test_triangular_dispatch_correctness(self, fmt, kind, b_kind, dtype):
        rng = np.random.default_rng(12345)
        if kind == "diag":
            N = 1600
            A = scipy.sparse.diags_array(
                rng.uniform(1.0, 2.0, size=N), format=fmt
            ).astype(dtype)
        else:
            N = 80
            M = random_array((N, N), density=0.6, format="csr", rng=rng)
            M = tril(M) if kind == "lower" else triu(M)
            M = M + 5.0 * eye_array(N, format="csr")
            A = M.asformat(fmt).astype(dtype)
        assert A.nnz >= 1500

        if b_kind == "1d":
            b = rng.standard_normal(N).astype(dtype)
        elif b_kind == "col":
            b = rng.standard_normal((N, 1)).astype(dtype)
        elif b_kind == "2d":
            b = rng.standard_normal((N, 3)).astype(dtype)
        else:
            b = csc_array(rng.standard_normal((N, 1)).astype(dtype))

        A_before = A.copy()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            x = self.spsolve(A, b)
        # Ensure input A was not modified
        assert_equal(A.toarray(), A_before.toarray())

        expected_shape = (
            (N,) if b_kind == "1d"
            else ((N, 1) if b_kind in ("col", "sparse_col") else (N, 3))
        )
        assert x.shape == expected_shape
        assert x.dtype == np.dtype(dtype)
        if b_kind == "sparse_col":
            assert issparse(x)
            x_dense = x.toarray()
            b_dense = b.toarray()
        else:
            assert isinstance(x, np.ndarray)
            x_dense = x
            b_dense = b
        tol = 1e-4 if dtype == np.float32 else 1e-10
        assert_allclose(A @ x_dense, b_dense, rtol=tol, atol=tol)

    @pytest.mark.thread_unsafe(reason="monkeypatches linsolve.spsolve_triangular")
    def test_triangular_dispatch_spy(self, monkeypatch):
        from scipy.sparse.linalg._dsolve import linsolve as linsolve_mod

        calls = []
        orig = linsolve_mod.spsolve_triangular

        def spy(*args, **kwargs):
            calls.append(kwargs.get("lower"))
            return orig(*args, **kwargs)

        monkeypatch.setattr(linsolve_mod, "spsolve_triangular", spy)

        N = 80
        rng = np.random.default_rng(7)
        dense_tri = tril(random_array((N, N), density=0.6, format="csc", rng=rng))
        dense_tri = (dense_tri + 5.0 * eye_array(N, format="csc")).tocsc()
        assert dense_tri.nnz >= 1500
        b = np.ones(N)

        # Large triangular -> dispatches to spsolve_triangular
        x_lower = self.spsolve(dense_tri, b)
        assert calls == [True]
        assert_allclose(dense_tri @ x_lower, b, rtol=1e-10)

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            x_upper = self.spsolve(dense_tri.T.tocsr(), b)
        assert calls == [True, False]
        assert_allclose(dense_tri.T @ x_upper, b, rtol=1e-10)

        # Non-default trans -> does not dispatch
        x_trans = self.spsolve(dense_tri, b, trans="T")
        assert calls == [True, False]
        assert_allclose(dense_tri.T @ x_trans, b, rtol=1e-10)

        # Large non-triangular -> does not dispatch
        non_tri = dense_tri + dense_tri.T
        x_gen = self.spsolve(non_tri, b)
        assert calls == [True, False]
        assert_allclose(non_tri @ x_gen, b, rtol=1e-10)

        # Small triangular (nnz < 1500) -> skips overhead
        small_tri = tril(random_array((10, 10), density=0.5, format="csc", rng=rng))
        small_tri = (small_tri + 5.0 * eye_array(10, format="csc")).tocsc()
        assert small_tri.nnz < 1500
        x_small = self.spsolve(small_tri, np.ones(10))
        assert calls == [True, False]
        assert_allclose(small_tri @ x_small, np.ones(10), rtol=1e-10)

    @pytest.mark.thread_unsafe(reason="monkeypatches linsolve module attributes")
    def test_triangular_dispatch_respects_umfpack(self, monkeypatch):
        import types
        from scipy.sparse.linalg._dsolve import linsolve as linsolve_mod

        tri_calls = []
        umf_calls = []

        def spy_tri(*args, **kwargs):
            tri_calls.append(kwargs.get("lower"))
            return np.zeros_like(args[1], dtype=np.float64)

        class DummySingularError(Exception):
            pass

        def spy_umf_solve(A, b, trans="N", rhs_batch_size=10):
            umf_calls.append((trans, rhs_batch_size))
            return np.ones(A.shape[0], dtype=np.float64)

        dummy_umf = types.SimpleNamespace(
            UMFPACKSingularMatrixError=DummySingularError,
            umf_solve=spy_umf_solve,
        )
        monkeypatch.setattr(linsolve_mod, "spsolve_triangular", spy_tri)
        monkeypatch.setattr(linsolve_mod, "has_umfpack", True)
        monkeypatch.setattr(linsolve_mod, "umfpack", dummy_umf, raising=False)
        monkeypatch.setattr(linsolve_mod.useUmfpack, "u", True, raising=False)

        N = 80
        rng = np.random.default_rng(7)
        dense_tri = tril(random_array((N, N), density=0.6, format="csc", rng=rng))
        dense_tri = (dense_tri + 5.0 * eye_array(N, format="csc")).tocsc()
        b = np.ones(N)

        # When use_umfpack=True and UMFPACK is available, do not overrule it
        spsolve(dense_tri, b, use_umfpack=True)
        assert len(umf_calls) == 1
        assert tri_calls == []

        # When use_umfpack=False, dispatch to spsolve_triangular
        spsolve(dense_tri, b, use_umfpack=False)
        assert len(umf_calls) == 1
        assert tri_calls == [True]

    @pytest.mark.parametrize("fmt", ["csc", "csr"])
    def test_triangular_dispatch_singular(self, fmt):
        N = 1600
        A = eye_array(N, format=fmt)
        A = A.tolil()
        A[-1, -1] = 0.0
        A = A.asformat(fmt)
        # Ensure nnz >= 1500 (including stored structural entries)
        assert A.nnz >= 1500
        b = np.ones(N)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            with assert_raises(scipy.linalg.LinAlgError, match="A is singular"):
                self.spsolve(A, b)

    def test_is_sptriangular_empty(self):
        for fmt in ("csc", "csr", "coo", "dok", "lil"):
            A = csc_array((0, 0)).asformat(fmt)
            assert is_sptriangular(A) == (True, True)

    @pytest.mark.slow
    @pytest.mark.skipif(not has_umfpack, reason="umfpack not available")
    def test_bug_8278(self):
        A, b = setup_bug_8278()
        A = A.tocsc()
        assert A.indices.dtype == np.int32
        with pytest.raises(UMFPACKOutOfMemoryError):
            self.spsolve(A, b, use_umfpack=True)

        # The documented workaround: int64 indices make UMFPACK succeed.
        check_free_memory(8000)
        A.indptr = A.indptr.astype(np.int64)
        A.indices = A.indices.astype(np.int64)
        x = self.spsolve(A, b, use_umfpack=True)
        assert_array_almost_equal(A @ x, b)

    @pytest.mark.parametrize("trans", ["N", "T", "H"])
    @pytest.mark.parametrize("dtype", [np.float64, np.complex128])
    @pytest.mark.parametrize("is_sparse", [False, True], ids=["dense", "sparse"])
    @pytest.mark.parametrize(
        "use_umfpack", [False, True], ids=["no_umfpack", "with_umfpack"]
    )
    def test_solve_trans(self, trans, dtype, is_sparse, use_umfpack):
        N = 10
        A = random_array((N, N), density=0.6, dtype=dtype)
        A.setdiag(A.diagonal() + N)  # make A well-conditioned
        A = A.tocsc()

        expect_x = np.arange(1, N + 1, dtype=dtype)

        if is_sparse:
            expect_x = coo_array(expect_x)

        # Solve the system
        if trans == "N":
            b = A @ expect_x
        elif trans == "T":
            b = A.T @ expect_x
        else:  # trans == "H"
            b = A.conj().T @ expect_x

        x = spsolve(A, b, trans=trans, use_umfpack=use_umfpack)

        # Compare
        atol = 1e-10
        if is_sparse:
            assert_allclose(x.toarray(), expect_x.toarray(), atol=atol)
        else:
            assert_allclose(x, expect_x, atol=atol)


class TestSplu:
    def setup_method(self):
        n = 40
        d = arange(n) + 1
        self.n = n
        self.A = dia_array(((d, 2*d, d[::-1]), (-3, 0, 5)), shape=(n, n)).tocsc()
        self.spsolve = partial(spsolve, use_umfpack=False)

    def _smoketest(self, spxlu, check, dtype, idx_dtype):
        if np.issubdtype(dtype, np.complexfloating):
            A = self.A + 1j*self.A.T
        else:
            A = self.A

        A = A.astype(dtype)
        A.indices = A.indices.astype(idx_dtype, copy=False)
        A.indptr = A.indptr.astype(idx_dtype, copy=False)
        lu = spxlu(A)

        rng = np.random.RandomState(1234)

        # Input shapes
        for k in [None, 1, 2, self.n, self.n+2]:
            msg = f"k={k!r}"

            if k is None:
                b = rng.rand(self.n)
            else:
                b = rng.rand(self.n, k)

            if np.issubdtype(dtype, np.complexfloating):
                b = b + 1j*rng.rand(*b.shape)
            b = b.astype(dtype)

            x = lu.solve(b)
            check(A, b, x, msg)

            x = lu.solve(b, 'T')
            check(A.T, b, x, msg)

            x = lu.solve(b, 'H')
            check(A.T.conj(), b, x, msg)

    def test_splu_smoketest(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            self._internal_test_splu_smoketest()

    def _internal_test_splu_smoketest(self):
        # Check that splu works at all
        def check(A, b, x, msg=""):
            eps = np.finfo(A.dtype).eps
            r = A @ x
            assert_(abs(r - b).max() < 1e3*eps, msg)

        for dtype in [np.float32, np.float64, np.complex64, np.complex128]:
            for idx_dtype in [np.int32, np.int64]:
                self._smoketest(splu, check, dtype, idx_dtype)

    def test_spilu_smoketest(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            self._internal_test_spilu_smoketest()

    def _internal_test_spilu_smoketest(self):
        errors = []

        def check(A, b, x, msg=""):
            r = A @ x
            err = abs(r - b).max()
            assert_(err < 1e-2, msg)
            if b.dtype in (np.float64, np.complex128):
                errors.append(err)

        for dtype in [np.float32, np.float64, np.complex64, np.complex128]:
            for idx_dtype in [np.int32, np.int64]:
                self._smoketest(spilu, check, dtype, idx_dtype)

        assert_(max(errors) > 1e-5)

    def test_spilu_drop_rule(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            # Test passing in the drop_rule argument to spilu.
            A = eye_array(2)

            rules = [
                b'basic,area'.decode('ascii'),  # unicode
                b'basic,area',  # ascii
                [b'basic', b'area'.decode('ascii')]
            ]
            for rule in rules:
                # Argument should be accepted
                assert_(isinstance(spilu(A, drop_rule=rule), SuperLU))

    def test_splu_nnz0(self):
        A = csc_array((5,5), dtype='d')
        assert_raises(RuntimeError, splu, A)

    def test_spilu_nnz0(self):
        A = csc_array((5,5), dtype='d')
        assert_raises(RuntimeError, spilu, A)

    def test_splu_basic(self):
        # Test basic splu functionality.
        n = 30
        rng = np.random.RandomState(12)
        a = rng.rand(n, n)
        a[a < 0.95] = 0
        # First test with a singular matrix
        a[:, 0] = 0
        a_ = csc_array(a)
        # Matrix is exactly singular
        assert_raises(RuntimeError, splu, a_)

        # Make a diagonal dominant, to make sure it is not singular
        a += 4*eye(n)
        a_ = csc_array(a)
        lu = splu(a_)
        b = ones(n)
        x = lu.solve(b)
        assert_almost_equal(dot(a, x), b)

    def test_splu_perm(self):
        # Test the permutation vectors exposed by splu.
        n = 30
        rng = np.random.default_rng(1342354)
        a = rng.random((n, n))
        a[a < 0.95] = 0
        # Make a diagonal dominant, to make sure it is not singular
        a += 4*eye(n)
        a_ = csc_array(a)
        lu = splu(a_)
        # Check that the permutation indices do belong to [0, n-1].
        for perm in (lu.perm_r, lu.perm_c):
            assert_(all(perm > -1))
            assert_(all(perm < n))
            assert_equal(len(unique(perm)), len(perm))

        # Now make a symmetric, and test that the two permutation vectors are
        # the same
        # Note: a += a.T relies on undefined behavior.
        a = a + a.T
        a_ = csc_array(a)
        lu = splu(a_)
        assert_array_equal(lu.perm_r, lu.perm_c)

    @pytest.mark.parametrize("splu_fun, rtol", [(splu, 1e-7), (spilu, 1e-1)])
    def test_natural_permc(self, splu_fun, rtol):
        # Test that the "NATURAL" permc_spec does not permute the matrix
        rng = np.random.default_rng(142746583)
        n = 500
        p = 0.01
        A = random_array((n, n), density=p, rng=rng)
        x = rng.random(n)
        # Make A diagonal dominant to make sure it is not singular
        A += (n + 1) * eye_array(n)
        A_ = csc_array(A)
        b = A_ @ x

        # without permc_spec, permutation is not identity
        lu = splu_fun(A_)
        assert_(np.any(lu.perm_c != np.arange(n)))

        # with permc_spec="NATURAL", permutation is identity
        lu = splu_fun(A_, permc_spec="NATURAL")
        assert_array_equal(lu.perm_c, np.arange(n))

        # Also, lu decomposition is valid
        x2 = lu.solve(b)
        assert_allclose(x, x2, rtol=rtol)

    @pytest.mark.skipif(not hasattr(sys, 'getrefcount'), reason="no sys.getrefcount")
    def test_lu_refcount(self):
        # Test that we are keeping track of the reference count with splu.
        n = 30
        rng = np.random.default_rng(1342354)
        a = rng.random((n, n))
        a[a < 0.95] = 0
        # Make a diagonal dominant, to make sure it is not singular
        a += 4*eye(n)
        a_ = csc_array(a)
        lu = splu(a_)

        # And now test that we don't have a refcount bug
        rc = sys.getrefcount(lu)
        for attr in ('perm_r', 'perm_c'):
            perm = getattr(lu, attr)
            assert_equal(sys.getrefcount(lu), rc + 1)
            del perm
            assert_equal(sys.getrefcount(lu), rc)

    def test_bad_inputs(self):
        A = self.A.tocsc()
        rng = np.random.default_rng(235634)

        assert_raises(ValueError, splu, A[:,:4])
        assert_raises(ValueError, spilu, A[:,:4])

        for lu in [splu(A), spilu(A)]:
            b = rng.random(42)
            B = rng.random((42, 3))
            BB = rng.random((self.n, 3, 9))
            assert_raises(ValueError, lu.solve, b)
            assert_raises(ValueError, lu.solve, B)
            assert_raises(ValueError, lu.solve, BB)
            assert_raises(TypeError, lu.solve,
                          b.astype(np.complex64))
            assert_raises(TypeError, lu.solve,
                          b.astype(np.complex128))

    def test_superlu_dlamch_i386_nan(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            # SuperLU 4.3 calls some functions returning floats without
            # declaring them. On i386@linux call convention, this fails to
            # clear floating point registers after call. As a result, NaN
            # can appear in the next floating point operation made.
            #
            # Here's a test case that triggered the issue.
            n = 8
            d = np.arange(n) + 1
            A = dia_array(((d, 2*d, d[::-1]), (-3, 0, 5)), shape=(n, n))
            A = A.astype(np.float32)
            spilu(A)
            A = A + 1j*A
            B = A.toarray()
            assert_(not np.isnan(B).any())

    def test_lu_attr(self):
        def check(dtype, complex_2=False):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", SparseEfficiencyWarning)

                A = self.A.astype(dtype)

                if complex_2:
                    A = A + 1j*A.T

                n = A.shape[0]
                lu = splu(A)

                # Check that the decomposition is as advertised

                Pc = np.zeros((n, n))
                Pc[np.arange(n), lu.perm_c] = 1

                Pr = np.zeros((n, n))
                Pr[lu.perm_r, np.arange(n)] = 1

                Ad = A.toarray()
                lhs = Pr.dot(Ad).dot(Pc)
                rhs = (lu.L @ lu.U).toarray()

                eps = np.finfo(dtype).eps

                assert_allclose(lhs, rhs, atol=100*eps)

        check(np.float32)
        check(np.float64)
        check(np.complex64)
        check(np.complex128)
        check(np.complex64, True)
        check(np.complex128, True)

    @pytest.mark.slow
    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    def test_threads_parallel(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            oks = []

            def worker():
                try:
                    self.test_splu_basic()
                    self._internal_test_splu_smoketest()
                    self._internal_test_spilu_smoketest()
                    oks.append(True)
                except Exception:
                    pass

            threads = [threading.Thread(target=worker)
                       for k in range(20)]
            for t in threads:
                t.start()
            for t in threads:
                t.join()

            assert_equal(len(oks), 20)

    @pytest.mark.parametrize("solver", [splu, spilu])
    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    def test_factor_outlives_worker_thread(self, solver):
        # A factor built in a worker thread must stay usable after that thread
        # exits.  The allocation tracker used to belong to the creating thread,
        # so thread teardown freed memory the factor was still pointing at, and
        # solving with it segfaulted.  See gh-25404.
        size = 64
        matrices = [
            scipy.sparse.diags_array(
                (-np.ones(size - 1), scale * np.ones(size),
                 -np.ones(size - 1)),
                offsets=(-1, 0, 1), format="csc",
            )
            for scale in (2, 4, 6, 8)
        ]
        singular = scipy.sparse.csc_array((size, size))
        rhs = np.ones(size)
        factors = []

        def worker(batch):
            # A failed factorization first, so the thread also has to survive
            # the error path reclaiming a partially built factor.
            with pytest.raises(RuntimeError):
                solver(singular)
            factors.extend(solver(matrix) for matrix in batch)

        for batch in (matrices[:2], matrices[2:]):
            thread = threading.Thread(target=worker, args=(batch,))
            thread.start()
            thread.join()

        assert len(factors) == len(matrices)
        for index, matrix in enumerate(matrices):
            assert_allclose(
                matrix @ factors[index].solve(rhs), rhs, rtol=1e-5
            )

        # Dropping a factor from a thread that did not create it must free that
        # factor and nothing else, so the one held back stays usable.
        survivor = factors.pop()
        thread = threading.Thread(target=factors.clear)
        thread.start()
        thread.join()
        assert_allclose(matrices[-1] @ survivor.solve(rhs), rhs, rtol=1e-5)

    @pytest.mark.slow
    @pytest.mark.skipif(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    def test_factor_freed_on_other_thread_is_not_leaked(self):
        # Freeing a factor releases its memory even when the thread that built
        # it is still running.  SUPERLU_FREE only frees a pointer it finds in
        # the calling thread's allocation tracker, so before the factor owned
        # its allocations outright this leaked the whole L/U factor every time.
        resource = pytest.importorskip("resource")
        check_free_memory(500)

        size, iterations = 1000, 12
        A = (random_array((size, size), density=0.01, format="csc", rng=0)
             + eye_array(size, format="csc") * 10)

        work = queue.Queue()
        done = queue.Queue()

        def worker():
            # Stays alive for the whole test, so nothing is reclaimed as a side
            # effect of the thread exiting.
            while True:
                matrix = work.get()
                if matrix is None:
                    return
                done.put(splu(matrix))

        def maxrss_mb():
            # ru_maxrss is bytes on macOS, KiB on other supported platforms.
            divisor = 1024**2 if sys.platform == "darwin" else 1024
            return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // divisor

        def factor_and_drop():
            work.put(A)
            factor = done.get()
            del factor  # dropped here, on the main thread
            gc.collect()

        thread = threading.Thread(target=worker)
        thread.start()
        try:
            for _ in range(3):  # warm up allocator high-water mark
                factor_and_drop()
            before = maxrss_mb()
            for _ in range(iterations):
                factor_and_drop()
            growth = maxrss_mb() - before
        finally:
            work.put(None)
            thread.join()

        # Each leaked factor is ~6 MB here, so the pre-fix growth was ~60 MB
        # over these iterations.  Allow generous headroom for allocator noise.
        assert growth < 25, f"leaked {growth} MB over {iterations} factorizations"

    def test_singular_matrix(self):
        # Test that SuperLU does not print to stdout when a singular matrix is
        # passed. See gh-20993.
        A = eye_array(10, format='csc')
        A[-1, -1] = 0
        b = np.zeros(10)
        with assert_raises(scipy.linalg.LinAlgError, match="A is singular"):
            self.spsolve(A, b)


class TestGstrsErrors:
    def setup_method(self):
      self.A = csc_array([[1.0,2.0,3.0],[4.0,5.0,6.0],[7.0,8.0,9.0]], dtype=np.float64)
      self.b = np.array([[1.0],[2.0],[3.0]], dtype=np.float64)

    def test_trans(self):
        L = tril(self.A, format='csc')
        U = triu(self.A, k=1, format='csc')
        with assert_raises(ValueError, match="trans must be N, T, or H"):
            _superlu.gstrs('X', L.shape[0], L.nnz, L.data, L.indices, L.indptr,
                                U.shape[0], U.nnz, U.data, U.indices, U.indptr, self.b)

    def test_shape_LU(self):
        L = tril(self.A[0:2,0:2], format='csc')
        U = triu(self.A, k=1, format='csc')
        with assert_raises(ValueError, match="L and U must have the same dimension"):
            _superlu.gstrs('N', L.shape[0], L.nnz, L.data, L.indices, L.indptr,
                                U.shape[0], U.nnz, U.data, U.indices, U.indptr, self.b)

    def test_shape_b(self):
        L = tril(self.A, format='csc')
        U = triu(self.A, k=1, format='csc')
        with assert_raises(ValueError, match="right hand side array has invalid shape"):
            _superlu.gstrs('N', L.shape[0], L.nnz, L.data, L.indices, L.indptr,
                                U.shape[0], U.nnz, U.data, U.indices, U.indptr,
                                self.b[0:2])

    def test_types_differ(self):
        L = tril(self.A.astype(np.float32), format='csc')
        U = triu(self.A, k=1, format='csc')
        with assert_raises(TypeError, match="nzvals types of L and U differ"):
            _superlu.gstrs('N', L.shape[0], L.nnz, L.data, L.indices, L.indptr,
                                U.shape[0], U.nnz, U.data, U.indices, U.indptr, self.b)

    def test_types_unsupported(self):
        L = tril(self.A.astype(np.uint8), format='csc')
        U = triu(self.A.astype(np.uint8), k=1, format='csc')
        with assert_raises(TypeError, match="nzvals is not of a type supported"):
            _superlu.gstrs('N', L.shape[0], L.nnz, L.data, L.indices, L.indptr,
                                U.shape[0], U.nnz, U.data, U.indices, U.indptr,
                                self.b.astype(np.uint8))


class TestIndexValidation:
    """The index arrays of a sparse array can be mutated in place after it has
    been constructed, so ``check_format`` at construction time is not enough:
    SuperLU indexes into ``indices``/``indptr`` without bounds checking, which
    used to give an out-of-bounds read/write rather than an exception.
    """
    def setup_method(self):
        self.spsolve = partial(spsolve, use_umfpack=False)
    @staticmethod
    def _matrix():
        data = np.array([1.0, 2.0, 3.0, 4.0], dtype=np.float64)
        indices = np.array([0, 1, 0, 1], dtype=np.intc)
        indptr = np.array([0, 2, 4], dtype=np.intc)
        A = csc_array((data, indices, indptr), shape=(2, 2), copy=False)
        # skip sum_duplicates, so that the tampered arrays reach SuperLU
        A._has_canonical_format = True
        A._has_sorted_indices = True
        return A

    @pytest.mark.parametrize("bad", [100000, -5])
    def test_splu_indices_out_of_bounds(self, bad):
        A = self._matrix()
        A.indices[1] = bad
        with assert_raises(ValueError, match="row indices must be"):
            splu(A, permc_spec='NATURAL')

    @pytest.mark.parametrize("bad", [100000, -5])
    def test_spsolve_indices_out_of_bounds(self, bad):
        A = self._matrix()
        A.indices[1] = bad
        with assert_raises(ValueError, match="row indices must be"):
            self.spsolve(A, np.ones(2))

    @pytest.mark.parametrize("bad", [100000, -100])
    def test_splu_indptr_out_of_bounds(self, bad):
        A = self._matrix()
        A.indptr[1] = bad
        with assert_raises(ValueError, match="indptr must be|indptr should be"):
            splu(A, permc_spec='NATURAL')

    def test_splu_indptr_not_starting_at_zero(self):
        A = self._matrix()
        A.indptr[0] = 1
        with assert_raises(ValueError, match="indptr should start with 0"):
            splu(A, permc_spec='NATURAL')

    def test_gstrf_indptr_beyond_nnz(self):
        # `indices` are all in range, but `indptr` makes SuperLU read past
        # `nnz` -- so the two checks are only sound together.
        A = self._matrix()
        with assert_raises(ValueError, match="last value of indptr"):
            _superlu.gstrf(2, 3, A.data, A.indices, A.indptr,
                           csc_construct_func=csc_array, ilu=False,
                           options=dict(ColPerm="NATURAL", SymmetricMode=True))

    @pytest.mark.parametrize("bad_L", [True, False])
    def test_gstrs_indices_out_of_bounds(self, bad_L):
        A = csc_array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]])
        b = np.array([[1.0], [2.0], [3.0]])
        L = tril(A, format='csc')
        U = triu(A, k=1, format='csc')
        (L if bad_L else U).indices[0] = 100000
        with assert_raises(ValueError, match="row indices must be"):
            _superlu.gstrs('N', L.shape[0], L.nnz, L.data, L.indices, L.indptr,
                           U.shape[0], U.nnz, U.data, U.indices, U.indptr, b)

    def test_unpruned_arrays_are_accepted(self):
        # `indices`/`data` longer than nnz is legal; the scan must stop at nnz
        # and not reject the trailing (meaningless) entries.
        data = np.array([1.0, 2.0, 3.0, 4.0, 0.0, 0.0])
        indices = np.array([0, 1, 0, 1, 12345, -7], dtype=np.intc)
        indptr = np.array([0, 2, 4], dtype=np.intc)
        lu = _superlu.gstrf(2, 4, data, indices, indptr,
                            csc_construct_func=csc_array, ilu=False,
                            options=dict(ColPerm="NATURAL", SymmetricMode=True))
        assert_allclose(lu.solve(np.array([1.0, 1.0])),
                        np.linalg.solve(np.array([[1.0, 3.0], [2.0, 4.0]]),
                                        np.ones(2)))


class TestSpsolveTriangular:
    @pytest.mark.parametrize("fmt",["csr","csc"])
    def test_zero_diagonal(self,fmt):
        n = 5
        rng = np.random.default_rng(43876432987)
        A = coo_array(rng.standard_normal((n, n)))
        b = np.arange(n)
        A = tril(A, k=0, format=fmt)

        x = spsolve_triangular(A, b, unit_diagonal=True, lower=True)

        A.setdiag(1)
        assert_allclose(A.dot(x), b)

        # Regression test from gh-15199
        A = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0]], dtype=np.float64)
        b = np.array([1., 2., 3.])
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", "CSC or CSR matrix format is", SparseEfficiencyWarning)
            spsolve_triangular(A, b, unit_diagonal=True)

    @pytest.mark.parametrize("fmt",["csr","csc"])
    def test_singular(self,fmt):
        n = 5
        if fmt == "csr":
            A = csr_array((n, n))
        else:
            A = csc_array((n, n))
        b = np.arange(n)
        for lower in (True, False):
            assert_raises(scipy.linalg.LinAlgError,
                          spsolve_triangular, A, b, lower=lower)

    def test_bad_shape(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            # A is not square.
            A = np.zeros((3, 4))
            b = ones((4, 1))
            assert_raises(ValueError, spsolve_triangular, A, b)
            # A2 and b2 have incompatible shapes.
            A2 = csr_array(eye(3))
            b2 = array([1.0, 2.0])
            assert_raises(ValueError, spsolve_triangular, A2, b2)

    def test_input_types(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            A = array([[1., 0.], [1., 2.]])
            b = array([[2., 0.], [2., 2.]])
            for matrix_type in (array, csc_array, csr_array):
                x = spsolve_triangular(matrix_type(A), b, lower=True)
                assert_array_almost_equal(A.dot(x), b)

    @pytest.mark.slow
    @pytest.mark.parametrize("n", [10, 10**2, 10**3])
    @pytest.mark.parametrize("m", [1, 10])
    @pytest.mark.parametrize("lower", [True, False])
    @pytest.mark.parametrize("format", ["csr", "csc"])
    @pytest.mark.parametrize("unit_diagonal", [False, True])
    @pytest.mark.parametrize("choice_of_A", ["real", "complex"])
    @pytest.mark.parametrize("choice_of_b", ["floats", "ints", "complexints"])
    def test_random(self, n, m, lower, format, unit_diagonal, choice_of_A, choice_of_b):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SparseEfficiencyWarning)
            def random_triangle_matrix(n, lower=True, format="csr", choice_of_A="real"):
                if choice_of_A == "real":
                    dtype = np.float64
                elif choice_of_A == "complex":
                    dtype = np.complex128
                else:
                    raise ValueError("choice_of_A must be 'real' or 'complex'.")
                rng = np.random.default_rng(789002319)
                rvs = rng.random
                A = random_array((n, n), density=0.1, format='lil', dtype=dtype,
                                 rng=rng, data_sampler=rvs)
                if lower:
                    A = tril(A, format="lil")
                else:
                    A = triu(A, format="lil")
                for i in range(n):
                    A[i, i] = np.random.rand() + 1
                if format == "csc":
                    A = A.tocsc(copy=False)
                else:
                    A = A.tocsr(copy=False)
                return A

            rng = np.random.default_rng(1234)
            A = random_triangle_matrix(n, lower=lower)
            if choice_of_b == "floats":
                b = rng.random((n, m))
            elif choice_of_b == "ints":
                b = rng.integers(-9, 9, (n, m))
            elif choice_of_b == "complexints":
                b = rng.integers(-9, 9, (n, m)) + rng.integers(-9, 9, (n, m)) * 1j
            else:
                raise ValueError(
                    "choice_of_b must be 'floats', 'ints', or 'complexints'.")
            x = spsolve_triangular(A, b, lower=lower, unit_diagonal=unit_diagonal)
            if unit_diagonal:
                A.setdiag(1)
            assert_allclose(A.dot(x), b, atol=1.5e-6)


@pytest.mark.parametrize("nnz", [10, 10**2, 10**3])
@pytest.mark.parametrize("fmt", ["csr", "csc", "coo", "dia", "dok", "lil"])
def test_is_sptriangular_and_spbandwidth(nnz, fmt):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', SparseEfficiencyWarning)
        rng = np.random.default_rng(42)

        N = nnz // 2
        dens = 0.1
        A = random_array((N, N), density=dens, format="csr", rng=rng)
        A[1, 3] = A[3, 1] = 22  # ensure not upper or lower
        A = A.asformat(fmt)
        AU = triu(A, format=fmt)
        AL = tril(A, format=fmt)
        D = 0.1 * eye_array(N, format=fmt)

        assert is_sptriangular(A) == (False, False)
        assert is_sptriangular(AL) == (True, False)
        assert is_sptriangular(AU) == (False, True)
        assert is_sptriangular(D) == (True, True)

        assert spbandwidth(A) == scipy.linalg.bandwidth(A.toarray())
        assert spbandwidth(AU) == scipy.linalg.bandwidth(AU.toarray())
        assert spbandwidth(AL) == scipy.linalg.bandwidth(AL.toarray())
        assert spbandwidth(D) == scipy.linalg.bandwidth(D.toarray())


@pytest.mark.thread_unsafe(reason="Test spawns worker threads")
@pytest.mark.skipif(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
def test_splu_LU_concurrent_access():
    n = 50
    A = (
        scipy.sparse.random_array((n, n), density=0.1, rng=0)
        + scipy.sparse.eye_array(n) * 10
    ).tocsc()
    nthreads = 4
    iterations = 10 if sys._is_gil_enabled() else 100

    def worker(i, lu):
        return lu.L if i % 2 else lu.U

    for _ in range(iterations):
        lu = splu(A)
        results = _run_concurrent_barrier(nthreads, worker, lu)
        for i, mat in enumerate(results):
            expected = lu.L if i % 2 else lu.U
            assert mat is expected

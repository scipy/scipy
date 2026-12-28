""" Test functions for the sparse.linalg._eigen.lobpcg module
"""

import itertools
import platform
import sys
import pytest
import numpy as np
from numpy import ones, r_, diag
from numpy.testing import (assert_almost_equal, assert_equal,
                           assert_allclose, assert_array_less)

from scipy import sparse
from scipy.linalg import (eigh, toeplitz, cho_factor, cho_solve, null_space,
                          subspace_angles, cholesky_banded, cho_solve_banded,
                          LinAlgError)
from scipy.sparse import dia_array, eye_array, csr_array
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy.sparse.linalg._eigen.lobpcg import lobpcg
from scipy.sparse.linalg._eigen.lobpcg.lobpcg import (_b_orthonormalize,
                                                      _add_product_inplace)
from scipy.sparse.linalg._special_sparse_arrays import (Sakurai,
                                                        MikotaPair)

_IS_32BIT = (sys.maxsize < 2**32)

INT_DTYPES = (np.intc, np.long, np.longlong, np.uintc, np.ulong, np.ulonglong)
# np.half is unsupported on many test systems so excluded
REAL_DTYPES = (np.float32, np.float64, np.longdouble)
COMPLEX_DTYPES = (np.complex64, np.complex128, np.clongdouble)
INEXACTDTYPES = REAL_DTYPES + COMPLEX_DTYPES
ALLDTYPES = INT_DTYPES + INEXACTDTYPES


def sign_align(A, B):
    """Align signs of columns of A match those of B: column-wise remove
    sign of A by multiplying with its sign then multiply in sign of B.
    """
    return np.array([col_A * np.sign(col_A[0]) * np.sign(col_B[0])
                     for col_A, col_B in zip(A.T, B.T)]).T

def ElasticRod(n):
    """Build the matrices for the generalized eigenvalue problem of the
    fixed-free elastic rod vibration model.
    """
    L = 1.0
    le = L/n
    rho = 7.85e3
    S = 1.e-4
    E = 2.1e11
    mass = rho*S*le/6.
    k = E*S/le
    A = k*(diag(r_[2.*ones(n-1), 1])-diag(ones(n-1), 1)-diag(ones(n-1), -1))
    B = mass*(diag(r_[4.*ones(n-1), 2])+diag(ones(n-1), 1)+diag(ones(n-1), -1))
    return A, B


@pytest.mark.filterwarnings("ignore:The problem size")
@pytest.mark.parametrize("n", [10, 20])
@pytest.mark.filterwarnings("ignore:Exited at iteration")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_ElasticRod(n):
    """Check eigh vs. lobpcg consistency for elastic rod model.
    """
    A, B = ElasticRod(n)
    m = 2
    rnd = np.random.RandomState(0)
    X = rnd.standard_normal((n, m))
    eigvals, _ = lobpcg(A, X, B=B, tol=1e-2, maxiter=50, largest=False)
    eigvals.sort()
    w, _ = eigh(A, b=B)
    w.sort()
    assert_almost_equal(w[:int(m/2)], eigvals[:int(m/2)], decimal=2)


@pytest.mark.parametrize("n", [50])
@pytest.mark.parametrize("m", [1, 2, 10])
@pytest.mark.filterwarnings("ignore:Casting complex values to real")
@pytest.mark.filterwarnings("ignore::DeprecationWarning")
@pytest.mark.parametrize("Vdtype", INEXACTDTYPES)
@pytest.mark.parametrize("Bdtype", ALLDTYPES)
@pytest.mark.parametrize("BVdtype", INEXACTDTYPES)
def test_b_orthonormalize(n, m, Vdtype, Bdtype, BVdtype):
    """Test B-orthonormalization by Cholesky with callable 'B'.
    The function '_b_orthonormalize' is key in LOBPCG but may
    lead to numerical instabilities. The input vectors are often
    badly scaled, so the function needs scale-invariant Cholesky;
    see https://netlib.org/lapack/lawnspdf/lawn14.pdf.
    """
    rnd = np.random.RandomState(0)
    X = rnd.standard_normal((n, m)).astype(Vdtype)
    Xcopy = np.copy(X)
    vals = np.arange(1, n+1, dtype=float)
    B = dia_array(([vals], [0]), shape=(n, n)).astype(Bdtype)
    BX = B @ X
    BX = BX.astype(BVdtype)
    is_all_complex = (np.issubdtype(Vdtype, np.complexfloating) and
                     np.issubdtype(BVdtype, np.complexfloating))
    is_all_notcomplex = (not np.issubdtype(Vdtype, np.complexfloating) and
                        not np.issubdtype(Bdtype, np.complexfloating) and
                        not np.issubdtype(BVdtype, np.complexfloating))

    # All complex or all not complex can calculate in-place
    check_inplace = is_all_complex or is_all_notcomplex
    # np.longdouble tol cannot be achieved on most systems
    atol = m * n * max(np.finfo(Vdtype).eps,
                       np.finfo(BVdtype).eps,
                       np.finfo(np.float64).eps)

    Xo, BXo, *_ = _b_orthonormalize(lambda v: B @ v, X, BX)
    if check_inplace:
        # Check in-place
        assert_equal(X, Xo)
        assert_equal(id(X), id(Xo))
        assert_equal(BX, BXo)
        assert_equal(id(BX), id(BXo))
    # Check BXo
    assert_allclose(B @ Xo, BXo, atol=atol, rtol=atol)
    # Check B-orthonormality
    assert_allclose(Xo.T.conj() @ B @ Xo, np.identity(m),
                    atol=atol, rtol=atol)
    # Repeat without BX in outputs
    X = np.copy(Xcopy)
    Xo1, BXo1, *_ = _b_orthonormalize(lambda v: B @ v, X)
    assert_allclose(Xo, Xo1, atol=atol, rtol=atol)
    assert_allclose(BXo, BXo1, atol=atol, rtol=atol)
    if check_inplace:
        # Check in-place.
        assert_equal(X, Xo1)
        assert_equal(id(X), id(Xo1))
    # Check BXo1
    assert_allclose(B @ Xo1, BXo1, atol=atol, rtol=atol)

    # Introduce column-scaling in X
    scaling = 1.0 / np.geomspace(10, 1e10, num=m)
    X = Xcopy * scaling
    X = X.astype(Vdtype)
    BX = B @ X
    BX = BX.astype(BVdtype)
    # Check scaling-invariance of Cholesky-based orthonormalization, and that
    # it does not warn of an ill-conditioned matrix, gh-27325
    Xo1, BXo1, *_ = _b_orthonormalize(lambda v: B @ v, X, BX)
    # The output should be the same, up the signs of the columns
    Xo1 =  sign_align(Xo1, Xo)
    assert_allclose(Xo, Xo1, atol=atol, rtol=atol)
    BXo1 =  sign_align(BXo1, BXo)
    assert_allclose(BXo, BXo1, atol=atol, rtol=atol)


@pytest.mark.filterwarnings("ignore:Exited at iteration 0")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_nonhermitian_warning(capsys):
    """Check the warning of a Ritz matrix being not Hermitian
    by feeding a non-Hermitian input matrix.
    Also check stdout since verbosityLevel=1 and lack of stderr.
    """
    n = 10
    X = np.arange(n * 2).reshape(n, 2).astype(np.float32)
    A = np.arange(n * n).reshape(n, n).astype(np.float32)
    with pytest.warns(UserWarning, match="Matrix gramA"):
        _, _ = lobpcg(A, X, verbosityLevel=1, maxiter=0)
    out, err = capsys.readouterr()  # Capture output
    assert out.startswith("Solving standard eigenvalue")  # Test stdout
    assert err == ''  # Test empty stderr
    # Make the matrix symmetric and the UserWarning disappears.
    A += A.T
    _, _ = lobpcg(A, X, verbosityLevel=1, maxiter=0)
    out, err = capsys.readouterr()  # Capture output
    assert out.startswith("Solving standard eigenvalue")  # Test stdout
    assert err == ''  # Test empty stderr


def test_regression():
    """Check the eigenvalue of the identity matrix is one.
    """
    # https://mail.python.org/pipermail/scipy-user/2010-October/026944.html
    n = 10
    X = np.ones((n, 1))
    A = np.identity(n)
    w, _ = lobpcg(A, X)
    assert_allclose(w, [1])


@pytest.mark.filterwarnings("ignore:The problem size")
@pytest.mark.parametrize('n, m, m_excluded', [(30, 4, 3), (4, 2, 0)])
def test_diagonal(n, m, m_excluded):
    """Test ``m - m_excluded`` eigenvalues and eigenvectors of
    diagonal matrices of the size ``n`` varying matrix formats:
    dense array, spare matrix, and ``LinearOperator`` for both
    matrixes in the generalized eigenvalue problem ``Av = cBv``
    and for the preconditioner.
    """
    rnd = np.random.RandomState(0)

    # Define the generalized eigenvalue problem Av = cBv
    # where (c, v) is a generalized eigenpair,
    # A is the diagonal matrix whose entries are 1,...n,
    # B is the identity matrix.
    vals = np.arange(1, n+1, dtype=float)
    A_s = dia_array(([vals], [0]), shape=(n, n))
    A_a = A_s.toarray()

    def A_f(x):
        return A_s @ x

    A_lo = LinearOperator(matvec=A_f,
                          matmat=A_f,
                          shape=(n, n), dtype=float)

    B_a = eye_array(n)
    B_s = csr_array(B_a)

    def B_f(x):
        return B_a @ x

    B_lo = LinearOperator(matvec=B_f,
                          matmat=B_f,
                          shape=(n, n), dtype=float)

    # Let the preconditioner M be the inverse of A.
    M_s = dia_array(([1./vals], [0]), shape=(n, n))
    M_a = M_s.toarray()

    def M_f(x):
        return M_s @ x

    M_lo = LinearOperator(matvec=M_f,
                          matmat=M_f,
                          shape=(n, n), dtype=float)

    # Pick random initial vectors.
    X = rnd.normal(size=(n, m))

    # Require that the returned eigenvectors be in the orthogonal complement
    # of the first few standard basis vectors.
    if m_excluded > 0:
        Y = np.eye(n, m_excluded)
    else:
        Y = None

    for A in [A_a, A_s, A_lo]:
        for B in [B_a, B_s, B_lo]:
            for M in [M_a, M_s, M_lo]:
                eigvals, vecs = lobpcg(A, X, B, M=M, Y=Y,
                                       maxiter=40, largest=False)

                assert_allclose(eigvals, np.arange(1+m_excluded,
                                                   1+m_excluded+m))
                _check_eigen(A, eigvals, vecs, rtol=1e-3, atol=1e-3)


def _check_eigen(M, w, V, rtol=1e-8, atol=1e-14):
    """Check if the eigenvalue residual is small.
    """
    mult_wV = np.multiply(w, V)
    dot_MV = M.dot(V)
    assert_allclose(mult_wV, dot_MV, rtol=rtol, atol=atol)


def _check_fiedler(n, p):
    """Check the Fiedler vector computation.
    """
    # This is not necessarily the recommended way to find the Fiedler vector.
    col = np.zeros(n)
    col[1] = 1
    A = toeplitz(col)
    D = np.diag(A.sum(axis=1))
    L = D - A
    # Compute the full eigendecomposition using tricks, e.g.
    # http://www.cs.yale.edu/homes/spielman/561/2009/lect02-09.pdf
    tmp = np.pi * np.arange(n) / n
    analytic_w = 2 * (1 - np.cos(tmp))
    analytic_V = np.cos(np.outer(np.arange(n) + 1/2, tmp))
    _check_eigen(L, analytic_w, analytic_V)
    # Compute the full eigendecomposition using eigh.
    eigh_w, eigh_V = eigh(L)
    _check_eigen(L, eigh_w, eigh_V)
    # Check that the first eigenvalue is near zero and that the rest agree.
    assert_array_less(np.abs([eigh_w[0], analytic_w[0]]), 1e-14)
    assert_allclose(eigh_w[1:], analytic_w[1:])

    # Check small lobpcg eigenvalues.
    X = analytic_V[:, :p]
    lobpcg_w, lobpcg_V = lobpcg(L, X, largest=False)
    assert_equal(lobpcg_w.shape, (p,))
    assert_equal(lobpcg_V.shape, (n, p))
    _check_eigen(L, lobpcg_w, lobpcg_V)
    assert_array_less(np.abs(np.min(lobpcg_w)), 1e-14)
    assert_allclose(np.sort(lobpcg_w)[1:], analytic_w[1:p])

    # Check large lobpcg eigenvalues.
    X = analytic_V[:, -p:]
    lobpcg_w, lobpcg_V = lobpcg(L, X, largest=True)
    assert_equal(lobpcg_w.shape, (p,))
    assert_equal(lobpcg_V.shape, (n, p))
    _check_eigen(L, lobpcg_w, lobpcg_V)
    assert_allclose(np.sort(lobpcg_w), analytic_w[-p:])

    # Look for the Fiedler vector using good but not exactly correct guesses.
    fiedler_guess = np.concatenate((np.ones(n//2), -np.ones(n-n//2)))
    X = np.vstack((np.ones(n), fiedler_guess)).T
    lobpcg_w, _ = lobpcg(L, X, largest=False)
    # Mathematically, the smaller eigenvalue should be zero
    # and the larger should be the algebraic connectivity.
    lobpcg_w = np.sort(lobpcg_w)
    assert_allclose(lobpcg_w, analytic_w[:2], atol=1e-14)


def test_fiedler_small_8():
    """Check the dense workaround path for small matrices.
    """
    # This triggers the dense path because 8 < 2*5.
    with pytest.warns(UserWarning, match="The problem size"):
        _check_fiedler(8, 2)


def test_fiedler_large_12():
    """Check the dense workaround path avoided for non-small matrices.
    """
    # This does not trigger the dense path, because 2*5 <= 12.
    _check_fiedler(12, 2)


@pytest.mark.filterwarnings("ignore:Failed at iteration")
@pytest.mark.filterwarnings("ignore:Exited at iteration")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_failure_to_run_iterations():
    """Check that the code exits gracefully without breaking. Issue #10974.
    The code may or not issue a warning, filtered out. Issue #15935, #17954.
    """
    rnd = np.random.RandomState(0)
    X = rnd.standard_normal((100, 10))
    A = X @ X.T
    Q = rnd.standard_normal((X.shape[0], 4))
    eigenvalues, _ = lobpcg(A, Q, maxiter=40, tol=1e-12)
    assert np.max(eigenvalues) > 0


def test_failure_to_run_iterations_nonsymmetric():
    """Check that the code exists gracefully without breaking
    if the matrix in not symmetric.
    """
    A = np.zeros((10, 10))
    A[0, 1] = 1
    Q = np.ones((10, 1))
    msg = "Exited at iteration 2|Exited postprocessing with accuracies.*"
    with pytest.warns(UserWarning, match=msg):
        eigenvalues, _ = lobpcg(A, Q, maxiter=20)
    assert np.max(eigenvalues) > 0


@pytest.mark.filterwarnings("ignore:The problem size")
def test_hermitian():
    """Check complex-value Hermitian cases.
    """
    rnd = np.random.RandomState(0)

    sizes = [3, 12]
    ks = [1, 2]
    gens = [True, False]

    for s, k, gen, dh, dx, db in (
        itertools.product(sizes, ks, gens, gens, gens, gens)
    ):
        H = rnd.random((s, s)) + 1.j * rnd.random((s, s))
        H = 10 * np.eye(s) + H + H.T.conj()
        H = H.astype(np.complex128) if dh else H.astype(np.complex64)

        X = rnd.standard_normal((s, k))
        X = X + 1.j * rnd.standard_normal((s, k))
        X = X.astype(np.complex128) if dx else X.astype(np.complex64)

        if not gen:
            B = np.eye(s)
            w, v = lobpcg(H, X, maxiter=99, verbosityLevel=0)
            # Also test mixing complex H with real B.
            wb, _ = lobpcg(H, X, B, maxiter=99, verbosityLevel=0)
            assert_allclose(w, wb, rtol=1e-6)
            w0, _ = eigh(H)
        else:
            B = rnd.random((s, s)) + 1.j * rnd.random((s, s))
            B = 10 * np.eye(s) + B.dot(B.T.conj())
            B = B.astype(np.complex128) if db else B.astype(np.complex64)
            w, v = lobpcg(H, X, B, maxiter=99, verbosityLevel=0)
            w0, _ = eigh(H, B)

        for wx, vx in zip(w, v.T):
            # Check eigenvector
            assert_allclose(np.linalg.norm(H.dot(vx) - B.dot(vx) * wx)
                            / np.linalg.norm(H.dot(vx)),
                            0, atol=5e-2, rtol=0)

            # Compare eigenvalues
            j = np.argmin(abs(w0 - wx))
            assert_allclose(wx, w0[j], rtol=1e-4)


# The n=5 case tests the alternative small matrix code path that uses eigh().
@pytest.mark.filterwarnings("ignore:The problem size")
@pytest.mark.parametrize('n, atol', [(20, 1e-3), (5, 1e-8)])
def test_eigsh_consistency(n, atol):
    """Check eigsh vs. lobpcg consistency.
    """
    vals = np.arange(1, n+1, dtype=np.float64)
    A = dia_array((vals, 0), shape=(n, n))
    rnd = np.random.RandomState(0)
    X = rnd.standard_normal((n, 2))
    lvals, lvecs = lobpcg(A, X, largest=True, maxiter=100)
    vals, _ = eigsh(A, k=2)

    _check_eigen(A, lvals, lvecs, atol=atol, rtol=0)
    assert_allclose(np.sort(vals), np.sort(lvals), atol=1e-14)


def test_verbosity():
    """Check that nonzero verbosity level code runs.
    """
    rnd = np.random.RandomState(0)
    X = rnd.standard_normal((10, 10))
    A = X @ X.T
    Q = rnd.standard_normal((X.shape[0], 1))
    msg = "Exited at iteration.*|Exited postprocessing with accuracies.*"
    with pytest.warns(UserWarning, match=msg):
        _, _ = lobpcg(A, Q, maxiter=3, verbosityLevel=9)


@pytest.mark.xfail(_IS_32BIT and sys.platform == 'win32',
                   reason="tolerance violation on windows")
@pytest.mark.xfail(platform.machine() == 'ppc64le',
                   reason="fails on ppc64le")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_tolerance_float32():
    """Check lobpcg for attainable tolerance in float32.
    """
    rnd = np.random.RandomState(0)
    n = 50
    m = 3
    vals = -np.arange(1, n + 1)
    A = dia_array(([vals], [0]), shape=(n, n))
    A = A.astype(np.float32)
    X = rnd.standard_normal((n, m))
    X = X.astype(np.float32)
    eigvals, _ = lobpcg(A, X, tol=1.25e-5, maxiter=50, verbosityLevel=0)
    assert_allclose(eigvals, -np.arange(1, 1 + m), atol=2e-5, rtol=1e-5)


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
@pytest.mark.parametrize("vdtype", INEXACTDTYPES)
@pytest.mark.parametrize("mdtype", ALLDTYPES)
@pytest.mark.parametrize("arr_type", [np.array,
                                      sparse.csr_array,
                                      sparse.coo_array])
def test_dtypes(vdtype, mdtype, arr_type):
    """Test lobpcg in various dtypes.
    """
    rnd = np.random.RandomState(0)
    n = 12
    m = 2
    A = arr_type(np.diag(np.arange(1, n + 1)).astype(mdtype))
    X = rnd.random((n, m))
    X = X.astype(vdtype)
    eigvals, eigvecs = lobpcg(A, X, tol=1e-2, largest=False)
    assert_allclose(eigvals, np.arange(1, 1 + m), atol=1e-1)
    # eigenvectors must be nearly real in any case
    assert_allclose(np.sum(np.abs(eigvecs - eigvecs.conj())), 0, atol=1e-2)


@pytest.mark.filterwarnings("ignore:Exited at iteration")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_inplace_warning():
    """Check lobpcg gives a warning in '_b_orthonormalize'
    that in-place orthogonalization is impossible due to dtype mismatch.
    """
    rnd = np.random.RandomState(0)
    n = 6
    m = 1
    vals = -np.arange(1, n + 1)
    A = dia_array(([vals], [0]), shape=(n, n))
    A = A.astype(np.cdouble)
    X = rnd.standard_normal((n, m))
    with pytest.warns(UserWarning, match="Inplace update"):
        eigvals, _ = lobpcg(A, X, maxiter=2, verbosityLevel=1)


def test_maxit():
    """Check lobpcg if maxit=maxiter runs maxiter iterations and
    if maxit=None runs 20 iterations (the default)
    by checking the size of the iteration history output, which should
    be the number of iterations plus 3 (initial, final, and postprocessing)
    typically when maxiter is small and the choice of the best is passive.
    """
    rnd = np.random.RandomState(0)
    n = 50
    m = 4
    vals = -np.arange(1, n + 1)
    A = dia_array(([vals], [0]), shape=(n, n))
    A = A.astype(np.float32)
    X = rnd.standard_normal((n, m))
    X = X.astype(np.float64)
    msg = "Exited at iteration.*|Exited postprocessing with accuracies.*"
    for maxiter in range(1, 4):
        with pytest.warns(UserWarning, match=msg):
            _, _, l_h, r_h = lobpcg(A, X, tol=1e-8, maxiter=maxiter,
                                    retLambdaHistory=True,
                                    retResidualNormsHistory=True)
        assert_allclose(np.shape(l_h)[0], maxiter+3)
        assert_allclose(np.shape(r_h)[0], maxiter+3)
    with pytest.warns(UserWarning, match=msg):
        l, _, l_h, r_h = lobpcg(A, X, tol=1e-8,
                                retLambdaHistory=True,
                                retResidualNormsHistory=True)
    assert_allclose(np.shape(l_h)[0], 20+3)
    assert_allclose(np.shape(r_h)[0], 20+3)
    # Check that eigenvalue output is the last one in history
    assert_allclose(l, l_h[-1])
    # Make sure that both history outputs are lists
    assert isinstance(l_h, list)
    assert isinstance(r_h, list)
    # Make sure that both history lists are arrays-like
    assert_allclose(np.shape(l_h), np.shape(np.asarray(l_h)))
    assert_allclose(np.shape(r_h), np.shape(np.asarray(r_h)))


@pytest.mark.xslow
@pytest.mark.filterwarnings("ignore:Exited at iteration")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_sakurai():
    """Check lobpcg and eighs accuracy for the Sakurai example
    already used in `benchmarks/benchmarks/sparse_linalg_lobpcg.py`.
    """
    n = 50
    tol = 100 * n * n * n* np.finfo(float).eps
    sakurai_obj = Sakurai(n, dtype='int')
    A = sakurai_obj
    m = 3
    ee = sakurai_obj.eigenvalues(3)
    rng = np.random.default_rng(0)
    X = rng.normal(size=(n, m))
    el, _ = lobpcg(A, X, tol=1e-9, maxiter=5000, largest=False)
    accuracy = max(abs(ee - el) / ee)
    assert_allclose(accuracy, 0., atol=tol)
    a_l = LinearOperator((n, n), matvec=A, matmat=A, dtype='float64')
    ea, _ = eigsh(a_l, k=m, which='SA', tol=1e-9, maxiter=15000,
                  v0 = rng.normal(size=(n, 1)))
    accuracy = max(abs(ee - ea) / ee)
    assert_allclose(accuracy, 0., atol=tol)


@pytest.mark.parametrize("n", [500, 1000])
@pytest.mark.filterwarnings("ignore:Exited at iteration")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_sakurai_inverse(n):
    """Check lobpcg and eighs accuracy for the sakurai_inverse example
    already used in `benchmarks/benchmarks/sparse_linalg_lobpcg.py`.
    """
    def a(x):
        return cho_solve_banded((c, False), x)
    tol = 100 * n * n * n* np.finfo(float).eps
    sakurai_obj = Sakurai(n)
    A = sakurai_obj.tobanded().astype(np.float64)
    m = 3
    ee = sakurai_obj.eigenvalues(3)
    rng = np.random.default_rng(0)
    X = rng.normal(size=(n, m))
    c = cholesky_banded(A)
    el, _ = lobpcg(a, X, tol=1e-9, maxiter=8)
    accuracy = max(abs(ee - 1. / el) / ee)
    assert_allclose(accuracy, 0., atol=tol)
    a_l = LinearOperator((n, n), matvec=a, matmat=a, dtype='float64')
    ea, _ = eigsh(a_l, k=m, which='LA', tol=1e-9, maxiter=8,
                  v0 = rng.normal(size=(n, 1)))
    accuracy = max(abs(ee - np.sort(1. / ea)) / ee)
    assert_allclose(accuracy, 0., atol=tol)


@pytest.mark.filterwarnings("ignore:The problem size")
@pytest.mark.parametrize("n", [10, 20, 128, 256, 512, 1024, 2048])
@pytest.mark.filterwarnings("ignore:Exited at iteration")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_MikotaPair(n):
    """Check lobpcg and eighs accuracy for the Mikota example
    already used in `benchmarks/benchmarks/sparse_linalg_lobpcg.py`.
    """
    def a(x):
        return cho_solve_banded((c, False), x)
    mik = MikotaPair(n)
    mik_k = mik.k
    mik_m = mik.m
    Ac = mik_k
    Bc = mik_m
    Ab = mik_k.tobanded()
    eigenvalues = mik.eigenvalues
    if n == 10:
        m = 3 # lobpcg calls eigh
    elif n == 20:
        m = 2
    else:
        m = 10
    ee = eigenvalues(m)
    tol = 100 * m * n * n * np.finfo(float).eps
    rng = np.random.default_rng(0)
    X = rng.normal(size=(n, m))
    c = cholesky_banded(Ab.astype(np.float32))
    el, _ = lobpcg(Ac, X, Bc, M=a, tol=1e-4,
                   maxiter=40, largest=False)
    accuracy = max(abs(ee - el) / ee)
    assert_allclose(accuracy, 0., atol=tol)
    B = LinearOperator((n, n), matvec=Bc, matmat=Bc, dtype='float64')
    A = LinearOperator((n, n), matvec=Ac, matmat=Ac, dtype='float64')
    c = cholesky_banded(Ab)
    a_l = LinearOperator((n, n), matvec=a, matmat=a, dtype='float64')
    ea, _ = eigsh(B, k=m, M=A, Minv=a_l, which='LA', tol=1e-4, maxiter=50,
                  v0 = rng.normal(size=(n, 1)))
    accuracy = max(abs(ee - np.sort(1./ea)) / ee)
    assert_allclose(accuracy, 0., atol=tol)


@pytest.mark.slow
@pytest.mark.parametrize("n", [15])
@pytest.mark.parametrize("m", [1, 2])
@pytest.mark.filterwarnings("ignore:Exited at iteration")
@pytest.mark.filterwarnings("ignore:Exited postprocessing")
def test_diagonal_data_types(n, m):
    """Check lobpcg for diagonal matrices for all matrix types.
    Constraints are imposed, so a dense eigensolver eig cannot run.
    """
    rnd = np.random.RandomState(0)
    # Define the generalized eigenvalue problem Av = cBv
    # where (c, v) is a generalized eigenpair,
    # and where we choose A  and B to be diagonal.
    vals = np.arange(1, n + 1)

    list_sparse_format = ['bsr', 'coo', 'csc', 'csr', 'dia', 'dok', 'lil']
    for s_f_i, s_f in enumerate(list_sparse_format):

        As64 = dia_array(([vals * vals], [0]), shape=(n, n)).asformat(s_f)
        As32 = As64.astype(np.float32)
        Af64 = As64.toarray()
        Af32 = Af64.astype(np.float32)

        def As32f(x):
            return As32 @ x
        As32LO = LinearOperator(matvec=As32f,
                                matmat=As32f,
                                shape=(n, n),
                                dtype=As32.dtype)

        listA = [Af64, As64, Af32, As32, As32f, As32LO, lambda v: As32 @ v]

        Bs64 = dia_array(([vals], [0]), shape=(n, n)).asformat(s_f)
        Bf64 = Bs64.toarray()
        Bs32 = Bs64.astype(np.float32)

        def Bs32f(x):
            return Bs32 @ x
        Bs32LO = LinearOperator(matvec=Bs32f,
                                matmat=Bs32f,
                                shape=(n, n),
                                dtype=Bs32.dtype)
        listB = [Bf64, Bs64, Bs32, Bs32f, Bs32LO, lambda v: Bs32 @ v]

        # Define the preconditioner function as LinearOperator.
        Ms64 = dia_array(([1./vals], [0]), shape=(n, n)).asformat(s_f)

        def Ms64precond(x):
            return Ms64 @ x
        Ms64precondLO = LinearOperator(matvec=Ms64precond,
                                       matmat=Ms64precond,
                                       shape=(n, n),
                                       dtype=Ms64.dtype)
        Mf64 = Ms64.toarray()

        def Mf64precond(x):
            return Mf64 @ x
        Mf64precondLO = LinearOperator(matvec=Mf64precond,
                                       matmat=Mf64precond,
                                       shape=(n, n),
                                       dtype=Mf64.dtype)
        Ms32 = Ms64.astype(np.float32)

        def Ms32precond(x):
            return Ms32 @ x
        Ms32precondLO = LinearOperator(matvec=Ms32precond,
                                       matmat=Ms32precond,
                                       shape=(n, n),
                                       dtype=Ms32.dtype)
        Mf32 = Ms32.toarray()

        def Mf32precond(x):
            return Mf32 @ x
        Mf32precondLO = LinearOperator(matvec=Mf32precond,
                                       matmat=Mf32precond,
                                       shape=(n, n),
                                       dtype=Mf32.dtype)
        listM = [None, Ms64, Ms64precondLO, Mf64precondLO, Ms64precond,
                 Ms32, Ms32precondLO, Mf32precondLO, Ms32precond]

        # Setup matrix of the initial approximation to the eigenvectors
        # (cannot be sparse array).
        Xf64 = rnd.random((n, m))
        Xf32 = Xf64.astype(np.float32)
        listX = [Xf64, Xf32]

        # Require that the returned eigenvectors be in the orthogonal complement
        # of the first few standard basis vectors (cannot be sparse array).
        m_excluded = 3
        Yf64 = np.eye(n, m_excluded, dtype=float)
        Yf32 = np.eye(n, m_excluded, dtype=np.float32)
        listY = [Yf64, Yf32]

        tests = list(itertools.product(listA, listB, listM, listX, listY))

        for A, B, M, X, Y in tests:
            # This is one of the slower tests because there are >1,000 configs
            # to test here. Flip a biased coin to decide whether to run  each
            # test to get decent coverage in less time.
            if rnd.random() < 0.98:
                continue  # too many tests
            eigvals, _ = lobpcg(A, X, B=B, M=M, Y=Y, tol=1e-4,
                                maxiter=100, largest=False)
            assert_allclose(eigvals,
                            np.arange(1 + m_excluded, 1 + m_excluded + m),
                            atol=1e-5)


@pytest.mark.filterwarnings("ignore:Exited")
@pytest.mark.parametrize("constraints", [False, True])
def test_X_not_modified(constraints):
    """Check that lobpcg does not modify `X`, gh-27264.
    `X` is a view, so that its parent array is checked too.
    """
    rng = np.random.default_rng(0)
    n, m = 30, 2
    A = diag(np.arange(1.0, n + 1))
    Y = rng.standard_normal((n, 1)) if constraints else None
    parent = rng.standard_normal((n, 2 * m))
    parent_copy = parent.copy()
    lobpcg(A, parent[:, :m], Y=Y, largest=False, maxiter=5)
    assert_equal(parent, parent_copy)


@pytest.mark.parametrize("generalized", [False, True])
def test_constraints_not_invariant(generalized):
    """Check convergence with constraints `Y` whose span is not invariant,
    with the exact preconditioner of the unconstrained problem, gh-27265.
    """
    n, m = 60, 3
    A = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    B = None
    if generalized:
        B = (4 * np.eye(n) + np.eye(n, k=1) + np.eye(n, k=-1)) / 6
    BB = np.eye(n) if B is None else B
    t = np.linspace(-1, 1, n)
    Y = np.column_stack([np.ones(n), t, np.sin(2 * t)])
    N = null_space((BB @ Y).T)
    w, W = eigh(N.T @ A @ N, N.T @ BB @ N)
    exact, exact_vectors = w[:m], N @ W[:, :m]
    c = cho_factor(A)
    X = np.random.default_rng(0).standard_normal((n, m))
    eigvals, V = lobpcg(A, X, B=B, M=lambda r: cho_solve(c, r), Y=Y,
                        tol=1e-8, maxiter=50, largest=False)
    angles = [subspace_angles(V[:, [j]], exact_vectors[:, [j]])[0]
              for j in range(m)]
    assert_allclose(angles, 0, atol=1e-6)
    assert_allclose(eigvals, exact, rtol=1e-10)
    assert_allclose(Y.T @ BB @ V, 0, atol=1e-12)


@pytest.mark.parametrize("m, restartControl, seed", [(1, 2, 7), (2, 1, 3), (2, 0, 3)])
def test_restartControl(m, restartControl, seed):
    """Check that a residual-jump restart does not drop P for the rest of
    the run, so that lobpcg still converges, gh-27266.
    """
    n = 50
    vals = np.arange(1.0, n + 1)
    X = np.random.default_rng(seed).standard_normal((n, m))
    eigvals, _ = lobpcg(diag(vals), X, tol=1e-6, maxiter=100, largest=False,
                        restartControl=restartControl)
    assert_allclose(eigvals, vals[:m], rtol=1e-10)


@pytest.mark.parametrize("seed", [5, 7, 19, 63, 80, 81])
def test_ritz_values_past_convergence(seed, monkeypatch):
    """Check that the Ritz values stay above the smallest eigenvalue when
    the iterations continue past convergence, gh-27268.
    """
    n, m = 60, 3
    A = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    smallest = 2 - 2 * np.cos(np.pi / (n + 1))
    c = cho_factor(A)
    module = sys.modules[lobpcg.__module__]
    eigh_orig = module.eigh
    ritz = []

    def recording_eigh(a, b=None, **kwargs):
        w, v = eigh_orig(a, b, **kwargs)
        # The Rayleigh-Ritz steps of the iterations, with b: lobpcg also
        # calls eigh without b on the Gram matrix of numerically dependent
        # residuals or directions, whose eigenvalues are no Ritz values,
        # gh-27325.
        if b is not None:
            ritz.append(w.min())
        return w, v

    monkeypatch.setattr(module, "eigh", recording_eigh)
    X = np.random.default_rng(seed).standard_normal((n, m))
    with pytest.warns(UserWarning, match="Exited"):
        lobpcg(A, X, M=lambda r: cho_solve(c, r), tol=1e-300, maxiter=120,
               largest=False)
    assert min(ritz) > smallest - 1e-8


@pytest.mark.parametrize("seed", [52, 81])
def test_ritz_values_float32(seed):
    """Check that in float32 the Ritz values up to the returned iterate stay
    near or above the smallest eigenvalue of a positive definite matrix,
    that the iterations do not stop early, and that the returned eigenvalues
    are accurate, gh-27325.
    """
    n, m = 50, 3
    sakurai = Sakurai(n)
    A = sakurai.tosparse().toarray().astype(np.float32)
    exact = np.sort(sakurai.eigenvalues(m))
    X = np.random.default_rng(seed).standard_normal((n, m)).astype(np.float32)
    with pytest.warns(UserWarning, match="Exited") as record:
        eigvals, _, history = lobpcg(A, X, tol=1e-9, maxiter=1999,
                                     largest=False, retLambdaHistory=True)
    assert not any("Failed" in str(w.message) for w in record)
    assert np.min(history) > exact[0] / 2
    assert_allclose(np.sort(eigvals), exact, rtol=1e-2)


@pytest.mark.parametrize("m", [2, 3, 4])
def test_laplacian_coordinate_start(m):
    """Check that lobpcg goes on when it runs out of space. From the first
    m coordinate vectors, the residuals of the 1-D Laplacian are all
    multiples of the next coordinate vector, so not of full rank, and the
    iterates gain one coordinate vector per step.
    """
    n = 100
    A = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    exact = 2 - 2 * np.cos(np.pi * np.arange(1, m + 1) / (n + 1))
    eigvals, _ = lobpcg(A, np.eye(n, m), tol=1e-6, maxiter=1000,
                        largest=False)
    assert_allclose(np.sort(eigvals), exact, rtol=1e-6)


@pytest.mark.parametrize("eps, m, d, start", [(1e-4, 4, 5, "cluster"),
                                              (1e-4, 4, 6, "cluster"),
                                              (1e-6, 3, 5, "cluster"),
                                              (1e-6, 4, 6, "generic")])
def test_perturbed_projector(eps, m, d, start):
    """Check that lobpcg goes on, and returns accurate eigenvalues, when it
    runs out of space on an orthogonal projector with its spectrum spread
    by eps: d eigenvalues in (0, eps] and n - d in (1, 1 + eps]. Once the
    m iterates lie in the invariant subspace of the d smallest, so do the
    residuals, orthogonal to the iterates: they span at most d - m < m
    directions. From the "cluster" start, in that subspace, this holds at
    the first step; from the "generic" start, a few steps later.
    """
    n = 100
    i = np.arange(1, n + 1)
    # The orthogonal matrix of the discrete sine transform DST-I.
    V = np.sqrt(2 / (n + 1)) * np.sin(np.pi * np.outer(i, i) / (n + 1))
    lam = np.concatenate([eps * np.arange(1, d + 1) / d,
                          1 + eps * np.arange(1, n - d + 1) / (n - d)])
    A = (V * lam) @ V.T
    A = (A + A.T) / 2
    if start == "cluster":
        X = V[:, :d] @ np.sin(np.outer(np.arange(1, d + 1),
                                       np.arange(1, m + 1)) + 3)
    else:
        X = np.sin(np.outer(i, np.arange(1, m + 1)) + 3)
    eigvals, _ = lobpcg(A, X, tol=1e-10, maxiter=100, largest=False)
    assert_allclose(np.sort(eigvals), lam[:m], rtol=1e-6)


@pytest.mark.parametrize("generalized", [False, True])
@pytest.mark.parametrize("eps, m, d, start", [(1e-4, 4, 5, "cluster"),
                                              (1e-6, 4, 6, "generic")])
def test_perturbed_projector_constraints(eps, m, d, start, generalized):
    """Check that lobpcg goes on, and returns accurate eigenvalues, when it
    runs out of space with constraints `Y`, as in test_perturbed_projector,
    with or without ``B = 2 I``. `Y` holds two eigenvectors of the cluster
    near 1, so the m smallest eigenvalues stay; the residuals and directions
    that lobpcg keeps when they are numerically dependent are then projected
    onto the B-orthogonal complement of `Y` again, gh-27325.
    """
    n = 100
    i = np.arange(1, n + 1)
    V = np.sqrt(2 / (n + 1)) * np.sin(np.pi * np.outer(i, i) / (n + 1))
    lam = np.concatenate([eps * np.arange(1, d + 1) / d,
                          1 + eps * np.arange(1, n - d + 1) / (n - d)])
    A = (V * lam) @ V.T
    A = (A + A.T) / 2
    if start == "cluster":
        X = V[:, :d] @ np.sin(np.outer(np.arange(1, d + 1),
                                       np.arange(1, m + 1)) + 3)
    else:
        X = np.sin(np.outer(i, np.arange(1, m + 1)) + 3)
    Y = V[:, d:d + 2]
    B = 2 * np.eye(n) if generalized else None
    eigvals, vecs = lobpcg(A, X, B=B, Y=Y, tol=1e-10, maxiter=100,
                           largest=False)
    scale = 2 if generalized else 1
    assert_allclose(np.sort(eigvals), lam[:m] / scale, rtol=1e-6)
    assert_allclose(Y.T @ (vecs if B is None else B @ vecs), 0, atol=1e-12)


@pytest.mark.filterwarnings("ignore:Exited")
@pytest.mark.filterwarnings("ignore:eigh failed")
@pytest.mark.parametrize("dtype, n, m, gap, maxiter, shift", [
    (np.float32, 50, 4, 1e5, 200, 1), (np.float32, 50, 4, 1e5, 200, 2),
    (np.float32, 50, 4, 1e5, 200, 3), (np.float64, 100, 2, 5e7, 300, 6),
    (np.float64, 100, 2, 5e7, 300, 14), (np.float64, 100, 2, 5e7, 300, 29),
    (np.float64, 100, 2, 5e7, 300, 49), (np.float64, 100, 2, 5e7, 300, 54)])
def test_large_norm_past_convergence(dtype, n, m, gap, maxiter, shift):
    """Check that the eigenvectors of a matrix of a large norm are not lost
    when the iterations go on past convergence with dependent residuals, as
    the Gram matrices become explicit whatever the norm, gh-27325.
    """
    d = 1e8 * np.r_[np.arange(1, m + 1), gap + np.arange(n - m)]
    X = np.sin(np.outer(np.arange(1, n + 1), np.arange(1, m + 1)) + shift)
    _, eigvecs = lobpcg(diag(d).astype(dtype), X.astype(dtype), tol=1e-30,
                        maxiter=maxiter, largest=False)
    # They are the first m coordinate vectors.
    assert_allclose(eigvecs[m:], 0, atol=1e-3)


@pytest.mark.filterwarnings("ignore:Exited")
@pytest.mark.parametrize("scale", [2.0**-33, 1.0, 2.0**33])
@pytest.mark.parametrize("shift", [1, 2, 3])
def test_attainable_accuracy_of_scaled_matrix(scale, shift):
    """Check that the attainable accuracy does not depend on the scaling of A,
    which requires that the switch to explicit Gram matrices does not, gh-27325.
    """
    n, m = 100, 3
    # A finite-difference matrix of the 1-D biharmonic operator, and its inverse.
    A = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    A = scale * (A @ A)
    X = np.sin(np.outer(np.arange(1, n + 1), np.arange(1, m + 1)) + shift)
    eigvals, eigvecs = lobpcg(A, X, M=np.linalg.inv(A), tol=1e-300, maxiter=40,
                              largest=False)
    assert_allclose(A @ eigvecs, eigvecs * eigvals,
                    atol=1e-14 * np.linalg.norm(A, 2))


@pytest.mark.filterwarnings("ignore:Exited")
@pytest.mark.parametrize("shift", [1, 2, 3])
def test_nearly_dependent_initial_approximations(shift):
    """Check that nearly dependent initial approximations, which are not
    accurately B-orthonormalized, do not limit the attainable accuracy, as
    the Gram matrices become explicit, gh-27325.
    """
    n, m = 100, 4
    d = np.arange(1.0, n + 1)
    X = np.sin(np.outer(np.arange(1, n + 1), np.arange(1, m + 1)) + shift)
    X[:, 1:] = X[:, :1] + 1e-6 * X[:, 1:]
    eigvals, eigvecs = lobpcg(diag(d), X, M=diag(1 / (d + 1)), tol=1e-300,
                              maxiter=60, largest=False)
    assert_allclose(eigvals, d[:m], rtol=1e-13)
    assert_allclose(eigvecs[m:], 0, atol=1e-13)


@pytest.mark.filterwarnings("ignore:Exited")
def test_converged_vectors_iterate_again():
    """Check that the residual norms meet the tolerance for double
    eigenvalues. The Rayleigh-Ritz method rotates the two vectors in an
    eigenspace arbitrarily, so that a converged one can change places with one
    still iterated, and must iterate again, gh-27325.
    """
    n, m, tol = 100, 2, 5e-11
    d = np.repeat(np.arange(1.0, n // 2 + 1), 2)
    for shift in range(1, 11):
        X = np.sin(np.outer(np.arange(1, n + 1), np.arange(1, m + 1)) + shift)
        eigvals, eigvecs = lobpcg(diag(d), X, tol=tol, maxiter=400,
                                  largest=False)
        # The returned iterate has the smallest mean residual norm, and the
        # last Rayleigh-Ritz step rotates its vectors, hence 2 * tol.
        residuals = d[:, np.newaxis] * eigvecs - eigvecs * eigvals
        assert np.linalg.norm(residuals, axis=0).max() < 2 * tol


@pytest.mark.filterwarnings("ignore:Exited")
def test_dependent_residuals_after_jump():
    """Check that dependent residuals are recomputed also after a jump of the
    residual norms, which recomputes only A X and B X, gh-27325.
    """
    # A errs in its products with the residuals of one step, along a
    # coordinate vector orthogonal to all iterates. That leaves the iterates
    # as they are, but makes the residuals of the next step, computed from the
    # updated A X, large and dependent.
    n, m, maxiter = 40, 3, 6
    d = np.arange(1.0, n + 1)
    X = np.random.default_rng(0).standard_normal((n, m))
    X[-1] = 0
    calls = []

    def A(x):
        calls.append(None)
        y = d[:, np.newaxis] * x
        if len(calls) == maxiter + 1:
            y[-1] += 1e8
        return y

    history = lobpcg(diag(d), X, tol=1e-300, maxiter=maxiter, largest=False,
                     restartControl=2, retResidualNormsHistory=True)[2]
    with pytest.warns(UserWarning, match="recomputing A X and B X"):
        _, _, history_jump = lobpcg(
            A, X, tol=1e-300, maxiter=maxiter, largest=False, restartControl=2,
            verbosityLevel=1, retResidualNormsHistory=True)
    # The norms of the residuals of the last step are recomputed as well.
    assert_allclose(history_jump[maxiter], history[maxiter], rtol=1e-6)


def test_best_iterate_after_recomputed_residuals():
    """Check that the residual norms recomputed after dependent residuals can
    make an iterate the best one, which lobpcg returns, gh-27325.
    """
    # A errs in its products with the residuals of the last two steps, along
    # a coordinate vector orthogonal to all iterates. That leaves the iterates
    # as they are, but makes the residuals of the next step, computed from the
    # updated A X, large and dependent, until A X is recomputed.
    n, m, maxiter = 40, 3, 6
    d = np.arange(1, n + 1, dtype=np.float32)
    X = np.random.default_rng(0).standard_normal((n, m)).astype(np.float32)
    X[-1] = 0
    calls = []

    def A(x):
        calls.append(None)
        y = d[:, np.newaxis] * x
        if len(calls) in (maxiter + 1, maxiter + 3):
            y[-1] += 1e5
        return y

    with pytest.warns(UserWarning) as record:
        _, _, history = lobpcg(A, X, tol=1e-9, maxiter=maxiter, largest=False,
                               verbosityLevel=1, retResidualNormsHistory=True)
    assert any("recomputing A X and B X" in str(w.message) for w in record)
    # The history ends with the norms of the best iterate, here that of the
    # last step, and with the final ones.
    assert len(history) == maxiter + 2
    assert np.mean(history[-1]) < np.mean(history[-3])


@pytest.mark.filterwarnings("ignore:Exited")
@pytest.mark.parametrize("generalized, peak", [(False, 8), (True, 11)])
def test_memory_monitor(generalized, peak, capsys):
    """Check that with verbosityLevel > 1 every multivector and small block
    allocated is reported released, apart from the returned eigenvectors,
    that at most `peak` named multivectors are referenced at once, and that
    a lower verbosityLevel reports nothing, gh-27362.
    """
    n, m = 100, 3
    A = diag(np.arange(1.0, n + 1))
    B = 2 * np.eye(n) if generalized else None
    X = np.random.default_rng(0).standard_normal((n, m))
    lobpcg(A, X, B=B, largest=False, maxiter=8, verbosityLevel=2)
    lines = [s for s in capsys.readouterr().out.splitlines()
             if s.startswith("lobpcg memory")]
    allocated = sum(": + " in s for s in lines)
    released = sum(": - " in s for s in lines)
    assert lines[-1].endswith("still referenced at return: blockVectorX")
    assert allocated == released + 1
    assert max(int(s.split("active: ")[1].split()[0])
               for s in lines[:-1]) <= peak
    lobpcg(A, X, B=B, largest=False, maxiter=8, verbosityLevel=1)
    assert "lobpcg memory" not in capsys.readouterr().out


@pytest.mark.filterwarnings("ignore:Exited")
@pytest.mark.parametrize("generalized", [False, True])
def test_memory_monitor_constraints(generalized, capsys):
    """As test_memory_monitor, with constraints `Y` and from an invariant
    subspace, so that P is reduced: A Y, used only for that, is released
    before the postprocessing, and only the eigenvectors are referenced at
    return, gh-27362.
    """
    n, m, d = 100, 4, 7
    A = diag(np.r_[np.arange(1.0, d + 1), np.arange(101.0, 101 + n - d)])
    B = 2 * np.eye(n) if generalized else None
    X = np.zeros((n, m))
    X[:d] = np.sin(np.outer(np.arange(1, d + 1), np.arange(1, m + 1)) + 3)
    with pytest.warns(UserWarning):
        lobpcg(A, X, B=B, Y=np.eye(n)[:, -2:], largest=False, tol=1e-300,
               maxiter=8, verbosityLevel=2)
    lines = [s for s in capsys.readouterr().out.splitlines()
             if s.startswith("lobpcg memory")]
    released = [s for s in lines if ": - blockVectorAY" in s]
    assert len(released) == 1 and "postprocessing" not in released[0]
    assert lines[-1].endswith("still referenced at return: blockVectorX")
    assert sum(": + " in s for s in lines) == sum(": - " in s for s in lines) + 1


def test_rayleigh_ritz_eigh_failure(monkeypatch):
    """Check that eigh gets the Gram matrices of each Rayleigh-Ritz step in
    Fortran order, to overwrite them in place, and that if eigh fails in a
    step with P, the restart without P recomputes the Gram blocks of [X R],
    which are released before eigh, gh-27362.
    """
    n, m = 100, 3
    A = diag(np.arange(1.0, n + 1))
    B = diag(np.linspace(1.0, 2.0, n))
    X = np.random.default_rng(0).standard_normal((n, m))
    module = sys.modules[lobpcg.__module__]
    eigh_orig = module.eigh
    steps_with_P = []

    def failing_eigh(a, b=None, **kwargs):
        # The steps of the iterations, not the final m-by-m step.
        if b is not None and a.shape[0] > m:
            assert a.flags.f_contiguous and b.flags.f_contiguous
            assert kwargs.get("overwrite_a") and kwargs.get("overwrite_b")
            if a.shape[0] > 2 * m:
                steps_with_P.append(a.shape[0])
                if len(steps_with_P) in (2, 4):
                    raise LinAlgError("forced failure")
        return eigh_orig(a, b, **kwargs)

    monkeypatch.setattr(module, "eigh", failing_eigh)
    with pytest.warns(UserWarning, match="eigh failed at iteration"):
        eigvals, _ = lobpcg(A, X, B=B, tol=1e-8, maxiter=200, largest=False,
                            verbosityLevel=1)
    assert len(steps_with_P) > 4
    assert_allclose(eigvals, eigh(A, B, eigvals_only=True)[:m], rtol=1e-7)


@pytest.mark.parametrize("drifted, generalized, scale", [
    ("A", False, 1.0), ("A", True, 1.0), ("B", True, 1.0),
    ("A", False, 1e-160),  # the squares of the entries of P^H A P underflow
])
def test_restart_on_drift(drifted, generalized, scale, capsys):
    """Check that a drifted A P or B P restarts every step with P without P.
    The warning names the drift rather than a failure of eigh, which is not
    called, and does not point to lobpcg.py. The other Gram blocks of P are
    not made, and only the eigenvectors are referenced at return, gh-27362.
    """
    n, m, maxiter = 100, 3, 8
    # With a slightly non-Hermitian operator, P^H A P or P^H B P is not
    # Hermitian, as if A P or B P had drifted.
    skew = 1e-4 * (np.eye(n, k=1) - np.eye(n, k=-1))
    A = scale * (diag(np.arange(1.0, n + 1)) + (skew if drifted == "A" else 0))
    B = 2 * np.eye(n) + (skew if drifted == "B" else 0) if generalized else None
    X = np.random.default_rng(0).standard_normal((n, m))
    with pytest.warns(UserWarning) as record:
        lobpcg(A, X, B=B, tol=1e-300, maxiter=maxiter, largest=False,
               verbosityLevel=2)
    messages = [str(w.message) for w in record]
    drift = ("A P drifted from A times P" if drifted == "A"
             else "B times the block vector drifted from its update")
    # Every step but the first has P, and drifts.
    assert sum(drift in s for s in messages) == maxiter
    assert not any("eigh failed" in s for s in messages)
    assert not any(w.filename == lobpcg.__code__.co_filename for w in record)
    lines = [s for s in capsys.readouterr().out.splitlines()
             if s.startswith("lobpcg memory")]
    assert not any(" gramXAP " in s or " gramRAP " in s for s in lines)
    assert lines[-1].endswith("still referenced at return: blockVectorX")
    assert sum(": + " in s for s in lines) == sum(": - " in s for s in lines) + 1


@pytest.mark.parametrize("dtype", [np.float32, np.float64,
                                   np.complex64, np.complex128])
@pytest.mark.parametrize("orders", ["CFC", "CCF", "FFF", "FCC"])
def test_add_product_inplace(dtype, orders):
    """Check that `_add_product_inplace` adds ``A @ B`` to `C` and returns
    `C`, for C- and F-ordered arrays, and with mixed dtypes, gh-27362.
    """
    rng = np.random.default_rng(0)

    def random(shape, order, dt=dtype):
        a = rng.standard_normal(shape)
        if np.dtype(dt).kind == "c":
            a = a + 1j * rng.standard_normal(shape)
        return np.asarray(a, dtype=dt, order=order)

    tol = 1e-12 if np.finfo(dtype).bits == 64 else 1e-5
    C, A, B = (random((40, 5), orders[0]), random((40, 3), orders[1]),
               random((3, 5), orders[2]))
    expected = C + A @ B
    assert _add_product_inplace(C, A, B) is C
    assert_allclose(C, expected, rtol=tol, atol=tol)
    # With A of another dtype, C += A @ B.
    C = random((40, 5), orders[0], np.complex128)
    A = random((40, 3), orders[1])
    expected = C + A @ B
    assert _add_product_inplace(C, A, B) is C
    assert_allclose(C, expected, rtol=tol, atol=tol)


@pytest.mark.parametrize("verbosityLevel", [0, 1])
def test_B_raises(verbosityLevel):
    """Check that an exception raised by `B` propagates, gh-27271."""
    n, m = 30, 2
    A = diag(np.arange(1.0, n + 1))
    X = np.random.default_rng(0).standard_normal((n, m))

    def B(x):
        raise RuntimeError("B failed")

    with pytest.raises(RuntimeError, match="B failed"):
        lobpcg(A, X, B=B, largest=False, verbosityLevel=verbosityLevel)


@pytest.mark.parametrize("verbosityLevel", [0, 1])
def test_nonfinite_A(verbosityLevel):
    """Check that non-finite values of `A X` are reported, gh-27272."""
    n, m = 30, 2
    vals = np.arange(1.0, n + 1)
    vals[0] = np.nan
    X = np.random.default_rng(0).standard_normal((n, m))
    with pytest.raises(ValueError, match="Non-finite"):
        lobpcg(diag(vals), X, largest=False, verbosityLevel=verbosityLevel)


@pytest.mark.filterwarnings("ignore:Exited")
def test_nonfinite_A_once():
    """Check that lobpcg stops with a warning, keeping its finite iterate,
    if `A` returns non-finite values in an iteration, gh-27272.
    """
    n, m = 30, 2
    vals = np.arange(1.0, n + 1)
    calls = []

    def A(x):
        calls.append(None)
        y = vals[:, np.newaxis] * x
        if len(calls) == 6:
            y[0] = np.nan
        return y

    X = np.random.default_rng(0).standard_normal((n, m))
    with pytest.warns(UserWarning, match="non-finite"):
        eigvals, _ = lobpcg(A, X, largest=False, maxiter=100)
    assert np.isfinite(eigvals).all()

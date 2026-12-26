import contextlib
import os
import re
import pytest

import numpy as np
from numpy.testing import assert_allclose, assert_equal
from pytest import raises as assert_raises
from scipy.linalg import LinAlgError, hilbert
from scipy.sparse.linalg import LinearOperator, svds, _svdp as _svdp_module
from scipy.sparse.linalg._svdp import _svdp
from scipy.sparse import csr_array, csc_array, diags_array, eye_array, kron


# dtype_flavour to tolerance
TOLS = {
    np.float32: 1e-4,
    np.float64: 1e-8,
    np.complex64: 1e-4,
    np.complex128: 1e-8,
}


def is_complex_type(dtype):
    return np.dtype(dtype).kind == "c"


def _random_matrix(m, n, dtype, rng):
    """Return a real or complex m by n random matrix, in double precision."""
    X = rng.standard_normal((m, n))
    if is_complex_type(dtype):
        X = X + 1j * rng.standard_normal((m, n))
    return X


def _random_orthonormal(m, n, dtype, rng):
    """Return an m by n matrix with orthonormal columns, in double precision."""
    return np.linalg.qr(_random_matrix(m, n, dtype, rng))[0]


_dtypes = []
for dtype_flavour in TOLS.keys():
    marks = []
    if is_complex_type(dtype_flavour):
        marks = [pytest.mark.slow]
    _dtypes.append(pytest.param(dtype_flavour, marks=marks,
                                id=dtype_flavour.__name__))
_dtypes = tuple(_dtypes)


# The test function here is adapted from the original Fortran PROPACK tests.
# It is not very robust to arbitrary seeding since partial reorthogonalization
# does not have a predictable upperbound on the number of iterations.
def check_svdp(n, m, constructor, dtype, k, irl_mode, which, f=0.8, rng=None):
    tol = TOLS[dtype]

    if rng is None:
        rng = np.random.default_rng(0)

    # Legacy clamp for the generator
    rng2 = np.random.default_rng(0)
    if is_complex_type(dtype):
        M = (- 5 + 10 * rng2.uniform(size=[n, m])
             - 5j + 10j * rng2.uniform(size=[n, m])).astype(dtype)
    else:
        M = (-5 + 10 * rng2.uniform(size=[n, m])).astype(dtype)
    M[M.real > 10 * f - 5] = 0
    Msp = constructor(M)

    u1, sigma1, vt1 = np.linalg.svd(M, full_matrices=False)
    u2, sigma2, vt2, _ = _svdp(Msp, k=k,which=which, irl_mode=irl_mode,
                               tol=tol, rng=rng)

    # check the which
    if which.upper() == 'SM':
        u1 = np.roll(u1, k, 1)
        vt1 = np.roll(vt1, k, 0)
        sigma1 = np.roll(sigma1, k)

    # check that singular values agree
    assert_allclose(sigma1[:k], sigma2, rtol=tol, atol=tol)

    # check that singular vectors are orthogonal
    assert_allclose(np.abs(u1.conj().T @ u2), np.eye(n, k), rtol=tol, atol=tol)
    assert_allclose(np.abs(vt1.conj() @ vt2.T), np.eye(n, k), rtol=tol, atol=tol)


@pytest.mark.parametrize('ctor', (np.array, csr_array, csc_array))
@pytest.mark.parametrize('dtype', [np.float32, np.float64,
                                   np.complex64, np.complex128])
@pytest.mark.parametrize('irl', (True, False))
@pytest.mark.parametrize('which', ('LM', 'SM'))
def test_svdp(ctor, dtype, irl, which):
    rng = np.random.default_rng(1757937293955503)
    n, m, k = 10, 20, 3
    if which == 'SM' and not irl:
        message = "`which`='SM' requires irl_mode=True"
        with assert_raises(ValueError, match=message):
            check_svdp(n, m, ctor, dtype, k, irl, which, rng=rng)
    else:
        check_svdp(n, m, ctor, dtype, k, irl, which, rng=rng)


@pytest.mark.xslow
@pytest.mark.parametrize('dtype', _dtypes)
@pytest.mark.parametrize('irl', (False, True))
def test_examples(dtype, irl):
    # Note: atol for complex64 bumped from 1e-4 to 1e-3 due to test failures
    # with BLIS, Netlib, and MKL+AVX512 - see
    # https://github.com/conda-forge/scipy-feedstock/pull/198#issuecomment-999180432
    atol = {
        np.float32: 1.3e-4,
        np.float64: 1e-9,
        np.complex64: 1e-3,
        np.complex128: 1e-9,
    }[dtype]

    path_prefix = os.path.dirname(__file__)
    # Test matrices from `illc1850.coord` and `mhd1280b.cua` distributed with
    # PROPACK 2.1: http://sun.stanford.edu/~rmunk/PROPACK/
    relative_path = "propack_test_data.npz"
    filename = os.path.join(path_prefix, relative_path)
    with np.load(filename, allow_pickle=True) as data:
        if is_complex_type(dtype):
            A = data['A_complex'].item().astype(dtype)
        else:
            A = data['A_real'].item().astype(dtype)

    k = 200
    u, s, vh, _ = _svdp(A, k, irl_mode=irl, rng=np.random.default_rng(0))

    # complex example matrix has many repeated singular values, so check only
    # beginning non-repeated singular vectors to avoid permutations
    sv_check = 27 if is_complex_type(dtype) else k
    u = u[:, :sv_check]
    vh = vh[:sv_check, :]
    s = s[:sv_check]

    # Check orthogonality of singular vectors
    assert_allclose(np.eye(u.shape[1]), u.conj().T @ u, atol=atol)
    assert_allclose(np.eye(vh.shape[0]), vh @ vh.conj().T, atol=atol)

    # Ensure the norm of the difference between the np.linalg.svd and
    # PROPACK reconstructed matrices is small
    u3, s3, vh3 = np.linalg.svd(A.todense())
    u3 = u3[:, :sv_check]
    s3 = s3[:sv_check]
    vh3 = vh3[:sv_check, :]
    A3 = u3 @ np.diag(s3) @ vh3
    recon = u @ np.diag(s) @ vh
    assert_allclose(np.linalg.norm(A3 - recon), 0, atol=atol)


@pytest.mark.parametrize('shifts', (None, -10, 0, 1, 10, 70))
@pytest.mark.parametrize('dtype', _dtypes[:2])
def test_shifts(shifts, dtype):
    rng = np.random.default_rng(0)
    n, k = 70, 10
    A = rng.random((n, n))
    if shifts is not None and ((shifts < 0) or (k > min(n-1-shifts, n))):
        with pytest.raises(ValueError):
            _svdp(A, k, shifts=shifts, kmax=5*k, irl_mode=True, rng=rng)
    elif shifts == 0:
        # Without shifts, a restart cannot improve the result.
        with pytest.raises(LinAlgError, match="did not converge"):
            _svdp(A, k, shifts=shifts, kmax=5*k, irl_mode=True, rng=rng)
    else:
        _svdp(A, k, shifts=shifts, kmax=5*k, irl_mode=True, rng=rng)


@pytest.mark.slow
@pytest.mark.parametrize('shifts', (None, 1, 32))
def test_shifts_accuracy(shifts):
    # The subspace has `kmax` vectors for any value of `shifts`. Here it is complete,
    # so PROPACK finds the smallest singular values without a restart.
    rng = np.random.default_rng(0)
    n, k = 70, 10
    A = rng.random((n, n)).astype(np.float64)
    _, s, _, _ = _svdp(A, k, kmax=n, shifts=shifts, which='SM', irl_mode=True, rng=rng)
    assert_allclose(np.sort(s), np.linalg.svd(A, compute_uv=False)[-k:][::-1])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('which', ('LM', 'SM'))
@pytest.mark.parametrize('shifts', (None, 1, 5))
def test_shifts_keep_subspace_size(shifts, which, dtype):
    # `kmax` sets the size of the subspace, and `shifts` must not change it. There is
    # one product with A for each vector in the subspace.
    A = np.random.default_rng(0).standard_normal((30, 30)).astype(dtype)
    n_products = 0

    def matvec(x):
        nonlocal n_products
        n_products += 1
        return A @ x

    op = LinearOperator(A.shape, matvec, rmatvec=lambda x: A.conj().T @ x, dtype=dtype)
    kmax = 20
    with contextlib.suppress(LinAlgError):  # One iteration need not converge.
        _svdp(op, 2, which=which, kmax=kmax, shifts=shifts, maxiter=1,
              rng=np.random.default_rng(0))
    assert n_products == kmax


class _GuardedNumPy:
    """Stand-in for NumPy in `_svdp`, to detect out-of-bounds writes to work arrays.

    Each work array is a view of the start of a larger array. The integer array holds
    ranges that end outside the floating point arrays, as uninitialized memory can.
    """
    def __init__(self):
        self.guards = []
        self.max_size = 0

    def __getattr__(self, name):
        return getattr(np, name)

    def empty(self, size, dtype=float):
        if size == 1:  # Unused arguments.
            return np.zeros(size, dtype=dtype)
        if np.issubdtype(dtype, np.integer):
            buffer = np.full(size + 20, 10**6, dtype=dtype)
            buffer[:size:2] = 0
            buffer[1:size:2] = self.max_size + 1000
        else:
            buffer = np.zeros(size + 2000, dtype=dtype)
            self.max_size = max(self.max_size, size)
        self.guards.append((buffer[size:], buffer[size:].copy()))
        return buffer[:size]

    def check(self):
        """Check that nothing wrote past the end of a work array."""
        assert self.guards
        for guard, original in self.guards:
            assert_equal(guard, original)


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('kmax', (1, 2, 3))
def test_restart_small_subspace_in_bounds(kmax, dtype, monkeypatch):
    # A restart with `kmax` of 1 or 2 read ranges of columns from uninitialized
    # memory, then wrote to those columns. This could crash the interpreter.
    A = np.random.default_rng(0).standard_normal((10, 10)).astype(dtype)
    guarded = _GuardedNumPy()
    monkeypatch.setattr(_svdp_module, 'np', guarded)
    with contextlib.suppress(LinAlgError):  # The subspace may be too small.
        _svdp(A, 1, which='SM', kmax=kmax, rng=np.random.default_rng(0))
    monkeypatch.undo()
    guarded.check()


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('kmax', (2, 6, 10))
def test_unset_ranges_in_bounds(kmax, dtype, monkeypatch):
    # The starting vector is a singular vector, so PROPACK reorthogonalizes before it
    # has made a list of columns. It must not read past the end of the unset list.
    n = 30
    A = np.diag(np.arange(1., n + 1)).astype(dtype)
    guarded = _GuardedNumPy()
    monkeypatch.setattr(_svdp_module, 'np', guarded)
    _svdp(A, 1, kmax=kmax, v0=np.eye(n)[-1], rng=np.random.default_rng(0))
    monkeypatch.undo()
    guarded.check()


@pytest.mark.parametrize('cgs', (False, True))
@pytest.mark.parametrize('dtype', TOLS)
def test_reorthogonalize_single_columns(dtype, cgs):
    # With `eta` close to `delta`, most of the ranges of columns to reorthogonalize
    # against have only one column.
    n, k = (60, 10) if np.finfo(dtype).eps > 1e-10 else (100, 20)
    tol = 5e-2 if np.finfo(dtype).eps > 1e-10 else 1e-6
    delta = np.sqrt(np.finfo(dtype).eps)
    sigma = np.logspace(0, -2, n)
    for seed in range(6):
        rng = np.random.default_rng(seed)
        U, V = (_random_orthonormal(n, n, dtype, rng) for _ in range(2))
        A = ((U * sigma) @ V.conj().T).astype(dtype)
        u, s, vt, _ = _svdp(A, k, irl_mode=False, kmax=n, cgs=cgs,
                            delta=delta, eta=0.99 * delta, rng=rng)
        assert_allclose(s, sigma[:k], rtol=tol)
        assert_allclose(u.conj().T @ u, np.eye(k), atol=tol)
        assert_allclose(vt @ vt.conj().T, np.eye(k), atol=tol)


@pytest.mark.parametrize('cgs', (False, True))
@pytest.mark.parametrize('dtype', TOLS)
def test_reorthogonalize_against_first_column(dtype, cgs):
    # The starting vector is almost a singular vector, so rounding error is a large
    # part of the second Lanczos vector. Only `delta=0`, which asks for full
    # reorthogonalization, corrects it here.
    eps = np.finfo(dtype).eps
    rng = np.random.default_rng(0)
    U, V = (_random_orthonormal(50, 2, dtype, rng) for _ in range(2))
    A = ((U * [3, 1]) @ V.conj().T).astype(dtype)
    v0 = U @ [1, 3 * np.sqrt(eps)]
    u, s, vt, _ = _svdp(A, 2, irl_mode=False, kmax=10, delta=0, elr=False, cgs=cgs,
                        v0=v0, rng=rng)
    assert_allclose(s, [3, 1], rtol=100 * eps)
    assert_allclose(u.conj().T @ u, np.eye(2), atol=100 * eps)
    assert_allclose(vt @ vt.conj().T, np.eye(2), atol=100 * eps)


@pytest.mark.parametrize('irl_mode', (False, True))
@pytest.mark.parametrize('shape', ((32, 32), (20, 32), (32, 20)))
@pytest.mark.parametrize('dtype', TOLS)
def test_k_larger_than_rank(dtype, shape, irl_mode):
    # The Lanczos vectors run out after one step, so PROPACK continues with a new
    # random vector. The second singular value used to be more than half the first.
    m, n = shape
    x, y = np.arange(1., m + 1), np.arange(1., n + 1)
    A = np.outer(x, y).astype(dtype)
    largest = np.linalg.norm(x) * np.linalg.norm(y)
    # PROPACK tests convergence relative to each singular value. A value that is only
    # rounding error may not converge unless the subspace can be complete.
    u, s, vt, _ = _svdp(A, 2, kmax=min(m, n), irl_mode=irl_mode,
                        rng=np.random.default_rng(0))
    tol = 100 * np.finfo(dtype).eps
    assert_allclose(s, [largest, 0], rtol=tol, atol=tol * largest)
    assert_allclose(u.conj().T @ u, np.eye(2), atol=tol)
    assert_allclose(vt @ vt.conj().T, np.eye(2), atol=tol)


@pytest.mark.parametrize('irl_mode', [False, True])
@pytest.mark.parametrize('dtype', (np.float32, np.float64))
def test_thin_hilbert(irl_mode, dtype):
    rng = np.random.default_rng(1757951587606893)
    m, n = 200, 4

    # Generate a Hilbert matrix of size m x n
    A = np.array([[1 / (i + j + 1) for j in range(n)] for i in range(m)], dtype=dtype)
    uu, ss, vv = np.linalg.svd(A, full_matrices=False)
    u, s, vt, _ = _svdp(A, k=4, which='LM', irl_mode=irl_mode, rng=rng)
    assert_allclose(s, ss, atol=TOLS[dtype])

    # Check orthogonality of singular vectors
    assert_allclose(np.eye(u.shape[1]), u.T @ u, atol=TOLS[dtype])
    assert_allclose(np.eye(vt.shape[0]), vt @ vt.T, atol=TOLS[dtype])

    # Check orthogonality against numpy svd results
    assert_allclose(np.abs(uu.T @ u), np.eye(n), atol=TOLS[dtype])
    assert_allclose(np.abs(vv @ vt.T), np.eye(n), atol=TOLS[dtype])


@pytest.mark.parametrize('dtype', (np.float32, np.float64, np.complex64, np.complex128))
def test_fat_random(dtype):
    rng = np.random.default_rng(1758046113948869)
    m, n = 3, 100

    A = rng.uniform(size=(m, n)).astype(dtype)
    if dtype in (np.complex64, np.complex128):
        A += dtype(1j) * rng.uniform(size=(m, n)).astype(dtype)

    uu, ss, vv = np.linalg.svd(A, full_matrices=False)
    u, s, vt, _ = _svdp(A, k=3, which='LM', irl_mode=True, rng=rng)
    assert_allclose(s, ss, atol=TOLS[dtype])

    # Check orthogonality of singular vectors
    assert_allclose(np.eye(u.shape[1]), u.conj().T @ u, atol=TOLS[dtype])
    assert_allclose(np.eye(vt.shape[0]), vt @ vt.conj().T, atol=TOLS[dtype])

    # Check orthogonality against numpy svd results
    assert_allclose(np.abs(uu.conj().T @ u), np.eye(m), atol=TOLS[dtype])
    assert_allclose(np.abs(vv @ vt.conj().T), np.eye(m), atol=TOLS[dtype])


@pytest.mark.parametrize('dtype', TOLS)
def test_new_vector_large_entries(dtype):
    # A has rank 2, so the Lanczos vectors run out, and a restart needs a new random
    # vector. The code used to correct this vector against itself as well, which makes
    # it grow if the entries of A are large.
    eps = np.finfo(dtype).eps
    scale = 1e6 if eps > 1e-10 else 1e15
    for seed in range(12):
        rng = np.random.default_rng(seed)
        left, right = rng.integers(-3, 4, (30, 2)), rng.integers(-3, 4, (2, 30))
        A = (scale * (left @ right)).astype(dtype)
        expected = np.linalg.svd(A, compute_uv=False)[:3]
        u, s, vt, _ = _svdp(A, 3, kmax=6, rng=rng)
        assert_allclose(s, expected, atol=1000 * eps * expected[0])
        assert_allclose(u.conj().T @ u, np.eye(3), atol=1000 * eps)
        assert_allclose(vt @ vt.conj().T, np.eye(3), atol=1000 * eps)


@pytest.mark.parametrize('kmax', (6, 10))
@pytest.mark.parametrize('dtype', TOLS)
def test_start_from_singular_vector(dtype, kmax):
    # PROPACK needs a new vector after the first step, before it has made a list of
    # columns to reorthogonalize against. It must treat the unset list as empty.
    n = 30
    v0 = np.zeros(n)
    v0[-1] = 1
    A = np.diag(np.arange(1., n + 1)).astype(dtype)
    _, s, _, _ = _svdp(A, 1, kmax=kmax, v0=v0, rng=np.random.default_rng(0))
    assert_allclose(s, [n], rtol=TOLS[dtype])


def _check_triplets(A, u, s, vt, expected, tol):
    """Check that u, s, vt are singular triplets of A, with values `expected`.

    `tol` is relative to the largest singular value of A.
    """
    k = len(expected)
    scale = np.linalg.norm(A, 2)
    assert_allclose(s, expected, atol=tol * scale)
    assert_allclose(A @ vt.conj().T, u * s, atol=tol * scale)
    assert_allclose(A.conj().T @ u, vt.conj().T * s, atol=tol * scale)
    assert_allclose(u.conj().T @ u, np.eye(k), atol=tol)
    assert_allclose(vt @ vt.conj().T, np.eye(k), atol=tol)


@pytest.mark.parametrize('dtype', TOLS)
def test_smallest_k_larger_than_rank_small_kmax(dtype):
    # A has rank 1, so the products with A and A^H soon give no new vectors. PROPACK
    # used to stop there, with fewer than `k` vectors, and, without a bounds check,
    # give BLAS invalid sizes, which can stop the interpreter. It now continues from
    # random vectors, which have a part in the null space of A.
    A = np.zeros((30, 30), dtype=dtype)
    A[0, 0] = 1
    u, s, vt, _ = _svdp(A, 3, which='SM', kmax=4, rng=np.random.default_rng(0))
    _check_triplets(A, u, s, vt, np.zeros(3), TOLS[dtype])


@pytest.mark.parametrize('irl_mode, which', ((False, 'LM'), (True, 'LM'), (True, 'SM')))
@pytest.mark.parametrize('dtype', TOLS)
def test_mismatched_products(dtype, irl_mode, which):
    # The products with A and A^H disagree by a small multiple of eps. The second
    # Lanczos vector is then small enough for PROPACK to find an invariant subspace,
    # but the error bound is larger than the tolerance. PROPACK used to stop, and
    # divide by the number of converged values, 0, which stops the interpreter on x86.
    # It now continues from a random vector.
    n = 100
    e0 = np.zeros(n, dtype=dtype)
    e0[0] = 1
    mismatch = dtype(3 * np.finfo(dtype).eps)
    op = LinearOperator((n, n), matvec=lambda x: x[0] * e0,
                        rmatvec=lambda x: (x[0] + mismatch * x[1]) * e0, dtype=dtype)
    v0 = np.zeros(n)
    v0[:2] = 1
    u, s, vt, _ = _svdp(op, 2, irl_mode=irl_mode, which=which, kmax=20, v0=v0,
                        delta=1, elr=False, rng=np.random.default_rng(0))
    expected = [1, 0] if which == 'LM' else [0, 0]
    _check_triplets(np.outer(e0, e0), u, s, vt, expected, TOLS[dtype])


@pytest.mark.parametrize('irl_mode, which', ((False, 'LM'), (True, 'LM'), (True, 'SM')))
@pytest.mark.parametrize('shape', ((30, 20), (20, 30)))
@pytest.mark.parametrize('rank', (1, 2, 4))
@pytest.mark.parametrize('dtype', TOLS)
def test_new_vectors_outside_range(dtype, rank, shape, irl_mode, which):
    # The starting vector is in the range of A, so U and V soon span the ranges of A
    # and A^H. The products then give no new vectors, and both U and V need vectors
    # from outside the ranges. Without those, PROPACK raised an error, or returned
    # nonzero values as the smallest.
    values = np.arange(1, rank + 1)
    A = np.zeros(shape, dtype=dtype)
    A[range(rank), range(rank)] = values
    v0 = np.zeros(shape[0], dtype=dtype)
    v0[:rank] = 1
    sigma = np.r_[values[::-1], np.zeros(20 - rank)]
    k = 5
    expected = sigma[:k] if which == 'LM' else sigma[-k:]
    u, s, vt, _ = _svdp(A, k, irl_mode=irl_mode, which=which, kmax=20, v0=v0,
                        rng=np.random.default_rng(0))
    _check_triplets(A, u, s, vt, expected, TOLS[dtype])


def _counting_operator(sigma, dtype):
    """Return a diagonal operator, and a list with one item for each product A @ x."""
    calls = []

    def matvec(x):
        calls.append(1)
        return sigma * x.ravel()

    n = len(sigma)
    A = LinearOperator((n, n), matvec=matvec, rmatvec=lambda x: sigma * x.ravel(),
                       dtype=dtype)
    return A, calls


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('irl_mode, which', ((False, 'LM'), (True, 'LM'), (True, 'SM')))
@pytest.mark.parametrize('shape', ((9, 4), (4, 4), (4, 9)))
@pytest.mark.parametrize('extra', (0, 1, 10))
def test_complete_subspace(extra, shape, irl_mode, which, dtype):
    # The subspace is as large as it can be, so the values must be exact, for any `k`.
    # - For a tall matrix, the last row of the bidiagonal matrix is not zero. PROPACK
    #   used to ignore it.
    # - A `kmax` larger than the matrix (`extra` > 0) must not add a value of 0.
    rng = np.random.default_rng(0)
    A = _random_matrix(*shape, dtype, rng).astype(dtype)
    sigma = np.linalg.svd(A, compute_uv=False)
    for k in range(1, 5):
        u, s, vt, _ = _svdp(A, k, which=which, irl_mode=irl_mode, kmax=4 + extra,
                            rng=rng)
        expected = sigma[:k] if which == 'LM' else sigma[-k:]
        _check_triplets(A, u, s, vt, expected, 100 * np.finfo(dtype).eps)


@pytest.mark.parametrize('dtype', TOLS)
def test_new_vector_orthogonal_to_all(dtype):
    # `k` is larger than the rank, so PROPACK must continue from a random vector. It
    # must make the next vector orthogonal to all earlier ones. It used to select only
    # some of them.
    rank, k = 3, 5
    tol = 1000 * np.finfo(dtype).eps
    for seed in range(20):
        rng = np.random.default_rng(seed)
        U, V = (_random_orthonormal(size, rank, dtype, rng) for size in (25, 30))
        A = ((U * [3, 2, 1]) @ V.conj().T).astype(dtype)
        u, s, vt, _ = _svdp(A, k, irl_mode=False, kmax=25, rng=rng)
        _check_triplets(A, u, s, vt, [3, 2, 1, 0, 0], tol)


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('irl_mode', (False, True))
def test_small_coupling_kept(irl_mode, dtype):
    # PROPACK treats elements of its bidiagonal matrix as zero if they are only rounding
    # error. The limit for this used to grow in proportion to n, and removed elements
    # that were much larger than the rounding error.
    # Here A is itself bidiagonal, and `v0` is its first column, so PROPACK computes the
    # elements of A. One of them, `coupling`, is a little smaller than the old limit.
    n, k = 20_000, 3
    coupling = n * np.finfo(dtype).eps / 5
    diagonal = np.zeros(n)
    diagonal[:10] = np.linspace(1, 0.6, 10)
    below = np.zeros(n - 1)
    below[:9] = [0.3, 0.3, coupling] + [0.3] * 6
    A = csr_array(diags_array([diagonal, below], offsets=[0, -1]), dtype=dtype)
    v0 = np.zeros(n)
    v0[0] = 1
    u, s, vt, _ = _svdp(A, k, which='LM', irl_mode=irl_mode, kmax=20, v0=v0,
                        rng=np.random.default_rng(0))
    residual = np.linalg.norm(A @ vt.conj().T - u * s, axis=0)
    # The old limit gave more than 1000 * eps.
    assert residual.max() < 100 * np.finfo(dtype).eps


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('which', ('LM', 'SM'))
def test_restart_limit_raises(which, dtype):
    # One restart is not enough here. PROPACK used to return 0 without an error.
    A = np.random.default_rng(0).standard_normal((50, 50)).astype(dtype)
    with pytest.raises(LinAlgError, match="did not converge"):
        _svdp(A, 2, which=which, kmax=6, maxiter=1, rng=np.random.default_rng(0))


@pytest.mark.parametrize('which, limit', (
    ('LM', "kmax=4 iterations"),
    ('SM', "kmax=4 iterations and 1000 restarts")))
def test_not_converged_message(which, limit):
    # The message must give the limits, and advice in terms of the options of `svds`.
    A = np.diag(np.geomspace(1, 1e3, 200))
    message = (f"k=1 singular triplets did not converge within {limit}. "
               "In `svds`, try a larger `maxiter`, or `solver='arpack'`.")
    with pytest.raises(LinAlgError, match=re.escape(message)):
        svds(A, 1, which=which, solver='propack', maxiter=4,
             rng=np.random.default_rng(0))


@pytest.mark.parametrize('dtype', (np.float64, np.complex128))
def test_orthogonal_after_restart(dtype):
    # After a restart, PROPACK cannot estimate the loss of orthogonality, so it must
    # reorthogonalize at every step. It used to rely on the estimate. For more than half
    # of matrices like these, the error was then above `limit`, and up to 1e11 * eps.
    # With reorthogonalization, it stays below 1e4 * eps.
    k = 5
    limit = 1e5 * np.finfo(dtype).eps
    for seed in range(10):
        rng = np.random.default_rng(seed)
        A = _random_matrix(100, 100, dtype, rng)
        sigma = np.linalg.svd(A, compute_uv=False)
        u, s, vt, _ = _svdp(A, k, which='SM', kmax=40, rng=rng)
        _check_triplets(A, u, s, vt, sigma[-k:], TOLS[dtype])
        assert_allclose(u.conj().T @ u, np.eye(k), atol=limit)
        assert_allclose(vt @ vt.conj().T, np.eye(k), atol=limit)


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('start', (slice(-3, None), slice(0, 2)))
def test_restart_after_new_vector(start, dtype):
    # The starting vector contains only a few singular vectors, so PROPACK soon needs a
    # random vector. This splits the bidiagonal matrix into two blocks, and the shifts
    # of a restart act only on the first. PROPACK used to keep the same vectors at every
    # restart. If the first block has only unwanted values, here the three largest,
    # PROPACK can discard it. If it has some of the wanted values, here two of the three
    # smallest, PROPACK must restart in another way.
    n, k = 40, 3
    sigma = np.arange(1., n + 1)
    A = np.diag(sigma).astype(dtype)
    v0 = np.zeros(n)
    v0[start] = 1
    u, s, vt, _ = _svdp(A, k, which='SM', kmax=20, v0=v0, rng=np.random.default_rng(0))
    _check_triplets(A, u, s, vt, [3, 2, 1], TOLS[dtype])


@pytest.mark.parametrize('dtype', TOLS)
def test_smallest_with_isolated_largest(dtype):
    # The largest singular value is far from the others, so its vectors separate from
    # the rest of the subspace after a few restarts. PROPACK must discard only these
    # vectors. If it starts again instead, it loses the progress towards the smallest
    # values, and then fails, or returns wrong values, after more than 10,000 products.
    k = 3
    sigma = np.arange(1., 201)
    sigma[-1] = 1000
    A, calls = _counting_operator(sigma, dtype)
    for seed in range(3):
        calls.clear()
        s = _svdp(A, k, which='SM', kmax=60, rng=np.random.default_rng(seed))[1]
        assert_allclose(s, [3, 2, 1], atol=TOLS[dtype] * sigma[-1])
        assert len(calls) < 1000


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('shape', ((50, 40), (40, 40), (40, 50)))
def test_smallest_after_restart(shape, dtype):
    # The subspace is smaller than A, so PROPACK must restart. A restart must keep the
    # wanted singular vectors. It used to remove them, and return 0 without an error.
    k, r = 2, min(shape)
    sigma = np.arange(r, 0., -1)
    for seed in range(5):
        rng = np.random.default_rng(seed)
        U, V = (_random_orthonormal(size, r, dtype, rng) for size in shape)
        A = ((U * sigma) @ V.conj().T).astype(dtype)
        u, s, vt, _ = _svdp(A, k, which='SM', kmax=20, rng=rng)
        _check_triplets(A, u, s, vt, sigma[-k:], TOLS[dtype])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('k, kmax', ((1, 10), (3, 6), (3, 9), (5, 50)))
def test_smallest_default_shifts(k, kmax, dtype):
    # A restart that keeps only `k` vectors can lose a wanted one. That was the default,
    # and many of these searches did not converge.
    for seed in range(8):
        rng = np.random.default_rng(seed)
        A = _random_matrix(60, 60, dtype, rng).astype(dtype)
        sigma = np.linalg.svd(A, compute_uv=False)
        u, s, vt, _ = _svdp(A, k, which='SM', kmax=kmax, rng=rng)
        _check_triplets(A, u, s, vt, sigma[-k:], TOLS[dtype])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('k, kmax', ((4, 40), (5, 50)))
def test_smallest_restart_size(k, kmax, dtype):
    # The number of vectors that a restart keeps has a large effect on the speed when,
    # as here, the smallest values are close together, compared with the largest. The
    # default needs 1800 to 2900 products. To keep `k` or 2 * k vectors at each restart
    # needs more than the limit below.
    sigma = np.arange(1, 1001) / 50
    A, calls = _counting_operator(sigma, dtype)
    s = _svdp(A, k, which='SM', kmax=kmax, rng=np.random.default_rng(0))[1]
    assert_allclose(s, sigma[:k][::-1], atol=TOLS[dtype] * sigma[-1])
    assert len(calls) < 4000


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('shifts', (5, 10, 15))
def test_smallest_explicit_shifts(shifts, dtype):
    # An explicit `shifts` must replace the default choice. The first pass needs `kmax`
    # products. The second needs one for each vector that the restart removed.
    kmax = 20
    A, calls = _counting_operator(np.arange(1., 101), dtype)
    with assert_raises(LinAlgError):
        _svdp(A, 3, which='SM', kmax=kmax, shifts=shifts, maxiter=2,
              rng=np.random.default_rng(0))
    assert len(calls) == kmax + shifts


@pytest.mark.parametrize('which', ('LM', 'SM'))
def test_shifts_minus_one_raises(which):
    # -1 is the internal code for the default choice, not a value for users.
    with assert_raises(ValueError, match='shifts must be >= 0'):
        _svdp(np.eye(20), 3, which=which, kmax=10, shifts=-1,
              rng=np.random.default_rng(0))


@pytest.mark.parametrize('dtype', (np.float32, np.float64))
def test_smallest_sparse(dtype):
    # A sparse matrix from an application: convection and diffusion on a grid. The
    # smallest values are close together, compared with the largest.
    n, k = 30, 3
    T = diags_array([-1.3, 2, -0.7], offsets=[-1, 0, 1], shape=(n, n))
    A = csr_array(kron(T, eye_array(n)) + kron(eye_array(n), T), dtype=dtype)
    sigma = np.linalg.svd(A.toarray(), compute_uv=False)
    u, s, vt, _ = _svdp(A, k, which='SM', kmax=20, rng=np.random.default_rng(0))
    _check_triplets(A.toarray(), u, s, vt, sigma[-k:], TOLS[dtype])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('k, kmax', ((4, 40), (5, 50)))
def test_smallest_repeated(k, kmax, dtype):
    # The second copy of a repeated value appears late, from rounding error. PROPACK
    # used to stop before that, because its error bounds assumed that no value was
    # missing. It can still miss a copy, but less often.
    sigma = np.linspace(1, 20, 200)
    sigma[1] = sigma[0]
    sigma[3] = sigma[2]
    A = np.diag(sigma).astype(dtype)
    for seed in range(4):
        rng = np.random.default_rng(seed)
        u, s, vt, _ = _svdp(A, k, which='SM', kmax=kmax, rng=rng)
        _check_triplets(A, u, s, vt, sigma[:k][::-1], TOLS[dtype])


@pytest.mark.xfail(raises=AssertionError, strict=True,
                   reason="PROPACK cannot find a singular value of exactly zero")
@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('k, kmax', ((1, 10), (3, 30)))
def test_smallest_exact_zero(k, kmax, dtype):
    # A known limit. The first right vector is A^H @ u, so it is orthogonal to the null
    # space of A, and so are all later ones. The search therefore misses the value 0,
    # and returns the next values without an error. A search that starts from a random
    # right vector does not have this problem; see Goldenberg, Stathopoulos and Romero
    # (2019), SIAM J. Sci. Comput. 41(4), A2172-A2192.
    sigma = np.arange(60.)
    A = np.diag(sigma).astype(dtype)
    u, s, vt, _ = _svdp(A, k, which='SM', kmax=kmax, rng=np.random.default_rng(0))
    _check_triplets(A, u, s, vt, sigma[:k][::-1], TOLS[dtype])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('m, n', ((40, 40), (60, 40), (40, 60)))
def test_smallest_zero_right_vector(m, n, dtype):
    # With `kmax = min(m, n)`, V is complete, so PROPACK can find a zero. A^H @ u has no
    # part along the last right vector. PROPACK used to return zeros for that vector.
    # `eta=0` makes each reorthogonalization use all of the vectors.
    sigma = np.arange(40.)
    A = np.zeros((m, n), dtype=dtype)
    np.fill_diagonal(A, sigma)
    for seed in range(3):
        rng = np.random.default_rng(seed)
        u, s, vt, _ = _svdp(A, 4, which='SM', kmax=40, eta=0, rng=rng)
        _check_triplets(A, u, s, vt, sigma[:4][::-1], TOLS[dtype])


@pytest.mark.parametrize('dtype', (np.float64, np.complex128))
def test_smallest_zero_left_vector(dtype):
    # As above, but the last left vector was rounding error, and not orthogonal to the
    # others. This happens only with the default partial reorthogonalization.
    m, n = 60, 40
    sigma = np.r_[0, np.linspace(1, 20, n - 1)]
    for seed in range(20):
        rng = np.random.default_rng(seed)
        U = _random_orthonormal(m, n, dtype, rng)
        V = _random_orthonormal(n, n, dtype, rng)
        A = (U * sigma) @ V.conj().T
        u, s, vt, _ = _svdp(A, 4, which='SM', kmax=n, rng=rng)
        _check_triplets(A, u, s, vt, sigma[:4][::-1], TOLS[dtype])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('m, n', ((40, 40), (60, 40), (40, 60)))
def test_more_values_than_rank_small_kmax(m, n, dtype):
    # The last left vector is only rounding error. PROPACK used to keep its small
    # coefficient, so the zeros never converged, and the search raised an error.
    sigma = np.array([20, 10.5, 1])
    for seed in range(3):
        rng = np.random.default_rng(seed)
        U = _random_orthonormal(m, 3, dtype, rng)
        V = _random_orthonormal(n, 3, dtype, rng)
        A = ((U * sigma) @ V.conj().T).astype(dtype)
        u, s, vt, _ = _svdp(A, 5, which='LM', irl_mode=False, kmax=12, rng=rng)
        _check_triplets(A, u, s, vt, np.r_[sigma, 0, 0], TOLS[dtype])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('rank', (10, 20))
def test_largest_low_rank(rank, dtype):
    # When the subspace reaches the rank, orthogonality to most vectors is lost in one
    # step. PROPACK then reorthogonalized against too few vectors, and returned
    # values that A does not have, such as 19.99 as well as 20, without an error. See
    # Simon (1984), Math. Comp. 42(165), section 7, for the choice of vectors.
    n, k = 40, 4
    sigma = np.linspace(1, 20, rank)
    for seed in range(40):
        rng = np.random.default_rng(seed)
        U = _random_orthonormal(n, rank, dtype, rng)
        V = _random_orthonormal(n, rank, dtype, rng)
        A = ((U * sigma) @ V.conj().T).astype(dtype)
        u, s, vt, _ = _svdp(A, k, which='LM', irl_mode=False, kmax=n, rng=rng)
        _check_triplets(A, u, s, vt, sigma[-k:][::-1], TOLS[dtype])


def _published_matrix(name):
    """Return a matrix that is a known hard case for the smallest singular values."""
    if name == 'illc1850':
        # Least squares problem from surveying; Kokiopoulou, Bekas and Gallopoulos
        # (2004), Appl. Numer. Math. 49(1), section 8.2. `test_examples` also uses it.
        path = os.path.join(os.path.dirname(__file__), 'propack_test_data.npz')
        with np.load(path, allow_pickle=True) as data:
            return data['A_real'].item().toarray()
    if name == 'clustered':
        # The ten smallest values are close together; the same paper, equation 22.
        return np.diag(np.r_[1 + np.arange(10) / 100, 2:101])
    if name == 'hilbert':
        # Most of the singular values are smaller than the rounding error.
        return hilbert(50)
    # Clement matrix. The singular values are in equal pairs; the smallest pair is 0.
    # Lehoucq and Sorensen (1996), SIAM J. Matrix Anal. Appl. 17(4), section 10.3.
    i = np.arange(1., 300)
    return np.diag(i[::-1], -1) + np.diag(i, 1)


@pytest.mark.parametrize('dtype', (np.float64, np.complex128))
@pytest.mark.parametrize('name, k, seeds', (
    pytest.param('illc1850', 6, 1, marks=pytest.mark.slow),
    ('clustered', 6, 5), ('hilbert', 6, 5), ('clement', 4, 5)))
def test_smallest_published(name, k, seeds, dtype):
    A = _published_matrix(name)
    if is_complex_type(dtype):
        # Make a complex matrix with the same singular values.
        A = A * np.exp(1j * np.arange(A.shape[1]))
    sigma = np.linalg.svd(A, compute_uv=False)
    for seed in range(seeds):
        u, s, vt, _ = _svdp(A, k, which='SM', kmax=60, rng=np.random.default_rng(seed))
        _check_triplets(A, u, s, vt, sigma[-k:], TOLS[dtype])

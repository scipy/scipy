import contextlib
import os
import re
import pytest

import numpy as np
from numpy.testing import assert_allclose, assert_equal
from pytest import raises as assert_raises
from scipy.linalg import LinAlgError
from scipy.sparse.linalg import LinearOperator, svds, _svdp as _svdp_module
from scipy.sparse.linalg._svdp import _svdp
from scipy.sparse import csr_array, csc_array, diags_array


# dtype_flavour to tolerance
TOLS = {
    np.float32: 1e-4,
    np.float64: 1e-8,
    np.complex64: 1e-4,
    np.complex128: 1e-8,
}


def is_complex_type(dtype):
    return np.dtype(dtype).kind == "c"


def _random_orthonormal(m, n, dtype, rng):
    """Return an m by n matrix with orthonormal columns, in double precision."""
    X = rng.standard_normal((m, n))
    if is_complex_type(dtype):
        X = X + 1j * rng.standard_normal((m, n))
    return np.linalg.qr(X)[0]


def _with_singular_values(sigma, shape, dtype, rng):
    """Return a matrix with singular values `sigma`, in descending order."""
    U, V = (_random_orthonormal(n, len(sigma), dtype, rng) for n in shape)
    return ((U * sigma) @ V.conj().T).astype(dtype)


def _check_triplets(A, u, s, vt, expected):
    """Check singular triplets of A, which must have a norm of about 1."""
    # PROPACK keeps the vectors orthogonal to about the square root of eps, which is
    # enough for the singular values to have full accuracy.
    k, tol = len(expected), TOLS[A.dtype.type]
    assert_allclose(s, expected, atol=500 * np.finfo(A.dtype).eps)
    assert_allclose(A @ vt.conj().T, u * s, atol=tol)
    assert_allclose(A.conj().T @ u, vt.conj().T * s, atol=tol)
    assert_allclose(u.conj().T @ u, np.eye(k), atol=tol)
    assert_allclose(vt @ vt.conj().T, np.eye(k), atol=tol)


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
        # A restart keeps everything, so it cannot improve the result.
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
@pytest.mark.parametrize('vectors', (True, False))
@pytest.mark.parametrize('kmax', (1, 2, 3))
def test_restart_small_subspace_in_bounds(kmax, vectors, dtype, monkeypatch):
    # A restart with `kmax` of 1 or 2 read ranges of columns from uninitialized
    # memory, then wrote to those columns. This could crash the interpreter.
    A = np.random.default_rng(0).standard_normal((10, 10)).astype(dtype)
    guarded = _GuardedNumPy()
    monkeypatch.setattr(_svdp_module, 'np', guarded)
    with contextlib.suppress(LinAlgError):  # The subspace may be too small.
        _svdp(A, 1, which='SM', kmax=kmax, compute_u=vectors, compute_v=vectors,
              rng=np.random.default_rng(0))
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


@pytest.mark.parametrize('dtype', TOLS)
def test_smallest_k_larger_than_invariant_subspace(dtype):
    # A has rank 1, so products with A soon give no new vectors. PROPACK has to
    # continue from random vectors to get `k` singular values.
    A = np.zeros((30, 30), dtype=dtype)
    A[0, 0] = 1
    u, s, vt, _ = _svdp(A, 3, which='SM', kmax=4, rng=np.random.default_rng(0))
    _check_triplets(A, u, s, vt, np.zeros(3))


@pytest.mark.parametrize('irl_mode, which', ((False, 'LM'), (True, 'LM'), (True, 'SM')))
@pytest.mark.parametrize('dtype', TOLS)
def test_invariant_subspace_without_converged_values(dtype, irl_mode, which):
    # The products with A and A^H disagree by a small multiple of eps. The second
    # Lanczos vector is then small enough for PROPACK to find an invariant subspace, but
    # too large for the first singular value to converge. PROPACK has to continue from a
    # random vector.
    n = 100
    e0 = np.zeros(n, dtype=dtype)
    e0[0] = 1
    mismatch = dtype(3 * np.finfo(dtype).eps)
    op = LinearOperator((n, n), matvec=lambda x: x[0] * e0,
                        rmatvec=lambda x: (x[0] + mismatch * x[1]) * e0, dtype=dtype)
    v0 = np.zeros(n)
    v0[:2] = 1
    u, s, vt, _ = _svdp(op, 2, irl_mode=irl_mode, which=which, kmax=20, v0=v0, delta=1,
                        elr=False, rng=np.random.default_rng(0))
    expected = [1, 0] if which == 'LM' else [0, 0]
    _check_triplets(np.outer(e0, e0), u, s, vt, expected)


@pytest.mark.parametrize('k, kmax', ((1, 10), (3, 12), (3, 20), (3, 30), (20, 20)))
@pytest.mark.parametrize('shape', ((30, 20), (20, 30), (20, 20)))
@pytest.mark.parametrize('which', ('LM', 'SM'))
@pytest.mark.parametrize('dtype', TOLS)
def test_restarted_accuracy(dtype, which, shape, k, kmax):
    # This has cases with and without a restart. `kmax=30` is more than the number of
    # orthogonal vectors, and PROPACK has to use fewer.
    rng = np.random.default_rng(0)
    sigma = np.linspace(1, 0.05, 20)
    A = _with_singular_values(sigma, shape, dtype, rng)
    u, s, vt, _ = _svdp(A, k, which=which, kmax=kmax, rng=rng)
    expected = sigma[:k] if which == 'LM' else sigma[-k:]
    _check_triplets(A, u, s, vt, expected)


@pytest.mark.parametrize('dtype', TOLS)
def test_smallest_after_largest_converged(dtype):
    # The largest singular values converge long before the smallest. A restart has to
    # remove them anyway, or PROPACK never gets to the smallest.
    sigma = np.logspace(0, -2, 40)
    for seed in range(5):
        rng = np.random.default_rng(seed)
        A = _with_singular_values(sigma, (50, 40), dtype, rng)
        u, s, vt, _ = _svdp(A, 2, which='SM', kmax=20, rng=rng)
        _check_triplets(A, u, s, vt, sigma[-2:])


@pytest.mark.parametrize('irl_mode', (False, True))
@pytest.mark.parametrize('dtype', TOLS)
def test_largest_tall_complete_subspace(dtype, irl_mode):
    # The subspace has as many vectors as A has columns. The left vectors are not
    # complete, so the last row of the bidiagonal matrix is not zero.
    for seed in range(5):
        rng = np.random.default_rng(seed)
        A = _with_singular_values(np.linspace(1, 0.5, 10), (25, 10), dtype, rng)
        u, s, vt, _ = _svdp(A, 3, irl_mode=irl_mode, kmax=10, rng=rng)
        expected = np.linspace(1, 0.5, 10)[:3]
        _check_triplets(A, u, s, vt, expected)


@pytest.mark.parametrize('shape', ((25, 15), (15, 25), (15, 15)))
@pytest.mark.parametrize('dtype', TOLS)
def test_smallest_repeated_zero(dtype, shape):
    # Each zero singular value needs a new random vector, which has to be orthogonal
    # to all the others. The last zero is found in the last step.
    sigma = np.r_[np.linspace(1, 0.1, 12), np.zeros(3)]
    for seed in range(10):
        rng = np.random.default_rng(seed)
        A = _with_singular_values(sigma, shape, dtype, rng)
        u, s, vt, _ = _svdp(A, 3, which='SM', kmax=15, rng=rng)
        _check_triplets(A, u, s, vt, np.zeros(3))


@pytest.mark.parametrize('shape', ((20, 12), (12, 20), (12, 12)))
@pytest.mark.parametrize('dtype', TOLS)
def test_rank_deficient_last_step(dtype, shape):
    # Products with A give no new vector in the last step. Without a random one there,
    # PROPACK misses the zero and returns the next larger singular value.
    A = np.zeros(shape, dtype=dtype)
    np.fill_diagonal(A[:11, :11], np.arange(1, 12) / 11)
    u, s, vt, _ = _svdp(A, 2, which='SM', kmax=12, rng=np.random.default_rng(0))
    _check_triplets(A, u, s, vt, [1 / 11, 0])


@pytest.mark.parametrize('which', ('LM', 'SM'))
@pytest.mark.parametrize('dtype', TOLS)
def test_restarted_not_converged(dtype, which):
    A = np.random.default_rng(0).standard_normal((50, 50)).astype(dtype)
    with pytest.raises(LinAlgError, match="did not converge"):
        _svdp(A, 3, which=which, kmax=6, maxiter=1, rng=np.random.default_rng(0))


@pytest.mark.parametrize('irl_mode', (False, True))
@pytest.mark.parametrize('dtype', TOLS)
def test_largest_fast_decay_long_vectors(dtype, irl_mode):
    # In single precision, some Lanczos vectors are shorter than n * eps times the norm
    # of A. They still matter here, so PROPACK must not treat them as zero.
    sigma = 1 / np.arange(1.0, 10_001)**3
    A = diags_array(sigma.astype(dtype)).tocsr()
    rng = np.random.default_rng(0)
    _, s, _, _ = _svdp(A, 10, irl_mode=irl_mode, rng=rng)
    assert_allclose(s, sigma[:10], rtol=1e-3)


@pytest.mark.parametrize('dtype', TOLS)
def test_smallest_tolerance(dtype):
    # `tol` is relative to each singular value, not to the largest one.
    sigma = np.r_[np.linspace(1, 0.1, 40), 3e-3, 2e-3]
    for seed in range(20):
        rng = np.random.default_rng(seed)
        A = _with_singular_values(sigma, (50, 42), dtype, rng)
        _, s, _, _ = _svdp(A, 2, which='SM', tol=1e-2, rng=rng)
        assert_allclose(s, sigma[-2:], rtol=1e-2)


@pytest.mark.parametrize('dtype', (np.float64, np.complex128))
def test_orthogonality_of_complete_basis(dtype):
    # PROPACK can estimate the loss of orthogonality too low in restarted mode, so the
    # default `delta` has to be small enough to correct the vectors anyway.
    errors = []
    for seed in range(15):
        rng = np.random.default_rng(seed)
        A = _with_singular_values(np.linspace(1, 0.05, 120), (300, 120), dtype, rng)
        _, _, vt, _ = _svdp(A, 120, irl_mode=True, kmax=120, rng=rng)
        errors.append(abs(vt @ vt.conj().T - np.eye(120)).max())
    assert np.median(errors) < 2.5e-11


@pytest.mark.parametrize('irl_mode, which', ((False, 'LM'), (True, 'LM'), (True, 'SM')))
@pytest.mark.parametrize('shape', ((30, 20), (20, 30), (20, 20)))
@pytest.mark.parametrize('rank', (1, 2, 4))
@pytest.mark.parametrize('dtype', TOLS)
def test_k_larger_than_very_low_rank(dtype, rank, shape, irl_mode, which):
    # The products soon give no new vectors, so PROPACK needs vectors from the null
    # spaces of A and A^H to get to `k` triplets. A is diagonal, because rounding errors
    # in its elements would give new vectors.
    k = 5
    sigma = np.r_[np.linspace(1, 0.5, rank), np.zeros(20 - rank)]
    A = np.zeros(shape, dtype=dtype)
    np.fill_diagonal(A, sigma)
    for seed in range(5):
        u, s, vt, _ = _svdp(A, k, irl_mode=irl_mode, which=which, kmax=20,
                            rng=np.random.default_rng(seed))
        _check_triplets(A, u, s, vt, sigma[:k] if which == 'LM' else sigma[-k:])


@pytest.mark.parametrize('shape', ((40, 40), (60, 40), (40, 60)))
@pytest.mark.parametrize('dtype', TOLS)
def test_smallest_zero_complete_subspace(dtype, shape):
    # A has one singular value of 0. Its right vector is in the null space of A, so no
    # product gives it, but with `kmax=40` it is the only direction left for the last
    # column.
    sigma = np.arange(39, -1, -1) / 39
    A = np.zeros(shape, dtype=dtype)
    np.fill_diagonal(A, sigma)
    for seed in range(5):
        u, s, vt, _ = _svdp(A, 4, which='SM', kmax=40, rng=np.random.default_rng(seed))
        _check_triplets(A, u, s, vt, sigma[-4:])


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
@pytest.mark.parametrize('k, kmax', ((4, 40), (5, 50)))
def test_smallest_restart_size(k, kmax, dtype):
    # The smallest values are close together, compared with the largest. The number of
    # triplets that a restart keeps then has a large effect on the speed. If it is only
    # `k`, the search needs more than 30,000 products, or does not converge.
    sigma = np.arange(1, 1001) / 1000
    A, calls = _counting_operator(sigma, dtype)
    s = _svdp(A, k, which='SM', kmax=kmax, rng=np.random.default_rng(0))[1]
    assert_allclose(s, sigma[:k][::-1], atol=500 * np.finfo(dtype).eps)
    assert len(calls) < 6000


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('k, kmax', ((1, 10), (3, 9), (5, 50)))
def test_smallest_random(k, kmax, dtype):
    # Many of these searches did not converge if a restart kept only `k` triplets.
    for seed in range(8):
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((60, 60)).astype(dtype)
        A /= np.linalg.norm(A, 2)
        u, s, vt, _ = _svdp(A, k, which='SM', kmax=kmax, rng=rng)
        _check_triplets(A, u, s, vt, np.linalg.svd(A, compute_uv=False)[-k:])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('n', (200, 300, 400))
def test_smallest_varied_restart_size(n, dtype):
    # In a subspace this small, the restarts fall into a cycle with almost no progress,
    # unless the number of triplets to keep changes from time to time.
    sigma = np.arange(1, n + 1) / n
    A = diags_array(sigma.astype(dtype))
    for seed in range(2):
        u, s, vt, _ = _svdp(A, 1, which='SM', kmax=10, rng=np.random.default_rng(seed))
        _check_triplets(A, u, s, vt, sigma[:1])


@pytest.mark.parametrize('dtype', TOLS)
@pytest.mark.parametrize('shifts', (5, 10, 15))
def test_smallest_explicit_shifts(shifts, dtype):
    # An explicit `shifts` must replace the default choice. The first pass needs `kmax`
    # products. The second needs one for each vector that the restart removed.
    kmax = 20
    A, calls = _counting_operator(np.arange(1., 101) / 100, dtype)
    with pytest.raises(LinAlgError):
        _svdp(A, 3, which='SM', kmax=kmax, shifts=shifts, maxiter=2,
              rng=np.random.default_rng(0))
    assert len(calls) == kmax + shifts


@pytest.mark.parametrize('dtype', (np.float64, np.complex128))
@pytest.mark.parametrize('k, kmax', ((4, 40), (5, 50)))
def test_smallest_repeated(k, kmax, dtype):
    # The second copy of a repeated value appears late, due to rounding errors and
    # PROPACK can stop before that if its error bounds assume that no value is missing.
    # Single precision, fails on Intel MacOS + OpenBLAS
    sigma = np.linspace(20, 1, 200) / 20
    sigma[-2] = sigma[-1]
    sigma[-4] = sigma[-3]
    A = diags_array(sigma.astype(dtype))
    for seed in range(4):
        rng = np.random.default_rng(seed)
        u, s, vt, _ = _svdp(A, k, which='SM', kmax=kmax, rng=rng)
        _check_triplets(A, u, s, vt, sigma[-k:])


@pytest.mark.parametrize('irl_mode', (False, True))
@pytest.mark.parametrize('dtype', (np.float64, np.complex128))
def test_largest_repeated(dtype, irl_mode):
    # A has 10 different singular values, 4 copies of each. Some of the new Lanczos
    # vectors are then short, and lose orthogonality to many columns at once. PROPACK
    # corrected too few columns, and returned wrong singular vectors for some matrices.
    sigma = np.repeat(np.linspace(1, 0.05, 10), 4)
    for seed in range(20):
        rng = np.random.default_rng(seed)
        A = _with_singular_values(sigma, (40, 40), dtype, rng)
        u, s, vt, _ = _svdp(A, 5, irl_mode=irl_mode, kmax=40, rng=rng)
        _check_triplets(A, u, s, vt, sigma[:5])


@pytest.mark.parametrize('dtype', (np.float64, np.complex128))
def test_orthogonal_after_restart(dtype):
    # After a restart, PROPACK estimates the loss of orthogonality too low. The error
    # was up to 1e8 * eps here. With full reorthogonalization, it is much less.
    k = 5
    for seed in range(10):
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((100, 100)).astype(dtype)
        A /= np.linalg.norm(A, 2)
        u, s, vt, _ = _svdp(A, k, which='SM', kmax=40, rng=rng)
        _check_triplets(A, u, s, vt, np.linalg.svd(A, compute_uv=False)[-k:])
        for x in (u.T, vt):
            assert_allclose(x @ x.conj().T, np.eye(k), atol=1e4 * np.finfo(dtype).eps)


@pytest.mark.parametrize('which, limit', (
    ('LM', "kmax=4 iterations"),
    ('SM', "kmax=4 iterations and 1000 restarts")))
def test_not_converged_message(which, limit):
    # The message must give the limits, and advice in terms of the options of `svds`.
    A = np.diag(np.geomspace(1, 1e-3, 200))
    message = (f"k=1 singular triplets did not converge within {limit}. "
               "In `svds`, try a larger `maxiter`, or `solver='arpack'`.")
    with pytest.raises(LinAlgError, match=re.escape(message)):
        svds(A, 1, which=which, solver='propack', maxiter=4,
             rng=np.random.default_rng(0))

#  ******************************************************************************
#   Copyright (C) 2013 Kenneth L. Ho
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are met:
#
#   Redistributions of source code must retain the above copyright notice, this
#   list of conditions and the following disclaimer. Redistributions in binary
#   form must reproduce the above copyright notice, this list of conditions and
#   the following disclaimer in the documentation and/or other materials
#   provided with the distribution.
#
#   None of the names of the copyright holders may be used to endorse or
#   promote products derived from this software without specific prior written
#   permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
#   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
#   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
#   ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
#   LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
#   CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
#   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
#   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
#   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
#   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
#   POSSIBILITY OF SUCH DAMAGE.
#  ******************************************************************************

import scipy.linalg.interpolative as pymatrixid
import numpy as np
from scipy._lib._array_api import (
    is_numpy, make_xp_pytest_param, make_xp_test_case,
    tuple_aware_to_xp, tuple_aware_xp_assert_close, xp_assert_close,
)
from scipy.linalg import hilbert, svdvals, norm
from scipy.sparse import csr_array
from scipy.sparse.linalg import aslinearoperator
from scipy.linalg.interpolative import interp_decomp

from numpy.testing import (assert_, assert_allclose, assert_equal,
                           assert_array_equal)
import pytest
from pytest import raises as assert_raises


@pytest.fixture()
def eps():
    yield 1e-12


@pytest.fixture()
def rng():
    rng = np.random.default_rng(1718313768084012)
    yield rng


@pytest.fixture(params=[np.float64, np.complex128])
def A(request):
    # construct Hilbert matrix
    # set parameters
    n = 300
    yield hilbert(n).astype(request.param)


@pytest.fixture()
def L(A):
    yield aslinearoperator(A)


@pytest.fixture()
def rank(A, eps):
    S = np.linalg.svd(A, compute_uv=False)
    try:
        rank = np.nonzero(S < eps)[0][0]
    except IndexError:
        rank = A.shape[0]
    return rank


class TestInterpolativeDecomposition:

    @pytest.mark.parametrize(
        "rand,lin_op",
        [(False, False), (True, False), (True, True)])
    def test_real_id_fixed_precision(self, A, L, eps, rand, lin_op, rng):
        # Test ID routines on a Hilbert matrix.
        A_or_L = A if not lin_op else L

        k, idx, proj = pymatrixid.interp_decomp(A_or_L, eps, rand=rand, rng=rng)
        B = pymatrixid.reconstruct_matrix_from_id(A[:, idx[:k]], idx, proj)
        assert_allclose(A, B, rtol=eps, atol=1e-08)

    @pytest.mark.parametrize(
        "rand,lin_op",
        [(False, False), (True, False), (True, True)])
    def test_real_id_fixed_rank(self, A, L, eps, rank, rand, lin_op, rng):
        k = rank
        A_or_L = A if not lin_op else L

        idx, proj = pymatrixid.interp_decomp(A_or_L, k, rand=rand, rng=rng)
        B = pymatrixid.reconstruct_matrix_from_id(A[:, idx[:k]], idx, proj)
        assert_allclose(A, B, rtol=eps, atol=1e-08)

    @pytest.mark.parametrize("rand,lin_op", [(False, False)])
    def test_real_id_skel_and_interp_matrices(
            self, A, L, eps, rank, rand, lin_op, rng):
        k = rank
        A_or_L = A if not lin_op else L

        idx, proj = pymatrixid.interp_decomp(A_or_L, k, rand=rand, rng=rng)
        P = pymatrixid.reconstruct_interp_matrix(idx, proj)
        B = pymatrixid.reconstruct_skel_matrix(A, k, idx)
        assert_allclose(B, A[:, idx[:k]], rtol=eps, atol=1e-08)
        assert_allclose(B @ P, A, rtol=eps, atol=1e-08)

    @pytest.mark.parametrize(
        "rand,lin_op",
        [(False, False), (True, False), (True, True)])
    def test_svd_fixed_precision(self, A, L, eps, rand, lin_op, rng):
        A_or_L = A if not lin_op else L

        U, S, V = pymatrixid.svd(A_or_L, eps, rand=rand, rng=rng)
        B = U * S @ V.T.conj()
        assert_allclose(A, B, rtol=eps, atol=1e-08)

    @pytest.mark.parametrize(
        "rand,lin_op",
        [(False, False), (True, False), (True, True)])
    def test_svd_fixed_rank(self, A, L, eps, rank, rand, lin_op, rng):
        k = rank
        A_or_L = A if not lin_op else L

        U, S, V = pymatrixid.svd(A_or_L, k, rand=rand, rng=rng)
        B = U * S @ V.T.conj()
        assert_allclose(A, B, rtol=eps, atol=1e-08)

    def test_id_to_svd(self, A, eps, rank):
        k = rank

        idx, proj = pymatrixid.interp_decomp(A, k, rand=False)
        U, S, V = pymatrixid.id_to_svd(A[:, idx[:k]], idx, proj)
        B = U * S @ V.T.conj()
        assert_allclose(A, B, rtol=eps, atol=1e-08)

    def test_estimate_spectral_norm(self, A, rng):
        s = svdvals(A)
        norm_2_est = pymatrixid.estimate_spectral_norm(A, rng=rng)
        assert_allclose(norm_2_est, s[0], rtol=1e-6, atol=1e-8)

    def test_estimate_spectral_norm_diff(self, A, rng):
        B = A.copy()
        B[:, 0] *= 1.2
        s = svdvals(A - B)
        norm_2_est = pymatrixid.estimate_spectral_norm_diff(A, B, rng=rng)
        assert_allclose(norm_2_est, s[0], rtol=1e-6, atol=1e-8)

    def test_rank_estimates_array(self, A, rng):
        B = np.array([[1, 1, 0], [0, 0, 1], [0, 0, 1]], dtype=A.dtype)

        for M in [A, B]:
            rank_tol = 1e-9
            rank_np = np.linalg.matrix_rank(M, norm(M, 2) * rank_tol)
            rank_est = pymatrixid.estimate_rank(M, rank_tol, rng=rng)
            assert_(rank_est >= rank_np)
            assert_(rank_est <= rank_np + 10)

    def test_rank_estimates_lin_op(self, A, rng):
        B = np.array([[1, 1, 0], [0, 0, 1], [0, 0, 1]], dtype=A.dtype)

        for M in [A, B]:
            ML = aslinearoperator(M)
            rank_tol = 1e-9
            rank_np = np.linalg.matrix_rank(M, norm(M, 2) * rank_tol)
            rank_est = pymatrixid.estimate_rank(ML, rank_tol, rng=rng)
            assert_(rank_est >= rank_np - 4)
            assert_(rank_est <= rank_np + 4)

    def test_badcall(self):
        A = hilbert(5).astype(np.float32)
        with assert_raises(ValueError):
            pymatrixid.interp_decomp(A, 1e-6, rand=False)

    def test_rank_too_large(self):
        # svd(array, k) should not segfault
        a = np.ones((4, 3))
        with assert_raises(ValueError):
            pymatrixid.svd(a, 4)

    def test_full_rank(self):
        eps = 1.0e-12
        rng = np.random.default_rng(1234)
        # fixed precision
        A = rng.random((16, 8))
        k, idx, proj = pymatrixid.interp_decomp(A, eps)
        assert_equal(k, A.shape[1])

        P = pymatrixid.reconstruct_interp_matrix(idx, proj)
        B = pymatrixid.reconstruct_skel_matrix(A, k, idx)
        assert_allclose(A, B @ P)

        # fixed rank
        idx, proj = pymatrixid.interp_decomp(A, k)

        P = pymatrixid.reconstruct_interp_matrix(idx, proj)
        B = pymatrixid.reconstruct_skel_matrix(A, k, idx)
        assert_allclose(A, B @ P)

    @pytest.mark.parametrize("dtype", [np.float64, np.complex128])
    @pytest.mark.parametrize("rand", [True, False])
    @pytest.mark.parametrize("eps", [1, 0.1])
    def test_bug_9793(self, dtype, rand, eps):
        A = np.array([[-1, -1, -1, 0, 0, 0],
                      [0, 0, 0, 1, 1, 1],
                      [1, 0, 0, 1, 0, 0],
                      [0, 1, 0, 0, 1, 0],
                      [0, 0, 1, 0, 0, 1]],
                     dtype=dtype, order="C")
        B = A.copy()
        interp_decomp(A.T, eps, rand=rand)
        assert_array_equal(A, B)

    def test_svd_aslinearoperator_shape_check(self):
        # See gh-issue #22451
        rng = np.random.default_rng(1744580941832515)
        x = rng.uniform(size=[7, 5])
        xl = aslinearoperator(x)
        u, s, v = pymatrixid.svd(xl, 3)
        assert_equal(u.shape, (7, 3))
        assert_equal(s.shape, (3,))
        assert_equal(v.shape, (5, 3))

        x = rng.uniform(size=[4, 9])
        xl = aslinearoperator(x)
        u, s, v = pymatrixid.svd(xl, 2)
        assert_equal(u.shape, (4, 2))
        assert_equal(s.shape, (2,))
        assert_equal(v.shape, (9, 2))

    @pytest.mark.parametrize("func, nargs", [
        (pymatrixid.estimate_spectral_norm, 1),
        (pymatrixid.estimate_spectral_norm_diff, 2),
    ])
    def test_spectral_norm_sparse(self, func, nargs):
        A = hilbert(8)
        B = A.copy()
        B[:, 0] *= 1.2
        args = (A, B)[:nargs]
        ref = func(*args, rng=12345)
        res = func(*(csr_array(a) for a in args), rng=12345)
        assert_allclose(res, ref)

    def test_reconstruct_skel_matrix_sparse(self):
        A = hilbert(8)
        idx = np.array([2, 0, 1])

        res = pymatrixid.reconstruct_skel_matrix(csr_array(A), 2, idx)

        assert isinstance(res, csr_array)
        assert_array_equal(res.toarray(), A[:, idx[:2]])

    @pytest.mark.parametrize("dtype", [np.float64, np.complex128])
    @pytest.mark.parametrize("invalid_k", [True, False])
    def test_invalid_k(self, dtype, invalid_k):
        rng = np.random.default_rng(seed=2612042042)
        n = 5

        x = rng.normal(size=(n, n - 1))
        lmbd = rng.normal(size=(n - 1,))
        if np.isdtype(dtype, "complex floating"):
            x = x + 1j * rng.normal(size=(n, n - 1))
            lmbd = lmbd + 1j * rng.normal(size=(n - 1,))
        x = np.astype(x, dtype)
        lmbd = np.astype(lmbd, dtype)
        a = x @ np.diag(lmbd) @ np.conj(x.T)

        atol = 10 * np.finfo(dtype).eps

        if invalid_k:
            with pytest.raises(ValueError, match="Expected rank should be"):
                idx, proj = interp_decomp(a, n + 1)
        else:
            idx, proj = interp_decomp(a, n - 1)

            p = pymatrixid.reconstruct_interp_matrix(idx, proj)
            b = pymatrixid.reconstruct_skel_matrix(a, n - 1, idx)
            xp_assert_close(a, b @ p, atol=atol)


class TestAlternativeBackends:
    @pytest.mark.parametrize("func, kwargs", [
        make_xp_pytest_param(
            pymatrixid.interp_decomp, dict(eps_or_k=2, rand=False)
        ),
        make_xp_pytest_param(
            pymatrixid.interp_decomp, dict(eps_or_k=1e-6, rng=12345)
        ),
        make_xp_pytest_param(
            pymatrixid.svd, dict(eps_or_k=2, rand=False)
        ),
        make_xp_pytest_param(
            pymatrixid.svd, dict(eps_or_k=1e-6, rng=12345)
        ),
        make_xp_pytest_param(
            pymatrixid.estimate_rank, dict(eps=1e-6, rng=12345)
        ),
        make_xp_pytest_param(
            pymatrixid.estimate_spectral_norm, dict(rng=12345)
        ),
    ])
    def test_cases(self, func, kwargs, xp):
        A = hilbert(8)

        ref = func(A, **kwargs)
        res = func(xp.asarray(A), **kwargs)

        ref = tuple_aware_to_xp(ref, xp)
        tuple_aware_xp_assert_close(
            res, ref, rtol=1e-15, check_0d=not is_numpy(xp)
        )

    @make_xp_test_case(pymatrixid.estimate_spectral_norm_diff)
    def test_estimate_spectral_norm_diff(self, xp):
        A = hilbert(8)
        B = A.copy()
        B[:, 0] *= 1.2

        ref = pymatrixid.estimate_spectral_norm_diff(A, B, rng=12345)
        res = pymatrixid.estimate_spectral_norm_diff(
            xp.asarray(A), xp.asarray(B), rng=12345
        )

        xp_assert_close(
            res, xp.asarray(ref), rtol=1e-15, check_0d=not is_numpy(xp)
        )

    @pytest.mark.parametrize("func", [
        make_xp_pytest_param(pymatrixid.reconstruct_matrix_from_id),
        make_xp_pytest_param(pymatrixid.id_to_svd),
    ])
    def test_id_components(self, func, xp):
        A = hilbert(8)
        k = 3
        idx, proj = pymatrixid.interp_decomp(A, k, rand=False)
        B = A[:, idx[:k]]

        ref = func(B, idx, proj)
        res = func(*tuple_aware_to_xp((B, idx, proj), xp))

        tuple_aware_xp_assert_close(
            res, tuple_aware_to_xp(ref, xp), rtol=1e-15
        )

    @make_xp_test_case(pymatrixid.reconstruct_interp_matrix)
    def test_reconstruct_interp_matrix(self, xp):
        A = hilbert(8)
        idx, proj = pymatrixid.interp_decomp(A, 3, rand=False)

        ref = pymatrixid.reconstruct_interp_matrix(idx, proj)
        res = pymatrixid.reconstruct_interp_matrix(
            xp.asarray(idx), xp.asarray(proj)
        )

        xp_assert_close(res, xp.asarray(ref), rtol=1e-15)

    @make_xp_test_case(pymatrixid.reconstruct_skel_matrix)
    @pytest.mark.parametrize("array_rank", [False, True])
    def test_reconstruct_skel_matrix(self, xp, array_rank):
        A = hilbert(8)
        k = 3
        idx, _ = pymatrixid.interp_decomp(A, k, rand=False)

        ref = pymatrixid.reconstruct_skel_matrix(A, k, idx)
        k = xp.asarray(k) if array_rank else k
        res = pymatrixid.reconstruct_skel_matrix(
            xp.asarray(A), k, xp.asarray(idx)
        )

        xp_assert_close(res, xp.asarray(ref), rtol=1e-15)

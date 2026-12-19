#!/usr/bin/env python
"""Tests for the linalg._isolve.gcrotmk module
"""
import threading
import warnings

import pytest
from numpy.testing import (assert_, assert_allclose, assert_equal)

import numpy as np
from numpy import zeros, array, allclose
from scipy.linalg import norm
from scipy.sparse import csr_array, eye_array, random_array

from scipy.sparse.linalg._interface import LinearOperator
from scipy.sparse.linalg import splu
from scipy.sparse.linalg._isolve import gcrotmk, gmres


Am = csr_array(array([[-2,1,0,0,0,9],
                       [1,-2,1,0,5,0],
                       [0,1,-2,1,0,0],
                       [0,0,1,-2,1,0],
                       [0,3,0,1,-2,1],
                       [1,0,0,0,1,-2]]))
b = array([1,2,3,4,5,6])
count = threading.local()  # [0]
niter = threading.local()  # [0]


def matvec(v):
    if not hasattr(count, 'c'):
        count.c = [0]
    count.c[0] += 1
    return Am@v


def cb(v):
    if not hasattr(niter, 'n'):
        niter.n = [0]
    niter.n[0] += 1


A = LinearOperator(matvec=matvec, shape=Am.shape, dtype=Am.dtype)


def do_solve(**kw):
    if not hasattr(niter, 'n'):
        niter.n = [0]

    if not hasattr(count, 'c'):
        count.c = [0]

    count.c[0] = 0
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", ".*called without specifying.*", DeprecationWarning)
        x0, flag = gcrotmk(A, b, x0=zeros(A.shape[0]), rtol=1e-14, **kw)
    count_0 = count.c[0]
    assert_(allclose(A@x0, b, rtol=1e-12, atol=1e-12), norm(A@x0-b))
    return x0, count_0


class TestGCROTMK:
    def test_preconditioner(self):
        # Check that preconditioning works
        pc = splu(Am.tocsc())
        M = LinearOperator(matvec=pc.solve, shape=A.shape, dtype=A.dtype)

        x0, count_0 = do_solve()
        niter.n[0] = 0
        x1, count_1 = do_solve(M=M, callback=cb)

        assert_equal(count_1, 3)
        assert count_1 < count_0/2
        assert allclose(x1, x0, rtol=1e-14)
        assert niter.n[0] < 3

    def test_arnoldi(self):
        rng = np.random.default_rng(1)

        A = eye_array(2000) + random_array((2000, 2000), density=5e-4, rng=rng)
        b = rng.random(2000)

        # The inner arnoldi should be equivalent to gmres
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", ".*called without specifying.*", DeprecationWarning)
            x0, flag0 = gcrotmk(A, b, x0=zeros(A.shape[0]), m=10, k=0, maxiter=1)
            x1, flag1 = gmres(A, b, x0=zeros(A.shape[0]), restart=10, maxiter=1)

        assert_equal(flag0, 1)
        assert_equal(flag1, 1)
        assert np.linalg.norm(A.dot(x0) - b) > 1e-4

        assert_allclose(x0, x1)

    def test_cornercase(self):
        np.random.seed(1234)

        # Rounding error may prevent convergence with tol=0 --- ensure
        # that the return values in this case are correct, and no
        # exceptions are raised

        for n in [3, 5, 10, 100]:
            A = 2*eye_array(n)

            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore", ".*called without specifying.*", DeprecationWarning)
                b = np.ones(n)
                x, info = gcrotmk(A, b, maxiter=10)
                assert_equal(info, 0)
                assert_allclose(A.dot(x) - b, 0, atol=1e-14)

                x, info = gcrotmk(A, b, rtol=0, maxiter=10)
                if info == 0:
                    assert_allclose(A.dot(x) - b, 0, atol=1e-14)

                b = np.random.rand(n)
                x, info = gcrotmk(A, b, maxiter=10)
                assert_equal(info, 0)
                assert_allclose(A.dot(x) - b, 0, atol=1e-14)

                x, info = gcrotmk(A, b, rtol=0, maxiter=10)
                if info == 0:
                    assert_allclose(A.dot(x) - b, 0, atol=1e-14)

    def test_nans(self):
        A = eye_array(3, format='lil')
        A[1,1] = np.nan
        b = np.ones(3)

        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", ".*called without specifying.*", DeprecationWarning)
            x, info = gcrotmk(A, b, rtol=0, maxiter=10)
            assert_equal(info, 1)

    def test_truncate(self):
        np.random.seed(1234)
        A = np.random.rand(30, 30) + np.eye(30)
        b = np.random.rand(30)

        for truncate in ['oldest', 'smallest']:
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore", ".*called without specifying.*", DeprecationWarning)
                x, info = gcrotmk(A, b, m=10, k=10, truncate=truncate,
                                  rtol=1e-4, maxiter=200)
            assert_equal(info, 0)
            assert_allclose(A.dot(x) - b, 0, atol=1e-3)

    def test_CU(self):
        for discard_C in (True, False):
            # Check that C,U behave as expected
            CU = []
            x0, count_0 = do_solve(CU=CU, discard_C=discard_C)
            assert_(len(CU) > 0)
            assert_(len(CU) <= 6)

            if discard_C:
                for c, u in CU:
                    assert_(c is None)

            # should converge immediately
            x1, count_1 = do_solve(CU=CU, discard_C=discard_C)
            if discard_C:
                assert_equal(count_1, 2 + len(CU))
            else:
                assert_equal(count_1, 3)
            assert_(count_1 <= count_0/2)
            assert_allclose(x1, x0, atol=1e-14)

    def test_denormals(self):
        # Check that no warnings are emitted if the matrix contains
        # numbers for which 1/x has no float representation, and that
        # the solver behaves properly.
        A = np.array([[1, 2], [3, 4]], dtype=float)
        A *= 100 * np.nextafter(0, 1)

        b = np.array([1, 1])

        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", ".*called without specifying.*", DeprecationWarning)
            xp, info = gcrotmk(A, b)

        if info == 0:
            assert_allclose(A.dot(xp), b)

    @pytest.mark.parametrize('dtype', [np.complex64, np.complex128])
    def test_complex_breakdown(self, dtype):
        # Regression test for gh-19644: exact Arnoldi breakdown with complex
        # RHS (real or complex A) must not emit RuntimeWarning in 1/hcur[-1].
        rdtype = np.finfo(dtype).dtype
        A_real = np.eye(4, dtype=rdtype)
        A_cplx = np.eye(4, dtype=dtype)
        bs = [
            np.ones(4, dtype=dtype),
            np.array([1j, 0, 0, 0], dtype=dtype),
            np.ones(4, dtype=dtype) * dtype(3 + 4j),
        ]
        tol = 1e-6 if dtype == np.complex64 else 1e-12

        for A_mat in (A_real, A_cplx):
            for b_vec in bs:
                with warnings.catch_warnings():
                    warnings.simplefilter("error", RuntimeWarning)
                    x, info = gcrotmk(A_mat, b_vec, rtol=tol, atol=0)
                assert_equal(info, 0)
                assert_equal(x.dtype, dtype)
                assert_allclose(x, b_vec, rtol=tol, atol=tol)

        # Also check real A with complex b matches real + 1j * imag
        vals = np.arange(1, 17, dtype=rdtype)
        b_grid = (vals - 2j * vals).astype(dtype)
        A_id = np.eye(len(b_grid), dtype=rdtype)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            x, info = gcrotmk(A_id, b_grid, atol=1e-5)
            x_re, info_re = gcrotmk(A_id, b_grid.real, atol=1e-5)
            x_im, info_im = gcrotmk(A_id, b_grid.imag, atol=1e-5)
        assert_equal(info, 0)
        assert_equal(info_re, 0)
        assert_equal(info_im, 0)
        assert_allclose(x, x_re + 1j * x_im, rtol=tol, atol=tol)

    @pytest.mark.parametrize('A_dtype, b_dtype, rtol', [
        (np.float64, np.complex128, 1e-10),
        (np.float32, np.complex64, 1e-5),
        (np.float64, np.complex64, 1e-10),
        (np.complex128, np.float64, 1e-10),
        (np.complex128, np.complex128, 1e-10),
        (np.complex64, np.complex64, 1e-5),
    ])
    @pytest.mark.parametrize('truncate', ['oldest', 'smallest'])
    def test_complex_restarts_and_truncate(self, A_dtype, b_dtype, rtol, truncate):
        rng = np.random.default_rng(19644)
        n = 20
        A_mat = rng.standard_normal((n, n)) + 10.0 * np.eye(n)
        if np.issubdtype(A_dtype, np.complexfloating):
            A_mat = A_mat + 1j * rng.standard_normal((n, n))
        A_mat = A_mat.astype(A_dtype)

        b_vec = rng.standard_normal(n)
        if np.issubdtype(b_dtype, np.complexfloating):
            b_vec = b_vec + 1j * rng.standard_normal(n)
        b_vec = b_vec.astype(b_dtype)

        x_ref = np.linalg.solve(A_mat.astype(np.complex128),
                                b_vec.astype(np.complex128))
        expected_dtype = np.result_type(A_dtype, b_dtype)

        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            x, info = gcrotmk(A_mat, b_vec, m=4, k=3, truncate=truncate,
                              rtol=rtol, atol=0)
        assert_equal(info, 0)
        assert_equal(x.dtype, expected_dtype)
        assert_allclose(x, x_ref, rtol=10 * rtol, atol=10 * rtol)

    def test_complex_hermitian_and_preconditioned(self):
        rng = np.random.default_rng(19645)
        n = 20
        M0 = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
        A_herm = M0 + M0.conj().T + 15.0 * np.eye(n)
        b_vec = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        x_ref = np.linalg.solve(A_herm, b_vec)

        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            x, info = gcrotmk(A_herm, b_vec, m=4, k=3, rtol=1e-10, atol=0)
        assert_equal(info, 0)
        assert_allclose(x, x_ref, rtol=1e-9, atol=1e-9)

        # Real A + complex b with a real preconditioner M
        A_real = rng.standard_normal((n, n)) + 10.0 * np.eye(n)
        M_real = np.linalg.inv(A_real + 0.5 * rng.standard_normal((n, n)))
        x_ref_r = np.linalg.solve(A_real, b_vec)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            x_p, info_p = gcrotmk(A_real, b_vec, M=M_real, m=4, k=3,
                                  rtol=1e-10, atol=0)
        assert_equal(info_p, 0)
        assert_allclose(x_p, x_ref_r, rtol=1e-9, atol=1e-9)

    def test_CU_real_to_complex_aliased_and_edge_cases(self):
        rng = np.random.default_rng(19646)
        n = 15
        A_mat = rng.standard_normal((n, n)) + 10.0 * np.eye(n)
        b_vec = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        x_ref = np.linalg.solve(A_mat, b_vec)

        u0 = rng.standard_normal(n)
        u1 = u0 + 0.01 * rng.standard_normal(n)
        u2 = u0 + 0.01 * rng.standard_normal(n)
        CU = [(None, u0.copy()), (None, u1.copy()), (None, u2.copy())]

        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            x, info = gcrotmk(A_mat, b_vec, m=4, k=10, CU=CU, rtol=1e-10, atol=0)
        assert_equal(info, 0)
        assert_allclose(x, x_ref, rtol=1e-9, atol=1e-9)
        assert_(any(c is not None for c, _ in CU))
        for c, u in CU:
            if c is not None:
                assert_allclose(A_mat @ u, c, atol=1e-12)

        # Aliased duplicate CU entries must not corrupt kept vectors before break
        u_dup = (rng.standard_normal(n) + 1j * rng.standard_normal(n))
        u_ind = (rng.standard_normal(n) + 1j * rng.standard_normal(n))
        CU_dup = [(None, u_dup), (None, u_dup), (None, u_ind)]
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            x_dup, info_dup = gcrotmk(A_mat, b_vec, m=4, k=10, CU=CU_dup,
                                      rtol=1e-10, atol=0)
        assert_equal(info_dup, 0)
        assert_allclose(x_dup, x_ref, rtol=1e-9, atol=1e-9)
        assert_(any(c is not None for c, _ in CU_dup))
        for c, u in CU_dup:
            if c is not None:
                assert_allclose(A_mat @ u, c, atol=1e-12)

        # Zero and subnormal complex vectors in CU must be discarded cleanly
        eps_min = np.nextafter(np.float64(0), np.float64(1))
        for u_bad in (np.zeros(n, dtype=np.complex128),
                      np.ones(n, dtype=np.complex128) * (10 * eps_min)):
            CU_bad = [(None, u_bad)]
            with warnings.catch_warnings():
                warnings.simplefilter("error", RuntimeWarning)
                x0, info0 = gcrotmk(A_mat, b_vec, m=4, k=5, CU=CU_bad,
                                    rtol=1e-10, atol=0)
            assert_equal(info0, 0)
            assert_allclose(x0, x_ref, rtol=1e-9, atol=1e-9)

    @pytest.mark.parametrize('dtype', [np.complex64, np.complex128])
    def test_denormals_and_nans_complex(self, dtype):
        rdtype = np.finfo(dtype).dtype
        eps_min = np.nextafter(rdtype.type(0), rdtype.type(1))
        A_den = np.array([[1, 2], [3, 4]], dtype=rdtype) * (100 * eps_min)
        b_den = np.array([1 + 1j, 1 - 2j], dtype=dtype)

        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            xp, info = gcrotmk(A_den, b_den)
        if info == 0:
            assert_allclose(A_den @ xp, b_den)

        A_nan = np.eye(3, dtype=rdtype)
        A_nan[1, 1] = np.nan
        b_nan = np.ones(3, dtype=dtype) * dtype(1 + 2j)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            _, info_nan = gcrotmk(A_nan, b_nan, rtol=0, maxiter=10)
        assert_equal(info_nan, 1)

    @pytest.mark.parametrize('dtype, scale', [
        (np.float64, 1e200),
        (np.complex128, 1e200),
        (np.float32, 1e25),
        (np.complex64, 1e25),
    ])
    def test_finite_y_beta_overflow(self, dtype, scale):
        # _fgmres returns finite y ~ scale, then y *= beta overflows to inf;
        # solver must bail out cleanly with info == 1 and no RuntimeWarning.
        rdtype = np.finfo(dtype).dtype
        A_tiny = np.diag(np.array([1.0, 2.0], dtype=rdtype) / rdtype.type(scale))
        if np.issubdtype(dtype, np.complexfloating):
            b_huge = np.array([1 + 1j, 1 - 1j], dtype=dtype) * rdtype.type(scale)
        else:
            b_huge = np.array([1.0, 1.0], dtype=dtype) * rdtype.type(scale)

        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            _, info = gcrotmk(A_tiny, b_huge)
        assert_equal(info, 1)

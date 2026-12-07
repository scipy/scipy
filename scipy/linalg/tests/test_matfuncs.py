#
# Created by: Pearu Peterson, March 2002
#
""" Test functions for linalg.matfuncs module

"""
import functools
import pytest
import warnings

import numpy as np
from numpy import array, identity, sqrt
from numpy.testing import (assert_array_almost_equal, assert_allclose, assert_,
                           assert_array_less, assert_array_equal)

from scipy._lib._array_api import (make_xp_test_case, xp_assert_close, xp_assert_equal,
                                   make_xp_pytest_param, tuple_aware_to_xp,
                                   tuple_aware_xp_assert_close, is_numpy)
import scipy._external.array_api_extra as xpx
import scipy.linalg
from scipy.linalg import (funm, signm, logm, sqrtm, fractional_matrix_power,
                          expm, expm_frechet, expm_cond, norm, khatri_rao,
                          cosm, sinm, tanm, coshm, sinhm, tanhm, schur)

from scipy.linalg import _batched_linalg, _matfuncs_inv_ssq
from scipy.linalg._matfuncs_inv_ssq import LogmExactlySingularWarning
import scipy.linalg._expm_frechet
from scipy.linalg import LinAlgWarning
from scipy.linalg.blas import HAS_ILP64
from scipy._lib._testutils import IS_WASM, check_free_memory
from scipy.optimize import minimize


def _get_al_mohy_higham_2012_experiment_1():
    """
    Return the test matrix from Experiment (1) of [1]_.

    References
    ----------
    .. [1] Awad H. Al-Mohy and Nicholas J. Higham (2012)
           "Improved Inverse Scaling and Squaring Algorithms
           for the Matrix Logarithm."
           SIAM Journal on Scientific Computing, 34 (4). C152-C169.
           ISSN 1095-7197

    """
    A = np.array([
        [3.2346e-1, 3e4, 3e4, 3e4],
        [0, 3.0089e-1, 3e4, 3e4],
        [0, 0, 3.2210e-1, 3e4],
        [0, 0, 0, 3.0744e-1]], dtype=float)
    return A


class TestFunm:

    @pytest.mark.parametrize('dtype', [np.float32, np.float64,
                                       np.complex64, np.complex128])
    @pytest.mark.parametrize('n', [1, 2, 5, 20])
    def test_exp_matches_expm(self, dtype, n):
        rng = np.random.default_rng(1234)
        A = rng.standard_normal((n, n))
        if np.issubdtype(dtype, np.complexfloating):
            A = A + 1j*rng.standard_normal((n, n))
        A = (A / np.sqrt(n)).astype(dtype)
        F = funm(A, np.exp)
        assert F.dtype == dtype
        single = dtype in (np.float32, np.complex64)
        expected = expm(A.astype(np.complex128 if np.iscomplexobj(A) else np.float64))
        tol = 1e-5 if single else 1e-13
        assert_allclose(F, expected, rtol=tol, atol=tol*np.abs(expected).max())

    def test_repeated_eigenvalues(self):
        # Equal diagonal entries of the Schur form make denominators of the
        # recurrence zero; where the matrix does not couple them, the result is
        # still the exact one.
        d = np.array([2.0, 2.0, 3.0, 2.0])
        F, _ = funm(np.diag(d), np.exp, disp=False)
        assert_allclose(F, np.diag(np.exp(d)), rtol=1e-14)
        F, _ = funm(np.eye(4), np.sin, disp=False)
        assert_allclose(F, np.sin(1.0)*np.eye(4), rtol=1e-14)
        # The same complex conjugate pair three times
        A = np.kron(np.eye(3), np.array([[1.0, -2.0], [3.0, 1.0]]))
        F, _ = funm(A, np.exp, disp=False)
        assert_allclose(F, expm(A), rtol=1e-13, atol=1e-13*np.abs(expm(A)).max())

    @pytest.mark.parametrize('dtype', [np.float32, np.float64])
    def test_rsf2csf_kernel(self, dtype):
        rng = np.random.default_rng(4321)
        n = 30
        A = rng.standard_normal((n, n)).astype(dtype)
        T, Z = schur(A)
        blocks = np.flatnonzero(np.diag(T, -1))
        assert blocks.size > 0
        ctype = np.result_type(dtype, np.complex64)
        Tc, Zc = T.astype(ctype, order='F'), Z.astype(ctype, order='F')
        assert _batched_linalg._rsf2csf(Tc, Zc) is None

        tol = 1e-4 if dtype == np.float32 else 1e-12
        assert_array_equal(np.tril(Tc, -1), 0)
        assert_allclose(Zc.conj().T @ Zc, np.eye(n), atol=tol)
        assert_allclose(Zc @ Tc @ Zc.conj().T, A, atol=tol*np.abs(A).max())
        # Each 2x2 block of the real Schur form, standardized by ?gees as
        # [[a, b], [c, a]], gives a + i*sqrt(|b c|) first, then its conjugate
        expected = np.diag(T).astype(ctype)
        for k in blocks:
            w = np.sqrt(abs(T[k, k+1])) * np.sqrt(abs(T[k+1, k]))
            expected[k] += 1j*w
            expected[k+1] -= 1j*w
        assert_allclose(np.diag(Tc), expected, rtol=tol, atol=tol)

    def test_compiled_kernels_input_validation(self):
        T = np.eye(3, dtype=complex, order='F')
        with pytest.raises(ValueError, match="F-contiguous"):
            _batched_linalg._rsf2csf(np.ascontiguousarray(T), T.copy(order='F'))
        with pytest.raises(TypeError, match="complex64 or complex128"):
            _batched_linalg._rsf2csf(np.eye(3, order='F'), np.eye(3, order='F'))
        with pytest.raises(TypeError, match="complex64 or complex128"):
            _batched_linalg._funm_parlett(T.copy(order='F'),
                                          T.astype(np.complex64, order='F'), 1.0)
        with pytest.raises(ValueError, match="same shape"):
            _batched_linalg._funm_parlett(T.copy(order='F'),
                                          np.eye(2, dtype=complex, order='F'), 1.0)
        F = T.copy(order='F')
        F.flags.writeable = False
        with pytest.raises(ValueError, match="writeable"):
            _batched_linalg._funm_parlett(F, T, 1.0)
        Z = T.copy(order='F')
        Z.flags.writeable = False
        with pytest.raises(ValueError, match="writeable"):
            _batched_linalg._rsf2csf(T.copy(order='F'), Z)


class TestSignM:

    def test_nils(self):
        a = array([[29.2, -24.2, 69.5, 49.8, 7.],
                   [-9.2, 5.2, -18., -16.8, -2.],
                   [-10., 6., -20., -18., -2.],
                   [-9.6, 9.6, -25.5, -15.4, -2.],
                   [9.8, -4.8, 18., 18.2, 2.]])
        cr = array([[11.94933333,-2.24533333,15.31733333,21.65333333,-2.24533333],
                    [-3.84266667,0.49866667,-4.59066667,-7.18666667,0.49866667],
                    [-4.08,0.56,-4.92,-7.6,0.56],
                    [-4.03466667,1.04266667,-5.59866667,-7.02666667,1.04266667],
                    [4.15733333,-0.50133333,4.90933333,7.81333333,-0.50133333]])
        r = signm(a)
        assert_array_almost_equal(r,cr)

    def test_defective1(self):
        a = array([[0.0,1,0,0],[1,0,1,0],[0,0,0,1],[0,0,1,0]])
        signm(a)
        #XXX: what would be the correct result?

    def test_defective2(self):
        a = array((
            [29.2,-24.2,69.5,49.8,7.0],
            [-9.2,5.2,-18.0,-16.8,-2.0],
            [-10.0,6.0,-20.0,-18.0,-2.0],
            [-9.6,9.6,-25.5,-15.4,-2.0],
            [9.8,-4.8,18.0,18.2,2.0]))
        signm(a)
        #XXX: what would be the correct result?

    def test_defective3(self):
        a = array([[-2., 25., 0., 0., 0., 0., 0.],
                   [0., -3., 10., 3., 3., 3., 0.],
                   [0., 0., 2., 15., 3., 3., 0.],
                   [0., 0., 0., 0., 15., 3., 0.],
                   [0., 0., 0., 0., 3., 10., 0.],
                   [0., 0., 0., 0., 0., -2., 25.],
                   [0., 0., 0., 0., 0., 0., -3.]])
        signm(a)
        #XXX: what would be the correct result?

    @pytest.mark.parametrize('dtype', [np.float32, np.float64,
                                       np.complex64, np.complex128])
    def test_signm_dtype_preservation(self, dtype):
        # gh-25657: signm upcast float32/complex64 for defective matrices
        # (the iterative fall-through branch) while the non-defective branch
        # preserved dtype. Output dtype must depend on input dtype, not values.
        non_defective = np.array([[2, 1], [0, 3]], dtype=dtype)  # distinct eigs
        defective = np.array([[2, 1], [0, 2]], dtype=dtype)      # repeated eig
        assert signm(non_defective).dtype == dtype
        assert signm(defective).dtype == dtype


class TestLogM:
    @pytest.mark.filterwarnings("ignore:.*inaccurate.*:RuntimeWarning")
    def test_nils(self):
        a = array([[-2., 25., 0., 0., 0., 0., 0.],
                   [0., -3., 10., 3., 3., 3., 0.],
                   [0., 0., 2., 15., 3., 3., 0.],
                   [0., 0., 0., 0., 15., 3., 0.],
                   [0., 0., 0., 0., 3., 10., 0.],
                   [0., 0., 0., 0., 0., -2., 25.],
                   [0., 0., 0., 0., 0., 0., -3.]])
        m = (identity(7)*3.1+0j)-a
        logm(m)
        #XXX: what would be the correct result?

    @pytest.mark.filterwarnings("ignore:.*inaccurate.*:RuntimeWarning")
    def test_al_mohy_higham_2012_experiment_1_logm(self):
        # The logm completes the round trip successfully.
        # Note that the expm leg of the round trip is badly conditioned.
        A = _get_al_mohy_higham_2012_experiment_1()
        A_logm = logm(A)
        A_round_trip = expm(A_logm)
        assert_allclose(A_round_trip, A, rtol=5e-5, atol=1e-14)

    def test_al_mohy_higham_2012_experiment_1_funm_log(self):
        # The raw funm with np.log does not complete the round trip.
        # Note that the expm leg of the round trip is badly conditioned.
        A = _get_al_mohy_higham_2012_experiment_1()
        A_funm_log = funm(A, np.log)
        A_round_trip = expm(A_funm_log)
        assert_(not np.allclose(A_round_trip, A, rtol=1e-5, atol=1e-14))

    def test_round_trip_random_float(self):
        rng = np.random.default_rng(1738098768840254)
        for n in range(1, 6):
            M_unscaled = rng.uniform(size=(n, n))
            for scale in np.logspace(-4, 4, 9):
                M = M_unscaled * scale

                # Eigenvalues are related to the branch cut.
                W = np.linalg.eigvals(M)
                err_msg = f'M:{M} eivals:{W}'

                # Check sqrtm round trip because it is used within logm.
                M_sqrtm = sqrtm(M)
                M_sqrtm_round_trip = M_sqrtm @ M_sqrtm
                assert_allclose(M_sqrtm_round_trip, M)

                # Check logm round trip.
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)

                    M_logm = logm(M)
                    M_logm_round_trip = expm(M_logm)
                    assert_allclose(M_logm_round_trip, M, err_msg=err_msg)

    def test_round_trip_random_complex(self):
        rng = np.random.default_rng(1738098768840254)
        for n in range(1, 6):
            M_unscaled = (rng.standard_normal((n, n)) +
                          1j*rng.standard_normal((n, n)))
            for scale in np.logspace(-4, 4, 9):
                M = M_unscaled * scale
                M_logm = logm(M)
                M_round_trip = expm(M_logm)
                assert_allclose(M_round_trip, M)

    def test_logm_type_preservation_and_conversion(self):
        # The logm matrix function should preserve the type of a matrix
        # whose eigenvalues are positive with zero imaginary part.
        # Test this preservation for variously structured matrices.
        complex_dtype_chars = ('F', 'D', 'G')
        for matrix_as_list in (
                [[1, 0], [0, 1]],
                [[1, 0], [1, 1]],
                [[2, 1], [1, 1]],
                [[2, 3], [1, 2]]):

            # check that the spectrum has the expected properties
            W = scipy.linalg.eigvals(matrix_as_list)
            assert_(not any(w.imag or w.real < 0 for w in W))

            # check float type preservation
            A = np.array(matrix_as_list, dtype=float)
            A_logm = logm(A)
            assert_(A_logm.dtype.char not in complex_dtype_chars)

            # check complex type preservation
            A = np.array(matrix_as_list, dtype=complex)
            A_logm = logm(A)
            assert_(A_logm.dtype.char in complex_dtype_chars)

            # check float->complex type conversion for the matrix negation
            A = -np.array(matrix_as_list, dtype=float)
            A_logm = logm(A)
            assert_(A_logm.dtype.char in complex_dtype_chars)

    def test_complex_spectrum_real_logm(self):
        # This matrix has complex eigenvalues and real logm.
        # Its output dtype depends on its input dtype.
        M = [[1, 1, 2], [2, 1, 1], [1, 2, 1]]
        for dt in float, complex:
            X = np.array(M, dtype=dt)
            w = scipy.linalg.eigvals(X)
            assert_(1e-2 < np.absolute(w.imag).sum())
            Y = logm(X)
            assert_(np.issubdtype(Y.dtype, np.inexact))
            assert_allclose(expm(Y), X)

    def test_real_mixed_sign_spectrum(self):
        # These matrices have real eigenvalues with mixed signs.
        # The output logm dtype is complex, regardless of input dtype.
        for M in (
                [[1, 0], [0, -1]],
                [[0, 1], [1, 0]]):
            for dt in float, complex:
                A = np.array(M, dtype=dt)
                A_logm, info = logm(A)
                assert_(np.issubdtype(A_logm.dtype, np.complexfloating))

    def test_exactly_singular(self):
        A = np.array([[0, 0], [1j, 1j]])
        B = np.asarray([[1, 1], [0, 0]])
        for M in A, A.T, B, B.T:
            with pytest.warns(_matfuncs_inv_ssq.LogmExactlySingularWarning):
                L = logm(M)
            E = expm(L)
            assert_allclose(E, M, atol=1e-14)

    def test_nearly_singular(self):
        M = np.array([[1e-100]])
        with pytest.warns(_matfuncs_inv_ssq.LogmNearlySingularWarning):
            L = logm(M)
        E = expm(L)
        assert_allclose(E, M, atol=1e-14)

    def test_opposite_sign_complex_eigenvalues(self):
        # See gh-6113
        E = [[0, 1], [-1, 0]]
        L = [[0, np.pi*0.5], [-np.pi*0.5, 0]]
        assert_allclose(expm(L), E, atol=1e-14)
        assert_allclose(logm(E), L, atol=1e-14)
        E = [[1j, 4], [0, -1j]]
        L = [[1j*np.pi*0.5, 2*np.pi], [0, -1j*np.pi*0.5]]
        assert_allclose(expm(L), E, atol=1e-14)
        assert_allclose(logm(E), L, atol=1e-14)
        E = [[1j, 0], [0, -1j]]
        L = [[1j*np.pi*0.5, 0], [0, -1j*np.pi*0.5]]
        assert_allclose(expm(L), E, atol=1e-14)
        assert_allclose(logm(E), L, atol=1e-14)

    def test_readonly(self):
        n = 5
        a = np.ones((n, n)) + np.identity(n)
        a.flags.writeable = False
        logm(a)

    @pytest.mark.xfail(reason="ValueError: attempt to get argmax of an empty sequence")
    @pytest.mark.parametrize('dt', [int, float, np.float32, complex, np.complex64])
    def test_empty(self, dt):
        a = np.empty((0, 0), dtype=dt)
        log_a = logm(a)
        a0 = np.eye(2, dtype=dt)
        log_a0 = logm(a0)

        assert log_a.shape == (0, 0)
        assert log_a.dtype == log_a0.dtype

    @pytest.mark.parametrize('dtype', [int, float, np.float32, complex, np.complex64])
    def test_no_ZeroDivisionError(self, dtype):
        # gh-17136 reported inconsistent behavior in `logm` depending on input dtype:
        # sometimes it raised an error, and sometimes it printed a warning message.
        # check that this is resolved and that the warning is emitted properly.
        with (pytest.warns(RuntimeWarning, match="logm result may be inaccurate"),
              pytest.warns(LogmExactlySingularWarning)):
            logm(np.zeros((2, 2), dtype=dtype))


class TestSqrtM:

    def test_round_trip_random_float(self):
        rng = np.random.default_rng(1738151906092735)
        for n in range(1, 6):
            M_unscaled = rng.standard_normal((n, n))
            for scale in np.logspace(-4, 4, 9):
                M = M_unscaled * scale
                M_sqrtm = sqrtm(M)
                M_sqrtm_round_trip = M_sqrtm.dot(M_sqrtm)
                assert_allclose(M_sqrtm_round_trip, M)

    def test_round_trip_random_complex(self):
        rng = np.random.default_rng(1738151906092736)
        for n in range(1, 6):
            M_unscaled = (rng.standard_normal((n, n)) +
                          1j * rng.standard_normal((n, n)))
            for scale in np.logspace(-4, 4, 9):
                M = M_unscaled * scale
                M_sqrtm = sqrtm(M)
                M_sqrtm_round_trip = M_sqrtm.dot(M_sqrtm)
                assert_allclose(M_sqrtm_round_trip, M)

    def test_bad(self):
        # See https://web.archive.org/web/20051220232650/http://www.maths.man.ac.uk/~nareports/narep336.ps.gz
        e = 2**-5
        se = sqrt(e)
        a = array([[1.0,0,0,1],
                   [0,e,0,0],
                   [0,0,e,0],
                   [0,0,0,1]])
        sa = array([[1,0,0,0.5],
                    [0,se,0,0],
                    [0,0,se,0],
                    [0,0,0,1]])
        assert_array_almost_equal(sa @ sa, a)
        # Check default sqrtm.
        esa = sqrtm(a)
        assert_array_almost_equal(esa @ esa, a)

    def test_sqrtm_type_preservation_and_conversion(self):
        # The sqrtm matrix function should preserve the type of a matrix
        # whose eigenvalues are nonnegative with zero imaginary part.
        # Test this preservation for variously structured matrices.
        complex_dtype_chars = ('F', 'D', 'G')
        for matrix_as_list in (
                [[1, 0], [0, 1]],
                [[1, 0], [1, 1]],
                [[2, 1], [1, 1]],
                [[2, 3], [1, 2]],
                [[1, 1], [1, 1]]):

            # check that the spectrum has the expected properties
            W = scipy.linalg.eigvals(matrix_as_list)
            assert_(not any(w.imag or w.real < 0 for w in W))

            # Last test matrix is singular so suppress the warning
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", LinAlgWarning)

                # check float type preservation
                A = np.array(matrix_as_list, dtype=float)
                A_sqrtm = sqrtm(A)
                assert_(A_sqrtm.dtype.char not in complex_dtype_chars)

                # check complex type preservation
                A = np.array(matrix_as_list, dtype=complex)
                A_sqrtm = sqrtm(A)
                assert_(A_sqrtm.dtype.char in complex_dtype_chars)

                # check float->complex type conversion for the matrix negation
                A = -np.array(matrix_as_list, dtype=float)
                A_sqrtm = sqrtm(A)
                assert_(A_sqrtm.dtype.char in complex_dtype_chars)

    def test_sqrtm_type_conversion_mixed_sign_or_complex_spectrum(self):
        complex_dtype_chars = ('F', 'D', 'G')
        for matrix_as_list in (
                [[1, 0], [0, -1]],
                [[0, 1], [1, 0]],
                [[0, 1, 0], [0, 0, -1], [1, 0, 0]]):

            # check that the spectrum has the expected properties
            W = scipy.linalg.eigvals(matrix_as_list)
            assert_(any(w.imag or w.real < 0 for w in W))

            # check complex->complex
            A = np.array(matrix_as_list, dtype=complex)
            A_sqrtm = sqrtm(A)
            assert_(A_sqrtm.dtype.char in complex_dtype_chars)

            # check float->complex
            A = np.array(matrix_as_list, dtype=float)
            A_sqrtm = sqrtm(A)
            assert_(A_sqrtm.dtype.char in complex_dtype_chars)

    def test_al_mohy_higham_2012_experiment_1(self):
        # Matrix square root of a tricky upper triangular matrix.
        A = _get_al_mohy_higham_2012_experiment_1()
        A_sqrtm = sqrtm(A)
        A_round_trip = A_sqrtm @ A_sqrtm
        assert_allclose(A_round_trip, A, rtol=1e-5)
        assert_allclose(np.tril(A_round_trip), np.tril(A))

    def test_strict_upper_triangular(self):
        # This matrix has no square root but upper triangular hence upper
        # triangle will be filled with junk values.
        for dt in int, float:
            A = np.array([
                [0, 3, 0, 0],
                [0, 0, 3, 0],
                [0, 0, 0, 3],
                [0, 0, 0, 0]], dtype=dt)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", LinAlgWarning)

                A_sqrtm = sqrtm(A)
                assert_allclose(np.tril(A_sqrtm), np.zeros((4, 4)))
                assert np.isnan(A_sqrtm).any()
                assert np.isinf(A_sqrtm).any()

    # Future edit: This squareroot is not possible to find algorithmically
    # with the current methods. Now sqrtm docstring has another example of
    # such matrix whose squareroot is not a polynomial in it. Hence no need
    # to test it here.
    """
    def test_weird_matrix(self):
        # The square root of matrix B exists.
        for dt in int, float:
            A = np.array([
                [0, 0, 1],
                [0, 0, 0],
                [0, 1, 0]], dtype=dt)
            B = np.array([
                [0, 1, 0],
                [0, 0, 0],
                [0, 0, 0]], dtype=dt)
            assert_array_equal(B, A @ A)

            # But scipy sqrtm is not clever enough to find it.
            B_sqrtm, info = sqrtm(B, disp=False)
            assert_(np.isnan(B_sqrtm).all())
    """

    def test_opposite_sign_complex_eigenvalues(self):
        M = [[2j, 4], [0, -2j]]
        R = [[1+1j, 2], [0, 1-1j]]
        assert_allclose(np.dot(R, R), M, atol=1e-14)
        assert_allclose(sqrtm(M), R, atol=1e-14)

    def test_gh4866(self):
        M = np.array([[1, 0, 0, 1],
                      [0, 0, 0, 0],
                      [0, 0, 0, 0],
                      [1, 0, 0, 1]])
        R = np.array([[sqrt(0.5), 0, 0, sqrt(0.5)],
                      [0, 0, 0, 0],
                      [0, 0, 0, 0],
                      [sqrt(0.5), 0, 0, sqrt(0.5)]])
        assert_allclose(R @ R, M, atol=1e-14)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", LinAlgWarning)

            assert_allclose(sqrtm(M), R, atol=1e-14)

    def test_gh5336(self):
        M = np.diag([2, 1, 0])
        R = np.diag([sqrt(2), 1, 0])
        assert_allclose(R @ R, M, atol=1e-14)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=LinAlgWarning)
            assert_allclose(sqrtm(M), R, atol=1e-14)

    def test_gh7839(self):
        M = np.zeros((2, 2))
        R = np.zeros((2, 2))
        # Catch and silence LinAlgWarning
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=LinAlgWarning)

            assert_allclose(sqrtm(M), R, atol=1e-14)

    def test_gh17918(self):
        M = np.empty((19, 19))
        M.fill(0.94)
        np.fill_diagonal(M, 1)
        assert np.isrealobj(sqrtm(M))

    def test_gh23278(self):
        M = np.array([[1., 0., 0.], [0, 1, -1j], [0, 1j, 2]])
        sq = sqrtm(M)
        assert_allclose(sq @ sq, M, atol=1e-14)
        sq = sqrtm(M.astype(np.complex64))
        assert_allclose(sq @ sq, M, atol=1e-6)

    def test_data_size_preservation_uint_in_float_out(self):
        M = np.eye(10, dtype=np.uint8)
        assert sqrtm(M).dtype == np.float64
        M = np.eye(10, dtype=np.uint16)
        assert sqrtm(M).dtype == np.float64
        M = np.eye(10, dtype=np.uint32)
        assert sqrtm(M).dtype == np.float64
        M = np.eye(10, dtype=np.uint64)
        assert sqrtm(M).dtype == np.float64

    def test_data_size_preservation_int_in_float_out(self):
        M = np.eye(10, dtype=np.int8)
        assert sqrtm(M).dtype == np.float64
        M = np.eye(10, dtype=np.int16)
        assert sqrtm(M).dtype == np.float64
        M = np.eye(10, dtype=np.int32)
        assert sqrtm(M).dtype == np.float64
        M = np.eye(10, dtype=np.int64)
        assert sqrtm(M).dtype == np.float64

    def test_data_size_preservation_int_in_comp_out(self):
        M = np.array([[2, 4], [0, -2]], dtype=np.int8)
        assert sqrtm(M).dtype == np.complex128
        M = np.array([[2, 4], [0, -2]], dtype=np.int16)
        assert sqrtm(M).dtype == np.complex128
        M = np.array([[2, 4], [0, -2]], dtype=np.int32)
        assert sqrtm(M).dtype == np.complex128
        M = np.array([[2, 4], [0, -2]], dtype=np.int64)
        assert sqrtm(M).dtype == np.complex128

    @pytest.mark.filterwarnings("ignore::DeprecationWarning")
    def test_data_size_preservation_float_in_float_out(self):
        M = np.eye(10, dtype=np.float16)
        assert sqrtm(M).dtype == np.float32
        M = np.eye(10, dtype=np.float32)
        assert sqrtm(M).dtype == np.float32
        M = np.eye(10, dtype=np.float64)
        assert sqrtm(M).dtype == np.float64
        if hasattr(np, 'float128'):
            M = np.eye(10, dtype=np.float128)
            assert sqrtm(M).dtype == np.float64

    @pytest.mark.filterwarnings("ignore::DeprecationWarning")
    def test_data_size_preservation_float_in_comp_out(self):
        M = np.array([[2, 4], [0, -2]], dtype=np.float16)
        assert sqrtm(M).dtype == np.complex64
        M = np.array([[2, 4], [0, -2]], dtype=np.float32)
        assert sqrtm(M).dtype == np.complex64
        M = np.array([[2, 4], [0, -2]], dtype=np.float64)
        assert sqrtm(M).dtype == np.complex128
        if hasattr(np, 'float128') and hasattr(np, 'complex256'):
            M = np.array([[2, 4], [0, -2]], dtype=np.float128)
            assert sqrtm(M).dtype == np.complex128

    @pytest.mark.filterwarnings("ignore::DeprecationWarning")
    def test_data_size_preservation_comp_in_comp_out(self):
        M = np.array([[2j, 4], [0, -2j]], dtype=np.complex64)
        assert sqrtm(M).dtype == np.complex64
        M = np.array([[2j, 4], [0, -2j]], dtype=np.complex128)
        assert sqrtm(M).dtype == np.complex128
        if hasattr(np, 'complex256'):
            M = np.array([[2j, 4], [0, -2j]], dtype=np.complex256)
            assert sqrtm(M).dtype == np.complex128

    @pytest.mark.parametrize('dt', [int, float, np.float32, complex, np.complex64])
    def test_empty(self, dt):
        a = np.empty((0, 0), dtype=dt)
        s = sqrtm(a)
        a0 = np.eye(2, dtype=dt)
        s0 = sqrtm(a0)

        assert s.shape == (0, 0)
        assert s.dtype == s0.dtype

    def test_cf_noncontig_nd_inputs(self):
        # Check that non-contiguous arrays are handled correctly.
        # Generate an L, U pair for invertible random matrix.
        rng = np.random.default_rng(1738151906092737)
        n = 13
        A = rng.uniform(size=(3, 2*n, 2*n))
        L, U = np.tril(A, k=-1) + np.eye(2*n), np.triu(A)
        A = L @ U
        # Create strided views of 3D array.
        A_noncontig_c = A[:, ::2, ::2]
        A_noncontig_f = np.asfortranarray(A)[:, 1::2, 1::2]
        assert_allclose(sqrtm(A[:, ::2, ::2]), sqrtm(A_noncontig_c))
        assert_allclose(sqrtm(A[:, 1::2, 1::2]), sqrtm(A_noncontig_f))

    def test_empty_sizes(self):
        A = np.empty(shape=[4, 0, 5, 5], dtype=float)
        assert_array_equal(sqrtm(A), A)

    def test_negative_strides(self):
        rng = np.random.default_rng(1738151906092738)
        A = rng.uniform(size=(3, 5, 5))
        A_negneg_orig = A[:, ::-1, ::-1]
        A_negneg_copy = A[:, ::-1, ::-1].copy()
        assert_allclose(sqrtm(A_negneg_orig), sqrtm(A_negneg_copy))

        A_posneg_orig = A[:, :, ::-1]
        A_posneg_copy = A[:, :, ::-1].copy()
        assert_allclose(sqrtm(A_posneg_orig), sqrtm(A_posneg_copy))

        A_negpos_orig = A[:, ::-1, :]
        A_negpos_copy = A[:, ::-1, :].copy()
        assert_allclose(sqrtm(A_negpos_orig), sqrtm(A_negpos_copy))

    @pytest.mark.parametrize('dtyp', [np.float32, np.float64,
                                      np.complex64, np.complex128])
    def test_gh24508(self, dtyp):
        # Check that sqrtm raises a warning when the input is singular
        # And for this example, the top row is filled with infs.
        a = np.array([[0, 2, 2], [0, 0, 0], [0, 0, 0]], dtype=dtyp)
        with pytest.warns(LinAlgWarning, match="Matrix is singular."):
            res = sqrtm(a)
            assert np.isinf(res[0, 1:]).all()

    def test_scalar_input(self):
        assert_allclose(sqrtm(4), [[2.0]])

    def test_1d_single_element_input(self):
        assert_allclose(sqrtm([4]), [[2.0]])

    @pytest.mark.parametrize('dt', [np.float32, np.float64])
    def test_real_schur_input(self, dt):
        # Input already in real Schur form skips ?gees; with a 2x2 block and a
        # negative eigenvalue, the block rotations were never undone.
        T = np.array([[2., 3, 1, 0], [-3, 2, 0, 1], [0, 0, -4, 1], [0, 0, 0, 5]],
                     dtype=dt)
        R = sqrtm(T)
        assert_allclose(R @ R, T, atol=100*np.finfo(dt).eps*np.abs(T).max())

    def test_real_schur_of_random(self):
        # a complex pair (a 2x2 block) and a negative real eigenvalue
        rng = np.random.default_rng(5)
        while True:
            A = rng.standard_normal((6, 6))
            ev = np.linalg.eigvals(A)
            real_ev = ev[np.abs(ev.imag) < 1e-12].real
            if np.any(np.abs(ev.imag) > 1e-8) and np.any(real_ev < 0):
                break
        T = scipy.linalg.schur(A)[0]
        R = sqrtm(T)
        assert_allclose(R @ R, T, atol=1e-12)

    @pytest.mark.parametrize('dt, t, c', [(np.float64, 1e-200, 1e200),
                                          (np.complex128, 1e-200, 1e200),
                                          (np.float32, 1e-12, 1e25),
                                          (np.complex64, 1e-12, 1e25)])
    def test_sylvester_scale(self, dt, t, c):
        # ?trsyl returns X with A X + X B = scale*C; X was multiplied by scale
        # instead of divided.
        T = np.diag(np.full(4, t)).astype(dt)
        T[0, 2] = c
        R = sqrtm(T)
        assert_allclose(R[0, 2], c / (2*np.sqrt(t)), rtol=1e-4)

    @pytest.mark.parametrize('a', [np.array(1.0), np.ones(33)])
    def test_compiled_entry_ndim(self, a):
        from scipy.linalg import _internal_matfuncs
        with pytest.raises(_internal_matfuncs.error, match="2D-array"):
            _internal_matfuncs.recursive_schur_sqrtm(a)


class TestFractionalMatrixPower:
    def test_round_trip_random_complex(self):
        rng = np.random.default_rng(1234)
        for p in range(1, 5):
            for n in range(1, 5):
                M_unscaled = (rng.standard_normal((n, n)) +
                              1j * rng.standard_normal((n, n)))
                for scale in np.logspace(-4, 4, 9):
                    M = M_unscaled * scale
                    M_root = fractional_matrix_power(M, 1/p)
                    M_round_trip = np.linalg.matrix_power(M_root, p)
                    assert_allclose(M_round_trip, M)

    def test_round_trip_random_float(self):
        # This test is more annoying because it can hit the branch cut;
        # this happens when the matrix has an eigenvalue
        # with no imaginary component and with a real negative component,
        # and it means that the principal branch does not exist.
        rng = np.random.default_rng(1234)
        for p in range(1, 5):
            for n in range(1, 5):
                M_unscaled = rng.standard_normal((n, n))
                for scale in np.logspace(-4, 4, 9):
                    M = M_unscaled * scale
                    M_root = fractional_matrix_power(M, 1/p)
                    M_round_trip = np.linalg.matrix_power(M_root, p)
                    assert_allclose(M_round_trip, M)

    def test_larger_abs_fractional_matrix_powers(self):
        rng = np.random.default_rng(1234)
        for n in (2, 3, 5):
            for i in range(10):
                M = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
                M_one_fifth = fractional_matrix_power(M, 0.2)
                # Test the round trip.
                M_round_trip = np.linalg.matrix_power(M_one_fifth, 5)
                assert_allclose(M, M_round_trip)
                # Test a large abs fractional power.
                X = fractional_matrix_power(M, -5.4)
                Y = np.linalg.matrix_power(M_one_fifth, -27)
                assert_allclose(X, Y)
                # Test another large abs fractional power.
                X = fractional_matrix_power(M, 3.8)
                Y = np.linalg.matrix_power(M_one_fifth, 19)
                assert_allclose(X, Y)

    def test_random_matrices_and_powers(self):
        # Each independent iteration of this fuzz test picks random parameters.
        # It tries to hit some edge cases.
        rng = np.random.default_rng(1726500458620605)
        nsamples = 20
        for i in range(nsamples):
            # Sample a matrix size and a random real power.
            n = rng.integers(1, 5)
            p = rng.random()

            # Sample a random real or complex matrix.
            matrix_scale = np.exp(rng.integers(-4, 5))
            A = rng.random(size=[n, n])
            if [True, False][rng.choice(2)]:
                A = A + 1j * rng.random(size=[n, n])
            A = A * matrix_scale

            # Check a couple of analytically equivalent ways
            # to compute the fractional matrix power.
            # These can be compared because they both use the principal branch.
            A_power = fractional_matrix_power(A, p)
            A_logm = logm(A)
            A_power_expm_logm = expm(A_logm * p)
            assert_allclose(A_power, A_power_expm_logm)

    def test_al_mohy_higham_2012_experiment_1(self):
        # Fractional powers of a tricky upper triangular matrix.
        A = _get_al_mohy_higham_2012_experiment_1()

        # Test remainder matrix power.
        A_funm_sqrt = funm(A, np.sqrt)
        A_sqrtm = sqrtm(A)
        A_rem_power = _matfuncs_inv_ssq._remainder_matrix_power(A, 0.5)
        A_power = fractional_matrix_power(A, 0.5)
        assert_allclose(A_rem_power, A_power, rtol=1e-11)
        assert_allclose(A_sqrtm, A_power)
        assert_allclose(A_sqrtm, A_funm_sqrt)

        # Test more fractional powers.
        for p in (1/2, 5/3):
            A_power = fractional_matrix_power(A, p)
            A_round_trip = fractional_matrix_power(A_power, 1/p)
            assert_allclose(A_round_trip, A, rtol=1e-2)
            assert_allclose(np.tril(A_round_trip, 1), np.tril(A, 1))

    def test_briggs_helper_function(self):
        rng = np.random.default_rng(1234)
        for a in rng.standard_normal(10) + 1j * rng.standard_normal(10):
            for k in range(5):
                x_observed = _matfuncs_inv_ssq._briggs_helper_function(a, k)
                x_expected = a ** np.exp2(-k) - 1
                assert_allclose(x_observed, x_expected)

    def test_type_preservation_and_conversion(self):
        # The fractional_matrix_power matrix function should preserve
        # the type of a matrix whose eigenvalues
        # are positive with zero imaginary part.
        # Test this preservation for variously structured matrices.
        complex_dtype_chars = ('F', 'D', 'G')
        for matrix_as_list in (
                [[1, 0], [0, 1]],
                [[1, 0], [1, 1]],
                [[2, 1], [1, 1]],
                [[2, 3], [1, 2]]):

            # check that the spectrum has the expected properties
            W = scipy.linalg.eigvals(matrix_as_list)
            assert_(not any(w.imag or w.real < 0 for w in W))

            # Check various positive and negative powers
            # with absolute values bigger and smaller than 1.
            for p in (-2.4, -0.9, 0.2, 3.3):

                # check float type preservation
                A = np.array(matrix_as_list, dtype=float)
                A_power = fractional_matrix_power(A, p)
                assert_(A_power.dtype.char not in complex_dtype_chars)

                # check complex type preservation
                A = np.array(matrix_as_list, dtype=complex)
                A_power = fractional_matrix_power(A, p)
                assert_(A_power.dtype.char in complex_dtype_chars)

                # check float->complex for the matrix negation
                A = -np.array(matrix_as_list, dtype=float)
                A_power = fractional_matrix_power(A, p)
                assert_(A_power.dtype.char in complex_dtype_chars)

    def test_type_conversion_mixed_sign_or_complex_spectrum(self):
        complex_dtype_chars = ('F', 'D', 'G')
        for matrix_as_list in (
                [[1, 0], [0, -1]],
                [[0, 1], [1, 0]],
                [[0, 1, 0], [0, 0, 1], [1, 0, 0]]):

            # check that the spectrum has the expected properties
            W = scipy.linalg.eigvals(matrix_as_list)
            assert_(any(w.imag or w.real < 0 for w in W))

            # Check various positive and negative powers
            # with absolute values bigger and smaller than 1.
            for p in (-2.4, -0.9, 0.2, 3.3):

                # check complex->complex
                A = np.array(matrix_as_list, dtype=complex)
                A_power = fractional_matrix_power(A, p)
                assert_(A_power.dtype.char in complex_dtype_chars)

                # check float->complex
                A = np.array(matrix_as_list, dtype=float)
                A_power = fractional_matrix_power(A, p)
                assert_(A_power.dtype.char in complex_dtype_chars)

    @pytest.mark.xfail(reason='Too unstable across LAPACKs.')
    def test_singular(self):
        # Negative fractional powers do not work with singular matrices.
        for matrix_as_list in (
                [[0, 0], [0, 0]],
                [[1, 1], [1, 1]],
                [[1, 2], [3, 6]],
                [[0, 0, 0], [0, 1, 1], [0, -1, 1]]):

            # Check fractional powers both for float and for complex types.
            for newtype in (float, complex):
                A = np.array(matrix_as_list, dtype=newtype)
                for p in (-0.7, -0.9, -2.4, -1.3):
                    A_power = fractional_matrix_power(A, p)
                    assert_(np.isnan(A_power).all())
                for p in (0.2, 1.43):
                    A_power = fractional_matrix_power(A, p)
                    A_round_trip = fractional_matrix_power(A_power, 1/p)
                    assert_allclose(A_round_trip, A)

    def test_opposite_sign_complex_eigenvalues(self):
        M = [[2j, 4], [0, -2j]]
        R = [[1+1j, 2], [0, 1-1j]]
        assert_allclose(np.dot(R, R), M, atol=1e-14)
        assert_allclose(fractional_matrix_power(M, 0.5), R, atol=1e-14)


class TestExpM:
    @pytest.mark.skipif(IS_WASM, reason="out of memory in WASM")
    @pytest.mark.xfail_on_32bit("out of memory in 32-bit CI workflow")
    @pytest.mark.skipif(HAS_ILP64, reason="the limit is that of 32-bit LAPACK integers")
    @pytest.mark.slow
    def test_lp64_size_limit(self):
        # n*n is passed to BLAS as an element count, so with 32-bit LAPACK integers expm
        # must refuse n = 46341 rather than overflow. The input has zero strides and
        # nothing is computed.
        check_free_memory(free_mb=10000)
        a = np.broadcast_to(np.float32(1), (46341, 46341))
        with pytest.raises(ValueError, match="ILP64"):
            expm(a)

    def test_zero(self):
        a = array([[0.,0],[0,0]])
        assert_array_almost_equal(expm(a),[[1,0],[0,1]])

    def test_single_elt(self):
        elt = expm(1)
        assert_allclose(elt, np.array([[np.e]]))

    @pytest.mark.parametrize('func', [expm, cosm, sinm, tanm, coshm, sinhm, tanhm])
    @pytest.mark.parametrize('dt',[int, float, np.float32, complex, np.complex64])
    @pytest.mark.parametrize('shape', [(0, 0), (1, 1)])
    def test_small_empty_matrix_input(self, func, dt, shape):
        # regression test for gh-11082 / gh-20372 - test behavior of expm
        # and related functions for small and zero-sized arrays.
        A = np.zeros(shape, dtype=dt)
        A0 = np.zeros((10, 10), dtype=dt)
        result = func(A)
        result0 = func(A0)
        assert result.shape == shape
        assert result.dtype == result0.dtype

    def test_2x2_input(self):
        E = np.e
        a = array([[1, 4], [1, 1]])
        aa = (E**4 + 1)/(2*E)
        bb = (E**4 - 1)/E
        assert_allclose(expm(a), array([[aa, bb], [bb/4, aa]]))
        assert expm(a.astype(np.complex64)).dtype.char == 'F'
        assert expm(a.astype(np.float32)).dtype.char == 'f'

    def test_nx2x2_input(self):
        E = np.e
        # These are integer matrices with integer eigenvalues
        a = np.array([[[1, 4], [1, 1]],
                      [[1, 3], [1, -1]],
                      [[1, 3], [4, 5]],
                      [[1, 3], [5, 3]],
                      [[4, 5], [-3, -4]]], order='F')
        # Exact results are computed symbolically
        a_res = np.array([
                          [[(E**4+1)/(2*E), (E**4-1)/E],
                           [(E**4-1)/4/E, (E**4+1)/(2*E)]],
                          [[1/(4*E**2)+(3*E**2)/4, (3*E**2)/4-3/(4*E**2)],
                           [E**2/4-1/(4*E**2), 3/(4*E**2)+E**2/4]],
                          [[3/(4*E)+E**7/4, -3/(8*E)+(3*E**7)/8],
                           [-1/(2*E)+E**7/2, 1/(4*E)+(3*E**7)/4]],
                          [[5/(8*E**2)+(3*E**6)/8, -3/(8*E**2)+(3*E**6)/8],
                           [-5/(8*E**2)+(5*E**6)/8, 3/(8*E**2)+(5*E**6)/8]],
                          [[-3/(2*E)+(5*E)/2, -5/(2*E)+(5*E)/2],
                           [3/(2*E)-(3*E)/2, 5/(2*E)-(3*E)/2]]
                         ])
        assert_allclose(expm(a), a_res)

    def test_readonly(self):
        n = 7
        a = np.ones((n, n))
        a.flags.writeable = False
        expm(a)

    @pytest.mark.fail_slow(5)
    def test_gh18086(self):
        A = np.zeros((400, 400), dtype=float)
        rng = np.random.default_rng(100)
        i = rng.integers(0, 399, 500)
        j = rng.integers(0, 399, 500)
        A[i, j] = rng.random(500)
        # Check that result is accurate
        first_res = expm(A)
        np.testing.assert_array_almost_equal(logm(first_res), A)
        # Check that result is consistent
        for i in range(5):
            next_res = expm(A)
            np.testing.assert_array_almost_equal(first_res, next_res)

    @pytest.mark.parametrize('dt', [np.float32, np.float64,
                                    np.complex64, np.complex128])
    def test_gh25924(self, dt):
        # The scaling exponent of a slice that needed scaling and squaring
        # leaked into the following slices that did not, squaring their
        # unscaled results and returning expm(2**s * A) instead of expm(A).
        rng = np.random.default_rng(1234)
        n, batch = 6, 4
        A = rng.standard_normal((batch, n, n))
        if np.issubdtype(dt, np.complexfloating):
            A = A + 1j*rng.standard_normal((batch, n, n))
        A = A.astype(dt)
        # First slice needs scaling and squaring, the remaining ones do not.
        A[0] *= 8
        A[1:] /= np.abs(A[1:]).sum(axis=1).max(axis=-1)[:, None, None]

        one_at_a_time = np.stack([expm(x) for x in A])
        assert_allclose(expm(A), one_at_a_time,
                        rtol=10*np.finfo(dt).eps, atol=0)

    def test_real_pade13_accuracy(self):
        # The real flavors added the old A**6 into U for the order-13 Pade
        # approximant, a 2.5e-11 relative error here against 1.2e-13 for the
        # complex path.
        S = np.random.default_rng(0).standard_normal((4, 4))
        A = (S - S.T) * 1e3     # expm(A) is orthogonal
        E = expm(A)
        Ec = expm(A.astype(np.complex128)).real
        assert np.linalg.norm(E - Ec) / np.linalg.norm(Ec) < 1e-12
        assert np.abs(E.T @ E - np.eye(4)).max() < 1e-12

    @pytest.mark.parametrize('dt', [np.float32, np.complex64])
    @pytest.mark.parametrize('A', [[[0, 1e5], [-1e5, 0]],
                                   [[-1e5, 1e4], [-1e4, -1e5]]])
    def test_overflowing_powers(self, dt, A):
        # A**8 overflows in single precision; the scaling exponent was cast
        # from inf and the result was all NaN.
        A = np.array(A, dtype=dt)
        E = expm(A)
        assert np.isfinite(E).all()
        assert_allclose(E, expm(A.astype(np.promote_types(dt, np.float64))), atol=1e-2)

    @pytest.mark.parametrize('dt', [np.float32, np.float64,
                                    np.complex64, np.complex128])
    def test_triangular_close_diagonal(self, dt):
        # The triangular squaring recomputed the off-diagonal entry as
        # (exp(b) - exp(a)) / (b - a), which cancels for close a and b.
        cplx = np.issubdtype(dt, np.complexfloating)
        single = np.finfo(dt).bits == 32
        a0 = 20.0 + 1.0j if cplx else 20.0
        rtol = 1e-6 if single else 1e-13
        directions = (1.0, -1.0, 0.6 + 0.8j, -0.6 + 0.8j) if cplx else (1.0, -1.0)
        for direction in directions:
            for delta in ((1e-4, 1e-5) if single else (1e-10, 1e-13, 1e-15)):
                A = np.array([[a0, 1e3], [0.0, a0 + 20*delta*direction]], dtype=dt)
                a, b = A.diagonal().astype(np.promote_types(dt, np.float64))
                expected = 1e3 * np.exp(a) * np.expm1(b - a) / (b - a)
                assert_allclose(expm(A)[0, 1], expected, rtol=rtol)
                assert_allclose(expm(A.T)[1, 0], expected, rtol=rtol)


class TestExpmFrechet:

    def test_expm_frechet(self):
        # a test of the basic functionality
        M = np.array([
            [1, 2, 3, 4],
            [5, 6, 7, 8],
            [0, 0, 1, 2],
            [0, 0, 5, 6],
            ], dtype=float)
        A = np.array([
            [1, 2],
            [5, 6],
            ], dtype=float)
        E = np.array([
            [3, 4],
            [7, 8],
            ], dtype=float)
        expected_expm = scipy.linalg.expm(A)
        expected_frechet = scipy.linalg.expm(M)[:2, 2:]
        for kwargs in ({}, {'method':'SPS'}, {'method':'blockEnlarge'}):
            observed_expm, observed_frechet = expm_frechet(A, E, **kwargs)
            assert_allclose(expected_expm, observed_expm)
            assert_allclose(expected_frechet, observed_frechet)

    def test_small_norm_expm_frechet(self):
        # methodically test matrices with a range of norms, for better coverage
        M_original = np.array([
            [1, 2, 3, 4],
            [5, 6, 7, 8],
            [0, 0, 1, 2],
            [0, 0, 5, 6],
            ], dtype=float)
        A_original = np.array([
            [1, 2],
            [5, 6],
            ], dtype=float)
        E_original = np.array([
            [3, 4],
            [7, 8],
            ], dtype=float)
        A_original_norm_1 = scipy.linalg.norm(A_original, 1)
        selected_m_list = [1, 3, 5, 7, 9, 11, 13, 15]
        m_neighbor_pairs = zip(selected_m_list[:-1], selected_m_list[1:])
        for ma, mb in m_neighbor_pairs:
            ell_a = scipy.linalg._expm_frechet.ell_table_61[ma]
            ell_b = scipy.linalg._expm_frechet.ell_table_61[mb]
            target_norm_1 = 0.5 * (ell_a + ell_b)
            scale = target_norm_1 / A_original_norm_1
            M = scale * M_original
            A = scale * A_original
            E = scale * E_original
            expected_expm = scipy.linalg.expm(A)
            expected_frechet = scipy.linalg.expm(M)[:2, 2:]
            observed_expm, observed_frechet = expm_frechet(A, E)
            assert_allclose(expected_expm, observed_expm)
            assert_allclose(expected_frechet, observed_frechet)

    def test_fuzz(self):
        rng = np.random.default_rng(1726500908359153)
        # try a bunch of crazy inputs
        rfuncs = (
                rng.uniform,
                rng.normal,
                rng.standard_cauchy,
                rng.exponential)
        ntests = 100
        for i in range(ntests):
            rfunc = rfuncs[rng.choice(4)]
            target_norm_1 = rng.exponential()
            n = rng.integers(2, 16)
            A_original = rfunc(size=(n,n))
            E_original = rfunc(size=(n,n))
            A_original_norm_1 = scipy.linalg.norm(A_original, 1)
            scale = target_norm_1 / A_original_norm_1
            A = scale * A_original
            E = scale * E_original
            M = np.vstack([
                np.hstack([A, E]),
                np.hstack([np.zeros_like(A), A])])
            expected_expm = scipy.linalg.expm(A)
            expected_frechet = scipy.linalg.expm(M)[:n, n:]
            observed_expm, observed_frechet = expm_frechet(A, E)
            assert_allclose(expected_expm, observed_expm, atol=5e-8)
            assert_allclose(expected_frechet, observed_frechet, atol=1e-7)

    def test_problematic_matrix(self):
        # this test case uncovered a bug which has since been fixed
        A = np.array([
                [1.50591997, 1.93537998],
                [0.41203263, 0.23443516],
                ], dtype=float)
        E = np.array([
                [1.87864034, 2.07055038],
                [1.34102727, 0.67341123],
                ], dtype=float)
        scipy.linalg.norm(A, 1)
        sps_expm, sps_frechet = expm_frechet(
                A, E, method='SPS')
        blockEnlarge_expm, blockEnlarge_frechet = expm_frechet(
                A, E, method='blockEnlarge')
        assert_allclose(sps_expm, blockEnlarge_expm)
        assert_allclose(sps_frechet, blockEnlarge_frechet)

    @pytest.mark.slow
    @pytest.mark.skip(reason='this test is deliberately slow')
    def test_medium_matrix(self):
        # profile this to see the speed difference
        n = 1000
        rng = np.random.default_rng(1234)
        A = rng.exponential(size=(n, n))
        E = rng.exponential(size=(n, n))
        sps_expm, sps_frechet = expm_frechet(
                A, E, method='SPS')
        blockEnlarge_expm, blockEnlarge_frechet = expm_frechet(
                A, E, method='blockEnlarge')
        assert_allclose(sps_expm, blockEnlarge_expm)
        assert_allclose(sps_frechet, blockEnlarge_frechet)


def _help_expm_cond_search(A, A_norm, X, X_norm, eps, p):
    p = np.reshape(p, A.shape)
    p_norm = norm(p)
    perturbation = eps * p * (A_norm / p_norm)
    X_prime = expm(A + perturbation)
    scaled_relative_error = norm(X_prime - X) / (X_norm * eps)
    return -scaled_relative_error


def _normalized_like(A, B):
    return A * (scipy.linalg.norm(B) / scipy.linalg.norm(A))


def _relative_error(f, A, perturbation):
    X = f(A)
    X_prime = f(A + perturbation)
    return norm(X_prime - X) / norm(X)


class TestExpmConditionNumber:
    def test_expm_cond_smoke(self):
        rng = np.random.default_rng(1234)
        for n in range(1, 4):
            A = rng.standard_normal((n, n))
            kappa = expm_cond(A)
            assert_array_less(0, kappa)

    def test_expm_bad_condition_number(self):
        A = np.array([
            [-1.128679820, 9.614183771e4, -4.524855739e9, 2.924969411e14],
            [0, -1.201010529, 9.634696872e4, -4.681048289e9],
            [0, 0, -1.132893222, 9.532491830e4],
            [0, 0, 0, -1.179475332],
            ])
        kappa = expm_cond(A)
        assert_array_less(1e36, kappa)

    def test_univariate(self):
        rng = np.random.default_rng(1234)
        for x in np.linspace(-5, 5, num=11):
            A = np.array([[x]])
            assert_allclose(expm_cond(A), abs(x))
        for x in np.logspace(-2, 2, num=11):
            A = np.array([[x]])
            assert_allclose(expm_cond(A), abs(x))
        for i in range(10):
            A = rng.standard_normal((1, 1))
            assert_allclose(expm_cond(A), np.absolute(A)[0, 0])

    @pytest.mark.slow
    def test_expm_cond_fuzz(self):
        rng = np.random.RandomState(12345)
        eps = 1e-5
        nsamples = 10
        for i in range(nsamples):
            n = rng.randint(2, 5)
            A = rng.randn(n, n)
            A_norm = scipy.linalg.norm(A)
            X = expm(A)
            X_norm = scipy.linalg.norm(X)
            kappa = expm_cond(A)

            # Look for the small perturbation that gives the greatest
            # relative error.
            f = functools.partial(_help_expm_cond_search,
                    A, A_norm, X, X_norm, eps)
            guess = np.ones(n*n)
            out = minimize(f, guess, method='L-BFGS-B')
            xopt = out.x
            yopt = f(xopt)
            p_best = eps * _normalized_like(np.reshape(xopt, A.shape), A)
            p_best_relerr = _relative_error(expm, A, p_best)
            assert_allclose(p_best_relerr, -yopt * eps)

            # Check that the identified perturbation indeed gives greater
            # relative error than random perturbations with similar norms.
            for j in range(5):
                p_rand = eps * _normalized_like(rng.randn(*A.shape), A)
                assert_allclose(norm(p_best), norm(p_rand))
                p_rand_relerr = _relative_error(expm, A, p_rand)
                assert_array_less(p_rand_relerr, p_best_relerr)

            # The greatest relative error should not be much greater than
            # eps times the condition number kappa.
            # In the limit as eps approaches zero it should never be greater.
            assert_array_less(p_best_relerr, (1 + 2*eps) * eps * kappa)


@make_xp_test_case(khatri_rao)
class TestKhatriRao:
    @pytest.mark.parametrize('dtype', ["float32", "float64", "complex64", "complex128"])
    def test_basic(self, xp, dtype):
        dtype = getattr(xp, dtype)
        a = khatri_rao(xp.asarray([[1, 2], [3, 4]], dtype=dtype),
                       xp.asarray([[5, 6], [7, 8]], dtype=dtype))

        xp_assert_equal(a, xp.asarray([[5, 12],
                                      [7, 16],
                                      [15, 24],
                                      [21, 32]], dtype=dtype))

        b = khatri_rao(xp.empty([2, 2]), xp.empty([2, 2]))
        assert b.shape == (4, 2)

    def test_number_of_columns_equality(self, xp):
        with pytest.raises(ValueError):
            a = xp.asarray([[1, 2, 3],
                            [4, 5, 6]])
            b = xp.asarray([[1, 2],
                            [3, 4]])
            khatri_rao(a, b)

    def test_to_assure_2d_array(self, xp):
        with pytest.raises(ValueError):
            # both arrays are 1-D
            a = xp.asarray([1, 2, 3])
            b = xp.asarray([4, 5, 6])
            khatri_rao(a, b)

        with pytest.raises(ValueError):
            # first array is 1-D
            a = xp.asarray([1, 2, 3])
            b = xp.asarray([
                [1, 2, 3],
                [4, 5, 6]
            ])
            khatri_rao(a, b)

        with pytest.raises(ValueError):
            # second array is 1-D
            a = xp.asarray([
                [1, 2, 3],
                [7, 8, 9]
            ])
            b = xp.asarray([4, 5, 6])
            khatri_rao(a, b)

    def test_equality_of_two_equations(self, xp):
        a = xp.asarray([[1, 2], [3, 4]])
        b = xp.asarray([[5, 6], [7, 8]])

        res1 = khatri_rao(a, b)
        res2 = xp.stack([xpx.kron(a[:, k], b[:, k])
                          for k in range(b.shape[1])]).T

        xp_assert_equal(res1, res2)

    def test_empty(self, xp):
        a = xp.empty((0, 2))
        b = xp.empty((3, 2))
        res = khatri_rao(a, b)
        xp_assert_close(res, xp.empty((0, 2)))

        a = xp.empty((3, 0))
        b = xp.empty((5, 0))
        res = khatri_rao(a, b)
        xp_assert_close(res, xp.empty((15, 0)))


@pytest.mark.parametrize("func", [expm, sqrtm])
@pytest.mark.parametrize("dtype, pad", [(np.complex128, np.float64),
                                        (np.complex64, np.float32)])
@pytest.mark.parametrize("shape", [(4, 4), (2, 4, 4)])
def test_field_view_strides(func, dtype, pad, shape):
    # A complex field of an aligned structured array has an element stride that is not a
    # multiple of the itemsize (24 and 12 bytes); it must give the result of a copy.
    rng = np.random.default_rng(1234)
    a = ((rng.standard_normal(shape) + 1j*rng.standard_normal(shape)) / 4).astype(dtype)
    rec = np.zeros(shape, dtype=np.dtype([("z", dtype), ("pad", pad)], align=True))
    rec["z"] = a
    view = rec["z"]
    assert view.strides[-1] % view.itemsize != 0
    xp_assert_equal(func(view), func(a))


_A = [[2., 0.2], [0.1, 3.]]
_B = [[1., 2.], [3., 4.]]


_ALTERNATIVE_BACKEND_CASES = {
    expm: ((_A,), {}),
    sqrtm: ((_A,), {}),
    fractional_matrix_power: ((_A,), dict(t=0.5)),
    logm: ((_A,), {}),
    cosm: ((_A,), {}),
    sinm: ((_A,), {}),
    tanm: ((_A,), {}),
    coshm: ((_A,), {}),
    sinhm: ((_A,), {}),
    tanhm: ((_A,), {}),
    signm: (([[2., 0.2], [0.1, -3.]],), {}),
    khatri_rao: ((_A, _B), {}),
    expm_frechet: ((_A, _B), {}),
    expm_cond: ((_A,), {}),
}


class TestAlternativeBackends:
    @pytest.mark.parametrize("func", [
        make_xp_pytest_param(func) for func in _ALTERNATIVE_BACKEND_CASES
    ])
    @pytest.mark.parametrize("batch_shape", [(), (2,), (0,)])
    def test_cases(self, func, batch_shape, xp):
        args, kwargs = _ALTERNATIVE_BACKEND_CASES[func]
        args = [np.asarray(a) for a in args]
        a = args[0]
        args[0] = np.broadcast_to(a, batch_shape + a.shape).copy()

        ref = func(*args, **kwargs)
        args_xp = tuple_aware_to_xp(tuple(args), xp)
        res = func(*args_xp, **kwargs)

        ref = tuple_aware_to_xp(ref, xp)
        tuple_aware_xp_assert_close(
            res, ref, rtol=1e-15, check_0d=not is_numpy(xp)
        )

    @pytest.mark.parametrize("func", [
        make_xp_pytest_param(expm),
        make_xp_pytest_param(sqrtm),
    ])
    @pytest.mark.parametrize("shape", [(), (1,), (2, 1, 1), (0, 0)])
    def test_expm_sqrtm_shapes(self, xp, func, shape):
        a = np.full(shape, 2.)

        ref = func(a)
        a = xp.asarray(a)
        res = func(a)

        xp_assert_close(res, xp.asarray(ref), rtol=1e-15)

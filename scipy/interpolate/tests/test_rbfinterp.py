import pickle
import warnings
import pytest
import numpy as np
from numpy.linalg import LinAlgError
from scipy.linalg import LinAlgWarning
from scipy.__config__ import CONFIG

from scipy import LowLevelCallable
from scipy._lib._array_api import xp_assert_close, make_xp_test_case
from scipy.interpolate._rbfinterp_np import (
    _get_kernel_capsule, _build_system, _monomial_powers, _scaled_norm,
    _scaled_rcond
)
from scipy.linalg.lapack import get_lapack_funcs
from scipy.interpolate.tests import _rbfinterp_kernel_pythran
from scipy.stats.qmc import Halton
from scipy.spatial import cKDTree
from scipy.interpolate._rbfinterp import (
    _AVAILABLE, _SCALE_INVARIANT, _NAME_TO_MIN_DEGREE, RBFInterpolator,
    _get_backend
    )
from scipy.interpolate import _rbfinterp_pythran
from scipy._lib._testutils import _run_concurrent_barrier, IS_WASM

skip_xp_backends = pytest.mark.skip_xp_backends


def _vandermonde(x, degree, xp=np):
    # Returns a matrix of monomials that span polynomials with the specified
    # degree evaluated at x.
    backend = _get_backend(xp)
    powers = backend._monomial_powers(x.shape[1], degree, xp)
    return backend.polynomial_matrix(x, powers, xp)


def _1d_test_function(x, xp):
    # Test function used in Wahba's "Spline Models for Observational Data".
    # domain ~= (0, 3), range ~= (-1.0, 0.2)
    x = x[:, 0]
    y = 4.26*(xp.exp(-x) - 4*xp.exp(-2*x) + 3*xp.exp(-3*x))
    return y


def _2d_test_function(x, xp):
    # Franke's test function.
    # domain ~= (0, 1) X (0, 1), range ~= (0.0, 1.2)
    x1, x2 = x[:, 0], x[:, 1]
    term1 = 0.75 * xp.exp(-(9*x1-2)**2/4 - (9*x2-2)**2/4)
    term2 = 0.75 * xp.exp(-(9*x1+1)**2/49 - (9*x2+1)/10)
    term3 = 0.5 * xp.exp(-(9*x1-7)**2/4 - (9*x2-3)**2/4)
    term4 = -0.2 * xp.exp(-(9*x1-4)**2 - (9*x2-7)**2)
    y = term1 + term2 + term3 + term4
    return y


def _is_conditionally_positive_definite(kernel, m):
    # Tests whether the kernel is conditionally positive definite of order m.
    # See chapter 7 of Fasshauer's "Meshfree Approximation Methods with
    # MATLAB".
    nx = 10
    ntests = 100
    for ndim in [1, 2, 3, 4, 5]:
        # Generate sample points with a Halton sequence to avoid samples that
        # are too close to each other, which can make the matrix singular.
        seq = Halton(ndim, scramble=False, rng=np.random.default_rng())
        for _ in range(ntests):
            x = 2*seq.random(nx) - 1
            capsule = _get_kernel_capsule(kernel)
            A = _rbfinterp_pythran._kernel_matrix(x, capsule)
            P = _vandermonde(x, m - 1)
            Q, R = np.linalg.qr(P, mode='complete')
            # Q2 forms a basis spanning the space where P.T.dot(x) = 0. Project
            # A onto this space, and then see if it is positive definite using
            # the Cholesky decomposition. If not, then the kernel is not c.p.d.
            # of order m.
            Q2 = Q[:, P.shape[1]:]
            B = Q2.T.dot(A).dot(Q2)
            try:
                np.linalg.cholesky(B)
            except np.linalg.LinAlgError:
                return False

    return True


# Sorting the parametrize arguments is necessary to avoid a parallelization
# issue described here: https://github.com/pytest-dev/pytest-xdist/issues/432.
@pytest.mark.parametrize('kernel', sorted(_AVAILABLE))
def test_conditionally_positive_definite(kernel):
    # Test if each kernel in _AVAILABLE is conditionally positive definite of
    # order m, where m comes from _NAME_TO_MIN_DEGREE. This is a necessary
    # condition for the smoothed RBF interpolant to be well-posed in general.
    m = _NAME_TO_MIN_DEGREE.get(kernel, -1) + 1
    assert _is_conditionally_positive_definite(kernel, m)


@pytest.mark.parametrize('kernel, epsilon, degree', [
    ('thin_plate_spline', 1.0, 1),
    ('cubic', 1.0, 1),
    ('quintic', 1.0, 2),
    ('linear', 1.0, 0),
    ('gaussian', 3.0, 0),
    ('multiquadric', 1.0, 0),
    ('multiquadric', 1e6, 0),
])
def test_scaled_rcond_matches_sycon(kernel, epsilon, degree):
    # gh-14150: `_scaled_rcond` stands in for ?sycon on D @ lhs @ D, which is
    # never factored. With D = I it must give ?sycon's estimate on the same
    # factorization, and otherwise one close to ?sycon's on D @ lhs @ D.
    sytrf, sycon = get_lapack_funcs(
        ('sytrf', 'sycon'), dtype=np.float64, ilp64="preferred"
    )
    rng = np.random.default_rng(1234)
    y = rng.uniform(size=(40, 2))
    d = rng.standard_normal((40, 1))
    powers = _monomial_powers(2, degree, np)
    lhs = _build_system(y, d, np.zeros(40), kernel, epsilon, powers, np)[0]
    nobs = y.shape[0]

    lu, ipiv, info = sytrf(lhs)
    assert info == 0
    anorm = np.linalg.norm(lhs, 1)
    np.testing.assert_allclose(
        _scaled_rcond(lu, ipiv, anorm, nobs, 1.0), sycon(lu, ipiv, anorm)[0],
        rtol=1e-12
    )

    anorm_scaled, kmax = _scaled_norm(lhs, nobs)
    scaled = lhs.copy()
    scaled[:nobs, nobs:] *= kmax
    scaled[nobs:, :nobs] *= kmax
    np.testing.assert_allclose(anorm_scaled, np.linalg.norm(scaled, 1), rtol=1e-14)
    lu_scaled, ipiv_scaled, info = sytrf(scaled)
    assert info == 0
    expected = sycon(lu_scaled, ipiv_scaled, anorm_scaled)[0]
    # both are estimates of the same number from different factorizations
    rcond = _scaled_rcond(lu, ipiv, anorm_scaled, nobs, kmax)
    np.testing.assert_allclose(rcond, expected, rtol=0.5)


class _TestRBFInterpolator:
    @pytest.mark.parametrize('kernel', sorted(_SCALE_INVARIANT))
    def test_scale_invariance_1d(self, kernel, xp):
        # Verify that the functions in _SCALE_INVARIANT are insensitive to the
        # shape parameter (when smoothing == 0) in 1d.
        seq = Halton(1, scramble=False, rng=np.random.default_rng())
        x = 3*seq.random(50)
        x = xp.asarray(x)

        y = _1d_test_function(x, xp)
        xitp = 3*seq.random(50)
        xitp = xp.asarray(xitp)

        yitp1 = self.build(x, y, epsilon=1.0, kernel=kernel)(xitp)
        yitp2 = self.build(x, y, epsilon=2.0, kernel=kernel)(xitp)
        xp_assert_close(yitp1, yitp2, atol=1e-8)

    @pytest.mark.parametrize('kernel', sorted(_SCALE_INVARIANT))
    def test_scale_invariance_2d(self, kernel, xp):
        # Verify that the functions in _SCALE_INVARIANT are insensitive to the
        # shape parameter (when smoothing == 0) in 2d.
        seq = Halton(2, scramble=False, rng=np.random.default_rng())
        x = seq.random(100)
        x = xp.asarray(x)

        y = _2d_test_function(x, xp)
        xitp = seq.random(100)
        xitp = xp.asarray(xitp)

        yitp1 = self.build(x, y, epsilon=1.0, kernel=kernel)(xitp)
        yitp2 = self.build(x, y, epsilon=2.0, kernel=kernel)(xitp)
        xp_assert_close(yitp1, yitp2, atol=1e-8)

    @pytest.mark.parametrize('kernel', sorted(_AVAILABLE))
    def test_extreme_domains(self, kernel, xp):
        # Make sure the interpolant remains numerically stable for very
        # large/small domains.
        seq = Halton(2, scramble=False, rng=np.random.default_rng())
        scale = 1e50
        shift = 1e55

        x = seq.random(100)
        x = xp.asarray(x)

        y = _2d_test_function(x, xp)
        xitp = seq.random(100)
        xitp = xp.asarray(xitp)

        if kernel in _SCALE_INVARIANT:
            yitp1 = self.build(x, y, kernel=kernel)(xitp)
            yitp2 = self.build(
                x*scale + shift, y,
                kernel=kernel
                )(xitp*scale + shift)
        else:
            yitp1 = self.build(x, y, epsilon=5.0, kernel=kernel)(xitp)
            yitp2 = self.build(
                x*scale + shift, y,
                epsilon=5.0/scale,
                kernel=kernel
                )(xitp*scale + shift)

        xp_assert_close(yitp1, yitp2, atol=1e-8)

    def test_polynomial_reproduction(self, xp):
        # If the observed data comes from a polynomial, then the interpolant
        # should be able to reproduce the polynomial exactly, provided that
        # `degree` is sufficiently high.
        rng = np.random.default_rng(0)
        seq = Halton(2, scramble=False, rng=rng)
        degree = 3

        x = seq.random(50)
        xitp = seq.random(50)
        x = xp.asarray(x)
        xitp = xp.asarray(xitp)

        P = _vandermonde(x, degree, xp)
        Pitp = _vandermonde(xitp, degree, xp)

        poly_coeffs = rng.normal(0.0, 1.0, P.shape[1])
        poly_coeffs = xp.asarray(poly_coeffs)

        y = P @ poly_coeffs  #y = P.dot(poly_coeffs)
        yitp1 = Pitp @ poly_coeffs  #yitp1 = Pitp.dot(poly_coeffs)
        yitp2 = self.build(x, y, degree=degree)(xitp)

        xp_assert_close(yitp1, yitp2, atol=1e-8)

    @pytest.mark.slow
    def test_chunking(self, monkeypatch, xp):
        # If the observed data comes from a polynomial, then the interpolant
        # should be able to reproduce the polynomial exactly, provided that
        # `degree` is sufficiently high.
        rng = np.random.default_rng(0)
        seq = Halton(2, scramble=False, rng=rng)
        degree = 3

        largeN = 1000 + 33
        # this is large to check that chunking of the RBFInterpolator is tested
        x = seq.random(50)
        xitp = seq.random(largeN)

        x = xp.asarray(x)
        xitp = xp.asarray(xitp)

        P = _vandermonde(x, degree, xp)
        Pitp = _vandermonde(xitp, degree, xp)

        poly_coeffs = rng.normal(0.0, 1.0, P.shape[1])
        poly_coeffs = xp.asarray(poly_coeffs)

        y = P @ poly_coeffs   # y = P.dot(poly_coeffs)
        yitp1 = Pitp @ poly_coeffs   # yitp1 = Pitp.dot(poly_coeffs)
        interp = self.build(x, y, degree=degree)
        ce_real = interp._chunk_evaluator

        def _chunk_evaluator(*args, **kwargs):
            kwargs.update(memory_budget=100)
            return ce_real(*args, **kwargs)

        monkeypatch.setattr(interp, '_chunk_evaluator', _chunk_evaluator)
        yitp2 = interp(xitp)
        xp_assert_close(yitp1, yitp2, atol=1e-8)

    def test_vector_data(self, xp):
        # Make sure interpolating a vector field is the same as interpolating
        # each component separately.
        seq = Halton(2, scramble=False, rng=np.random.default_rng())

        x = seq.random(100)
        xitp = seq.random(100)

        x = xp.asarray(x)
        xitp = xp.asarray(xitp)

        y = xp.stack([_2d_test_function(x, xp),
                      _2d_test_function(xp.flip(x, axis=1), xp)]).T

        yitp1 = self.build(x, y)(xitp)
        yitp2 = self.build(x, y[:, 0])(xitp)
        yitp3 = self.build(x, y[:, 1])(xitp)

        xp_assert_close(yitp1[:, 0], yitp2)
        xp_assert_close(yitp1[:, 1], yitp3)

    def test_complex_data(self, xp):
        # Interpolating complex input should be the same as interpolating the
        # real and complex components.
        seq = Halton(2, scramble=False, rng=np.random.default_rng())

        x = seq.random(100)
        xitp = seq.random(100)

        y = _2d_test_function(x, np) + 1j*_2d_test_function(x[:, ::-1], np)

        x, xitp, y = map(xp.asarray, (x, xitp, y))

        yitp1 = self.build(x, y)(xitp)
        yitp2 = self.build(x, y.real)(xitp)
        yitp3 = self.build(x, y.imag)(xitp)

        xp_assert_close(yitp1.real, yitp2)
        xp_assert_close(yitp1.imag, yitp3)

    @pytest.mark.parametrize('kernel', sorted(_AVAILABLE))
    def test_interpolation_misfit_1d(self, kernel, xp):
        # Make sure that each kernel, with its default `degree` and an
        # appropriate `epsilon`, does a good job at interpolation in 1d.
        seq = Halton(1, scramble=False, rng=np.random.default_rng())

        x = 3*seq.random(50)
        xitp = 3*seq.random(50)

        x = xp.asarray(x)
        xitp = xp.asarray(xitp)

        y = _1d_test_function(x, xp)
        ytrue = _1d_test_function(xitp, xp)

        # Matern 1_2 is C0 so "rough" kernel need more smoothing
        epsilon = 5.0 if not kernel == 'matern1_2' else 3.0

        yitp = self.build(x, y, epsilon=epsilon, kernel=kernel)(xitp)

        mse = xp.mean((yitp - ytrue)**2)
        assert mse < 1.0e-4

    @pytest.mark.parametrize('kernel', sorted(_AVAILABLE))
    def test_interpolation_misfit_2d(self, kernel, xp):
        # Make sure that each kernel, with its default `degree` and an
        # appropriate `epsilon`, does a good job at interpolation in 2d.
        seq = Halton(2, scramble=False, rng=np.random.default_rng())

        x = seq.random(100)
        xitp = seq.random(100)
        x = xp.asarray(x)
        xitp = xp.asarray(xitp)

        y = _2d_test_function(x, xp)
        ytrue = _2d_test_function(xitp, xp)

        # Matern 1_2 is C0 so "rough" kernel need more smoothing
        epsilon = 5.0 if not kernel == 'matern1_2' else 3.0

        yitp = self.build(x, y, epsilon=epsilon, kernel=kernel)(xitp)

        mse = xp.mean((yitp - ytrue)**2)
        assert mse < 2.0e-4

    @pytest.mark.parametrize('kernel', sorted(_AVAILABLE))
    def test_smoothing_misfit(self, kernel, xp):
        # Make sure we can find a smoothing parameter for each kernel that
        # removes a sufficient amount of noise.
        rng = np.random.default_rng(0)
        seq = Halton(1, scramble=False, rng=rng)

        noise = 0.2
        rmse_tol = 0.1
        smoothing_range = 10**xp.linspace(-4, 1, 20)

        x = 3*seq.random(100)
        y = _1d_test_function(x, np) + rng.normal(0.0, noise, (100,))

        x = xp.asarray(x)
        y = xp.asarray(y)
        ytrue = _1d_test_function(x, xp)
        rmse_within_tol = False
        for smoothing in smoothing_range:
            ysmooth = self.build(
                x, y,
                epsilon=1.0,
                smoothing=smoothing,
                kernel=kernel)(x)
            rmse = xp.sqrt(xp.mean((ysmooth - ytrue)**2))
            if rmse < rmse_tol:
                rmse_within_tol = True
                break

        assert rmse_within_tol

    def test_array_smoothing(self, xp):
        # Test using an array for `smoothing` to give less weight to a known
        # outlier.
        rng = np.random.default_rng(0)
        seq = Halton(1, scramble=False, rng=rng)
        degree = 2

        x = seq.random(50)
        P = _vandermonde(x, degree)
        poly_coeffs = rng.normal(0.0, 1.0, P.shape[1])
        y = P @ poly_coeffs  # y = P.dot(poly_coeffs)

        y_with_outlier = y.copy()
        y_with_outlier[10] += 1.0
        smoothing = np.zeros((50,))
        smoothing[10] = 1000.0

        x, P, poly_coeffs, y = map(xp.asarray, (x, P, poly_coeffs, y))
        y_with_outlier, smoothing = map(xp.asarray, (y_with_outlier, smoothing))

        yitp = self.build(x, y_with_outlier, smoothing=smoothing)(x)
        # Should be able to reproduce the uncorrupted data almost exactly.
        xp_assert_close(yitp, y, atol=1e-4)

    def test_inconsistent_x_dimensions_error(self):
        # ValueError should be raised if the observation points and evaluation
        # points have a different number of dimensions.
        y = Halton(2, scramble=False, rng=np.random.default_rng()).random(10)
        d = _2d_test_function(y, np)
        x = Halton(1, scramble=False, rng=np.random.default_rng()).random(10)
        match = 'Expected the second axis of `x`'
        with pytest.raises(ValueError, match=match):
            self.build(y, d)(x)

    def test_inconsistent_d_length_error(self):
        y = np.linspace(0, 1, 5)[:, None]
        d = np.zeros(1)
        match = 'Expected the first axis of `d`'
        with pytest.raises(ValueError, match=match):
            self.build(y, d)

    def test_y_not_2d_error(self):
        y = np.linspace(0, 1, 5)
        d = np.zeros(5)
        match = '`y` must be a 2-dimensional array.'
        with pytest.raises(ValueError, match=match):
            self.build(y, d)

    def test_inconsistent_smoothing_length_error(self):
        y = np.linspace(0, 1, 5)[:, None]
        d = np.zeros(5)
        smoothing = np.ones(1)
        match = 'Expected `smoothing` to be'
        with pytest.raises(ValueError, match=match):
            self.build(y, d, smoothing=smoothing)

    def test_invalid_kernel_name_error(self):
        y = np.linspace(0, 1, 5)[:, None]
        d = np.zeros(5)
        match = '`kernel` must be one of'
        with pytest.raises(ValueError, match=match):
            self.build(y, d, kernel='test')

    def test_epsilon_not_specified_error(self):
        y = np.linspace(0, 1, 5)[:, None]
        d = np.zeros(5)
        for kernel in _AVAILABLE:
            if kernel in _SCALE_INVARIANT:
                continue

            match = '`epsilon` must be specified'
            with pytest.raises(ValueError, match=match):
                self.build(y, d, kernel=kernel)

    def test_x_not_2d_error(self):
        y = np.linspace(0, 1, 5)[:, None]
        x = np.linspace(0, 1, 5)
        d = np.zeros(5)
        match = '`x` must be a 2-dimensional array.'
        with pytest.raises(ValueError, match=match):
            self.build(y, d)(x)

    def test_not_enough_observations_error(self):
        y = np.linspace(0, 1, 1)[:, None]
        d = np.zeros(1)
        match = 'At least 2 data points are required'
        with pytest.raises(ValueError, match=match):
            self.build(y, d, kernel='thin_plate_spline')

    def test_degree_warning(self):
        y = np.linspace(0, 1, 5)[:, None]
        d = np.zeros(5)
        for kernel, deg in _NAME_TO_MIN_DEGREE.items():
            # Only test for kernels that its minimum degree is not 0.
            if deg >= 1:
                match = f'`degree` should not be below {deg}'
                with pytest.warns(Warning, match=match):
                    self.build(y, d, epsilon=1.0, kernel=kernel, degree=deg-1)

    def test_minus_one_degree(self):
        # Make sure a degree of -1 is accepted without any warning.
        y = np.linspace(0, 1, 5)[:, None]
        d = np.zeros(5)
        for kernel, _ in _NAME_TO_MIN_DEGREE.items():
            self.build(y, d, epsilon=1.0, kernel=kernel, degree=-1)

    @skip_xp_backends("jax.numpy", reason="solve raises no error for a singular matrix")
    @skip_xp_backends("cupy", reason="solve raises no error for a singular matrix")
    def test_rank_error(self, xp):
        # An error should be raised when `kernel` is "thin_plate_spline" and
        # observations are 2-D and collinear.
        y = xp.asarray([[2.0, 0.0], [1.0, 0.0], [0.0, 0.0]])
        d = xp.asarray([0.0, 0.0, 0.0])
        match = 'does not have full column rank'
        with pytest.raises(LinAlgError, match=match):
            self.build(y, d, kernel='thin_plate_spline')(y)

    def test_single_point(self, xp):
        # Make sure interpolation still works with only one point (in 1, 2, and
        # 3 dimensions).
        for dim in [1, 2, 3]:
            y = xp.zeros((1, dim))
            d = xp.ones((1,), dtype=xp.float64)
            f = self.build(y, d, kernel='linear')(y)
            xp_assert_close(f, d)

    def test_pickleable(self, xp):
        # Make sure we can pickle and unpickle the interpolant without any
        # changes in the behavior.
        seq = Halton(1, scramble=False, rng=np.random.default_rng(2305982309))

        x = 3*seq.random(50)
        xitp = 3*seq.random(50)
        x, xitp = xp.asarray(x), xp.asarray(xitp)

        y = _1d_test_function(x, xp)

        interp = self.build(x, y)

        yitp1 = interp(xitp)
        interp.extra = "metadata"
        restored = pickle.loads(pickle.dumps(interp))
        assert restored.extra == interp.extra
        yitp2 = restored(xitp)

        xp_assert_close(yitp1, yitp2, atol=1e-16)

    @pytest.mark.skipif(
        CONFIG['Compilers']['pythran'] == {},
        reason = "LLC kernels are not supported in the no-pythran build"
    )
    def test_custom_kernel(self):  # LowLevelCallable is NumPy only
        llc = LowLevelCallable(_rbfinterp_kernel_pythran.my_kernel,
                               signature="double (double)")

        seq = Halton(1, scramble=False, rng=np.random.default_rng(2305982309))

        x = 3*seq.random(50)
        xitp = 3*seq.random(50)
        x, xitp = np.asarray(x), np.asarray(xitp)
        y = _1d_test_function(x, np)

        with pytest.raises(ValueError, match="`degree` must be specified"):
            self.build(x, y, kernel=llc, epsilon=1.0)

        with pytest.raises(ValueError, match="`epsilon` must be specified"):
            self.build(x, y, kernel=llc, degree=0)

        interp_llc = self.build(x, y, kernel=llc, degree=0, epsilon=1.0)
        interp = self.build(x, y, kernel='linear', degree=0, epsilon=1.0)

        yitp_llc = interp_llc(xitp)
        yipt = interp(xitp)

        xp_assert_close(yitp_llc, yipt, atol=1e-14)

    @pytest.mark.skipif(
        CONFIG['Compilers']['pythran'] == {},
        reason = "LLC kernels are not supported in the no-pythran build"
    )
    @skip_xp_backends('numpy', reason="error should only raise on non-numpy backends")
    def test_custom_kernel_raises_error_with_alt_backends(self, xp):
        # patch_lazy_xp_functions returns a JIT-wrapped verion of RBFInterpolator which
        # tries to serialise the arguments via pickle which raises a different error
        # so a locally imported version for this test
        from scipy.interpolate._rbfinterp import RBFInterpolator as _RBFInterpolator
        llc = LowLevelCallable(_rbfinterp_kernel_pythran.my_kernel,
                           signature="double (double)")

        seq = Halton(1, scramble=False, rng=np.random.default_rng(2305982309))

        x = 3*seq.random(50)
        xitp = 3*seq.random(50)
        x, xitp = xp.asarray(x), xp.asarray(xitp)
        y = _1d_test_function(x, xp)

        with pytest.raises(ValueError, match="LowLevelCallable kernels are only"):
            _RBFInterpolator(x, y, kernel=llc, degree=0, epsilon=1.0)

    def test_degree_validation(self):
        seq = Halton(1, scramble=False, rng=np.random.default_rng(2305982309))
        x = np.asarray(3*seq.random(50))
        y = _1d_test_function(x, np)

        with pytest.raises(ValueError, match="`degree` must be at least -1."):
            self.build(x, y, kernel='linear', degree=-2, epsilon=1.0)

    @pytest.mark.skipif(
        CONFIG['Compilers']['pythran'] == {},
        reason = "LLC kernels are not supported in the no-pythran build"
    )
    def test_degree_validation_llc_degree(self):
        from scipy.interpolate._rbfinterp import RBFInterpolator as _RBFInterpolator
        llc = LowLevelCallable(_rbfinterp_kernel_pythran.my_kernel,
                           signature="double (double)")
        seq = Halton(1, scramble=False, rng=np.random.default_rng(2305982309))
        x = np.asarray(3*seq.random(50))
        y = _1d_test_function(x, np)

        with pytest.raises(ValueError, match="`degree` must be at least -1."):
            _RBFInterpolator(x, y, kernel=llc, degree=-2, epsilon=1.0)

    def test_invalid_kernel_type(self):
        seq = Halton(1, scramble=False, rng=np.random.default_rng(2305982309))
        x = np.asarray(3*seq.random(50))
        y = _1d_test_function(x, np)

        with pytest.raises(ValueError,
                           match="The kernel must be a string or a LowLevelCallable"):
            self.build(x, y, kernel=42, degree=0, epsilon=1.0)

    @pytest.mark.skipif(
        CONFIG['Compilers']['pythran'] == {},
        reason = "LLC kernels are not supported in the no-pythran build"
    )
    def test_llc_wrong_signature(self):
        import ctypes
        from scipy.interpolate._rbfinterp import RBFInterpolator as _RBFInterpolator
        wrong = ctypes.CFUNCTYPE(ctypes.c_double, ctypes.c_double, ctypes.c_double)(
            lambda x, y: x
        )
        llc = LowLevelCallable(wrong)
        seq = Halton(1, scramble=False, rng=np.random.default_rng(2305982309))
        x = np.asarray(3*seq.random(50))
        y = _1d_test_function(x, np)

        with pytest.raises(ValueError,
                           match='LowLevelCallable kernel must have signature'):
            _RBFInterpolator(x, y, kernel=llc, degree=0, epsilon=1.0)

    @pytest.mark.skipif(
        CONFIG['Compilers']['pythran'] == {},
        reason = "LLC kernels are not supported in the no-pythran build"
    )
    @skip_xp_backends('numpy', reason="error should only raise on non-numpy backends")
    def test_degree_validation_llc(self, xp):
        # patch_lazy_xp_functions returns a JIT-wrapped verion of RBFInterpolator which
        # tries to serialise the arguments via pickle which raises a different error
        # so a locally imported version for this test
        from scipy.interpolate._rbfinterp import RBFInterpolator as _RBFInterpolator
        llc = LowLevelCallable(_rbfinterp_kernel_pythran.my_kernel,
                           signature="double (double)")

        seq = Halton(1, scramble=False, rng=np.random.default_rng(2305982309))

        x = 3*seq.random(50)
        xitp = 3*seq.random(50)
        x, xitp = xp.asarray(x), xp.asarray(xitp)
        y = _1d_test_function(x, xp)

        with pytest.raises(ValueError, match="LowLevelCallable kernels are only"):
            _RBFInterpolator(x, y, kernel=llc, epsilon=1.0)

        with pytest.raises(ValueError, match="LowLevelCallable kernels are only"):
            _RBFInterpolator(x, y, kernel=llc, degree=-2, epsilon=1.0)


@make_xp_test_case(RBFInterpolator)
class TestRBFInterpolatorNeighborsNone(_TestRBFInterpolator):
    def build(self, *args, **kwargs):
        return RBFInterpolator(*args, **kwargs)

    def test_smoothing_limit_1d(self):
        # For large smoothing parameters, the interpolant should approach a
        # least squares fit of a polynomial with the specified degree.
        seq = Halton(1, scramble=False, rng=np.random.default_rng())

        degree = 3
        smoothing = 1e8

        x = 3*seq.random(50)
        xitp = 3*seq.random(50)
        y = _1d_test_function(x, np)

        yitp1 = self.build(
            x, y,
            degree=degree,
            smoothing=smoothing
            )(xitp)

        P = _vandermonde(x, degree)
        Pitp = _vandermonde(xitp, degree)
        yitp2 = Pitp.dot(np.linalg.lstsq(P, y, rcond=None)[0])

        xp_assert_close(yitp1, yitp2, atol=1e-8)

    def test_smoothing_limit_2d(self):
        # For large smoothing parameters, the interpolant should approach a
        # least squares fit of a polynomial with the specified degree.
        seq = Halton(2, scramble=False, rng=np.random.default_rng())

        degree = 3
        smoothing = 1e8

        x = seq.random(100)
        xitp = seq.random(100)

        y = _2d_test_function(x, np)

        yitp1 = self.build(
            x, y,
            degree=degree,
            smoothing=smoothing
            )(xitp)

        P = _vandermonde(x, degree)
        Pitp = _vandermonde(xitp, degree)
        yitp2 = Pitp.dot(np.linalg.lstsq(P, y, rcond=None)[0])

        xp_assert_close(yitp1, yitp2, atol=1e-8)

    def test_singular(self):
        # regression test for https://github.com/scipy/scipy/issues/23761
        # The input is singular in floating-point. LAPACK only reports this if
        # the factorization hits an exactly zero pivot, which depends on the
        # implementation (e.g. Accelerate on macOS 26 does not, see gh-25313).
        # Otherwise the condition number check catches it.
        points = np.array(
            [[2.0, 0.0],
             [0.0, 0.0],
             [0.0, 1.0735703551645039e-302],
             [0.5, 3.0]]
        )
        values = np.array([0.0, 0.0, 0.0, 1.0]).reshape(-1, 1)

        with warnings.catch_warnings():
            warnings.simplefilter("error", LinAlgWarning)
            with pytest.raises((LinAlgError, LinAlgWarning),
                               match="Singular matrix|ill-conditioned"):
                RBFInterpolator(points, values)

    def test_ill_conditioned(self):
        # gh-14150: warn when the system is too ill-conditioned for the
        # interpolant to be accurate
        x = np.random.RandomState(0).uniform(0.0, 3.0, (20, 1))
        y = np.exp(-x[:, 0])
        with pytest.warns(LinAlgWarning, match="ill-conditioned"):
            RBFInterpolator(x, y, kernel="gaussian", epsilon=0.1)

    def test_large_kernel_values_not_ill_conditioned(self):
        # gh-14150: the kernel values are much larger than the monomials here,
        # which makes the unscaled system look ill-conditioned, but it is fine
        x = np.random.RandomState(0).uniform(0.0, 3.0, (20, 1))
        y = np.exp(-x[:, 0])
        with warnings.catch_warnings():
            warnings.simplefilter("error", LinAlgWarning)
            interp = RBFInterpolator(x, y, kernel="multiquadric", epsilon=1e10)
        xp_assert_close(interp(x), y, atol=1e-12)


@skip_xp_backends(np_only=True, reason="neighbors not None uses KDTree")
@make_xp_test_case(RBFInterpolator)
class TestRBFInterpolatorNeighbors20(_TestRBFInterpolator):
    # RBFInterpolator using 20 nearest neighbors.
    def build(self, *args, **kwargs):
        return RBFInterpolator(*args, **kwargs, neighbors=20)

    def test_equivalent_to_rbf_interpolator(self):
        seq = Halton(2, scramble=False, rng=np.random.default_rng())

        x = seq.random(100)
        xitp = seq.random(100)

        y = _2d_test_function(x, np)

        yitp1 = self.build(x, y)(xitp)

        yitp2 = []
        tree = cKDTree(x)
        for xi in xitp:
            _, nbr = tree.query(xi, 20)
            yitp2.append(RBFInterpolator(x[nbr], y[nbr])(xi[None])[0])

        xp_assert_close(yitp1, yitp2, atol=1e-8)

    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    def test_concurrency(self):
        # Check that no segfaults appear with concurrent access to
        # RbfInterpolator
        seq = Halton(2, scramble=False, rng=np.random.default_rng(0))
        x = seq.random(100)
        xitp = seq.random(100)

        y = _2d_test_function(x, np)

        interp = self.build(x, y)

        def worker_fn(_, interp, xp):
            interp(xp)

        _run_concurrent_barrier(10, worker_fn, interp, xitp)


@skip_xp_backends(np_only=True, reason="neighbors not None uses KDTree")
class TestRBFInterpolatorNeighborsInf(TestRBFInterpolatorNeighborsNone):
    # RBFInterpolator using neighbors=np.inf. This should give exactly the same
    # results as neighbors=None, but it will be slower.
    def build(self, *args, **kwargs):
        return RBFInterpolator(*args, **kwargs, neighbors=np.inf)

    def test_equivalent_to_rbf_interpolator(self):
        seq = Halton(1, scramble=False, rng=np.random.default_rng())

        x = 3*seq.random(50)
        xitp = 3*seq.random(50)

        y = _1d_test_function(x, np)
        yitp1 = self.build(x, y)(xitp)
        yitp2 = RBFInterpolator(x, y)(xitp)

        xp_assert_close(yitp1, yitp2, atol=1e-8)

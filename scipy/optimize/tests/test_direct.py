"""
Unit test for DIRECT optimization algorithm.
"""
from numpy.testing import (assert_allclose,
                           assert_array_equal,
                           assert_array_less)
import pytest
import numpy as np
from scipy.optimize import direct, Bounds, OptimizeResult
from scipy._lib._testutils import _run_concurrent_barrier, IS_WASM


def _styblinski_tang(pos):
    x, y = pos
    return 0.5 * (x**4 - 16 * x**2 + 5 * x + y**4 - 16 * y**2 + 5 * y)


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("locally_biased", [True, False])
class TestBasic:
    """Accuracy and stopping tests."""

    def setup_method(self):
        self.bounds_sphere = 4*[(-2, 3)]
        self.optimum_sphere_pos = np.zeros((4, ))
        self.optimum_sphere = 0.0
        self.bounds_stylinski_tang = Bounds([-4., -4.], [4., 4.])
        self.maxiter = 1000

    # test functions
    def sphere(self, x):
        return np.square(x).sum()

    def inv(self, x):
        if np.sum(x) == 0:
            raise ZeroDivisionError()
        return 1/np.sum(x)

    def nan_fun(self, x):
        return np.nan

    def inf_fun(self, x):
        return np.inf

    def test_direct(self, locally_biased, dtype):
        class CountingObjective:
            def __init__(self):
                self.nfev = 0

            def __call__(self, x):
                assert x.dtype == dtype
                self.nfev += 1
                return np.square(x).sum()

        fun = CountingObjective()
        res = direct(
            fun, self.bounds_sphere,
            locally_biased=locally_biased, dtype=dtype,
        )

        # test accuracy
        assert res.x.dtype == dtype
        assert type(res.fun) is dtype
        assert_allclose(res.x, self.optimum_sphere_pos,
                        rtol=1e-3, atol=1e-3)
        assert_allclose(res.fun, self.optimum_sphere, atol=1e-5, rtol=1e-5)
        assert res.fun == float(np.square(res.x).sum())

        # test that result lies within bounds
        _bounds = np.asarray(self.bounds_sphere)
        assert_array_less(_bounds[:, 0], res.x)
        assert_array_less(res.x, _bounds[:, 1])

        assert res.nfev <= 1000 * len(self.bounds_sphere)
        # test that number of function evaluations is correct
        assert res.nfev == fun.nfev > 0

        # test that number of iterations is below supplied maximum
        assert res.nit <= self.maxiter

    def test_objective_at_returned_point(self, locally_biased, dtype):
        def objective(x):
            return (x[0] - 3.5)**2

        res = direct(objective, [(2., 5.)], f_min=0.,
                     locally_biased=locally_biased, dtype=dtype)

        assert res.success
        assert res.fun == objective(res.x)

    def test_direct_callback(self, locally_biased, dtype):
        # test that callback does not change the result
        res = direct(
            self.sphere, self.bounds_sphere,
            locally_biased=locally_biased, dtype=dtype,
        )

        def callback(x):
            x = 2*x
            dummy = np.square(x)
            print("DIRECT minimization algorithm callback test")
            return dummy

        res_callback = direct(
            self.sphere, self.bounds_sphere,
            locally_biased=locally_biased, callback=callback, dtype=dtype,
        )

        assert res.nit == res_callback.nit
        assert res.nfev == res_callback.nfev
        assert res.status == res_callback.status
        assert res.success == res_callback.success
        assert res.fun == res_callback.fun
        assert_allclose(res.x, res_callback.x)
        assert res.message == res_callback.message

        # test accuracy
        assert_allclose(res_callback.x, self.optimum_sphere_pos,
                        rtol=1e-3, atol=1e-3)
        assert_allclose(res_callback.fun, self.optimum_sphere,
                        atol=1e-5, rtol=1e-5)

    def test_exception(self, locally_biased, dtype):
        bounds = 4*[(-10, 10)]
        with pytest.raises(ZeroDivisionError):
            direct(
                self.inv, bounds, locally_biased=locally_biased, dtype=dtype,
            )

    def test_nan(self, locally_biased, dtype):
        bounds = 4*[(-10, 10)]
        direct(
            self.nan_fun, bounds, locally_biased=locally_biased, dtype=dtype,
        )

    @pytest.mark.parametrize("len_tol", [1e-3, 1e-4])
    def test_len_tol(self, len_tol, locally_biased, dtype):
        bounds = 4*[(-10., 10.)]
        res = direct(
            self.sphere, bounds, len_tol=len_tol, vol_tol=1e-30,
            locally_biased=locally_biased, dtype=dtype,
        )
        assert res.status == 5
        assert res.success
        assert_allclose(res.x, np.zeros((4, )))
        message = ("The side length measure of the hyperrectangle containing "
                   "the lowest function value found is below "
                   f"len_tol={float(dtype(len_tol))}")
        assert res.message == message

    @pytest.mark.parametrize("vol_tol", [1e-6, 1e-8])
    def test_vol_tol(self, vol_tol, locally_biased, dtype):
        bounds = 4*[(-10., 10.)]
        res = direct(
            self.sphere, bounds, vol_tol=vol_tol, len_tol=0.,
            locally_biased=locally_biased, dtype=dtype,
        )
        assert res.status == 4
        assert res.success
        assert_allclose(res.x, np.zeros((4, )))
        message = ("The volume of the hyperrectangle containing the lowest "
                   f"function value found is below vol_tol={float(dtype(vol_tol))}")
        assert res.message == message

    @pytest.mark.parametrize("f_min_rtol", [1e-3, 1e-5, 1e-7])
    def test_f_min(self, f_min_rtol, locally_biased, dtype):
        # test that desired function value is reached within
        # relative tolerance of f_min_rtol
        f_min = 1.
        bounds = 4*[(-2., 10.)]
        res = direct(
            self.sphere, bounds, f_min=f_min,
            f_min_rtol=f_min_rtol, locally_biased=locally_biased, dtype=dtype,
        )
        assert res.status == 3
        assert res.success
        assert res.fun < f_min * (1. + f_min_rtol)
        message = ("The best function value found is within a relative "
                   f"error={float(dtype(f_min_rtol))} "
                   "of the (known) global optimum f_min")
        assert res.message == message

    def circle_with_args(self, x, a, b):
        return np.square(x[0] - a) + np.square(x[1] - b).sum()

    def test_f_circle_with_args(self, locally_biased, dtype):
        bounds = 2*[(-2.0, 2.0)]

        res = direct(
            self.circle_with_args, bounds, args=(1, 1), maxfun=1250,
            locally_biased=locally_biased, dtype=dtype,
        )
        assert_allclose(res.x, np.array([1., 1.]), rtol=1e-5)

    def test_failure_maxfun(self, locally_biased, dtype):
        # test that if optimization runs for the maximal number of
        # evaluations, success = False is returned

        maxfun = 100
        result = direct(
            _styblinski_tang, self.bounds_stylinski_tang,
            maxfun=maxfun, locally_biased=locally_biased, dtype=dtype,
        )
        assert result.success is False
        assert result.status == 1
        assert result.nfev == maxfun
        message = f"Maximum number of function evaluations reached: maxfun={maxfun}"
        assert result.message == message

    def test_failure_maxiter(self, locally_biased, dtype):
        # test that if optimization runs for the maximal number of
        # iterations, success = False is returned

        maxiter = 10
        result = direct(
            _styblinski_tang, self.bounds_stylinski_tang,
            maxiter=maxiter, locally_biased=locally_biased, dtype=dtype,
        )
        assert result.success is False
        assert result.status == 2
        assert result.nit >= maxiter
        message = f"Maximum number of iterations reached, maxiter={maxiter}"
        assert result.message == message

    def test_bounds_variants(self, locally_biased, dtype):
        # test that new and old bounds yield same result

        lb = [-6., 1., -5.]
        ub = [-1., 3., 5.]
        x_opt = np.array([-1., 1., 0.])
        bounds_old = list(zip(lb, ub))
        bounds_new = Bounds(lb, ub)

        res_old_bounds = direct(
            self.sphere, bounds_old, locally_biased=locally_biased, dtype=dtype,
        )
        res_new_bounds = direct(
            self.sphere, bounds_new, locally_biased=locally_biased, dtype=dtype,
        )

        assert res_new_bounds.nfev == res_old_bounds.nfev
        assert res_new_bounds.message == res_old_bounds.message
        assert res_new_bounds.success == res_old_bounds.success
        assert res_new_bounds.nit == res_old_bounds.nit
        assert_allclose(res_new_bounds.x, res_old_bounds.x)
        assert_allclose(res_new_bounds.x, x_opt, rtol=1e-2)

    @pytest.mark.parametrize("eps", [1e-5, 1e-4, 1e-3])
    def test_epsilon(self, eps, locally_biased, dtype):
        result = direct(
            _styblinski_tang, self.bounds_stylinski_tang,
            eps=eps, vol_tol=1e-6, locally_biased=locally_biased, dtype=dtype,
        )
        assert result.status == 4
        assert result.success

    def test_inf_fun(self, locally_biased, dtype):
        # test that an objective value of infinity does not crash DIRECT
        bounds = [(-5., 5.)] * 2
        result = direct(
            self.inf_fun, bounds, locally_biased=locally_biased, dtype=dtype,
        )
        assert result is not None

    @pytest.mark.parametrize("maxfun", [100, 1000])
    def test_strict_evaluation_budget(self, dtype, locally_biased, maxfun):
        evaluations = []
        callback_evaluations = []

        def fun(x):
            evaluations.append(None)
            return -np.sum(x)

        def callback(x):
            callback_evaluations.append(len(evaluations))

        result = direct(
            fun, [(0., 1.)] * 2, dtype=dtype,
            locally_biased=locally_biased, maxfun=maxfun,
            maxiter=100, vol_tol=0., len_tol=0., callback=callback,
        )

        assert result.status == 1
        assert not result.success
        assert type(result.fun) is dtype
        assert len(callback_evaluations) <= maxfun
        assert result.nfev == len(evaluations) == maxfun

    @pytest.mark.parametrize("option", ["vol_tol", "len_tol", "f_min"])
    def test_convergence_precedes_budget_at_iteration_boundary(
        self, option, dtype, locally_biased,
    ):
        options = {"vol_tol": 0., "len_tol": 0.}
        options[option] = 1. if option != "f_min" else 0.
        maxfun = 5 if locally_biased else 9
        result = direct(
            lambda x: 0., [(0., 1.)], locally_biased=locally_biased, maxfun=maxfun,
            maxiter=10, dtype=dtype, **options,
        )
        assert result.nfev == maxfun
        assert result.nit == 2
        assert result.success
        assert result.status == {"vol_tol": 4, "len_tol": 5, "f_min": 3}[option]

    def test_direct_rejects_ineligible_rectangles(self, dtype, locally_biased):
        def objective(x):
            return (x[0] - 0.45)**2 + (x[1] - 0.6)**2

        result = direct(
            objective, [(0, 1), (0, 1)], locally_biased=locally_biased, maxfun=100,
            dtype=dtype,
        )
        assert result.nfev <= 100
        assert result.fun < 1e-6

    @pytest.mark.parametrize("sign", [1, -1])
    def test_objective_overflow(self, dtype, locally_biased, sign):
        value = sign * (1e40 if dtype == np.float32 else 10**400)
        with pytest.raises(OverflowError):
            direct(
                lambda x: value, [(0., 1.)], dtype=dtype,
                locally_biased=locally_biased, maxiter=1,
            )

    def test_precision_exhaustion(self, dtype, locally_biased):
        lower = dtype(1.)
        upper = np.nextafter(lower, dtype(np.inf))
        maxfun, maxiter = 1_000_000, 100_000
        result = direct(
            lambda x: -x[0], [(lower, upper)], dtype=dtype,
            locally_biased=locally_biased, maxfun=maxfun, maxiter=maxiter,
            vol_tol=0., len_tol=0.,
        )

        assert result.status == 6
        assert not result.success
        assert type(result.fun) is dtype
        assert "floating-point precision" in result.message
        assert result.nfev < maxfun
        assert result.nit < maxiter
        assert_array_equal(result.x, [upper])


class TestInputValidation:
    def setup_method(self):
        self.bounds_stylinski_tang = Bounds([-4., -4.], [4., 4.])

    @pytest.mark.parametrize("len_tol", [-1, 2])
    def test_len_tol_validation(self, len_tol):
        error_msg = "len_tol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                _styblinski_tang, self.bounds_stylinski_tang,
                len_tol=len_tol,
            )

    @pytest.mark.parametrize("vol_tol", [-1, 2])
    def test_vol_tol_validation(self, vol_tol):
        error_msg = "vol_tol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                _styblinski_tang, self.bounds_stylinski_tang,
                vol_tol=vol_tol,
            )

    @pytest.mark.parametrize("f_min_rtol", [-1, 2])
    def test_fmin_rtol_validation(self, f_min_rtol):
        error_msg = "f_min_rtol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                _styblinski_tang, self.bounds_stylinski_tang,
                f_min_rtol=f_min_rtol, f_min=0.,
            )

    @pytest.mark.parametrize("maxfun", [1.5, "string", (1, 2)])
    def test_maxfun_wrong_type(self, maxfun):
        error_msg = "maxfun must be of type int."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                _styblinski_tang, self.bounds_stylinski_tang,
                maxfun=maxfun,
            )

    @pytest.mark.parametrize("maxiter", [1.5, "string", (1, 2)])
    def test_maxiter_wrong_type(self, maxiter):
        error_msg = "maxiter must be of type int."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                _styblinski_tang, self.bounds_stylinski_tang,
                maxiter=maxiter,
            )

    @pytest.mark.parametrize("maxiter", [0, -1])
    def test_nonpositive_maxiter(self, maxiter):
        error_msg = "maxiter must be > 0."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                _styblinski_tang, self.bounds_stylinski_tang,
                maxiter=maxiter,
            )

    def test_negative_maxfun(self):
        error_msg = "maxfun must be > 0."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                _styblinski_tang, self.bounds_stylinski_tang,
                maxfun=-1,
            )

    @pytest.mark.parametrize("bounds", ["bounds", 2., 0])
    def test_invalid_bounds_type(self, bounds):
        error_msg = ("bounds must be a sequence or "
                     "instance of Bounds class")
        with pytest.raises(ValueError, match=error_msg):
            direct(_styblinski_tang, bounds)

    @pytest.mark.parametrize("bounds",
                             [Bounds([-1., -1], [-2, 1]),
                              Bounds([-np.nan, -1], [-2, np.nan]),
                              ]
                             )
    def test_incorrect_bounds(self, bounds):
        error_msg = 'Bounds are not consistent min < max'
        with pytest.raises(ValueError, match=error_msg):
            direct(_styblinski_tang, bounds)

    def test_inf_bounds(self):
        error_msg = 'Bounds must not be inf.'
        bounds = Bounds([-np.inf, -1], [-2, np.inf])
        with pytest.raises(ValueError, match=error_msg):
            direct(_styblinski_tang, bounds)

    def test_empty_bounds(self):
        # gh-25086: mutated Bounds can still contain no dimensions.
        bounds = Bounds([-1.0], [1.0])
        bounds.lb = []
        bounds.ub = []
        error_msg = "DIRECT requires at least one dimension, got 0"
        with pytest.raises(ValueError, match=error_msg):
            direct(_styblinski_tang, bounds)

    @pytest.mark.parametrize("locally_biased", ["bias", [0, 0], 2.])
    def test_locally_biased_validation(self, locally_biased):
        error_msg = 'locally_biased must be True or False.'
        with pytest.raises(ValueError, match=error_msg):
            direct(
                _styblinski_tang, self.bounds_stylinski_tang,
                locally_biased=locally_biased,
            )

    @pytest.mark.parametrize("dtype", [np.float16, np.int32, np.complex64])
    def test_unsupported_dtype(self, dtype):
        with pytest.raises(ValueError, match="dtype"):
            direct(lambda x: 0., [(0., 1.)], dtype=dtype)

    def test_budget_native_integer_limits(self):
        maximum = int(np.iinfo(np.intc).max)

        def fun(x):
            return 0.

        with pytest.raises(ValueError, match="maxfun is too large"):
            direct(fun, [(0., 1.)], maxfun=maximum + 1)


class TestThreadSafety:
    default_bounds = Bounds(lb=[-4.0, -4.0], ub=[4.0, 4.0])

    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_concurrent_runs(self, dtype, locally_biased):
        def worker(i):
            return direct(
                _styblinski_tang, self.default_bounds, maxfun=200,
                dtype=dtype, locally_biased=locally_biased,
            )

        expected = worker(0)
        results = _run_concurrent_barrier(4, worker)
        for res in results:
            assert isinstance(res, OptimizeResult)
            assert np.all(np.isfinite(res.x))
            assert np.isfinite(res.fun)
            assert_array_equal(res.x, expected.x)
            assert res.fun == expected.fun
            assert res.nfev == expected.nfev

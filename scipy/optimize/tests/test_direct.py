"""
Unit test for DIRECT optimization algorithm.
"""
from numpy.testing import (assert_allclose,
                           assert_array_equal,
                           assert_array_less)
import pytest
import numpy as np
from scipy._lib._testutils import _run_concurrent_barrier, IS_WASM
from scipy.optimize import direct, Bounds, OptimizeResult, rosen
import threading


class TestDirectSinglePrecision:
    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("bounds_class", [False, True])
    def test_dtype_accuracy(self, locally_biased, bounds_class):
        bounds = [(-2.3, 1.9), (-1., 2.)]
        if bounds_class:
            bounds = Bounds(*np.asarray(bounds).T)
        target = np.array([0.125, -0.375], dtype=np.float32)
        samples = []

        def fun(x):
            assert x.dtype == np.float32
            samples.append(x.copy())
            return np.sum((x - target)**2)

        def callback(x):
            assert x.dtype == np.float32

        result = direct(
            fun, bounds, dtype=np.float32, locally_biased=locally_biased,
            maxfun=5000, maxiter=100, len_tol=1e-4, vol_tol=0.,
            callback=callback,
        )
        assert result.x.dtype == np.float32
        assert result.nfev == len(samples)
        assert_allclose(result.x, target, atol=5e-3, rtol=0.)
        best = min(samples, key=lambda x: np.sum((x - target)**2))
        assert_array_equal(result.x.view(np.uint32), best.view(np.uint32))
        assert result.fun == float(np.sum((result.x - target)**2))

    def test_sampling_uses_float32_arithmetic(self):
        samples = []
        lower, upper = np.float32(-2.3), np.float32(1.9)

        def fun(x):
            samples.append(x.copy())
            return np.float32(0.)

        result = direct(
            fun, [(lower, upper)], dtype="float32", maxiter=1,
        )
        midpoint = np.float32(0.5)
        delta = np.float32(1.) / np.float32(3.)
        normalized = np.array(
            [midpoint, midpoint + delta, midpoint - delta], dtype=np.float32,
        )
        width = upper - lower
        expected = (normalized + lower/width)*width
        assert_array_equal(
            np.asarray(samples).ravel().view(np.uint32),
            expected.view(np.uint32),
        )
        assert result.x.dtype == np.float32

    @pytest.mark.parametrize("array_scalar", [False, True])
    def test_float32_objective_results(self, array_scalar):
        def fun(x):
            value = np.sum(x*x)
            return np.asarray(value) if array_scalar else value

        result = direct(
            fun, [(-1., 1.)], dtype=np.float32, maxiter=5,
        )
        assert result.fun == 0.
        assert_array_equal(result.x, np.array([0.], dtype=np.float32))

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_mutation_and_retention(self, dtype):
        samples = []
        retained = []
        callbacks = []

        def fun(x):
            assert x.dtype == dtype
            assert x.flags.owndata and x.flags.writeable
            samples.append(x.copy())
            value = np.sum((x - dtype(0.2))**2)
            retained.append(x)
            x.fill(100.)
            return value

        def callback(x):
            assert x.dtype == dtype
            assert x.flags.owndata and x.flags.writeable
            callbacks.append(x)
            x.fill(-100.)

        result = direct(
            fun, [(0.1, 0.3)], dtype=dtype, maxiter=8,
            vol_tol=0., len_tol=0., callback=callback,
        )
        best = min(samples, key=lambda x: np.sum((x - dtype(0.2))**2))
        assert_array_equal(result.x, best)
        assert result.fun == float(np.sum((result.x - dtype(0.2))**2))
        assert callbacks
        assert all(np.all(x == 100.) for x in retained)
        assert all(np.all(x == -100.) for x in callbacks)
        assert all(not np.shares_memory(result.x, x) for x in retained)

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_precision_exhaustion(self, locally_biased):
        lower = np.float32(1.)
        upper = np.nextafter(lower, np.float32(np.inf))
        samples = []

        def fun(x):
            samples.append(x.copy())
            return -x[0]

        result = direct(
            fun, [(lower, upper)], dtype=np.float32,
            locally_biased=locally_biased, maxfun=1000, maxiter=1000,
            vol_tol=0., len_tol=0.,
        )
        assert result.status == 6
        assert not result.success
        assert result.nfev == len(samples) < 1000
        assert result.nit < 1000
        assert_array_equal(result.x, [upper])
        assert result.fun == float(-upper)

    @pytest.mark.parametrize("option,status", [("vol_tol", 4), ("len_tol", 5)])
    def test_stopping_tolerances(self, option, status):
        options = {"vol_tol": 0., "len_tol": 0., option: 0.01}
        result = direct(
            lambda x: np.sum(x*x), [(-1., 1.)] * 2, dtype=np.float32,
            maxfun=10000, **options,
        )
        assert result.status == status
        assert result.success
        assert result.message.endswith(f"{option}={float(np.float32(0.01))}")

    def test_target_message_uses_single_precision_tolerance(self):
        result = direct(
            lambda x: np.sum(x*x), [(-1., 1.)] * 2, dtype=np.float32,
            f_min=0., f_min_rtol=0.01, vol_tol=0., len_tol=0.,
        )
        assert result.status == 3
        assert f"relative error={float(np.float32(0.01))} " in result.message

    @pytest.mark.parametrize("vol_tol,nit", [(1e-40, 9), (1e-44, 10)])
    def test_subnormal_volume_does_not_stop_early(self, vol_tol, nit):
        result = direct(
            lambda x: np.sum(x*x), [(-1., 1.)] * 10, dtype=np.float32,
            maxfun=100000, maxiter=100, vol_tol=vol_tol, len_tol=0.,
        )
        assert result.status == 4
        assert result.nit == nit
        assert result.fun == 0.

    @pytest.mark.parametrize(
        "bounds",
        [
            [(1., 1. + 1e-10)],
            [(-3e38, 3e38)],
            [(0., 1e40)],
        ],
    )
    def test_unrepresentable_bounds(self, bounds):
        def fun(x):
            pytest.fail("invalid float32 bounds reached the objective")

        with pytest.raises(ValueError, match="bounds|Bounds"):
            direct(fun, bounds, dtype=np.float32)

    @pytest.mark.parametrize(
        "option,value",
        [("eps", 1e-50), ("vol_tol", 1e-50), ("len_tol", 1e-50),
         ("f_min_rtol", 1e-50), ("f_min", 1e40)],
    )
    def test_unrepresentable_options(self, option, value):
        with pytest.raises(ValueError, match=option):
            direct(
                lambda x: 0., [(0., 1.)], dtype=np.float32, **{option: value},
            )

    @pytest.mark.parametrize(
        "value",
        [0.1, 0, False, np.float64(0.1), np.float16(0.1), np.int32(1),
         np.array(0.1), np.array([0.1]), [0.1], np.array([[0.1]]),
         memoryview(b"1")],
    )
    def test_objective_conversion(self, value):
        result = direct(
            lambda x: value, [(0., 1.)], dtype=np.float32, maxiter=1,
        )
        assert result.fun == float(np.float32(np.asarray(value).item()))

    @pytest.mark.parametrize("value", [1e40, -1e40, np.float64(1e40)])
    def test_objective_float32_overflow(self, value):
        with pytest.raises(OverflowError, match="objective value.*float32"):
            direct(lambda x: value, [(0., 1.)], dtype=np.float32)

    @pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
    @pytest.mark.parametrize("array_scalar", [False, True])
    def test_nonfinite_objective(self, value, array_scalar):
        value = np.asarray(value, dtype=np.float32) if array_scalar else (
            np.float32(value)
        )
        result = direct(
            lambda x: value, [(0., 1.)], dtype=np.float32, maxiter=1,
        )
        assert result.x.dtype == np.float32
        assert result.fun == (np.inf if np.isnan(value) else value)

    @pytest.mark.parametrize("dtype", [np.float16, np.int32, np.complex64])
    def test_unsupported_dtype(self, dtype):
        with pytest.raises(ValueError, match="dtype"):
            direct(lambda x: 0., [(0., 1.)], dtype=dtype)

    def test_single_precision_requires_opt_in(self):
        bounds = Bounds(np.array([0.], dtype=np.float32),
                        np.array([1.], dtype=np.float32))
        samples = []

        def fun(x):
            samples.append(x.copy())
            return np.sum(x*x)

        default = direct(fun, bounds, maxiter=5)
        explicit = direct(fun, bounds, dtype=np.float64, maxiter=5)
        assert all(x.dtype == np.float64 for x in samples)
        assert_array_equal(default.x.view(np.uint64), explicit.x.view(np.uint64))
        assert (default.fun, default.status, default.nfev, default.nit) == (
            explicit.fun, explicit.status, explicit.nfev, explicit.nit,
        )


class TestDirectImplementation:
    """Implementation-specific regressions for DIRECT."""

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    @pytest.mark.parametrize("value", [None, "bad", "1", b"1"])
    def test_invalid_objective_returns(self, dtype, value):
        with pytest.raises(TypeError):
            direct(lambda x: value, [(0., 1.)], dtype=dtype, maxiter=1)

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_objective_float_conversion_exception_is_propagated(self, dtype):
        error = RuntimeError("float conversion failed")

        class InvalidFloat:
            def __float__(self):
                raise error

        with pytest.raises(RuntimeError, match="float conversion failed") as exc:
            direct(lambda x: InvalidFloat(), [(0., 1.)], dtype=dtype, maxiter=1)
        assert exc.value is error

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_objective_integer_overflow_is_propagated(self, dtype):
        with pytest.raises(OverflowError):
            direct(lambda x: 10**400, [(0., 1.)], dtype=dtype, maxiter=1)

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_objective_index_conversion(self, dtype):
        class IndexValue:
            def __index__(self):
                return 2

        result = direct(lambda x: IndexValue(), [(0., 1.)], dtype=dtype, maxiter=1)
        assert result.fun == 2.

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_callable_objects_and_objective_args(self, dtype):
        class Objective:
            def __call__(self, x, offset, scale):
                return scale * (x[0] - offset)**2

        class Callback:
            def __init__(self):
                self.calls = 0

            def __call__(self, x):
                self.calls += 1

        callback = Callback()
        result = direct(
            Objective(), [(0., 1.)], args=(0.5, 2.), dtype=dtype,
            maxiter=2, vol_tol=0., len_tol=0., callback=callback,
        )
        assert result.fun == 0.
        assert callback.calls == 1

    @pytest.mark.parametrize(
        "kwargs,exception,match",
        [
            ({"func": 1}, TypeError, "func must be callable"),
            ({"callback": 1}, TypeError, "callback must be callable"),
            ({"locally_biased": 1}, ValueError, "locally_biased must be"),
            ({"args": [1]}, TypeError, "args must be a tuple"),
            ({"eps": -1.}, ValueError, "eps must be"),
            ({"eps": np.inf}, ValueError, "eps must be"),
            ({"eps": np.nan}, ValueError, "eps must be"),
            ({"f_min": np.nan}, ValueError, "f_min must not be NaN"),
            ({"maxiter": int(np.iinfo(np.intc).max) + 1},
             ValueError, "maxiter is too large"),
        ],
    )
    def test_inputs_validated_before_native_call(
        self, monkeypatch, kwargs, exception, match,
    ):
        from scipy.optimize import _direct_py

        def unexpected_call(*args, **kwargs):
            pytest.fail("invalid inputs reached the native solver")

        monkeypatch.setattr(_direct_py, "_direct", unexpected_call)
        options = {"func": lambda x: 0., "bounds": [(0., 1.)]}
        options.update(kwargs)
        with pytest.raises(exception, match=match):
            direct(**options)

    def test_bounds_shape_validated_before_native_call(self, monkeypatch):
        from scipy.optimize import _direct_py

        def unexpected_call(*args, **kwargs):
            pytest.fail("invalid bounds reached the native solver")

        monkeypatch.setattr(_direct_py, "_direct", unexpected_call)
        bounds = Bounds([0., 0.], [1., 1.])
        bounds.ub = [1.]
        with pytest.raises(ValueError, match="bounds must be 1-D arrays"):
            direct(lambda x: 0., bounds)

    @pytest.mark.parametrize("lower,upper", [
        (np.empty(0), np.empty(0)),
        (np.zeros((1, 1)), np.ones((1, 1))),
        (np.zeros(2), np.ones(1)),
    ])
    def test_native_bounds_memory_safety(self, lower, upper):
        from scipy.optimize._direct import minimize

        with pytest.raises(ValueError, match="bounds|dimension"):
            minimize(lambda x: 0., lower, upper)

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_multiple_objective_values(self, dtype):
        with pytest.raises(ValueError):
            direct(lambda x: [1., 2.], [(0., 1.)], dtype=dtype, maxiter=1)

    @pytest.mark.parametrize("value", [[0.1], np.array([[0.1]])])
    def test_float64_array_like_objective(self, value):
        result = direct(lambda x: value, [(0., 1.)], maxiter=1)
        assert result.fun == 0.1

    def test_objective_array_conversion_exception_is_propagated(self):
        error = RuntimeError("array conversion failed")

        class InvalidArray:
            def __array__(self, dtype=None, copy=None):
                raise error

        with pytest.raises(RuntimeError, match="array conversion failed") as exc:
            direct(lambda x: InvalidArray(), [(0., 1.)], maxiter=1)
        assert exc.value is error

    @pytest.mark.parametrize("mutation", ["objective", "callback"])
    @pytest.mark.parametrize("native_single", [False, True])
    def test_bounds_snapshot(self, mutation, native_single):
        from scipy.optimize._direct import minimize

        dtype = np.float32 if native_single else np.float64

        def run(mutate):
            lower = np.array([-2., -1.], dtype=dtype)
            upper = np.array([2., 3.], dtype=dtype)
            bounds = Bounds(lower, upper)
            assert np.shares_memory(bounds.lb, lower)
            assert np.shares_memory(bounds.ub, upper)
            samples = []
            changed = False

            def change_bounds():
                nonlocal changed
                if mutate and not changed:
                    lower[:] = 100.
                    upper[:] = 101.
                    assert_array_equal(bounds.lb, [100., 100.])
                    assert_array_equal(bounds.ub, [101., 101.])
                    changed = True

            def fun(x):
                assert np.all(x >= [-2., -1.])
                assert np.all(x <= [2., 3.])
                samples.append(x.copy())
                if mutation == "objective" and len(samples) == 5:
                    change_bounds()
                return np.sum(x*x)

            def callback(x):
                if mutation == "callback":
                    change_bounds()

            options = dict(
                maxfun=80, maxiter=8, vol_tol=0., len_tol=0.,
                callback=callback,
            )
            if native_single:
                result = minimize(fun, lower, upper, **options)
                point, value, nfev = result["x"], result["fun"], result["nfev"]
            else:
                assert np.shares_memory(
                    np.ascontiguousarray(bounds.lb, dtype=np.float64), lower,
                )
                assert np.shares_memory(
                    np.ascontiguousarray(bounds.ub, dtype=np.float64), upper,
                )
                result = direct(fun, bounds, **options)
                point, value, nfev = result.x, result.fun, result.nfev
            assert changed == mutate
            return point, value, nfev

        reference = run(False)
        actual = run(True)
        bits = np.uint32 if native_single else np.uint64
        assert_array_equal(actual[0].view(bits), reference[0].view(bits))
        assert actual[1:] == reference[1:]

    def test_maxfun_native_integer_limits(self):
        maximum = int(np.iinfo(np.intc).max)

        def fun(x):
            return 0.

        with pytest.raises(ValueError, match="maxfun must be > 0"):
            direct(fun, [(0., 1.)], maxfun=0)
        with pytest.raises(ValueError, match="maxfun is too large"):
            direct(fun, [(0., 1.)], maxfun=maximum + 1)
        result = direct(fun, [(0., 1.)], maxfun=maximum, maxiter=1)
        assert result.nfev == 3


    def test_public_result_and_default_maxfun(self):
        bounds = [(-2., 3.)] * 2

        def fun(x):
            return float((x[0] - 0.2)**2 + (x[1] + 0.3)**2)

        result = direct(fun, bounds, vol_tol=0., len_tol=0.)
        expected = direct(
            fun, bounds, maxfun=2000, vol_tol=0., len_tol=0.,
        )

        assert isinstance(result, OptimizeResult)
        assert_array_equal(result.x.view(np.uint64), expected.x.view(np.uint64))
        assert (result.fun, result.status, result.success, result.message,
                result.nfev, result.nit) == (
            expected.fun, expected.status, expected.success, expected.message,
            expected.nfev, expected.nit,
        )

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("maxfun", [1, 2, 3, 4, 5, 6, 7, 10, 17, 50])
    def test_strict_evaluation_budget(self, dtype, locally_biased, maxfun):
        samples = []
        callbacks = []

        def fun(x):
            value = -np.sum(x)
            samples.append((x.copy(), value))
            return value

        result = direct(
            fun, [(0., 1.)] * 2, dtype=dtype,
            locally_biased=locally_biased, maxfun=maxfun,
            maxiter=100, vol_tol=0., len_tol=0.,
            callback=lambda x: callbacks.append(len(samples)),
        )

        best_x, best_value = min(samples, key=lambda sample: sample[1])
        assert result.status == 1
        assert not result.success
        assert result.nfev == len(samples) == maxfun
        assert_array_equal(result.x, best_x)
        assert result.fun == best_value
        assert all(count < maxfun for count in callbacks)
        if maxfun <= 6:
            assert result.nit == (0 if maxfun < 5 else 1)
            assert not callbacks

    def test_budget_interrupts_selected_batch_before_callback(self):
        calls = []
        callbacks = []

        def fun(x):
            calls.append(x.copy())
            return 0.

        def callback(x):
            assert_array_equal(x, calls[-1])
            callbacks.append(len(calls))

        result = direct(
            fun, [(0., 1.)], locally_biased=False, maxfun=10,
            maxiter=10, vol_tol=0., len_tol=0.,
            callback=callback,
        )
        assert result.status == 1
        assert result.nfev == len(calls) == 10
        assert result.nit == 2
        assert callbacks == [9]

    @pytest.mark.parametrize("option", ["vol_tol", "len_tol", "f_min"])
    def test_convergence_precedes_budget_at_iteration_boundary(self, option):
        options = {"vol_tol": 0., "len_tol": 0.}
        options[option] = 1. if option != "f_min" else 0.
        result = direct(
            lambda x: 0., [(0., 1.)], locally_biased=False, maxfun=9,
            maxiter=10, **options,
        )
        assert result.nfev == 9
        assert result.nit == 2
        assert result.success
        assert result.status == {"vol_tol": 4, "len_tol": 5, "f_min": 3}[option]

    def test_budget_at_iteration_boundary_skips_callback(self):
        callbacks = []
        result = direct(
            lambda x: 0., [(0., 1.)], locally_biased=False, maxfun=9,
            maxiter=10, vol_tol=0., len_tol=0., callback=callbacks.append,
        )
        assert result.status == 1
        assert result.nfev == 9
        assert result.nit == 2
        assert not callbacks

    @pytest.mark.parametrize("maxiter,nfev_biased,nfev_unbiased",
                             [(1, 3, 3), (2, 5, 9), (3, 7, 27)])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_iteration_numbering(
        self, maxiter, nfev_biased, nfev_unbiased, locally_biased,
    ):
        result = direct(
            lambda x: 0., [(0., 1.)], maxfun=100, maxiter=maxiter,
            locally_biased=locally_biased, vol_tol=0., len_tol=0.,
        )
        assert result.status == 2
        nfev = nfev_biased if locally_biased else nfev_unbiased
        assert (result.nit, result.nfev) == (maxiter, nfev)

    def test_unlimited_selected_rectangles(self):
        result = direct(
            lambda x: 0., [(0., 1.)], locally_biased=False,
            maxfun=20000, maxiter=9, vol_tol=0., len_tol=0.,
        )
        assert result.status == 2
        assert result.nfev == 19683
        assert result.nit == 9


    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_precision_limit(self, locally_biased):
        samples = []
        callbacks = []
        upper = np.nextafter(1., np.inf)

        def fun(x):
            samples.append(x.copy())
            return -x[0]

        result = direct(
            fun, [(1., upper)], locally_biased=locally_biased,
            maxfun=1000, maxiter=1000, vol_tol=0., len_tol=0.,
            callback=lambda x: callbacks.append(x.copy()),
        )

        assert result.status == 6
        assert not result.success
        assert "floating-point precision" in result.message
        assert 3 < result.nfev == len(samples) < 1000
        assert 2 < result.nit < 1000
        assert len(callbacks) == result.nit - 2
        assert_array_equal(result.x, [upper])
        assert result.fun == -upper
        samples = np.asarray(samples).view(np.uint64)
        assert np.all(samples[1::2] != samples[2::2])

    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("other_axis", [False, True])
    def test_precision_limit_allows_remaining_movement(
        self, locally_biased, other_axis,
    ):
        upper = np.nextafter(1., np.inf)
        if other_axis:
            bounds = [(1., upper), (0., 1.)]

            def fun(x):
                return -x[0] + (x[1] - 0.5)**2
        else:
            bounds = [(1., np.nextafter(upper, np.inf))]

            def fun(x):
                return -x[0]

        result = direct(
            fun, bounds, locally_biased=locally_biased,
            maxfun=1000, maxiter=3, vol_tol=0., len_tol=0.,
        )

        assert result.status == 2
        assert result.nfev > 2*len(bounds) + 1

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_precision_limit_deep_subdivision(self, locally_biased):
        samples = []

        def fun(x):
            samples.append(x.copy())
            return abs(x[0] - 0.5)

        result = direct(
            fun, [(0., 1.)], locally_biased=locally_biased, eps=0.,
            maxfun=100000, maxiter=100, vol_tol=0., len_tol=0.,
        )

        assert result.status == 2
        assert not result.success
        assert result.nit == 100
        assert result.nfev == len(samples) < 100000
        assert_array_equal(result.x, samples[0])
        assert result.fun == 0.

    def test_precision_retirement_rosenbrock(self):
        result = direct(
            rosen, [(-2., 2.)] * 2, maxfun=1000000, maxiter=1000,
            vol_tol=0., len_tol=0.,
        )

        assert result.fun == 0.
        assert_array_equal(result.x, [1., 1.])
        assert result.status == 2

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_precision_retirement_keeps_shorter_axes(self, locally_biased):
        samples = []
        callback_counts = []
        upper = np.nextafter(1., np.inf)

        def fun(x):
            samples.append(x.copy())
            return -x[0] - x[1]

        result = direct(
            fun, [(1., upper), (0., 1.)], locally_biased=locally_biased,
            maxfun=10000, maxiter=12, vol_tol=0., len_tol=0.,
            callback=lambda x: callback_counts.append(len(samples)),
        )

        assert result.status == 2
        assert result.x[0] == upper
        assert result.x[1] > 0.99
        assert result.nfev == len(samples)
        samples = np.asarray(samples).view(np.uint64)
        assert np.all(np.any(samples[1::2] != samples[2::2], axis=1))
        changes = np.diff(callback_counts)
        if locally_biased:
            assert np.any(changes == 0)
        assert changes[-1] > 0

    @pytest.mark.parametrize("target,maxiter", [(0.2, 1), (0.28, 8)])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_returns_best_sampled_point(self, target, maxiter, locally_biased):
        samples = []

        def fun(x):
            value = float((x[0] - target)**2)
            samples.append((x.copy(), value))
            return value

        result = direct(
            fun, [(0.1, 0.3)],
            maxfun=1000, maxiter=maxiter, vol_tol=0., len_tol=0.,
            locally_biased=locally_biased,
        )

        best_x, best_fun = min(samples, key=lambda sample: sample[1])
        assert_array_equal(result.x.view(np.uint64), best_x.view(np.uint64))
        assert result.fun == best_fun
        assert result.fun == float((result.x[0] - target)**2)
        assert result.nfev == len(samples)

    @pytest.mark.parametrize("value", [np.nan, np.inf])
    def test_returns_initial_sampled_point_for_nonfinite(self, value):
        samples = []

        def fun(x):
            samples.append(x.copy())
            return value

        result = direct(
            fun, [(0.1, 0.3)],
            maxfun=100, maxiter=1, vol_tol=0., len_tol=0.,
        )

        assert_array_equal(
            result.x.view(np.uint64), samples[0].view(np.uint64),
        )


    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_concurrent_independent_solves(self, dtype):
        n_workers = 3
        bounds = Bounds([-2., -2.], [2., 2.])
        barrier = threading.Barrier(n_workers, timeout=30)

        def solve(i, synchronize):
            evaluations = 0
            callbacks = []

            def fun(x):
                nonlocal evaluations
                evaluations += 1
                if synchronize and evaluations == 1:
                    barrier.wait()
                return dtype(np.sum((x - dtype((i + 1) / 4))**2))

            def callback(x):
                assert x.dtype == dtype
                callbacks.append(evaluations)

            result = direct(
                fun, bounds, dtype=dtype, maxfun=100, maxiter=10,
                vol_tol=0., len_tol=0., callback=callback,
            )
            return result, evaluations, callbacks

        expected = [solve(i, False) for i in range(n_workers)]
        actual = _run_concurrent_barrier(n_workers, lambda i: solve(i, True))
        bits = np.uint32 if dtype is np.float32 else np.uint64
        for (reference, ref_evaluations, ref_callbacks), (
            result, evaluations, callbacks
        ) in zip(expected, actual):
            assert_array_equal(result.x.view(bits), reference.x.view(bits))
            assert (result.fun, result.status, result.nfev, result.nit) == (
                reference.fun, reference.status, reference.nfev, reference.nit,
            )
            assert result.nfev == evaluations == ref_evaluations
            assert len(callbacks) == len(ref_callbacks)


    def test_callback_exception_is_propagated(self):
        error = RuntimeError("callback failed")

        def callback(x):
            raise error

        with pytest.raises(RuntimeError, match="callback failed") as excinfo:
            direct(
                lambda x: float(np.dot(x, x)),
                [(-1., 1.)],
                maxfun=30, maxiter=5, vol_tol=0., len_tol=0.,
                callback=callback,
            )
        assert excinfo.value is error

    def test_objective_exception_is_propagated(self):
        error = ZeroDivisionError("objective failed")

        def fun(x):
            raise error

        with pytest.raises(ZeroDivisionError, match="objective failed") as excinfo:
            direct(
                fun, [(-1., 1.)],
                maxfun=30, maxiter=5, vol_tol=0., len_tol=0.,
            )
        assert excinfo.value is error


class TestDirect:
    """Accuracy, stopping, and input-validation tests."""

    def setup_method(self):
        self.fun_calls = threading.local()
        self.bounds_sphere = 4*[(-2, 3)]
        self.optimum_sphere_pos = np.zeros((4, ))
        self.optimum_sphere = 0.0
        self.bounds_stylinski_tang = Bounds([-4., -4.], [4., 4.])
        self.maxiter = 1000

    # test functions
    def sphere(self, x):
        if not hasattr(self.fun_calls, 'c'):
            self.fun_calls.c = 0
        self.fun_calls.c += 1
        return np.square(x).sum()

    def inv(self, x):
        if np.sum(x) == 0:
            raise ZeroDivisionError()
        return 1/np.sum(x)

    def nan_fun(self, x):
        return np.nan

    def inf_fun(self, x):
        return np.inf

    def styblinski_tang(self, pos):
        x, y = pos
        return 0.5 * (x**4 - 16 * x**2 + 5 * x + y**4 - 16 * y**2 + 5 * y)

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_direct(self, locally_biased):
        res = direct(
            self.sphere, self.bounds_sphere,
            locally_biased=locally_biased,
        )

        # test accuracy
        assert_allclose(res.x, self.optimum_sphere_pos,
                        rtol=1e-3, atol=1e-3)
        assert_allclose(res.fun, self.optimum_sphere, atol=1e-5, rtol=1e-5)

        # test that result lies within bounds
        _bounds = np.asarray(self.bounds_sphere)
        assert_array_less(_bounds[:, 0], res.x)
        assert_array_less(res.x, _bounds[:, 1])

        assert res.nfev <= 1000 * len(self.bounds_sphere)
        # test that number of function evaluations is correct
        assert res.nfev == self.fun_calls.c

        # test that number of iterations is below supplied maximum
        assert res.nit <= self.maxiter

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_objective_at_returned_point(self, locally_biased):
        def objective(x):
            return (x[0] - 3.5)**2

        res = direct(objective, [(2., 5.)], f_min=0.,
                     locally_biased=locally_biased)

        assert res.success
        assert res.fun == objective(res.x)

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_direct_callback(self, locally_biased):
        # test that callback does not change the result
        res = direct(
            self.sphere, self.bounds_sphere,
            locally_biased=locally_biased,
        )

        def callback(x):
            x = 2*x
            dummy = np.square(x)
            print("DIRECT minimization algorithm callback test")
            return dummy

        res_callback = direct(
            self.sphere, self.bounds_sphere,
            locally_biased=locally_biased, callback=callback,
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

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_exception(self, locally_biased):
        bounds = 4*[(-10, 10)]
        with pytest.raises(ZeroDivisionError):
            direct(
                self.inv, bounds, locally_biased=locally_biased,
            )

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_nan(self, locally_biased):
        bounds = 4*[(-10, 10)]
        direct(
            self.nan_fun, bounds, locally_biased=locally_biased,
        )

    @pytest.mark.parametrize("len_tol", [1e-3, 1e-4])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_len_tol(self, len_tol, locally_biased):
        bounds = 4*[(-10., 10.)]
        res = direct(
            self.sphere, bounds, len_tol=len_tol, vol_tol=1e-30,
            locally_biased=locally_biased,
        )
        assert res.status == 5
        assert res.success
        assert_allclose(res.x, np.zeros((4, )))
        message = ("The side length measure of the hyperrectangle containing "
                   "the lowest function value found is below "
                   f"len_tol={len_tol}")
        assert res.message == message

    @pytest.mark.parametrize("vol_tol", [1e-6, 1e-8])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_vol_tol(self, vol_tol, locally_biased):
        bounds = 4*[(-10., 10.)]
        res = direct(
            self.sphere, bounds, vol_tol=vol_tol, len_tol=0.,
            locally_biased=locally_biased,
        )
        assert res.status == 4
        assert res.success
        assert_allclose(res.x, np.zeros((4, )))
        message = ("The volume of the hyperrectangle containing the lowest "
                   f"function value found is below vol_tol={vol_tol}")
        assert res.message == message

    @pytest.mark.parametrize("f_min_rtol", [1e-3, 1e-5, 1e-7])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_f_min(self, f_min_rtol, locally_biased):
        # test that desired function value is reached within
        # relative tolerance of f_min_rtol
        f_min = 1.
        bounds = 4*[(-2., 10.)]
        res = direct(
            self.sphere, bounds, f_min=f_min,
            f_min_rtol=f_min_rtol, locally_biased=locally_biased,
        )
        assert res.status == 3
        assert res.success
        assert res.fun < f_min * (1. + f_min_rtol)
        message = ("The best function value found is within a relative "
                   f"error={f_min_rtol} of the (known) global optimum f_min")
        assert res.message == message

    def circle_with_args(self, x, a, b):
        return np.square(x[0] - a) + np.square(x[1] - b).sum()

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_f_circle_with_args(self, locally_biased):
        bounds = 2*[(-2.0, 2.0)]

        res = direct(
            self.circle_with_args, bounds, args=(1, 1), maxfun=1250,
            locally_biased=locally_biased,
        )
        assert_allclose(res.x, np.array([1., 1.]), rtol=1e-5)

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_failure_maxfun(self, locally_biased):
        # test that if optimization runs for the maximal number of
        # evaluations, success = False is returned

        maxfun = 100
        result = direct(
            self.styblinski_tang, self.bounds_stylinski_tang,
            maxfun=maxfun, locally_biased=locally_biased,
        )
        assert result.success is False
        assert result.status == 1
        assert result.nfev == maxfun
        message = f"Maximum number of function evaluations reached: maxfun={maxfun}"
        assert result.message == message

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_failure_maxiter(self, locally_biased):
        # test that if optimization runs for the maximal number of
        # iterations, success = False is returned

        maxiter = 10
        result = direct(
            self.styblinski_tang, self.bounds_stylinski_tang,
            maxiter=maxiter, locally_biased=locally_biased,
        )
        assert result.success is False
        assert result.status == 2
        assert result.nit >= maxiter
        message = f"Maximum number of iterations reached, maxiter={maxiter}"
        assert result.message == message

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_bounds_variants(self, locally_biased):
        # test that new and old bounds yield same result

        lb = [-6., 1., -5.]
        ub = [-1., 3., 5.]
        x_opt = np.array([-1., 1., 0.])
        bounds_old = list(zip(lb, ub))
        bounds_new = Bounds(lb, ub)

        res_old_bounds = direct(
            self.sphere, bounds_old, locally_biased=locally_biased,
        )
        res_new_bounds = direct(
            self.sphere, bounds_new, locally_biased=locally_biased,
        )

        assert res_new_bounds.nfev == res_old_bounds.nfev
        assert res_new_bounds.message == res_old_bounds.message
        assert res_new_bounds.success == res_old_bounds.success
        assert res_new_bounds.nit == res_old_bounds.nit
        assert_allclose(res_new_bounds.x, res_old_bounds.x)
        assert_allclose(res_new_bounds.x, x_opt, rtol=1e-2)

    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("eps", [1e-5, 1e-4, 1e-3])
    def test_epsilon(self, eps, locally_biased):
        result = direct(
            self.styblinski_tang, self.bounds_stylinski_tang,
            eps=eps, vol_tol=1e-6, locally_biased=locally_biased,
        )
        assert result.status == 4
        assert result.success

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_inf_fun(self, locally_biased):
        # test that an objective value of infinity does not crash DIRECT
        bounds = [(-5., 5.)] * 2
        result = direct(
            self.inf_fun, bounds, locally_biased=locally_biased,
        )
        assert result is not None

    @pytest.mark.parametrize("len_tol", [-1, 2])
    def test_len_tol_validation(self, len_tol):
        error_msg = "len_tol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                self.styblinski_tang, self.bounds_stylinski_tang,
                len_tol=len_tol,
            )

    @pytest.mark.parametrize("vol_tol", [-1, 2])
    def test_vol_tol_validation(self, vol_tol):
        error_msg = "vol_tol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                self.styblinski_tang, self.bounds_stylinski_tang,
                vol_tol=vol_tol,
            )

    @pytest.mark.parametrize("f_min_rtol", [-1, 2])
    def test_fmin_rtol_validation(self, f_min_rtol):
        error_msg = "f_min_rtol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                self.styblinski_tang, self.bounds_stylinski_tang,
                f_min_rtol=f_min_rtol, f_min=0.,
            )

    @pytest.mark.parametrize("maxfun", [1.5, "string", (1, 2)])
    def test_maxfun_wrong_type(self, maxfun):
        error_msg = "maxfun must be of type int."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                self.styblinski_tang, self.bounds_stylinski_tang,
                maxfun=maxfun,
            )

    @pytest.mark.parametrize("maxiter", [1.5, "string", (1, 2)])
    def test_maxiter_wrong_type(self, maxiter):
        error_msg = "maxiter must be of type int."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                self.styblinski_tang, self.bounds_stylinski_tang,
                maxiter=maxiter,
            )

    @pytest.mark.parametrize("maxiter", [0, -1])
    def test_nonpositive_maxiter(self, maxiter):
        error_msg = "maxiter must be > 0."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                self.styblinski_tang, self.bounds_stylinski_tang,
                maxiter=maxiter,
            )

    def test_negative_maxfun(self):
        error_msg = "maxfun must be > 0."
        with pytest.raises(ValueError, match=error_msg):
            direct(
                self.styblinski_tang, self.bounds_stylinski_tang,
                maxfun=-1,
            )

    @pytest.mark.parametrize("bounds", ["bounds", 2., 0])
    def test_invalid_bounds_type(self, bounds):
        error_msg = ("bounds must be a sequence or "
                     "instance of Bounds class")
        with pytest.raises(ValueError, match=error_msg):
            direct(self.styblinski_tang, bounds)

    @pytest.mark.parametrize("bounds",
                             [Bounds([-1., -1], [-2, 1]),
                              Bounds([-np.nan, -1], [-2, np.nan]),
                              ]
                             )
    def test_incorrect_bounds(self, bounds):
        error_msg = 'Bounds are not consistent min < max'
        with pytest.raises(ValueError, match=error_msg):
            direct(self.styblinski_tang, bounds)

    def test_inf_bounds(self):
        error_msg = 'Bounds must not be inf.'
        bounds = Bounds([-np.inf, -1], [-2, np.inf])
        with pytest.raises(ValueError, match=error_msg):
            direct(self.styblinski_tang, bounds)

    def test_empty_bounds(self):
        # gh-25086: mutated Bounds can still contain no dimensions.
        bounds = Bounds([-1.0], [1.0])
        bounds.lb = []
        bounds.ub = []
        error_msg = "DIRECT requires at least one dimension, got 0"
        with pytest.raises(ValueError, match=error_msg):
            direct(self.styblinski_tang, bounds)

    @pytest.mark.parametrize("locally_biased", ["bias", [0, 0], 2.])
    def test_locally_biased_validation(self, locally_biased):
        error_msg = 'locally_biased must be True or False.'
        with pytest.raises(ValueError, match=error_msg):
            direct(
                self.styblinski_tang, self.bounds_stylinski_tang,
                locally_biased=locally_biased,
            )


def test_direct_rejects_ineligible_rectangles():
    def objective(x):
        return (x[0] - 0.45)**2 + (x[1] - 0.6)**2

    result = direct(
        objective, [(0, 1), (0, 1)], locally_biased=False, maxfun=100,
    )
    assert result.nfev <= 100
    assert result.fun < 1e-6

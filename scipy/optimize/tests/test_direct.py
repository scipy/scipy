"""
Unit test for DIRECT optimization algorithm.
"""
from numpy.testing import (assert_allclose,
                           assert_array_equal,
                           assert_array_less)
import pytest
import numpy as np
from scipy._lib._testutils import _run_concurrent_barrier, IS_WASM
from scipy.optimize import direct, direct_new, Bounds, OptimizeResult, rosen
import threading


def _run_direct(solver, fun, bounds, **kwargs):
    return {"direct": direct, "direct_new": direct_new}[solver](
        fun, bounds, **kwargs,
    )


def _capture_direct_trace(solver, fun, bounds, *, locally_biased,
                          callback_counts=None, **options):
    evaluations = []
    callbacks = []

    def traced_fun(x):
        evaluations.append(np.array(x, dtype=np.float64, copy=True))
        return fun(x)

    def traced_callback(x):
        callbacks.append(np.array(x, dtype=np.float64, copy=True))
        if callback_counts is not None:
            callback_counts.append(len(evaluations))

    result = _run_direct(
        solver, traced_fun, bounds, locally_biased=locally_biased,
        **{"maxfun": 70, "maxiter": 6, "vol_tol": 0, "len_tol": 0, **options},
        callback=traced_callback,
    )
    return result, np.stack(evaluations), np.asarray(callbacks)


def _shgo_hs11(x):
    return (
        (x[0] - 10)**2 + 5*(x[1] - 12)**2 + x[2]**4
        + 3*(x[3] - 11)**2 + 10*x[4]**6 + 7*x[5]**2 + x[6]**4
        - 4*x[5]*x[6] - 10*x[5] - 8*x[6]
    )


def _shgo_eggholder(x):
    return (
        -(x[1] + 47)*np.sin(np.sqrt(abs(x[0]/2 + x[1] + 47)))
        - x[0]*np.sin(np.sqrt(abs(x[0] - x[1] - 47)))
    )


def _shgo_lennard_jones(x):
    displacement = x[:3] - x[3:]
    distance_squared = np.dot(displacement, displacement)
    if distance_squared == 0.:
        return 0.
    inverse_cube = 1. / distance_squared**3
    return inverse_cube**2 - 2*inverse_cube


def _shgo_table(x):
    return 50. if x[0] == 3. and x[1] == 3. else 100.


class TestDirectNewSinglePrecision:
    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("bounds_class", [False, True])
    def test_dtype_accuracy_and_determinism(self, locally_biased, bounds_class):
        bounds = [(-2.3, 1.9), (-1., 2.)]
        if bounds_class:
            bounds = Bounds(*np.asarray(bounds).T)
        target = np.array([0.125, -0.375], dtype=np.float32)
        runs = []
        for _ in range(2):
            samples = []
            callbacks = []

            def fun(x):
                assert x.dtype == np.float32
                samples.append(x.copy())
                return np.sum((x - target)**2)

            def callback(x):
                assert x.dtype == np.float32
                callbacks.append(x.copy())

            result = direct_new(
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
            runs.append((result, np.asarray(samples), np.asarray(callbacks)))

        first, second = runs
        assert_array_equal(first[1].view(np.uint32), second[1].view(np.uint32))
        assert_array_equal(first[2].view(np.uint32), second[2].view(np.uint32))
        assert (first[0].fun, first[0].status, first[0].nit) == (
            second[0].fun, second[0].status, second[0].nit,
        )

    def test_sampling_uses_float32_arithmetic(self):
        samples = []
        lower, upper = np.float32(-2.3), np.float32(1.9)

        def fun(x):
            samples.append(x.copy())
            return np.float32(0.)

        result = direct_new(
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

        result = direct_new(
            fun, [(-1., 1.)], dtype=np.float32, maxiter=5,
        )
        assert result.fun == 0.
        assert_array_equal(result.x, np.array([0.], dtype=np.float32))

    def test_mutation_and_retention(self):
        samples = []
        retained = []
        callbacks = []

        def fun(x):
            assert x.dtype == np.float32
            assert x.flags.owndata and x.flags.writeable
            samples.append(x.copy())
            value = np.sum((x - np.float32(0.2))**2)
            retained.append(x)
            x.fill(100.)
            return value

        def callback(x):
            assert x.dtype == np.float32
            assert x.flags.owndata and x.flags.writeable
            callbacks.append(x)
            x.fill(-100.)

        result = direct_new(
            fun, [(0.1, 0.3)], dtype=np.float32, maxiter=8,
            vol_tol=0., len_tol=0., callback=callback,
        )
        best = min(samples, key=lambda x: np.sum((x - np.float32(0.2))**2))
        assert_array_equal(result.x.view(np.uint32), best.view(np.uint32))
        assert result.fun == float(np.sum((result.x - np.float32(0.2))**2))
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

        result = direct_new(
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
        result = direct_new(
            lambda x: np.sum(x*x), [(-1., 1.)] * 2, dtype=np.float32,
            maxfun=10000, **options,
        )
        assert result.status == status
        assert result.success
        assert result.message.endswith(f"{option}={float(np.float32(0.01))}")

    def test_target_message_uses_single_precision_tolerance(self):
        result = direct_new(
            lambda x: np.sum(x*x), [(-1., 1.)] * 2, dtype=np.float32,
            f_min=0., f_min_rtol=0.01, vol_tol=0., len_tol=0.,
        )
        assert result.status == 3
        assert f"relative error={float(np.float32(0.01))} " in result.message

    @pytest.mark.parametrize("vol_tol,nit", [(1e-40, 9), (1e-44, 10)])
    def test_subnormal_volume_does_not_stop_early(self, vol_tol, nit):
        result = direct_new(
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
            direct_new(fun, bounds, dtype=np.float32)

    @pytest.mark.parametrize(
        "option,value",
        [("eps", 1e-50), ("vol_tol", 1e-50), ("len_tol", 1e-50),
         ("f_min_rtol", 1e-50), ("f_min", 1e40)],
    )
    def test_unrepresentable_options(self, option, value):
        with pytest.raises(ValueError, match=option):
            direct_new(
                lambda x: 0., [(0., 1.)], dtype=np.float32, **{option: value},
            )

    @pytest.mark.parametrize(
        "value",
        [0.1, 0, False, np.float64(0.1), np.float16(0.1), np.int32(1),
         np.array(0.1), np.array([0.1]), [0.1], np.array([[0.1]])],
    )
    def test_objective_conversion_matches_legacy(self, value):
        legacy = direct(lambda x: value, [(0., 1.)], maxiter=1)
        result = direct_new(
            lambda x: value, [(0., 1.)], dtype=np.float32, maxiter=1,
        )
        assert result.fun == float(np.float32(legacy.fun))

    @pytest.mark.parametrize("value", [1e40, -1e40, np.float64(1e40)])
    def test_objective_float32_overflow(self, value):
        with pytest.raises(ValueError, match="objective value.*float32"):
            direct_new(lambda x: value, [(0., 1.)], dtype=np.float32)

    @pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
    @pytest.mark.parametrize("array_scalar", [False, True])
    def test_nonfinite_objective(self, value, array_scalar):
        value = np.asarray(value, dtype=np.float32) if array_scalar else (
            np.float32(value)
        )
        result = direct_new(
            lambda x: value, [(0., 1.)], dtype=np.float32, maxiter=1,
        )
        assert result.x.dtype == np.float32
        assert result.fun == (np.inf if np.isnan(value) else value)

    @pytest.mark.parametrize("dtype", [np.float16, np.int32, np.complex64])
    def test_unsupported_dtype(self, dtype):
        with pytest.raises(ValueError, match="dtype"):
            direct_new(lambda x: 0., [(0., 1.)], dtype=dtype)

    def test_single_precision_requires_opt_in(self):
        bounds = Bounds(np.array([0.], dtype=np.float32),
                        np.array([1.], dtype=np.float32))
        samples = []

        def fun(x):
            samples.append(x.copy())
            return np.sum(x*x)

        default = direct_new(fun, bounds, maxiter=5)
        explicit = direct_new(fun, bounds, dtype=np.float64, maxiter=5)
        assert all(x.dtype == np.float64 for x in samples)
        assert_array_equal(default.x.view(np.uint64), explicit.x.view(np.uint64))
        assert (default.fun, default.status, default.nfev, default.nit) == (
            explicit.fun, explicit.status, explicit.nfev, explicit.nit,
        )


class TestDirectNew:
    """Trace parity and implementation-specific regressions for direct_new."""

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    @pytest.mark.parametrize("value", [None, "bad"])
    def test_invalid_objective_returns(self, dtype, value):
        with pytest.raises(TypeError):
            direct_new(lambda x: value, [(0., 1.)], dtype=dtype, maxiter=1)

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_multiple_objective_values_match_legacy(self, dtype):
        with pytest.raises(ValueError):
            direct(lambda x: [1., 2.], [(0., 1.)], maxiter=1)
        with pytest.raises(ValueError):
            direct_new(lambda x: [1., 2.], [(0., 1.)], dtype=dtype, maxiter=1)

    @pytest.mark.parametrize("value", [[0.1], np.array([[0.1]])])
    def test_float64_array_like_objective_matches_legacy(self, value):
        legacy = direct(lambda x: value, [(0., 1.)], maxiter=1)
        result = direct_new(lambda x: value, [(0., 1.)], maxiter=1)
        assert result.fun == legacy.fun

    def test_objective_array_conversion_exception_is_propagated(self):
        error = RuntimeError("array conversion failed")

        class InvalidArray:
            def __array__(self, dtype=None, copy=None):
                raise error

        with pytest.raises(RuntimeError, match="array conversion failed") as exc:
            direct_new(lambda x: InvalidArray(), [(0., 1.)], maxiter=1)
        assert exc.value is error

    @pytest.mark.parametrize("mutation", ["objective", "callback"])
    @pytest.mark.parametrize("native_single", [False, True])
    def test_bounds_snapshot(self, mutation, native_single):
        from scipy.optimize._direct_new import minimize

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
                result = direct_new(fun, bounds, **options)
                point, value, nfev = result.x, result.fun, result.nfev
            assert changed == mutate
            return np.asarray(samples), point, value, nfev

        reference = run(False)
        actual = run(True)
        bits = np.uint32 if native_single else np.uint64
        assert_array_equal(actual[0].view(bits), reference[0].view(bits))
        assert_array_equal(actual[1].view(bits), reference[1].view(bits))
        assert actual[2:] == reference[2:]

    def test_maxfun_native_integer_limits(self):
        maximum = int(np.iinfo(np.intc).max)

        def fun(x):
            return 0.

        with pytest.raises(ValueError, match="maxfun must be > 0"):
            direct_new(fun, [(0., 1.)], maxfun=0)
        with pytest.raises(ValueError, match="maxfun is too large"):
            direct_new(fun, [(0., 1.)], maxfun=maximum + 1)
        result = direct_new(fun, [(0., 1.)], maxfun=maximum, maxiter=1)
        assert result.nfev == 3
        assert direct(fun, [(0., 1.)], maxfun=0, maxiter=1).nfev == 3

    def _assert_trace_matches_legacy(self, fun, bounds, *, locally_biased,
                                     **options):
        callback_counts = [[], []]
        legacy, new = [
            _capture_direct_trace(
                solver, fun, bounds, locally_biased=locally_biased, **options,
                callback_counts=counts,
            )
            for solver, counts in zip(("direct", "direct_new"), callback_counts)
        ]
        legacy_result, legacy_trace, legacy_callbacks = legacy
        new_result, new_trace, new_callbacks = new

        # C++ can continue past the legacy sample-storage capacity.
        storage_exhausted = legacy_result.status == -4
        collapsed_pairs = np.flatnonzero(np.all(
            legacy_trace[1::2].view(np.uint64)
            == legacy_trace[2::2].view(np.uint64), axis=1,
        ))
        precision_exhausted = len(collapsed_pairs) > 0
        if precision_exhausted:
            # Retirement changes selection only after a pair has collapsed.
            prefix = 1 + 2*collapsed_pairs[0]
            legacy_trace = legacy_trace[:prefix]
            new_trace = new_trace[:prefix]
            callback_prefix = np.count_nonzero(
                np.asarray(callback_counts[0]) <= prefix
            )
            legacy_callbacks = legacy_callbacks[:callback_prefix]
            new_callbacks = new_callbacks[:callback_prefix]
            assert callback_counts[0][:callback_prefix] == (
                callback_counts[1][:callback_prefix]
            )
        elif storage_exhausted:
            new_trace = new_trace[:len(legacy_trace)]
            new_callbacks = new_callbacks[:len(legacy_callbacks)]
        assert_array_equal(
            legacy_trace.view(np.uint64), new_trace.view(np.uint64),
        )
        assert_array_equal(
            legacy_callbacks.view(np.uint64), new_callbacks.view(np.uint64),
        )
        # Legacy may return a stale x on capacity errors.
        assert new_result.fun <= legacy_result.fun
        if precision_exhausted:
            assert new_result.fun == fun(new_result.x)
            assert new_result.status in (1, 2, 3, 4, 5, 6, -6)
        elif storage_exhausted:
            assert new_result.nfev > legacy_result.nfev
            assert new_result.nit >= legacy_result.nit
            assert new_result.status in (1, 2, 3, 4, 5, -6)
        else:
            assert (
                legacy_result.status, legacy_result.nfev, legacy_result.nit,
                legacy_result.success, legacy_result.message,
            ) == (
                new_result.status, new_result.nfev, new_result.nit,
                new_result.success, new_result.message,
            )
        return legacy_result, new_result

    def test_public_result_and_default_maxfun(self):
        bounds = [(-2., 3.)] * 2

        def fun(x):
            return float((x[0] - 0.2)**2 + (x[1] + 0.3)**2)

        result = direct_new(fun, bounds, vol_tol=0., len_tol=0.)
        expected = direct_new(
            fun, bounds, maxfun=2000, vol_tol=0., len_tol=0.,
        )

        assert isinstance(result, OptimizeResult)
        assert_array_equal(result.x.view(np.uint64), expected.x.view(np.uint64))
        assert (result.fun, result.status, result.success, result.message,
                result.nfev, result.nit) == (
            expected.fun, expected.status, expected.success, expected.message,
            expected.nfev, expected.nit,
        )

    @pytest.mark.parametrize(
        "maxdiv,maxiter,expected_nfev,expected_status",
        [
            (2, 3, 3, -6),
            (3, 3, 9, 2),
            (None, 10, 6561, -6),
            (5000, 10, 6561, -6),
            (6561, 10, 19683, 2),
        ],
    )
    def test_maxdiv(self, maxdiv, maxiter, expected_nfev, expected_status):
        options = {} if maxdiv is None else {"maxdiv": maxdiv}
        result = direct_new(
            lambda x: 0., [(0., 1.)],
            maxfun=100000, maxiter=maxiter, locally_biased=False,
            vol_tol=0., len_tol=0., **options,
        )

        assert result.status == expected_status
        assert result.nfev == expected_nfev
        assert not result.success

    @pytest.mark.parametrize("maxdiv", [0, -1])
    def test_maxdiv_nonpositive(self, maxdiv):
        with pytest.raises(ValueError, match="maxdiv must be positive"):
            direct_new(
                lambda x: 0., [(0., 1.)], maxdiv=maxdiv,
            )

    @pytest.mark.parametrize("maxdiv", [1.5, "string", (1, 2)])
    def test_maxdiv_wrong_type(self, maxdiv):
        with pytest.raises(ValueError, match="maxdiv must be of type int"):
            direct_new(lambda x: 0., [(0., 1.)], maxdiv=maxdiv)

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_precision_limit(self, locally_biased):
        samples = []
        callbacks = []
        upper = np.nextafter(1., np.inf)

        def fun(x):
            samples.append(x.copy())
            return -x[0]

        result = direct_new(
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

        result = direct_new(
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

        result = direct_new(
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
        result = direct_new(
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

        result = direct_new(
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

        result = direct_new(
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

        result = direct_new(
            fun, [(0.1, 0.3)],
            maxfun=100, maxiter=1, vol_tol=0., len_tol=0.,
        )

        assert_array_equal(
            result.x.view(np.uint64), samples[0].view(np.uint64),
        )

    @pytest.mark.parametrize("dimension", [1, 5])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_center_history(self, dimension, locally_biased):
        bounds = [(-2.3, 1.9)] * dimension

        def fun(x):
            return float((x[0] - 0.125)**2 + (x[-1] + 0.375)**2)

        self._assert_trace_matches_legacy(
            fun, bounds, locally_biased=locally_biased,
            maxfun=5000, maxiter=12,
        )

    @pytest.mark.parametrize("dimension", [63, 64, 65, 128, 130])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_high_dimensional_trace(self, dimension, locally_biased):
        bounds = [(-2., 3.)] * dimension

        def fun(x):
            return float(np.dot(x, x))

        legacy, new = self._assert_trace_matches_legacy(
            fun, bounds, maxfun=1000, maxiter=4,
            locally_biased=locally_biased,
        )
        assert new.fun == fun(new.x)
        assert legacy.fun == new.fun

    @pytest.mark.parametrize(
        "options",
        [
            pytest.param(
                {"maxfun": 1000000, "maxiter": 1000}, id="long-run",
            ),
            *[
                pytest.param({"maxfun": budget}, id=f"maxfun-{budget}")
                for budget in (1, 3, 20, 99, 250, 1000, 5000)
            ],
            *[
                pytest.param({"maxiter": limit}, id=f"maxiter-{limit}")
                for limit in (1, 2, 3, 7, 40)
            ],
            *[
                pytest.param({"len_tol": tol}, id=f"len-tol-{tol}")
                for tol in (1., 0.1, 1e-3)
            ],
            *[
                pytest.param({"vol_tol": tol}, id=f"vol-tol-{tol}")
                for tol in (1., 1e-3, 1e-8)
            ],
            pytest.param({"eps": 0.}, id="eps-zero"),
            pytest.param({"eps": 1e-2}, id="eps-large"),
            pytest.param(
                {"f_min": 0., "f_min_rtol": 0.1}, id="known-minimum",
            ),
            pytest.param(
                {"f_min": 0.1, "f_min_rtol": 0.1}, id="positive-target",
            ),
            pytest.param(
                {"f_min": -0.1, "f_min_rtol": 0.1}, id="negative-target",
            ),
            pytest.param(
                {"f_min": 1e6, "f_min_rtol": 0.}, id="target-reached",
            ),
            pytest.param(
                {"maxfun": 1, "len_tol": 1., "vol_tol": 1., "f_min": 1e6},
                id="competing-stops",
            ),
            pytest.param(
                {"maxfun": 1, "len_tol": 1., "f_min": 1e6},
                id="length-before-target",
            ),
            pytest.param(
                {"maxfun": 20, "maxiter": 3},
                id="competing-budgets",
            ),
            pytest.param(
                {"maxfun": 250, "len_tol": 0.1, "vol_tol": 1e-3,
                 "eps": 1e-2},
                id="combined-tolerances",
            ),
        ],
    )
    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize(
        "bounds,fun",
        [
            # Fixed sample of scalar objectives from SciPy's global-optimizer
            # tests; keeping the sample fixed makes trace coverage reproducible.
            pytest.param(
                [(-2., 3.), (-1., 4.)],
                lambda x: float((x[0] - 0.125)**2 + (x[1] + 0.375)**2),
                id="asymmetric-quadratic",
            ),
            pytest.param([(-2., 3.), (-1., 4.)], lambda x: 0., id="ties"),
            pytest.param(
                [(-2., 2.), (-1.5, 3.), (-1., 4.)],
                lambda x: float(np.dot(x, x)),
                id="sphere-3d",
            ),
            pytest.param(
                [(-2., 2.), (-1., 3.)],
                lambda x: float(np.cos(14.5*x[0] - 0.3)
                                + (x[1] + 0.2)*x[1]
                                + (x[0] + 0.2)*x[0]),
                id="basin-hopping-oscillatory",
            ),
            pytest.param(
                [(-5.12, 5.12)] * 2,
                lambda x: float(np.sum(
                    x**2 - 10*np.cos(2*np.pi*x) + 10)),
                id="dual-annealing-rastrigin",
            ),
            pytest.param(
                [(0., 60.)],
                lambda x: float((x[0] - 30)*np.sin(x[0])),
                id="shgo-sine",
            ),
            pytest.param(
                [(2., 50.), (0., 50.)],
                lambda x: float(0.01*x[0]**2 + x[1]**2),
                id="shgo-hs18",
            ),
            pytest.param(
                [(-10., 10.)] * 7, _shgo_hs11, id="shgo-hs11",
            ),
            pytest.param(
                [(-512., 512.)] * 2, _shgo_eggholder, id="shgo-eggholder",
            ),
            pytest.param(
                [(-4., 4.)] * 6, _shgo_lennard_jones,
                id="shgo-lennard-jones",
            ),
            pytest.param(
                [(0., 2.)] * 4,
                lambda x: float(np.sum((x - 0.5)**2)),
                id="shgo-four-dimensional-sphere",
            ),
            pytest.param(
                [(-10., 10.)] * 2, _shgo_table, id="shgo-table",
            ),
            pytest.param(
                [(-2., 2.), (-2., 2.)],
                lambda x: float(rosen(x)),
                id="differential-evolution-rosenbrock",
            ),
        ],
    )
    def test_full_trace_matches_legacy(self, locally_biased, bounds, fun,
                                      options):
        options = {
            "maxfun": 1000, "maxiter": 100, "vol_tol": 0., "len_tol": 0.,
            **options,
        }
        self._assert_trace_matches_legacy(
            fun, bounds, locally_biased=locally_biased, **options,
        )

    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize(
        "fun",
        [
            lambda x: float((x[0] - 0.125)**2 + (x[1] + 0.375)**2),
            lambda x: 0.0,
        ],
        ids=["asymmetric-quadratic", "ties"],
    )
    def test_evaluation_trace_is_deterministic(self, fun, locally_biased):
        bounds = [(-2.0, 3.0), (-1.0, 4.0)]
        first = _capture_direct_trace(
            "direct_new", fun, bounds, locally_biased=locally_biased,
        )
        second = _capture_direct_trace(
            "direct_new", fun, bounds, locally_biased=locally_biased,
        )

        first_result, first_evaluations, first_callbacks = first
        second_result, second_evaluations, second_callbacks = second
        assert_array_equal(
            first_evaluations.view(np.uint64),
            second_evaluations.view(np.uint64),
        )
        assert_array_equal(
            first_callbacks.view(np.uint64),
            second_callbacks.view(np.uint64),
        )
        assert_array_equal(
            first_result.x.view(np.uint64),
            second_result.x.view(np.uint64),
        )
        assert np.float64(first_result.fun).view(np.uint64) == \
            np.float64(second_result.fun).view(np.uint64)
        assert (first_result.status, first_result.nfev, first_result.nit) == (
            second_result.status, second_result.nfev, second_result.nit,
        )
        assert first_result.nfev == len(first_evaluations)

    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_concurrent_independent_solves(self, dtype):
        n_workers = 3
        bounds = Bounds([-2., -2.], [2., 2.])
        barrier = threading.Barrier(n_workers, timeout=30)

        def solve(i, synchronize):
            evaluations = []
            callbacks = []

            def fun(x):
                evaluations.append(x.copy())
                if synchronize and len(evaluations) == 1:
                    barrier.wait()
                return dtype(np.sum((x - dtype((i + 1) / 4))**2))

            def callback(x):
                callbacks.append((len(evaluations), x.copy()))

            result = direct_new(
                fun, bounds, dtype=dtype, maxfun=100, maxiter=10,
                vol_tol=0., len_tol=0., callback=callback,
            )
            return result, np.stack(evaluations), callbacks

        expected = [solve(i, False) for i in range(n_workers)]
        actual = _run_concurrent_barrier(n_workers, lambda i: solve(i, True))
        bits = np.uint32 if dtype is np.float32 else np.uint64
        for (reference, ref_trace, ref_callbacks), (
            result, trace, callbacks
        ) in zip(expected, actual):
            assert_array_equal(trace.view(bits), ref_trace.view(bits))
            assert_array_equal(result.x.view(bits), reference.x.view(bits))
            assert (result.fun, result.status, result.nfev, result.nit) == (
                reference.fun, reference.status, reference.nfev, reference.nit,
            )
            assert result.nfev == len(trace)
            assert [count for count, _ in callbacks] == [
                count for count, _ in ref_callbacks
            ]
            assert_array_equal(
                np.asarray([x for _, x in callbacks], dtype=dtype).view(bits),
                np.asarray([x for _, x in ref_callbacks], dtype=dtype).view(bits),
            )

    @pytest.mark.parametrize("mutate_inputs", [False, True])
    def test_evaluation_array_ownership(self, mutate_inputs):
        bounds = [(-2.3, 1.9)] * 5

        def objective(x):
            return float(np.dot(x, x))

        expected, evaluations, callbacks = _capture_direct_trace(
            "direct_new", objective, bounds, locally_biased=True,
        )
        retained_evaluations = []
        retained_callbacks = []

        def retain(x, retained):
            retained.append((x, x.copy()))
            if mutate_inputs:
                x.fill(np.nan)

        def fun(x):
            value = objective(x)
            retain(x, retained_evaluations)
            return value

        result = _run_direct(
            "direct_new", fun, bounds, locally_biased=True,
            maxfun=70, maxiter=6, vol_tol=0., len_tol=0.,
            callback=lambda x: retain(x, retained_callbacks),
        )

        for retained, trace in [(retained_evaluations, evaluations),
                                (retained_callbacks, callbacks)]:
            snapshots = np.stack([snapshot for _, snapshot in retained])
            assert_array_equal(snapshots.view(np.uint64), trace.view(np.uint64))
            for point, snapshot in retained:
                assert_array_equal(
                    point, np.full_like(snapshot, np.nan)
                    if mutate_inputs else snapshot,
                )
        assert_array_equal(result.x.view(np.uint64), expected.x.view(np.uint64))
        assert (result.fun, result.status, result.nfev, result.nit) == (
            expected.fun, expected.status, expected.nfev, expected.nit,
        )

    def test_callback_exception_is_propagated(self):
        error = RuntimeError("callback failed")

        def callback(x):
            raise error

        with pytest.raises(RuntimeError, match="callback failed") as excinfo:
            direct_new(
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
            direct_new(
                fun, [(-1., 1.)],
                maxfun=30, maxiter=5, vol_tol=0., len_tol=0.,
            )
        assert excinfo.value is error


@pytest.mark.parametrize("solver", ["direct", "direct_new"])
class TestDirect:
    """Shared accuracy, stopping, and input-validation tests for both solvers."""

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
    def test_direct(self, solver, locally_biased):
        res = _run_direct(
            solver, self.sphere, self.bounds_sphere,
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

        # test number of function evaluations. Original DIRECT overshoots by
        # up to 500 evaluations in last iteration
        assert res.nfev <= 1000 * (len(self.bounds_sphere) + 1)
        # test that number of function evaluations is correct
        assert res.nfev == self.fun_calls.c

        # test that number of iterations is below supplied maximum
        assert res.nit <= self.maxiter

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_objective_at_returned_point(self, solver, locally_biased):
        def objective(x):
            return (x[0] - 3.5)**2

        res = _run_direct(solver, objective, [(2., 5.)], f_min=0.,
                     locally_biased=locally_biased)

        assert res.success
        assert res.fun == objective(res.x)

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_direct_callback(self, solver, locally_biased):
        # test that callback does not change the result
        res = _run_direct(
            solver, self.sphere, self.bounds_sphere,
            locally_biased=locally_biased,
        )

        def callback(x):
            x = 2*x
            dummy = np.square(x)
            print("DIRECT minimization algorithm callback test")
            return dummy

        res_callback = _run_direct(
            solver, self.sphere, self.bounds_sphere,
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
    def test_exception(self, solver, locally_biased):
        bounds = 4*[(-10, 10)]
        with pytest.raises(ZeroDivisionError):
            _run_direct(
                solver, self.inv, bounds, locally_biased=locally_biased,
            )

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_nan(self, solver, locally_biased):
        bounds = 4*[(-10, 10)]
        _run_direct(
            solver, self.nan_fun, bounds, locally_biased=locally_biased,
        )

    @pytest.mark.parametrize("len_tol", [1e-3, 1e-4])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_len_tol(self, solver, len_tol, locally_biased):
        bounds = 4*[(-10., 10.)]
        res = _run_direct(
            solver, self.sphere, bounds, len_tol=len_tol, vol_tol=1e-30,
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
    def test_vol_tol(self, solver, vol_tol, locally_biased):
        bounds = 4*[(-10., 10.)]
        res = _run_direct(
            solver, self.sphere, bounds, vol_tol=vol_tol, len_tol=0.,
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
    def test_f_min(self, solver, f_min_rtol, locally_biased):
        # test that desired function value is reached within
        # relative tolerance of f_min_rtol
        f_min = 1.
        bounds = 4*[(-2., 10.)]
        res = _run_direct(
            solver, self.sphere, bounds, f_min=f_min,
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
    def test_f_circle_with_args(self, solver, locally_biased):
        bounds = 2*[(-2.0, 2.0)]

        res = _run_direct(
            solver, self.circle_with_args, bounds, args=(1, 1), maxfun=1250,
            locally_biased=locally_biased,
        )
        assert_allclose(res.x, np.array([1., 1.]), rtol=1e-5)

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_failure_maxfun(self, solver, locally_biased):
        # test that if optimization runs for the maximal number of
        # evaluations, success = False is returned

        maxfun = 100
        result = _run_direct(
            solver, self.styblinski_tang, self.bounds_stylinski_tang,
            maxfun=maxfun, locally_biased=locally_biased,
        )
        assert result.success is False
        assert result.status == 1
        assert result.nfev >= maxfun
        message = ("Number of function evaluations done is "
                   f"larger than maxfun={maxfun}")
        assert result.message == message

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_failure_maxiter(self, solver, locally_biased):
        # test that if optimization runs for the maximal number of
        # iterations, success = False is returned

        maxiter = 10
        result = _run_direct(
            solver, self.styblinski_tang, self.bounds_stylinski_tang,
            maxiter=maxiter, locally_biased=locally_biased,
        )
        assert result.success is False
        assert result.status == 2
        assert result.nit >= maxiter
        message = f"Number of iterations is larger than maxiter={maxiter}"
        assert result.message == message

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_bounds_variants(self, solver, locally_biased):
        # test that new and old bounds yield same result

        lb = [-6., 1., -5.]
        ub = [-1., 3., 5.]
        x_opt = np.array([-1., 1., 0.])
        bounds_old = list(zip(lb, ub))
        bounds_new = Bounds(lb, ub)

        res_old_bounds = _run_direct(
            solver, self.sphere, bounds_old, locally_biased=locally_biased,
        )
        res_new_bounds = _run_direct(
            solver, self.sphere, bounds_new, locally_biased=locally_biased,
        )

        assert res_new_bounds.nfev == res_old_bounds.nfev
        assert res_new_bounds.message == res_old_bounds.message
        assert res_new_bounds.success == res_old_bounds.success
        assert res_new_bounds.nit == res_old_bounds.nit
        assert_allclose(res_new_bounds.x, res_old_bounds.x)
        assert_allclose(res_new_bounds.x, x_opt, rtol=1e-2)

    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("eps", [1e-5, 1e-4, 1e-3])
    def test_epsilon(self, solver, eps, locally_biased):
        result = _run_direct(
            solver, self.styblinski_tang, self.bounds_stylinski_tang,
            eps=eps, vol_tol=1e-6, locally_biased=locally_biased,
        )
        assert result.status == 4
        assert result.success

    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_inf_fun(self, solver, locally_biased):
        # test that an objective value of infinity does not crash DIRECT
        bounds = [(-5., 5.)] * 2
        result = _run_direct(
            solver, self.inf_fun, bounds, locally_biased=locally_biased,
        )
        assert result is not None

    @pytest.mark.parametrize("len_tol", [-1, 2])
    def test_len_tol_validation(self, solver, len_tol):
        error_msg = "len_tol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                len_tol=len_tol,
            )

    @pytest.mark.parametrize("vol_tol", [-1, 2])
    def test_vol_tol_validation(self, solver, vol_tol):
        error_msg = "vol_tol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                vol_tol=vol_tol,
            )

    @pytest.mark.parametrize("f_min_rtol", [-1, 2])
    def test_fmin_rtol_validation(self, solver, f_min_rtol):
        error_msg = "f_min_rtol must be between 0 and 1."
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                f_min_rtol=f_min_rtol, f_min=0.,
            )

    @pytest.mark.parametrize("maxfun", [1.5, "string", (1, 2)])
    def test_maxfun_wrong_type(self, solver, maxfun):
        error_msg = "maxfun must be of type int."
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                maxfun=maxfun,
            )

    @pytest.mark.parametrize("maxiter", [1.5, "string", (1, 2)])
    def test_maxiter_wrong_type(self, solver, maxiter):
        error_msg = "maxiter must be of type int."
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                maxiter=maxiter,
            )

    def test_negative_maxiter(self, solver):
        error_msg = "maxiter must be > 0."
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                maxiter=-1,
            )

    def test_negative_maxfun(self, solver):
        error_msg = "maxfun must be > 0."
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                maxfun=-1,
            )

    @pytest.mark.parametrize("bounds", ["bounds", 2., 0])
    def test_invalid_bounds_type(self, solver, bounds):
        error_msg = ("bounds must be a sequence or "
                     "instance of Bounds class")
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(solver, self.styblinski_tang, bounds)

    @pytest.mark.parametrize("bounds",
                             [Bounds([-1., -1], [-2, 1]),
                              Bounds([-np.nan, -1], [-2, np.nan]),
                              ]
                             )
    def test_incorrect_bounds(self, solver, bounds):
        error_msg = 'Bounds are not consistent min < max'
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(solver, self.styblinski_tang, bounds)

    def test_inf_bounds(self, solver):
        error_msg = 'Bounds must not be inf.'
        bounds = Bounds([-np.inf, -1], [-2, np.inf])
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(solver, self.styblinski_tang, bounds)

    def test_empty_bounds(self, solver):
        # gh-25086: empty Bounds() is invalid. This is checked at
        # Bounds() init time, but the C kernel has an additional
        # defense-in-depth check, which we exercise here.
        bounds = Bounds([-1.0], [1.0])
        bounds.lb = []
        bounds.ub = []
        error_msg = "DIRECT requires at least one dimension, got 0"
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(solver, self.styblinski_tang, bounds)

    @pytest.mark.parametrize("locally_biased", ["bias", [0, 0], 2.])
    def test_locally_biased_validation(self, solver, locally_biased):
        error_msg = 'locally_biased must be True or False.'
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                locally_biased=locally_biased,
            )


@pytest.mark.parametrize("solver", ["direct", "direct_new"])
def test_direct_rejects_ineligible_rectangles(solver):
    def objective(x):
        return (x[0] - 0.45)**2 + (x[1] - 0.6)**2

    result = _run_direct(
        solver, objective, [(0, 1), (0, 1)], locally_biased=False, maxfun=100,
    )
    assert result.nfev <= 101
    assert result.fun < 1e-6


@pytest.mark.xslow
@pytest.mark.parametrize("locally_biased", [True, False])
def test_direct_no_segmentation_fault(locally_biased):
    # Exercise the legacy memory cap with an excessive evaluation budget.
    bounds = [(-5., 20.)] * 100
    result = direct(
        lambda x: np.square(x).sum(), bounds, maxfun=10000000,
        maxiter=1000000, locally_biased=locally_biased,
    )
    assert result is not None

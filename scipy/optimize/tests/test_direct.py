"""
Unit test for DIRECT optimization algorithm.
"""
from numpy.testing import (assert_allclose,
                           assert_array_equal,
                           assert_array_less)
import pytest
import numpy as np
from scipy.optimize import direct, Bounds, rosen
from scipy.optimize import _direct_new
from scipy.optimize._optimize import OptimizeResult
import threading


def _run_direct(solver, fun, bounds, **kwargs):
    if solver == "direct":
        return direct(fun, bounds, **kwargs)

    if isinstance(bounds, Bounds):
        lower = np.asarray(bounds.lb)
        upper = np.asarray(bounds.ub)
    else:
        bounds = np.asarray(bounds)
        lower, upper = bounds[:, 0], bounds[:, 1]

    kwargs.setdefault("maxfun", 1000 * lower.size)
    result = _direct_new.minimize(fun, lower, upper, **kwargs)
    return OptimizeResult(**result)


def _capture_direct_trace(solver, fun, bounds, *, locally_biased, **options):
    evaluations = []
    callbacks = []

    def traced_fun(x):
        evaluations.append(np.array(x, dtype=np.float64, copy=True))
        return fun(x)

    def traced_callback(x):
        callbacks.append(np.array(x, dtype=np.float64, copy=True))

    result = _run_direct(
        solver, traced_fun, bounds, locally_biased=locally_biased,
        **{"maxfun": 70, "maxiter": 6, "vol_tol": 0, "len_tol": 0, **options},
        callback=traced_callback,
    )
    return result, np.stack(evaluations), np.stack(callbacks)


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


class TestDIRECTNew:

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
        result = _direct_new.minimize(
            lambda x: 0., np.array([0.]), np.array([1.]),
            maxfun=100000, maxiter=maxiter, locally_biased=False,
            vol_tol=0., len_tol=0., **options,
        )

        assert result["status"] == expected_status
        assert result["nfev"] == expected_nfev
        assert not result["success"]

    @pytest.mark.parametrize("maxdiv", [0, -1])
    def test_maxdiv_nonpositive(self, maxdiv):
        with pytest.raises(ValueError, match="maxdiv must be positive"):
            _direct_new.minimize(
                lambda x: 0., np.array([0.]), np.array([1.]), maxdiv=maxdiv,
            )

    @pytest.mark.parametrize("target,maxiter", [(0.2, 1), (0.28, 8)])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_returns_best_sampled_point(self, target, maxiter, locally_biased):
        samples = []

        def fun(x):
            value = float((x[0] - target)**2)
            samples.append((x.copy(), value))
            return value

        result = _direct_new.minimize(
            fun, np.array([0.1]), np.array([0.3]),
            maxfun=1000, maxiter=maxiter, vol_tol=0., len_tol=0.,
            locally_biased=locally_biased,
        )

        best_x, best_fun = min(samples, key=lambda sample: sample[1])
        assert_array_equal(result["x"].view(np.uint64), best_x.view(np.uint64))
        assert result["fun"] == best_fun
        assert result["fun"] == float((result["x"][0] - target)**2)
        assert result["nfev"] == len(samples)

    @pytest.mark.parametrize("value", [np.nan, np.inf])
    def test_returns_initial_sampled_point_for_nonfinite(self, value):
        samples = []

        def fun(x):
            samples.append(x.copy())
            return value

        result = _direct_new.minimize(
            fun, np.array([0.1]), np.array([0.3]),
            maxfun=100, maxiter=1, vol_tol=0., len_tol=0.,
        )

        assert_array_equal(
            result["x"].view(np.uint64), samples[0].view(np.uint64),
        )

    @pytest.mark.parametrize("dimension", [1, 5])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_center_history(self, dimension, locally_biased):
        bounds = [(-2.3, 1.9)] * dimension

        def fun(x):
            return float((x[0] - 0.125)**2 + (x[-1] + 0.375)**2)

        legacy, new = [
            _capture_direct_trace(
                solver, fun, bounds, locally_biased=locally_biased,
                maxfun=5000, maxiter=12,
            )
            for solver in ("direct", "direct_new")
        ]
        for expected, actual in zip(legacy[1:], new[1:]):
            assert_array_equal(expected.view(np.uint64), actual.view(np.uint64))
        assert (legacy[0].status, legacy[0].nfev, legacy[0].nit) == (
            new[0].status, new[0].nfev, new[0].nit,
        )
        assert new[0].fun <= legacy[0].fun

    @pytest.mark.parametrize("dimension", [63, 64, 65, 128, 130])
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_high_dimensional_trace(self, dimension, locally_biased):
        bounds = [(-2., 3.)] * dimension
        traces = []
        results = []
        for solver in ("direct", "direct_new"):
            trace = []

            def fun(x):
                trace.append(x.copy())
                return float(np.dot(x, x))

            results.append(_run_direct(
                solver, fun, bounds, maxfun=1000, maxiter=4,
                vol_tol=0., len_tol=0., locally_biased=locally_biased,
            ))
            traces.append(np.asarray(trace))

        assert_array_equal(
            traces[0].view(np.uint64), traces[1].view(np.uint64),
        )
        assert (results[0].status, results[0].nfev, results[0].nit) == (
            results[1].status, results[1].nfev, results[1].nit,
        )
        assert results[1].fun == float(np.dot(results[1].x, results[1].x))
        assert results[0].fun == results[1].fun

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
        lower = np.array([bound[0] for bound in bounds])
        upper = np.array([bound[1] for bound in bounds])
        legacy_trace = []
        new_trace = []
        legacy_callbacks = []
        new_callbacks = []

        def legacy_fun(x):
            legacy_trace.append(np.array(x, dtype=np.float64, copy=True))
            return fun(x)

        def new_fun(x):
            new_trace.append(np.array(x, dtype=np.float64, copy=True))
            return fun(x)

        legacy_result = direct(
            legacy_fun, bounds, **options, locally_biased=locally_biased,
            callback=lambda x: legacy_callbacks.append(
                np.array(x, dtype=np.float64, copy=True)),
        )
        new_result = _direct_new.minimize(
            new_fun, lower, upper, **options, locally_biased=locally_biased,
            callback=lambda x: new_callbacks.append(
                np.array(x, dtype=np.float64, copy=True)),
        )

        # C++ can continue past the legacy sample-storage capacity.
        storage_exhausted = legacy_result.status == -4
        compared_trace = (new_trace[:len(legacy_trace)]
                          if storage_exhausted else new_trace)
        compared_callbacks = (new_callbacks[:len(legacy_callbacks)]
                              if storage_exhausted else new_callbacks)
        assert_array_equal(
            np.stack(legacy_trace).view(np.uint64),
            np.stack(compared_trace).view(np.uint64),
        )
        assert_array_equal(
            np.asarray(legacy_callbacks).view(np.uint64),
            np.asarray(compared_callbacks).view(np.uint64),
        )
        # The legacy implementation may return a stale x on capacity errors.
        assert new_result["fun"] <= legacy_result.fun
        if storage_exhausted:
            assert new_result["nfev"] > legacy_result.nfev
            assert new_result["nit"] >= legacy_result.nit
            assert new_result["status"] in (1, 2, 3, 4, 5, -6)
            return
        assert (
            legacy_result.status, legacy_result.nfev, legacy_result.nit,
            legacy_result.success, legacy_result.message,
        ) == (
            new_result["status"], new_result["nfev"], new_result["nit"],
            new_result["success"], new_result["message"],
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

    def test_minimize_and_callback(self):
        callback_points = []

        def fun(x):
            return float((x[0] - 0.2)**2 + (x[1] + 0.3)**2)

        result = _direct_new.minimize(
            fun, np.array([-1., -1.]), np.array([1., 1.]),
            maxfun=100, maxiter=20, vol_tol=0., len_tol=0.,
            callback=lambda x: callback_points.append(x.copy()),
        )

        assert_allclose(result["x"], [0.2, -0.3], atol=1e-3)
        assert result["fun"] < 1e-6
        assert result["nfev"] > 0
        assert result["nit"] == len(callback_points) + 2
        assert all(point.shape == (2,) for point in callback_points)

    def test_callback_exception_is_propagated(self):
        error = RuntimeError("callback failed")

        def callback(x):
            raise error

        with pytest.raises(RuntimeError, match="callback failed") as excinfo:
            _direct_new.minimize(
                lambda x: float(np.dot(x, x)),
                np.array([-1.]), np.array([1.]),
                maxfun=30, maxiter=5, vol_tol=0., len_tol=0.,
                callback=callback,
            )
        assert excinfo.value is error

    def test_objective_exception_is_propagated(self):
        error = ZeroDivisionError("objective failed")

        def fun(x):
            raise error

        with pytest.raises(ZeroDivisionError, match="objective failed") as excinfo:
            _direct_new.minimize(
                fun, np.array([-1.]), np.array([1.]),
                maxfun=30, maxiter=5, vol_tol=0., len_tol=0.,
            )
        assert excinfo.value is error


class TestDIRECT:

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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize(
        "fun",
        [
            lambda x: float((x[0] - 0.125)**2 + (x[1] + 0.375)**2),
            lambda x: 0.0,
        ],
        ids=["asymmetric-quadratic", "ties"],
    )
    def test_direct_evaluation_trace_is_deterministic(self, solver, fun,
                                                      locally_biased):
        bounds = [(-2.0, 3.0), (-1.0, 4.0)]
        first = _capture_direct_trace(
            solver, fun, bounds, locally_biased=locally_biased,
        )
        second = _capture_direct_trace(
            solver, fun, bounds, locally_biased=locally_biased,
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

    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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

        assert_allclose(res.x, res_callback.x)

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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    def test_exception(self, solver, locally_biased):
        bounds = 4*[(-10, 10)]
        with pytest.raises(ZeroDivisionError):
            _run_direct(
                solver, self.inv, bounds, locally_biased=locally_biased,
            )

    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    def test_nan(self, solver, locally_biased):
        bounds = 4*[(-10, 10)]
        _run_direct(
            solver, self.nan_fun, bounds, locally_biased=locally_biased,
        )

    @pytest.mark.parametrize("len_tol", [1e-3, 1e-4])
    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    def test_f_circle_with_args(self, solver, locally_biased):
        bounds = 2*[(-2.0, 2.0)]

        res = _run_direct(
            solver, self.circle_with_args, bounds, args=(1, 1), maxfun=1250,
            locally_biased=locally_biased,
        )
        assert_allclose(res.x, np.array([1., 1.]), rtol=1e-5)

    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    def test_epsilon(self, solver, eps, locally_biased):
        result = _run_direct(
            solver, self.styblinski_tang, self.bounds_stylinski_tang,
            eps=eps, vol_tol=1e-6, locally_biased=locally_biased,
        )
        assert result.status == 4
        assert result.success

    @pytest.mark.xslow
    @pytest.mark.parametrize("locally_biased", [True, False])
    def test_no_segmentation_fault(self, locally_biased):
        # test that an excessive number of function evaluations
        # does not result in segmentation fault
        bounds = [(-5., 20.)] * 100
        result = direct(self.sphere, bounds, maxfun=10000000,
                        maxiter=1000000, locally_biased=locally_biased)
        assert result is not None

    @pytest.mark.parametrize("locally_biased", [True, False])
    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    def test_inf_fun(self, solver, locally_biased):
        # test that an objective value of infinity does not crash DIRECT
        bounds = [(-5., 5.)] * 2
        result = _run_direct(
            solver, self.inf_fun, bounds, locally_biased=locally_biased,
        )
        assert result is not None

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize("len_tol", [-1, 2])
    def test_len_tol_validation(self, solver, len_tol):
        error_msg = ("len_tol must be between 0 and 1."
                     if solver == "direct" else "invalid DIRECT tolerance")
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                len_tol=len_tol,
            )

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize("vol_tol", [-1, 2])
    def test_vol_tol_validation(self, solver, vol_tol):
        error_msg = ("vol_tol must be between 0 and 1."
                     if solver == "direct" else "invalid DIRECT tolerance")
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                vol_tol=vol_tol,
            )

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize("f_min_rtol", [-1, 2])
    def test_fmin_rtol_validation(self, solver, f_min_rtol):
        error_msg = ("f_min_rtol must be between 0 and 1."
                     if solver == "direct" else "invalid DIRECT tolerance")
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                f_min_rtol=f_min_rtol, f_min=0.,
            )

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize("maxfun", [1.5, "string", (1, 2)])
    def test_maxfun_wrong_type(self, solver, maxfun):
        error_msg = "maxfun must be of type int."
        if solver == "direct":
            with pytest.raises(ValueError, match=error_msg):
                _run_direct(
                    solver, self.styblinski_tang, self.bounds_stylinski_tang,
                    maxfun=maxfun,
                )
        else:
            with pytest.raises(TypeError):
                _run_direct(
                    solver, self.styblinski_tang, self.bounds_stylinski_tang,
                    maxfun=maxfun,
                )

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize("maxiter", [1.5, "string", (1, 2)])
    def test_maxiter_wrong_type(self, solver, maxiter):
        error_msg = "maxiter must be of type int."
        if solver == "direct":
            with pytest.raises(ValueError, match=error_msg):
                _run_direct(
                    solver, self.styblinski_tang, self.bounds_stylinski_tang,
                    maxiter=maxiter,
                )
        else:
            with pytest.raises(TypeError):
                _run_direct(
                    solver, self.styblinski_tang, self.bounds_stylinski_tang,
                    maxiter=maxiter,
                )

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    def test_negative_maxiter(self, solver):
        error_msg = ("maxiter must be > 0."
                     if solver == "direct"
                     else "maxfun and maxiter must be positive")
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                maxiter=-1,
            )

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    def test_negative_maxfun(self, solver):
        error_msg = ("maxfun must be > 0."
                     if solver == "direct"
                     else "maxfun and maxiter must be positive")
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                maxfun=-1,
            )

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize("bounds", ["bounds", 2., 0])
    def test_invalid_bounds_type(self, solver, bounds):
        error_msg = ("bounds must be a sequence or "
                     "instance of Bounds class")
        if solver == "direct":
            with pytest.raises(ValueError, match=error_msg):
                direct(self.styblinski_tang, bounds)
        else:
            with pytest.raises((TypeError, ValueError)):
                _direct_new.minimize(self.styblinski_tang, bounds, bounds)

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize("bounds",
                             [Bounds([-1., -1], [-2, 1]),
                              Bounds([-np.nan, -1], [-2, np.nan]),
                              ]
                             )
    def test_incorrect_bounds(self, solver, bounds):
        error_msg = ('Bounds are not consistent min < max'
                     if solver == "direct"
                     else "bounds must be finite and satisfy lower < upper")
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(solver, self.styblinski_tang, bounds)

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    def test_inf_bounds(self, solver):
        error_msg = ('Bounds must not be inf.'
                     if solver == "direct"
                     else "bounds must be finite and satisfy lower < upper")
        bounds = Bounds([-np.inf, -1], [-2, np.inf])
        with pytest.raises(ValueError, match=error_msg):
            _run_direct(solver, self.styblinski_tang, bounds)

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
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

    @pytest.mark.parametrize("solver", ["direct", "direct_new"])
    @pytest.mark.parametrize("locally_biased", ["bias", [0, 0], 2.])
    def test_locally_biased_validation(self, solver, locally_biased):
        error_msg = 'locally_biased must be True or False.'
        with pytest.raises(ValueError, match=error_msg):
            direct(self.styblinski_tang, self.bounds_stylinski_tang,
                   locally_biased=locally_biased)


def test_direct_rejects_ineligible_rectangles():
    def objective(x):
        return (x[0] - 0.45)**2 + (x[1] - 0.6)**2

    result = direct(objective, [(0, 1), (0, 1)], locally_biased=False, maxfun=100)
    assert result.nfev <= 101
    assert result.fun < 1e-6
            _run_direct(
                solver, self.styblinski_tang, self.bounds_stylinski_tang,
                locally_biased=locally_biased,
            )

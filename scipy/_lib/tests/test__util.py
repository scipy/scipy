from multiprocessing import Pool
from multiprocessing.pool import Pool as PWL
import re
import copy
import math
import pickle
import functools
from fractions import Fraction

import numpy as np
from numpy.testing import assert_equal, assert_
import pytest
from pytest import raises as assert_raises

from scipy._lib._array_api import (
    xp_assert_equal, make_xp_test_case, xp_isscalar, array_namespace, is_numpy
)
from scipy._lib._testutils import IS_WASM
from scipy._lib._util import (check_random_state, MapWrapper,
                              getfullargspec_no_self, FullArgSpec,
                              rng_integers, _validate_int, _rename_parameter,
                              _contains_nan, _workers_wrapper,
                              _item_for_scalar_function, _ScalarFunctionWrapper,
                              get_pickle_state, set_pickle_state,
                              _transition_to_rng)
import scipy._external.array_api_extra as xpx
from scipy._external.array_api_extra.testing import lazy_xp_function
from scipy import cluster, interpolate, linalg, optimize, sparse, spatial, stats
from scipy.sparse.linalg import svds


lazy_xp_function(_contains_nan)


def test_check_random_state():
    # If seed is None, return the RandomState singleton used by np.random.
    # If seed is an int, return a new RandomState instance seeded with seed.
    # If seed is already a RandomState instance, return it.
    # Otherwise raise ValueError.
    rsi = check_random_state(1)
    assert_equal(type(rsi), np.random.RandomState)
    rsi = check_random_state(rsi)
    assert_equal(type(rsi), np.random.RandomState)
    rsi = check_random_state(None)
    assert_equal(type(rsi), np.random.RandomState)
    assert_raises(ValueError, check_random_state, 'a')
    rg = np.random.Generator(np.random.PCG64())
    rsi = check_random_state(rg)
    assert_equal(type(rsi), np.random.Generator)


def test_getfullargspec_no_self():
    p = MapWrapper(1)
    argspec = getfullargspec_no_self(p.__init__)
    assert_equal(argspec, FullArgSpec(['pool'], None, None, (1,), [],
                                      None, {}))
    argspec = getfullargspec_no_self(p.__call__)
    assert_equal(argspec, FullArgSpec(['func', 'iterable'], None, None, None,
                                      [], None, {}))

    class _rv_generic:
        def _rvs(self, a, b=2, c=3, *args, size=None, **kwargs):
            return None

    rv_obj = _rv_generic()
    argspec = getfullargspec_no_self(rv_obj._rvs)
    assert_equal(argspec, FullArgSpec(['a', 'b', 'c'], 'args', 'kwargs',
                                      (2, 3), ['size'], {'size': None}, {}))


def test_mapwrapper_serial():
    in_arg = np.arange(10.)
    out_arg = np.sin(in_arg)

    p = MapWrapper(1)
    assert_(p._mapfunc is map)
    assert_(p.pool is None)
    assert_(p._own_pool is False)
    out = list(p(np.sin, in_arg))
    assert_equal(out, out_arg)

    with assert_raises(RuntimeError):
        p = MapWrapper(0)


@pytest.mark.xfail(IS_WASM, reason="cannot create process pool in Pyodide/WASM")
def test_pool():
    with Pool(2) as p:
        p.map(math.sin, [1, 2, 3, 4])


@pytest.mark.xfail(IS_WASM, reason="cannot create process pool in Pyodide/WASM")
def test_mapwrapper_parallel():
    in_arg = np.arange(10.)
    out_arg = np.sin(in_arg)

    with MapWrapper(2) as p:
        out = p(np.sin, in_arg)
        assert_equal(list(out), out_arg)

        assert_(p._own_pool is True)
        assert_(isinstance(p.pool, PWL))
        assert_(p._mapfunc is not None)

    # the context manager should've closed the internal pool
    # check that it has by asking it to calculate again.
    with assert_raises(Exception) as excinfo:
        p(np.sin, in_arg)

    assert_(excinfo.type is ValueError)

    # can also set a PoolWrapper up with a map-like callable instance
    with Pool(2) as p:
        q = MapWrapper(p.map)

        assert_(q._own_pool is False)
        q.close()

        # closing the PoolWrapper shouldn't close the internal pool
        # because it didn't create it
        out = p.map(np.sin, in_arg)
        assert_equal(list(out), out_arg)


@_workers_wrapper
def user_of_workers(x, b=1, workers=None):
    assert workers is not None
    assert isinstance(workers, MapWrapper)
    return np.array(list(workers(np.sin, x * b)))


@pytest.mark.xfail(IS_WASM, reason="cannot create process pool in Pyodide/WASM")
def test__workers_wrapper():
    arr = np.linspace(0, np.pi)
    req = np.sin(arr * 2.0)

    with Pool(2) as p:
        v = user_of_workers(arr, workers=p.map, b=2)
        assert_equal(v, req)

    v = user_of_workers(arr, workers=None, b=2)
    assert_equal(v, req)

    v = user_of_workers(arr, workers=2, b=2)
    assert_equal(v, req)

    # assess if decorator works with partial functions
    part_f = functools.partial(user_of_workers, b=2)
    assert_equal(part_f(arr), req)

    with Pool(2) as p:
        part_f = functools.partial(user_of_workers, b=2, workers=p.map)
        assert_equal(part_f(arr), req)


@make_xp_test_case(_item_for_scalar_function)
class TestItemForScalarFunction:
    @pytest.mark.parametrize("dtype", ["float64", "float32", "int64", "bool"])
    @pytest.mark.parametrize("shape", [(), (1,)])
    def test_array(self, dtype, shape, xp):
        # extract a scalar / 0-D array from a size-1 array, preserving dtype
        dtype = getattr(xp, dtype)
        x = xp.ones(shape, dtype=dtype)
        y = _item_for_scalar_function(x, xp=xp)
        assert xp_isscalar(y)
        assert y.dtype == dtype
        if not is_numpy(xp):
            assert type(y) is type(x)

    @pytest.mark.parametrize("shape", [(0,), (2,), (1, 2)])
    def test_wrong_size(self, shape, xp):
        with pytest.raises(ValueError, match="single value"):
            _item_for_scalar_function(xp.ones(shape), xp=xp)

    @pytest.mark.parametrize("shape", [(1, 1), (1, 1, 1)])
    def test_multidimensional(self, shape, xp):
        x = xp.ones(shape)
        if is_numpy(xp):
            with pytest.warns(DeprecationWarning, match="more than one dimension"):
                y = _item_for_scalar_function(x, xp=xp)
            assert y == 1.0
        else:
            with pytest.raises(ValueError, match="at most one dimension"):
                _item_for_scalar_function(x, xp=xp)

    def test_other_namespace(self, xp):
        # an array of another non-NumPy namespace is rejected too
        other = pytest.importorskip("array_api_strict")
        if is_numpy(xp) or xp is other:
            pytest.skip("needs a non-NumPy namespace other than array_api_strict")
        with pytest.raises(TypeError, match="same type as its input"):
            _item_for_scalar_function(other.asarray(1.0), xp=xp)

    @pytest.mark.parametrize("x", [1.0, 1, True, 1.0 + 0j])
    def test_python_scalar(self, x, xp):
        # Python scalars are returned unchanged for every namespace, and the
        # caller converts them with the problem's dtype and device
        y = _item_for_scalar_function(x, xp=xp)
        assert y == x
        assert type(y) is type(x)

    @pytest.mark.parametrize(
        "x", [np.float32(1.0), [1.0], (1.0,), [np.array(1.0)], np.array(1.0)]
    )
    def test_not_an_array(self, x, xp):
        # array-likes, NumPy scalars and NumPy arrays are accepted for NumPy only
        if is_numpy(xp):
            y = _item_for_scalar_function(x, xp=xp)
            assert y == 1.0
            assert np.isscalar(y)
        else:
            with pytest.raises(TypeError, match="same type as its input"):
                _item_for_scalar_function(x, xp=xp)

    @pytest.mark.parametrize("x", [[[1.0]], [[np.array(1.0)]]])
    def test_nested_sequence_deprecated(self, x):
        with pytest.warns(DeprecationWarning, match="more than one dimension"):
            assert _item_for_scalar_function(x, xp=np) == 1.0

    def test_legacy_numpy_return_types(self):
        # behaviour from before gh-25606 is preserved for NumPy
        f = functools.partial(_item_for_scalar_function, xp=np)
        assert type(f(1.0)) is float
        assert type(f(np.float32(1.0))) is np.float32
        assert type(f(np.array(1.0, dtype=np.float32))) is np.float32
        assert type(f(np.array([1], dtype=np.int64))) is np.int64
        assert type(f([1])) is np.float64
        assert type(f([np.float32(1.0)])) is np.float64
        with pytest.raises(ValueError, match="single value"):
            f([1.0, 2.0])
        with pytest.raises(ValueError, match="single value"):
            f([])


def test__item_for_scalar_function_xp_required():
    with pytest.raises(TypeError, match="xp"):
        _item_for_scalar_function(1.0)


@pytest.mark.uses_xp_capabilities(False)
def test_scalar_function_wrapper_copies_x(xp):
    # the objective gets a copy of `x` in the problem's namespace
    seen = []

    def f(x):
        seen.append(x)
        return x[0]

    x = xp.asarray([1.0, 2.0])
    wrapper = _ScalarFunctionWrapper(f, xp=xp)
    fx = wrapper(x)
    assert seen[0] is not x
    assert array_namespace(seen[0]) == array_namespace(x)
    xp_assert_equal(seen[0], x)
    assert fx == 1.0
    assert wrapper.nfev == 1


@pytest.mark.uses_xp_capabilities(False)
def test_scalar_function_wrapper_pickle(xp):
    # Modules can't be pickled, so the namespace is recovered on unpickling
    wrapper = _ScalarFunctionWrapper(math.fsum, xp=xp)
    wrapper.nfev = 3
    unpickled = pickle.loads(pickle.dumps(wrapper))
    assert unpickled._xp == array_namespace(xp.empty(0))
    assert unpickled.nfev == 3
    assert unpickled.f is math.fsum


def test_scalar_function_wrapper_pickle_default():
    wrapper = pickle.loads(pickle.dumps(_ScalarFunctionWrapper(optimize.rosen)))
    assert wrapper(np.ones(3)) == 0.0
    assert wrapper.nfev == 1


def test_rng_integers():
    rng = np.random.RandomState()

    # test that numbers are inclusive of high point
    arr = rng_integers(rng, low=2, high=5, size=100, endpoint=True)
    assert np.max(arr) == 5
    assert np.min(arr) == 2
    assert arr.shape == (100, )

    # test that numbers are inclusive of high point
    arr = rng_integers(rng, low=5, size=100, endpoint=True)
    assert np.max(arr) == 5
    assert np.min(arr) == 0
    assert arr.shape == (100, )

    # test that numbers are exclusive of high point
    arr = rng_integers(rng, low=2, high=5, size=100, endpoint=False)
    assert np.max(arr) == 4
    assert np.min(arr) == 2
    assert arr.shape == (100, )

    # test that numbers are exclusive of high point
    arr = rng_integers(rng, low=5, size=100, endpoint=False)
    assert np.max(arr) == 4
    assert np.min(arr) == 0
    assert arr.shape == (100, )

    # now try with np.random.Generator
    try:
        rng = np.random.default_rng()
    except AttributeError:
        return

    # test that numbers are inclusive of high point
    arr = rng_integers(rng, low=2, high=5, size=100, endpoint=True)
    assert np.max(arr) == 5
    assert np.min(arr) == 2
    assert arr.shape == (100, )

    # test that numbers are inclusive of high point
    arr = rng_integers(rng, low=5, size=100, endpoint=True)
    assert np.max(arr) == 5
    assert np.min(arr) == 0
    assert arr.shape == (100, )

    # test that numbers are exclusive of high point
    arr = rng_integers(rng, low=2, high=5, size=100, endpoint=False)
    assert np.max(arr) == 4
    assert np.min(arr) == 2
    assert arr.shape == (100, )

    # test that numbers are exclusive of high point
    arr = rng_integers(rng, low=5, size=100, endpoint=False)
    assert np.max(arr) == 4
    assert np.min(arr) == 0
    assert arr.shape == (100, )


class TestValidateInt:

    @pytest.mark.parametrize('n', [4, np.uint8(4), np.int16(4), np.array(4)])
    def test_validate_int(self, n):
        n = _validate_int(n, 'n')
        assert n == 4

    @pytest.mark.parametrize('n', [4.0, np.array([4]), Fraction(4, 1)])
    def test_validate_int_bad(self, n):
        with pytest.raises(TypeError, match='n must be an integer'):
            _validate_int(n, 'n')

    def test_validate_int_below_min(self):
        with pytest.raises(ValueError, match='n must be an integer not '
                                             'less than 0'):
            _validate_int(-1, 'n', 0)


class TestRenameParameter:
    # check that wrapper `_rename_parameter` for backward-compatible
    # keyword renaming works correctly

    # Example method/function that still accepts keyword `old`
    @_rename_parameter("old", "new")
    def old_keyword_still_accepted(self, new):
        return new

    # Example method/function for which keyword `old` is deprecated
    @_rename_parameter("old", "new", dep_version="1.9.0")
    def old_keyword_deprecated(self, new):
        return new

    def test_old_keyword_still_accepted(self):
        # positional argument and both keyword work identically
        res1 = self.old_keyword_still_accepted(10)
        res2 = self.old_keyword_still_accepted(new=10)
        res3 = self.old_keyword_still_accepted(old=10)
        assert res1 == res2 == res3 == 10

        # unexpected keyword raises an error
        message = re.escape("old_keyword_still_accepted() got an unexpected")
        with pytest.raises(TypeError, match=message):
            self.old_keyword_still_accepted(unexpected=10)

        # multiple values for the same parameter raises an error
        message = re.escape("old_keyword_still_accepted() got multiple")
        with pytest.raises(TypeError, match=message):
            self.old_keyword_still_accepted(10, new=10)
        with pytest.raises(TypeError, match=message):
            self.old_keyword_still_accepted(10, old=10)
        with pytest.raises(TypeError, match=message):
            self.old_keyword_still_accepted(new=10, old=10)

    @pytest.fixture
    def kwarg_lock(self):
        from threading import Lock
        return Lock()

    def test_old_keyword_deprecated(self, kwarg_lock):
        # positional argument and both keyword work identically,
        # but use of old keyword results in DeprecationWarning
        dep_msg = "Use of keyword argument `old` is deprecated"
        res1 = self.old_keyword_deprecated(10)
        res2 = self.old_keyword_deprecated(new=10)
        # pytest warning filter is not thread-safe, enforce serialization
        with kwarg_lock:
            with pytest.warns(DeprecationWarning, match=dep_msg):
                    res3 = self.old_keyword_deprecated(old=10)
        assert res1 == res2 == res3 == 10

        # unexpected keyword raises an error
        message = re.escape("old_keyword_deprecated() got an unexpected")
        with pytest.raises(TypeError, match=message):
            self.old_keyword_deprecated(unexpected=10)

        # multiple values for the same parameter raises an error and,
        # if old keyword is used, results in DeprecationWarning
        message = re.escape("old_keyword_deprecated() got multiple")
        with pytest.raises(TypeError, match=message):
            self.old_keyword_deprecated(10, new=10)
        with kwarg_lock:
            with pytest.raises(TypeError, match=message), \
                    pytest.warns(DeprecationWarning, match=dep_msg):
                    # breakpoint()
                    self.old_keyword_deprecated(10, old=10)
        with kwarg_lock:
            with pytest.raises(TypeError, match=message), \
                    pytest.warns(DeprecationWarning, match=dep_msg):
                    self.old_keyword_deprecated(new=10, old=10)


class TestContainsNaN:
    def test_policy(self):
        data = np.array([1, 2, 3, np.nan])

        assert _contains_nan(data)  # default policy is "propagate"
        assert _contains_nan(data, nan_policy="propagate")
        assert _contains_nan(data, nan_policy="omit")
        assert not _contains_nan(data[:3])
        assert not _contains_nan(data[:3], nan_policy="propagate")
        assert not _contains_nan(data[:3], nan_policy="omit")

        with pytest.raises(ValueError, match="The input contains nan values"):
            _contains_nan(data, nan_policy="raise")
        assert not _contains_nan(data[:3], nan_policy="raise")

        with pytest.raises(ValueError, match="nan_policy must be one of"):
            _contains_nan(data, nan_policy="nan")

    def test_contains_nan(self):
        # Special case: empty array
        assert not _contains_nan(np.array([], dtype=float))

        # Integer arrays cannot contain NaN
        assert not _contains_nan(np.array([1, 2, 3]))
        assert not _contains_nan(np.array([[1, 2], [3, 4]]))

        assert not _contains_nan(np.array([1., 2., 3.]))
        assert not _contains_nan(np.array([1., 2.j, 3.]))
        assert _contains_nan(np.array([1., 2.j, np.nan]))
        assert _contains_nan(np.array([1., 2., np.nan]))
        assert _contains_nan(np.array([np.nan, 2., np.nan]))
        assert not _contains_nan(np.array([[1., 2.], [3., 4.]]))
        assert _contains_nan(np.array([[1., 2.], [3., np.nan]]))

    @pytest.mark.skip_xp_backends(eager_only=True,
                                  reason="lazy backends tested separately")
    @pytest.mark.parametrize("nan_policy", ['propagate', 'omit', 'raise'])
    @pytest.mark.uses_xp_capabilities(False, reason="not applicable")
    def test_array_api(self, xp, nan_policy):
        rng = np.random.default_rng(932347235892482)
        x0 = rng.random(size=(2, 3, 4))
        x = xp.asarray(x0)
        assert not _contains_nan(x, nan_policy)

        x = xpx.at(x)[1, 2, 1].set(xp.nan)

        if nan_policy == 'raise':
            with pytest.raises(ValueError, match="The input contains nan values"):
                _contains_nan(x, nan_policy)
        elif nan_policy == 'omit':
            assert _contains_nan(x, nan_policy, xp_omit_okay=True)
        elif nan_policy == 'propagate':
            assert _contains_nan(x, nan_policy)

    @pytest.mark.skip_xp_backends("numpy", reason="lazy backends only")
    @pytest.mark.skip_xp_backends("cupy", reason="lazy backends only")
    @pytest.mark.skip_xp_backends("array_api_strict", reason="lazy backends only")
    @pytest.mark.skip_xp_backends("torch", reason="lazy backends only")
    @pytest.mark.skip_xp_backends("mparray", reason="lazy backends only")
    @pytest.mark.uses_xp_capabilities(False, reason="not applicable")
    def test_array_api_lazy(self, xp):
        rng = np.random.default_rng(932347235892482)
        x0 = rng.random(size=(2, 3, 4))
        x = xp.asarray(x0)

        xp_assert_equal(_contains_nan(x), xp.asarray(False))
        xp_assert_equal(_contains_nan(x, "propagate"), xp.asarray(False))
        xp_assert_equal(_contains_nan(x, "omit", xp_omit_okay=True), xp.asarray(False))
        # Lazy arrays don't support "omit" and "raise" policies
        match = "not supported for lazy arrays"
        with pytest.raises(TypeError, match=match):
            _contains_nan(x, "omit")
        with pytest.raises(TypeError, match=match):
            _contains_nan(x, "raise")

        x = xpx.at(x)[1, 2, 1].set(np.nan)

        xp_assert_equal(_contains_nan(x), xp.asarray(True))
        xp_assert_equal(_contains_nan(x, "propagate"), xp.asarray(True))
        xp_assert_equal(_contains_nan(x, "omit", xp_omit_okay=True), xp.asarray(True))
        with pytest.raises(TypeError, match=match):
            _contains_nan(x, "omit")
        with pytest.raises(TypeError, match=match):
            _contains_nan(x, "raise")


class TestTransitionToRNG:
    def kmeans(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        return cluster.vq.kmeans2(rng.random(size=(20, 3)), 3, **kwargs)

    def kmeans2(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        return cluster.vq.kmeans2(rng.random(size=(20, 3)), 3, **kwargs)

    def barycentric(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        x1, x2, y1 = rng.random((3, 10))
        f = interpolate.BarycentricInterpolator(x1, y1, **kwargs)
        return f(x2)

    def clarkson_woodruff_transform(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        return linalg.clarkson_woodruff_transform(rng.random((10, 10)), 3, **kwargs)

    def basinhopping(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        return optimize.basinhopping(optimize.rosen, rng.random(3), **kwargs).x

    def opt(self, fun, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        bounds = optimize.Bounds(-rng.random(3) * 10, rng.random(3) * 10)
        return fun(optimize.rosen, bounds, **kwargs).x

    def differential_evolution(self, **kwargs):
        return self.opt(optimize.differential_evolution, **kwargs)

    def dual_annealing(self, **kwargs):
        return self.opt(optimize.dual_annealing, **kwargs)

    def check_grad(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        x = rng.random(3)
        return optimize.check_grad(optimize.rosen, optimize.rosen_der, x,
                                   direction='random', **kwargs)

    def random_array(self, **kwargs):
        return sparse.random_array((10, 10), density=1.0, **kwargs).toarray()

    def svds(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        A = rng.random((10, 10))
        return sparse.linalg.svds(A, **kwargs)

    def random_rotation(self, **kwargs):
        return spatial.transform.Rotation.random(3, **kwargs).as_matrix()

    def goodness_of_fit(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        data = rng.random(100)
        return stats.goodness_of_fit(stats.laplace, data, **kwargs).pvalue

    def permutation_test(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        data = tuple(rng.random((2, 100)))
        def statistic(x, y, axis): return np.mean(x, axis=axis) - np.mean(y, axis=axis)
        return stats.permutation_test(data, statistic, **kwargs).pvalue

    def bootstrap(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        data = (rng.random(100),)
        return stats.bootstrap(data, np.mean, **kwargs).confidence_interval

    def dunnett(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        x, y, control = rng.random((3, 100))
        return stats.dunnett(x, y, control=control, **kwargs).pvalue

    def sobol_indices(self, **kwargs):
        def f_ishigami(x): return (np.sin(x[0]) + 7 * np.sin(x[1]) ** 2
                                   + 0.1 * (x[2] ** 4) * np.sin(x[0]))
        dists = [stats.uniform(loc=-np.pi, scale=2 * np.pi),
                 stats.uniform(loc=-np.pi, scale=2 * np.pi),
                 stats.uniform(loc=-np.pi, scale=2 * np.pi)]
        res = stats.sobol_indices(func=f_ishigami, n=1024, dists=dists, **kwargs)
        return res.first_order

    def qmc_engine(self, engine, **kwargs):
        qrng = engine(d=1, **kwargs)
        return qrng.random(4)

    def halton(self, **kwargs):
        return self.qmc_engine(stats.qmc.Halton, **kwargs)

    def sobol(self, **kwargs):
        return self.qmc_engine(stats.qmc.Sobol, **kwargs)

    def latin_hypercube(self, **kwargs):
        return self.qmc_engine(stats.qmc.LatinHypercube, **kwargs)

    def poisson_disk(self, **kwargs):
        return self.qmc_engine(stats.qmc.PoissonDisk, **kwargs)

    def multivariate_normal_qmc(self, **kwargs):
        X = stats.qmc.MultivariateNormalQMC([0], **kwargs)
        return X.random(4)

    def multinomial_qmc(self, **kwargs):
        X = stats.qmc.MultinomialQMC([0.5, 0.5], 4, **kwargs)
        return X.random(4)

    def permutation_method(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        data = tuple(rng.random((2, 100)))
        method = stats.PermutationMethod(**kwargs)
        return stats.pearsonr(*data, method=method).pvalue

    def bootstrap_method(self, **kwargs):
        rng = np.random.default_rng(3458934594269824562)
        data = tuple(rng.random((2, 100)))
        res = stats.pearsonr(*data)
        method = stats.BootstrapMethod(**kwargs)
        return res.confidence_interval(method=method)

    @pytest.mark.filterwarnings("always::FutureWarning")
    @pytest.mark.fail_slow(10)
    @pytest.mark.slow
    @pytest.mark.parametrize("method, arg_name", [
        (kmeans, "seed"),
        (kmeans2, "seed"),
        (barycentric, "random_state"),
        (clarkson_woodruff_transform, "seed"),
        (basinhopping, "seed"),
        (differential_evolution, "seed"),
        (dual_annealing, "seed"),
        (check_grad, "seed"),
        (random_array, 'random_state'),
        (random_rotation, "random_state"),
        (goodness_of_fit, "random_state"),
        (permutation_test, "random_state"),
        (bootstrap, "random_state"),
        (permutation_method, "random_state"),
        (bootstrap_method, "random_state"),
        (dunnett, "random_state"),
        (sobol_indices, "random_state"),
        (halton, "seed"),
        (sobol, "seed"),
        (latin_hypercube, "seed"),
        (poisson_disk, "seed"),
        (multivariate_normal_qmc, "seed"),
        (multinomial_qmc, "seed"),
    ])
    def test_rng_deterministic(self, method, arg_name):
        np.random.seed(None)
        seed = 2949672964

        rng = np.random.default_rng(seed)
        message = "got multiple values for argument now known as `rng`"
        with pytest.raises(TypeError, match=message):
            method(self, **{'rng': rng, arg_name: seed})

        rng = np.random.default_rng(seed)
        res1 = method(self, rng=rng)
        res2 = method(self, rng=seed)
        assert_equal(res2, res1)

        if method.__name__ in {"dunnett", "sobol_indices"}:
            # the two kwargs have essentially the same behavior for these functions
            with pytest.warns(DeprecationWarning, match='Use of keyword argument...'):
                res3 = method(self, **{arg_name: seed})
            assert_equal(res3, res1)
            return

        rng = np.random.RandomState(seed)
        with pytest.warns(DeprecationWarning, match='Use of keyword argument...'):
            res1 = method(self, **{arg_name: rng})
        with pytest.warns(DeprecationWarning, match='Use of keyword argument...'):
            res2 = method(self, **{arg_name: seed})

        if method.__name__ in {"halton", "sobol", "latin_hypercube", "poisson_disk",
                               "multivariate_normal_qmc", "multinomial_qmc"}:
            # For these, passing `random_state=RandomState(seed)` is not the same as
            # passing integer `seed`. Turns out it's also not behaving as documented:
            # there is a difference between passing `seed` and `default_rng(seed)`...
            with pytest.warns(DeprecationWarning, match='Use of keyword argument...'):
                res1b = method(self, **{arg_name: np.random.RandomState(seed)})
            assert_equal(res1b, res1)
            with pytest.warns(DeprecationWarning, match='Use of keyword argument...'):
                res2b = method(self, **{arg_name: seed})
            assert_equal(res2b, res2)
            return

        np.random.seed(seed)
        with pytest.warns(DeprecationWarning, match='Use of keyword argument...'):
            res3 = method(self, **{arg_name: None})

        np.random.seed(seed)
        with pytest.warns(FutureWarning):
            res4 = method(self)

        assert_equal(res2, res1)
        assert_equal(res3, res1)
        assert_equal(res4, res1)

    # SciPy's test configuration ignores this warning; make it an error here.
    @pytest.mark.filterwarnings(
        "error:The NumPy global RNG was seeded:FutureWarning")
    def test_uses_global_rng(self):
        # `uses_global_rng` gets the call's arguments as a dict, defaults
        # included, and returns True if the call will use the global PRNG.
        passed_argument_dicts = []

        # Pretend that `f` uses the global PRNG only when `n > 0`.
        def uses_global_rng(arguments):
            passed_argument_dicts.append(arguments)
            return arguments['n'] > 0

        @_transition_to_rng("seed", uses_global_rng=uses_global_rng,
                            replace_doc=False)
        def f(x, n=1, *, rng=None):
            return x

        # Seed the global RNG, so that the decorator consults `uses_global_rng`.
        np.random.seed(1234)
        with pytest.warns(FutureWarning, match="global RNG"):
            f(0)  # default `n` uses the PRNG
        assert passed_argument_dicts == [{'x': 0, 'n': 1, 'rng': None}]
        f(0, 0)  # `n` by position: no PRNG, no warning
        f(0, n=0)  # by keyword
        assert [d['n'] for d in passed_argument_dicts[1:]] == [0, 0]

        # Not consulted when a PRNG is passed.
        f(0, n=0, rng=1)
        # The old `seed` name still gives its DeprecationWarning.
        with pytest.warns(DeprecationWarning, match="Use of keyword argument"):
            f(0, n=0, seed=1)
        # Neither call consulted `uses_global_rng`.
        assert len(passed_argument_dicts) == 3

        # Bad arguments still get the function's own error (after the warning,
        # since the decorator can't tell whether the call would use the PRNG).
        with pytest.warns(FutureWarning, match="global RNG"):
            with pytest.raises(TypeError, match="missing 1 required positional"):
                f()


class _MinimalQMCEngine(stats.qmc.QMCEngine):
    def __init__(self, d):
        super().__init__(d)

    def _random(self, n=1, *, workers=1):
        return self.rng.random((n, self.d))


# Inputs for the calls below.
_x = np.linspace(0, 1, 10)
_y = _x**2
_A = np.diag(_x + 1)
_rosen = (optimize.rosen, optimize.rosen_der, _x)
_bootstrap_result = stats.bootstrap((_x,), np.mean, n_resamples=20, rng=1)

# Calls that do not pass a PRNG, and use the global PRNG.
_uses_global_rng = {
    "check_grad random": lambda: optimize.check_grad(*_rosen, direction='random'),
    "basinhopping": lambda: optimize.basinhopping(optimize.rosen, _x[:2], niter=1),
    "BarycentricInterpolator": lambda: interpolate.BarycentricInterpolator(_x),
    "svds arpack": lambda: svds(_A, k=1),
    "svds lobpcg": lambda: svds(_A, k=1, solver='lobpcg'),
    # LOBPCG ignores `v0` unless `k == 1`.
    "svds lobpcg v0 k=2": lambda: svds(_A, k=2, v0=_x, solver='lobpcg'),
    # PROPACK uses the PRNG even with `v0`.
    "svds propack v0": lambda: svds(_A, k=1, v0=_x, solver='propack'),
    "bootstrap": lambda: stats.bootstrap((_x,), np.mean, n_resamples=10),
}

# Calls that do not pass a PRNG, and do not use the global PRNG.
_does_not_use_global_rng = {
    "check_grad all": lambda: optimize.check_grad(*_rosen, direction='all'),
    "basinhopping niter=0":
        lambda: optimize.basinhopping(optimize.rosen, _x[:2], niter=0),
    "BarycentricInterpolator wi":
        lambda: interpolate.BarycentricInterpolator(_x, wi=_y),
    "svds arpack v0": lambda: svds(_A, k=2, v0=_x),
    "svds ARPACK v0": lambda: svds(_A, k=2, v0=_x, solver='ARPACK'),
    # ARPACK restarts from a random vector here, but not from the global PRNG.
    "svds arpack v0 restart": lambda: svds(np.eye(10), k=2, v0=_x),
    "svds lobpcg v0 k=1": lambda: svds(_A, k=1, v0=_x, solver='lobpcg'),
    "bootstrap n_resamples=0":
        lambda: stats.bootstrap((_x,), np.mean, n_resamples=0,
                                bootstrap_result=_bootstrap_result),
    # The default PRNG is a fixed seed.
    "directed_hausdorff": lambda: spatial.distance.directed_hausdorff(_A, _A),
    # The default PRNG is a new `Generator`.
    "dunnett": lambda: stats.dunnett(_x, _y, control=_x),
    "sobol_indices":
        lambda: stats.sobol_indices(func=optimize.rosen, n=8,
                                    dists=[stats.uniform(), stats.uniform()]),
    "QMCEngine": lambda: _MinimalQMCEngine(2).random(4),
    "Halton": lambda: stats.qmc.Halton(2).random(4),
    "Sobol": lambda: stats.qmc.Sobol(2).random(4),
    "LatinHypercube": lambda: stats.qmc.LatinHypercube(2).random(4),
    "PoissonDisk": lambda: stats.qmc.PoissonDisk(2).random(4),
    "MultivariateNormalQMC":
        lambda: stats.qmc.MultivariateNormalQMC([0, 0]).random(4),
    "MultinomialQMC":
        lambda: stats.qmc.MultinomialQMC([0.5, 0.5], n_trials=4).random(4),
}


# SciPy's test configuration ignores this warning; make it an error here, or
# `test_no_warning_if_not_used` could not fail.
@pytest.mark.filterwarnings("error:The NumPy global RNG was seeded:FutureWarning")
@pytest.mark.thread_unsafe(reason="Checks the state of the global PRNG")
class TestGlobalSeedWarning:
    # When `np.random.seed` has been called, and the caller does not pass a
    # PRNG, functions should warn if, and only if, the call uses the global PRNG.
    # For `kmeans` and `kmeans2`, see the `scipy.cluster.vq` tests.

    def setup_method(self):
        np.random.seed(1234)

    def global_rng_used(self):
        # A draw from the global PRNG changes the next number it gives.
        return np.random.random() != np.random.RandomState(1234).random()

    @pytest.mark.parametrize("call", _uses_global_rng.values(),
                             ids=_uses_global_rng.keys())
    def test_warns_if_used(self, call):
        with pytest.warns(FutureWarning, match="global RNG"):
            call()
        assert self.global_rng_used()

    @pytest.mark.parametrize("call", _does_not_use_global_rng.values(),
                             ids=_does_not_use_global_rng.keys())
    def test_no_warning_if_not_used(self, call):
        call()
        assert not self.global_rng_used()


class _ArrayContainer:
    def __init__(self, x):
        self.x = x
        self._xp = array_namespace(x)

    def __getstate__(self):
        return get_pickle_state(self, exclude=("_xp",))

    def __setstate__(self, state):
        set_pickle_state(self, state)
        self._xp = array_namespace(self.x)


class _SlottedArrayContainer(_ArrayContainer):
    __slots__ = ("_xp", "slot", "unset")


class _SlotsOnlyArrayContainer:
    __slots__ = ("x", "_xp", "unset")

    __init__ = _ArrayContainer.__init__
    __getstate__ = _ArrayContainer.__getstate__
    __setstate__ = _ArrayContainer.__setstate__


class _SlotsOnlyCached:
    """Slots-only class with __getstate__ and no __setstate__ (like FixedRule)."""
    __slots__ = ("order", "_cache", "unset")

    def __init__(self, order):
        self.order = order
        self._cache = {array_namespace(np.arange(1)): np.arange(order)}

    def __getstate__(self):
        return get_pickle_state(self, exclude=("_cache",))


@pytest.fixture(params=[
    lambda obj: pickle.loads(pickle.dumps(obj)),
    copy.deepcopy,
], ids=["pickle", "deepcopy"])
def state_roundtrip(request):
    return request.param


@pytest.mark.parametrize("cls", [_ArrayContainer, _SlottedArrayContainer])
def test_pickle_state_roundtrip(cls, state_roundtrip):
    obj = cls(np.arange(5))
    obj.extra = [obj]
    obj.alias = obj.extra
    if cls is _SlottedArrayContainer:
        obj.slot = obj.extra

    restored = state_roundtrip(obj)
    assert type(restored) is cls
    xp_assert_equal(restored.x, obj.x)
    assert restored._xp is array_namespace(restored.x)
    assert restored.extra[0] is restored
    assert restored.alias is restored.extra
    assert obj._xp is array_namespace(obj.x)
    assert obj.extra[0] is obj
    if cls is _SlottedArrayContainer:
        assert restored.slot is restored.extra
        assert obj.slot is obj.extra
        assert not hasattr(restored, "unset")


def test_pickle_state_slots_only(state_roundtrip):
    obj = _SlotsOnlyArrayContainer(np.arange(5))
    restored = state_roundtrip(obj)

    assert type(restored) is type(obj)
    xp_assert_equal(restored.x, obj.x)
    assert restored._xp is array_namespace(restored.x)
    assert obj._xp is array_namespace(obj.x)
    assert not hasattr(restored, "unset")


def test_pickle_state_without_setstate(state_roundtrip):
    # Exercise Python's default state restoration for slots-only classes.
    obj = _SlotsOnlyCached(4)
    restored = state_roundtrip(obj)

    assert type(restored) is type(obj)
    assert restored.order == obj.order
    assert not hasattr(restored, "_cache")
    assert not hasattr(restored, "unset")
    assert len(obj._cache) == 1


@pytest.mark.parametrize("with_cache", [False, True])
def test_pickle_state_empty_slots(state_roundtrip, with_cache):
    obj = _SlotsOnlyCached(4)
    del obj.order
    if not with_cache:
        del obj._cache

    restored = state_roundtrip(obj)

    assert type(restored) is type(obj)
    assert not hasattr(restored, "order")
    assert not hasattr(restored, "_cache")
    assert not hasattr(restored, "unset")

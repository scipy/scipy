import pickle

import numpy as np
from scipy._lib._array_api import (
    xp_assert_equal, xp_assert_close, make_xp_test_case, is_cupy, xp_copy
)
import pytest
from pytest import raises as assert_raises

from scipy.interpolate import (griddata, NearestNDInterpolator,
                               LinearNDInterpolator,
                               CloughTocher2DInterpolator)
from scipy._lib._testutils import _run_concurrent_barrier, IS_WASM
from scipy.spatial import Delaunay


class _SlottedNearestNDInterpolator(NearestNDInterpolator):
    __slots__ = ("label",)


parametrize_interpolators = pytest.mark.parametrize(
    "interpolator", [NearestNDInterpolator, LinearNDInterpolator,
                     CloughTocher2DInterpolator]
)
parametrize_methods = pytest.mark.parametrize(
    'method',
    ('nearest', 'linear', 'cubic'),
)
parametrize_rescale = pytest.mark.parametrize(
    'rescale',
    (True, False),
)


@make_xp_test_case(griddata)
class TestGriddata:
    def test_fill_value(self, xp):
        x = xp.asarray([(0, 0), (0, 1), (1, 0)], dtype=xp.float64)
        y = xp.asarray([1, 2, 3], dtype=xp.float64)
        xi = xp.asarray([(1, 1), (1, 2), (0, 0)], dtype=xp.float64)

        yi = griddata(x, y, xi, fill_value=-1)
        xp_assert_equal(yi, xp.asarray([-1., -1, 1], dtype=xp.float64))

        yi = griddata(x, y, xi)
        xp_assert_equal(yi, xp.asarray([xp.nan, xp.nan, 1], dtype=xp.float64))

    def test_list_input(self):
        # lists are NumPy only
        x = [(0,0), (0,1), (1,0)]
        y = [1, 2, 3]

        yi = griddata(x, y, [(1,1), (1,2), (0,0)], fill_value=-1)
        xp_assert_equal(yi, np.asarray([-1., -1, 1]))

        yi = griddata(x, y, [(1,1), (1,2), (0,0)])
        xp_assert_equal(yi, np.asarray([np.nan, np.nan, 1]))

    @parametrize_methods
    @parametrize_rescale
    def test_alternative_call(self, method, rescale, xp):
        x = xp.asarray([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                       dtype=xp.float64)
        y = (xp.arange(x.shape[0], dtype=xp.float64)[:,None]
             + xp.asarray([0., 1.], dtype=xp.float64)[None,:])

        msg = repr((method, rescale))
        yi = griddata((x[:,0], x[:,1]), y, (x[:,0], x[:,1]), method=method,
                      rescale=rescale)
        xp_assert_close(y, yi, atol=1e-14, err_msg=msg)

    @parametrize_methods
    @parametrize_rescale
    def test_multivalue_2d(self, method, rescale, xp):
        x = xp.asarray([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                       dtype=xp.float64)
        y = (xp.arange(x.shape[0], dtype=xp.float64)[:,None]
             + xp.asarray([0., 1.], dtype=xp.float64)[None,:])

        msg = repr((method, rescale))
        yi = griddata(x, y, x, method=method, rescale=rescale)
        xp_assert_close(y, yi, atol=1e-14, err_msg=msg)

    @parametrize_methods
    @parametrize_rescale
    def test_multipoint_2d(self, method, rescale, xp):
        x = xp.asarray([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                       dtype=xp.float64)
        y = xp.arange(x.shape[0], dtype=xp.float64)

        xi = x[:,None,:] + xp.zeros((1, 3, 1), dtype=xp.float64)

        msg = repr((method, rescale))
        yi = griddata(x, y, xi, method=method, rescale=rescale)

        assert yi.shape == (5, 3), msg
        xp_assert_close(yi, xp.broadcast_to(y[:,None], (5, 3)),
                        atol=1e-14, err_msg=msg)

    @parametrize_methods
    @parametrize_rescale
    def test_complex_2d(self, method, rescale, xp):
        x = xp.asarray([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                       dtype=xp.float64)
        y = np.arange(x.shape[0], dtype=np.float64)
        y = xp.asarray(y - 2j*y[::-1])

        xi = x[:,None,:] + xp.zeros((1, 3, 1), dtype=xp.float64)

        msg = repr((method, rescale))
        yi = griddata(x, y, xi, method=method, rescale=rescale)

        assert yi.shape == (5, 3)
        xp_assert_close(yi, xp.broadcast_to(y[:,None], (5, 3)),
                        atol=1e-14, err_msg=msg)

    @parametrize_methods
    def test_1d(self, method, xp):
        x = xp.asarray([1, 2.5, 3, 4.5, 5, 6], dtype=xp.float64)
        y = xp.asarray([1, 2, 0, 3.9, 2, 1], dtype=xp.float64)

        xp_assert_close(griddata(x, y, x, method=method), y,
                        err_msg=method, atol=1e-14)
        xp_assert_close(griddata(xp.reshape(x, (6, 1)), y, x, method=method), y,
                        err_msg=method, atol=1e-14)
        xp_assert_close(griddata((x,), y, (x,), method=method), y,
                        err_msg=method, atol=1e-14)

    def test_1d_borders(self, xp):
        # Test for nearest neighbor case with xi outside
        # the range of the values.
        x = xp.asarray([1, 2.5, 3, 4.5, 5, 6], dtype=xp.float64)
        y = xp.asarray([1, 2, 0, 3.9, 2, 1], dtype=xp.float64)
        xi = xp.asarray([0.9, 6.5], dtype=xp.float64)
        yi_should = xp.asarray([1.0, 1.0], dtype=xp.float64)

        method = 'nearest'
        xp_assert_close(griddata(x, y, xi,
                                 method=method), yi_should,
                        err_msg=method,
                        atol=1e-14)
        xp_assert_close(griddata(xp.reshape(x, (6, 1)), y, xi,
                                 method=method), yi_should,
                        err_msg=method,
                        atol=1e-14)
        xp_assert_close(griddata((x, ), y, (xi, ),
                                 method=method), yi_should,
                        err_msg=method,
                        atol=1e-14)

    @parametrize_methods
    def test_1d_unsorted(self, method, xp):
        x = xp.asarray([2.5, 1, 4.5, 5, 6, 3], dtype=xp.float64)
        y = xp.asarray([1, 2, 0, 3.9, 2, 1], dtype=xp.float64)

        xp_assert_close(griddata(x, y, x, method=method), y,
                        err_msg=method, atol=1e-10)
        xp_assert_close(griddata(xp.reshape(x, (6, 1)), y, x, method=method), y,
                        err_msg=method, atol=1e-10)
        xp_assert_close(griddata((x,), y, (x,), method=method), y,
                        err_msg=method, atol=1e-10)

    @parametrize_methods
    def test_square_rescale_manual(self, method, xp):
        points = xp.asarray([(0,0), (0,100), (10,100), (10,0), (1, 5)],
                            dtype=xp.float64)
        points_rescaled = xp.asarray([(0,0), (0,1), (1,1), (1,0), (0.1, 0.05)],
                                     dtype=xp.float64)
        values = xp.asarray([1., 2., -3., 5., 9.], dtype=xp.float64)

        xx, yy = xp.broadcast_arrays(
            xp.linspace(0, 10, 14, dtype=xp.float64)[:, None],
            xp.linspace(0, 100, 14, dtype=xp.float64)[None, :]
        )
        xx = xp.reshape(xx, (-1,))
        yy = xp.reshape(yy, (-1,))
        xi = xp_copy(xp.stack([xx, yy]).T, xp=xp)

        msg = method
        zi = griddata(points_rescaled, values,
                      xi/xp.asarray([10., 100.], dtype=xp.float64),
                      method=method)
        zi_rescaled = griddata(points, values, xi, method=method,
                               rescale=True)
        xp_assert_close(zi, zi_rescaled, err_msg=msg,
                        atol=1e-12)

    @parametrize_methods
    def test_xi_1d(self, method, xp):
        # Check that 1-D xi is interpreted as a coordinate
        x = xp.asarray([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                       dtype=xp.float64)
        y = np.arange(x.shape[0], dtype=np.float64)
        y = xp.asarray(y - 2j*y[::-1])

        xi = xp.asarray([0.5, 0.5], dtype=xp.float64)

        p1 = griddata(x, y, xi, method=method)
        p2 = griddata(x, y, xi[None,:], method=method)
        xp_assert_close(p1, p2, err_msg=method)

        xi1 = xp.asarray([0.5], dtype=xp.float64)
        xi3 = xp.asarray([0.5, 0.5, 0.5], dtype=xp.float64)
        assert_raises(ValueError, griddata, x, y, xi1,
                      method=method)
        assert_raises(ValueError, griddata, x, y, xi3,
                      method=method)


@make_xp_test_case(NearestNDInterpolator)
class TestNearestNDInterpolator:
    def test_nearest_options(self, xp):
        # smoke test that NearestNDInterpolator accept cKDTree options
        npts, nd = 4, 3
        x = xp.reshape(xp.arange(npts*nd), (npts, nd))
        y = xp.arange(npts)
        nndi = NearestNDInterpolator(x, y)

        if is_cupy(xp):
            opts = {'compact_nodes': False}
        else:
            opts = {'balanced_tree': False, 'compact_nodes': False}
        nndi_o = NearestNDInterpolator(x, y, tree_options=opts)
        xp_assert_close(nndi(x), nndi_o(x), atol=1e-14)

    def test_nearest_list_argument(self):
        nd = np.array([[0, 0, 0, 0, 1, 0, 1],
                       [0, 0, 0, 0, 0, 1, 1],
                       [0, 0, 0, 0, 1, 1, 2]])
        d = nd[:, 3:]

        # z is np.array
        NI = NearestNDInterpolator((d[0], d[1]), d[2])
        xp_assert_equal(NI([0.1, 0.9], [0.1, 0.9]), [0.0, 2.0])

        # z is list
        NI = NearestNDInterpolator((d[0], d[1]), list(d[2]))
        xp_assert_equal(NI([0.1, 0.9], [0.1, 0.9]), [0.0, 2.0])

    def test_nearest_query_options(self, xp):
        nd = xp.asarray([[0, 0.5, 0, 1],
                         [0, 0, 0.5, 1],
                         [0, 1, 1, 2]], dtype=xp.float64)
        delta = 0.1
        query_points = [0 + delta, 1 + delta], [0 + delta, 1 + delta]

        # case 1 - query max_dist is smaller than
        # the query points' nearest distance to nd.
        NI = NearestNDInterpolator((nd[0, :], nd[1, :]), nd[2, :])
        distance_upper_bound = np.sqrt(delta ** 2 + delta ** 2) - 1e-7
        xp_assert_equal(NI(query_points, distance_upper_bound=distance_upper_bound),
                        xp.asarray([xp.nan, xp.nan], dtype=xp.float64))

        # case 2 - query p is inf, will return [0, 2]
        distance_upper_bound = np.sqrt(delta ** 2 + delta ** 2) - 1e-7
        p = np.inf
        xp_assert_equal(
            NI(query_points, distance_upper_bound=distance_upper_bound, p=p),
            xp.asarray([0.0, 2.0], dtype=xp.float64)
        )

        # case 3 - query max_dist is larger, so should return non np.nan
        distance_upper_bound = np.sqrt(delta ** 2 + delta ** 2) + 1e-7
        xp_assert_equal(
            NI(query_points, distance_upper_bound=distance_upper_bound),
            xp.asarray([0.0, 2.0], dtype=xp.float64)
        )

    @pytest.mark.parametrize("rescale", [False, True])
    def test_nearest_xp_roundtrip(self, rescale, xp):
        # values with trailing dimensions, complex; separate coordinate arguments
        rng = np.random.default_rng(1234)
        x = rng.random((20, 3))
        y = rng.random((20, 2)) + 1j * rng.random((20, 2))
        xi = rng.random((5, 4, 3))
        expected = NearestNDInterpolator(x, y, rescale=rescale)(xi)

        nndi = NearestNDInterpolator(xp.asarray(x), xp.asarray(y), rescale=rescale)
        xp_assert_equal(nndi(xp.asarray(xi)), xp.asarray(expected))
        xp_assert_equal(nndi(*(xp.asarray(xi[..., j]) for j in range(3))),
                        xp.asarray(expected))

    @pytest.mark.parametrize("rescale", [False, True])
    def test_nearest_attributes(self, rescale, xp):
        rng = np.random.default_rng(1234)
        x = rng.random((10, 2))
        y = rng.random((10, 3)) + 1j * rng.random((10, 3))
        ref = NearestNDInterpolator(x, y, rescale=rescale)
        nndi = NearestNDInterpolator(xp.asarray(x), xp.asarray(y), rescale=rescale)

        # NB: host-device equality comparisons fail, need tolerance ~epsilon
        xp_assert_close(nndi.points, xp.asarray(ref.points), atol=1e-15)
        xp_assert_close(nndi.values, xp.asarray(y), atol=1e-15)
        assert nndi.values_shape == ref.values_shape == (3,)
        assert nndi.is_complex == ref.is_complex
        assert np.isnan(nndi.fill_value)
        if rescale:
            xp_assert_close(nndi.scale, xp.asarray(ref.scale), atol=1e-15)
            xp_assert_close(nndi.offset, xp.asarray(ref.offset), atol=1e-15)
        else:
            assert nndi.scale is None
            assert not hasattr(nndi, "offset")

    @pytest.mark.usefixtures("skip_unpickleable_xp")
    def test_nearest_pickle(self, xp):
        rng = np.random.default_rng(1234)
        x, y = xp.asarray(rng.random((10, 2))), xp.asarray(rng.random(10))
        nndi = _SlottedNearestNDInterpolator(x, y)
        nndi.label = ("nearest", 1)
        nndi.extra = (nndi, 1)
        nndi2 = pickle.loads(pickle.dumps(nndi))
        assert type(nndi2) is _SlottedNearestNDInterpolator
        assert nndi2.label == nndi.label
        assert nndi2.extra == (nndi2, 1)
        xp_assert_equal(nndi2(x), nndi(x))
        xp_assert_equal(nndi2.values, y)

    def test_nearest_delaunay(self):
        rng = np.random.default_rng(1234)
        x, y, xi = rng.random((10, 2)), rng.random(10), rng.random((5, 2))
        tri = Delaunay(x)
        nndi = NearestNDInterpolator(tri, y)
        xp_assert_equal(nndi(xi), NearestNDInterpolator(x, y)(xi))
        assert nndi.tri is tri
        with assert_raises(ValueError, match="Rescaling is not supported"):
            NearestNDInterpolator(tri, y, rescale=True)

    @pytest.mark.skip_xp_backends("numpy", reason="the point is a non-NumPy `y`")
    def test_nearest_delaunay_non_numpy(self, xp):
        x = np.random.default_rng(1234).random((10, 2))
        with assert_raises(TypeError, match="Delaunay triangulation"):
            NearestNDInterpolator(Delaunay(x), xp.asarray(x[:, 0]))

    def test_nearest_query_valid_inputs(self):
        nd = np.array([[0, 1, 0, 1],
                       [0, 0, 1, 1],
                       [0, 1, 1, 2]])
        NI = NearestNDInterpolator((nd[0], nd[1]), nd[2])
        with assert_raises(TypeError):
            NI([0.5, 0.5], query_options="not a dictionary")

    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    def test_concurrency(self):
        npts, nd = 50, 3
        x = np.arange(npts * nd).reshape((npts, nd))
        y = np.arange(npts)
        nndi = NearestNDInterpolator(x, y)

        def worker_fn(_, spl):
            spl(x)

        _run_concurrent_barrier(10, worker_fn, nndi)


class TestNDInterpolators:
    @parametrize_interpolators
    def test_broadcastable_input(self, interpolator):
        # input data
        rng = np.random.RandomState(0)
        x = rng.random(10)
        y = rng.random(10)
        z = np.hypot(x, y)

        # x-y grid for interpolation
        X = np.linspace(min(x), max(x))
        Y = np.linspace(min(y), max(y))
        X, Y = np.meshgrid(X, Y)
        XY = np.vstack((X.ravel(), Y.ravel())).T
        interp = interpolator(list(zip(x, y)), z)
        # single array input
        interp_points0 = interp(XY)
        # tuple input
        interp_points1 = interp((X, Y))
        interp_points2 = interp((X, 0.0))
        # broadcastable input
        interp_points3 = interp(X, Y)
        interp_points4 = interp(X, 0.0)

        assert (interp_points0.size ==
                interp_points1.size ==
                interp_points2.size ==
                interp_points3.size ==
                interp_points4.size)

    @parametrize_interpolators
    def test_read_only(self, interpolator):
        # input data
        rng = np.random.RandomState(0)
        xy = rng.random((10, 2))
        x, y = xy[:, 0], xy[:, 1]
        z = np.hypot(x, y)

        # interpolation points
        XY = rng.random((50, 2))

        xy.setflags(write=False)
        z.setflags(write=False)
        XY.setflags(write=False)

        interp = interpolator(xy, z)
        interp(XY)


    @parametrize_interpolators
    def test_input_forms(self, interpolator):
        # NumPy arrays take a shortcut, other array-likes do not: same results
        rng = np.random.default_rng(1234)
        x, y, xi = rng.random((20, 2)), rng.random(20), rng.random((5, 2))
        expected = interpolator(x, y)(xi)

        interpolators = [
            interpolator(x, y),
            interpolator(x.tolist(), y.tolist()),
            interpolator((x[:, 0], x[:, 1]), y),
        ]
        calls = [
            lambda ip: ip(xi),
            lambda ip: ip(xi.tolist()),
            lambda ip: ip(xi[:, 0], xi[:, 1]),
            lambda ip: ip((xi[:, 0], xi[:, 1])),
        ]
        for ip in interpolators:
            for call in calls:
                xp_assert_equal(call(ip), expected)


@make_xp_test_case(LinearNDInterpolator, CloughTocher2DInterpolator)
class TestSimplexInterpolators:
    # LinearNDInterpolator and CloughTocher2DInterpolator
    parametrize_simplex_interpolators = pytest.mark.parametrize(
        "interpolator", [LinearNDInterpolator, CloughTocher2DInterpolator]
    )

    @parametrize_simplex_interpolators
    @parametrize_rescale
    def test_xp_roundtrip(self, interpolator, rescale, xp):
        # values with trailing dimensions, complex; separate coordinate arguments
        rng = np.random.default_rng(1234)
        x = rng.random((20, 2))
        y = rng.random((20, 2)) + 1j * rng.random((20, 2))
        xi = 1.2 * rng.random((5, 4, 2)) - 0.1  # some of them are outside the hull
        expected = interpolator(x, y, rescale=rescale)(xi)

        ip = interpolator(xp.asarray(x), xp.asarray(y), rescale=rescale)
        xp_assert_close(ip(xp.asarray(xi)), xp.asarray(expected))
        xp_assert_close(ip(*(xp.asarray(xi[..., j]) for j in range(2))),
                        xp.asarray(expected))

    @parametrize_simplex_interpolators
    @parametrize_rescale
    def test_xp_attributes(self, interpolator, rescale, xp):
        rng = np.random.default_rng(1234)
        x, y = rng.random((20, 2)), rng.random((20, 3))
        ref = interpolator(x, y, rescale=rescale)
        ip = interpolator(xp.asarray(x), xp.asarray(y), rescale=rescale)

        xp_assert_close(ip.points, xp.asarray(ref.points), atol=1e-15)
        xp_assert_close(ip.values, xp.asarray(ref.values), atol=1e-15)
        assert ip.values_shape == ref.values_shape == (3,)
        assert not ip.is_complex
        assert np.isnan(ip.fill_value)
        assert ip.tri is not None
        if interpolator is CloughTocher2DInterpolator:
            atol_kw = {"atol": 1e-6} if is_cupy(xp) else {}
            xp_assert_close(
                ip.grad,
                xp.asarray(ref.grad),
                **atol_kw
            )
        if rescale:
            xp_assert_close(ip.scale, xp.asarray(ref.scale), atol=1e-15)
            xp_assert_close(ip.offset, xp.asarray(ref.offset), atol=1e-15)
        else:
            assert ip.scale is None
            assert not hasattr(ip, "offset")

    @parametrize_simplex_interpolators
    @pytest.mark.usefixtures("skip_unpickleable_xp")
    def test_xp_pickle(self, interpolator, xp):
        rng = np.random.default_rng(1234)
        x, y = xp.asarray(rng.random((20, 2))), xp.asarray(rng.random(20))
        ip = interpolator(x, y)
        ip2 = pickle.loads(pickle.dumps(ip))
        xp_assert_equal(ip2(x), ip(x))
        xp_assert_equal(ip2.values, ip.values)

    @parametrize_simplex_interpolators
    @pytest.mark.skip_xp_backends("numpy", reason="needs a non-NumPy namespace")
    def test_mixed_namespaces(self, interpolator, xp):
        # an interpolator built from NumPy arrays does not accept other namespaces
        rng = np.random.default_rng(1234)
        ip = interpolator(rng.random((20, 2)), rng.random(20))
        with pytest.raises((TypeError, ValueError)):
            ip(xp.asarray(rng.random((5, 2))))


def test_pickle_legacy_nearest_ndinterpolator_dict():
    from scipy.interpolate._ndgriddata import _NearestNDInterpolator

    x = np.array([[1., 2.], [3., 4.], [5., 6.]])
    y = np.array([0., 1., 2.])
    old = _NearestNDInterpolator(x, y, rescale=True)
    old.extra = "user state"
    restored = NearestNDInterpolator.__new__(NearestNDInterpolator)
    restored.__setstate__(old.__dict__)
    assert restored.extra == "user state"
    assert restored._delegate_to.tree is old.tree
    xp_assert_equal(restored(x), y)


@parametrize_interpolators
def test_pickle_legacy_ndinterpolator_delegate(interpolator):
    rng = np.random.default_rng(531)
    x, y = rng.random((10, 2)), rng.random(10)
    ip = interpolator(x, y)
    restored = interpolator.__new__(interpolator)
    restored.__setstate__((ip._delegate_to, np.empty(0), None))
    xp_assert_equal(restored(x), ip(x))

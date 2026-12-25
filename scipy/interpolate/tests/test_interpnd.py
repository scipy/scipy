import os
import sys
import warnings

import numpy as np
from pytest import raises as assert_raises
import pytest
from scipy._lib._array_api import (
    xp_assert_close, assert_almost_equal, make_xp_test_case, make_xp_pytest_param,
    is_cupy, xp_copy
)

from scipy._lib._testutils import check_free_memory
from scipy.interpolate import LinearNDInterpolator, CloughTocher2DInterpolator
import scipy.interpolate._interpnd as interpnd
import scipy.spatial._qhull as qhull

import math
import pickle
import threading

_IS_32BIT = (sys.maxsize < 2**32)


def data_file(basename):
    return os.path.join(os.path.abspath(os.path.dirname(__file__)),
                        'data', basename)


@make_xp_test_case(LinearNDInterpolator)
class TestLinearNDInterpolation:
    def test_smoketest(self, xp):
        # Test at single points
        x = xp.asarray([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                       dtype=xp.float64)
        y = xp.arange(x.shape[0], dtype=xp.float64)

        yi = LinearNDInterpolator(x, y)(x)
        assert_almost_equal(y, yi)

    def test_smoketest_alternate(self, xp):
        # Test at single points, alternate calling convention
        x = xp.asarray([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                       dtype=xp.float64)
        y = xp.arange(x.shape[0], dtype=xp.float64)

        yi = LinearNDInterpolator((x[:,0], x[:,1]), y)(x[:,0], x[:,1])
        assert_almost_equal(y, yi)

    def test_complex_smoketest(self, xp):
        # Test at single points
        x = xp.asarray([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                       dtype=xp.float64)
        y = xp.astype(xp.arange(x.shape[0], dtype=xp.float64), xp.complex128)
        y = y - 3j*y

        yi = LinearNDInterpolator(x, y)(x)
        assert_almost_equal(y, yi)

    def test_tri_input(self):
        # Test at single points
        x = np.array([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                     dtype=np.float64)
        y = np.arange(x.shape[0], dtype=np.float64)
        y = y - 3j*y

        tri = qhull.Delaunay(x)
        interpolator = LinearNDInterpolator(tri, y)
        yi = interpolator(x)
        assert_almost_equal(y, yi)
        assert interpolator.tri is tri

    def test_square(self, xp):
        # Test barycentric interpolation on a square against a manual
        # implementation

        points = xp.asarray([(0,0), (0,1), (1,1), (1,0)], dtype=xp.float64)
        values = xp.asarray([1., 2., -3., 5.], dtype=xp.float64)

        # NB: assume triangles (0, 1, 3) and (1, 2, 3)
        #
        #  1----2
        #  | \  |
        #  |  \ |
        #  0----3

        def ip(x, y):
            return xp.where(
                x + y <= 1,
                values[0]*(1 - x - y) + values[1]*y + values[3]*x,
                values[2]*(x + y - 1) + values[1]*(1 - x) + values[3]*(1 - y)
            )

        xx, yy = xp.broadcast_arrays(
            xp.linspace(0, 1, 14, dtype=xp.float64)[:, None],
            xp.linspace(0, 1, 14, dtype=xp.float64)[None, :]
        )
        xx = xp.reshape(xx, (-1,))
        yy = xp.reshape(yy, (-1,))

        xi = xp_copy(xp.stack([xx, yy]).T, xp=xp)
        zi = LinearNDInterpolator(points, values)(xi)

        assert_almost_equal(zi, ip(xx, yy))

    @pytest.mark.xfail_xp_backends(
        "cupy", reason="https://github.com/cupy/cupy/issues/10549"
    )
    def test_smoketest_rescale(self, xp):
        # Test at single points
        x = xp.asarray([(0, 0), (-5, -5), (-5, 5), (5, 5), (2.5, 3)],
                       dtype=xp.float64)
        y = xp.arange(x.shape[0], dtype=xp.float64)

        yi = LinearNDInterpolator(x, y, rescale=True)(x)
        assert_almost_equal(y, yi)

    def test_square_rescale(self, xp):
        # Test barycentric interpolation on a rectangle with rescaling
        # agaings the same implementation without rescaling

        points = xp.asarray([(0,0), (0,100), (10,100), (10,0)], dtype=xp.float64)
        values = xp.asarray([1., 2., -3., 5.], dtype=xp.float64)

        xx, yy = xp.broadcast_arrays(
            xp.linspace(0, 10, 14, dtype=xp.float64)[:, None],
            xp.linspace(0, 100, 14, dtype=xp.float64)[None, :]
        )
        xx = xp.reshape(xx, (-1,))
        yy = xp.reshape(yy, (-1,))
        xi = xp_copy(xp.stack([xx, yy]).T, xp=xp)
        zi = LinearNDInterpolator(points, values)(xi)
        zi_rescaled = LinearNDInterpolator(points, values,
                rescale=True)(xi)

        assert_almost_equal(zi, zi_rescaled)

    @pytest.mark.xfail_xp_backends(
        "cupy", reason="https://github.com/cupy/cupy/issues/10549"
    )
    def test_tripoints_input_rescale(self, xp):
        # Test at single points
        x = np.array([(0,0), (-5,-5), (-5,5), (5, 5), (2.5, 3)],
                     dtype=np.float64)
        y = np.arange(x.shape[0], dtype=np.float64)
        y = y - 3j*y

        tri = qhull.Delaunay(x)
        points, x, y = xp.asarray(tri.points), xp.asarray(x), xp.asarray(y)
        yi = LinearNDInterpolator(points, y)(x)
        yi_rescale = LinearNDInterpolator(points, y,
                rescale=True)(x)
        assert_almost_equal(yi, yi_rescale)

    def test_tri_input_rescale(self):
        # Test at single points
        x = np.array([(0,0), (-5,-5), (-5,5), (5, 5), (2.5, 3)],
                     dtype=np.float64)
        y = np.arange(x.shape[0], dtype=np.float64)
        y = y - 3j*y

        tri = qhull.Delaunay(x)
        match = ("Rescaling is not supported when passing a "
                 "Delaunay triangulation as ``points``.")
        with pytest.raises(ValueError, match=match):
            LinearNDInterpolator(tri, y, rescale=True)(x)

    def test_pickle(self, xp):
        # Test at single points
        rng = np.random.RandomState(1234)
        x = xp.asarray(rng.rand(30, 2))
        y = xp.asarray(rng.rand(30) + 1j*rng.rand(30))

        ip = LinearNDInterpolator(x, y)
        ip2 = pickle.loads(pickle.dumps(ip))

        assert_almost_equal(ip(0.5, 0.5), ip2(0.5, 0.5))

    @pytest.mark.slow
    @pytest.mark.skipif(_IS_32BIT, reason='it fails on 32-bit')
    def test_threading(self):
        # This test was taken from issue 8856
        # https://github.com/scipy/scipy/issues/8856
        check_free_memory(10000)

        r_ticks = np.arange(0, 4200, 10)
        phi_ticks = np.arange(0, 4200, 10)
        r_grid, phi_grid = np.meshgrid(r_ticks, phi_ticks)

        def do_interp(interpolator, slice_rows, slice_cols):
            grid_x, grid_y = np.mgrid[slice_rows, slice_cols]
            res = interpolator((grid_x, grid_y))
            return res

        points = np.vstack((r_grid.ravel(), phi_grid.ravel())).T
        values = (r_grid * phi_grid).ravel()
        interpolator = LinearNDInterpolator(points, values)

        worker_thread_1 = threading.Thread(
            target=do_interp,
            args=(interpolator, slice(0, 2100), slice(0, 2100)))
        worker_thread_2 = threading.Thread(
            target=do_interp,
            args=(interpolator, slice(2100, 4200), slice(0, 2100)))
        worker_thread_3 = threading.Thread(
            target=do_interp,
            args=(interpolator, slice(0, 2100), slice(2100, 4200)))
        worker_thread_4 = threading.Thread(
            target=do_interp,
            args=(interpolator, slice(2100, 4200), slice(2100, 4200)))

        worker_thread_1.start()
        worker_thread_2.start()
        worker_thread_3.start()
        worker_thread_4.start()

        worker_thread_1.join()
        worker_thread_2.join()
        worker_thread_3.join()
        worker_thread_4.join()


class TestEstimateGradients2DGlobal:
    def test_smoketest(self):
        x = np.array([(0, 0), (0, 2),
                      (1, 0), (1, 2), (0.25, 0.75), (0.6, 0.8)], dtype=float)
        tri = qhull.Delaunay(x)

        # Should be exact for linear functions, independent of triangulation

        funcs = [
            (lambda x, y: 0*x + 1, (0, 0)),
            (lambda x, y: 0 + x, (1, 0)),
            (lambda x, y: -2 + y, (0, 1)),
            (lambda x, y: 3 + 3*x + 14.15*y, (3, 14.15))
        ]

        for j, (func, grad) in enumerate(funcs):
            z = func(x[:,0], x[:,1])
            dz = interpnd.estimate_gradients_2d_global(tri, z, tol=1e-6)

            assert dz.shape == (6, 2)
            xp_assert_close(
                dz, np.array(grad)[None, :] + 0*dz, rtol=1e-5, atol=1e-5,
                err_msg=f"item {j}"
            )

    def test_regression_2359(self):
        # Check regression --- for certain point sets, gradient
        # estimation could end up in an infinite loop
        points = np.load(data_file('estimate_gradients_hang.npy'))
        values = np.random.rand(points.shape[0])
        tri = qhull.Delaunay(points)

        # This should not hang
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                "Gradient estimation did not converge",
                interpnd.GradientEstimationWarning
            )
            interpnd.estimate_gradients_2d_global(tri, values, maxiter=1)


@make_xp_test_case(CloughTocher2DInterpolator)
class TestCloughTocher2DInterpolator:

    def _check_accuracy(self, func, xp, x=None, tol=1e-6, alternate=False,
                        rescale=False, **kw):
        rng = np.random.RandomState(1234)
        # np.random.seed(1234)
        if x is None:
            x = np.array([(0, 0), (0, 1),
                          (1, 0), (1, 1), (0.25, 0.75), (0.6, 0.8),
                          (0.5, 0.2)],
                         dtype=float)
        x = xp.asarray(x)

        if not alternate:
            ip = CloughTocher2DInterpolator(x, func(x[:,0], x[:,1]),
                                                     tol=1e-6, rescale=rescale)
        else:
            ip = CloughTocher2DInterpolator((x[:,0], x[:,1]),
                                                     func(x[:,0], x[:,1]),
                                                     tol=1e-6, rescale=rescale)

        p = xp.asarray(rng.rand(50, 2))

        if not alternate:
            a = ip(p)
        else:
            a = ip(p[:,0], p[:,1])
        b = func(p[:,0], p[:,1])

        try:
            xp_assert_close(a, b, **kw)
        except AssertionError:
            print("_check_accuracy: abs(a-b):", abs(a - b))
            print("ip.grad:", ip.grad)
            raise

    def test_linear_smoketest(self, xp):
        # Should be exact for linear functions, independent of triangulation
        funcs = [
            lambda x, y: 0*x + 1,
            lambda x, y: 0 + x,
            lambda x, y: -2 + y,
            lambda x, y: 3 + 3*x + 14.15*y,
        ]

        for j, func in enumerate(funcs):
            self._check_accuracy(
                func, xp, tol=1e-13, atol=1e-7, rtol=1e-7, err_msg=f"Function {j}"
            )
            self._check_accuracy(
                func, xp, tol=1e-13, atol=1e-7, rtol=1e-7, alternate=True,
                err_msg=f"Function (alternate) {j}"
            )
            # check rescaling
            self._check_accuracy(
                func, xp, tol=1e-13, atol=1e-7, rtol=1e-7,
                err_msg=f"Function (rescaled) {j}", rescale=True
            )
            self._check_accuracy(
                func, xp, tol=1e-13, atol=1e-7, rtol=1e-7, alternate=True, rescale=True,
                err_msg=f"Function (alternate, rescaled) {j}"
            )

    def test_quadratic_smoketest(self, xp):
        # Should be reasonably accurate for quadratic functions
        funcs = [
            lambda x, y: x**2,
            lambda x, y: y**2,
            lambda x, y: x**2 - y**2,
            lambda x, y: x*y,
        ]

        for j, func in enumerate(funcs):
            self._check_accuracy(
                func, xp, tol=1e-9, atol=0.22, rtol=0, err_msg=f"Function {j}"
            )
            self._check_accuracy(
                func, xp, tol=1e-9, atol=0.22, rtol=0, err_msg=f"Function {j}",
                rescale=True
            )

    def test_tri_input(self):
        # Test at single points
        x = np.array([(0,0), (-0.5,-0.5), (-0.5,0.5), (0.5, 0.5), (0.25, 0.3)],
                     dtype=np.float64)
        y = np.arange(x.shape[0], dtype=np.float64)
        y = y - 3j*y

        tri = qhull.Delaunay(x)
        yi = CloughTocher2DInterpolator(tri, y)(x)
        assert_almost_equal(y, yi)

    def test_tri_input_rescale(self):
        # Test at single points
        x = np.array([(0,0), (-5,-5), (-5,5), (5, 5), (2.5, 3)],
                     dtype=np.float64)
        y = np.arange(x.shape[0], dtype=np.float64)
        y = y - 3j*y

        tri = qhull.Delaunay(x)
        match = ("Rescaling is not supported when passing a "
                 "Delaunay triangulation as ``points``.")
        with pytest.raises(ValueError, match=match):
            CloughTocher2DInterpolator(tri, y, rescale=True)(x)

    @pytest.mark.xfail_xp_backends(
        "cupy", reason="https://github.com/cupy/cupy/issues/10549"
    )
    def test_tripoints_input_rescale(self, xp):
        # Test at single points
        x = np.array([(0,0), (-5,-5), (-5,5), (5, 5), (2.5, 3)],
                     dtype=np.float64)
        y = np.arange(x.shape[0], dtype=np.float64)
        y = y - 3j*y

        tri = qhull.Delaunay(x)
        points, x, y = xp.asarray(tri.points), xp.asarray(x), xp.asarray(y)
        yi = CloughTocher2DInterpolator(points, y)(x)
        yi_rescale = CloughTocher2DInterpolator(points, y, rescale=True)(x)
        assert_almost_equal(yi, yi_rescale)

    @pytest.mark.fail_slow(5)
    def test_dense(self, xp):
        # Should be more accurate for dense meshes
        funcs = [
            lambda x, y: x**2,
            lambda x, y: y**2,
            lambda x, y: x**2 - y**2,
            lambda x, y: x*y,
            lambda x, y: xp.cos(2*math.pi*x)*xp.sin(2*math.pi*y)
        ]

        rng = np.random.RandomState(4321)  # use a different seed than the check!
        grid = np.r_[np.array([(0,0), (0,1), (1,0), (1,1)], dtype=float),
                     rng.rand(30*30, 2)]

        for j, func in enumerate(funcs):
            self._check_accuracy(
                func, xp, x=grid, tol=1e-9, atol=5e-3, rtol=1e-2,
                err_msg=f"Function {j}"
            )
            self._check_accuracy(
                func, xp, x=grid, tol=1e-9, atol=5e-3, rtol=1e-2,
                err_msg=f"Function {j}", rescale=True
            )

    def test_wrong_ndim(self, xp):
        x = xp.asarray(np.random.randn(30, 3))
        y = xp.asarray(np.random.randn(30))
        assert_raises(ValueError, CloughTocher2DInterpolator, x, y)

    def test_pickle(self, xp):
        # Test at single points
        rng = np.random.RandomState(1234)
        x = xp.asarray(rng.rand(30, 2))
        y = xp.asarray(rng.rand(30) + 1j*rng.rand(30))

        ip = CloughTocher2DInterpolator(x, y)
        ip2 = pickle.loads(pickle.dumps(ip))

        assert_almost_equal(ip(0.5, 0.5), ip2(0.5, 0.5))

    def test_boundary_tri_symmetry(self):
        # Interpolation at neighbourless triangles should retain
        # symmetry with mirroring the triangle.

        # Equilateral triangle
        points = np.array([(0, 0), (1, 0), (0.5, np.sqrt(3)/2)])
        values = np.array([1, 0, 0])

        ip = CloughTocher2DInterpolator(points, values)

        # Set gradient to zero at vertices
        ip.grad[...] = 0

        # Interpolation should be symmetric vs. bisector
        alpha = 0.3
        p1 = np.array([0.5 * np.cos(alpha), 0.5 * np.sin(alpha)])
        p2 = np.array([0.5 * np.cos(np.pi/3 - alpha), 0.5 * np.sin(np.pi/3 - alpha)])

        v1 = ip(p1)
        v2 = ip(p2)
        xp_assert_close(v1, v2)

        # ... and affine invariant
        rng = np.random.RandomState(1)
        A = rng.randn(2, 2)
        b = rng.randn(2)

        points = A.dot(points.T).T + b[None,:]
        p1 = A.dot(p1) + b
        p2 = A.dot(p2) + b

        ip = CloughTocher2DInterpolator(points, values)
        ip.grad[...] = 0

        w1 = ip(p1)
        w2 = ip(p2)
        xp_assert_close(w1, v1)
        xp_assert_close(w2, v2)


@pytest.mark.parametrize("simplex_tolerance", [1, 10])
@pytest.mark.parametrize(
    "interpolation_class",
    [make_xp_pytest_param(LinearNDInterpolator),
     make_xp_pytest_param(CloughTocher2DInterpolator)]
)
def test_interp_from_boundary(interpolation_class, simplex_tolerance, xp):
    """Test that SciPy can interpolate to a regular grid from the boundary.

    Based on gh-21910
    """
    if is_cupy(xp) and simplex_tolerance != 1:
        pytest.skip("`simplex_tolerance` is not supported with CuPy")
    coords = np.block(
        [[0, np.arange(400, 500), np.zeros(100), 800],
         [0, np.zeros(100), np.arange(400, 500), 800]]
    )
    values = np.ones(202)
    interpolator = interpolation_class(xp.asarray(coords.T), xp.asarray(values))
    results = interpolator(
        xp.asarray(np.mgrid[:500, :500].T), simplex_tolerance=simplex_tolerance
    )
    num_nans = int(xp.sum(xp.astype(xp.isnan(results), xp.int64)))
    if simplex_tolerance == 1:
        # The default tolerance doesn't work when filling from a
        # dense boundary
        assert num_nans > 0
    else:
        # The larger tolerance allows QHull to assign a simplex
        # for each point
        assert num_nans == 0


@pytest.mark.parametrize("simplex_tolerance", [1, 10])
@pytest.mark.parametrize(
    "interpolator_factory",
    [make_xp_pytest_param(CloughTocher2DInterpolator),
     make_xp_pytest_param(LinearNDInterpolator)]
)
def test_reproduction_NaN_on_points_linear_combination(
    simplex_tolerance, interpolator_factory, xp
):
    """Test that SciPy can interpolate to the edge of a triangle.

    Based on gh-22831
    """
    if is_cupy(xp) and simplex_tolerance != 1:
        pytest.skip("`simplex_tolerance` is not supported with CuPy")
    inputs = np.array([[ 0.       ,  0.       ],
                      [ 0.       ,  0.008016],
                      [ 3.       , -2.       ]])
    values = np.ones(len(inputs))
    # Create the interpolator
    interpolator = interpolator_factory(xp.asarray(inputs), xp.asarray(values))
    t1 = 0.6
    p1 = inputs[0]
    p2 = inputs[2]
    point_on_edge = p1 + t1 * (p2 - p1)
    value = interpolator(*point_on_edge, simplex_tolerance=simplex_tolerance)
    if simplex_tolerance == 1:
        assert xp.isnan(value)
    else:
        assert xp.isfinite(value)


@pytest.mark.xfail_xp_backends(
    "cupy", reason="CuPy is missing simplex_tolerance"
)
@pytest.mark.parametrize("simplex_tolerance", [1, 10])
@pytest.mark.parametrize(
    "interpolator_factory",
    [make_xp_pytest_param(CloughTocher2DInterpolator),
     make_xp_pytest_param(LinearNDInterpolator)]
)
def test_reproduction_NaN_on_input_points(
        simplex_tolerance, interpolator_factory, xp
):
    """Test that SciPy can interpolate to the input points.

    Based on gh-21279.
    Should probably be generalized to a hypothesis test.
    """
    if is_cupy(xp) and simplex_tolerance != 1:
        pytest.skip("`simplex_tolerance` is not supported with CuPy")
    inputs = np.array([[-0.004167550182114899, 0.3422659245670766],
                       [-0.0015600025635140293, 0.2293516674374961],
                       [-0.0014546640482194341, 0.22508674815327132],
                       [-0.0014520968885052055, 0.2212277697065949]])
    values = np.ones_like(inputs[:, 0])
    interpolator = interpolator_factory(xp.asarray(inputs), xp.asarray(values))
    results = interpolator(xp.asarray(inputs), simplex_tolerance=simplex_tolerance)
    if simplex_tolerance == 1:
        assert xp.any(xp.isnan(results))
    else:
        assert xp.all(xp.isfinite(results))


def test_linear_nd_maxdims():
    # Regression test for gh-27160: ndim == 64 must not overflow stack buffer c,
    # and ndim > 64 must raise ValueError instead of crashing.
    ndim = 64
    pts = np.vstack([np.zeros((1, ndim)), np.eye(ndim)])
    vals = np.arange(ndim + 1, dtype=float)
    interp = LinearNDInterpolator(pts, vals)
    res = interp(pts.mean(axis=0, keepdims=True))
    xp_assert_close(res, np.array([vals.mean()]))

    pts_65 = np.vstack([np.zeros((1, 65)), np.eye(65)])
    with pytest.raises(ValueError, match="Need at most"):
        LinearNDInterpolator(pts_65, np.arange(66, dtype=float))

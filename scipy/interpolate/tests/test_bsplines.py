import os
import operator
import itertools
import math
import cmath
import threading
import copy
import pickle
import warnings
import sys

import numpy as np
from scipy._lib._array_api import (
    xp_assert_equal, xp_assert_close, concat_1d, make_xp_test_case,
    xp_ravel, xp_copy_to_numpy, array_namespace, is_cupy, xp_device
)
from scipy._lib._array_api_no_0d import xp_assert_close as xp_assert_close_no_0d
import scipy._external.array_api_extra as xpx
from pytest import raises as assert_raises
import pytest

from scipy.interpolate import (
        BSpline, BPoly, PPoly, make_interp_spline, make_lsq_spline,
        splev, splrep, splprep, splder, splantider, sproot, splint, insert,
        CubicSpline, NdBSpline, make_smoothing_spline, RegularGridInterpolator,
        make_lsq_ndbspline,
)
import scipy.linalg as sl
import scipy.sparse.linalg as ssl

from scipy.interpolate._bsplines import (_not_a_knot, _augknt, _compute_b_inv,
                                        _woodbury_algorithm, _periodic_knots,
                                         _make_interp_per_full_matr,
                                         _penalty_matrix_banded, _pspline_penalty,
                                         _solve_smoothing_spline_coefficients)
from scipy.interpolate._fitpack_repro import Fperiodic, root_rati

from scipy.interpolate import generate_knots, make_splrep, make_splprep

import scipy.interpolate._fitpack_impl as _impl
from scipy._lib._util import AxisError
from scipy._lib._testutils import _run_concurrent_barrier, IS_WASM

# XXX: move to the interpolate namespace
from scipy.interpolate._ndbspline import (
    _make_lsq_ndbspl, _make_lsq_ndbspl_from_grid, make_ndbspl
)

from scipy.interpolate import _fitpack as dfitpack
from scipy.interpolate import _bsplines as _b
from scipy.interpolate import _dierckx

skip_xp_backends = pytest.mark.skip_xp_backends
xfail_xp_backends = pytest.mark.xfail_xp_backends


@make_xp_test_case(BSpline)
class TestBSpline:

    def test_ctor(self, xp):
        # knots should be an ordered 1-D array of finite real numbers
        assert_raises((TypeError, ValueError), BSpline,
                **dict(t=[1, 1.j], c=[1.], k=0))
        with np.errstate(invalid='ignore'):
            assert_raises(ValueError, BSpline, **dict(t=[1, np.nan], c=[1.], k=0))
        assert_raises(ValueError, BSpline, **dict(t=[1, np.inf], c=[1.], k=0))
        assert_raises(ValueError, BSpline, **dict(t=[1, -1], c=[1.], k=0))
        assert_raises(ValueError, BSpline, **dict(t=[[1], [1]], c=[1.], k=0))

        # for n+k+1 knots and degree k need at least n coefficients
        assert_raises(ValueError, BSpline, **dict(t=[0, 1, 2], c=[1], k=0))
        assert_raises(ValueError, BSpline,
                **dict(t=[0, 1, 2, 3, 4], c=[1., 1.], k=2))

        # non-integer orders
        assert_raises(TypeError, BSpline,
                **dict(t=[0., 0., 1., 2., 3., 4.], c=[1., 1., 1.], k="cubic"))
        assert_raises(TypeError, BSpline,
                **dict(t=[0., 0., 1., 2., 3., 4.], c=[1., 1., 1.], k=2.5))

        # basic interval cannot have measure zero (here: [1..1])
        assert_raises(ValueError, BSpline,
                **dict(t=[0., 0, 1, 1, 2, 3], c=[1., 1, 1], k=2))

        # tck vs self.tck
        n, k = 11, 3
        t = xp.arange(n+k+1, dtype=xp.float64)
        c = xp.asarray(np.random.random(n))
        b = BSpline(t, c, k)

        xp_assert_close(t, b.t)
        xp_assert_close(c, b.c)
        assert k == b.k

    def test_tck(self):
        b = _make_random_spline()
        tck = b.tck

        xp_assert_close(b.t, tck[0], atol=1e-15, rtol=1e-15)
        xp_assert_close(b.c, tck[1], atol=1e-15, rtol=1e-15)
        assert b.k == tck[2]

        # b.tck is read-only
        with pytest.raises(AttributeError):
            b.tck = 'foo'

    def test_call_namespace(self, xp):
        # similar to test_degree_0 below, only parametrized with xp
        # (test_degree_0 tests array-like inputs, which resolve to numpy)
        b = BSpline(t=xp.asarray([0, 1., 2]), c=xp.asarray([3., 4]), k=0)
        xx = xp.linspace(0, 2, 10)

        expected = xp.where(xx < 1., xp.asarray(3., dtype=xp.float64), 4.0)
        xp_assert_close(b(xx), expected)

    @pytest.mark.skip_xp_backends(
        skip_meta=True,
        reason='namespace identity cannot hold for the pinning wrapper')
    def test_attributes_have_correct_namespace(self, xp):
        b = BSpline(t=xp.asarray([0, 1., 2]), c=xp.asarray([3., 4]), k=0)
        assert array_namespace(b.t) is xp
        assert array_namespace(b.c) is xp

    def test_degree_0(self):
        xx = np.linspace(0, 1, 10)

        b = BSpline(t=[0, 1], c=[3.], k=0)
        xp_assert_close(b(xx), np.ones_like(xx) * 3.0)

        b = BSpline(t=[0, 0.35, 1], c=[3, 4], k=0)
        xp_assert_close(b(xx), np.where(xx < 0.35, 3.0, 4.0))

    def test_degree_1(self, xp):
        t = xp.asarray([0, 1, 2, 3, 4])
        c = xp.asarray([1.0, 2, 3])
        k = 1
        b = BSpline(t, c, k)

        x = xp.linspace(1.0, 3.0, 50, dtype=xp.float64)
        xp_assert_close(
            b(x),
            c[0]*B_012(x, xp=xp) + c[1]*B_012(x-1, xp=xp) + c[2]*B_012(x-2, xp=xp),
            atol=1e-14
        )
        x_np, t_np, c_np = map(xp_copy_to_numpy, (x, t, c))
        splev_result = splev(x_np, (t_np, c_np, k))
        xp_assert_close(b(x), xp.asarray(splev_result), atol=1e-14)

    def test_bernstein(self, xp):
        # a special knot vector: Bernstein polynomials
        k = 3
        t = xp.asarray([0]*(k+1) + [1]*(k+1))
        c = xp.asarray([1., 2., 3., 4.])
        bp = BPoly(
            xp_copy_to_numpy(xp.reshape(c, (-1, 1))),
            xp_copy_to_numpy(xp.asarray([0, 1])),
        )
        bspl = BSpline(t, c, k)

        xx = xp.linspace(-1., 2., 10)
        xp_assert_close(
            bspl(xx, extrapolate=True),
            xp.asarray(bp(xp_copy_to_numpy(xx), extrapolate=True)),
            atol=1e-14,
        )

    @skip_xp_backends("dask.array", reason="_naive_eval is not dask-compatible")
    @skip_xp_backends("jax.numpy", reason="too slow; XXX a slow-if marker?")
    @skip_xp_backends("torch", reason="OOB on CI")
    def test_rndm_naive_eval(self, xp):
        # test random coefficient spline *on the base interval*,
        # t[k] <= x < t[-k-1]
        b = _make_random_spline(xp=xp)
        t, c, k = b.tck
        xx = xp.linspace(t[k], t[-k-1], 50)
        y_b = b(xx)
        y_n = xp.stack([_naive_eval(x, t, c, k, xp=xp) for x in xx])
        xp_assert_close(y_b, y_n, atol=1e-14)

        y_n2 = xp.stack([_naive_eval_2(x, t, c, k, xp=xp) for x in xx])
        xp_assert_close(y_b, y_n2, atol=1e-14)

    def test_rndm_splev(self):
        b = _make_random_spline()
        t, c, k = b.tck
        xx = np.linspace(t[k], t[-k-1], 50)
        xp_assert_close(b(xx), splev(xx, (t, c, k)), atol=1e-14)

    def test_rndm_splrep(self):
        rng = np.random.RandomState(1234)
        x = np.sort(rng.random(20))
        y = rng.random(20)

        tck = splrep(x, y)
        b = BSpline(*tck)

        t, k = b.t, b.k
        xx = np.linspace(t[k], t[-k-1], 80)
        xp_assert_close(b(xx), splev(xx, tck), atol=1e-14)

    def test_rndm_unity(self, xp):
        b = _make_random_spline(xp=xp)
        b.c = xp.ones_like(b.c)
        xx = xp.linspace(b.t[b.k], b.t[-b.k-1], 100, dtype=xp.float64)
        xp_assert_close(b(xx), xp.ones_like(xx))

    def test_vectorization(self, xp):
        rng = np.random.RandomState(1234)
        n, k = 22, 3
        t = np.sort(rng.random(n))
        c = rng.random(size=(n, 6, 7))
        t, c = map(xp.asarray, (t, c))
        b = BSpline(t, c, k)
        tm, tp = t[k], t[-k-1]
        xx = tm + (tp - tm) * xp.asarray(rng.random((3, 4, 5)))
        assert b(xx).shape == (3, 4, 5, 6, 7)

    def test_len_c(self):
        # for n+k+1 knots, only first n coefs are used.
        # and BTW this is consistent with FITPACK
        rng = np.random.RandomState(1234)
        n, k = 33, 3
        t = np.sort(rng.random(n+k+1))
        c = rng.random(n)

        # pad coefficients with random garbage
        c_pad = np.r_[c, rng.random(k+1)]

        b, b_pad = BSpline(t, c, k), BSpline(t, c_pad, k)

        dt = t[-1] - t[0]
        xx = np.linspace(t[0] - dt, t[-1] + dt, 50)
        xp_assert_close(b(xx), b_pad(xx), atol=1e-14)
        xp_assert_close(b(xx), splev(xx, (t, c, k)), atol=1e-14)
        xp_assert_close(b(xx), splev(xx, (t, c_pad, k)), atol=1e-14)

    def test_endpoints(self, num_parallel_threads):
        # base interval is closed
        b = _make_random_spline()
        t, _, k = b.tck
        tm, tp = t[k], t[-k-1]
        # atol = 1e-9 if num_parallel_threads == 1 else 1e-7
        for extrap in (True, False):
            xp_assert_close(b([tm, tp], extrap),
                            b([tm + 1e-10, tp - 1e-10], extrap), atol=1e-9, rtol=1e-7)

    def test_continuity(self, num_parallel_threads):
        # assert continuity at internal knots
        b = _make_random_spline()
        t, _, k = b.tck
        xp_assert_close(b(t[k+1:-k-1] - 1e-10), b(t[k+1:-k-1] + 1e-10),
                atol=1e-9)

    def test_extrap(self, xp):
        b = _make_random_spline(xp=xp)
        t, c, k = b.tck
        dt = t[-1] - t[0]
        xx = xp.linspace(t[k] - dt, t[-k-1] + dt, 50)
        mask = (t[k] < xx) & (xx < t[-k-1])

        # extrap has no effect within the base interval
        xp_assert_close(b(xx[mask], extrapolate=True),
                        b(xx[mask], extrapolate=False))

        # extrapolated values agree with FITPACK
        xx_np, t_np, c_np = map(xp_copy_to_numpy, (xx, t, c))
        splev_result = xp.asarray(splev(xx_np, (t_np, c_np, k), ext=0))
        xp_assert_close(b(xx, extrapolate=True), splev_result)

    def test_default_extrap(self):
        # BSpline defaults to extrapolate=True
        b = _make_random_spline()
        t, _, k = b.tck
        xx = [t[0] - 1, t[-1] + 1]
        yy = b(xx)
        assert not np.all(np.isnan(yy))

    def test_periodic_extrap(self, xp):
        rng = np.random.RandomState(1234)
        t = np.sort(rng.random(8))
        c = rng.random(4)
        t, c = map(xp.asarray, (t, c))
        k = 3
        b = BSpline(t, c, k, extrapolate='periodic')
        n = t.shape[0] - (k + 1)

        dt = t[-1] - t[0]
        xx = xp.linspace(t[k] - dt, t[n] + dt, 50)
        xy = t[k] + (xx - t[k]) % (t[n] - t[k])
        xy_np, t_np, c_np = map(xp_copy_to_numpy, (xy, t, c))
        atol = 1e-12 if xpx.default_dtype(xp) == xp.float64 else 2e-7
        xp_assert_close(
            b(xx), xp.asarray(splev(xy_np, (t_np, c_np, k))), atol=atol
        )

        # Direct check
        xx = xp.asarray([-1, 0, 0.5, 1])
        xy = t[k] + (xx - t[k]) % (t[n] - t[k])
        xp_assert_close(
            b(xx, extrapolate='periodic'),
            b(xy, extrapolate=True),
            atol=1e-14 if xpx.default_dtype(xp) == xp.float64 else 5e-7
        )

    def test_ppoly(self):
        b = _make_random_spline()
        t, c, k = b.tck
        pp = PPoly.from_spline((t, c, k))

        xx = np.linspace(t[k], t[-k], 100)
        xp_assert_close(b(xx), pp(xx), atol=1e-14, rtol=1e-14)

    def test_derivative_rndm(self):
        b = _make_random_spline()
        t, c, k = b.tck
        xx = np.linspace(t[0], t[-1], 50)
        xx = np.r_[xx, t]

        for der in range(1, k+1):
            yd = splev(xx, (t, c, k), der=der)
            xp_assert_close(yd, b(xx, nu=der), atol=1e-14)

        # higher derivatives all vanish
        xp_assert_close(b(xx, nu=k+1), np.zeros_like(xx), atol=1e-14)

    def test_derivative_jumps(self):
        # example from de Boor, Chap IX, example (24)
        # NB: knots augmented & corresp coefs are zeroed out
        # in agreement with the convention (29)
        k = 2
        t = [-1, -1, 0, 1, 1, 3, 4, 6, 6, 6, 7, 7]
        rng = np.random.RandomState(1234)
        c = np.r_[0, 0, rng.random(5), 0, 0]
        b = BSpline(t, c, k)

        # b is continuous at x != 6 (triple knot)
        x = np.asarray([1, 3, 4, 6])
        xp_assert_close(b(x[x != 6] - 1e-10),
                        b(x[x != 6] + 1e-10))
        assert not np.allclose(b(6.-1e-10), b(6+1e-10))

        # 1st derivative jumps at double knots, 1 & 6:
        x0 = np.asarray([3, 4])
        xp_assert_close(b(x0 - 1e-10, nu=1),
                        b(x0 + 1e-10, nu=1))
        x1 = np.asarray([1, 6])
        assert not np.allclose(b(x1 - 1e-10, nu=1), b(x1 + 1e-10, nu=1))

        # 2nd derivative is not guaranteed to be continuous either
        assert not np.allclose(b(x - 1e-10, nu=2), b(x + 1e-10, nu=2))

    @skip_xp_backends("cupy", reason="CuPy doesn't raise")
    def test_basis_element_invalid_too_short(self, xp):
        # There should be at least 2 knots
        assert_raises(ValueError, BSpline.basis_element, **dict(t=xp.asarray([0])))
        assert_raises(ValueError, BSpline.basis_element, **dict(t=xp.asarray([])))

    def test_basis_element_quadratic(self, xp):
        xx = xp.linspace(-1, 4, 20)
        b = BSpline.basis_element(t=xp.asarray([0, 1, 2, 3]))

        xx_np, t_np, c_np = map(xp_copy_to_numpy, (xx, b.t, b.c))
        splev_result = xp.asarray(splev(xx_np, (t_np, c_np, b.k)))
        xp_assert_close(b(xx), splev_result, atol=1e-14)

        atol=1e-14 if xpx.default_dtype(xp) == xp.float64 else 1e-7
        xp_assert_close(b(xx), xp.asarray(B_0123(xx), dtype=xp.float64), atol=atol)

        b = BSpline.basis_element(t=xp.asarray([0, 1, 1, 2]))
        xx = xp.linspace(0, 2, 10, dtype=xp.float64)
        xp_assert_close(b(xx),
                xp.where(xx < 1, xx*xx, (2.-xx)**2), atol=1e-14)

    def test_basis_element_rndm(self):
        b = _make_random_spline()
        t, c, k = b.tck
        xx = np.linspace(t[k], t[-k-1], 20)
        xp_assert_close(b(xx), _sum_basis_elements(xx, t, c, k), atol=1e-14)

    def test_cmplx(self):
        b = _make_random_spline()
        t, c, k = b.tck
        cc = c * (1. + 3.j)

        b = BSpline(t, cc, k)
        b_re = BSpline(t, b.c.real, k)
        b_im = BSpline(t, b.c.imag, k)

        xx = np.linspace(t[k], t[-k-1], 20)
        xp_assert_close(b(xx).real, b_re(xx), atol=1e-14)
        xp_assert_close(b(xx).imag, b_im(xx), atol=1e-14)

    def test_nan(self, xp):
        # nan in, nan out.
        b = BSpline.basis_element(xp.asarray([0, 1, 1, 2]))
        assert xp.isnan(b(xp.nan))

    def test_derivative_method(self, xp):
        b = _make_random_spline(k=5, xp=xp)
        t, c, k = b.tck
        b0 = BSpline(t, c, k)
        xx = xp.linspace(t[k], t[-k-1], 20)
        for j in range(1, k):
            b = b.derivative()
            xp_assert_close(b0(xx, j), b(xx), atol=1e-12, rtol=1e-12)

    def test_antiderivative_method(self, xp):
        b = _make_random_spline(xp=xp)
        t, c, k = b.tck
        xx = xp.linspace(t[k], t[-k-1], 20)
        xp_assert_close(b.antiderivative().derivative()(xx),
                        b(xx), atol=1e-14, rtol=1e-14)

        # repeat with N-D array for c
        c = xp.stack((c, c, c), axis=1)
        c = xp.stack((c, c), axis=2)
        b = BSpline(t, c, k)
        xp_assert_close(b.antiderivative().derivative()(xx),
                        b(xx), atol=1e-14, rtol=1e-14)

    def test_integral(self, xp):
        b = BSpline.basis_element(xp.asarray([0, 1, 2]))  # x for x < 1 else 2 - x
        assert math.isclose(b.integrate(0, 1), 0.5, abs_tol=1e-14)
        assert math.isclose(b.integrate(1, 0), -1 * 0.5, abs_tol=1e-14)
        assert math.isclose(b.integrate(1, 0), -0.5, abs_tol=1e-14)


        assert math.isclose(b.integrate(0, 1), 0.5, abs_tol=1e-14)
        assert math.isclose(b.integrate(1, 0), -1 * 0.5, abs_tol=1e-14)
        assert math.isclose(b.integrate(1, 0), -0.5, abs_tol=1e-14)

        # extrapolate or zeros outside of [0, 2]; default is yes
        assert math.isclose(b.integrate(-1, 1), 0.0, abs_tol=1e-14)
        assert math.isclose(b.integrate(-1, 1, extrapolate=True), 0.0, abs_tol=1e-14)
        assert math.isclose(b.integrate(-1, 1, extrapolate=False), 0.5, abs_tol=1e-14)
        assert math.isclose(b.integrate(1, -1, extrapolate=False), -0.5, abs_tol=1e-14)

        # Test ``_fitpack._splint()``
        assert math.isclose(b.integrate(1, -1, extrapolate=False),
                            _impl.splint(1, -1, map(xp_copy_to_numpy, b.tck)),
                            abs_tol=1e-14)

    @xfail_xp_backends("cupy", reason="CuPy periodic extrapolation seems broken")
    def test_integral_periodic(self, xp):
        # Test ``extrapolate='periodic'``.
        b = BSpline.basis_element(xp.asarray([0, 1, 2]))  # x for x < 1 else 2 - x
        b.extrapolate = 'periodic'
        i = b.antiderivative()
        period_int = xp.asarray(i(2) - i(0), dtype=xp.float64)

        assert math.isclose(b.integrate(0, 2), period_int)
        assert math.isclose(b.integrate(2, 0), -1 * period_int)
        assert math.isclose(b.integrate(-9, -7), period_int)
        assert math.isclose(b.integrate(-8, -4), 2 * period_int)

        xp_assert_close(b.integrate(0.5, 1.5),
                        xp.asarray(i(1.5) - i(0.5)))
        xp_assert_close(b.integrate(1.5, 3),
                        xp.asarray(i(1) - i(0) + i(2) - i(1.5)))
        xp_assert_close(b.integrate(1.5 + 12, 3 + 12),
                        xp.asarray(i(1) - i(0) + i(2) - i(1.5)))
        xp_assert_close(b.integrate(1.5, 3 + 12),
                        xp.asarray(i(1) - i(0) + i(2) - i(1.5) + 6 * period_int))

        xp_assert_close(b.integrate(0, -1), xp.asarray(i(0) - i(1)))
        xp_assert_close(b.integrate(-9, -10), xp.asarray(i(0) - i(1)))
        xp_assert_close(b.integrate(0, -9),
                        xp.asarray(i(1) - i(2) - 4 * period_int))

    def test_integrate_ppoly(self):
        # test .integrate method to be consistent with PPoly.integrate
        x = [0, 1, 2, 3, 4]
        b = make_interp_spline(x, x)
        b.extrapolate = 'periodic'
        p = PPoly.from_spline(b)

        for x0, x1 in [(-5, 0.5), (0.5, 5), (-4, 13)]:
            xp_assert_close(b.integrate(x0, x1),
                            p.integrate(x0, x1))

    def test_integrate_0D_always(self):
        # make sure the result is always a 0D array (not a python scalar)
        b = BSpline.basis_element([0, 1, 2])
        for extrapolate in (True, False):
            res = b.integrate(0, 1, extrapolate=extrapolate)
            assert isinstance(res, np.ndarray)
            assert res.ndim == 0

    def test_subclassing(self):
        # classmethods should not decay to the base class
        class B(BSpline):
            pass

        b = B.basis_element([0, 1, 2, 2])
        assert b.__class__ == B
        assert b.derivative().__class__ == B
        assert b.antiderivative().__class__ == B

    @pytest.mark.parametrize('axis', range(-4, 4))
    def test_axis(self, axis, xp):
        n, k = 22, 3
        t = xp.linspace(0, 1, n + k + 1)
        sh = [6, 7, 8]
        # We need the positive axis for some of the indexing and slices used
        # in this test.
        pos_axis = axis % 4
        sh.insert(pos_axis, n)   # [22, 6, 7, 8] etc
        sh = tuple(sh)
        rng = np.random.RandomState(1234)
        c = xp.asarray(rng.random(size=sh))
        b = BSpline(t, c, k, axis=axis)
        assert b.c.shape == (sh[pos_axis],) + sh[:pos_axis] + sh[pos_axis+1:]

        xp = rng.random((3, 4, 5))
        assert b(xp).shape == sh[:pos_axis] + xp.shape + sh[pos_axis+1:]

        # -c.ndim <= axis < c.ndim
        for ax in [-c.ndim - 1, c.ndim]:
            assert_raises(AxisError, BSpline,
                          **dict(t=t, c=c, k=k, axis=ax))

        # derivative, antiderivative keeps the axis
        for b1 in [BSpline(t, c, k, axis=axis).derivative(),
                   BSpline(t, c, k, axis=axis).derivative(2),
                   BSpline(t, c, k, axis=axis).antiderivative(),
                   BSpline(t, c, k, axis=axis).antiderivative(2)]:
            assert b1.axis == b.axis

    def test_neg_axis(self, xp):
        k = 2
        t = xp.asarray([0, 1, 2, 3, 4, 5, 6])
        c = xp.asarray([[-1, 2, 0, -1], [2, 0, -3, 1]])

        spl = BSpline(t, c, k, axis=-1)
        spl0 = BSpline(t, c[0, :], k)
        spl1 = BSpline(t, c[1, :], k)
        xp_assert_equal(spl(2.5), xp.stack([spl0(2.5), spl1(2.5)]))

    def test_design_matrix_bc_types(self):
        '''
        Splines with different boundary conditions are built on different
        types of vectors of knots. As far as design matrix depends only on
        vector of knots, `k` and `x` it is useful to make tests for different
        boundary conditions (and as following different vectors of knots).
        '''
        def run_design_matrix_tests(n, k, bc_type):
            '''
            To avoid repetition of code the following function is provided.
            '''
            rng = np.random.RandomState(1234)
            x = np.sort(rng.random_sample(n) * 40 - 20)
            y = rng.random_sample(n) * 40 - 20
            if bc_type == "periodic":
                y[0] = y[-1]

            bspl = make_interp_spline(x, y, k=k, bc_type=bc_type)

            c = np.eye(len(bspl.t) - k - 1)
            des_matr_def = BSpline(bspl.t, c, k)(x)
            des_matr_csr = BSpline.design_matrix(x,
                                                 bspl.t,
                                                 k).toarray()
            xp_assert_close(des_matr_csr @ bspl.c, y, atol=1e-14)
            xp_assert_close(des_matr_def, des_matr_csr, atol=1e-14)

        # "clamped" and "natural" work only with `k = 3`
        n = 11
        k = 3
        for bc in ["clamped", "natural"]:
            run_design_matrix_tests(n, k, bc)

        # "not-a-knot" works with odd `k`
        for k in range(3, 8, 2):
            run_design_matrix_tests(n, k, "not-a-knot")

        # "periodic" works with any `k` (even more than `n`)
        n = 5  # smaller `n` to test `k > n` case
        for k in range(2, 7):
            run_design_matrix_tests(n, k, "periodic")

    @pytest.mark.parametrize('extrapolate', [False, True, 'periodic'])
    @pytest.mark.parametrize('degree', range(5))
    def test_design_matrix_same_as_BSpline_call(self, extrapolate, degree):
        """Test that design_matrix(x) is equivalent to BSpline(..)(x)."""
        rng = np.random.RandomState(1234)
        x = rng.random_sample(10 * (degree + 1))
        xmin, xmax = np.amin(x), np.amax(x)
        k = degree
        t = np.r_[np.linspace(xmin - 2, xmin - 1, degree),
                  np.linspace(xmin, xmax, 2 * (degree + 1)),
                  np.linspace(xmax + 1, xmax + 2, degree)]
        c = np.eye(len(t) - k - 1)
        bspline = BSpline(t, c, k, extrapolate)
        xp_assert_close(
            bspline(x), BSpline.design_matrix(x, t, k, extrapolate).toarray()
        )

        # extrapolation regime
        x = np.array([xmin - 10, xmin - 1, xmax + 1.5, xmax + 10])
        if not extrapolate:
            with pytest.raises(ValueError):
                BSpline.design_matrix(x, t, k, extrapolate)
        else:
            xp_assert_close(
                bspline(x),
                BSpline.design_matrix(x, t, k, extrapolate).toarray()
            )

    def test_design_matrix_x_shapes(self):
        # test for different `x` shapes
        rng = np.random.RandomState(1234)
        n = 10
        k = 3
        x = np.sort(rng.random_sample(n) * 40 - 20)
        y = rng.random_sample(n) * 40 - 20

        bspl = make_interp_spline(x, y, k=k)
        for i in range(1, 4):
            xc = x[:i]
            yc = y[:i]
            des_matr_csr = BSpline.design_matrix(xc,
                                                 bspl.t,
                                                 k).toarray()
            xp_assert_close(des_matr_csr @ bspl.c, yc, atol=1e-14)

    def test_design_matrix_t_shapes(self):
        # test for minimal possible `t` shape
        t = [1., 1., 1., 2., 3., 4., 4., 4.]
        des_matr = BSpline.design_matrix(2., t, 3).toarray()
        xp_assert_close(des_matr,
                        [[0.25, 0.58333333, 0.16666667, 0.]],
                        atol=1e-14)

    def test_design_matrix_asserts(self):
        rng = np.random.RandomState(1234)
        n = 10
        k = 3
        x = np.sort(rng.random_sample(n) * 40 - 20)
        y = rng.random_sample(n) * 40 - 20
        bspl = make_interp_spline(x, y, k=k)
        # invalid vector of knots (should be a 1D non-descending array)
        # here the actual vector of knots is reversed, so it is invalid
        with assert_raises(ValueError):
            BSpline.design_matrix(x, bspl.t[::-1], k)
        k = 2
        t = [0., 1., 2., 3., 4., 5.]
        x = [1., 2., 3., 4.]
        # out of bounds
        with assert_raises(ValueError):
            BSpline.design_matrix(x, t, k)

    @pytest.mark.parametrize('bc_type', ['natural', 'clamped',
                                         'periodic', 'not-a-knot'])
    def test_from_power_basis(self, bc_type):
        # TODO: convert CubicSpline
        rng = np.random.RandomState(1234)
        x = np.sort(rng.random(20))
        y = rng.random(20)
        if bc_type == 'periodic':
            y[-1] = y[0]
        cb = CubicSpline(x, y, bc_type=bc_type)
        bspl = BSpline.from_power_basis(cb, bc_type=bc_type)
        xx = np.linspace(0, 1, 20)
        xp_assert_close(cb(xx), bspl(xx), atol=1e-15)
        bspl_new = make_interp_spline(x, y, bc_type=bc_type)
        xp_assert_close(bspl.c, bspl_new.c, atol=1e-15)

    @pytest.mark.parametrize('bc_type', ['natural', 'clamped',
                                         'periodic', 'not-a-knot'])
    def test_from_power_basis_complex(self, bc_type):
        # TODO: convert CubicSpline
        rng = np.random.RandomState(1234)
        x = np.sort(rng.random(20))
        y = rng.random(20) + rng.random(20) * 1j
        if bc_type == 'periodic':
            y[-1] = y[0]
        cb = CubicSpline(x, y, bc_type=bc_type)
        bspl = BSpline.from_power_basis(cb, bc_type=bc_type)
        bspl_new_real = make_interp_spline(x, y.real, bc_type=bc_type)
        bspl_new_imag = make_interp_spline(x, y.imag, bc_type=bc_type)
        xp_assert_close(bspl.c, bspl_new_real.c + 1j * bspl_new_imag.c, atol=1e-15)

    def test_from_power_basis_exmp(self):
        '''
        For x = [0, 1, 2, 3, 4] and y = [1, 1, 1, 1, 1]
        the coefficients of Cubic Spline in the power basis:

        $[[0, 0, 0, 0, 0],\\$
        $[0, 0, 0, 0, 0],\\$
        $[0, 0, 0, 0, 0],\\$
        $[1, 1, 1, 1, 1]]$

        It could be shown explicitly that coefficients of the interpolating
        function in B-spline basis are c = [1, 1, 1, 1, 1, 1, 1]
        '''
        x = np.array([0, 1, 2, 3, 4])
        y = np.array([1, 1, 1, 1, 1])
        bspl = BSpline.from_power_basis(CubicSpline(x, y, bc_type='natural'),
                                        bc_type='natural')
        xp_assert_close(bspl.c, [1.0, 1, 1, 1, 1, 1, 1], atol=1e-15)

    def test_read_only(self):
        # BSpline must work on read-only knots and coefficients.
        t = np.array([0, 1])
        c = np.array([3.0])
        t.setflags(write=False)
        c.setflags(write=False)

        xx = np.linspace(0, 1, 10)
        xx.setflags(write=False)

        b = BSpline(t=t, c=c, k=0)
        xp_assert_close(b(xx), np.ones_like(xx) * 3.0)

    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    def test_concurrency(self, xp):
        # Check that no segfaults appear with concurrent access to BSpline
        b = _make_random_spline(xp=xp)

        def worker_fn(_, b):
            t, _, k = b.tck
            xx = xp.linspace(t[k], t[-k-1], 10000)
            b(xx)

        _run_concurrent_barrier(10, worker_fn, b)


    @pytest.mark.xfail(
        sys.platform == "cygwin",
        reason="threading.get_native_id not implemented",
        raises=AttributeError
    )
    def test_memmap(self, tmpdir):
        # Make sure that memmaps can be used as t and c attributes after the
        # spline has been constructed. This is similar to what happens in a
        # scikit-learn context, where joblib can create read-only memmap to
        # share objects between workers. For more details, see
        # https://github.com/scipy/scipy/issues/22143
        b = _make_random_spline()
        xx = np.linspace(0, 1, 10)

        expected = b(xx)

        tid = threading.get_native_id()
        t_mm = np.memmap(str(tmpdir.join(f't{tid}.dat')), mode='w+',
                         dtype=b.t.dtype, shape=b.t.shape)
        t_mm[:] = b.t
        c_mm = np.memmap(str(tmpdir.join(f'c{tid}.dat')), mode='w+',
                         dtype=b.c.dtype, shape=b.c.shape)
        c_mm[:] = b.c
        b.t = t_mm
        b.c = c_mm

        xp_assert_close(b(xx), expected)


@make_xp_test_case((BSpline, "insert_knot"))
class TestInsert:

    @pytest.mark.parametrize('xval', [0.0, 1.0, 2.5, 4, 6.5, 7.0])
    def test_insert(self, xval, xp):
        # insert a knot, incl edges (0.0, 7.0) and exactly at an existing knot (4.0)
        x = xp.arange(8, dtype=xp.float64)
        y = xp.sin(x)**3
        spl = make_interp_spline(x, y, k=3)

        tck = (xp_copy_to_numpy(spl.t), xp_copy_to_numpy(spl.c), spl.k)
        spl_1f = BSpline(*insert(xval, tck))     # FITPACK
        spl_1 = spl.insert_knot(xval)

        xp_assert_close(spl_1.t, xp.asarray(spl_1f.t), atol=1e-15)
        xp_assert_close(spl_1.c, xp.asarray(spl_1f.c[:-spl.k-1]), atol=1e-15)

        # knot insertion preserves values, unless multiplicity >= k+1
        xx = x if xval != x[-1] else x[:-1]
        xx = xp.concat((xx, 0.5*(x[1:] + x[:-1])))
        xp_assert_close(spl(xx), spl_1(xx), atol=1e-15)

        # ... repeat with ndim > 1
        y1 = xp.cos(x)**3
        spl_y1 = make_interp_spline(x, y1, k=3)
        spl_yy = make_interp_spline(x, xp.stack((y, y1), axis=1), k=3)
        spl_yy1 = spl_yy.insert_knot(xval)

        xp_assert_close(spl_yy1.t, spl_1.t, atol=1e-15)
        xp_assert_close(
            spl_yy1.c,
            xp.stack((spl.insert_knot(xval).c, spl_y1.insert_knot(xval).c), axis=1),
            atol=1e-15
        )

        xx = x if xval != x[-1] else x[:-1]
        xx = xp.concat((xx, 0.5*(x[1:] + x[:-1])))
        xp_assert_close(spl_yy(xx), spl_yy1(xx), atol=1e-15)


    @pytest.mark.parametrize(
        'xval, m', [(0.0, 2), (1.0, 3), (1.5, 5), (4, 2), (7.0, 2)]
    )
    def test_insert_multi(self, xval, m, xp):
        x = xp.arange(8, dtype=xp.float64)
        y = xp.sin(x)**3
        spl = make_interp_spline(x, y, k=3)

        spl_1f = BSpline(
            *insert(
                xval, (xp_copy_to_numpy(spl.t), xp_copy_to_numpy(spl.c), spl.k), m=m
            )
        )
        spl_1 = spl.insert_knot(xval, m)

        xp_assert_close(spl_1.t, xp.asarray(spl_1f.t), atol=1e-15)
        xp_assert_close(spl_1.c, xp.asarray(spl_1f.c[:-spl.k-1]), atol=1e-15)

        xx = x if xval != x[-1] else x[:-1]
        xx = xp.concat((xx, 0.5*(x[1:] + x[:-1])))
        xp_assert_close(spl(xx), spl_1(xx), atol=1e-15)

    def test_insert_random(self, xp):
        rng = np.random.default_rng(12345)
        n, k = 11, 3

        t = xp.asarray(np.sort(rng.uniform(size=n+k+1)))
        c = xp.asarray(rng.uniform(size=(n, 3, 2)))
        spl = BSpline(t, c, k)

        xv = xp.asarray(rng.uniform(low=t[k+1], high=t[-k-1]))
        spl_1 = spl.insert_knot(xv)

        xx = xp.asarray(rng.uniform(low=t[k+1], high=t[-k-1], size=33))
        xp_assert_close(spl(xx), spl_1(xx), atol=1e-15)

    @pytest.mark.parametrize('xv', [0, 0.1, 2.0, 4.0, 4.5,      # l.h. edge
                                    5.5, 6.0, 6.1, 7.0]         # r.h. edge
    )
    def test_insert_periodic(self, xv, xp):
        x = xp.arange(8, dtype=xp.float64)
        y = xp.sin(x)**3
        t, c, k = splrep(x, y, k=3)
        t, c = map(xp.asarray, (t, c))
        spl = BSpline(t, c, k, extrapolate="periodic")

        spl_1 = spl.insert_knot(xv)
        tf, cf, k = insert(xv, spl.tck, per=True)

        xp_assert_close(spl_1.t, xp.asarray(tf), atol=1e-15)
        xp_assert_close(spl_1.c[:-k-1], xp.asarray(cf[:-k-1]), atol=1e-15)

        xx_np = np.random.default_rng(1234).uniform(low=0, high=7, size=41)
        xx = xp.asarray(xx_np)
        xp_assert_close(spl_1(xx), xp.asarray(splev(xx_np, (tf, cf, k))), atol=1e-15)

    @pytest.mark.parametrize('extrapolate', [None, 'periodic'])
    def test_complex(self, extrapolate, xp):
        x = xp.arange(8, dtype=xp.float64) * 2 * np.pi
        y_re, y_im = xp.sin(x), xp.cos(x)

        spl = make_interp_spline(x, y_re + 1j*y_im, k=3)
        spl.extrapolate = extrapolate

        spl_re = make_interp_spline(x, y_re, k=3)
        spl_re.extrapolate = extrapolate

        spl_im = make_interp_spline(x, y_im, k=3)
        spl_im.extrapolate = extrapolate

        xv = 3.5
        spl_1 = spl.insert_knot(xv)
        spl_1re = spl_re.insert_knot(xv)
        spl_1im = spl_im.insert_knot(xv)

        xp_assert_close(spl_1.t, spl_1re.t, atol=1e-15)
        xp_assert_close(spl_1.t, spl_1im.t, atol=1e-15)
        xp_assert_close(spl_1.c, spl_1re.c + 1j*spl_1im.c, atol=1e-15)

    def test_insert_periodic_too_few_internal_knots(self):
        # both FITPACK and spl.insert_knot raise when there's not enough
        # internal knots to make a periodic extension.
        # Below the internal knots are 2, 3,    , 4, 5
        #                                     ^
        #                              2, 3, 3.5, 4, 5
        #   so two knots from each side from the new one, while need at least
        #   from either left or right.
        xv = 3.5
        k = 3
        t = np.array([0]*(k+1) + [2, 3, 4, 5] + [7]*(k+1))
        c = np.ones(len(t) - k - 1)
        spl = BSpline(t, c, k, extrapolate="periodic")

        with assert_raises(ValueError):
            insert(xv, (t, c, k), per=True)

        with assert_raises(ValueError):
            spl.insert_knot(xv)

    def test_insert_no_extrap(self):
        k = 3
        t = np.array([0]*(k+1) + [2, 3, 4, 5] + [7]*(k+1))
        c = np.ones(len(t) - k - 1)
        spl = BSpline(t, c, k)

        with assert_raises(ValueError):
            spl.insert_knot(-1)

        with assert_raises(ValueError):
            spl.insert_knot(8)

        with assert_raises(ValueError):
            spl.insert_knot(3, m=0)


def test_knots_multiplicity():
    # Take a spline w/ random coefficients, throw in knots of varying
    # multiplicity.

    def check_splev(b, j, der=0, atol=1e-14, rtol=1e-14):
        # check evaluations against FITPACK, incl extrapolations
        t, c, k = b.tck
        x = np.unique(t)
        x = np.r_[t[0]-0.1, 0.5*(x[1:] + x[:1]), t[-1]+0.1]
        xp_assert_close(splev(x, (t, c, k), der), b(x, der),
                atol=atol, rtol=rtol, err_msg=f'der = {der}  k = {b.k}')

    # test loop itself
    # [the index `j` is for interpreting the traceback in case of a failure]
    for k in [1, 2, 3, 4, 5]:
        b = _make_random_spline(k=k)
        for j, b1 in enumerate(_make_multiples(b)):
            check_splev(b1, j)
            for der in range(1, k+1):
                check_splev(b1, j, der, 1e-12, 1e-12)


def _naive_B(x, k, i, t):
    """
    Naive way to compute B-spline basis functions. Useful only for testing!
    computes B(x; t[i],..., t[i+k+1])
    """
    if k == 0:
        return 1.0 if t[i] <= x < t[i+1] else 0.0
    if t[i+k] == t[i]:
        c1 = 0.0
    else:
        c1 = (x - t[i])/(t[i+k] - t[i]) * _naive_B(x, k-1, i, t)
    if t[i+k+1] == t[i+1]:
        c2 = 0.0
    else:
        c2 = (t[i+k+1] - x)/(t[i+k+1] - t[i+1]) * _naive_B(x, k-1, i+1, t)
    return (c1 + c2)


def _naive_eval(x, t, c, k, *, xp):
    """
    Naive B-spline evaluation. Useful only for testing!
    """
    if x == t[k]:
        i = k
    else:
        i = xp.searchsorted(t, x) - 1

    assert t[i] <= x <= t[i+1]
    assert i >= k and i < t.shape[0] - k
    return sum(c[i-j] * _naive_B(x, k, i-j, t) for j in range(0, k+1))


def _naive_eval_2(x, t, c, k, *, xp):
    """Naive B-spline evaluation, another way."""
    n = t.shape[0] - (k+1)
    assert n >= k+1
    assert c.shape[0] >= n
    assert t[k] <= x <= t[n]
    return sum(c[i] * _naive_B(x, k, i, t) for i in range(n))


def _sum_basis_elements(x, t, c, k):
    n = len(t) - (k+1)
    assert n >= k+1
    assert c.shape[0] >= n
    s = 0.
    for i in range(n):
        b = BSpline.basis_element(t[i:i+k+2], extrapolate=False)(x)
        s += c[i] * np.nan_to_num(b)   # zero out out-of-bounds elements
    return s


def B_012(x, xp=np):
    """ A linear B-spline function B(x | 0, 1, 2)."""
    x = np.atleast_1d(xp_copy_to_numpy(x))
    result = np.piecewise(x, [(x < 0) | (x > 2),
                            (x >= 0) & (x < 1),
                            (x >= 1) & (x <= 2)],
                           [lambda x: 0., lambda x: x, lambda x: 2.-x])
    return xp.asarray(result)


def B_0123(x, der=0):
    """A quadratic B-spline function B(x | 0, 1, 2, 3)."""
    x = np.atleast_1d(xp_copy_to_numpy(x))
    conds = [x < 1, (x > 1) & (x < 2), x > 2]
    if der == 0:
        funcs = [lambda x: x*x/2.,
                 lambda x: 3./4 - (x-3./2)**2,
                 lambda x: (3.-x)**2 / 2]
    elif der == 2:
        funcs = [lambda x: 1.,
                 lambda x: -2.,
                 lambda x: 1.]
    else:
        raise ValueError(f'never be here: der={der}')
    pieces = np.piecewise(x, conds, funcs)
    return pieces


def _make_random_spline(n=35, k=3, xp=np):
    rng = np.random.RandomState(123)
    t = np.sort(rng.random(n+k+1))
    c = rng.random(n)
    t, c = xp.asarray(t), xp.asarray(c)
    return BSpline.construct_fast(t, c, k)


def _make_multiples(b):
    """Increase knot multiplicity."""
    c, k = b.c, b.k

    t1 = b.t.copy()
    t1[17:19] = t1[17]
    t1[22] = t1[21]
    yield BSpline(t1, c, k)

    t1 = b.t.copy()
    t1[:k+1] = t1[0]
    yield BSpline(t1, c, k)

    t1 = b.t.copy()
    t1[-k-1:] = t1[-1]
    yield BSpline(t1, c, k)


class TestInterop:
    #
    # Test that FITPACK-based spl* functions can deal with BSpline objects
    #
    def setup_method(self):
        xx = np.linspace(0, 4.*np.pi, 41)
        yy = np.cos(xx)
        b = make_interp_spline(xx, yy)
        self.tck = (b.t, b.c, b.k)
        self.xx, self.yy, self.b = xx, yy, b

        self.xnew = np.linspace(0, 4.*np.pi, 21)

        c2 = np.c_[b.c, b.c, b.c]
        self.c2 = np.dstack((c2, c2))
        self.b2 = BSpline(b.t, self.c2, b.k)

    def test_splev(self):
        xnew, b, b2 = self.xnew, self.b, self.b2

        # check that splev works with 1-D array of coefficients
        # for array and scalar `x`
        xp_assert_close(splev(xnew, b),
                        b(xnew), atol=1e-15, rtol=1e-15)
        xp_assert_close(splev(xnew, b.tck),
                        b(xnew), atol=1e-15, rtol=1e-15)
        xp_assert_close(np.asarray([splev(x, b) for x in xnew]),
                        b(xnew), atol=1e-15, rtol=1e-15)

        # With N-D coefficients, there's a quirck:
        # splev(x, BSpline) is equivalent to BSpline(x)
        with assert_raises(ValueError, match="Calling splev.. with BSpline"):
            splev(xnew, b2)

        # However, splev(x, BSpline.tck) needs some transposes. This is because
        # BSpline interpolates along the first axis, while the legacy FITPACK
        # wrapper does list(map(...)) which effectively interpolates along the
        # last axis. Like so:
        sh = tuple(range(1, b2.c.ndim)) + (0,)   # sh = (1, 2, 0)
        cc = b2.c.transpose(sh)
        tck = (b2.t, cc, b2.k)
        xp_assert_close(np.asarray(splev(xnew, tck)),
                        b2(xnew).transpose(sh), atol=1e-15, rtol=1e-15)

    def test_splrep(self):
        x, y = self.xx, self.yy
        # test that "new" splrep is equivalent to _impl.splrep
        tck = splrep(x, y)
        t, c, k = _impl.splrep(x, y)
        xp_assert_close(tck[0], t, atol=1e-15)
        xp_assert_close(tck[1], c, atol=1e-15)
        assert tck[2] == k

        # also cover the `full_output=True` branch
        tck_f, _, _, _ = splrep(x, y, full_output=True)
        xp_assert_close(tck_f[0], t, atol=1e-15)
        xp_assert_close(tck_f[1], c, atol=1e-15)
        assert tck_f[2] == k

        # test that the result of splrep roundtrips with splev:
        # evaluate the spline on the original `x` points
        yy = splev(x, tck)
        xp_assert_close(y, yy, atol=1e-15)

        # ... and also it roundtrips if wrapped in a BSpline
        b = BSpline(*tck)
        xp_assert_close(y, b(x), atol=1e-15)

    def test_splrep_errors(self):
        # test that both "old" and "new" splrep raise for an N-D ``y`` array
        # with n > 1
        x, y = self.xx, self.yy
        y2 = np.c_[y, y]
        with assert_raises(ValueError):
            splrep(x, y2)
        with assert_raises(ValueError):
            _impl.splrep(x, y2)

        # input below minimum size
        with assert_raises(TypeError, match="m > k must hold"):
            splrep(x[:3], y[:3])
        with assert_raises(TypeError, match="m > k must hold"):
            _impl.splrep(x[:3], y[:3])

    def test_splprep(self):
        x = np.arange(15, dtype=np.float64).reshape((3, 5))
        b, u = splprep(x)
        tck, u1 = _impl.splprep(x)

        # test the roundtrip with splev for both "old" and "new" output
        xp_assert_close(u, u1, atol=1e-15)
        xp_assert_close(np.asarray(splev(u, b)), x, atol=1e-15)
        xp_assert_close(np.asarray(splev(u, tck)), x, atol=1e-15)

        # cover the ``full_output=True`` branch
        (b_f, u_f), _, _, _ = splprep(x, s=0, full_output=True)
        xp_assert_close(u, u_f, atol=1e-15)
        xp_assert_close(np.asarray(splev(u_f, b_f)), x, atol=1e-15)

    def test_splprep_errors(self):
        # test that both "old" and "new" code paths raise for x.ndim > 2
        x = np.arange(3*4*5).reshape((3, 4, 5))
        with assert_raises(ValueError, match="too many values to unpack"):
            splprep(x)
        with assert_raises(ValueError, match="too many values to unpack"):
            _impl.splprep(x)

        # input below minimum size
        x = np.linspace(0, 40, num=3)
        with assert_raises(TypeError, match="m > k must hold"):
            splprep([x])
        with assert_raises(TypeError, match="m > k must hold"):
            _impl.splprep([x])

        # automatically calculated parameters are non-increasing
        # see gh-7589
        x = [-50.49072266, -50.49072266, -54.49072266, -54.49072266]
        with assert_raises(ValueError, match="Error on input data"):
            splprep([x])
        with assert_raises(ValueError, match="Error on input data"):
            _impl.splprep([x])

        # given non-increasing parameter values u
        x = [1, 3, 2, 4]
        u = [0, 0.3, 0.2, 1]
        with assert_raises(ValueError, match="Error on input data"):
            splprep(*[[x], None, u])

    def test_sproot(self):
        b, b2 = self.b, self.b2
        roots = np.array([0.5, 1.5, 2.5, 3.5])*np.pi
        # sproot accepts a BSpline obj w/ 1-D coef array
        xp_assert_close(sproot(b), roots, atol=1e-7, rtol=1e-7)
        xp_assert_close(sproot((b.t, b.c, b.k)), roots, atol=1e-7, rtol=1e-7)

        # ... and deals with trailing dimensions if coef array is N-D
        with assert_raises(ValueError, match="Calling sproot.. with BSpline"):
            sproot(b2, mest=50)

        # and legacy behavior is preserved for a tck tuple w/ N-D coef
        c2r = b2.c.transpose(1, 2, 0)
        rr = np.asarray(sproot((b2.t, c2r, b2.k), mest=50))
        assert rr.shape == (3, 2, 4)
        xp_assert_close(rr - roots, np.zeros_like(rr), atol=1e-12)

    def test_splint(self):
        # test that splint accepts BSpline objects
        b, b2 = self.b, self.b2

        xp_assert_close(splint(0, 1, b),
                        splint(0, 1, b.tck), atol=1e-14, check_0d=False)
        xp_assert_close(splint(0, 1, b),
                        b.integrate(0, 1), atol=1e-14, check_0d=False)

        # ... and deals with N-D arrays of coefficients
        with assert_raises(ValueError, match="Calling splint.. with BSpline"):
            splint(0, 1, b2)

        # and the legacy behavior is preserved for a tck tuple w/ N-D coef
        c2r = b2.c.transpose(1, 2, 0)
        integr = np.asarray(splint(0, 1, (b2.t, c2r, b2.k)))
        assert integr.shape == (3, 2)
        xp_assert_close(integr,
                        splint(0, 1, b), atol=1e-14, check_shape=False)

    def test_splder(self):
        for b in [self.b, self.b2]:
            # pad the c array (FITPACK convention)
            ct = len(b.t) - len(b.c)
            b_c = b.c.copy()
            if ct > 0:
                b_c = np.r_[b_c, np.zeros((ct,) + b_c.shape[1:])]

            for n in [1, 2, 3]:
                bd = splder(b)
                tck_d = _impl.splder((b.t.copy(), b_c, b.k))
                xp_assert_close(bd.t, tck_d[0], atol=1e-15)
                xp_assert_close(bd.c, tck_d[1], atol=1e-15)
                assert bd.k == tck_d[2]
                assert isinstance(bd, BSpline)
                assert isinstance(tck_d, tuple)  # back-compat: tck in and out

    def test_splantider(self):
        for b in [self.b, self.b2]:
            # pad the c array (FITPACK convention)
            ct = len(b.t) - len(b.c)
            b_c = b.c.copy()
            if ct > 0:
                b_c = np.r_[b_c, np.zeros((ct,) + b_c.shape[1:])]

            for n in [1, 2, 3]:
                bd = splantider(b)
                tck_d = _impl.splantider((b.t.copy(), b_c, b.k))
                xp_assert_close(bd.t, tck_d[0], atol=1e-15)
                xp_assert_close(bd.c, tck_d[1], atol=1e-15)
                assert bd.k == tck_d[2]
                assert isinstance(bd, BSpline)
                assert isinstance(tck_d, tuple)  # back-compat: tck in and out

    def test_insert(self):
        b, b2, xx = self.b, self.b2, self.xx

        j = b.t.size // 2
        tn = 0.5*(b.t[j] + b.t[j+1])

        bn, tck_n = insert(tn, b), insert(tn, (b.t, b.c, b.k))
        xp_assert_close(splev(xx, bn),
                        splev(xx, tck_n), atol=1e-15)
        assert isinstance(bn, BSpline)
        assert isinstance(tck_n, tuple)   # back-compat: tck in, tck out

        # for N-D array of coefficients, BSpline.c needs to be transposed
        # after that, the results are equivalent.
        sh = tuple(range(b2.c.ndim))
        c_ = b2.c.transpose(sh[1:] + (0,))
        tck_n2 = insert(tn, (b2.t, c_, b2.k))

        bn2 = insert(tn, b2)

        # need a transpose for comparing the results, cf test_splev
        xp_assert_close(np.asarray(splev(xx, tck_n2)).transpose(2, 0, 1),
                        bn2(xx), atol=1e-15)
        assert isinstance(bn2, BSpline)
        assert isinstance(tck_n2, tuple)   # back-compat: tck in, tck out


@make_xp_test_case(make_interp_spline)
class TestInterp:
    #
    # Test basic ways of constructing interpolating splines.
    #
    xx = np.linspace(0., 2.*np.pi)
    yy = np.sin(xx)

    def _get_xy(self, xp):
        return xp.asarray(self.xx), xp.asarray(self.yy)

    def test_non_int_order(self):
        with assert_raises(TypeError):
            make_interp_spline(self.xx, self.yy, k=2.5)

    def test_order_0(self, xp):
        xx, yy = self._get_xy(xp)
        b = make_interp_spline(xx, yy, k=0)
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        b = make_interp_spline(xx, yy, k=0, axis=-1)
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)

    def test_linear(self, xp):
        xx, yy = self._get_xy(xp)
        b = make_interp_spline(xx, yy, k=1)
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        b = make_interp_spline(xx, yy, k=1, axis=-1)
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)

    @pytest.mark.parametrize('k', [0, 1, 2, 3])
    def test_incompatible_x_y(self, k):
        x = [0, 1, 2, 3, 4, 5]
        y = [0, 1, 2, 3, 4, 5, 6, 7]
        with assert_raises(ValueError, match="Shapes of x"):
            make_interp_spline(x, y, k=k)

    @pytest.mark.parametrize('k', [0, 1, 2, 3])
    def test_broken_x(self, k):
        x = [0, 1, 1, 2, 3, 4]      # duplicates
        y = [0, 1, 2, 3, 4, 5]
        with assert_raises(ValueError, match="x to not have duplicates"):
            make_interp_spline(x, y, k=k)

        x = [0, 2, 1, 3, 4, 5]      # unsorted
        with assert_raises(ValueError, match="Expect x to be a 1D strictly"):
            make_interp_spline(x, y, k=k)

        x = [0, 1, 2, 3, 4, 5]
        x = np.asarray(x).reshape((1, -1))     # 1D
        with assert_raises(ValueError, match="Expect x to be a 1D strictly"):
            make_interp_spline(x, y, k=k)

    @pytest.mark.parametrize('k', [2, 3, 4, 5, 6, 7])
    def test_not_a_knot(self, k, xp):
        if is_cupy(xp) and k % 2 == 0:
            pytest.xfail(f"cupy only supports odd degrees, got {k=}.")
        xx, yy = self._get_xy(xp)
        b = make_interp_spline(xx, yy, k)
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)

    def test_periodic(self, xp):
        xx, yy = self._get_xy(xp)

        # k = 5 here for more derivatives
        b = make_interp_spline(xx, yy, k=5, bc_type='periodic')
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        # in periodic case it is expected equality of k-1 first
        # derivatives at the boundaries
        for i in range(1, 5):
            xp_assert_close(b(xx[0], nu=i), b(xx[-1], nu=i), atol=1e-11)
        # tests for axis=-1
        b = make_interp_spline(xx, yy, k=5, bc_type='periodic', axis=-1)
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        for i in range(1, 5):
            xp_assert_close(b(xx[0], nu=i), b(xx[-1], nu=i), atol=1e-11)

    @pytest.mark.parametrize('k', [2, 3, 4, 5, 6, 7])
    def test_periodic_random(self, k, xp):
        # tests for both cases (k > n and k <= n)
        n = 5
        rng = np.random.RandomState(1234)
        x = np.sort(rng.random_sample(n) * 10)
        y = rng.random_sample(n) * 100
        y[0] = y[-1]
        x, y = xp.asarray(x), xp.asarray(y)

        b = make_interp_spline(x, y, k=k, bc_type='periodic')
        xp_assert_close(b(x), y, atol=1e-14)

    @pytest.mark.parametrize('k', [0, 1, 2, 3, 4, 5])
    def test_periodic_extrapolation(self, k, xp):
        xx, yy = self._get_xy(xp)

        b = make_interp_spline(xx, yy, k=k, bc_type='periodic')
        assert b.extrapolate == 'periodic'
        xp_assert_close(b(xx[0] - 0.5), b(xx[-1] - 0.5), atol=1e-14)

    def test_periodic_axis(self, xp):
        n = self.xx.shape[0]
        rng = np.random.RandomState(1234)
        x = rng.random_sample(n) * 2 * np.pi
        x = np.sort(x)
        x[0] = 0.
        x[-1] = 2 * np.pi
        y = np.zeros((2, n))
        y[0] = np.sin(x)
        y[1] = np.cos(x)
        x, y = xp.asarray(x), xp.asarray(y)

        b = make_interp_spline(x, y, k=5, bc_type='periodic', axis=1)
        for i in range(n):
            xp_assert_close(b(x[i]), y[:, i], atol=1e-14)
        xp_assert_close(b(x[0]), b(x[-1]), atol=1e-14)

    def test_periodic_points_exception(self):
        # first and last points should match when periodic case expected
        rng = np.random.RandomState(1234)
        k = 5
        n = 8
        x = np.sort(rng.random_sample(n))
        y = rng.random_sample(n)
        y[0] = y[-1] - 1  # to be sure that they are not equal
        with assert_raises(ValueError):
            make_interp_spline(x, y, k=k, bc_type='periodic')

    def test_periodic_knots_exception(self):
        # `periodic` case does not work with passed vector of knots
        rng = np.random.RandomState(1234)
        k = 3
        n = 7
        x = np.sort(rng.random_sample(n))
        y = rng.random_sample(n)
        t = np.zeros(n + 2 * k)
        with assert_raises(ValueError):
            make_interp_spline(x, y, k, t, 'periodic')

    @pytest.mark.parametrize('k', [2, 3, 4, 5])
    def test_periodic_splev(self, k):
        # comparison values of periodic b-spline with splev
        b = make_interp_spline(self.xx, self.yy, k=k, bc_type='periodic')
        tck = splrep(self.xx, self.yy, per=True, k=k)
        spl = splev(self.xx, tck)
        xp_assert_close(spl, b(self.xx), atol=1e-14)

        # comparison derivatives of periodic b-spline with splev
        for i in range(1, k):
            spl = splev(self.xx, tck, der=i)
            xp_assert_close(spl, b(self.xx, nu=i), atol=1e-10)

    def test_periodic_cubic(self):
        # comparison values of cubic periodic b-spline with CubicSpline
        b = make_interp_spline(self.xx, self.yy, k=3, bc_type='periodic')
        cub = CubicSpline(self.xx, self.yy, bc_type='periodic')
        xp_assert_close(b(self.xx), cub(self.xx), atol=1e-14)

        # edge case: Cubic interpolation on 3 points
        rng = np.random.RandomState(1234)
        n = 3
        x = np.sort(rng.random_sample(n) * 10)
        y = rng.random_sample(n) * 100
        y[0] = y[-1]
        b = make_interp_spline(x, y, k=3, bc_type='periodic')
        cub = CubicSpline(x, y, bc_type='periodic')
        xp_assert_close(b(x), cub(x), atol=1e-14)

    def test_periodic_full_matrix(self):
        # comparison values of cubic periodic b-spline with
        # solution of the system with full matrix
        k = 3
        b = make_interp_spline(self.xx, self.yy, k=k, bc_type='periodic')
        t = _periodic_knots(self.xx, k)
        c = _make_interp_per_full_matr(self.xx, self.yy, t, k)
        b1 = np.vectorize(lambda x: _naive_eval(x, t, c, k, xp=np))
        xp_assert_close(b(self.xx), b1(self.xx), atol=1e-14)

    def test_quadratic_deriv(self, xp):
        xx, yy = self._get_xy(xp)
        der = [(1, 8.)]  # order, value: f'(x) = 8.

        # derivative at right-hand edge
        b = make_interp_spline(xx, yy, k=2, bc_type=(None, der))
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        xp_assert_close(
            b(xx[-1], 1),
            xp.asarray(der[0][1], dtype=xp.float64),
            atol=1e-14, rtol=1e-14, check_0d=False
        )

        # derivative at left-hand edge
        b = make_interp_spline(xx, yy, k=2, bc_type=(der, None))
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        xp_assert_close(
            b(xx[0], 1),
            xp.asarray(der[0][1], dtype=xp.float64),
            atol=1e-14, rtol=1e-14, check_0d=False
        )

    def test_cubic_deriv(self, xp):
        xx, yy = self._get_xy(xp)
        k = 3

        # first derivatives at left & right edges:
        der_l, der_r = [(1, 3.)], [(1, 4.)]
        b = make_interp_spline(xx, yy, k, bc_type=(der_l, der_r))
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        xp_assert_close(
            b(xx[0], 1),
            xp.asarray(der_l[0][1], dtype=xp.float64), atol=1e-14, rtol=1e-14
        )
        xp_assert_close(
            b(xx[-1], 1),
            xp.asarray(der_r[0][1], dtype=xp.float64), atol=1e-14, rtol=1e-14
        )

        # 'natural' cubic spline, zero out 2nd derivatives at the boundaries
        der_l, der_r = [(2, 0)], [(2, 0)]
        b = make_interp_spline(xx, yy, k, bc_type=(der_l, der_r))
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)

    def test_quintic_derivs(self, xp):
        k, n = 5, 7
        x = xp.arange(n, dtype=xp.float64)
        y = xp.sin(x)
        der_l = [(1, -12.), (2, 1)]
        der_r = [(1, 8.), (2, 3.)]
        b = make_interp_spline(x, y, k=k, bc_type=(der_l, der_r))
        xp_assert_close(b(x), y, atol=1e-14, rtol=1e-14)
        xp_assert_close(xp.stack([b(x[0], 1), b(x[0], 2)]),
                        xp.asarray([val for (nu, val) in der_l], dtype=xp.float64))
        xp_assert_close(xp.stack([b(x[-1], 1), b(x[-1], 2)]),
                        xp.asarray([val for (nu, val) in der_r], dtype=xp.float64))

    @pytest.mark.xfail(reason='unstable')
    def test_cubic_deriv_unstable(self):
        # 1st and 2nd derivative at x[0], no derivative information at x[-1]
        # The problem is not that it fails [who would use this anyway],
        # the problem is that it fails *silently*, and I've no idea
        # how to detect this sort of instability.
        # In this particular case: it's OK for len(t) < 20, goes haywire
        # at larger `len(t)`.
        k = 3
        t = _augknt(self.xx, k)

        der_l = [(1, 3.), (2, 4.)]
        b = make_interp_spline(self.xx, self.yy, k, t, bc_type=(der_l, None))
        xp_assert_close(b(self.xx), self.yy, atol=1e-14, rtol=1e-14)

    def test_knots_not_data_sites(self, xp):
        # Knots need not coincide with the data sites.
        # use a quadratic spline, knots are at data averages,
        # two additional constraints are zero 2nd derivatives at edges
        k = 2
        xx, yy = self._get_xy(xp)

        t = concat_1d(xp,
                xp.ones(k+1) * xx[0],
                (xx[1:] + xx[:-1]) / 2.,
                xp.ones(k+1) * xx[-1]
        )
        b = make_interp_spline(xx, yy, k, t,
                               bc_type=([(2, 0)], [(2, 0)]))

        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        assert math.isclose(b(xx[0], 2), 0.0, abs_tol=1e-14)
        assert math.isclose(b(xx[-1], 2), 0.0, abs_tol=1e-14)

    def test_minimum_points_and_deriv(self, xp):
        # interpolation of f(x) = x**3 between 0 and 1. f'(x) = 3 * xx**2 and
        # f'(0) = 0, f'(1) = 3.
        k = 3
        x = xp.asarray([0., 1.])
        y = xp.asarray([0., 1.])
        b = make_interp_spline(x, y, k, bc_type=([(1, 0.)], [(1, 3.)]))

        xx = xp.linspace(0., 1., 21, dtype=xp.float64)
        yy = xx**3
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)

    def test_deriv_spec(self):
        # If one of the derivatives is omitted, the spline definition is
        # incomplete.
        x = y = [1.0, 2, 3, 4, 5, 6]

        with assert_raises(ValueError):
            make_interp_spline(x, y, bc_type=([(1, 0.)], None))

        with assert_raises(ValueError):
            make_interp_spline(x, y, bc_type=(1, 0.))

        with assert_raises(ValueError):
            make_interp_spline(x, y, bc_type=[(1, 0.)])

        with assert_raises(ValueError):
            make_interp_spline(x, y, bc_type=42)

        # CubicSpline expects`bc_type=(left_pair, right_pair)`, while
        # here we expect `bc_type=(iterable, iterable)`.
        l, r = (1, 0.0), (1, 0.0)
        with assert_raises(ValueError):
            make_interp_spline(x, y, bc_type=(l, r))

    @skip_xp_backends("cupy", reason="CuPy does not raise")
    def test_deriv_order_too_large(self, xp):
        x = xp.arange(7)
        y = x**2
        l, r = [(6, 0)], [(1, 0)]    # 6th derivative = 0 at x[0] for k=3
        with assert_raises(ValueError, match="Bad boundary conditions at 0."):
            # cannot fix 6th derivative at x[0]: does not segfault
            make_interp_spline(x, y, bc_type=(l, r))

        l, r = [(1, 0)], [(-6, 0)]    # derivative order < 0 at x[-1]
        with assert_raises(ValueError, match="Bad boundary conditions at 6."):
            # does not segfault
            make_interp_spline(x, y, bc_type=(l, r))

    def test_complex(self, xp):
        k = 3
        xx, yy = self._get_xy(xp)
        yy = yy + 1.j*yy

        # first derivatives at left & right edges:
        der_l, der_r = [(1, 3.j)], [(1, 4.+2.j)]
        b = make_interp_spline(xx, yy, k, bc_type=(der_l, der_r))
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        assert cmath.isclose(b(xx[0], 1), der_l[0][1], abs_tol=1e-14)
        assert cmath.isclose(b(xx[-1], 1), der_r[0][1], abs_tol=1e-14)

        # also test zero and first order
        for k in (0, 1):
            b = make_interp_spline(xx, yy, k=k)
            xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)

    def test_int_xy(self, xp):
        x = xp.arange(10, dtype=xp.int32)
        y = xp.arange(10, dtype=xp.int32)

        # Cython chokes on "buffer type mismatch" (construction) or
        # "no matching signature found" (evaluation)
        for k in (0, 1, 2, 3):
            b = make_interp_spline(x, y, k=k)
            b(x)

    def test_sliced_input(self, xp):
        # Cython code chokes on non C contiguous arrays
        xx = xp.linspace(-1, 1, 100)

        x = xx[::5]
        y = xx[::5]

        for k in (0, 1, 2, 3):
            make_interp_spline(x, y, k=k)

    def test_check_finite(self, xp):
        # check_finite defaults to True; nans and such trigger a ValueError
        x = xp.arange(10, dtype=xp.float64)
        y = x**2

        for z in [xp.nan, xp.inf, -xp.inf]:
            y = xpx.at(y, -1).set(z)
            assert_raises(ValueError, make_interp_spline, x, y)

    @pytest.mark.parametrize('k', [1, 2, 3, 5])
    def test_list_input(self, k):
        # regression test for gh-8714: TypeError for x, y being lists and k=2
        x = list(range(10))
        y = [a**2 for a in x]
        make_interp_spline(x, y, k=k)

    def test_multiple_rhs(self, xp):
        xx, yy = self._get_xy(xp)
        yy = xp.stack((xx, yy), axis=1)
        der_l = [(1, [1., 2.])]
        der_r = [(1, [3., 4.])]

        b = make_interp_spline(xx, yy, k=3, bc_type=(der_l, der_r))
        xp_assert_close(b(xx), yy, atol=1e-14, rtol=1e-14)
        xp_assert_close(
            b(xx[0], 1),
            xp.asarray(der_l[0][1], dtype=xp.float64), atol=1e-14, rtol=1e-14
        )
        xp_assert_close(
            b(xx[-1], 1),
            xp.asarray(der_r[0][1], dtype=xp.float64), atol=1e-14, rtol=1e-14
        )

    def test_shapes(self):
        rng = np.random.RandomState(1234)
        k, n = 3, 22
        x = np.sort(rng.random(size=n))
        y = rng.random(size=(n, 5, 6, 7))

        b = make_interp_spline(x, y, k)
        assert b.c.shape == (n, 5, 6, 7)

        # now throw in some derivatives
        d_l = [(1, rng.random((5, 6, 7)))]
        d_r = [(1, rng.random((5, 6, 7)))]
        b = make_interp_spline(x, y, k, bc_type=(d_l, d_r))
        assert b.c.shape == (n + k - 1, 5, 6, 7)

    def test_string_aliases(self, xp):
        xx, yy = self._get_xy(xp)
        yy = xp.sin(xx)

        # a single string is duplicated
        b1 = make_interp_spline(xx, yy, k=3, bc_type='natural')
        b2 = make_interp_spline(xx, yy, k=3, bc_type=([(2, 0)], [(2, 0)]))
        xp_assert_close(b1.c, b2.c, atol=1e-15)

        # two strings are handled
        b1 = make_interp_spline(xx, yy, k=3,
                                bc_type=('natural', 'clamped'))
        b2 = make_interp_spline(xx, yy, k=3,
                                bc_type=([(2, 0)], [(1, 0)]))
        xp_assert_close(b1.c, b2.c, atol=1e-15)

        # one-sided BCs are OK
        b1 = make_interp_spline(xx, yy, k=2, bc_type=(None, 'clamped'))
        b2 = make_interp_spline(xx, yy, k=2, bc_type=(None, [(1, 0.0)]))
        xp_assert_close(b1.c, b2.c, atol=1e-15)

        # 'not-a-knot' is equivalent to None
        b1 = make_interp_spline(xx, yy, k=3, bc_type='not-a-knot')
        b2 = make_interp_spline(xx, yy, k=3, bc_type=None)
        xp_assert_close(b1.c, b2.c, atol=1e-15)

        # unknown strings do not pass
        with assert_raises(ValueError):
            make_interp_spline(xx, yy, k=3, bc_type='typo')

        # string aliases are handled for 2D values
        yy = xp.stack((xp.sin(xx), xp.cos(xx)), axis=1)
        der_l = [(1, [0., 0.])]
        der_r = [(2, [0., 0.])]
        b2 = make_interp_spline(xx, yy, k=3, bc_type=(der_l, der_r))
        b1 = make_interp_spline(xx, yy, k=3,
                                bc_type=('clamped', 'natural'))
        xp_assert_close(b1.c, b2.c, atol=1e-15)

        # ... and for N-D values:
        rng = np.random.RandomState(1234)
        k, n = 3, 22
        x = np.sort(rng.random(size=n))
        y = rng.random(size=(n, 5, 6, 7))
        x, y = xp.asarray(x), xp.asarray(y)

        # now throw in some derivatives
        d_l = [(1, xp.zeros((5, 6, 7)))]
        d_r = [(1, xp.zeros((5, 6, 7)))]
        b1 = make_interp_spline(x, y, k, bc_type=(d_l, d_r))
        b2 = make_interp_spline(x, y, k, bc_type='clamped')
        xp_assert_close(b1.c, b2.c, atol=1e-15)

    def test_full_matrix(self, xp):
        rng = np.random.RandomState(1234)
        k, n = 3, 7
        x_np = np.sort(rng.random(size=n))
        y_np = rng.random(size=n)
        t_np = _not_a_knot(x_np, k)
        cf = make_interp_full_matr(x_np, y_np, t_np, k)
        cf = xp.asarray(cf)

        x, y, t = map(xp.asarray, (x_np, y_np, t_np))
        b = make_interp_spline(x, y, k, t)
        xp_assert_close(b.c, cf, atol=1e-14, rtol=1e-14)

    def test_woodbury(self):
        '''
        Random elements in diagonal matrix with blocks in the
        left lower and right upper corners checking the
        implementation of Woodbury algorithm.
        '''
        rng = np.random.RandomState(1234)
        n = 201
        for k in range(3, 32, 2):
            offset = int((k - 1) / 2)
            a = np.diagflat(rng.random((1, n)))
            for i in range(1, offset + 1):
                a[:-i, i:] += np.diagflat(rng.random((1, n - i)))
                a[i:, :-i] += np.diagflat(rng.random((1, n - i)))
            ur = rng.random((offset, offset))
            a[:offset, -offset:] = ur
            ll = rng.random((offset, offset))
            a[-offset:, :offset] = ll
            d = np.zeros((k, n))
            for i, j in enumerate(range(offset, -offset - 1, -1)):
                if j < 0:
                    d[i, :j] = np.diagonal(a, offset=j)
                else:
                    d[i, j:] = np.diagonal(a, offset=j)
            b = rng.random(n)
            xp_assert_close(_woodbury_algorithm(d, ur, ll, b, k),
                            np.linalg.solve(a, b), atol=1e-14)


def make_interp_full_matr(x, y, t, k):
    """Assemble a spline order k with knots t to interpolate
    y(x) using full matrices.
    Not-a-knot BC only.

    This routine is here for testing only (even though it's functional).
    """
    assert x.size == y.size
    assert t.size == x.size + k + 1
    n = x.size

    A = np.zeros((n, n), dtype=np.float64)

    for j in range(n):
        xval = x[j]
        if xval == t[k]:
            left = k
        else:
            left = np.searchsorted(t, xval) - 1

        # fill a row
        bb = _dierckx.evaluate_all_bspl(t, k, xval, left)
        A[j, left-k:left+1] = bb

    c = sl.solve(A, y)
    return c


def make_lsq_full_matrix(x, y, t, k=3):
    """Make the least-square spline, full matrices."""
    x, y, t = map(np.asarray, (x, y, t))
    m = x.size
    n = t.size - k - 1

    A = np.zeros((m, n), dtype=np.float64)

    for j in range(m):
        xval = x[j]
        # find interval
        if xval == t[k]:
            left = k
        else:
            left = np.searchsorted(t, xval) - 1

        # fill a row
        bb = _dierckx.evaluate_all_bspl(t, k, xval, left)
        A[j, left-k:left+1] = bb

    # have observation matrix, can solve the LSQ problem
    B = np.dot(A.T, A)
    Y = np.dot(A.T, y)
    c = sl.solve(B, Y)

    return c, (A, Y)


parametrize_lsq_methods = pytest.mark.parametrize("method", ["norm-eq", "qr"])


@make_xp_test_case(make_lsq_spline)
class TestLSQ:
    #
    # Test make_lsq_spline
    #
    rng = np.random.RandomState(1234)
    n, k = 13, 3
    x = np.sort(rng.random(n))
    y = rng.random(n)
    t = _augknt(np.linspace(x[0], x[-1], 7), k)

    @parametrize_lsq_methods
    def test_ill_conditioned_warns(self, method):
        # barely passing schoenberg whitney can make the matrix ill
        # conditioned so it should raise a warning
        t = np.r_[[0.] * 4, 0.5, [1.] * 4]
        x = np.array([0.0, 0.1, 0.2, 0.3, 0.5 + 1e-12])
        y = np.sin(2 * np.pi * x)
        with pytest.warns(sl.LinAlgWarning, match="ill-conditioned"):
            make_lsq_spline(x, y, t, k=3, method=method)

    @parametrize_lsq_methods
    def test_lstsq(self, method):
        # check LSQ construction vs a full matrix version
        x, y, t, k = self.x, self.y, self.t, self.k

        c0, AY = make_lsq_full_matrix(x, y, t, k)
        b = make_lsq_spline(x, y, t, k, method=method)

        xp_assert_close(b.c, c0)
        assert b.c.shape == (t.size - k - 1,)

        # also check against numpy.lstsq
        aa, yy = AY
        c1, _, _, _ = np.linalg.lstsq(aa, y, rcond=-1)
        xp_assert_close(b.c, c1)

    @parametrize_lsq_methods
    def test_weights(self, method, xp):
        # weights = 1 is same as None
        x, y, t = map(xp.asarray, (self.x, self.y, self.t))
        k = self.k  # type: ignore[misc]
        w = xp.ones_like(x)

        b = make_lsq_spline(x, y, t, k, method=method)
        b_w = make_lsq_spline(x, y, t, k, w=w, method=method)

        xp_assert_close(b.t, b_w.t, atol=1e-14)
        xp_assert_close(b.c, b_w.c, atol=1e-14)
        assert b.k == b_w.k

    @parametrize_lsq_methods
    def test_clamp_values_wrong_shape_non_scalar(self, method, xp):
        # clamp_values shape (3, 1) must not silently broadcast a
        # gainst y.shape[1:] == (3,)
        x = np.linspace(0, 10, 30)
        y3 = np.column_stack([np.sin(x), 2*np.sin(x), 3*np.sin(x)])
        k = 3
        t = np.r_[(x[0],)*(k+1), [3., 5., 7.], (x[-1],)*(k+1)]

        x, y3, t = xp.asarray(x), xp.asarray(y3), xp.asarray(t)
        ci = xp.asarray([[0], [0], [0]], dtype=xp.float64)

        with assert_raises(ValueError, match="dimension"):
            make_lsq_spline(
                x, y3, t, k=k, method=method,
                clamp_values=(ci, None)
            )

    @parametrize_lsq_methods
    def test_clamp_values_wrong_knot_location(self, method, xp):
        # (k+1) multiplicity knot vector but the repeated value doesn't match
        # x[0]/x[-1]. Should be rejected, otherwise clamp gives wrong results.
        x_np = self.x
        k = self.k
        t_bad = np.r_[
            (x_np[0] - 1,) * (k + 1),   # shifted left: repeated value != x[0]
            self.t[k+1:-(k+1)],
            (x_np[-1] + 1,) * (k + 1),  # shifted right: repeated value != x[-1]
        ]

        x, y, t = xp.asarray(x_np), xp.asarray(self.y), xp.asarray(t_bad)

        with assert_raises(ValueError):
            make_lsq_spline(x, y, t, k, method=method, clamp_values=(5, 8))

    @parametrize_lsq_methods
    def test_clamp_values_one_sided_matches_dense_reference(self, method):
        # For left-only clamp: pin spl(x[0]) = ci, right end free
        x = np.linspace(0, 10, 30)
        y = np.sin(x)
        k = 3
        t = np.r_[(x[0],)*(k+1), [3., 5., 7.], (x[-1],)*(k+1)]
        y0 = 0.5

        # Dense reference: drop first row and first column
        N = BSpline.design_matrix(x, t, k).toarray()
        Q = y - N[:, 0] * y0
        N_reduced = N[:, 1:]       # drop first column only
        N_reduced = N_reduced[1:]  # drop first row only
        Q_reduced = Q[1:]          # drop first row
        c_free = np.linalg.solve(N_reduced.T @ N_reduced, N_reduced.T @ Q_reduced)
        c_ref_left = np.concatenate([[y0], c_free])

        spl = make_lsq_spline(x, y, t, k=k, method=method, clamp_values=(y0, None))
        xp_assert_close(spl.c, c_ref_left, atol=1e-12)

        # For right-only clamp: pin spl(x[-1]) = cf, left end free
        y1 = -0.3
        Q = y - N[:, -1] * y1
        N_reduced = N[:, :-1]       # drop last column only
        N_reduced = N_reduced[:-1]  # drop last row only
        Q_reduced = Q[:-1]
        c_free = np.linalg.solve(N_reduced.T @ N_reduced, N_reduced.T @ Q_reduced)
        c_ref_right = np.concatenate([c_free, [y1]])

        spl = make_lsq_spline(x, y, t, k=k, method=method, clamp_values=(None, y1))
        xp_assert_close(spl.c, c_ref_right, atol=1e-12)

    @pytest.mark.parametrize("clamp_values", [(3, None), (None, 3), (None, None),
                                            (0, None), (None, 0)])
    @parametrize_lsq_methods
    def test_lsq_with_one_sided_clamp_values(self, method, xp, clamp_values):
        x, y, t = map(xp.asarray, (self.x, self.y, self.t))
        k = self.k

        if clamp_values == (None, None):
            with assert_raises(ValueError):
                make_lsq_spline(x, y, t, k, method=method, clamp_values=clamp_values)
        else:
            sp = make_lsq_spline(x, y, t, k, method=method, clamp_values=clamp_values)
            if clamp_values[0] is None:
                assert math.isclose(sp(x[-1]), clamp_values[-1])
            elif clamp_values[1] is None:
                assert math.isclose(sp(x[0]), clamp_values[0])

    @pytest.mark.parametrize("clamp_values", [(5, 8), (1.12, 3.14), (3.14, 22),
                                    (1, 1000), (0, math.inf), (math.nan, 10),
                                    (0, 0)])
    @parametrize_lsq_methods
    def test_lsq_with_clamp_values(self, method, xp, clamp_values):
        # Test if `clamp_values` actually clamps the first and last values
        x, y, t = map(xp.asarray, (self.x, self.y, self.t))
        k = self.k

        clamp_arr = xp.asarray(clamp_values, dtype=xp.float64)
        if not xp.all(xp.isfinite(clamp_arr)):
            with assert_raises(ValueError):
                make_lsq_spline(x, y, t, k, method=method, clamp_values=clamp_values)
        else:
            sp = make_lsq_spline(x, y, t, k, method=method, clamp_values=clamp_values)

            assert math.isclose(sp(x[0]), clamp_values[0], abs_tol=1e-14)
            assert math.isclose(sp(x[-1]), clamp_values[1], abs_tol=1e-14)

    @skip_xp_backends('numpy', reason="no namespace mismatch possible when xp is numpy")
    @parametrize_lsq_methods
    def test_clamp_values_namespace_mismatch(self, xp, method):
        # A plain tuple/list clamp value gets coerced to numpy internally by
        # array_namespace; pairing it with a non-numpy xp should raise
        # TypeError (not ValueError), matching library-wide convention.
        x = np.linspace(0, 10, 30)
        y = np.column_stack([np.sin(x), np.cos(x)])
        k = 3
        t = np.r_[(x[0],)*(k+1), [3., 5., 7.], (x[-1],)*(k+1)]

        x_xp, y_xp, t_xp = xp.asarray(x), xp.asarray(y), xp.asarray(t)

        with assert_raises(TypeError):
            make_lsq_spline(
                x_xp, y_xp, t_xp, k=k, method=method,
                clamp_values=((0.5, -0.5), (-0.3, 0.7))
            )

    @parametrize_lsq_methods
    def test_clamp_values_multidim_y(self, xp, method):
        # Parametric 2D y: each clamp value is a 2-vector
        x = np.linspace(0, 10, 30)
        y = np.column_stack([np.sin(x), np.cos(x)])
        k = 3
        t = np.r_[(x[0],)*(k+1), [3., 5., 7.], (x[-1],)*(k+1)]

        x, y, t = xp.asarray(x), xp.asarray(y), xp.asarray(t)

        ci = xp.asarray([0.5, -0.5], dtype=xp.float64)
        cf = xp.asarray([-0.3, 0.7], dtype=xp.float64)
        clamp_values = (ci, cf)
        spl = make_lsq_spline(x, y, t, k=k, method=method, clamp_values=clamp_values)

        xp_assert_close(
            spl(x[0]), xp.asarray([0.5, -0.5], dtype=xp.float64), atol=1e-12
        )
        xp_assert_close(
            spl(x[-1]), xp.asarray([-0.3, 0.7], dtype=xp.float64), atol=1e-12
        )

    @parametrize_lsq_methods
    def test_clamp_values_shape_mismatch(self, xp, method):
        # scalar clamps when y is 2D should fail
        x = np.linspace(0, 10, 30)
        y = np.column_stack([np.sin(x), np.cos(x)])
        k = 3
        t = np.r_[(x[0],)*(k+1), [3., 5., 7.], (x[-1],)*(k+1)]

        x, y, t = xp.asarray(x), xp.asarray(y), xp.asarray(t)

        with assert_raises(ValueError, match="dimension"):
            make_lsq_spline(x, y, t, k=k, method=method, clamp_values=(0.5, -0.3))

    @parametrize_lsq_methods
    def test_clamp_values_matches_dense_reference(self, method):
        # Compare against a dense implementation
        # Inspired from the following stackoverflow answer.
        # https://stackoverflow.com/questions/78482220/fixing-boundary-values-on-a-spline
        # Array API is skipped here since the reference implementation
        # BSpline.design_matrix doesn't work well with backends like Dask
        x = np.linspace(0, 10, 30)
        y = np.sin(x)
        k = 3
        t = np.r_[(x[0],)*(k+1), [3., 5., 7.], (x[-1],)*(k+1)]
        y0, y1 = 0.5, -0.3

        # Dense reference
        N = BSpline.design_matrix(x, t, k).toarray()
        Q = y - N[:, 0] * y0 - N[:, -1] * y1
        N_reduced = N[:, 1:-1]
        c_free = np.linalg.solve(N_reduced.T @ N_reduced, N_reduced.T @ Q)
        c_ref = np.concatenate([[y0], c_free, [y1]])

        spl = make_lsq_spline(x, y, t, k=k, method=method, clamp_values=(y0, y1))

        xp_assert_close(spl.c, c_ref, atol=1e-12)

    @parametrize_lsq_methods
    @pytest.mark.parametrize("clamp_values,reason,expected_exc", [
        ((1 + 2j, 8),           "complex", ValueError),
        ((2,),                   "wrong length", ValueError),
        (('a', 'b'),             "non-numeric", (TypeError, ValueError)),
        (np.array([1, 2]),      "array", ValueError),
    ])
    def test_clamp_values_invalid_input(self, clamp_values, reason, xp, method,
                                    expected_exc):
        # clamp_values must be a 2-tuple of finite real numbers
        x, y, t = map(xp.asarray, (self.x, self.y, self.t))
        k = self.k
        t = np.asarray(t).copy()

        t[:k+1] = float(self.x[0])
        t[-(k+1):] = float(self.x[-1])
        t = xp.asarray(t)

        with assert_raises(expected_exc):
            make_lsq_spline(x, y, t, k, method=method, clamp_values=clamp_values)

    @parametrize_lsq_methods
    def test_clamp_values_invalid_knot_vector(self, xp, method):
        # clamp_values requires a clamped knot vector
        x, y, t = map(xp.asarray, (self.x, self.y, self.t))
        k = self.k
        t = np.asarray(t).copy()

        t[:k+1] = float(self.x[0])
        t[-(k+1):] = float(self.x[-1])
        t[0] = float(self.x[0]) - 1   # break the clamped property at the left
        t = xp.asarray(t)

        with assert_raises(ValueError):
            make_lsq_spline(x, y, t, k, method=method, clamp_values=(5, 8))

    @parametrize_lsq_methods
    def test_clamp_values_valid(self, xp, method):
        # valid inputs work without error
        x, y, t = map(xp.asarray, (self.x, self.y, self.t))
        k = self.k
        t = np.asarray(t).copy()

        t[:k+1] = float(self.x[0])
        t[-(k+1):] = float(self.x[-1])
        t = xp.asarray(t)

        make_lsq_spline(x, y, t, k, method=method, clamp_values=(5, 8))

    def test_periodic_and_clamp_values_raises(self):
        # Periodic boundary conditions raise when clamp values are specified
        x, y = self.x, self.y
        k = self.k
        t = np.copy(self.t)

        t[:k+1] = float(x[0])
        t[-(k+1):] = float(x[-1])

        with assert_raises(ValueError, match="[Pp]eriodic"):
            make_lsq_spline(x, y, t, k, method="qr", clamp_values=(5, 8),
            bc_type="periodic")

    def test_periodic_not_implemented_for_method_norm_eq(self):
        x = self.x
        y = np.copy(self.y)
        k = self.k

        t = _periodic_knots(x, k)

        with assert_raises(NotImplementedError):
            make_lsq_spline(x, y, t, k, method="norm-eq", bc_type="periodic")

    def test_periodic_bc_type_invalid_knot_vector(self):
        x, y = self.x, self.y
        k = self.k

        t = _periodic_knots(x, k)
        t[k + 1] += 0.1

        with assert_raises(ValueError):
            make_lsq_spline(x, y, t, k, method="qr", bc_type="periodic")

    def test_periodic_bc_type(self, xp):
        # Compare to fitpack splprep
        x, y = map(xp.asarray, (self.x, self.y))
        k = self.k

        t = _periodic_knots(xp_copy_to_numpy(x), k)
        t = xp.asarray(t)

        spl = make_lsq_spline(x, y, t, k, method="qr", bc_type="periodic")

        # Check that the resulting spline is periodic
        xp_assert_close(spl(x[0]), spl(x[-1]), atol=1e-14)
        assert spl.extrapolate == "periodic"
        xp_assert_close(spl(x[0] + 0.1), spl(x[-1] + 0.1), atol=1e-14)

        # task=-1 means fitting a least square spline
        tck, _ = splprep(xp_copy_to_numpy(y).reshape((1, y.shape[0])), k=k,
                         u=xp_copy_to_numpy(x), t=xp_copy_to_numpy(t), task=-1,
                         per=1)

        xp_assert_close(spl.t, xp.asarray(tck[0]), atol=1e-14)
        xp_assert_close(spl.c, xp.asarray(tck[1][0]), atol=1e-14)

    def test_weights_same(self, xp):
        # both methods treat weights
        x, y, t = map(xp.asarray, (self.x, self.y, self.t))
        k = self.k  # type: ignore[misc]
        w = np.random.default_rng(1234).uniform(size=x.shape[0])
        w = xp.asarray(w)

        b_ne = make_lsq_spline(x, y, t, k, w=w, method="norm-eq")
        b_qr = make_lsq_spline(x, y, t, k, w=w, method="qr")
        b_no_w = make_lsq_spline(x, y, t, k, method="qr")

        xp_assert_close(b_ne.c, b_qr.c, atol=1e-14)
        assert not xp.all(xp.abs(b_no_w.c - b_qr.c) < 1e-14)

    @parametrize_lsq_methods
    def test_multiple_rhs(self, method, xp):
        x, t = map(xp.asarray, (self.x, self.t))
        k, n = self.k, self.n  # type: ignore[misc]
        rng = np.random.RandomState(1234)
        y = rng.random(size=(n, 5, 6, 7))
        y = xp.asarray(y)

        b = make_lsq_spline(x, y, t, k, method=method)
        assert b.c.shape == (t.shape[0] - k - 1, 5, 6, 7)

    @parametrize_lsq_methods
    def test_multiple_rhs_2(self, method, xp):
        x, t = map(xp.asarray, (self.x, self.t))
        k, n = self.k, self.n  # type: ignore[misc]
        nrhs = 3
        rng = np.random.RandomState(1234)
        y = rng.random(size=(n, nrhs))
        y = xp.asarray(y)
        b = make_lsq_spline(x, y, t, k, method=method)

        bb = [make_lsq_spline(x, y[:, i], t, k, method=method)
              for i in range(nrhs)]
        coefs = xp.stack([bb[i].c for i in range(nrhs)]).T

        xp_assert_close(coefs, b.c, atol=1e-15)

    def test_multiple_rhs_3(self, xp):
        x, t = map(xp.asarray, (self.x, self.t))
        k, n = self.k, self.n  # type: ignore[misc]
        nrhs = 3
        y = np.random.random(size=(n, nrhs))
        y = xp.asarray(y)
        b_qr = make_lsq_spline(x, y, t, k, method="qr")
        b_neq = make_lsq_spline(x, y, t, k, method="norm-eq")
        xp_assert_close(b_qr.c, b_neq.c, atol=1e-15)

    @parametrize_lsq_methods
    def test_complex(self, method, xp):
        # cmplx-valued `y`
        x, t = map(xp.asarray, (self.x, self.t))
        k = self.k  # type: ignore[misc]
        yc = xp.asarray(self.y * (1. + 2.j))

        b = make_lsq_spline(x, yc, t, k, method=method)
        b_re = make_lsq_spline(x, xp.real(yc), t, k, method=method)
        b_im = make_lsq_spline(x, xp.imag(yc), t, k, method=method)

        xp_assert_close(b(x), b_re(x) + 1.j*b_im(x), atol=1e-15, rtol=1e-15)

    def test_complex_2(self, xp):
        # test complex-valued y with y.ndim > 1
        x, t = map(xp.asarray, (self.x, self.t))
        k = self.k  # type: ignore[misc]
        yc = xp.asarray(self.y * (1. + 2.j))
        yc = xp.stack((yc, yc), axis=1)

        b = make_lsq_spline(x, yc, t, k)
        b_re = make_lsq_spline(x, xp.real(yc), t, k)
        b_im = make_lsq_spline(x, xp.imag(yc), t, k)

        xp_assert_close(b(x), b_re(x) + 1.j*b_im(x), atol=1e-15, rtol=1e-15)

        # repeat with num_trailing_dims > 1 : yc.shape[1:] = (2, 2)
        yc = xp.stack((yc, yc), axis=1)

        b = make_lsq_spline(x, yc, t, k)
        b_re = make_lsq_spline(x, xp.real(yc), t, k)
        b_im = make_lsq_spline(x, xp.imag(yc), t, k)

        xp_assert_close(b(x), b_re(x) + 1.j*b_im(x), atol=1e-15, rtol=1e-15)

    @parametrize_lsq_methods
    def test_int_xy(self, method):
        x = np.arange(10).astype(int)
        y = np.arange(10).astype(int)
        t = _augknt(x, k=1)
        # Cython chokes on "buffer type mismatch"
        make_lsq_spline(x, y, t, k=1, method=method)

    @parametrize_lsq_methods
    def test_f32_xy(self, method):
        x = np.arange(10, dtype=np.float32)
        y = np.arange(10, dtype=np.float32)
        t = _augknt(x, k=1)
        spl_f32 = make_lsq_spline(x, y, t, k=1, method=method)
        spl_f64 = make_lsq_spline(
            x.astype(float), y.astype(float), t.astype(float), k=1, method=method
        )

        x2 = (x[1:] + x[:-1]) / 2.0
        xp_assert_close(spl_f32(x2), spl_f64(x2), atol=1e-15)

    @parametrize_lsq_methods
    def test_sliced_input(self, method):
        # Cython code chokes on non C contiguous arrays
        xx = np.linspace(-1, 1, 100)

        x = xx[::3]
        y = xx[::3]
        t = _augknt(x, 1)
        make_lsq_spline(x, y, t, k=1, method=method)

    @parametrize_lsq_methods
    def test_checkfinite(self, method):
        # check_finite defaults to True; nans and such trigger a ValueError
        x = np.arange(12).astype(float)
        y = x**2
        t = _augknt(x, 3)

        for z in [np.nan, np.inf, -np.inf]:
            y[-1] = z
            assert_raises(ValueError, make_lsq_spline, x, y, t, method=method)

    @parametrize_lsq_methods
    def test_read_only(self, method):
        # Check that make_lsq_spline works with read only arrays
        x, y, t = self.x, self.y, self.t
        x.setflags(write=False)
        y.setflags(write=False)
        t.setflags(write=False)
        make_lsq_spline(x=x, y=y, t=t, method=method)

    @pytest.mark.parametrize('k', list(range(1, 7)))
    def test_qr_vs_norm_eq(self, k):
        # check that QR and normal eq solutions match
        x, y = self.x, self.y
        t = _augknt(np.linspace(x[0], x[-1], 7), k)
        spl_norm_eq = make_lsq_spline(x, y, t, k=k, method='norm-eq')
        spl_qr = make_lsq_spline(x, y, t, k=k, method='qr')

        xx = (x[1:] + x[:-1]) / 2.0
        xp_assert_close(spl_norm_eq(xx), spl_qr(xx), atol=1e-15)

    def test_duplicates(self):
        # method="qr" can handle duplicated data points
        x = np.repeat(self.x, 2)
        y = np.repeat(self.y, 2)
        spl_1 = make_lsq_spline(self.x, self.y, self.t, k=3, method='qr')
        spl_2 = make_lsq_spline(x, y, self.t, k=3, method='qr')

        xx = (x[1:] + x[:-1]) / 2.0
        xp_assert_close(spl_1(xx), spl_2(xx), atol=1e-15)


class PackedMatrix:
    """A simplified CSR format for when non-zeros in each row are consecutive.

    Assuming that each row of an `(m, nc)` matrix 1) only has `nz` non-zeros, and
    2) these non-zeros are consecutive, we only store an `(m, nz)` matrix of
    non-zeros and a 1D array of row offsets. This way, a row `i` of the original
    matrix A is ``A[i, offset[i]: offset[i] + nz]``.

    """
    def __init__(self, a, offset, nc):
        self.a = a
        self.offset = offset
        self.nc = nc

        assert a.ndim == 2
        assert offset.ndim == 1
        assert a.shape[0] == offset.shape[0]

    @property
    def shape(self):
        return self.a.shape[0], self.nc

    def todense(self):
        out = np.zeros(self.shape)
        nelem = self.a.shape[1]
        for i in range(out.shape[0]):
            nel = min(self.nc - self.offset[i], nelem)
            out[i, self.offset[i]:self.offset[i] + nel] = self.a[i, :nel]
        return out


def _qr_reduce_py(a_p, y, startrow=1):
    """This is a python counterpart of the `_qr_reduce` routine,
    declared in interpolate/src/__fitpack.h
    """
    from scipy.linalg.lapack import get_lapack_funcs
    dlartg = get_lapack_funcs('lartg', dtype=np.float64, ilp64='preferred')

    # unpack the packed format
    a = a_p.a
    offset = a_p.offset
    nc = a_p.nc

    m, nz = a.shape

    assert y.shape[0] == m
    R = a.copy()
    y1 = y.copy()

    for i in range(startrow, m):
        oi = offset[i]
        for j in range(oi, nc):
            # rotate only the lower diagonal
            if j >= min(i, nc):
                break

            # In dense format: diag a1[j, j] vs a1[i, j]
            c, s, r = dlartg(R[j, 0], R[i, 0])

            # rotate l.h.s.
            R[j, 0] = r
            for l in range(1, nz):
                R[j, l], R[i, l-1] = fprota(c, s, R[j, l], R[i, l])
            R[i, -1] = 0.0

            # rotate r.h.s.
            for l in range(y1.shape[1]):
                y1[j, l], y1[i, l] = fprota(c, s, y1[j, l], y1[i, l])

    # convert to packed
    offs = list(range(R.shape[0]))
    R_p = PackedMatrix(R, np.array(offs, dtype=np.int64), nc)

    return R_p, y1


def fprota(c, s, a, b):
    """Givens rotate [a, b].

    [aa] = [ c s] @ [a]
    [bb]   [-s c]   [b]

    """
    aa =  c*a + s*b
    bb = -s*a + c*b
    return aa, bb


def fpback(R_p, y):
    """Backsubsitution solve upper triangular banded `R @ c = y.`

    `R` is in the "packed" format: `R[i, :]` is `a[i, i:i+k+1]`
    """
    R = R_p.a
    _, nz = R.shape
    nc = R_p.nc
    assert y.shape[0] == R.shape[0]

    c = np.zeros_like(y[:nc])
    c[nc-1, ...] = y[nc-1] / R[nc-1, 0]
    for i in range(nc-2, -1, -1):
        nel = min(nz, nc-i)
        # NB: broadcast R across trailing dimensions of `c`.
        summ = (R[i, 1:nel, None] * c[i+1:i+nel, ...]).sum(axis=0)
        c[i, ...] = ( y[i] - summ ) / R[i, 0]
    return c


class TestGivensQR:
    # Test row-by-row QR factorization, used for the LSQ spline construction.
    # This is implementation detail; still test it separately.
    def _get_xyt(self, n):
        k = 3
        x = np.arange(n, dtype=float)
        y = x**3 + 1/(1+x)
        t = _not_a_knot(x, k)
        return x, y, t, k

    def test_vs_full(self):
        n = 10
        x, y, t, k = self._get_xyt(n)

        # design matrix
        a_csr = BSpline.design_matrix(x, t, k)

        # dense QR
        q, r = sl.qr(a_csr.todense())
        qTy = q.T @ y

        # prepare the PackedMatrix to factorize
        # convert to "packed" format
        m, nc = a_csr.shape
        assert nc == t.shape[0] - k - 1

        offset = a_csr.indices[::(k+1)]
        offset = np.ascontiguousarray(offset, dtype=np.int64)
        A = a_csr.data.reshape(m, k+1)

        R = PackedMatrix(A, offset, nc)
        y_ = y[:, None]     # _qr_reduce requires `y` a 2D array
        _dierckx.qr_reduce(A, offset, nc, y_)      # modifies arguments in-place

        # signs may differ
        xp_assert_close(np.minimum(R.todense() + r,
                                   R.todense() - r), np.zeros_like(r), atol=1e-15)
        xp_assert_close(np.minimum(abs(qTy - y_[:, 0]),
                                   abs(qTy + y_[:, 0])), np.zeros_like(qTy), atol=2e-13)

        # sign changes are consistent between Q and R:
        c_full = sl.solve(r, qTy)
        c_banded, _, _ = _dierckx.fpback(R.a, R.nc, x, y_, t, k, np.ones_like(y), y_)
        xp_assert_close(c_full, c_banded[:, 0], atol=5e-13)

    def test_py_vs_compiled(self):
        # test _qr_reduce vs a python implementation
        n = 10
        x, y, t, k = self._get_xyt(n)

        # design matrix
        a_csr = BSpline.design_matrix(x, t, k)
        m, nc = a_csr.shape
        assert nc == t.shape[0] - k - 1

        offset = a_csr.indices[::(k+1)]
        offset = np.ascontiguousarray(offset, dtype=np.int64)
        A = a_csr.data.reshape(m, k+1)

        R = PackedMatrix(A, offset, nc)
        y_ = y[:, None]

        RR, yy = _qr_reduce_py(R, y_)
        _dierckx.qr_reduce(A, offset, nc , y_)   # in-place

        xp_assert_close(RR.a, R.a, atol=1e-15)
        xp_assert_equal(RR.offset, R.offset, check_dtype=False)
        assert RR.nc == R.nc
        xp_assert_close(yy, y_, atol=1e-15)

    # Test C-level construction of the design matrix

    def test_data_matrix(self):
        n = 10
        x, y, t, k = self._get_xyt(n)
        w = np.arange(1, n+1, dtype=float)

        A, offset, nc = _dierckx.data_matrix(x, t, k, w)

        m = x.shape[0]
        a_csr = BSpline.design_matrix(x, t, k)
        a_w = (a_csr * w[:, None]).tocsr()
        A_ = a_w.data.reshape((m, k+1))
        offset_ = a_w.indices[::(k+1)].astype(np.int64)

        xp_assert_close(A, A_, atol=1e-15)
        xp_assert_equal(offset, offset_)
        assert nc == t.shape[0] - k - 1

    def test_fpback(self):
        n = 10
        x, y, t, k = self._get_xyt(n)
        y = np.c_[y, y**2]
        A, offset, nc = _dierckx.data_matrix(x, t, k, np.ones_like(x))
        R = PackedMatrix(A, offset, nc)
        _dierckx.qr_reduce(A, offset, nc, y)

        c = fpback(R, y)
        cc, _, _ = _dierckx.fpback(A, nc, x, y, t, k, np.ones_like(x), y)

        xp_assert_close(cc, c, atol=1e-14)

    def test_evaluate_all_bspl(self):
        n = 10
        x, _, t, k = self._get_xyt(n)
        zero_array = np.zeros((k + 1,), dtype=float)
        for xval in x:
            xp_assert_equal(
                _dierckx.evaluate_all_bspl(t, k, xval, n, k + 2), zero_array)
            xp_assert_equal(
                _dierckx.evaluate_all_bspl(t, k, xval, n, 2*k), zero_array)


def data_file(basename):
    return os.path.join(os.path.abspath(os.path.dirname(__file__)),
                        'data', basename)

# Shared fixtures for the invalid-input cases of the make_smoothing_spline
# user-knots path (test_user_defined_knots_invalid_cases): one valid knot
# vector (_t_good) and one violating each validation rule.
_x_err = np.linspace(-2.0, 2.0, 100)
_y_err = _x_err**2 + np.sin(4 * _x_err)
_t_good = np.r_[[-2.0]*4, [-1.0, 0.0, 1.0], [2.0]*4]
_t_unsorted = np.r_[[-2.0]*4, [0.0, -1.0, 1.0], [2.0]*4]  # interior swapped
_t_short = np.r_[[-2.0]*3, [2.0]*3]                       # only 6 knots
_t_narrow = np.r_[[0.0]*4, [0.5], [1.0]*4]                # data outside [0, 1]
_t_mult3 = np.r_[[-2.0]*4, [0.0]*3, [2.0]*4]              # interior multiplicity 3
_t_mult5b = np.r_[[-2.0]*5, [0.0], [2.0]*4]               # boundary multiplicity 5
_t_unclamped = np.r_[[-4., -3.5, -3., -2.], [0.], [2., 3., 3.5, 4.]]  # not clamped

def _dense_omega(ab, m):
    """Reconstruct a dense symmetric matrix from (4, m) upper-banded storage.

    Used for the penalty matrix Omega of the smoothing spline,
    ``Omega[i, j] = integral(B_i'' * B_j'')``, which
    ``_penalty_matrix_banded`` returns in banded form.
    """
    omega = np.zeros((m, m))
    for i in range(4):
        omega += np.diag(ab[3 - i, i:], -i)
        if i > 0:
            omega += np.diag(ab[3 - i, i:], i)
    return omega

@make_xp_test_case(make_smoothing_spline)
class TestSmoothingSpline:
    #
    # test make_smoothing_spline
    #
    def test_invalid_input(self):
        rng = np.random.RandomState(1234)
        n = 100
        x = np.sort(rng.random_sample(n) * 4 - 2)
        y = x**2 * np.sin(4 * x) + x**3 + rng.normal(0., 1.5, n)

        # ``x`` and ``y`` should have same shapes (1-D array)
        with assert_raises(ValueError):
            make_smoothing_spline(x, y[1:])
        with assert_raises(ValueError):
            make_smoothing_spline(x[1:], y)
        with assert_raises(ValueError):
            make_smoothing_spline(x.reshape(1, n), y)

        # ``x`` should be an ascending array
        with assert_raises(ValueError):
            make_smoothing_spline(x[::-1], y)

        x_dupl = np.copy(x)
        x_dupl[0] = x_dupl[1]

        with assert_raises(ValueError):
            make_smoothing_spline(x_dupl, y)

        # x and y length must be >= 5
        x = np.arange(4)
        y = np.ones(4)
        exception_message = "``x`` and ``y`` length must be at least 5"
        with pytest.raises(ValueError, match=exception_message):
            make_smoothing_spline(x, y)

    def test_compare_with_GCVSPL(self):
        """
        Data is generated in the following way:
        >>> np.random.seed(1234)
        >>> n = 100
        >>> x = np.sort(np.random.random_sample(n) * 4 - 2)
        >>> y = np.sin(x) + np.random.normal(scale=.5, size=n)
        >>> np.savetxt('x.csv', x)
        >>> np.savetxt('y.csv', y)

        We obtain the result of performing the GCV smoothing splines
        package (by Woltring, gcvspl) on the sample data points
        using its version for Octave (https://github.com/srkuberski/gcvspl).
        In order to use this implementation, one should clone the repository
        and open the folder in Octave.
        In Octave, we load up ``x`` and ``y`` (generated from Python code
        above):

        >>> x = csvread('x.csv');
        >>> y = csvread('y.csv');

        Then, in order to access the implementation, we compile gcvspl files in
        Octave:

        >>> mex gcvsplmex.c gcvspl.c
        >>> mex spldermex.c gcvspl.c

        The first function computes the vector of unknowns from the dataset
        (x, y) while the second one evaluates the spline in certain points
        with known vector of coefficients.

        >>> c = gcvsplmex( x, y, 2 );
        >>> y0 = spldermex( x, c, 2, x, 0 );

        If we want to compare the results of the gcvspl code, we can save
        ``y0`` in csv file:

        >>> csvwrite('y0.csv', y0);

        """
        # load the data sample
        with np.load(data_file('gcvspl.npz')) as data:
            # data points
            x = data['x']
            y = data['y']

            y_GCVSPL = data['y_GCVSPL']
        y_compr = make_smoothing_spline(x, y)(x)

        # such tolerance is explained by the fact that the spline is built
        # using an iterative algorithm for minimizing the GCV criteria. These
        # algorithms may vary, so the tolerance should be rather low.
        # Not checking dtypes as gcvspl.npz stores little endian arrays, which
        # result in conflicting dtypes on big endian systems.
        xp_assert_close(y_compr, y_GCVSPL, atol=1e-4, rtol=1e-4, check_dtype=False)

    def test_non_regularized_case(self, xp):
        """
        In case the regularization parameter is 0, the resulting spline
        is an interpolation spline with natural boundary conditions.
        """
        # create data sample
        rng = np.random.RandomState(1234)
        n = 100
        x = np.sort(rng.random_sample(n) * 4 - 2)
        y = x**2 * np.sin(4 * x) + x**3 + rng.normal(0., 1.5, n)

        x, y = xp.asarray(x), xp.asarray(y)

        spline_GCV = make_smoothing_spline(x, y, lam=0.)
        spline_interp = make_interp_spline(x, y, 3, bc_type='natural')

        grid = xp.linspace(x[0], x[-1], 2 * n)
        xp_assert_close(spline_GCV(grid),
                        spline_interp(grid),
                        atol=1e-15)

    @pytest.mark.fail_slow(2)
    def test_weighted_smoothing_spline(self, xp):
        # create data sample
        rng = np.random.RandomState(1234)
        n = 100
        x = np.sort(rng.random_sample(n) * 4 - 2)
        y = x**2 * np.sin(4 * x) + x**3 + rng.normal(0., 1.5, n)

        x, y = map(xp.asarray, (x, y))

        spl = make_smoothing_spline(x, y)

        # in order not to iterate over all of the indices, we select 10 of
        # them randomly
        for ind in rng.choice(range(100), size=10):
            w = xp.ones(n)
            xpx.at(w, int(ind)).set(30.)    # w[int(ind)] = 30.
            spl_w = make_smoothing_spline(x, y, w)
            # check that spline with weight in a certain point is closer to the
            # original point than the one without weights
            orig = abs(spl(x[ind]) - y[ind])
            weighted = abs(spl_w(x[ind]) - y[ind])

            if orig < weighted:
                raise ValueError(f'Spline with weights should be closer to the'
                                 f' points than the original one: {orig:.4} < '
                                 f'{weighted:.4}')

    def test_user_defined_knots(self):
        # user-supplied knots are used verbatim in the returned spline
        rng = np.random.RandomState(1234)
        n = 10
        x = np.sort(rng.random_sample(n) * 4 - 2)
        y = x**2 * np.sin(4*x) + x**3 + rng.normal(0., 1.5, n)
        # interior knots at data quantiles, guaranteed inside the range
        t = np.r_[[x[0]]*4, x[[3, 5, 7]], [x[-1]]*4]
        spl = make_smoothing_spline(x, y, lam=0.5, t=t)
        xp_assert_close(spl.t, t, atol=1e-15)

    @pytest.mark.parametrize("lam", [1e-4, 0.5, 100.0])
    def test_knots_equal_abscissa(self, lam):
        # Calling with t=None builds the clamped knot vector at the data
        # sites internally; passing that same vector explicitly via t=
        # must reproduce the t=None result exactly, both go through the
        # same solve.
        rng = np.random.RandomState(1234)
        n = 10
        x = np.sort(rng.random_sample(n) * 4 - 2)
        y = x**2 + np.sin(4*x) + x**3 + rng.normal(0., 1.5, n)
        t = np.r_[[x[0]]*4, x[1:-1], [x[-1]]*4]
        spl1 = make_smoothing_spline(x, y, lam=lam, t=t)
        spl2 = make_smoothing_spline(x, y, lam=lam)
        xp_assert_close(spl1.t, t, atol=0)      # user knots are used verbatim
        xp_assert_close(spl1.t, spl2.t, atol=1e-15)
        xp_assert_close(spl1.c, spl2.c, atol=0)

    def test_lam_zero_matches_lsq_spline(self):
        # at lam=0 the smoothing spline reduces to an ordinary
        # least-squares spline on the same knots (7 coefficients < 10
        # data points, so the solution is unique). The two routes agree
        # to ~8 ulp; rtol leaves margin for BLAS variation.
        rng = np.random.RandomState(1234)
        n = 10
        x = np.sort(rng.random_sample(n) * 4 - 2)
        y = x**2 + np.sin(4*x) + x**3 + rng.normal(0., 1.5, n)
        t = np.r_[[x[0]]*4, [-1.0, 0.0, 1.0], [x[-1]]*4]

        spl = make_smoothing_spline(x, y, lam=0.0, t=t)
        spl_lsq = make_lsq_spline(x, y, t)

        xp_assert_close(spl.t, spl_lsq.t, atol=1e-15)
        xp_assert_close(spl.c, spl_lsq.c, rtol=1e-13)

    def test_penalty_matrix_is_valid(self):
        # structural invariants of the penalty matrix, on deliberately
        # non-uniform knots (none of the properties below rely on
        # equidistant spacing)
        rng = np.random.RandomState(5)
        breaks = np.sort(np.r_[0.0, rng.uniform(0, 99, 98), 99.0])
        t = np.r_[[0.] * 3, breaks, [99.] * 3]
        m = len(t) - 4
        ab = _penalty_matrix_banded(t)
        assert ab.shape == (4, m)

        omega = _dense_omega(ab, m)

        # The null space of Omega is the coefficient vectors of splines
        # with zero curvature, i.e. of the constant and linear functions.
        # In the B-spline basis, the constant function 1 has coefficient
        # vector `ones` (the basis sums to 1), and the linear function
        # f(u) = u has coefficient vector `greville`, the knot averages:
        # sum_j greville[j] * B_j(u) == u exactly, for any knot vector,
        # equidistant or not (de Boor, "B(asic)-Spline Basics",
        # eqs. (4.7)-(4.8)). Both products below must therefore be zero.
        greville = np.array([t[i+1:i+4].mean() for i in range(m)])
        # these coefficient vectors reproduce the constant and identity
        # functions
        u = np.linspace(t[3], t[-4], 57)
        xp_assert_close(BSpline(t, np.ones(m), 3)(u), np.ones_like(u),
                        atol=1e-14)
        xp_assert_close(BSpline(t, greville, 3)(u), u, atol=1e-11)
        # zero is meant relative to the size of Omega's entries, which
        # grow like 1/h^3 for narrow knot intervals
        scale = np.abs(omega).max()
        xp_assert_close(omega @ np.ones(m), np.zeros(m), atol=1e-15 * scale)
        xp_assert_close(omega @ greville, np.zeros(m),
                        atol=1e-13 * scale * np.abs(greville).max())
        # and a general line a + b*u has coefficients a*ones + b*greville,
        # so it is in the null space too
        line = 2.5 * np.ones(m) - 1.5 * greville
        xp_assert_close(omega @ line, np.zeros(m),
                        atol=1e-13 * scale * np.abs(line).max())

    def test_penalty_matrix_matches_R(self):
        # Penalty matrix vs. R's fda::bsplinepen (values generated
        # with R 4.5.2, fda 6.3.0). To reproduce, in R:
        #
        #   install.packages("fda")
        #   library(fda)
        #   # norder = 4 means cubic splines (order = degree + 1)
        #   basis <- create.bspline.basis(rangeval=c(0,5), breaks=0:5, norder=4)
        #   # Lfdobj = 2: penalize the 2nd derivative, i.e. the matrix
        #   # of integrals of B_i'' * B_j'' -- same as _penalty_matrix_banded
        #   print(bsplinepen(basis, Lfdobj=2), digits=13)
        #
        # References:
        # https://www.rdocumentation.org/packages/fda/versions/6.2.0/topics/bsplinepen
        omega_R = np.array([
            [ 12.  , -16.5 ,  3.5  ,  1.   ,  0.   ,  0.   ,  0.  ,   0.  ],
            [-16.5 ,  24.  , -6.75 , -1.   ,  0.25 ,  0.   ,  0.  ,   0.  ],
            [  3.5 ,  -6.75,  4.5  , -4/3  , -1/12 ,  1/6  ,  0.  ,   0.  ],
            [  1.  ,  -1.  , -4/3  ,  8/3  , -1.5  , -1/12 ,  0.25,   0.  ],
            [  0.  ,   0.25, -1/12 , -1.5  ,  8/3  , -4/3  , -1.  ,   1.  ],
            [  0.  ,   0.  ,  1/6  , -1/12 , -4/3  ,  4.5  , -6.75,   3.5 ],
            [  0.  ,   0.  ,  0.   ,  0.25 , -1.   , -6.75 , 24.  , -16.5 ],
            [  0.  ,   0.  ,  0.   ,  0.   ,  1.   ,  3.5  ,-16.5 ,  12.  ],
        ])

        t = np.r_[[0.] * 3, np.arange(6.), [5.] * 3]   # clamped, uniform breaks 0..5
        m = len(t) - 4
        ab = _penalty_matrix_banded(t)
        omega = _dense_omega(ab, m)
        xp_assert_close(omega, omega_R, atol=1e-9)

    def test_fitted_spline_matches_R_fda(self):
        # Full fitted spline (not just the penalty matrix) vs R's
        # fda::smooth.basis (method="chol", the default), with user knots
        # away from the data sites. fda accepts the basis and lambda
        # directly; smooth.spline would need the knots rescaled to [0, 1]
        # and lambda converted by range(x)**3. Values generated with
        # R 4.5.2, fda 6.3.0. To reproduce, in R:
        #
        #   install.packages("fda")
        #   library(fda)
        #   x <- seq(0, 10, by = 1)
        #   y <- c(1.2, 0.8, 2.1, 1.9, 3.2, 2.8, 4.1, 3.7, 5.0, 4.6, 5.9)
        #   basis <- create.bspline.basis(rangeval = c(0, 10),
        #                                 breaks = c(0, 2.5, 5, 7.5, 10),
        #                                 norder = 4)
        #   fdp <- fdPar(basis, Lfdobj = 2, lambda = 0.5)
        #   fit <- smooth.basis(x, y, fdp)
        #   xtest <- c(0, 0.5, 1.7, 3.3, 5, 6.8, 8.1, 9.4, 10)
        #   print(eval.fd(xtest, fit$fd), digits = 13)
        fda_vals = np.array([0.988714558603, 1.101234759497, 1.574112704623,
                             2.391919714267, 3.236107671481, 4.019879251234,
                             4.592498381270, 5.296746001197, 5.711071116938])

        x = np.arange(11.0)
        y = np.array([1.2, 0.8, 2.1, 1.9, 3.2, 2.8, 4.1, 3.7, 5.0, 4.6, 5.9])
        t = np.r_[[0.]*4, [2.5, 5.0, 7.5], [10.]*4]
        spl = make_smoothing_spline(x, y, lam=0.5, t=t)
        xtest = np.array([0, 0.5, 1.7, 3.3, 5, 6.8, 8.1, 9.4, 10.0])
        xp_assert_close(spl(xtest), fda_vals, atol=1e-10)

    def test_matches_R_smooth_spline(self):
        # vs base R's smooth.spline at knots = clamped data sites.
        # smooth.spline internally rescales x to [0, 1]; its reported
        # lambda maps to ours as lam = lambda_R * (x range)**3.
        # Values generated with R 4.5.2 (smooth.spline is in the
        # built-in stats package). To reproduce, in R:
        #   x <- seq(0, 10, by = 1)
        #   y <- c(1.2, 0.8, 2.1, 1.9, 3.2, 2.8, 4.1, 3.7, 5.0, 4.6, 5.9)
        #   sfit <- smooth.spline(x, y, all.knots = TRUE, spar = 0.5)
        #   print(sfit$lambda, digits = 13)    # 2.678534932760e-03
        #   print(predict(sfit, x)$y, digits = 13)
        # The ~2e-5 tolerance is smooth.spline's own deviation: fda
        # solving the identical problem differs from it by the same
        # amount, while this implementation matches fda to ~4e-13.
        ss_vals = np.array([0.934363740275, 1.315436569220, 1.763673948545,
                            2.238708679812, 2.730925815119, 3.196337578928,
                            3.662177343140, 4.113250679358, 4.593169336058,
                            5.095038259122, 5.656918050422])

        x = np.arange(11.0)
        y = np.array([1.2, 0.8, 2.1, 1.9, 3.2, 2.8, 4.1, 3.7, 5.0, 4.6, 5.9])
        t = np.r_[[x[0]]*4, x[1:-1], [x[-1]]*4]
        lam = 2.678534932760e-03 * 10.0**3     # lambda_R * range^3
        spl = make_smoothing_spline(x, y, lam=lam, t=t)
        xp_assert_close(spl(x), ss_vals, atol=5e-5)

    def test_schoenberg_whitney_violation_matches_R_fda(self):
        # Knots placed across a data-free region: the support of some
        # basis function contains no data site, so the Schoenberg-Whitney
        # condition is violated and X is rank deficient. For lam > 0 the
        # penalized system is still positive definite (the penalty
        # determines the coefficients the data cannot see), and the
        # result matches R's fda::smooth.basis on the same problem.
        # Values generated with R 4.5.2, fda 6.3.0. To reproduce, in R:
        #   library(fda)
        #   x <- c(seq(0, 0.25, length.out = 10),
        #          seq(0.75, 1.0, length.out = 10))
        #   y <- sin(6 * x) + 0.05 * cos(29 * x)
        #   basis <- create.bspline.basis(rangeval = c(0, 1),
        #                                 breaks = seq(0, 1, by = 0.1),
        #                                 norder = 4)
        #   fit <- smooth.basis(x, y, fdPar(basis, Lfdobj = 2,
        #                                   lambda = 1e-4))
        #   xtest <- c(0, 0.15, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9, 1.0)
        #   print(eval.fd(xtest, fit$fd), digits = 13)
        fda_vals = np.array([
            0.056236187672, 0.772862300717, 1.015536599705, 0.620429667553,
            0.066217067456, -0.508027108914, -1.005775420755,
            -0.750404680158, -0.351858389890])

        x = np.r_[np.linspace(0, 0.25, 10), np.linspace(0.75, 1.0, 10)]
        y = np.sin(6 * x) + 0.05 * np.cos(29 * x)
        tk = np.linspace(0, 1, 11)
        t = np.r_[[0.0]*3, tk, [1.0]*3]
        m = len(t) - 4
        # the violation is explicit, not assumed: at least one basis
        # function's support (t[j], t[j+4]) contains no data site
        violating = [j for j in range(m)
                     if not np.any((x > t[j]) & (x < t[j + 4]))]
        assert violating, "test setup must violate Schoenberg-Whitney"

        spl = make_smoothing_spline(x, y, lam=1e-4, t=t)
        xtest = np.array([0, 0.15, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9, 1.0])
        xp_assert_close(spl(xtest), fda_vals, atol=1e-10)

    def test_matches_R_smooth_spline_user_knots(self):
        # vs base R's smooth.spline with the *same user knots* forced on
        # both sides: smooth.spline takes interior knots rescaled to
        # [0, 1] via a numeric all.knots, and its lambda maps to ours as
        # lam = lambda_R * (x range)**3. This exercises the t != x path
        # against smooth.spline directly, dictionary included.
        # Values generated with R 4.5.2. To reproduce, in R:
        #   x <- seq(0, 4, length.out = 25)
        #   y <- sin(2 * x) + 0.25 * cos(11 * x)
        #   fit <- smooth.spline(x, y, lambda = 2.5e-4,
        #                        all.knots = c(0, c(0.8, 1.6, 2.4, 3.2)/4, 1))
        #   print(predict(fit, x)$y, digits = 13)
        ss_vals = np.array([
            0.186934310559, 0.398964576311, 0.615561309543, 0.802353148027,
            0.924968729531, 0.949118524911, 0.857861618688, 0.672964143810,
            0.421429550558, 0.130261289212, -0.173534266971, -0.462837114035,
            -0.710379637727, -0.888884358749, -0.971073797804, -0.931861991688,
            -0.778954551359, -0.545300106493, -0.264496624871, 0.029857925730,
            0.307339119993, 0.560976994885, 0.794313946790, 1.010941958691,
            1.214453013571])

        x = np.linspace(0, 4, 25)
        y = np.sin(2 * x) + 0.25 * np.cos(11 * x)
        t = _augknt(np.r_[0.0, 0.8, 1.6, 2.4, 3.2, 4.0], 3)
        lam = 2.5e-4 * 4.0**3                  # lambda_R * range^3
        spl = make_smoothing_spline(x, y, lam=lam, t=t)
        xp_assert_close(spl(x), ss_vals, atol=5e-4)

    def test_matches_julia_smoothing_splines(self):
        # vs Julia's SmoothingSplines.jl (Reinsch algorithm) at
        # knots = clamped data sites. Its lambda parametrization matches
        # this function's directly (no rescaling). Values generated with
        # Julia 1.12.6, SmoothingSplines.jl 0.3.2. To reproduce, in Julia:
        #   using Pkg; Pkg.add("SmoothingSplines")
        #   using SmoothingSplines
        #   X = collect(0.0:1.0:10.0)
        #   Y = [1.2, 0.8, 2.1, 1.9, 3.2, 2.8, 4.1, 3.7, 5.0, 4.6, 5.9]
        #   spl = fit(SmoothingSpline, X, Y, 0.5)
        #   predict(spl)     # printed with digits=12
        jl_vals = np.array([1.004132155304, 1.242739695465, 1.725503026530,
                            2.231090669939, 2.779556989959, 3.214482118771,
                            3.691512605712, 4.089962309864, 4.565646806484,
                            5.035378786942, 5.719994835029])

        x = np.arange(11.0)
        y = np.array([1.2, 0.8, 2.1, 1.9, 3.2, 2.8, 4.1, 3.7, 5.0, 4.6, 5.9])
        t = np.r_[[x[0]]*4, x[1:-1], [x[-1]]*4]
        spl = make_smoothing_spline(x, y, lam=0.5, t=t)
        xp_assert_close(spl(x), jl_vals, atol=1e-10)

    def test_matches_octave_csaps(self):
        # vs Octave's csaps (octave-forge splines package) at
        # knots = clamped data sites. csaps minimizes
        # p*sum((y - f)^2) + (1-p)*integral(f''^2), so its parameter maps
        # to this function's as lam = (1 - p)/p (verified exact).
        # Values generated with Octave 11.1.0, splines package 1.3.5
        # (`pkg install -forge splines`). To reproduce, in Octave:
        #
        #   pkg load splines
        #   x = 0:1:10;
        #   y = [1.2, 0.8, 2.1, 1.9, 3.2, 2.8, 4.1, 3.7, 5.0, 4.6, 5.9];
        #   yi = csaps(x, y, 0.5, x);
        #   printf("%.12f, ", yi)
        oc_vals = np.array([0.971487266662, 1.281164590875, 1.739160549945,
                            2.233157293159, 2.755676289164, 3.211328004654,
                            3.676857830573, 4.099370134810, 4.572947708294,
                            5.067125662266, 5.691724669597])

        x = np.arange(11.0)
        y = np.array([1.2, 0.8, 2.1, 1.9, 3.2, 2.8, 4.1, 3.7, 5.0, 4.6, 5.9])
        t = np.r_[[x[0]]*4, x[1:-1], [x[-1]]*4]
        spl = make_smoothing_spline(x, y, lam=1.0, t=t)     # (1 - 0.5)/0.5
        xp_assert_close(spl(x), oc_vals, atol=1e-10)

    @pytest.mark.parametrize("y, kwargs, err, match", [
        pytest.param(_y_err, dict(t=_t_good, lam=np.ones(5)),
                     NotImplementedError, "must be a scalar", id="array-lam"),
        pytest.param(_y_err, dict(t=_t_good, lam=-1.0),
                     ValueError, "non-negative", id="negative-lam"),
        pytest.param(_y_err, dict(t=_t_unsorted, lam=0.5),
                     ValueError, "non-decreasing", id="unsorted-t"),
        pytest.param(_y_err, dict(t=_t_short, lam=0.5),
                     ValueError, "at least 8 knots", id="too-few-knots"),
        pytest.param(_y_err, dict(t=_t_narrow, lam=0.5),
                     ValueError, "within the base interval",
                     id="data-outside-t"),
        pytest.param(_y_err, dict(t=np.r_[[-2.0]*4, [0.0, np.inf], [2.0]*4],
                                  lam=0.5),
                     ValueError, "infs or nans", id="inf-interior"),
        pytest.param(_y_err, dict(t=np.r_[[-2.0]*4, [0.0], [np.inf]*4],
                                  lam=0.5),
                     ValueError, "infs or nans", id="inf-boundary"),
        pytest.param(_y_err, dict(t=np.r_[[-2.0]*4, [0.0, np.nan], [2.0]*4],
                                  lam=0.5),
                     ValueError, "infs or nans", id="nan-in-t"),
        pytest.param(_y_err, dict(t=_t_mult3, lam=0.5),
                     ValueError, "continuous first derivative",
                     id="interior-multiplicity-over-2"),
        pytest.param(_y_err, dict(t=_t_mult5b, lam=0.5),
                     ValueError, "multiplicity exactly 4",
                     id="boundary-multiplicity-over-4"),
        pytest.param(_y_err, dict(t=_t_unclamped, lam=0.5),
                     ValueError, "must be clamped", id="unclamped-t"),
    ])
    def test_user_defined_knots_invalid_cases(self, y, kwargs, err, match):
        # invalid inputs on the user-knots path raise with a clear message
        with assert_raises(err, match=match):
            make_smoothing_spline(_x_err, y, **kwargs)

    def test_user_defined_knots_batched_y(self):
        # each column of a batched y gives the same fit as on its own
        rng = np.random.default_rng(1234)
        x = np.sort(rng.uniform(0, 4, 30))
        y = np.stack([np.sin(2 * x), np.cos(x), x**2], axis=1)
        t = _augknt(np.linspace(x[0], x[-1], 10), 3)
        lam = 1e-3

        spl = make_smoothing_spline(x, y, lam=lam, t=t)
        xx = np.linspace(x[0], x[-1], 100)
        for j in range(y.shape[1]):
            spl_j = make_smoothing_spline(x, y[:, j], lam=lam, t=t)
            xp_assert_close(spl(xx)[:, j], spl_j(xx), rtol=1e-13)

    def test_user_defined_knots_batched_y_gcv(self):
        # with lam=None each column is smoothed independently, so the
        # result must match fitting the columns one by one
        rng = np.random.default_rng(1234)
        x = np.sort(rng.uniform(0, 4, 30))
        y = np.stack([np.sin(2 * x) + 0.1 * rng.normal(size=30),
                      np.cos(x) + 0.1 * rng.normal(size=30)], axis=1)
        t = _augknt(np.linspace(x[0], x[-1], 10), 3)

        spl = make_smoothing_spline(x, y, lam=None, t=t)
        xx = np.linspace(x[0], x[-1], 100)
        for j in range(y.shape[1]):
            spl_j = make_smoothing_spline(x, y[:, j], lam=None, t=t)
            xp_assert_close(spl(xx)[:, j], spl_j(xx), rtol=1e-12)

    def test_user_defined_knots_batched_y_axis(self):
        # n-D y with an axis argument gives the same output shape as the
        # t=None path
        rng = np.random.default_rng(1234)
        x = np.sort(rng.uniform(0, 4, 30))
        y = rng.normal(size=(2, 30, 3))
        t = _augknt(np.linspace(x[0], x[-1], 10), 3)

        spl = make_smoothing_spline(x, y, lam=1e-3, t=t, axis=1)
        spl_ref = make_smoothing_spline(x, y, lam=1e-3, axis=1)
        xx = np.linspace(x[0], x[-1], 50)
        assert spl(xx).shape == spl_ref(xx).shape

    @pytest.mark.parametrize("scale", [
        pytest.param(4.0, id="normal"),
        pytest.param(3e-6, id="tiny"),
        pytest.param(1e6, id="huge"),
    ])
    def test_gcv_user_knots_scale_free(self, scale):
        """Auto lam selection works at any data scale: the search window is
        the dimensionless log10(lam / r), so it needs no absolute bounds."""
        rng = np.random.default_rng(11)
        x = np.sort(rng.uniform(0, scale, 50))
        y = np.sin(2 * np.pi * 3 * x / scale) + 0.3 * rng.normal(size=50)
        tk = np.linspace(x[0], x[-1], 15)
        t = _augknt(tk, 3)
        f = make_smoothing_spline(x, y, t=t)
        assert np.all(np.isfinite(f(x)))
        # the fit should be reasonable.
        assert np.sqrt(np.mean((f(x) - y)**2)) < 0.75 * np.std(y)

    def test_gcv_user_knots_matches_grid_argmin(self):
        """GCV-selected fit agrees with the fit at the argmin of a log-lam grid."""
        rng = np.random.default_rng(42)
        x = np.sort(rng.uniform(0, 4, 40))
        y = np.sin(2 * x) + 0.3 * rng.normal(size=40)
        tk = np.linspace(x[0], x[-1], 12)
        t = _augknt(tk, 3)
        n = len(x)
        lams = np.logspace(-6, 3, 12)
        eye = np.eye(n)
        V = np.empty(len(lams))
        for i, lam in enumerate(lams):
            yhat = make_smoothing_spline(x, y, lam=lam, t=t)(x)
            trA = sum(make_smoothing_spline(x, eye[:, k], lam=lam, t=t)(x)[k]
                      for k in range(n))
            V[i] = np.mean((y - yhat)**2) / (1 - trA / n)**2
        i_star = np.argmin(V)
        lam_star = lams[i_star]
        f_auto = make_smoothing_spline(x, y, t=t)(x)
        f_star = make_smoothing_spline(x, y, lam=lam_star, t=t)(x)
        # The fits at the neighboring grid points bound how much the fit
        # can move over one grid step. Use that bound as the tolerance, so
        # the test checks "within one grid step" exactly.
        f_lo = make_smoothing_spline(x, y, lam=lams[i_star - 1], t=t)(x)
        f_hi = make_smoothing_spline(x, y, lam=lams[i_star + 1], t=t)(x)
        atol = max(np.max(np.abs(f_star - f_lo)), np.max(np.abs(f_hi - f_star)))
        xp_assert_close(f_auto, f_star, atol=atol)

    @pytest.mark.parametrize("n_breaks", [5, 13, 21, 29, 34, 42])
    def test_gcv_user_knots_stays_bounded(self, n_breaks):
        """Regression: the GCV fit must not blow up between the data sites."""
        rng = np.random.default_rng(8)
        x = np.sort(rng.uniform(0, 4, 40))
        y = np.sin(2 * x) + 0.2 * rng.normal(size=40)
        t = _augknt(np.linspace(x[0], x[-1], n_breaks), 3)
        f = make_smoothing_spline(x, y, lam=None, t=t)
        x_dense = np.linspace(x[0], x[-1], 2000)
        assert np.max(np.abs(f(x_dense))) < 2.0

    def test_gcv_more_coeffs_than_data(self):
        # m > n: GCV used to divide by zero near the interpolation limit
        rng = np.random.default_rng(11)
        x = np.sort(rng.uniform(0, 1, 15))
        y = np.sin(5 * x) + 0.3 * rng.standard_normal(15)
        t = np.r_[[0.] * 4, np.linspace(0, 1, 25)[1:-1], [1.] * 4]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=sl.LinAlgWarning)
            f = make_smoothing_spline(x, y, lam=None, t=t)
        assert np.isfinite(f.c).all()

    def test_compute_b_inv_all_four_bands(self):
        """All four bands of the inverse are computed, none is zeroed out."""
        rng = np.random.default_rng(3)
        n = 12
        A = np.zeros((n, n))
        for d in range(4):
            v = rng.random(n - d) * (0.3 if d else 1.0)
            A += np.diag(v, d) + (np.diag(v, -d) if d else 0)
        A += 4 * np.eye(n)
        ab = np.zeros((4, n))
        for d in range(4):
            ab[3 - d, d:] = np.diagonal(A, d)

        B = _compute_b_inv(ab)
        inv = np.linalg.inv(A)
        for d in range(4):
            xp_assert_close(B[3 - d, d:], np.diagonal(inv, d), atol=1e-14)

    def test_solve_coefficients_singular_system(self):
        """An ill-conditioned system emits an informative warning."""
        n = 12
        ab = np.zeros((4, n))
        ab[3] = 1.0
        ab[3, -1] = 1e-18
        with pytest.warns(sl.LinAlgWarning, match="ill-conditioned"):
            _solve_smoothing_spline_coefficients(
                ab, 0.0, np.zeros_like(ab), np.ones(n))

    def test_gcv_search_warns_at_most_once(self):
        """The lam values tried during the GCV search must not warn, only
        the final solve may."""
        rng = np.random.default_rng(14)
        x = np.sort(rng.uniform(0, 1, 10))
        y = 2.0 * x + 1.0 + 0.3 * rng.normal(size=10)
        t = np.r_[[0.0] * 4, np.linspace(0.01, 0.99, 100), [1.0] * 4]
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            make_smoothing_spline(x, y, t=t)
        n_warns = sum(issubclass(r.category, sl.LinAlgWarning) for r in rec)
        assert n_warns <= 1

    def test_gcv_user_knots_weights(self):
        """Unit weights reproduce the unweighted GCV fit; nonuniform weights run."""
        rng = np.random.default_rng(3)
        x = np.sort(rng.uniform(0, 4, 50))
        y = np.sin(2 * x) + 0.3 * rng.normal(size=50)
        tk = np.linspace(x[0], x[-1], 12)
        t = _augknt(tk, 3)
        f_now = make_smoothing_spline(x, y, w=np.ones_like(x), t=t)(x)
        f_no_w = make_smoothing_spline(x, y, t=t)(x)
        xp_assert_close(f_now, f_no_w, atol=1e-12)
        w = np.where(x < 2, 2.0, 0.5)
        f_w = make_smoothing_spline(x, y, w=w, t=t)(x)
        assert np.all(np.isfinite(f_w))

    def test_gcv_user_knots_vs_R(self):
        """GCV selection on fixed knots agrees with R's smooth.spline GCV."""
        # Reproduction session (R 4.5.2):
        #   x <- seq(0, 4, length.out = 25)
        #   y <- sin(2 * x) + 0.25 * cos(11 * x)
        #   fit <- smooth.spline(x, y, cv = FALSE,
        #                        all.knots = c(0, c(0.8, 1.6, 2.4, 3.2)/4, 1))
        #   predict(fit, x)$y    # fit$lambda = 2.463429220330e-04
        x = np.linspace(0, 4, 25)
        y = np.sin(2 * x) + 0.25 * np.cos(11 * x)
        t = _augknt(np.r_[0.0, 0.8, 1.6, 2.4, 3.2, 4.0], 3)
        r_yhat = np.array([
            0.186393846962, 0.398457768892, 0.615308455998, 0.802461275320,
            0.925431593898, 0.949816825933, 0.858608383717, 0.673605986607,
            0.421860372253, 0.130422278305, -0.173654841629, -0.463211951010,
            -0.710952857343, -0.889572201770, -0.971764625430, -0.932419617350,
            -0.779268094191, -0.545322368638, -0.264245078675, 0.030301137713,
            0.307835131483, 0.561388945297, 0.794533303938, 1.010888642951,
            1.214075397881])
        f = make_smoothing_spline(x, y, t=t)(x)
        xp_assert_close(f, r_yhat, atol=5e-4)

    def test_user_defined_knots_axis(self):
        # for 1-D `y` the axes 0 and -1 must give identical results, and
        # -1 must be normalized before being stored on the BSpline, else
        # evaluation fails
        x = np.linspace(0.0, 1.0, 12)
        y = np.sin(3 * x)
        t = np.r_[[x[0]]*4, x[1:-1], [x[-1]]*4]
        spl = make_smoothing_spline(x, y, lam=0.5, t=t, axis=-1)
        assert spl.axis == 0
        ref = make_smoothing_spline(x, y, lam=0.5, t=t, axis=0)
        xp_assert_close(spl(x), ref(x), atol=1e-14)

    def test_more_knots_than_data_lam_zero(self):
        # lam=0 is an unpenalized least-squares fit, so it needs at least
        # as many data points as basis functions. Why the requirement
        # exists only at lam=0: companion report, Sec. 15 FAQ 1
        x = np.linspace(-2.0, 2.0, 5)
        y = 2.0 * x + 1.0
        t = np.r_[[-2.0]*4, [-1.0, -0.5, 0.0, 0.5, 1.0], [2.0]*4]
        with assert_raises(ValueError, match="at least as many data points"):
            make_smoothing_spline(x, y, lam=0.0, t=t)

        # the same knots are fine once the penalty is active: straight lines
        # are in the null space of Omega (zero curvature and, on this data,
        # zero residual, so the objective is exactly zero), and the line is
        # reproduced exactly at any lam > 0
        spl = make_smoothing_spline(x, y, lam=1e-3, t=t)
        xp_assert_close(spl(x), y, atol=1e-10)

        # contrast: a parabola is representable on these knots but has
        # curvature, so its penalty is positive and for lam > 0 the fit
        # trades curvature for residual; exact reproduction must FAIL
        y2 = x**2 + 1.0
        spl2 = make_smoothing_spline(x, y2, lam=1e-3, t=t)
        assert np.max(np.abs(spl2(x) - y2)) > 1e-6

    def test_rank_deficient_system(self):
        # knots in a region with no data: at lam = 0 the basis functions
        # supported there are unconstrained and the system is singular
        t = np.r_[[0.0]*4, [0.1, 0.2, 0.3, 0.4], [1.0]*4]
        x = np.linspace(0.5, 1.0, 12)
        y = np.sin(3 * x)
        with assert_raises(ValueError, match="contains no data"):
            make_smoothing_spline(x, y, lam=0.0, t=t)

    def test_huge_lam_numerically_singular(self):
        # cond grows like lam, so a large enough lam breaks Cholesky even
        # though the matrix is mathematically positive definite
        x = np.linspace(0.0, 1.0, 60)
        y = x**2 + 0.1 * np.sin(20 * x)
        t = np.r_[[0.0]*4, [0.2, 0.4, 0.6, 0.8], [1.0]*4]
        # moderate-to-large lam is fine: the fit converges to its
        # straight-line limit
        make_smoothing_spline(x, y, lam=1e12, t=t)
        with assert_raises(ValueError, match="smaller `lam`"):
            make_smoothing_spline(x, y, lam=1e14, t=t)

    def test_penalty_invariant_under_knot_insertion(self):
        # the penalty is a property of the curve, not of its encoding:
        # with A the knot-insertion matrix taking single-knot coefficients
        # to double-knot coefficients of the same curve,
        # A^T @ Omega_double @ A must equal Omega_single identically
        t1 = np.r_[[0.0]*4, [0.3, 0.7], [1.0]*4]
        t2 = np.r_[[0.0]*4, [0.3, 0.7, 0.7], [1.0]*4]
        m1, m2 = len(t1) - 4, len(t2) - 4
        om1 = _dense_omega(_penalty_matrix_banded(t1), m1)
        om2 = _dense_omega(_penalty_matrix_banded(t2), m2)
        pts = np.linspace(0.0, 1.0, 50)
        B1 = BSpline.design_matrix(pts, t1, 3).toarray()
        B2 = BSpline.design_matrix(pts, t2, 3).toarray()
        A = np.linalg.lstsq(B2, B1, rcond=None)[0]
        xp_assert_close(A.T @ om2 @ A, om1, atol=1e-10)

    def test_duplicate_interior_knots(self):
        # interior knots may repeat to multiplicity 2 (see the multiplicity
        # validation in _make_smoothing_spline_user_knots for why higher
        # multiplicities are rejected). The penalized problem stays well
        # posed, and R's fda::bsplinepen accepts duplicated breaks as well.
        rng = np.random.RandomState(1234)
        n = 10
        x = np.sort(rng.random_sample(n) * 4 - 2)
        y = x**2 + np.sin(4*x) + rng.normal(0., 1.5, n)
        t = np.r_[[x[0]]*4, [0.0, 0.0], [x[-1]]*4]   # double interior knot
        spl = make_smoothing_spline(x, y, lam=0.5, t=t)
        # fit is finite and evaluates cleanly across the repeated knot
        xx = np.linspace(x[0], x[-1], 101)
        assert np.all(np.isfinite(spl(xx)))

        # the penalty matrix for a duplicated break matches
        # fda::bsplinepen exactly (integer-valued for these knots).
        # Reproduce in R (see test_penalty_matrix_matches_R for setup):
        #   basis <- create.bspline.basis(rangeval=c(0,1), norder=4,
        #                                 breaks=c(0, 0.5, 0.5, 1))
        #   print(bsplinepen(basis, Lfdobj=2))
        t2 = np.r_[[0.]*4, [0.5, 0.5], [1.]*4]
        m2 = len(t2) - 4
        ab = _penalty_matrix_banded(t2)
        omega = _dense_omega(ab, m2)
        omega_R = np.array([
            [  96., -144.,   24.,   24.,    0.,    0.],
            [-144.,  288., -144.,    0.,    0.,    0.],
            [  24., -144.,  192.,  -96.,    0.,   24.],
            [  24.,    0.,  -96.,  192., -144.,   24.],
            [   0.,    0.,    0., -144.,  288., -144.],
            [   0.,    0.,   24.,   24., -144.,   96.]])
        xp_assert_close(omega, omega_R, atol=1e-12)

    @pytest.mark.parametrize("kwargs", [
        pytest.param({}, id="t=None"),
        pytest.param({"t": np.r_[[0.]*4, [2.0], [4.]*4]}, id="user-t"),
    ])
    def test_duplicate_data_sites_rejected(self, kwargs):
        # duplicate x values are rejected on both code paths (the
        # ascending-x check runs before dispatch), so conflicting y
        # values at a repeated site cannot reach the solver. Users with
        # tied data must aggregate it first (e.g. average y per site).
        x = np.array([0., 1., 1., 2., 3., 4.])
        y = np.array([1., 2., 5., 3., 4., 5.])    # different y at the tie
        with assert_raises(ValueError, match="ascending"):
            make_smoothing_spline(x, y, lam=0.5, **kwargs)

################################
# NdBSpline tests
def bspline2(xy, t, c, k):
    """A naive 2D tensort product spline evaluation."""
    x, y = xy
    tx, ty = t
    nx = len(tx) - k - 1
    assert (nx >= k+1)
    ny = len(ty) - k - 1
    assert (ny >= k+1)
    res = sum(c[ix, iy] * B(x, k, ix, tx) * B(y, k, iy, ty)
              for ix in range(nx) for iy in range(ny))
    return np.asarray(res)


def B(x, k, i, t):
    if k == 0:
        return 1.0 if t[i] <= x < t[i+1] else 0.0
    if t[i+k] == t[i]:
        c1 = 0.0
    else:
        c1 = (x - t[i])/(t[i+k] - t[i]) * B(x, k-1, i, t)
    if t[i+k+1] == t[i+1]:
        c2 = 0.0
    else:
        c2 = (t[i+k+1] - x)/(t[i+k+1] - t[i+1]) * B(x, k-1, i+1, t)
    return c1 + c2


def bspline(x, t, c, k):
    n = len(t) - k - 1
    assert (n >= k+1) and (len(c) >= n)
    return sum(c[i] * B(x, k, i, t) for i in range(n))


class TestPSplinePenalty:

    @pytest.mark.parametrize('order', [1, 2, 3, 4])
    def test_quadratic_form(self, order):
        # the defining property is, c @ P @ c is the sum of squared differences
        rng = np.random.RandomState(1234)
        n = 20
        c = rng.uniform(size=n)
        P = _pspline_penalty(n, order=order)
        xp_assert_close(c @ (P @ c), np.sum(np.diff(c, n=order)**2))

    @pytest.mark.parametrize('order', [1, 2, 3])
    def test_dense_oracle(self, order):
        n = 11
        D = np.diff(np.eye(n), n=order, axis=0)
        P = _pspline_penalty(n, order=order)
        xp_assert_close(P.toarray(), D.T @ D)

    @pytest.mark.parametrize('order', [1, 2, 3])
    def test_null_space(self, order):
        # differencing annihilates polynomials of degree < order, so their
        # coefficient vectors have zero penalty
        n = 15
        j = np.arange(n, dtype=np.float64)
        P = _pspline_penalty(n, order=order)
        for deg in range(order):
            c = j**deg
            xp_assert_close(P @ c, np.zeros(n), atol=1e-10)

    def test_large_scale(self):
        # the identity holds for larger systems and badly scaled coefficients
        rng = np.random.RandomState(42)
        n = 10_000
        c = 1e8 * rng.standard_normal(n)
        P = _pspline_penalty(n)
        xp_assert_close(c @ (P @ c), np.sum(np.diff(c, n=2)**2), rtol=1e-12)

    def test_too_few_coefficients(self):
        with assert_raises(ValueError):
            _pspline_penalty(2, order=2)

    @pytest.mark.parametrize('order', [1, 2, 3])
    def test_rank(self, order):
        # P is PSD and its null space is exactly the polynomial coefficient
        # vectors, i.e. of dimension `order`
        n = 12
        evals = np.linalg.eigvalsh(_pspline_penalty(n, order=order).toarray())
        assert (evals > -1e-12).all()
        assert np.sum(np.abs(evals) < 1e-10) == order

    def test_removes_singularities(self):
        # "it is impossible to have too many B-splines, because the penalty
        # removes any singularities" (Eilers & Marx, "Why P-splines?",
        # https://psplines.bitbucket.io/Support/WhyPsplines.pdf), with more basis
        # functions than data points B^T B is singular, but
        # B^T B + lam * P is positive definite
        rng = np.random.RandomState(99)
        x = np.sort(rng.uniform(0, 1, 8))
        t = np.r_[[0.]*4, np.linspace(0, 1, 30)[1:-1], [1.]*4]
        B = BSpline.design_matrix(x, t, k=3).toarray()
        n = t.shape[0] - 4

        BtB = B.T @ B
        with assert_raises(np.linalg.LinAlgError):
            np.linalg.cholesky(BtB)

        P = _pspline_penalty(n).toarray()
        np.linalg.cholesky(BtB + 1e-3 * P)  # does not raise

class NdBSpline0:
    def __init__(self, t, c, k=3):
        """Tensor product spline object.

        c[i1, i2, ..., id] * B(x1, i1) * B(x2, i2) * ... * B(xd, id)

        Parameters
        ----------
        c : ndarray, shape (n1, n2, ..., nd, ...)
            b-spline coefficients
        t : tuple of 1D ndarrays
            knot vectors in directions 1, 2, ... d
            ``len(t[i]) == n[i] + k + 1``
        k : int or length-d tuple of integers
            spline degrees.
        """
        ndim = len(t)
        assert ndim <= len(c.shape)

        try:
            len(k)
        except TypeError:
            # make k a tuple
            k = (k,)*ndim

        self.k = tuple(operator.index(ki) for ki in k)
        self.t = tuple(np.asarray(ti, dtype=float) for ti in t)
        self.c = c

    def __call__(self, x):
        ndim = len(self.t)
        # a single evaluation point: `x` is a 1D array_like, shape (ndim,)
        assert len(x) == ndim

        # get the indices in an ndim-dimensional vector
        i = ['none', ]*ndim
        for d in range(ndim):
            td, xd = self.t[d], x[d]
            k = self.k[d]

            # find the index for x[d]
            if xd == td[k]:
                i[d] = k
            else:
                i[d] = np.searchsorted(td, xd) - 1
            assert td[i[d]] <= xd <= td[i[d]+1]
            assert i[d] >= k and i[d] < len(td) - k
        i = tuple(i)

        # iterate over the dimensions, form linear combinations of
        # products B(x_1) * B(x_2) * ... B(x_N) of (k+1)**N b-splines
        # which are non-zero at `i = (i_1, i_2, ..., i_N)`.
        result = 0
        iters = [range(i[d] - self.k[d], i[d] + 1) for d in range(ndim)]
        for idx in itertools.product(*iters):
            term = self.c[idx] * np.prod([B(x[d], self.k[d], idx[d], self.t[d])
                                          for d in range(ndim)])
            result += term
        return np.asarray(result)


@make_xp_test_case(NdBSpline)
class TestNdBSpline:

    def test_1D(self, xp):
        # test ndim=1 agrees with BSpline
        rng = np.random.default_rng(12345)
        n, k = 11, 3
        n_tr = 7
        t = np.sort(rng.uniform(size=n + k + 1))
        c = rng.uniform(size=(n, n_tr))

        t = xp.asarray(t)
        c = xp.asarray(c)

        b = BSpline(t, c, k)
        nb = NdBSpline((t,), c, k)

        xi = rng.uniform(size=21)
        xi = xp.asarray(xi)

        # NdBSpline expects xi.shape=(npts, ndim)
        xp_assert_close(nb(xi[:, None]),
                        b(xi), atol=1e-14)
        assert nb(xi[:, None]).shape == (xi.shape[0], c.shape[1])

    def make_2d_case(self, xp=np):
        # make a 2D separable spline
        x = xp.arange(6)
        y = x**3
        spl = make_interp_spline(x, y, k=3)

        y_1 = x**3 + 2*x
        spl_1 = make_interp_spline(x, y_1, k=3)

        t2 = (spl.t, spl_1.t)
        c2 = spl.c[:, None] * spl_1.c[None, :]

        return t2, c2, 3

    def make_2d_mixed(self, xp=np):
        # make a 2D separable spline w/ kx=3, ky=2
        x = xp.arange(6)
        y = x**3
        spl = make_interp_spline(x, y, k=3)

        x = xp.arange(5, dtype=xp.float64) + 1.5
        y_1 = x**2 + 2*x
        spl_1 = make_interp_spline(x, y_1, k=2)

        t2 = (spl.t, spl_1.t)
        c2 = spl.c[:, None] * spl_1.c[None, :]

        return t2, c2, spl.k, spl_1.k

    def test_2D_separable(self, xp):
        xi = [(1.5, 2.5), (2.5, 1), (0.5, 1.5)]
        t2_np, c2_np, k = self.make_2d_case(xp=np)
        target = [x**3 * (y**3 + 2*y) for (x, y) in xi]

        # sanity check: bspline2 gives the product as constructed
        b2 = [bspline2(
                xy,
                [np.asarray(_) for _ in t2_np],
                np.asarray(c2_np),
                k
              ) for xy in xi
        ]
        b2 = np.asarray(b2, dtype=np.float64)
        xp_assert_close(xp.asarray(b2),
                        xp.asarray(target, dtype=xp.float64),
                        check_shape=False,
                        atol=1e-14)

        # check evaluation on a 2D array: the 1D array of 2D points
        bspl2 = NdBSpline(tuple(xp.asarray(tt) for tt in t2_np), xp.asarray(c2_np), k=3)
        assert bspl2(xi).shape == (len(xi), )
        xp_assert_close(bspl2(xi),
                        xp.asarray(target, dtype=xp.float64), atol=1e-14)

        # test that a nan in -> nan out
        xi = np.asarray(xi)
        xi[0, 1] = np.nan
        xi = xp.asarray(xi)
        xp_assert_equal(xp.isnan(bspl2(xi)), xp.asarray([True, False, False]))

        # now check on a multidim xi
        rng = np.random.default_rng(12345)
        xi = rng.uniform(size=(4, 3, 2)) * 5
        xi = xp.asarray(xi)
        result = bspl2(xi)
        assert result.shape == (4, 3)

        # also check the values
        rrr = xp.reshape(xi, (-1, 2)).T
        x, y = rrr[0, ...], rrr[1, ...]
        xp_assert_close(xp_ravel(result, xp=xp),
                        x**3 * (y**3 + 2*y), atol=1e-14)

    def test_2D_separable_2(self, xp):
        # test `c` with trailing dimensions, i.e. c.ndim > ndim
        ndim = 2
        xi = [(1.5, 2.5), (2.5, 1), (0.5, 1.5)]
        target = [x**3 * (y**3 + 2*y) for (x, y) in xi]

        t2, c2, k = self.make_2d_case(xp=xp)
        c2_4 = xp.stack((c2, c2, c2, c2), axis=2)   # c22.shape = (6, 6, 4)

        xy = (1.5, 2.5)
        bspl2_4 = NdBSpline(t2, c2_4, k=3)
        result = bspl2_4(xy)
        val_single = NdBSpline(t2, c2, k)(xy)
        assert result.shape == (4,)
        xp_assert_close(result,
                        xp.stack([val_single, ]*4), atol=1e-14)

        # now try the array xi : the output.shape is (3, 4) where 3
        # is the number of points in xi and 4 is the trailing dimension of c
        expected_shape = np.shape(xi)[:-1] + bspl2_4.c.shape[ndim:]
        xp_assert_close(
            bspl2_4(xi),
            xp.broadcast_to(
                xp.asarray(target, dtype=xp.float64)[:, None],
                expected_shape
            ),
            atol=5e-14,
        )

        # two trailing dimensions
        c2_22 = xp.reshape(c2_4, (6, 6, 2, 2))
        bspl2_22 = NdBSpline(t2, c2_22, k=3)

        result = bspl2_22(xy)
        assert result.shape == (2, 2)
        target2_22 = xp.ones((2, 2), dtype=xp.float64)*val_single
        xp_assert_close(result, target2_22, atol=1e-14)

        # now try the array xi : the output shape is (3, 2, 2)
        # for 3 points in xi and c trailing dimensions being (2, 2)
        expected_shape = np.shape(xi)[:-1] + bspl2_22.c.shape[ndim:]
        xp_assert_close(
            bspl2_22(xi),
            xp.broadcast_to(
                xp.asarray(target, dtype=xp.float64)[:, None, None],
                expected_shape
            ),
            atol=5e-14,
        )

    def test_2D_separable_2_complex(self, xp):
        # test `c` with c.dtype == complex, with and w/o trailing dims
        xi = [(1.5, 2.5), (2.5, 1), (0.5, 1.5)]
        target = [x**3 * (y**3 + 2*y) for (x, y) in xi]

        target = [t + 2j*t for t in target]

        t2, c2, k = self.make_2d_case(xp=xp)
        c2 = c2 * (1 + 2j)
        c2_4 = xp.stack((c2, c2, c2, c2), axis=2)   # c2_4.shape = (6, 6, 4)

        xy = (1.5, 2.5)
        bspl2_4 = NdBSpline(t2, c2_4, k=3)
        result = bspl2_4(xy)
        val_single = NdBSpline(t2, c2, k)(xy)
        assert result.shape == (4,)
        xp_assert_close(result,
                        xp.stack([val_single]*4), atol=1e-14)

    def test_2D_random(self):
        rng = np.random.default_rng(12345)
        k = 3
        tx = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=7)) * 3, 3, 3, 3, 3]
        ty = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=8)) * 4, 4, 4, 4, 4]
        c = rng.uniform(size=(tx.size-k-1, ty.size-k-1))

        spl = NdBSpline((tx, ty), c, k=k)

        xi = (1., 1.)
        xp_assert_close(spl(xi),
                        bspline2(xi, (tx, ty), c, k), atol=1e-14)

        xi = np.c_[[1, 1.5, 2],
                   [1.1, 1.6, 2.1]]
        xp_assert_close(spl(xi),
                        [bspline2(xy, (tx, ty), c, k) for xy in xi],
                        atol=1e-14)

    def test_2D_mixed(self):
        t2, c2, kx, ky = self.make_2d_mixed()
        xi = [(1.4, 4.5), (2.5, 2.4), (4.5, 3.5)]
        target = [x**3 * (y**2 + 2*y) for (x, y) in xi]
        bspl2 = NdBSpline(t2, c2, k=(kx, ky))
        assert bspl2(xi).shape == (len(xi), )
        xp_assert_close(bspl2(xi),
                        target, atol=1e-14)

    @skip_xp_backends(
        "cupy", reason="cupyx.scipy.interpolate.NdBSpline has no `derivative`"
    )
    def test_2D_derivative(self, xp):
        t2, c2, kx, ky = self.make_2d_mixed(xp=xp)
        xi = [(1.4, 4.5), (2.5, 2.4), (4.5, 3.5)]
        bspl2 = NdBSpline(t2, c2, k=(kx, ky))

        # Derivative orders and expected functions
        test_cases = {
            (1, 0): lambda x, y: 3 * x**2 * (y**2 + 2*y),
            (1, 1): lambda x, y: 3 * x**2 * (2*y + 2),
            (0, 0): lambda x, y: x**3 * (y**2 + 2*y),
            (2*kx, 1): lambda x, y: 0,
            (2*kx, 0): lambda x, y: 0,
            (1, 3*ky): lambda x, y: 0,
            (0, 3*ky): lambda x, y: 0,
            (3*kx, 2*ky): lambda x, y: 0,
        }

        for nu, expected_fn in test_cases.items():
            expected_vals = xp.asarray(
                [expected_fn(x, y) for x, y in xi], dtype=xp.float64
            )

            # Evaluate via nu argument
            direct = bspl2(xi, nu=nu)
            xp_assert_close(direct, expected_vals, atol=1e-14)

            # Evaluate via .derivative() call
            via_method = bspl2.derivative(nu)(xi)
            xp_assert_close(via_method, expected_vals, atol=1e-14)

        # Error cases
        for bad_nu in [(-1, 0), # all(nu >= 0)
                       (-1, 0, 1)]: # len(nu) == ndim
            with assert_raises(ValueError):
                bspl2(xi, nu=bad_nu)
            with assert_raises(ValueError):
                bspl2.derivative(bad_nu)

    def test_2D_mixed_random(self):
        rng = np.random.default_rng(12345)
        kx, ky = 2, 3
        tx = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=7)) * 3, 3, 3, 3, 3]
        ty = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=8)) * 4, 4, 4, 4, 4]
        c = rng.uniform(size=(tx.size - kx - 1, ty.size - ky - 1))

        xi = np.c_[[1, 1.5, 2],
                   [1.1, 1.6, 2.1]]

        bspl2 = NdBSpline((tx, ty), c, k=(kx, ky))
        bspl2_0 = NdBSpline0((tx, ty), c, k=(kx, ky))

        xp_assert_close(bspl2(xi),
                        [bspl2_0(xp) for xp in xi], atol=1e-14)

    def test_tx_neq_ty(self):
        # 2D separable spline w/ len(tx) != len(ty)
        x = np.arange(6)
        y = np.arange(7) + 1.5

        spl_x = make_interp_spline(x, x**3, k=3)
        spl_y = make_interp_spline(y, y**2 + 2*y, k=3)
        cc = spl_x.c[:, None] * spl_y.c[None, :]
        bspl = NdBSpline((spl_x.t, spl_y.t), cc, (spl_x.k, spl_y.k))

        values = (x**3)[:, None] * (y**2 + 2*y)[None, :]
        rgi = RegularGridInterpolator((x, y), values)

        xi = [(a, b) for a, b in itertools.product(x, y)]
        bxi = bspl(xi)

        assert not np.isnan(bxi).any()
        xp_assert_close(bxi, rgi(xi), atol=1e-14)
        xp_assert_close(bxi.reshape(values.shape), values, atol=1e-14)

    def make_3d_case(self, xp=np):
        # make a 3D separable spline
        x = xp.arange(6)
        y = x**3
        spl = make_interp_spline(x, y, k=3)

        y_1 = x**3 + 2*x
        spl_1 = make_interp_spline(x, y_1, k=3)

        y_2 = x**3 + 3*x + 1
        spl_2 = make_interp_spline(x, y_2, k=3)

        t2 = (spl.t, spl_1.t, spl_2.t)
        c2 = (spl.c[:, None, None] *
              spl_1.c[None, :, None] *
              spl_2.c[None, None, :])

        return t2, c2, 3

    def test_3D_separable(self):
        rng = np.random.default_rng(12345)
        x, y, z = rng.uniform(size=(3, 11)) * 5
        target = x**3 * (y**3 + 2*y) * (z**3 + 3*z + 1)

        t3, c3, k = self.make_3d_case()
        bspl3 = NdBSpline(t3, c3, k=3)

        xi = [_ for _ in zip(x, y, z)]
        result = bspl3(xi)
        assert result.shape == (11,)
        xp_assert_close(result, target, atol=1e-14)

    @skip_xp_backends(
        "cupy", reason="cupyx.scipy.interpolate.NdBSpline has no `derivative`"
    )
    def test_3D_derivative(self, xp):
        t3, c3, k = self.make_3d_case(xp=xp)
        bspl3 = NdBSpline(t3, c3, k=3)
        rng = np.random.default_rng(12345)
        x, y, z = rng.uniform(size=(3, 11)) * 5

        xi_np = [_ for _ in zip(x, y, z)]
        xi = xp.asarray(xi_np)

        # Derivative orders and their expected expressions
        test_cases = {
            (1, 0, 0): lambda x, y, z: 3 * x**2 * (y**3 + 2*y) * (z**3 + 3*z + 1),
            (2, 0, 0): lambda x, y, z: 6 * x * (y**3 + 2*y) * (z**3 + 3*z + 1),
            (2, 1, 0): lambda x, y, z: 6 * x * (3*y**2 + 2) * (z**3 + 3*z + 1),
            (2, 1, 3): lambda x, y, z: 6 * x * (3*y**2 + 2) * 6,
            (2, 1, 4): lambda x, y, z: 0.0,
        }

        for nu, expected_fn in test_cases.items():
            expected_vals = [expected_fn(xi_, yi_, zi_) for xi_, yi_, zi_ in xi_np]
            expected_vals = xp.asarray(expected_vals, dtype=xp.float64)
            xp_assert_close(bspl3(xi, nu=nu), expected_vals, atol=1e-14)
            xp_assert_close(bspl3.derivative(nu)(xi), expected_vals, atol=1e-14)

    def test_3D_random(self):
        rng = np.random.default_rng(12345)
        k = 3
        tx = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=7)) * 3, 3, 3, 3, 3]
        ty = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=8)) * 4, 4, 4, 4, 4]
        tz = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=8)) * 4, 4, 4, 4, 4]
        c = rng.uniform(size=(tx.size-k-1, ty.size-k-1, tz.size-k-1))

        spl = NdBSpline((tx, ty, tz), c, k=k)
        spl_0 = NdBSpline0((tx, ty, tz), c, k=k)

        xi = (1., 1., 1)
        xp_assert_close(spl(xi), spl_0(xi), atol=1e-14)

        xi = np.c_[[1, 1.5, 2],
                   [1.1, 1.6, 2.1],
                   [0.9, 1.4, 1.9]]
        xp_assert_close(spl(xi), [spl_0(xp) for xp in xi], atol=1e-14)

    def test_3D_random_complex(self):
        rng = np.random.default_rng(12345)
        k = 3
        tx = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=7)) * 3, 3, 3, 3, 3]
        ty = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=8)) * 4, 4, 4, 4, 4]
        tz = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=8)) * 4, 4, 4, 4, 4]
        c = (rng.uniform(size=(tx.size-k-1, ty.size-k-1, tz.size-k-1)) +
             rng.uniform(size=(tx.size-k-1, ty.size-k-1, tz.size-k-1))*1j)

        spl = NdBSpline((tx, ty, tz), c, k=k)
        spl_re = NdBSpline((tx, ty, tz), c.real, k=k)
        spl_im = NdBSpline((tx, ty, tz), c.imag, k=k)

        xi = np.c_[[1, 1.5, 2],
                   [1.1, 1.6, 2.1],
                   [0.9, 1.4, 1.9]]
        xp_assert_close(spl(xi),
                        spl_re(xi) + 1j*spl_im(xi), atol=1e-14)

    @pytest.mark.parametrize('cls_extrap', [None, True])
    @pytest.mark.parametrize('call_extrap', [None, True])
    def test_extrapolate_3D_separable(self, cls_extrap, call_extrap):
        # test that extrapolate=True does extrapolate
        t3, c3, k = self.make_3d_case()
        bspl3 = NdBSpline(t3, c3, k=3, extrapolate=cls_extrap)

        # evaluate out of bounds
        x, y, z = [-2, -1, 7], [-3, -0.5, 6.5], [-1, -1.5, 7.5]
        x, y, z = map(np.asarray, (x, y, z))
        xi = [_ for _ in zip(x, y, z)]
        target = x**3 * (y**3 + 2*y) * (z**3 + 3*z + 1)

        result = bspl3(xi, extrapolate=call_extrap)
        xp_assert_close(result, target, atol=1e-14)

    @pytest.mark.parametrize('extrap', [(False, True), (True, None)])
    def test_extrapolate_3D_separable_2(self, extrap):
        # test that call(..., extrapolate=None) defers to self.extrapolate,
        # otherwise supersedes self.extrapolate
        t3, c3, k = self.make_3d_case()
        cls_extrap, call_extrap = extrap
        bspl3 = NdBSpline(t3, c3, k=3, extrapolate=cls_extrap)

        # evaluate out of bounds
        x, y, z = [-2, -1, 7], [-3, -0.5, 6.5], [-1, -1.5, 7.5]
        x, y, z = map(np.asarray, (x, y, z))
        xi = [_ for _ in zip(x, y, z)]
        target = x**3 * (y**3 + 2*y) * (z**3 + 3*z + 1)

        result = bspl3(xi, extrapolate=call_extrap)
        xp_assert_close(result, target, atol=1e-14)

    def test_extrapolate_false_3D_separable(self):
        # test that extrapolate=False produces nans for out-of-bounds values
        t3, c3, k = self.make_3d_case()
        bspl3 = NdBSpline(t3, c3, k=3)

        # evaluate out of bounds and inside
        x, y, z = [-2, 1, 7], [-3, 0.5, 6.5], [-1, 1.5, 7.5]
        x, y, z = map(np.asarray, (x, y, z))
        xi = [_ for _ in zip(x, y, z)]
        target = x**3 * (y**3 + 2*y) * (z**3 + 3*z + 1)

        result = bspl3(xi, extrapolate=False)
        assert np.isnan(result[0])
        assert np.isnan(result[-1])
        xp_assert_close(result[1:-1], target[1:-1], atol=1e-14)

    def test_x_nan_3D(self):
        # test that spline(nan) is nan
        t3, c3, k = self.make_3d_case()
        bspl3 = NdBSpline(t3, c3, k=3)

        # evaluate out of bounds and inside
        x = np.asarray([-2, 3, np.nan, 1, 2, 7, np.nan])
        y = np.asarray([-3, 3.5, 1, np.nan, 3, 6.5, 6.5])
        z = np.asarray([-1, 3.5, 2, 3, np.nan, 7.5, 7.5])
        xi = [_ for _ in zip(x, y, z)]
        target = x**3 * (y**3 + 2*y) * (z**3 + 3*z + 1)
        mask = np.isnan(x) | np.isnan(y) | np.isnan(z)
        target[mask] = np.nan

        result = bspl3(xi)
        assert np.isnan(result[mask]).all()
        xp_assert_close(result, target, atol=1e-14)

    def test_non_c_contiguous(self):
        # check that non C-contiguous inputs are OK
        rng = np.random.default_rng(12345)
        kx, ky = 3, 3
        tx = np.sort(rng.uniform(low=0, high=4, size=16))
        tx = np.r_[(tx[0],)*kx, tx, (tx[-1],)*kx]
        ty = np.sort(rng.uniform(low=0, high=4, size=16))
        ty = np.r_[(ty[0],)*ky, ty, (ty[-1],)*ky]

        assert not tx[::2].flags.c_contiguous
        assert not ty[::2].flags.c_contiguous

        c = rng.uniform(size=(tx.size//2 - kx - 1, ty.size//2 - ky - 1))
        c = c.T
        assert not c.flags.c_contiguous

        xi = np.c_[[1, 1.5, 2],
                   [1.1, 1.6, 2.1]]

        bspl2 = NdBSpline((tx[::2], ty[::2]), c, k=(kx, ky))
        bspl2_0 = NdBSpline0((tx[::2], ty[::2]), c, k=(kx, ky))

        xp_assert_close(bspl2(xi),
                        [bspl2_0(xp) for xp in xi], atol=1e-14)

    def test_pickle(self, xp):
        t2, c2, k = self.make_2d_case(xp=xp)
        xi = xp.asarray([(1.5, 2.5), (2.5, 1.0), (0.5, 1.5)], dtype=xp.float64)

        spl = NdBSpline(t2, c2, k=k)
        spl.extra = ["custom"]
        spl2 = pickle.loads(pickle.dumps(spl))
        assert spl2.extra == ["custom"]
        assert xp_device(spl2.c) == xp_device(spl.c)
        xp_assert_equal(spl2(xi), spl(xi))
        xp_assert_equal(spl2.c, spl.c)

    def test_attributes(self, xp):
        t2, c2, k = self.make_2d_case(xp=xp)
        spl = NdBSpline(t2, c2, k=k, extrapolate=False)

        assert spl.k == (k, k)
        xp_assert_equal(spl.c, c2)
        for t, t_ref in zip(spl.t, t2):
            xp_assert_equal(t, t_ref)

        # `extrapolate` is forwarded to the delegate, both ways
        xi = xp.asarray([[10., 10.]], dtype=xp.float64)
        assert spl.extrapolate is False
        xp_assert_equal(spl(xi), xp.asarray([xp.nan], dtype=xp.float64))
        spl.extrapolate = True
        assert bool(xp.all(xp.isfinite(spl(xi))))

    def test_design_matrix_xp(self, xp):
        t3, _, k = self.make_3d_case(xp=xp)
        xi = np.asarray([[1, 2, 3], [4, 5, 6]], dtype=np.float64)

        dm = NdBSpline.design_matrix(xp.asarray(xi), t3, k)
        dm_np = NdBSpline.design_matrix(xi, tuple(xp_copy_to_numpy(t) for t in t3), k)
        np.testing.assert_array_equal(xp_copy_to_numpy(dm.toarray()), dm_np.toarray())

    def test_readonly(self):
        t3, c3, k = self.make_3d_case()
        bspl3 = NdBSpline(t3, c3, k=3)

        for i in range(3):
            t3[i].flags.writeable = False
        c3.flags.writeable = False

        bspl3_ = NdBSpline(t3, c3, k=3)

        assert bspl3((1, 2, 3)) == bspl3_((1, 2, 3))

    def test_design_matrix(self):
        t3, c3, k = self.make_3d_case()

        xi = np.asarray([[1, 2, 3], [4, 5, 6]])
        dm = NdBSpline(t3, c3, k).design_matrix(xi, t3, k)
        dm1 = NdBSpline.design_matrix(xi, t3, [k, k, k])
        assert dm.shape[0] == xi.shape[0]
        xp_assert_close(dm.todense(), dm1.todense(), atol=1e-16)

        with assert_raises(ValueError):
            NdBSpline.design_matrix([1, 2, 3], t3, [k]*3)

        with assert_raises(ValueError, match="Data and knots*"):
            NdBSpline.design_matrix([[1, 2]], t3, [k]*3)

    def test_design_matrix_shape(self):
        # Regression test for https://github.com/scipy/scipy/issues/27040
        t2, _c2, k = self.make_2d_case()
        dm1 = NdBSpline.design_matrix([[3, 3]], t2, k)
        assert dm1.indices[-1] == 35
        assert dm1.shape == (1, 36)
        dm2 = NdBSpline.design_matrix([[3, 2]], t2, k)
        assert dm2.indices[-1] == 34
        assert dm2.shape == (1, 36)

    def test_design_matrix_shape2(self):
        # 2D, cubic in x, quadratic in y, clamped knots on [0, 1] x [0, 1]
        t = (np.array([0, 0, 0, 0, 0.5, 1, 1, 1, 1.0]), np.array([0, 0, 0, 1, 1, 1.0]))
        k = (3, 2)

        # the shape of the design matrix
        sh = tuple(len(ti) - ki - 1 for ti, ki in zip(t, k))  # (9-3-1, 6-2-1) = (5, 3)
        N = math.prod(sh)                                     # 15 basis functions

        # Both points lie in x-interval [0, 0.5), so the x-basis function with index 4
        # (columns 12, 13, 14) is never reached
        xvals = np.array([[0.25, 0.5], [0.0, 0.0]])

        dm = NdBSpline.design_matrix(xvals, t, k)
        assert dm.shape == (xvals.shape[0], N)

        dm_dense = np.column_stack(
            [NdBSpline(t, np.eye(N)[i].reshape(sh), k)(xvals) for i in range(N)]
        )

        xp_assert_close(dm.toarray(), dm_dense, atol=1e-15)

    @pytest.mark.xfail(IS_WASM, reason="cannot start new thread in Pyodide/WASM")
    def test_concurrency(self):
        rng = np.random.default_rng(12345)
        k = 3
        tx = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=7)) * 3, 3, 3, 3, 3]
        ty = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=8)) * 4, 4, 4, 4, 4]
        tz = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=8)) * 4, 4, 4, 4, 4]
        c = rng.uniform(size=(tx.size-k-1, ty.size-k-1, tz.size-k-1))

        spl = NdBSpline((tx, ty, tz), c, k=k)

        def worker_fn(_, spl):
            xi = np.c_[[1, 1.5, 2],
                       [1.1, 1.6, 2.1],
                       [0.9, 1.4, 1.9]]
            spl(xi)

        _run_concurrent_barrier(10, worker_fn, spl)

    def test_nu_negative_error_message_is_non_negative(self):
        # ``nu == 0`` is a valid derivative order (it evaluates the function
        # value), so the error raised for ``nu < 0`` must say "non-negative",
        # not "positive" -- matching the ``__call__`` docstring for ``nu``.
        x = np.linspace(0, 1, 7)
        b = make_interp_spline(x, np.sin(x), k=3)
        nb = NdBSpline((b.t,), b.c, b.k)
        pt = np.array([[0.5]])
        # ``nu == 0`` is accepted and must return the function value itself.
        xp_assert_close(nb(pt, nu=(0,)), nb(pt))
        nb.derivative((0,))
        with assert_raises(ValueError, match="non-negative"):
            nb(pt, nu=(-1,))
        with assert_raises(ValueError, match="non-negative"):
            nb.derivative((-1,))


class TestMakeLSQNdBSpline:
    def test_1d_matches_make_lsq_spline(self):
        k = 3
        x = np.linspace(0.0, 1.0, 40)
        y = np.sin(2.0 * np.pi * x) + 0.25 * np.cos(4.0 * np.pi * x)
        t = np.r_[
            (x[0],) * (k + 1),
            [0.25, 0.5, 0.75],
            (x[-1],) * (k + 1),
        ]

        spl = _make_lsq_ndbspl(x[:, None], y, (t,), k=k)
        ref = make_lsq_spline(x, y, t, k=k)

        xp_assert_close(spl(x[:, None]), ref(x), atol=1e-11)
        xp_assert_close(spl.c, ref.c, atol=1e-11)

    def test_2d_scattered_linear_fit(self):
        x0 = np.linspace(-1.0, 1.0, 5)
        x1 = np.linspace(-2.0, 2.0, 6)
        x0_grid, x1_grid = np.meshgrid(x0, x1, indexing="ij")
        x = np.column_stack((x0_grid.ravel(), x1_grid.ravel()))
        y = 1.0 + 2.0 * x[:, 0] - 0.5 * x[:, 1] + 0.25 * x[:, 0] * x[:, 1]
        t = (
            np.r_[-1.0, -1.0, 1.0, 1.0],
            np.r_[-2.0, -2.0, 2.0, 2.0],
        )

        spl = _make_lsq_ndbspl(x, y, t, k=1)
        x_eval = np.array([[-0.5, -1.0], [0.25, 0.5], [0.75, 1.5]])
        expected = (
            1.0
            + 2.0 * x_eval[:, 0]
            - 0.5 * x_eval[:, 1]
            + 0.25 * x_eval[:, 0] * x_eval[:, 1]
        )

        xp_assert_close(spl(x_eval), expected, atol=1e-13)

    def test_lsmr_solver_matches_default_solver(self):
        x0 = np.linspace(-1.0, 1.0, 11)
        x1 = np.linspace(-0.75, 0.75, 10)
        x0_grid, x1_grid = np.meshgrid(x0, x1, indexing="ij")
        x = np.column_stack((x0_grid.ravel(), x1_grid.ravel()))
        y = (
            np.sin(2.0 * x[:, 0])
            + 0.5 * np.cos(3.0 * x[:, 1])
            + x[:, 0] * x[:, 1]
        )
        w = 1.0 + 0.5 * (x[:, 0] > 0.0)
        t = (
            np.r_[[-1.0] * 3, [-0.5, 0.0, 0.5], [1.0] * 3],
            np.r_[[-0.75] * 3, [-0.25, 0.25], [0.75] * 3],
        )

        spl = _make_lsq_ndbspl(x, y, t, k=(2, 2), w=w)
        spl_lsmr = _make_lsq_ndbspl(
            x, y, t, k=(2, 2), w=w, solver=ssl.lsmr
        )
        x_eval = np.array(
            [[-0.8, -0.5], [-0.1, 0.2], [0.2, -0.3], [0.7, 0.6]]
        )

        xp_assert_close(spl_lsmr.c, spl.c, atol=5e-7)
        xp_assert_close(spl_lsmr(x_eval), spl(x_eval), atol=5e-7)

    def test_weights_match_dense_weighted_lstsq(self):
        k = 1
        x = np.linspace(0.0, 1.0, 8)
        y = np.array([1.0, 1.1, 1.4, 1.9, 2.6, 3.4, 4.1, 5.0])
        w = np.linspace(1.0, 2.0, x.size)
        t = (np.r_[0.0, 0.0, 0.5, 1.0, 1.0],)

        spl = _make_lsq_ndbspl(x[:, None], y, t, k=k, w=w)
        matr = NdBSpline.design_matrix(x[:, None], t, k).toarray()
        coeffs, *_ = np.linalg.lstsq(matr * w[:, None], y * w, rcond=None)

        xp_assert_close(spl.c, coeffs, atol=1e-12)

    def test_vector_valued_output(self):
        x = np.linspace(0.0, 1.0, 20)
        y = np.column_stack((2.0 * x + 1.0, -3.0 * x + 4.0))
        t = (np.r_[0.0, 0.0, 1.0, 1.0],)

        spl = _make_lsq_ndbspl(x[:, None], y, t, k=1)
        x_eval = np.array([[0.25], [0.75]])
        expected = np.column_stack(
            (2.0 * x_eval[:, 0] + 1.0, -3.0 * x_eval[:, 0] + 4.0)
        )

        assert spl.c.shape == (2, 2)
        xp_assert_close(spl(x_eval), expected, atol=1e-13)

    def test_trailing_dimensions_with_custom_solver(self):
        x = np.linspace(0.0, 1.0, 6)
        y = np.empty((x.size, 2, 3, 4))
        for i in range(y.shape[1]):
            for j in range(y.shape[2]):
                for m in range(y.shape[3]):
                    y[:, i, j, m] = i + 2 * j - m + (1 + i + j + m) * x
        t = (np.r_[0.0, 0.0, 1.0, 1.0],)
        calls = []

        def dense_solver(a, b):
            calls.append((a.shape, b.shape))
            coef, *_ = np.linalg.lstsq(a.toarray(), b, rcond=None)
            return coef, 1

        spl = _make_lsq_ndbspl(x[:, None], y, t, k=1, solver=dense_solver)
        matr = NdBSpline.design_matrix(x[:, None], t, 1).toarray()
        ref, *_ = np.linalg.lstsq(
            matr, y.reshape((x.size, 24)), rcond=None
        )
        ref = ref.reshape((2, 2, 3, 4))

        # The custom solver is called once for each trailing output
        # component, always with the same matrix and a one-dimensional RHS.
        assert calls == [((x.size, 2), (x.size,))] * 24
        xp_assert_close(spl.c, ref, atol=1e-13)

    def test_complex_valued_output(self):
        x = np.linspace(0.0, 1.0, 12)
        y = (2.0 * x + 1.0) + 1j * (-3.0 * x + 4.0)
        t = (np.r_[0.0, 0.0, 1.0, 1.0],)

        spl = _make_lsq_ndbspl(x[:, None], y, t, k=1)
        matr = NdBSpline.design_matrix(x[:, None], t, 1).toarray()
        coeffs, *_ = np.linalg.lstsq(matr, y, rcond=None)
        x_eval = np.array([[0.25], [0.75]])
        expected = (2.0 * x_eval[:, 0] + 1.0) + 1j * (
            -3.0 * x_eval[:, 0] + 4.0
        )

        xp_assert_close(spl.c, coeffs, atol=1e-13)
        xp_assert_close(spl(x_eval), expected, atol=1e-13)

    def test_too_few_points_raises(self):
        x = np.array([[0.0], [1.0]])
        y = np.array([0.0, 1.0])
        t = (np.r_[0.0, 0.0, 0.5, 1.0, 1.0],)

        with assert_raises(ValueError, match="fewer data points"):
            _make_lsq_ndbspl(x, y, t, k=1)

    def test_unsupported_basis_raises(self):
        x = np.linspace(0.0, 0.4, 6)[:, None]
        y = x[:, 0]
        t = (np.r_[0.0, 0.0, 0.5, 1.0, 1.0],)

        with assert_raises(ValueError, match="support every"):
            _make_lsq_ndbspl(x, y, t, k=1)

    def test_invalid_weights_raise(self):
        x = np.linspace(0.0, 1.0, 5)[:, None]
        y = x[:, 0]
        t = (np.r_[0.0, 0.0, 1.0, 1.0],)

        with assert_raises(ValueError, match="non-negative"):
            _make_lsq_ndbspl(
                x, y, t, k=1, w=[1.0, 1.0, -1.0, 1.0, 1.0]
            )

    def test_zero_weights_are_allowed(self):
        x = np.linspace(0.0, 1.0, 8)
        y = np.array([1.0, 1.1, 1.4, 1.9, 2.6, 3.4, 4.1, 5.0])
        w = np.ones_like(x)
        w[2:4] = 0.0
        t = (np.r_[0.0, 0.0, 0.5, 1.0, 1.0],)

        spl = _make_lsq_ndbspl(x[:, None], y, t, k=1, w=w)
        matr = NdBSpline.design_matrix(x[:, None], t, 1).toarray()
        coeffs, *_ = np.linalg.lstsq(matr * w[:, None], y * w, rcond=None)

        xp_assert_close(spl.c, coeffs, atol=1e-12)

    def test_all_zero_weights_raise(self):
        x = np.linspace(0.0, 1.0, 5)[:, None]
        y = x[:, 0]
        t = (np.r_[0.0, 0.0, 1.0, 1.0],)

        with assert_raises(ValueError, match="one weight must be positive"):
            _make_lsq_ndbspl(x, y, t, k=1, w=np.zeros(x.shape[0]))

    def test_zero_weights_do_not_support_basis(self):
        x = np.linspace(0.0, 1.0, 8)
        y = x
        w = np.ones_like(x)
        w[x <= 0.5] = 0.0
        t = (np.r_[0.0, 0.0, 0.5, 1.0, 1.0],)

        with assert_raises(ValueError, match="support every"):
            _make_lsq_ndbspl(x[:, None], y, t, k=1, w=w)

    def test_invalid_input_validation(self):
        x = np.linspace(0.0, 1.0, 5)[:, None]
        y = x[:, 0]
        t = (np.r_[0.0, 0.0, 1.0, 1.0],)

        with assert_raises(ValueError, match="2D array"):
            _make_lsq_ndbspl(x[:, 0], y, t, k=1)

        x_bad = x.copy()
        x_bad[0, 0] = np.nan
        with assert_raises(ValueError, match="finite values"):
            _make_lsq_ndbspl(x_bad, y, t, k=1)

        with assert_raises(ValueError, match="matching"):
            _make_lsq_ndbspl(x, y[:-1], t, k=1)

        y_bad = y.copy()
        y_bad[0] = np.inf
        with assert_raises(ValueError, match="finite values"):
            _make_lsq_ndbspl(x, y_bad, t, k=1)

        with assert_raises(ValueError, match="empty trailing"):
            _make_lsq_ndbspl(x, np.empty((x.shape[0], 0)), t, k=1)

        with assert_raises(ValueError, match="callable"):
            _make_lsq_ndbspl(x, y, t, k=1, solver=None)


class TestMakeLSQNdBSplineFromGrid:
    def test_matches_scattered_input(self):
        points = (
            np.linspace(0.0, 1.0, 5),
            np.linspace(-1.0, 1.0, 6),
        )
        x0, x1 = np.meshgrid(*points, indexing="ij")
        values = 1.0 + 2.0 * x0 - x1 + 0.5 * x0 * x1
        t = (
            np.r_[0.0, 0.0, 1.0, 1.0],
            np.r_[-1.0, -1.0, 1.0, 1.0],
        )

        spl = _make_lsq_ndbspl_from_grid(points, values, t, k=1)
        x = np.column_stack((x0.ravel(), x1.ravel()))
        ref = _make_lsq_ndbspl(x, values.ravel(), t, k=1)

        xp_assert_close(spl.c, ref.c, atol=1e-12)

    def test_trailing_dimensions(self):
        points = (
            np.linspace(0.0, 1.0, 5),
            np.linspace(-1.0, 1.0, 6),
        )
        x0, x1 = np.meshgrid(*points, indexing="ij")
        values = np.empty(x0.shape + (2,))
        values[..., 0] = 1.0 + x0 - x1
        values[..., 1] = -2.0 + 3.0 * x0 + 0.5 * x1
        t = (
            np.r_[0.0, 0.0, 1.0, 1.0],
            np.r_[-1.0, -1.0, 1.0, 1.0],
        )

        spl = _make_lsq_ndbspl_from_grid(points, values, t, k=1)
        x_eval = np.array([[0.25, -0.5], [0.75, 0.5]])
        expected = np.column_stack(
            (
                1.0 + x_eval[:, 0] - x_eval[:, 1],
                -2.0 + 3.0 * x_eval[:, 0] + 0.5 * x_eval[:, 1],
            )
        )

        assert spl.c.shape == (2, 2, 2)
        xp_assert_close(spl(x_eval), expected, atol=1e-12)

    def test_weights_match_scattered_input(self):
        points = (np.linspace(0.0, 1.0, 5),)
        values = np.array([0.0, 0.2, 0.7, 1.1, 2.0])
        w = np.linspace(1.0, 2.0, values.size)
        t = (np.r_[0.0, 0.0, 0.5, 1.0, 1.0],)

        spl = _make_lsq_ndbspl_from_grid(points, values, t, k=1, w=w)
        ref = _make_lsq_ndbspl(
            points[0][:, None], values, t, k=1, w=w
        )

        xp_assert_close(spl.c, ref.c, atol=1e-12)

    @staticmethod
    def _dense_solver(a, b):
        coef, *_ = np.linalg.lstsq(a.toarray(), b, rcond=None)
        return coef, 1

    @pytest.mark.parametrize("dtype", [np.float64, np.complex128])
    def test_separable_matches_full_problem(self, dtype):
        # Without weights and solver, the coefficients are fitted one axis at
        # a time. Compare with solving the full least-squares problem.
        rng = np.random.default_rng(1234)
        points = (
            np.sort(rng.uniform(0.0, 1.0, 9)),
            np.linspace(-1.0, 1.0, 7),
            np.sort(rng.uniform(0.0, 2.0, 11)),
        )
        k = (3, 2, 1)
        t = tuple(
            np.r_[[x[0]] * (kd + 1),
                  x[0] + (x[-1] - x[0]) * np.r_[0.3, 0.6],
                  [x[-1]] * (kd + 1)]
            for x, kd in zip(points, k)
        )
        values = rng.standard_normal((9, 7, 11, 2)).astype(dtype)
        if dtype == np.complex128:
            values += 1j * rng.standard_normal(values.shape)

        spl = make_lsq_ndbspline(points, values, t, k=k, grid=True)
        ref = make_lsq_ndbspline(
            points, values, t, k=k, grid=True, solver=self._dense_solver
        )

        assert spl.k == k
        xp_assert_close(spl.c, ref.c, rtol=1e-12, atol=1e-12)

    def test_separable_unsorted_axes(self):
        rng = np.random.default_rng(1234)
        points = (np.linspace(0.0, 1.0, 8), np.linspace(-1.0, 1.0, 9))
        values = rng.standard_normal((8, 9))
        t = (
            np.r_[[0.0] * 3, 0.5, [1.0] * 3],
            np.r_[[-1.0] * 4, 0.0, [1.0] * 4],
        )
        ref = _make_lsq_ndbspl_from_grid(points, values, t, k=(2, 3))

        perm = rng.permutation(8)
        spl = _make_lsq_ndbspl_from_grid(
            (points[0][perm], points[1][::-1]),
            values[perm, ::-1],
            t,
            k=(2, 3),
        )

        xp_assert_close(spl.c, ref.c, rtol=1e-13)

    def test_separable_validation(self):
        values = np.linspace(0.0, 1.0, 5)
        t = (np.r_[0.0, 0.0, 0.5, 1.0, 1.0],)

        with assert_raises(ValueError, match="Out of bounds"):
            _make_lsq_ndbspl_from_grid(
                (np.linspace(0.0, 1.5, 5),), values, t, k=1
            )

        # no data point in the support of the last basis function
        with assert_raises(ValueError, match="Schoenberg-Whitney"):
            _make_lsq_ndbspl_from_grid(
                (np.linspace(0.0, 0.4, 5),), values, t, k=1
            )

    def test_validation(self):
        points = (np.linspace(0.0, 1.0, 5),)
        values = np.linspace(0.0, 1.0, 5)
        w = np.ones(values.size)
        t = (np.r_[0.0, 0.0, 1.0, 1.0],)

        with assert_raises(ValueError, match="tuple"):
            _make_lsq_ndbspl_from_grid(points[0], values, t, k=1)

        with assert_raises(ValueError, match="at least one dimension"):
            _make_lsq_ndbspl_from_grid((), values, t, k=1)

        with assert_raises(ValueError, match="1D"):
            _make_lsq_ndbspl_from_grid((points[0][:, None],), values, t, k=1)

        with assert_raises(ValueError, match="must not be empty"):
            _make_lsq_ndbspl_from_grid(([],), values[:0], t, k=1)

        with assert_raises(ValueError, match="finite"):
            _make_lsq_ndbspl_from_grid(([0.0, np.nan],), values[:2], t, k=1)

        with assert_raises(ValueError, match="`values` must have shape"):
            _make_lsq_ndbspl_from_grid(points, values[:-1], t, k=1)

        with assert_raises(ValueError, match="`w` must have shape"):
            _make_lsq_ndbspl_from_grid(points, values, t, k=1, w=w[:-1])


@pytest.mark.parametrize(
    "k, degrees",
    [(1, (1, 1)), (2, (2, 2)), (3, (3, 3)), ((2, 3), (2, 3))],
)
@pytest.mark.parametrize("weighted", [False, True])
@pytest.mark.parametrize(
    "solver, solver_args",
    [
        pytest.param(
            ssl.lsqr,
            {"atol": 1e-12, "btol": 1e-12, "iter_lim": 200},
            id="lsqr",
        ),
        pytest.param(
            ssl.lsmr,
            {"atol": 1e-12, "btol": 1e-12, "maxiter": 200},
            id="lsmr",
        ),
    ],
)
class TestMakeLSQNdBSplinePublicAPI:
    @staticmethod
    def _make_test_data(degrees):
        points = (np.linspace(-1.0, 1.0, 11), np.linspace(-2.0, 2.0, 12))
        x0, x1 = np.meshgrid(*points, indexing="ij")
        values = np.stack(
            (
                1.0 + 2.0 * x0 - 0.5 * x1 + 0.25 * x0 * x1,
                -1.0 + 0.5 * x0 + 0.75 * x1,
            ),
            axis=-1,
        )
        bounds = ((-1.0, 1.0), (-2.0, 2.0))
        t = tuple(
            np.r_[
                [lo] * (degree + 1),
                0.5 * (lo + hi),
                [hi] * (degree + 1),
            ]
            for degree, (lo, hi) in zip(degrees, bounds)
        )
        w_grid = 1.0 + 0.1 * (x0 + 1.0) + 0.05 * (x1 + 2.0)
        x_eval = np.array([[-0.75, -1.5], [0.0, 0.25], [0.8, 1.25]])
        expected = np.column_stack(
            (
                1.0
                + 2.0 * x_eval[:, 0]
                - 0.5 * x_eval[:, 1]
                + 0.25 * x_eval[:, 0] * x_eval[:, 1],
                -1.0 + 0.5 * x_eval[:, 0] + 0.75 * x_eval[:, 1],
            )
        )
        return points, x0, x1, values, t, w_grid, x_eval, expected

    @staticmethod
    def _assert_fit(spl, degrees, x_eval, expected):
        assert isinstance(spl, NdBSpline)
        assert spl.k == degrees
        xp_assert_close(spl(x_eval), expected, atol=1e-10)

    def test_scattered_arguments(
        self, k, degrees, weighted, solver, solver_args
    ):
        data = self._make_test_data(degrees)
        _, x0, x1, values, t, w_grid, x_eval, expected = data
        x = np.column_stack((x0.ravel(), x1.ravel()))
        y = values.reshape((-1, values.shape[-1]))
        w = w_grid.ravel() if weighted else None

        spl = make_lsq_ndbspline(
            x, y, t, k=k, w=w, solver=solver, **solver_args
        )

        self._assert_fit(spl, degrees, x_eval, expected)

    def test_grid_arguments(self, k, degrees, weighted, solver, solver_args):
        data = self._make_test_data(degrees)
        points, _, _, values, t, w_grid, x_eval, expected = data
        w = w_grid if weighted else None

        spl = make_lsq_ndbspline(
            points,
            values,
            t,
            k=k,
            w=w,
            grid=True,
            solver=solver,
            **solver_args,
        )

        self._assert_fit(spl, degrees, x_eval, expected)


def test_make_lsq_ndbspline_random_scattered_data():
    rng = np.random.default_rng(1234)
    x = rng.uniform([-1.0, -2.0], [1.0, 2.0], size=(200, 2))
    y = 1.0 + 2.0 * x[:, 0] - 0.5 * x[:, 1] + 0.25 * x[:, 0] * x[:, 1]
    t = (
        np.r_[[-1.0] * 4, 0.0, [1.0] * 4],
        np.r_[[-2.0] * 4, 0.0, [2.0] * 4],
    )

    spl = make_lsq_ndbspline(x, y, t, atol=1e-12, btol=1e-12)

    x_eval = rng.uniform([-1.0, -2.0], [1.0, 2.0], size=(50, 2))
    expected = (
        1.0
        + 2.0 * x_eval[:, 0]
        - 0.5 * x_eval[:, 1]
        + 0.25 * x_eval[:, 0] * x_eval[:, 1]
    )
    xp_assert_close(spl(x_eval), expected, atol=1e-10)


@make_xp_test_case(make_lsq_ndbspline)
@pytest.mark.parametrize("grid", [False, True])
@pytest.mark.parametrize("weighted", [False, True])
def test_make_lsq_ndbspline_xp(grid, weighted, xp):
    data = TestMakeLSQNdBSplinePublicAPI._make_test_data((3, 2))
    points, x0, x1, values, t, w_grid, x_eval, _ = data
    if grid:
        x, y, w = points, values, w_grid
    else:
        x = np.column_stack((x0.ravel(), x1.ravel()))
        y, w = values.reshape((-1, values.shape[-1])), w_grid.ravel()
    w = w if weighted else None
    expected = make_lsq_ndbspline(x, y, t, k=(3, 2), w=w, grid=grid)

    spl = make_lsq_ndbspline(
        tuple(map(xp.asarray, x)) if grid else xp.asarray(x),
        xp.asarray(y),
        tuple(map(xp.asarray, t)),
        k=(3, 2),
        w=None if w is None else xp.asarray(w),
        grid=grid,
    )
    for ti, ti_expected in zip(spl.t, expected.t):
        xp_assert_close(ti, xp.asarray(ti_expected), atol=1e-14)
    xp_assert_close(spl.c, xp.asarray(expected.c), atol=1e-14)
    xp_assert_close(
         spl(xp.asarray(x_eval)), xp.asarray(expected(x_eval)), atol=1e-14
    )


class TestMakeND:
    def test_2D_separable_simple(self):
        x = np.arange(6)
        y = np.arange(6) + 0.5
        values = x[:, None]**3 * (y**3 + 2*y)[None, :]
        xi = [(a, b) for a, b in itertools.product(x, y)]

        bspl = make_ndbspl((x, y), values, k=1)
        xp_assert_close(bspl(xi), values.ravel(), atol=1e-15)

        # test the coefficients vs outer product of 1D coefficients
        spl_x = make_interp_spline(x, x**3, k=1)
        spl_y = make_interp_spline(y, y**3 + 2*y, k=1)
        cc = spl_x.c[:, None] * spl_y.c[None, :]
        xp_assert_close(cc, bspl.c, atol=1e-11, rtol=0)

        # test against RGI
        from scipy.interpolate import RegularGridInterpolator as RGI
        rgi = RGI((x, y), values, method='linear')
        xp_assert_close(rgi(xi), bspl(xi), atol=1e-14)

    def test_2D_separable_trailing_dims(self):
        # test `c` with trailing dimensions, i.e. c.ndim > ndim
        x = np.arange(6)
        y = np.arange(6)
        xi = [(a, b) for a, b in itertools.product(x, y)]

        # make values4.shape = (6, 6, 4)
        values = x[:, None]**3 * (y**3 + 2*y)[None, :]
        values4 = np.dstack((values, values, values, values))
        bspl = make_ndbspl((x, y), values4, k=3, solver=ssl.spsolve)

        result = bspl(xi)
        target = np.dstack((values, values, values, values)).astype(float)
        assert result.shape == (36, 4)
        xp_assert_close(result.reshape(6, 6, 4),
                        target, atol=1e-14)

        # now two trailing dimensions
        values22 = values4.reshape((6, 6, 2, 2))
        bspl = make_ndbspl((x, y), values22, k=3, solver=ssl.spsolve)

        result = bspl(xi)
        assert result.shape == (36, 2, 2)
        xp_assert_close(result.reshape(6, 6, 2, 2),
                        target.reshape((6, 6, 2, 2)), atol=1e-14)

    @pytest.mark.parametrize('k', [(3, 3), (1, 1), (3, 1), (1, 3), (3, 5)])
    def test_2D_mixed(self, k):
        # make a 2D separable spline w/ len(tx) != len(ty)
        x = np.arange(6)
        y = np.arange(7) + 1.5
        xi = [(a, b) for a, b in itertools.product(x, y)]

        values = (x**3)[:, None] * (y**2 + 2*y)[None, :]
        bspl = make_ndbspl((x, y), values, k=k, solver=ssl.spsolve)
        xp_assert_close(bspl(xi), values.ravel(), atol=1e-15)

    def test_2D_nans(self):
        x = np.arange(6)
        y = np.arange(6) + 0.5
        y[-1] = np.nan
        values = x[:, None]**3 * (y**3 + 2*y)[None, :]

        with assert_raises(ValueError):
            make_ndbspl((x, y), values, k=1)

    def _get_sample_2d_data(self):
        # from test_rgi.py::TestIntepN
        x = np.array([.5, 2., 3., 4., 5.5, 6.])
        y = np.array([.5, 2., 3., 4., 5.5, 6.])
        z = np.array(
            [
                [1, 2, 1, 2, 1, 1],
                [1, 2, 1, 2, 1, 1],
                [1, 2, 3, 2, 1, 1],
                [1, 2, 2, 2, 1, 1],
                [1, 2, 1, 2, 1, 1],
                [1, 2, 2, 2, 1, 1],
            ]
        )
        return x, y, z

    def test_2D_vs_RGI_linear(self):
        x, y, z = self._get_sample_2d_data()
        bspl = make_ndbspl((x, y), z, k=1)
        rgi = RegularGridInterpolator((x, y), z, method='linear')

        xi = np.array([[1, 2.3, 5.3, 0.5, 3.3, 1.2, 3],
                       [1, 3.3, 1.2, 4.0, 5.0, 1.0, 3]]).T

        xp_assert_close(bspl(xi), rgi(xi), atol=1e-14)

    def test_2D_vs_RGI_cubic(self):
        x, y, z = self._get_sample_2d_data()
        bspl = make_ndbspl((x, y), z, k=3, solver=ssl.spsolve)
        rgi = RegularGridInterpolator((x, y), z, method='cubic_legacy')

        xi = np.array([[1, 2.3, 5.3, 0.5, 3.3, 1.2, 3],
                       [1, 3.3, 1.2, 4.0, 5.0, 1.0, 3]]).T

        xp_assert_close(bspl(xi), rgi(xi), atol=1e-14)

    @pytest.mark.parametrize('solver', [ssl.gmres, ssl.gcrotmk])
    def test_2D_vs_RGI_cubic_iterative(self, solver):
        # same as `test_2D_vs_RGI_cubic`, only with an iterative solver.
        # Note the need to add an explicit `rtol` solver_arg to achieve the
        # target accuracy of 1e-14. (the relation between solver atol/rtol
        # and the accuracy of the final result is not direct and needs experimenting)
        x, y, z = self._get_sample_2d_data()
        bspl = make_ndbspl((x, y), z, k=3, solver=solver, rtol=1e-6)
        rgi = RegularGridInterpolator((x, y), z, method='cubic_legacy')

        xi = np.array([[1, 2.3, 5.3, 0.5, 3.3, 1.2, 3],
                       [1, 3.3, 1.2, 4.0, 5.0, 1.0, 3]]).T

        xp_assert_close(bspl(xi), rgi(xi), atol=1e-14, rtol=1e-7)

    def test_2D_vs_RGI_quintic(self):
        x, y, z = self._get_sample_2d_data()
        bspl = make_ndbspl((x, y), z, k=5, solver=ssl.spsolve)
        rgi = RegularGridInterpolator((x, y), z, method='quintic_legacy')

        xi = np.array([[1, 2.3, 5.3, 0.5, 3.3, 1.2, 3],
                       [1, 3.3, 1.2, 4.0, 5.0, 1.0, 3]]).T

        xp_assert_close(bspl(xi), rgi(xi), atol=1e-14)

    @pytest.mark.parametrize(
        'k, meth', [(1, 'linear'), (3, 'cubic_legacy'), (5, 'quintic_legacy')]
    )
    def test_3D_random_vs_RGI(self, k, meth):
        rndm = np.random.default_rng(123456)
        x = np.cumsum(rndm.uniform(size=6))
        y = np.cumsum(rndm.uniform(size=7))
        z = np.cumsum(rndm.uniform(size=8))
        values = rndm.uniform(size=(6, 7, 8))

        bspl = make_ndbspl((x, y, z), values, k=k, solver=ssl.spsolve)
        rgi = RegularGridInterpolator((x, y, z), values, method=meth)

        xi = np.random.uniform(low=0.7, high=2.1, size=(11, 3))
        xp_assert_close(bspl(xi), rgi(xi), atol=1e-14)

    def test_solver_err_not_converged(self):
        x, y, z = self._get_sample_2d_data()
        solver_args = {'maxiter': 1}
        with assert_raises(ValueError, match='solver'):
            make_ndbspl((x, y), z, k=3, solver=ssl.gcrotmk, **solver_args)

        with assert_raises(ValueError, match='solver'):
            make_ndbspl((x, y), np.dstack((z, z)), k=3, solver=ssl.gcrotmk,
                        **solver_args)

    def _get_nonuniform_grid(self, shape, seed=1234):
        rng = np.random.default_rng(seed)
        points = tuple(np.cumsum(rng.uniform(0.2, 1, size=n)) for n in shape)
        return points, rng.uniform(size=shape)

    @pytest.mark.parametrize(
        'shape, k',
        [((7, 8), 3), ((6, 7), 5), ((8, 7), (1, 3)), ((6, 7), (5, 1)),
         ((5, 4, 6), 3), ((6, 7, 8), (3, 1, 5)), ((4, 3, 5), (3, 2, 4)),
         ((9,), 3), ((4, 4), 3), ((6, 6), 5)]
    )
    def test_separable_vs_dense_kronecker(self, shape, k):
        points, values = self._get_nonuniform_grid(shape)
        spl = make_ndbspl(points, values, k=k)

        k = (k,)*len(shape) if isinstance(k, int) else k
        matr = np.ones((1, 1))
        for x, ti, ki in zip(points, spl.t, k):
            matr = np.kron(matr, BSpline.design_matrix(x, ti, ki).toarray())

        # the matrix of the full system is indeed a Kronecker product
        xvals = np.asarray(list(itertools.product(*points)))
        xp_assert_close(NdBSpline.design_matrix(xvals, spl.t, k).toarray(), matr,
                        atol=1e-14)

        coef = np.linalg.solve(matr, values.ravel()).reshape(shape)
        xp_assert_close(spl.c, coef, atol=1e-9, rtol=1e-9)
        xp_assert_close(spl(xvals), values.ravel(), atol=1e-11)

    def test_separable_knots(self):
        points, values = self._get_nonuniform_grid((6, 8))
        k = (3, 5)
        spl = make_ndbspl(points, values, k=k)
        for ti, x, ki in zip(spl.t, points, k):
            xp_assert_close(ti, _not_a_knot(x, ki), atol=1e-15)

    @pytest.mark.parametrize('k', [1, 2, 3, 5, (1, 2, 3), (5, 3, 1)])
    @pytest.mark.parametrize('trailing', [(), (2,), (3, 2)])
    def test_separable_at_nodes(self, k, trailing):
        points, values = self._get_nonuniform_grid((8, 9, 7))
        rng = np.random.default_rng(4321)
        values = values.reshape(values.shape + (1,)*len(trailing))
        values = values + rng.uniform(size=trailing)
        spl = make_ndbspl(points, values, k=k)

        xvals = np.asarray(list(itertools.product(*points)))
        xp_assert_close(spl(xvals), values.reshape(xvals.shape[0], *trailing),
                        atol=1e-12)

    @pytest.mark.parametrize('dtype', [np.complex64, np.complex128])
    @pytest.mark.parametrize('k', [3, (1, 5)])
    def test_separable_complex(self, dtype, k):
        points, values = self._get_nonuniform_grid((8, 9))
        z = (values + 1j*values[::-1, ::-1]).astype(dtype)
        spl = make_ndbspl(points, z, k=k)
        assert spl.c.dtype == np.complex128

        spl_re = make_ndbspl(points, z.real, k=k)
        spl_im = make_ndbspl(points, z.imag, k=k)
        xp_assert_close(spl.c, spl_re.c + 1j*spl_im.c, atol=1e-13)

    @pytest.mark.parametrize('dtype', [np.float32, np.int64, np.bool_])
    def test_separable_real_dtypes(self, dtype):
        points, values = self._get_nonuniform_grid((6, 7))
        values = (5*values).astype(dtype)
        spl = make_ndbspl(points, values, k=3)
        assert spl.c.dtype == np.float64

        expected = make_ndbspl(points, values.astype(np.float64), k=3)
        xp_assert_close(spl.c, expected.c, rtol=1e-13, atol=1e-13)

    def test_separable_does_not_alias_values(self):
        # for k=1 the coefficients are equal to `values`, but not the same array
        points, values = self._get_nonuniform_grid((6,))
        spl = make_ndbspl(points, values, k=1)
        xp_assert_close(spl.c, values, atol=1e-15)
        assert not np.may_share_memory(spl.c, values)

    def test_separable_bad_values(self):
        points, values = self._get_nonuniform_grid((6, 7))
        for bad in [np.nan, np.inf]:
            values[2, 3] = bad
            with assert_raises(ValueError):
                make_ndbspl(points, values, k=3)

        # shape does not match the grid, and neither does the transposed one
        with assert_raises(ValueError):
            make_ndbspl(points, np.ones((5, 7)), k=3)
        with assert_raises(ValueError):
            make_ndbspl(points, np.ones((7, 6)), k=3)

        # k=0 is not supported, with any solver
        for solver in [None, ssl.spsolve]:
            with assert_raises(ValueError):
                make_ndbspl(points, np.ones((6, 7)), k=(0, 3), solver=solver)

    @pytest.mark.parametrize('k', [3, 5, (1, 3)])
    @pytest.mark.parametrize('trailing', [(), (2,)])
    def test_explicit_solver_matches(self, k, trailing):
        points, values = self._get_nonuniform_grid((8, 9))
        values = values.reshape(values.shape + (1,)*len(trailing))
        values = values * np.arange(1, math.prod(trailing) + 1).reshape(trailing)
        spl = make_ndbspl(points, values, k=k)

        direct = make_ndbspl(points, values, k=k, solver=ssl.spsolve)
        xp_assert_close(spl.c, direct.c, atol=1e-9, rtol=1e-9)

        iterative = make_ndbspl(points, values, k=k, solver=ssl.gcrotmk,
                                rtol=1e-12, atol=1e-14, maxiter=10000)
        xp_assert_close(spl.c, iterative.c, atol=1e-7, rtol=1e-7)

    def test_explicit_solver_is_called(self):
        points, values = self._get_nonuniform_grid((6, 7))
        calls = []

        def solver(a, b, **kwds):
            calls.append((a.shape, kwds))
            return ssl.gmres(a, b, **kwds)

        make_ndbspl(points, values, k=3, solver=solver, maxiter=1000)
        assert calls == [((42, 42), {'maxiter': 1000, 'atol': 1e-6})]

    def test_solver_args_need_solver(self):
        points, values = self._get_nonuniform_grid((8, 9))
        with assert_raises(TypeError, match="rtol"):
            make_ndbspl(points, values, k=3, rtol=1e-3)

    def test_quintic_random_grid(self):
        # gcrotmk does not converge here within its default `maxiter`
        rng = np.random.default_rng(0)
        points = tuple(np.sort(rng.random(n)) for n in (12, 9, 8))
        values = rng.random((12, 9, 8))
        spl = make_ndbspl(points, values, k=5)

        xvals = np.asarray(list(itertools.product(*points)))
        xp_assert_close(spl(xvals), values.ravel(), atol=1e-9)


class TestFpchec:
    # https://github.com/scipy/scipy/blob/main/scipy/interpolate/fitpack/fpchec.f

    def test_1D_x_t(self):
        k = 1
        t = np.arange(12).reshape(2, 6)
        x = np.arange(12)

        with pytest.raises(ValueError, match="1D sequence"):
            _b.fpcheck(x, t, k)

        with pytest.raises(ValueError, match="1D sequence"):
            _b.fpcheck(t, x, k)

    def test_condition_1(self):
        # c      1) k+1 <= n-k-1 <= m
        k = 3
        n  = 2*(k + 1) - 1    # not OK
        m = n + 11            # OK
        t = np.arange(n)
        x = np.arange(m)

        assert dfitpack.fpchec(x, t, k) == 10
        with pytest.raises(ValueError, match="Need k+1*"):
            _b.fpcheck(x, t, k)

        n = 2*(k+1) + 1   # OK
        m = n - k - 2     # not OK
        t = np.arange(n)
        x = np.arange(m)

        assert dfitpack.fpchec(x, t, k) == 10
        with pytest.raises(ValueError, match="Need k+1*"):
            _b.fpcheck(x, t, k)

    def test_condition_2(self):
        # c      2) t(1) <= t(2) <= ... <= t(k+1)
        # c         t(n-k) <= t(n-k+1) <= ... <= t(n)
        k = 3
        t = [0]*(k+1) + [2] + [5]*(k+1)   # this is OK
        x = [1, 2, 3, 4, 4.5]

        assert dfitpack.fpchec(x, t, k) == 0
        assert _b.fpcheck(x, t, k) is None    # does not raise

        tt = t.copy()
        tt[-1] = tt[0]   # not OK
        assert dfitpack.fpchec(x, tt, k) == 20
        with pytest.raises(ValueError, match="Last k knots*"):
            _b.fpcheck(x, tt, k)

        tt = t.copy()
        tt[0] = tt[-1]   # not OK
        assert dfitpack.fpchec(x, tt, k) == 20
        with pytest.raises(ValueError, match="First k knots*"):
            _b.fpcheck(x, tt, k)

    def test_condition_3(self):
        # c      3) t(k+1) < t(k+2) < ... < t(n-k)
        k = 3
        t = [0]*(k+1) + [2, 3] + [5]*(k+1)   # this is OK
        x = [1, 2, 3, 3.5, 4, 4.5]
        assert dfitpack.fpchec(x, t, k) == 0
        assert _b.fpcheck(x, t, k) is None

        t = [0]*(k+1) + [2, 2] + [5]*(k+1)   # this is not OK
        assert dfitpack.fpchec(x, t, k) == 30
        with pytest.raises(ValueError, match="Internal knots*"):
            _b.fpcheck(x, t, k)

    def test_condition_4(self):
        # c      4) t(k+1) <= x(i) <= t(n-k)
        # NB: FITPACK's fpchec only checks x[0] & x[-1], so we follow.
        k = 3
        t = [0]*(k+1) + [5]*(k+1)
        x = [1, 2, 3, 3.5, 4, 4.5]      # this is OK
        assert dfitpack.fpchec(x, t, k) == 0
        assert _b.fpcheck(x, t, k) is None

        xx = x.copy()
        xx[0] = t[0]    # still OK
        assert dfitpack.fpchec(xx, t, k) == 0
        assert _b.fpcheck(x, t, k) is None

        xx = x.copy()
        xx[0] = t[0] - 1    # not OK
        assert dfitpack.fpchec(xx, t, k) == 40
        with pytest.raises(ValueError, match="Out of bounds*"):
            _b.fpcheck(xx, t, k)

        xx = x.copy()
        xx[-1] = t[-1] + 1    # not OK
        assert dfitpack.fpchec(xx, t, k) == 40
        with pytest.raises(ValueError, match="Out of bounds*"):
            _b.fpcheck(xx, t, k)

    # ### Test the S-W condition (no 5)
    # c      5) the conditions specified by schoenberg and whitney must hold
    # c         for at least one subset of data points, i.e. there must be a
    # c         subset of data points y(j) such that
    # c             t(j) < y(j) < t(j+k+1), j=1,2,...,n-k-1
    def test_condition_5_x1xm(self):
        # x(1).ge.t(k2) .or. x(m).le.t(nk1)
        k = 1
        t = [0, 0, 1, 2, 2]
        x = [1.1, 1.1, 1.1]
        assert dfitpack.fpchec(x, t, k) == 50
        with pytest.raises(ValueError, match="Schoenberg-Whitney*"):
            _b.fpcheck(x, t, k)

        x = [0.5, 0.5, 0.5]
        assert dfitpack.fpchec(x, t, k) == 50
        with pytest.raises(ValueError, match="Schoenberg-Whitney*"):
            _b.fpcheck(x, t, k)

    def test_condition_5_k1(self):
        # special case nk3 (== n - k - 2) < 2
        k = 1
        t = [0, 0, 1, 1]
        x = [0.5, 0.6]
        assert dfitpack.fpchec(x, t, k) == 0
        assert _b.fpcheck(x, t, k) is None

    def test_condition_5_1(self):
        # basically, there can't be an interval of t[j]..t[j+k+1] with no x
        k = 3
        t = [0]*(k+1) + [2] + [5]*(k+1)
        x = [3]*5
        assert dfitpack.fpchec(x, t, k) == 50
        with pytest.raises(ValueError, match="Schoenberg-Whitney*"):
            _b.fpcheck(x, t, k)

        t = [0]*(k+1) + [2] + [5]*(k+1)
        x = [1]*5
        assert dfitpack.fpchec(x, t, k) == 50
        with pytest.raises(ValueError, match="Schoenberg-Whitney*"):
            _b.fpcheck(x, t, k)

    def test_condition_5_2(self):
        # same as _5_1, only the empty interval is in the middle
        k = 3
        t = [0]*(k+1) + [2, 3] + [5]*(k+1)
        x = [1.1]*5 + [4]

        assert dfitpack.fpchec(x, t, k) == 50
        with pytest.raises(ValueError, match="Schoenberg-Whitney*"):
            _b.fpcheck(x, t, k)

        # and this one is OK
        x = [1.1]*4 + [4, 4]
        assert dfitpack.fpchec(x, t, k) == 0
        assert _b.fpcheck(x, t, k) is None

    def test_condition_5_3(self):
        # similar to _5_2, covers a different failure branch
        k = 1
        t = [0, 0, 2, 3, 4, 5, 6, 7, 7]
        x = [1, 1, 1, 5.2, 5.2, 5.2, 6.5]

        assert dfitpack.fpchec(x, t, k) == 50
        with pytest.raises(ValueError, match="Schoenberg-Whitney*"):
            _b.fpcheck(x, t, k)

    @pytest.mark.parametrize("x, t",
        # a data point equal to t[j] does not count, t[j] < x < t[j+k+1]
        [([0.5, 0.9, 1, 4], [0, 0, 1, 3, 4, 4]),
        # only the last data point is right of t[j]
         ([0.5, 0.55, 0.6, 0.65, 0.7, 4.5], [0, 0, 1, 2, 3, 4, 5, 5])])
    def test_condition_5_4(self, x, t):
        k = 1
        assert dfitpack.fpchec(x, t, k) == 50
        with pytest.raises(ValueError, match="Schoenberg-Whitney*"):
            _b.fpcheck(x, t, k)

    @pytest.mark.parametrize("x, t, ok",
        # all points are inside intervals as given
        [([0.2, 0.5, 0.9], [-0.5, 0, 0.5, 1, 1.5], True),
        # the interval (0.5, 1.5) only gets a point once x[0] counts
        # one period later, as 0.1 + 1
         ([0.1, 0.15, 0.2], [-0.5, 0, 0.5, 1, 1.5], True),
        # the interval (0.4, 1) never gets a data point
         ([0.1, 0.2, 0.3, 1.3, 1.4], [-0.5, 0, 0.4, 0.6, 1, 1.5, 2], False)])
    def test_periodic_condition_5(self, x, t, ok):
        # _fitpack does not expose fpchep, so no dfitpack checks here
        k = 1
        if ok:
            assert _b.fpcheck(x, t, k, periodic=True) is None
        else:
            with pytest.raises(ValueError, match="Schoenberg-Whitney*"):
                _b.fpcheck(x, t, k, periodic=True)


# ### python replicas of generate_knots(...) implementation details, for testing.
# ### see TestGenerateKnots::test_split_and_add_knot
def _split(x, t, k, residuals):
    """Split the knot interval into "runs".
    """
    ix = np.searchsorted(x, t[k:-k])
    # sum half-open intervals
    fparts = [residuals[ix[i]:ix[i+1]].sum() for i in range(len(ix)-1)]
    carries = residuals[ix[1:-1]]

    for i in range(len(carries)):     # split residuals at internal knots
        carry = carries[i] / 2
        fparts[i] += carry
        fparts[i+1] -= carry

    fparts[-1] += residuals[-1]       # add the contribution of the last knot

    xp_assert_close(sum(fparts), sum(residuals), atol=1e-15)

    return fparts, ix


def _add_knot(x, t, k, residuals):
    """Insert a new knot given reduals."""
    fparts, ix = _split(x, t, k, residuals)

    # find the interval with max fparts and non-zero number of x values inside
    idx_max = -101
    fpart_max = -1e100
    for i in range(len(fparts)):
        if ix[i+1] - ix[i] > 1 and fparts[i] > fpart_max:
            idx_max = i
            fpart_max = fparts[i]

    if idx_max == -101:
        raise ValueError("Internal error, please report it to SciPy developers.")

    # round up, like Dierckx does? This is really arbitrary though.
    idx_newknot = (ix[idx_max] + ix[idx_max+1] + 1) // 2
    new_knot = x[idx_newknot]
    idx_t = np.searchsorted(t, new_knot)
    t_new = np.r_[t[:idx_t], new_knot, t[idx_t:]]
    return t_new


@make_xp_test_case(generate_knots)
class TestGenerateKnots:
    def test_split_add_knot(self):
        # smoke test implementation details: insert a new knot given residuals
        x = np.arange(8, dtype=float)
        y = x**3 + 1./(1 + x)
        k = 3
        t = np.array([0.]*(k+1) + [7.]*(k+1))
        spl = make_lsq_spline(x, y, k=k, t=t)
        residuals = (spl(x) - y)**2

        from scipy.interpolate import _fitpack_repro as _fr
        new_t = _fr.add_knot(x, t, k, residuals)
        new_t_py = _add_knot(x, t, k, residuals)

        xp_assert_close(new_t, new_t_py, atol=1e-15)

        # redo with new knots
        spl2 = make_lsq_spline(x, y, k=k, t=new_t)
        residuals2 = (spl2(x) - y)**2

        new_t2 = _fr.add_knot(x, new_t, k, residuals2)
        new_t2_py = _add_knot(x, new_t, k, residuals2)

        xp_assert_close(new_t2, new_t2_py, atol=1e-15)

    @pytest.mark.parametrize('k', [1, 2, 3, 4, 5])
    def test_s0(self, k, xp):
        x = xp.arange(8, dtype=xp.float64)
        y = xp.sin(x*xp.pi/8)
        t = list(generate_knots(x, y, k=k, s=0))[-1]

        tt = splrep(x, y, k=k, s=0)[0]
        tt = xp.asarray(tt, dtype=xp.float64)
        xp_assert_close(t, tt, atol=1e-15)

    def test_s0_1(self, xp):
        # with these data, naive algorithm tries to insert >= nmax knots
        n = 10
        x = xp.arange(n, dtype=xp.float64)
        y = x**3
        knots = list(generate_knots(x, y, k=3, s=0))   # does not error out
        expected = xp.asarray(_not_a_knot(np.asarray(x), 3))
        xp_assert_close(knots[-1], expected, atol=1e-15)

    def test_s0_n20(self, xp):
        n = 20
        x = xp.arange(n)
        y = x**3
        knots = list(generate_knots(x, y, k=3, s=0))
        expected = xp.asarray(_not_a_knot(np.asarray(x), 3))
        xp_assert_close(knots[-1], expected, atol=1e-15)

    def test_s0_nest(self):
        # s=0 and non-default nest: not implemented, errors out
        x = np.arange(10)
        y = x**3
        with assert_raises(ValueError):
            list(generate_knots(x, y, k=3, s=0, nest=10))

    def test_s_switch(self, xp):
        # test the process switching to interpolating knots when len(t) == m + k + 1
        """
        To generate the `wanted` list below apply the following diff and rerun
        the test. The stdout will contain successive iterations of the `t`
        array.

$ git diff scipy/interpolate/fitpack/fpcurf.f
diff --git a/scipy/interpolate/fitpack/fpcurf.f b/scipy/interpolate/fitpack/fpcurf.f
index 1afb1900f1..d817e51ad8 100644
--- a/scipy/interpolate/fitpack/fpcurf.f
+++ b/scipy/interpolate/fitpack/fpcurf.f
@@ -216,6 +216,9 @@ c  t(j+k) <= x(i) <= t(j+k+1) and store it in fpint(j),j=1,2,...nrint.
         do 190 l=1,nplus
 c  add a new knot.
           call fpknot(x,m,t,n,fpint,nrdata,nrint,nest,1)
+          print*, l, nest, ': ', t
+          print*, "n, nmax = ", n, nmax
+
 c  if n=nmax we locate the knots as for interpolation.
           if(n.eq.nmax) go to 10
 c  test whether we cannot further increase the number of knots.
        """  # NOQA: E501
        x = xp.arange(8, dtype=xp.float64)
        y = xp.sin(x*np.pi/8)
        k = 3

        knots = list(generate_knots(x, y, k=k, s=1e-7))
        wanted = [[0., 0., 0., 0., 7., 7., 7., 7.],
                  [0., 0., 0., 0., 4., 7., 7., 7., 7.],
                  [0., 0., 0., 0., 2., 4., 7., 7., 7., 7.],
                  [0., 0., 0., 0., 2., 4., 6., 7., 7., 7., 7.],
                  [0., 0., 0., 0., 2., 3., 4., 5., 7, 7., 7., 7.]
        ]
        wanted = [xp.asarray(want, dtype=xp.float64) for want in wanted]

        assert len(knots) == len(wanted)
        for t, tt in zip(knots, wanted):
            xp_assert_close(t, tt, atol=1e-15)

        # also check that the last knot vector matches FITPACK
        t, _, _ = splrep(x, y, k=k, s=1e-7)
        xp_assert_close(knots[-1], xp.asarray(t), atol=1e-15)

    def test_list_input(self):
        # test that list inputs are accepted
        x = list(range(8))
        gen = generate_knots(x, x, s=0.1, k=1)
        next(gen)

    @pytest.mark.parametrize("bc_type", [None, "periodic"])
    def test_large_s_no_internal_knots(self, bc_type):
        # test that no internal knots for very large `s`,
        # for both periodic and non-periodic cases
        x = np.arange(8, dtype=float)
        y = np.sin(x * np.pi / 8)
        if bc_type == "periodic":
            y[0] = y[-1] = 0   # make data periodic for valid input
        k = 3

        knots = list(generate_knots(x, y, k=k, s=1e10, bc_type=bc_type))[-1]
        assert len(knots) == 2 * (k + 1)

    def test_nest(self, xp):
        # test that nest < nmax stops the process early (and we get 10 knots not 12)
        x = xp.arange(8, dtype=xp.float64)
        y = xp.sin(x*xp.pi/8)
        s = 1e-7

        knots = list(generate_knots(x, y, k=3, s=s, nest=10))
        xp_assert_close(
            knots[-1],
            xp.asarray([0., 0., 0., 0., 2., 4., 7., 7., 7., 7.], dtype=xp.float64),
            atol=1e-15
        )

        with assert_raises(ValueError):
            # nest < 2*(k+1)
            list(generate_knots(x, y, k=3, nest=4))

    def test_weights(self):
        x = np.arange(8)
        y = np.sin(x*np.pi/8)

        with assert_raises(ValueError):
            list(generate_knots(x, y, w=np.arange(11)))   # len(w) != len(x)

        with assert_raises(ValueError):
            list(generate_knots(x, y, w=-np.ones(8)))    # w < 0

    @pytest.mark.parametrize("npts", [30, 50, 100])
    @pytest.mark.parametrize("s", [0.1, 1e-2, 0])
    def test_vs_splrep(self, s, npts):
        # XXX this test is brittle: differences start appearing for k=3 and s=1e-6,
        # also for k != 3. Might be worth investigating at some point.
        # I think we do not really guarantee exact agreement with splrep. Instead,
        # we guarantee it is the same *in most cases*; otherwise slight differences
        # are allowed. There is no theorem, it is al heuristics by P. Dierckx.
        # The best we can do it to best-effort reproduce it.
        rndm = np.random.RandomState(12345)
        x = 10*np.sort(rndm.uniform(size=npts))
        y = np.sin(x*np.pi/10) + np.exp(-(x-6)**2)

        k = 3
        t = splrep(x, y, k=k, s=s)[0]
        tt = list(generate_knots(x, y, k=k, s=s))[-1]

        xp_assert_close(tt, t, atol=1e-15)

    @pytest.mark.parametrize("npts", [30, 100])
    @pytest.mark.parametrize("s", [1e-6, 1e-3, 0.1])
    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5])
    def test_vs_splrep_degrees(self, k, s, npts):
        # gh-26035: knots are added in batches out of a single residual
        # computation, the way fpcurf/fpknot do it, so the knots follow splrep
        # for every degree and every s, not only in the easy cases.
        rndm = np.random.RandomState(12345)
        x = 10*np.sort(rndm.uniform(size=npts))
        y = np.sin(x*np.pi/10) + np.exp(-(x-6)**2)

        t = splrep(x, y, k=k, s=s)[0]
        tt = list(generate_knots(x, y, k=k, s=s))[-1]

        xp_assert_close(tt, t, atol=1e-15)

    def test_s_too_small(self):
        n = 14
        x = np.arange(n)
        y = x**3

        # XXX splrep warns that "s too small": ier=2
        knots = list(generate_knots(x, y, k=3, s=1e-50))

        with pytest.warns(RuntimeWarning) as r:
            tck = splrep(x, y, k=3, s=1e-50)
        assert len(r) == 1
        xp_assert_equal(knots[-1], tck[0])

    def test_zero_weights(self):
        # regression test for https://github.com/scipy/scipy/issues/23542
        gen = generate_knots([0.,1.,2.,3.], [4.,5.,6.,7.], w=[0.,0.,0.,0.], s=1)
        with pytest.raises(ValueError, match="weights are zero"):
            list(gen)

    @pytest.mark.parametrize("s", [1e-8, 1, 42])
    def test_periodic_non_matching_endpoints_ignored(self, s):
        # gh-24693: for s > 0, generate_knots should ignore y[-1] for
        # bc_type='periodic', just like make_splrep does.
        x = np.linspace(0, 1, 11)
        y = np.sin(2 * np.pi * x)
        y1 = y.copy()
        y1[-1] = 1
        k = 3
        knots0 = list(generate_knots(x, y, k=k, s=s, bc_type="periodic"))[-1]
        knots1 = list(generate_knots(x, y1, k=k, s=s, bc_type="periodic"))[-1]
        xp_assert_close(knots0, knots1, atol=1e-14)


def disc_naive(t, k):
    """Straightforward way to compute the discontinuity matrix. For testing ONLY.

    This routine returns a dense matrix, while `_fitpack_repro.disc` returns
    a packed one.
    """
    n = t.shape[0]

    delta = t[n - k - 1] - t[k]
    nrint = n - 2*k - 1

    ti = t[k+1:n-k-1]   # internal knots
    tii = np.repeat(ti, 2)
    tii[::2] += 1e-10
    tii[1::2] -= 1e-10
    m = BSpline(t, np.eye(n - k - 1), k)(tii, nu=k)

    matr = np.empty((nrint-1, m.shape[1]), dtype=float)
    for i in range(0, m.shape[0], 2):
        matr[i//2, :] = m[i, :] - m[i+1, :]

    matr *= (delta/nrint)**k / math.factorial(k)
    return matr


class F_dense:
    """ The r.h.s. of ``f(p) = s``, an analog of _fitpack_repro.F
    Uses full matrices, so is for tests only.
    """
    def __init__(self, x, y, t, k, s, w=None, extrapolate=True):
        self.x = x
        self.y = y
        self.t = t
        self.k = k
        self.w = np.ones_like(x, dtype=float) if w is None else w
        self.extrapolate = extrapolate
        assert self.w.ndim == 1

        # lhs
        a_dense = BSpline(t, np.eye(t.shape[0] - k - 1), k, extrapolate=extrapolate)(x)
        self.a_dense = a_dense * self.w[:, None]

        from scipy.interpolate import _fitpack_repro as _fr
        self.b_dense = PackedMatrix(*_fr.disc(t, k)).todense()

        # rhs
        assert y.ndim == 1
        yy = y * self.w
        self.yy = np.r_[yy, np.zeros(self.b_dense.shape[0])]

        self.s = s

    def __call__(self, p):
        ab = np.vstack((self.a_dense, self.b_dense / p))

        # LSQ solution of ab @ c = yy
        from scipy.linalg import qr, solve
        q, r = qr(ab, mode='economic')

        qy = q.T @ self.yy

        nc = r.shape[1]
        c = solve(r[:nc, :nc], qy[:nc])

        spl = BSpline(self.t, c, self.k, extrapolate=self.extrapolate)
        fp = np.sum(self.w**2 * (spl(self.x) - self.y)**2)

        self.spl = spl   # store it

        return fp - self.s


class _TestMakeSplrepBase:

    bc_type: str | None = None

    def _get_xykt(self, xp=np):
        if self.bc_type == 'periodic':
            x = xp.linspace(0, 2*np.pi, 10)    # nodes
            y  = xp.sin(x)
            s = 1.7e-4

            return x, y, s
        else:
            x = xp.linspace(0, 5, 11)
            y  = xp.sin(x*3.14 / 5)**2
            s = 1.7e-4

            return x, y, s

    def test_input_errors(self):
        x = np.linspace(0, 10, 11)
        y = np.linspace(0, 10, 12)
        with assert_raises(ValueError):
            # len(x) != len(y)
            make_splrep(x, y, bc_type=self.bc_type)

        with assert_raises(ValueError):
            # 0D inputs
            make_splrep(1, 2, s=0.1, bc_type=self.bc_type)

        with assert_raises(ValueError):
            # y.ndim > 2
            y = np.ones((x.size, 2, 2, 2))
            make_splrep(x, y, s=0.1, bc_type=self.bc_type)

        w = np.ones(12)
        with assert_raises(ValueError):
            # len(weights) != len(x)
            make_splrep(x, x**3, w=w, s=0.1, bc_type=self.bc_type)

        w = -np.ones(12)
        with assert_raises(ValueError):
            # w < 0
            make_splrep(x, x**3, w=w, s=0.1, bc_type=self.bc_type)

        w = np.ones((x.shape[0], 2))
        with assert_raises(ValueError):
            # w.ndim != 1
            make_splrep(x, x**3, w=w, s=0.1, bc_type=self.bc_type)

        with assert_raises(ValueError):
            # x not ordered
            make_splrep(x[::-1], x**3, s=0.1, bc_type=self.bc_type)

        with assert_raises(TypeError):
            # k != int(k)
            make_splrep(x, x**3, k=2.5, s=0.1, bc_type=self.bc_type)

        with assert_raises(ValueError):
            # s < 0
            make_splrep(x, x**3, s=-1, bc_type=self.bc_type)

        with assert_raises(ValueError):
            # nest < 2*k + 2
            make_splrep(x, x**3, k=3, nest=2, s=0.1, bc_type=self.bc_type)

        with assert_raises(ValueError):
            # nest not None and s==0
            make_splrep(x, x**3, s=0, nest=11, bc_type=self.bc_type)

        with assert_raises(ValueError):
            # len(x) != len(y)
            make_splrep(np.arange(8), np.arange(9), s=0.1, bc_type=self.bc_type)

    def _test_with_knots(self, x, y, k, s):
        t = list(generate_knots(x, y, k=k, s=s, bc_type=self.bc_type))[-1]

        spl_auto = make_splrep(x, y, k=k, s=s, bc_type=self.bc_type)
        spl_t = make_splrep(x, y, t=t, k=k, s=s, bc_type=self.bc_type)

        xp_assert_close(spl_auto.t, spl_t.t, atol=1e-15)
        xp_assert_close(spl_auto.c, spl_t.c, atol=1e-15)
        assert spl_auto.k == spl_t.k

    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5, 6])
    def test_with_knots(self, k):
        x, y, s = self._get_xykt()

        self._test_with_knots(x, y, k, s)

    def _test_default_s(self, x, y, k):
        spl = make_splrep(x, y, k=k, bc_type=self.bc_type)
        spl_i = make_interp_spline(x, y, k=k, bc_type=self.bc_type)
        t = list(generate_knots(x, y, k=k, bc_type=self.bc_type))[-1]

        xp_assert_close(spl.c, spl_i.c, atol=1e-15)
        xp_assert_close(spl.t, t, atol=1e-15)
        xp_assert_close(spl_i.t, t, atol=1e-15)

    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5, 6])
    def test_default_s(self, k):
        x, y, _ = self._get_xykt()
        self._test_default_s(x, y, k)

    @pytest.mark.thread_unsafe
    def test_s_too_small(self):
        # both splrep and make_splrep warn that "s too small": ier=2
        s = 1e-30
        if self.bc_type == 'periodic':
            x = np.linspace(0, 2*np.pi, 14)
            y = np.sin(x)
        else:
            x = np.arange(14)
            y = x**3

        with warnings.catch_warnings():
            warnings.simplefilter(
                "ignore",
                RuntimeWarning
            )
            tck = splrep(x, y, k=3, s=s, per=(self.bc_type == 'periodic'))

        with warnings.catch_warnings():
            warnings.simplefilter(
                "ignore",
                RuntimeWarning
            )
            spl = make_splrep(x, y, k=3, s=s, bc_type=self.bc_type)

        xp_assert_close(spl.t, tck[0])
        xp_assert_close(np.r_[spl.c, [0]*(spl.k+1)],
                        tck[1], atol=5e-13)

    @pytest.mark.parametrize("k", [1, 2, 3])
    def test_shape(self, k):
        # make sure coefficients have the right shape (not extra dims)
        n = 10
        if self.bc_type == 'periodic':
            x = np.linspace(0, 2*np.pi, n)
            y = np.cos(x)
        else:
            x = np.arange(n)
            y = x**3

        spl = make_splrep(x, y, k=k, bc_type=self.bc_type)
        spl_1 = make_splrep(x, y, k=k, s=1e-5, bc_type=self.bc_type)

        assert spl.c.ndim == 1
        assert spl_1.c.ndim == 1

        # force the general code path, not shortcuts
        spl_2 = make_splrep(x, y + 1/(1+y), k=k, s=1e-5, bc_type=self.bc_type)
        assert spl_2.c.ndim == 1

    def test_error_on_invalid_bc_type(self):
        N = 10
        a, b = 0, 2*np.pi
        x = np.linspace(a, b, N + 1)    # nodes
        y = np.exp(x)

        with assert_raises(ValueError):
            make_splrep(x, y, s=1e-8, bc_type="nonsense")

    @pytest.mark.parametrize("bc_type", ["periodic", None])
    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5])
    def test_make_splrep_with_unequal_weights(self, bc_type, k):
        # Sample data
        x = np.linspace(0, 2*np.pi, 10)
        y = np.sin(x)

        w = np.linspace(1, 5, len(x))

        tck = splrep(x, y, w=w, k=k, s=1e-8, per=(bc_type == 'periodic'))
        spl = make_splrep(x, y, w=w, s=1e-8, k=k, bc_type=bc_type)

        xp_assert_close(spl.t, tck[0])
        xp_assert_close(np.r_[spl.c, [0]*(spl.k+1)],
                        tck[1], atol=1e-8)


    @pytest.mark.parametrize("bc_type", ["periodic", None])
    def test_make_splrep_with_non_c_contiguous_input(self, bc_type):
          # regression test for https://github.com/scipy/scipy/issues/23371

        def check(spl, tck):
            xp_assert_close(spl.t, tck[0])
            xp_assert_close(np.r_[spl.c, [0]*(spl.k+1)],
                            tck[1], atol=1e-8)

        # Sample data
        x = np.linspace(0, 2*np.pi, 10)
        y = np.sin(x)

        x1, y1 = np.c_[x, y].T

        # Safety check to make sure inputs
        # are actually not C contiguous
        assert x1.flags.c_contiguous is False
        assert y1.flags.c_contiguous is False

        w = np.linspace(1, 5, len(x))
        w1, _ = np.c_[w, w].T

        # Safety check to make sure inputs
        # are actually not C contiguous
        assert w1.flags.c_contiguous is False

        tck = splrep(x, y, w=w, k=3, s=1e-8, per=(bc_type == 'periodic'))

        # only x.flags.c_contiguous is False
        spl = make_splrep(x1, y, w=w, s=1e-8, k=3, bc_type=bc_type)
        check(spl, tck)

        # only x.flags.c_contiguous is False
        spl = make_splrep(x, y1, w=w, s=1e-8, k=3, bc_type=bc_type)
        check(spl, tck)

        # only w.flags.c_contiguous is False
        spl = make_splrep(x, y, w=w1, s=1e-8, k=3, bc_type=bc_type)
        check(spl, tck)

        # x, y, z all have c_contiguous False
        spl = make_splrep(x1, y1, w=w1, s=1e-8, k=3,
                          bc_type=bc_type)
        check(spl, tck)


    @pytest.mark.parametrize("bc_type", ["periodic", None])
    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5])
    def test_make_splrep_impl_no_optimization(self, bc_type, k):
        # Sample data
        x = np.linspace(0, 1, 10)
        y = np.sin(2 * np.pi * x)

        xb, xe = x[0], x[-1]
        k = 3  # Cubic spline
        s = 1e-8  # No smoothing

        # Provide t with only boundary knots -> length = 2*(k+1)
        t = np.array([xb] * (k + 1) + [xe] * (k + 1))

        # Should skip optimization
        spl = make_splrep(x, y, xb=xb, xe=xe, k=k,
                        s=s, t=t, nest=None, bc_type=bc_type)

        assert isinstance(spl, BSpline)
        assert spl.t.shape[0] == 2 * (k + 1)
        assert spl.k == k
        xp_assert_close(spl.t[:k+1], np.asarray([xb] * (k + 1)))
        xp_assert_close(spl.t[-(k+1):], np.asarray([xe] * (k + 1)))

    @pytest.mark.parametrize("n", [100, 51, 15, 11])
    @pytest.mark.parametrize("s", [10, 8, 5, 1, 1e-2])
    def test_make_splrep_matches_splrep_periodic(self, n, s):
        rng = np.random.default_rng(123)
        x = np.r_[0, np.sort(rng.uniform(0, 2 * np.pi, size=n - 2)), 2 * np.pi]
        y = np.sin(x) + np.cos(x)

        t, c, k = splrep(x, y, s=s, per=(self.bc_type == "periodic"))
        spl = make_splrep(x, y, s=s, bc_type=self.bc_type)

        if not (n == 11 and s == 1 and self.bc_type == "periodic"):
            xp_assert_close(spl.t, t, atol=1e-15)
            xp_assert_close(spl.c, c[:-k - 1], atol=1e-15)

    @pytest.mark.parametrize("n", [100, 51, 15, 11])
    @pytest.mark.parametrize("s", [10, 8, 5, 1, 1e-2])
    def test_make_splrep_with_splrep_knots(self, n, s):
        rng = np.random.default_rng(123)
        x = np.r_[0, np.sort(rng.uniform(0, 2 * np.pi, size=n - 2)), 2 * np.pi]
        y = np.sin(x) + np.cos(x)

        t, c, k = splrep(x, y, s=s, per=(self.bc_type == "periodic"))
        spl = make_splrep(x, y, s=s, bc_type=self.bc_type, t=t)
        xp_assert_close(spl.c, c[:-k - 1], atol=1e-15)

    @pytest.mark.parametrize("bc_type", [None, "periodic"])
    @pytest.mark.parametrize("s", [0, 1e-8])
    def test_small_s_fallback_interp(self, s, bc_type):
        # Should fallback to make_interp_spline
        # for very small `s`.
        x = np.arange(11, dtype=float)
        y = np.sin(x * np.pi/5)
        if bc_type == "periodic":
            y[0], y[-1] = 0, 0

        spl1 = make_splrep(x, y, s=s, bc_type=bc_type)
        spl_interp = make_interp_spline(x, y, bc_type=bc_type)

        xp_assert_close(spl1.t, spl_interp.t, atol=1e-14)
        if s != 0:
            # Observed drift is `2e-4`.
            xp_assert_close(spl1.c, spl_interp.c, atol=1e-3)
        else:
            xp_assert_close(spl1.c, spl_interp.c, atol=1e-14)

@make_xp_test_case(make_splrep)
class TestMakeSplrep(_TestMakeSplrepBase):

    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5, 6])
    def test_fitpack_F(self, k):
        # test an implementation detail: banded/packed linalg vs full matrices
        from scipy.interpolate._fitpack_repro import F

        x, y, s = self._get_xykt()
        t = np.array([0]*(k+1) + [2.5, 4.0] + [5]*(k+1))
        f = F(x, y[:, None], t, k, s)    # F expects y to be 2D
        f_d = F_dense(x, y, t, k, s)
        for p in [1, 10, 100]:
            xp_assert_close_no_0d(f(p), f_d(p), atol=1e-15)

    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5, 6])
    def test_fitpack_F_with_weights(self, k):
        # repeat test_fitpack_F, with weights
        from scipy.interpolate._fitpack_repro import F

        x, y, s = self._get_xykt()
        t = np.array([0]*(k+1) + [2.5, 4.0] + [5]*(k+1))
        w = np.arange(x.shape[0], dtype=float)
        fw = F(x, y[:, None], t, k, s, w=w)       # F expects y to be 2D
        fw_d = F_dense(x, y, t, k, s, w=w)

        f_d = F_dense(x, y, t, k, s)   # no weights

        for p in [1, 10, 100]:
            xp_assert_close_no_0d(fw(p), fw_d(p), atol=1e-15)
            assert not np.allclose(f_d(p), fw_d(p), atol=1e-15)

    def test_disc_matrix(self):
        # test an implementation detail: discontinuity matrix
        # (jumps of k-th derivative at knots)
        import scipy.interpolate._fitpack_repro as _fr

        rng = np.random.default_rng(12345)
        t = np.r_[0, 0, 0, 0, np.sort(rng.uniform(size=7))*5, 5, 5, 5, 5]

        n, k = len(t), 3
        D = PackedMatrix(*_fr.disc(t, k)).todense()
        D_dense = disc_naive(t, k)
        assert D.shape[0] == n - 2*k - 2   # number of internal knots
        xp_assert_close(D, D_dense, atol=1e-15)

    def test_simple_vs_splrep(self, xp):
        # XX: Non-periodic splines do not work for all supported degrees
        k = 3
        x, y, s = self._get_xykt(xp)
        tt = xp.asarray([0]*(k+1) + [2.5, 4.0] + [5]*(k+1))

        t, c, k = splrep(x, y, k=k, s=s)
        t, c = xp.asarray(t), xp.asarray(c)
        assert all(t == tt)

        spl = make_splrep(x, y, k=k, s=s)
        xp_assert_close(c[:spl.c.shape[0]], spl.c, atol=1e-15)

    def test_with_knots(self):
        k = 3
        x, y, s = self._get_xykt()

        t = list(generate_knots(x, y, k=k, s=s))[-1]

        spl_auto = make_splrep(x, y, k=k, s=s)
        spl_t = make_splrep(x, y, t=t, k=k, s=s)

        xp_assert_close(spl_auto.t, spl_t.t, atol=1e-15)
        xp_assert_close(spl_auto.c, spl_t.c, atol=1e-15)
        assert spl_auto.k == spl_t.k

    def test_no_internal_knots(self, xp):
        # should not fail if there are no internal knots
        n = 10
        x = xp.arange(n, dtype=xp.float64)
        y = x**3
        k = 3
        spl = make_splrep(x, y, k=k, s=1)
        assert spl.t.shape[0] == 2*(k+1)

    def test_default_s(self, xp):
        n = 10
        x = xp.arange(n, dtype=xp.float64)
        y = x**3
        spl = make_splrep(x, y, k=3)
        spl_i = make_interp_spline(x, y, k=3)

        xp_assert_close(spl.c, spl_i.c, atol=1e-15)

    def test_s_too_small(self):
        # both splrep and make_splrep warn that "s too small": ier=2
        n = 14
        x = np.arange(n)
        y = x**3

        with pytest.warns(RuntimeWarning) as r:
            tck = splrep(x, y, k=3, s=1e-50)
            spl = make_splrep(x, y, k=3, s=1e-50)
            xp_assert_equal(spl.t, tck[0])
            xp_assert_close(np.r_[spl.c, [0]*(spl.k+1)],
                            tck[1], atol=5e-13)
        assert len(r) == 2

    def test_issue_22704(self):
        # Reference - https://github.com/scipy/scipy/issues/22704
        x = np.asarray([20.00, 153.81, 175.57, 202.47, 237.11,
             253.61, 258.56, 273.40, 284.54, 293.61,
             298.56, 301.86, 305.57, 307.22, 308.45,
             310.10, 310.10, 310.50], dtype=np.float64)
        y = np.asarray([53.00, 49.50, 48.60, 46.80, 43.20,
             40.32, 39.60, 36.00, 32.40, 28.80,
             25.20, 21.60, 18.00, 14.40, 10.80,
             7.20, 3.60, 0.0], dtype=np.float64)
        w = np.asarray([1.38723] * y.shape[0], dtype=np.float64)
        with assert_raises(ValueError):
            make_splrep(x, y, w=w, k=2, s=12)

    def test_k0_raises(self):
        # k=0 (piecewise constant) with s>0 is not supported: knot selection
        # is undefined for degree 0, causing a cryptic RuntimeError.
        # s=0 is fine as it bypasses _generate_knots. gh-25370
        x = np.arange(10, dtype=float)
        y = x**2
        with pytest.raises(ValueError, match="k must be >= 1"):
          make_splrep(x, y, s=1, k=0)

        # s=0 with k=0 is fine: goes through make_interp_spline
        result = make_splrep(x, y, s=0, k=0)
        expected = make_interp_spline(x, y, k=0)
        xp_assert_close(result.t, expected.t)
        xp_assert_close(result.c, expected.c)
        assert result.k == expected.k

    def test_shape(self, xp):
        # make sure coefficients have the right shape (not extra dims)
        n, k = 10, 3
        x = xp.arange(n, dtype=xp.float64)
        y = x**3

        spl = make_splrep(x, y, k=k)
        spl_1 = make_splrep(x, y, k=k, s=1e-5)

        assert spl.c.ndim == 1
        assert spl_1.c.ndim == 1

        # force the general code path, not shortcuts
        spl_2 = make_splrep(x, y + 1/(1+y), k=k, s=1e-5)
        assert spl_2.c.ndim == 1

    def test_s0_vs_not(self, xp):
        # check that the shapes are consistent
        n, k = 10, 3
        x = xp.arange(n, dtype=xp.float64)
        y = x**3

        spl_0 = make_splrep(x, y, k=3, s=0)
        spl_1 = make_splrep(x, y, k=3, s=1)

        assert spl_0.c.ndim == 1
        assert spl_1.c.ndim == 1

        assert spl_0.t.shape[0] == n + k + 1
        assert spl_1.t.shape[0] == 2 * (k + 1)


@make_xp_test_case(make_splrep)
class TestMakeSplrepPeriodic(_TestMakeSplrepBase):

    bc_type = 'periodic'

    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5, 6])
    def test_no_internal_knots(self, k, xp):
        # should not fail if there are no internal knots
        x = xp.linspace(0, 10, 11)    # nodes
        y = xp.ones((11,))

        spl = make_splrep(x, y, k=k, s=1, bc_type=self.bc_type)
        assert spl.t.shape[0] == 2*(k+1)

    @pytest.mark.parametrize("k", [1, 2, 3, 4, 5, 6])
    def test_s0_vs_not(self, k):
        # check that the shapes are consistent
        n = 10
        x = np.linspace(0, 2*np.pi, n)
        y = np.sin(x) + np.cos(x)

        spl_0 = make_splrep(x, y, k=k, s=0, bc_type=self.bc_type)
        spl_1 = make_splrep(x, y, k=k, s=1, bc_type=self.bc_type)

        assert spl_0.c.ndim == 1
        assert spl_1.c.ndim == 1

        assert spl_0.t.shape[0] == n + 2 * k

    def test_periodic_with_periodic_data(self, xp):
        N = 10
        a, b = 0, 2*xp.pi
        x = xp.linspace(a, b, N + 1, dtype=xp.float64)    # nodes

        y = xp.cos(x)
        spl = make_splrep(x, y, s=1e-8, bc_type=self.bc_type)
        xp_assert_close(splev(x, spl), y, atol=1e-5, rtol=1e-4)

        y = xp.sin(x) + xp.cos(x)
        spl = make_splrep(x, y, s=1e-12, bc_type=self.bc_type)
        xp_assert_close(splev(x, spl), y, atol=1e-5, rtol=1e-6)

        y = 5*xp.sin(x) + xp.cos(x)*3
        spl = make_splrep(x, y, s=1e-8, bc_type=self.bc_type)
        xp_assert_close(splev(x, spl), y, atol=1e-5, rtol=1e-4)

    def _make_periodic_test_data(self):
        x = np.linspace(0, 1, 11)
        y = np.sin(2 * x * np.pi)
        y1 = y.copy()
        y1[-1] = 1
        return x, y, y1

    def test_periodic_smoothing_s0_raises_on_non_matching_endpoints(self):
        # gh-24693: at s = 0, matching endpoints are required for
        # bc_type='periodic'.
        x, y, y1 = self._make_periodic_test_data()
        with assert_raises(ValueError):
            make_splrep(x, y1, s=0, bc_type='periodic')

    def test_periodic_smoothing_non_matching_endpoints_with_internal_knots(self):
        # gh-24693: with s > 0 and internal knots present, the periodic
        # boundary condition applies to the spline, not the data;
        # y[0] != y[-1] should be allowed and y[-1] is ignored.
        x, y, y1 = self._make_periodic_test_data()
        k = 3
        s = 1
        spl0 = make_splrep(x, y, s=s, bc_type="periodic")
        spl1 = make_splrep(x, y1, s=s, bc_type="periodic")
        xp_assert_close(spl0.t, spl1.t, atol=1e-14)
        xp_assert_close(spl0.c, spl1.c, atol=1e-14)
        assert len(spl0.t) > 2 * (k + 1)

    def test_periodic_smoothing_non_matching_endpoints_no_internal_knots(self):
        # gh-24693: same as above, but s is large enough that no internal
        # knots are needed.
        x, y, y1 = self._make_periodic_test_data()
        k = 3
        s = 42
        spl0 = make_splrep(x, y, s=s, bc_type="periodic")
        spl1 = make_splrep(x, y1, s=s, bc_type="periodic")
        xp_assert_close(spl0.t, spl1.t, atol=1e-14)
        xp_assert_close(spl0.c, spl1.c, atol=1e-14)
        assert len(spl0.t) == 2 * (k + 1)

    def test_periodic_smoothing_non_matching_endpoints_small_s(self):
        # gh-24693: same as above, in the near-interpolation regime
        # (s small enough that every data point becomes a knot).
        s = 1e-8
        x, y, y1 = self._make_periodic_test_data()
        spl0 = make_splrep(x, y, s=s, bc_type="periodic")
        spl1 = make_splrep(x, y1, s=s, bc_type="periodic")
        xp_assert_close(spl0.t, spl1.t, atol=1e-14)
        xp_assert_close(spl0.c, spl1.c, atol=1e-14)

    def test_periodic_with_non_periodic_data(self):
        # When s > 0, periodic BC applies to the spline, not the data;
        # y[0] != y[-1] should be allowed. See gh-24693.
        N = 10
        a, b = 0, 2*np.pi
        x = np.linspace(a, b, N + 1)    # nodes

        y = np.exp(x)
        spl = make_splrep(x, y, s=1e-8, bc_type=self.bc_type)
        xp_assert_close(spl(x[0]), spl(x[-1]), atol=1e-5)

    @pytest.mark.parametrize("k", [1, 3, 4, 5])
    @pytest.mark.parametrize("s", [1e-3, 1e-2, 1, 42])
    def test_periodic_agrees_with_splrep_non_matching_endpoint(self, k, s):
        # Regression test: make_splrep with bc_type='periodic' should ignore
        # y[-1] just like splrep(per=True) does, so both must agree even when
        # y[-1] is set to an arbitrary value.
        x = np.linspace(0, 1, 11)
        y = np.sin(2 * np.pi * x)    # y[0] == y[-1] == 0 (truly periodic)
        y1 = y.copy()
        y1[-1] = 1                   # break periodicity at the last point

        spl0 = make_splrep(x, y,  s=s, k=k, bc_type='periodic')
        spl1 = make_splrep(x, y1, s=s, k=k, bc_type='periodic')

        tck0 = splrep(x, y,  s=s, k=k, per=True)
        tck1 = splrep(x, y1, s=s, k=k, per=True)

        # splrep ignores y[-1] for per=True, so tck0 and tck1
        # must be match.
        xp_assert_close(tck0[0], tck1[0], atol=1e-15)
        xp_assert_close(tck0[1], tck1[1], atol=1e-15)

        # make_splrep must ignore y[-1] too, same solver.
        xp_assert_close(spl0.t, spl1.t, atol=1e-15)
        xp_assert_close(spl0.c, spl1.c, atol=1e-15)

    @pytest.mark.parametrize("s", [0, 1e-50])
    def test_make_splrep_periodic_m_eq_2_k_eq_1(self, s):
        # Two data points (m = 2)
        x = np.array([0.0, 1.0])
        y = np.array([5.0, 5.0])  # constant function
        w = np.array([1.0, 1.0]) if s > 0 else None

        # Degree 1 periodic spline
        spl = make_splrep(x, y, w=w, k=1, bc_type="periodic", s=s)
        tck = splrep(x, y, w=w, k=1, per=1, s=s)

        if s > 0:
            xp_assert_close(spl.t, tck[0])
        xp_assert_close(np.r_[spl.c, [0]*(spl.k+1)],
                        tck[1])

    @pytest.mark.parametrize("s", [1, 1e-8, 42])
    def test_spline_endpoints_match(self, s):
        """make_splrep with bc_type='periodic' must produce a periodic
        spline."""
        theta = np.linspace(0, 1, 11)
        y = np.cos(2*np.pi*theta)
        spl = make_splrep(theta, y, s=s, bc_type="periodic")
        xp_assert_close(spl(theta[0]), spl(theta[-1]), atol=1e-12)
        assert spl.extrapolate == 'periodic'
        # check wraparound: spl(u + delta) = spl(u + 2 * delta)
        xp_assert_close(spl(theta[-1] + 0.2), spl(theta[0] + 0.2), atol=1e-12)
        xp_assert_close(spl(theta[0] - 0.2), spl(theta[-1] - 0.2), atol=1e-12)
        # check k-derivatives
        nus = np.arange(spl.k)
        vals_right = np.array([spl(theta[-1] + 0.2, nu) for nu in nus])
        vals_left = np.array([spl(theta[0] + 0.2, nu) for nu in nus])
        xp_assert_close(vals_right, vals_left, atol=1e-10)

    @pytest.mark.parametrize("k_fp", [(1, -0.0001), (2, -0.0001), (3, -8.62e-05)])
    @pytest.mark.parametrize("s", [1e-4])
    def test_fperiodic_basic_fit(self, k_fp, s):
        n = 10
        x = np.linspace(0, 1, n)
        y = np.sin(2 * np.pi * x)
        k, fp = k_fp

        tck = splrep(x, y, k=k, s=s, per=1)

        fp0 = 4.5

        spline = Fperiodic(x, y[:, None], tck[0], k=k, s=s)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            _ = root_rati(spline, 2.0, ((0, fp0 - s), (np.inf, fp - s)), s * 0.001)

        # Check the returned spline is periodic at endpoints
        bs = spline.spl
        x_check = np.array([0.0, 1.0])
        y_check = bs(x_check)

        xp_assert_close(y_check[0], y_check[1])

@make_xp_test_case(make_splprep)
class TestMakeSplprep:
    def _get_xyk(self, m=10, k=3, xp=np):
        x = xp.arange(m, dtype=xp.float64) * xp.pi / m
        y = [xp.sin(x), xp.cos(x)]
        return x, y, k

    @pytest.mark.parametrize('s', [0, 0.1, 1e-3, 1e-5])
    def test_simple_vs_splprep(self, s):
        # Check/document the interface vs splPrep
        # The four values of `s` are to probe all code paths and shortcuts
        m, k = 10, 3
        x = np.arange(m) * np.pi / m
        y = [np.sin(x), np.cos(x)]

        # the number of knots depends on `s` (this is by construction)
        num_knots = {0: 14, 0.1: 8, 1e-3: 8 + 1, 1e-5: 8 + 2}

        # construct the splines
        (t, c, k), u_ = splprep(y, s=s)
        spl, u = make_splprep(y, s=s)

        # parameters
        xp_assert_close(u, u_, atol=1e-15)

        # knots
        xp_assert_close(spl.t, t, atol=1e-15)
        assert len(t) == num_knots[s]

        # coefficients: note the transpose
        cc = np.asarray(c).T
        xp_assert_close(spl.c, cc, atol=1e-15)

        # values: note axis=1
        xp_assert_close(spl(u),
                        BSpline(t, c, k, axis=1)(u), atol=1e-15)
    @pytest.mark.parametrize('s', [0, 0.1, 1e-3, 1e-5])
    def test_array_not_list(self, s):
        # the argument of splPrep is either a list of arrays or a 2D array (sigh)
        _, y, _ = self._get_xyk()
        assert isinstance(y, list)
        assert np.shape(y)[0] == 2

        # assert the behavior of FITPACK's splrep
        tck, u = splprep(y, s=s)
        tck_a, u_a = splprep(np.asarray(y), s=s)
        xp_assert_close(u, u_a, atol=s)
        xp_assert_close(tck[0], tck_a[0], atol=1e-15)
        assert len(tck[1]) == len(tck_a[1])
        xp_assert_close(tck[1], tck_a[1], atol=1e-15)
        assert tck[2] == tck_a[2]
        assert np.shape(splev(u, tck)) == np.shape(y)

        spl, u = make_splprep(y, s=s)
        xp_assert_close(u, u_a, atol=1e-15)
        xp_assert_close(spl.t, tck_a[0], atol=1e-15)
        xp_assert_close(spl.c.T, tck_a[1], atol=1e-15)
        assert spl.k == tck_a[2]
        assert spl(u).shape == np.shape(y)

        spl, u = make_splprep(np.asarray(y), s=s)
        xp_assert_close(u, u_a, atol=1e-15)
        xp_assert_close(spl.t, tck_a[0], atol=1e-15)
        xp_assert_close(spl.c.T, tck_a[1], atol=1e-15)
        assert spl.k == tck_a[2]
        assert spl(u).shape == np.shape(y)

        with assert_raises(ValueError):
            make_splprep(np.asarray(y).T, s=s)

    def test_default_s_is_zero(self, xp):
        x, y, k = self._get_xyk(m=10, xp=xp)

        spl, u = make_splprep(y)
        xp_assert_close(spl(u), xp.stack(y), atol=1e-15)

    def test_s_zero_vs_near_zero(self, xp):
        # s=0 and s \approx 0 are consistent
        x, y, k = self._get_xyk(m=10, xp=xp)

        spl_i, u_i = make_splprep(y, s=0)
        spl_n, u_n = make_splprep(y, s=1e-15)

        xp_assert_close(u_i, u_n, atol=1e-15)
        xp_assert_close(spl_i(u_i), xp.stack(y), atol=1e-15)
        xp_assert_close(spl_n(u_n), xp.stack(y), atol=1e-7)
        assert spl_i.axis == spl_n.axis
        assert spl_i.c.shape == spl_n.c.shape

    def test_1D(self):
        x = np.arange(8, dtype=float)
        with assert_raises(ValueError):
            splprep(x)

        with assert_raises(ValueError):
            make_splprep(x, s=0)

        with assert_raises(ValueError):
            make_splprep(x, s=0.1)

        tck, u_ = splprep([x], s=1e-5)
        spl, u = make_splprep([x], s=1e-5)

        assert spl(u).shape == (1, 8)
        xp_assert_close(spl(u), [x], atol=1e-15)


@make_xp_test_case(make_splprep)
class TestMakeSplprepPeriodic:

    def _get_xyk(self, n=10, k=3, xp=np):
        x = xp.linspace(0, 2*xp.pi, n, dtype=xp.float64)
        y = [xp.sin(x), xp.cos(x)]
        return x, y, k

    @pytest.mark.parametrize('s', [0, 1e-4, 1e-5, 1e-6])
    def test_simple_vs_splprep(self, s):
        # Check/document the interface vs splPrep
        # The four values of `s` are to probe all code paths and shortcuts
        n = 10
        x = np.linspace(0, 2*np.pi, n)
        y = [np.sin(x), np.cos(x)]

        # the number of knots depends on `s` (this is by construction)
        num_knots = {0: 16, 1e-4: 16, 1e-5: 16, 1e-6: 16}

        # construct the splines
        (t, c, k), u_ = splprep(y, s=s, per=1)
        spl, u = make_splprep(y, s=s, bc_type="periodic")

        # parameters
        xp_assert_close(u, u_, atol=1e-15)

        # knots
        assert len(spl.t) == num_knots[s]

        # values: note axis=1
        xp_assert_close(spl(u), BSpline(t, c, k, axis=1)(u),
                        atol=1e-06, rtol=1e-06)

    @pytest.mark.parametrize("s", [1, 1e-8, 42])
    def test_spline_endpoints_match(self, s):
        """make_splprep with bc_type='periodic' must produce a periodic
        spline: matching endpoint values, extrapolate='periodic'."""
        theta = np.linspace(0, 1, 11)
        x = np.sin(2*np.pi*theta)
        y = np.cos(2*np.pi*theta)
        spl, u = make_splprep([x, y], u=theta, s=s, bc_type="periodic")
        xp_assert_close(spl(u[0]), spl(u[-1]), atol=1e-12)
        assert spl.extrapolate == 'periodic'
        # check wraparound: spl(u + delta) = spl(u + 2 * delta)
        xp_assert_close(spl(u[-1] + 0.2), spl(u[0] + 0.2), atol=1e-12)
        xp_assert_close(spl(u[0] - 0.2), spl(u[-1] - 0.2), atol=1e-12)
        # check k-derivatives match
        nus = np.arange(spl.k)
        vals_right = np.array([spl(u[-1] + 0.2, nu) for nu in nus])
        vals_left = np.array([spl(u[0] + 0.2, nu) for nu in nus])
        xp_assert_close(vals_right, vals_left, atol=1e-10)

    @pytest.mark.parametrize('s', [0, 1e-4, 1e-5, 1e-6])
    def test_array_not_list(self, s):
        # the argument of splPrep is either a list of arrays or a 2D array (sigh)
        _, y, _ = self._get_xyk()
        assert isinstance(y, list)
        assert np.shape(y)[0] == 2

        # assert the behavior of FITPACK's splrep
        tck, u = splprep(y, s=s, per=1)
        tck_a, u_a = splprep(np.asarray(y), s=s, per=1)
        xp_assert_close(u, u_a, atol=s)
        xp_assert_close(tck[0], tck_a[0], atol=1e-15)
        assert len(tck[1]) == len(tck_a[1])
        for c1, c2 in zip(tck[1], tck_a[1]):
            xp_assert_close(c1, c2, atol=1e-15)
        assert tck[2] == tck_a[2]
        assert np.shape(splev(u, tck)) == np.shape(y)

        spl, u = make_splprep(y, s=s, bc_type="periodic")
        xp_assert_close(u, u_a, atol=1e-15)
        assert spl.k == tck_a[2]
        assert spl(u).shape == np.shape(y)

        spl, u = make_splprep(np.asarray(y), s=s, bc_type="periodic")
        xp_assert_close(u, u_a, atol=1e-15)
        assert spl.k == tck_a[2]
        assert spl(u).shape == np.shape(y)

        with assert_raises(ValueError):
            make_splprep(np.asarray(y).T, s=s, bc_type="periodic")

    def test_default_s_is_zero(self, xp):
        x, y, k = self._get_xyk(n=10, xp=xp)

        spl, u = make_splprep(y, bc_type="periodic")
        xp_assert_close(spl(u), xp.stack(y), atol=1e-15)

    def test_s_zero_vs_near_zero(self, xp):
        # s=0 and s \approx 0 are consistent
        x, y, k = self._get_xyk(n=10, xp=xp)

        spl_i, u_i = make_splprep(y, s=0, bc_type="periodic")
        spl_n, u_n = make_splprep(y, s=1e-12, bc_type="periodic")

        xp_assert_close(u_i, u_n, atol=1e-15)

        y_arr = xp.stack(y)   #  xp_assert_close chokes on the list `y`
        xp_assert_close(spl_i(u_i), y_arr, atol=1e-15)
        xp_assert_close(spl_n(u_n), y_arr, atol=1e-7, rtol=1e-6)
        assert spl_i.axis == spl_n.axis

    def test_1D(self):
        x = np.linspace(0, 2*np.pi, 8)
        x = np.sin(x)
        with assert_raises(ValueError):
            splprep(x, per=1)

        with assert_raises(ValueError):
            make_splprep(x, s=0, bc_type="periodic")

        with assert_raises(ValueError):
            make_splprep(x, s=0.1, bc_type="periodic")

        spl, u = make_splprep([x], s=1e-15, bc_type="periodic")

        assert spl(u).shape == (1, 8)
        xp_assert_close(spl(u), [x], atol=1e-15)

    @pytest.mark.parametrize("bc_type", [None, "not-a-knot", "periodic"])
    @pytest.mark.parametrize("matching_endpoints", [True, False])
    def test_bc_type_match_s0(self, bc_type, matching_endpoints):
        # make_splprep at s=0 must match bc_type correctly to
        # make_interp_spline, for every bc_type, endpoint-matching
        theta = np.linspace(0, 1, 11)
        x = np.sin(2*np.pi*theta)
        y = np.cos(2*np.pi*theta)

        if not matching_endpoints:
            x = x.copy()
            x[-1] = 1

        periodic = (bc_type == "periodic")
        should_raise = periodic and not matching_endpoints
        xy = np.column_stack([x, y])
        if should_raise:
            with assert_raises(ValueError):
                make_splprep([x, y], u=theta, s=0, bc_type=bc_type)
            with assert_raises(ValueError):
                make_interp_spline(theta, xy, bc_type=bc_type)
        else:
            spl, u = make_splprep([x, y], u=theta, s=0, bc_type=bc_type)
            expected = make_interp_spline(theta, xy, bc_type=bc_type)
            xp_assert_close(spl.c, expected.c, atol=1e-12)
            xp_assert_close(spl.t, expected.t, atol=1e-12)
            assert spl.extrapolate == expected.extrapolate

    def test_periodic_non_matching_endpoints_s0_raises(self):
        # gh-24693: at s = 0, matching endpoints are required for
        # bc_type='periodic'.
        theta = np.linspace(0, 2 * np.pi, 11)
        x = np.cos(theta)
        y = np.sin(theta)
        x1 = x.copy()
        x1[-1] = 5
        with assert_raises(ValueError):
            make_splprep([x1, y], s=0, bc_type="periodic")

    @pytest.mark.parametrize("s", [1e-8, 1, 42])
    def test_periodic_non_matching_endpoints_ignored(self, s):
        # gh-24693: for s > 0, make_splprep should ignore the last point
        # for bc_type='periodic', just like make_splrep does.
        theta = np.linspace(0, 2 * np.pi, 11)
        x = np.cos(theta)
        y = np.sin(theta)
        x1 = x.copy()
        x1[-1] = 5
        u = np.linspace(0, 1, 11)
        spl0, u0 = make_splprep([x, y], u=u, s=s, bc_type="periodic")
        spl1, u1 = make_splprep([x1, y], u=u, s=s, bc_type="periodic")
        xp_assert_close(spl0.t, spl1.t, atol=1e-14)
        xp_assert_close(spl0.c, spl1.c, atol=1e-14)


class BatchSpline:
    # BSpline-line class with reference batch behavior
    def __init__(self, x, y, axis, *, spline, **kwargs):
        y = np.moveaxis(y, axis, -1)
        self._batch_shape = y.shape[:-1]
        self._splines = [spline(x, yi, **kwargs) for yi in y.reshape(-1, y.shape[-1])]
        self._axis = axis

    def __call__(self, x):
        y = [spline(x) for spline in self._splines]
        y = np.reshape(y, self._batch_shape + x.shape)
        return np.moveaxis(y, -1, self._axis) if x.shape else y

    def integrate(self, a, b, extrapolate=None):
        y = [spline.integrate(a, b, extrapolate) for spline in self._splines]
        return np.reshape(y, self._batch_shape)

    def derivative(self, nu):
        res = copy.deepcopy(self)
        res._splines = [spline.derivative(nu) for spline in res._splines]
        return res

    def antiderivative(self, nu):
        res = copy.deepcopy(self)
        res._splines = [spline.antiderivative(nu) for spline in res._splines]
        return res


class TestBatch:
    @pytest.mark.parametrize('make_spline, kwargs',
        [(make_interp_spline, {}),
         (make_smoothing_spline, {}),
         (make_smoothing_spline, {'lam': 1.0}),
         (make_smoothing_spline, {'user_t': True}),
         (make_smoothing_spline, {'lam': 1.0, 'user_t': True}),
         (make_lsq_spline, {'method': "norm-eq"}),
         (make_lsq_spline, {'method': "qr"}),
         ])
    @pytest.mark.parametrize('eval_shape', [(), (1,), (3,)])
    @pytest.mark.parametrize('axis', [-1, 0, 1])
    def test_batch(self, make_spline, kwargs, axis, eval_shape):
        rng = np.random.default_rng(4329872134985134)
        n = 10
        shape = (2, 3, 4, n)
        domain = (0, 10)

        x = np.linspace(*domain, n)
        y = np.moveaxis(rng.random(shape), -1, axis)

        if make_spline == make_lsq_spline:
            k = 3  # spline degree, if needed
            t = (x[0],) * (k + 1) + (x[-1],) * (k + 1)  # valid knots, if needed
            kwargs = kwargs | dict(t=t, k=k)

        if kwargs.get('user_t'):
            t = np.concatenate([[x[0]] * 4, x[2:-2:2], [x[-1]] * 4])
            kwargs = {k: v for k, v in kwargs.items() if k != 'user_t'} | dict(t=t)

        res = make_spline(x, y, axis=axis, **kwargs)
        ref = BatchSpline(x, y, axis=axis, spline=make_spline, **kwargs)

        x = rng.uniform(*domain, size=eval_shape)
        np.testing.assert_allclose(res(x), ref(x))

        res, ref = res.antiderivative(1), ref.antiderivative(1)
        np.testing.assert_allclose(res(x), ref(x))

        res, ref = res.derivative(2), ref.derivative(2)
        np.testing.assert_allclose(res(x), ref(x))

        np.testing.assert_allclose(res.integrate(*domain), ref.integrate(*domain))


@make_xp_test_case(BSpline)
def test_pickle_bspline(xp):
    spl = BSpline(xp.asarray([0., 0., 1., 1.]), xp.asarray([2., 3.]), 1)
    spl.extra = "metadata"
    restored = pickle.loads(pickle.dumps(spl))
    assert restored.extra == spl.extra
    xp_assert_equal(restored(0.5), spl(0.5))


def test_pickle_bspline_nondefault_device():
    xp = pytest.importorskip("array_api_strict")
    device = xp.Device("device1")
    # Use an existing host delegate to isolate output-device restoration
    # from conversion of inputs that cannot be copied directly to NumPy.
    delegate = BSpline([0., 0., 1., 1.], [2., 3.], 1)._delegate_to
    spline = BSpline._construct_from_xp(delegate, xp_external=xp, device=device)
    restored = pickle.loads(pickle.dumps(spline))
    assert restored.t.device == device
    result = restored(0.5)
    assert result.device == device
    xp_assert_equal(result, xp.asarray(2.5, device=device))

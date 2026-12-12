# Copyright (c) 2017, The Chancellor, Masters and Scholars of the University
# of Oxford, and the Chebfun Developers. All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#     * Redistributions of source code must retain the above copyright
#       notice, this list of conditions and the following disclaimer.
#     * Redistributions in binary form must reproduce the above copyright
#       notice, this list of conditions and the following disclaimer in the
#       documentation and/or other materials provided with the distribution.
#     * Neither the name of the University of Oxford nor the names of its
#       contributors may be used to endorse or promote products derived from
#       this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
# ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
# WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
# ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
# (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
# LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
# ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
# (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
# SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

from math import factorial

import pickle

import numpy as np
import pytest
import scipy
from scipy._lib._array_api import (
    make_xp_test_case, xp_assert_close, xp_assert_equal, xp_assert_less,
    make_xp_pytest_param, is_numpy, xp_result_type
)
from scipy.interpolate import AAA, FloaterHormannInterpolator, BarycentricInterpolator


TOL = 1e4 * np.finfo(np.float64).eps
UNIT_INTERVAL = np.linspace(-1, 1, num=1000)
PTS = np.logspace(-15, 0, base=10, num=500)
PTS = np.concatenate([-PTS[::-1], [0], PTS])

rational_methods = [
    make_xp_pytest_param(AAA),
    make_xp_pytest_param(FloaterHormannInterpolator),
]


@pytest.mark.parametrize("method", rational_methods)
@pytest.mark.parametrize("dtype", ["float32", "float64", "complex64", "complex128"])
def test_dtype_preservation(method, dtype, xp):
    dtype = getattr(xp, dtype)
    rtol = xp.finfo(dtype).eps ** 0.75 * 100
    if method is FloaterHormannInterpolator:
        rtol *= 100
    rng = np.random.default_rng(59846294526092468)

    z = xp.astype(xp.linspace(-1, 1, num=50, dtype=xp.float64), dtype)
    r = method(z, xp.sin(z))

    z2 = xp.asarray(rng.uniform(-1, 1, size=100), dtype=dtype)
    xp_assert_close(r(z2), xp.sin(z2), rtol=rtol)

    if method is AAA:
        assert r.support_points.dtype == dtype
        assert r.support_values.dtype == dtype
        assert r.errors.dtype == xp.real(z).dtype
    assert r.weights.dtype == dtype
    if is_numpy(xp):
        assert r.poles().dtype == np.result_type(dtype, 1j)
        assert r.residues().dtype == np.result_type(dtype, 1j)
        assert r.roots().dtype == np.result_type(dtype, 1j)


@pytest.mark.parametrize("method", rational_methods)
@pytest.mark.parametrize("dtype", ["int16", "int32", "int64"])
def test_integer_promotion(method, dtype, xp):
    dtype = getattr(xp, dtype)
    z = xp.arange(10, dtype=dtype)
    r = method(z, z)
    assert r.weights.dtype == xp_result_type(dtype, force_floating=True, xp=xp)
    if method is AAA:
        assert r.support_points.dtype == xp_result_type(dtype, force_floating=True,
                                                        xp=xp)
        assert r.support_values.dtype == xp_result_type(dtype, force_floating=True,
                                                        xp=xp)
        assert r.errors.dtype == xp_result_type(dtype, force_floating=True, xp=xp)

    if is_numpy(xp):
        assert r.poles().dtype == np.result_type(dtype, 1j)
        assert r.residues().dtype == np.result_type(dtype, 1j)
        assert r.roots().dtype == np.result_type(dtype, 1j)

    assert r(z).dtype == xp_result_type(dtype, force_floating=True, xp=xp)


@make_xp_test_case(AAA)
class TestAAA:
    def test_input_validation(self, xp):
        x = xp.asarray([0.], dtype=xp.float64)
        y = xp.asarray([1.], dtype=xp.float64)
        with pytest.raises(ValueError, match="`x` be of size 2 but got size 1."):
            AAA(x, xp.concat((y, y)))
        with pytest.raises(ValueError, match="`x` must be 1-D"):
            AAA(x[None, :], y)
        with pytest.raises(ValueError, match="`y` must be 1-D"):
            AAA(x, y[None, :])
        with pytest.raises(ValueError, match="finite"):
            AAA(xp.full_like(x, xp.inf), y)
        with pytest.raises(TypeError):
            AAA(x, y, max_terms=1.0)
        with pytest.raises(ValueError, match="greater"):
            AAA(x, y, max_terms=-1)

    def test_convergence_error(self, xp):
        x = xp.asarray(UNIT_INTERVAL)
        with pytest.warns(RuntimeWarning, match="AAA failed"):
            AAA(x, xp.exp(x), max_terms=1)

    def test_output_iteration(self, xp):
        x = xp.asarray(UNIT_INTERVAL)
        f = xp.abs(x)
        with pytest.warns(RuntimeWarning, match="AAA failed"):
            final = AAA(x, f, max_terms=4, clean_up=False)
        with pytest.warns(RuntimeWarning, match="AAA failed"):
            best = AAA(x, f, max_terms=4, clean_up=False, return_best=True)

        xp_assert_equal(best.errors, final.errors)
        assert final.support_points.shape == (4,)
        assert best.support_points.shape == (int(xp.argmin(final.errors)) + 1,)
        final_error = xp.max(xp.abs(f - final(x)))
        best_error = xp.max(xp.abs(f - best(x)))
        xp_assert_close(final_error, final.errors[-1], rtol=1e-7)
        xp_assert_close(best_error, xp.min(final.errors), rtol=1e-7)
        assert best_error < final_error

    def test_constant_function(self, xp):
        z = xp.linspace(1, 5, 5, dtype=xp.float64)
        f = xp.asarray([0, 0, 0, 0, 1], dtype=z.dtype)
        r = AAA(z, f)
        xp_assert_equal(xp.sort(r.support_points), z)
        xp_assert_equal(xp.sort(r.support_values), f)

    # The following tests are based on:
    # https://github.com/chebfun/chebfun/blob/master/tests/chebfun/test_aaa.m
    def test_exp(self, xp):
        x = xp.asarray(UNIT_INTERVAL)
        f = xp.exp(x)
        r = AAA(x, f)

        xp_assert_close(r(x), f, atol=TOL, rtol=1e-7)
        nan = xp.asarray(xp.nan, dtype=x.dtype)
        xp_assert_equal(r(nan), nan)
        assert xp.isfinite(r(xp.asarray(xp.inf, dtype=x.dtype)))

        m1 = r.support_points.shape[0]
        r = AAA(x, f, rtol=1e-3)
        assert r.support_points.shape[0] < m1

    def test_tan(self, xp):
        x = xp.asarray(UNIT_INTERVAL)
        f = xp.tan(xp.pi * x)
        r = AAA(x, f)

        xp_assert_close(r(x), f, atol=10 * TOL, rtol=1.4e-7)

        zero = xp.asarray(0., dtype=x.dtype)
        xp_assert_close(xp.min(xp.abs(r.roots())), zero, atol=3e-10, check_0d=False)
        xp_assert_close(xp.min(xp.abs(r.poles() - 0.5)), zero, atol=TOL, check_0d=False)
        # Test for spurious poles (poles with tiny residue are likely spurious)
        assert xp.min(xp.abs(r.residues())) > 1e-13

    # Reference values computed using Chebfun.
    @pytest.mark.parametrize("values, weight, errors, poles, residues, roots", [
        ([1, 2], 0.707106781186547, [1, 0], [0.5], [0.25], [1/3]),
        ([1, 0, 0], 0.577350269189626, [1, 1, 0],
         [0.422649730810374, 1.577350269189626],
         [-0.262891711531604, -0.070441621801729], [1, 2]),
    ])
    def test_short_cases(self, values, weight, errors, poles, residues, roots, xp):
        z = xp.arange(len(values), dtype=xp.float64)
        f = xp.asarray(values, dtype=z.dtype)
        r = AAA(z, f, rtol=1e-13)
        xp_assert_close(r(z), f, atol=TOL, rtol=1e-7)
        xp_assert_equal(r.support_points, z)
        xp_assert_equal(r.support_values, f)
        xp_assert_close(r.weights, xp.full_like(z, weight), rtol=1e-7)
        xp_assert_equal(r.errors, xp.asarray(errors, dtype=z.dtype))
        for actual, expected in [(r.poles(), poles), (r.residues(), residues),
                                 (r.roots(), roots)]:
            order = xp.argsort(xp.real(actual))
            xp_assert_close(xp.take(actual, order, axis=0),
                            xp.asarray(expected, dtype=actual.dtype), rtol=1e-7)

    def test_scale_invariance(self, xp):
        z = xp.linspace(0.3, 1.5, 50, dtype=xp.float64)
        f = xp.astype(xp.exp(z), xp.complex128) / (1 + 1j)
        r1 = AAA(z, f)
        r2 = AAA(z, 2.0**311 * f)
        r3 = AAA(z, 2.0**-311 * f)
        zz = xp.asarray(0.2j, dtype=xp.complex128)
        xp_assert_equal(r1(zz), xp.asarray(2.0**-311 * r2(zz)))
        zz = xp.asarray(1.4, dtype=z.dtype)
        xp_assert_equal(r1(zz), xp.asarray(2.0**311 * r3(zz)))

    def test_log_func(self, xp):
        rng = np.random.default_rng(1749382759832758297)
        z = xp.asarray(rng.standard_normal(10000) + 3j * rng.standard_normal(10000))

        def f(z):
            return xp.log(5 - z) / (1 + z**2)

        r = AAA(z, f(z))
        zero = xp.asarray(0, dtype=z.dtype)
        xp_assert_close(r(zero), xp.asarray(f(zero)), atol=TOL, rtol=1e-7)

    def test_infinite_data(self, xp):
        z = np.linspace(-1, 1, 50)
        r = AAA(xp.asarray(z), xp.asarray(scipy.special.gamma(z)))
        zz = xp.asarray(0.63, dtype=xp.float64)
        expected = xp.asarray(scipy.special.gamma(0.63), dtype=zz.dtype)
        xp_assert_close(r(zz), expected, atol=1e-15, rtol=1e-7)

    def test_nan(self, xp):
        x = xp.linspace(0, 20, 50, dtype=xp.float64)
        with np.errstate(invalid="ignore"):
            f = xp.sin(x) / x
        r = AAA(x, f)
        xx = xp.asarray(2., dtype=x.dtype)
        expected = xp.asarray(xp.sin(xx) / xx)
        xp_assert_close(r(xx), expected, atol=1e-15, rtol=1e-7)

    def test_residues(self, xp):
        x = xp.linspace(-1.337, 2, num=537, dtype=xp.float64)
        r = AAA(x, xp.exp(x) / x)
        res = r.residues()[xp.abs(r.poles()) < 1e-8]
        xp_assert_close(res, xp.asarray([1], dtype=res.dtype), atol=1e-15, rtol=1e-7)

        r = AAA(x, (1 + 1j) * scipy.special.gamma(x))
        res = r.residues()[xp.abs(r.poles() + 1) < 1e-8]
        xp_assert_close(res, xp.asarray([-1 - 1j], dtype=res.dtype),
                        atol=1e-15, rtol=1e-7)

    # The following tests are based on:
    # https://github.com/complexvariables/RationalFunctionApproximation.jl/blob/main/test/interval.jl
    @pytest.mark.parametrize("func,atol,rtol", [
        (lambda xp, x: xp.abs(xp.astype(x, xp.complex128) + 0.5 + 0.01j), 5e-13, 1e-7),
        (lambda xp, x: xp.sin(1/(1.05 - x)), 2e-13, 1e-7),
        (lambda xp, x: xp.exp(-1/(x**2)), 3.5e-11, 0),
        (lambda xp, x: xp.exp(-100*x**2), 2e-12, 0),
        (lambda xp, x: xp.exp(-10/(1.2 - x)), 1e-14, 0),
        (lambda xp, x: 1/(1+xp.exp(100*(x + 0.5))), 2e-13, 1e-7),
        (lambda xp, x: xp.abs(x - 0.95), 1e-6, 1e-7),
    ])
    def test_basic_functions(self, func, atol, rtol, xp):
        x = xp.asarray(UNIT_INTERVAL)
        pts = xp.asarray(PTS)
        with np.errstate(divide="ignore"):
            f = func(xp, pts)
        xp_assert_close(AAA(x, func(xp, x))(pts), f, atol=atol, rtol=rtol)

    def test_poles_zeros_residues(self, xp):
        x = xp.asarray(UNIT_INTERVAL)

        def f(z):
            return (z+1) * (z+2) / ((z+3) * (z+4))

        r = AAA(x, f(x))
        actual = xp.sum(r.poles() + r.roots())
        xp_assert_close(actual, xp.asarray(-10, dtype=actual.dtype),
                        atol=1e-12, rtol=1e-7, check_0d=False)

        def f(z):
            return 2/(3 + z) + 5/(xp.astype(z, xp.complex128) - 2j)

        r = AAA(x, f(x))
        actual = xp.prod(r.residues())
        xp_assert_close(actual, xp.asarray(10, dtype=actual.dtype),
                        atol=1e-8, rtol=1e-7, check_0d=False)

        r = AAA(x, xp.sin(10*xp.pi*x))
        actual = xp.sort(xp.abs(r.roots()))[18]
        xp_assert_close(actual, xp.asarray(0.9, dtype=actual.dtype),
                        atol=1e-12, rtol=1e-7, check_0d=False)

        def f(z):
            return (xp.astype(z, xp.complex128) - (3 + 3j))/(z + 2)

        r = AAA(x, f(x))
        actual = r.poles()[0] * r.roots()[0]
        xp_assert_close(actual, xp.asarray(-6-6j, dtype=actual.dtype),
                        atol=1e-12, rtol=1e-7, check_0d=False)

    @pytest.mark.parametrize("func",
                             [lambda xp, z: xp.zeros_like(z), lambda xp, z: z,
                              lambda xp, z: 1j*xp.astype(z, xp.complex128),
                              lambda xp, z: z**2 + z, lambda xp, z: z**3 + z,
                              lambda xp, z: 1/(1.1 + z),
                              lambda xp, z: 1/(1 + 1j*xp.astype(z, xp.complex128)),
                              lambda xp, z: 1/(3 + z + z**2),
                              lambda xp, z: 1/(1.01 + z**3)])
    def test_polynomials_and_reciprocals(self, func, xp):
        x = xp.asarray(UNIT_INTERVAL)
        pts = xp.asarray(PTS)
        xp_assert_close(AAA(x, func(xp, x))(pts), func(xp, pts), atol=2e-13, rtol=1e-7)

    # The following tests are taken from:
    # https://github.com/macd/BaryRational.jl/blob/main/test/test_aaa.jl
    def test_spiral(self, xp):
        z = xp.asarray(np.exp(np.linspace(-0.5, 0.5 + 15j*np.pi, num=1000)))
        r = AAA(z, xp.tan(xp.pi*z/2))
        actual = xp.sort(xp.abs(r.poles()))[:4]
        xp_assert_close(actual, xp.asarray([1, 1, 3, 3], dtype=actual.dtype), rtol=9e-7)

    def test_spiral_cleanup(self, xp):
        z = xp.asarray(np.exp(np.linspace(-0.5, 0.5 + 15j*np.pi, num=1000)))
        f = xp.tan(xp.pi*z/2)
        # here we set `rtol=0` to force froissart doublets, without cleanup there
        # are many spurious poles
        with pytest.warns(RuntimeWarning):
            r = AAA(z, f, rtol=0, max_terms=60, clean_up=False)
        n_spurious = xp.nonzero(xp.abs(r.residues()) < 1e-14)[0].shape[0]
        with pytest.warns(RuntimeWarning):
            assert r.clean_up() >= 1
        # check there are less potentially spurious poles than before
        assert xp.nonzero(xp.abs(r.residues()) < 1e-14)[0].shape[0] < n_spurious
        # check accuracy
        xp_assert_close(r(z), f, atol=6e-12, rtol=3e-12)

    def test_diag_scaling(self, xp):
        # fails without diag scaling
        z = 10.0 ** xp.linspace(-15, 0, 300, dtype=xp.float64)
        f = xp.sqrt(z)
        r = AAA(z, f)

        zz = 10.0 ** xp.linspace(-15, 0, 500, dtype=xp.float64)
        xp_assert_close(r(zz), xp.sqrt(zz), rtol=1e-5)


class BatchFloaterHormann:
    # FloaterHormann class with reference batch behaviour
    def __init__(self, x, y, axis):
        y = np.moveaxis(y, axis, -1)
        self._batch_shape = y.shape[:-1]
        self._interps = [FloaterHormannInterpolator(x, yi)
                         for yi in y.reshape(-1, y.shape[-1])]
        self._axis = axis

    def __call__(self, x):
        y = [interp(x) for interp in self._interps]
        y = np.reshape(y, self._batch_shape + x.shape)
        return np.moveaxis(y, -1, self._axis) if x.shape else y


@make_xp_test_case(FloaterHormannInterpolator)
class TestFloaterHormann:
    def runge(self, z):
        return 1/(1 + z**2)

    def test_iv(self, xp):
        x = xp.asarray([0])
        y = xp.asarray([0])
        with pytest.raises(ValueError, match="`x`"):
            FloaterHormannInterpolator(xp.reshape(x, (1, 1)), y, d=0)
        with pytest.raises(ValueError, match="`y`"):
            FloaterHormannInterpolator(x, xp.reshape(y, ()), d=0)
        with pytest.raises(ValueError, match="`x` be of size 2 but got size 1."):
            FloaterHormannInterpolator(x, xp.asarray([[1, 1], [1, 1]]), d=0)
        with pytest.raises(ValueError, match="finite"):
            FloaterHormannInterpolator(xp.asarray([xp.inf], dtype=xp.float64), y, d=0)
        with pytest.raises(ValueError, match="`d`"):
            FloaterHormannInterpolator(x, y, d=-1)
        with pytest.raises(ValueError, match="`d`"):
            FloaterHormannInterpolator(x, y, d=10)
        with pytest.raises(TypeError):
            FloaterHormannInterpolator(x, y, d=0.0)

    # reference values from Floater and Hormann 2007 page 8.
    @pytest.mark.parametrize("d,expected", [
        (0, [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
        (1, [1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1]),
        (2, [1, 3, 4, 4, 4, 4, 4, 4, 4, 3, 1]),
        (3, [1, 4, 7, 8, 8, 8, 8, 8, 7, 4, 1]),
        (4, [1, 5, 11, 15, 16, 16, 16, 15, 11, 5, 1])
    ])
    def test_uniform_grid(self, d, expected, xp):
        # Check against explicit results on a uniform grid
        x = xp.arange(11, dtype=xp.float64)
        r = FloaterHormannInterpolator(x, xp.zeros_like(x), d=d)
        scale = xp.asarray([(-1)**(k + d) * factorial(d) for k in range(x.shape[0])],
                           dtype=xp.float64)
        xp_assert_close(r.weights * scale, xp.asarray(expected, dtype=xp.float64),
                        rtol=1e-15, atol=1e-15)

    @pytest.mark.parametrize("d", range(10))
    def test_runge(self, d, xp):
        x = xp.linspace(0, 1, 51, dtype=xp.float64)
        rng = np.random.default_rng(802754237598370893)
        xx = xp.asarray(rng.uniform(0, 1, size=1000))
        y = self.runge(x)
        h = 1 / (x.shape[0] - 1)

        r = FloaterHormannInterpolator(x, y, d=d)

        tol = 10*h**(d+1)
        xp_assert_close(r(xx), self.runge(xx), atol=1e-10, rtol=tol)
        # check interpolation property
        xp_assert_equal(r(x), y)

    def test_infinite_eval(self, xp):
        x = xp.asarray([0., 1., 2.], dtype=xp.float64)
        y = xp.asarray([2., 3., 6.], dtype=xp.float64)
        r = FloaterHormannInterpolator(x, y, d=0)

        xx = xp.asarray([-xp.inf, xp.inf], dtype=xp.float64)
        xp_assert_equal(r(xx), xp.asarray([5., 5.], dtype=xp.float64))

    def test_complex(self, xp):
        x = xp.astype(xp.linspace(-1, 1, 50, dtype=xp.float64), xp.complex128)
        z = x + x*1j
        r = FloaterHormannInterpolator(z, xp.sin(z), d=12)
        xx = xp.astype(xp.linspace(-1, 1, 1000, dtype=xp.float64), xp.complex128)
        zz = xx + xx*1j
        xp_assert_close(r(zz), xp.sin(zz), rtol=1e-12)

    def test_polyinterp(self, xp):
        # check that when d=n-1 FH gives a polynomial interpolant
        x = np.linspace(0, 1, 11)
        xx = np.linspace(0, 1, 1001)
        y = np.sin(x)
        expected = BarycentricInterpolator(x, y)(xx)
        r = FloaterHormannInterpolator(xp.asarray(x), xp.asarray(y), d=x.size-1)
        xp_assert_close(r(xp.asarray(xx)), xp.asarray(expected), rtol=1e-12, atol=1e-12)

    @pytest.mark.parametrize("y_shape", [(2,), (2, 3, 1), (1, 5, 6, 4)])
    @pytest.mark.parametrize("xx_shape", [(100,), (10, 10)])
    def test_trailing_dim(self, y_shape, xx_shape, xp):
        x = xp.linspace(0, 1, 50, dtype=xp.float64)
        trailing = (1,) * len(y_shape)
        y = xp.broadcast_to(
            xp.reshape(xp.sin(x), x.shape + trailing), x.shape + y_shape
        )

        r = FloaterHormannInterpolator(x, y)

        rng = np.random.default_rng(897138947238097528091759187597)
        xx = xp.asarray(rng.random(xx_shape))
        yy = xp.broadcast_to(
            xp.reshape(xp.sin(xx), xx.shape + trailing), xx.shape + y_shape
        )
        xp_assert_close(r(xx), yy, rtol=1e-6)

    @make_xp_test_case((FloaterHormannInterpolator, "roots"))
    def test_zeros(self, xp):
        x = xp.linspace(0, 10, 100, dtype=xp.float64)
        r = FloaterHormannInterpolator(x, xp.sin(xp.pi*x))

        roots = r.roots()
        expected = xp.astype(xp.arange(11, dtype=xp.float64), xp.complex128)
        err = xp.min(xp.abs(roots[:, None] - expected[None, :]), axis=0)
        xp_assert_less(err, xp.full_like(err, 1e-5))

    @make_xp_test_case((FloaterHormannInterpolator, "poles"))
    def test_no_poles(self, xp):
        x = xp.linspace(-1, 1, 50, dtype=xp.float64)
        r = FloaterHormannInterpolator(x, 1/x**2)
        p = r.poles()
        real = xp.real(p)
        mask = (real >= -1) & (real <= 1) & (xp.abs(xp.imag(p)) < 1.e-12)
        assert not xp.any(mask)

    @pytest.mark.parametrize('eval_shape', [(), (1,), (3,)])
    @pytest.mark.parametrize('axis', [-1, 0, 1])
    def test_batch(self, eval_shape, axis, xp):
        rng = np.random.default_rng(4329872134985134)
        n = 10
        shape = (2, 3, 4, n)
        domain = (0, 10)

        x = np.linspace(*domain, n)
        y = np.moveaxis(rng.random(shape), -1, axis)

        res = FloaterHormannInterpolator(xp.asarray(x), xp.asarray(y), axis=axis)
        ref = BatchFloaterHormann(x, y, axis=axis)

        xx = rng.uniform(*domain, size=eval_shape)
        xp_assert_close(res(xp.asarray(xx)), xp.asarray(ref(xx)), rtol=1e-7)

    @make_xp_test_case(
        (FloaterHormannInterpolator, "roots"), (FloaterHormannInterpolator, "residues")
    )
    def test_batch_roots_residues(self, xp):
        x = xp.linspace(0, 1, 10, dtype=xp.float64)
        y = xp.stack((x, x**2), axis=-1)
        r = FloaterHormannInterpolator(x, y)
        pytest.raises(NotImplementedError, r.roots)
        pytest.raises(NotImplementedError, r.residues)


@pytest.mark.parametrize("cls", [
    make_xp_pytest_param(AAA),
    make_xp_pytest_param(FloaterHormannInterpolator),
])
@pytest.mark.usefixtures("skip_unpickleable_xp")
def test_pickle_barycentric_rational(cls, xp):
    x = xp.linspace(0., 1., 6, dtype=xp.float64)
    interpolator = cls(x, x**2)
    interpolator.extra = ("interpolator", 1)
    restored = pickle.loads(pickle.dumps(interpolator))
    assert type(restored) is cls
    assert restored.extra == interpolator.extra
    assert restored._device == interpolator._device
    xp_assert_close(restored(x), interpolator(x))


def test_pickle_legacy_aaa_state():
    x = np.linspace(0., 1., 6)
    interp = AAA(x, x**2)
    # Before Array API support AAA stored its axis, shape, arrays and caches.
    fields = ("_shape", "_points", "_values", "errors", "_support_points",
              "_support_values", "weights", "_poles", "_residues", "_roots")
    restored = AAA.__new__(AAA)
    restored.__setstate__({k: getattr(interp, k) for k in fields})
    xp_assert_close(restored(x), x**2, atol=1e-14)

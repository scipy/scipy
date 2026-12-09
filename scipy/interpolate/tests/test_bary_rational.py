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

import numpy as np
from numpy.testing import assert_allclose, assert_equal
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


@pytest.mark.parametrize("method", [make_xp_pytest_param(AAA),
                                    make_xp_pytest_param(FloaterHormannInterpolator)])
@pytest.mark.parametrize("dtype", ["float32", "float64", "complex64", "complex128"])
def test_dtype_preservation(method, dtype, xp):
    dtype = getattr(xp, dtype)
    rtol = xp.finfo(dtype).eps ** 0.75 * 100
    if method is FloaterHormannInterpolator:
        rtol *= 100
    rng = np.random.default_rng(59846294526092468)

    z = xp.linspace(-1, 1, num=50, dtype=dtype)
    r = method(z, xp.sin(z))

    z2 = xp.asarray(rng.uniform(-1, 1, size=100), dtype=dtype)
    xp_assert_close(r(z2), xp.sin(z2), rtol=rtol)
    assert r(z2).dtype == dtype

    if method is AAA:
        assert r.support_points.dtype == dtype
        assert r.support_values.dtype == dtype
        assert r.errors.dtype == z.real.dtype
    if is_numpy(xp):
        assert r.weights.dtype == dtype
        assert r.poles().dtype == np.result_type(dtype, 1j)
        assert r.residues().dtype == np.result_type(dtype, 1j)
        assert r.roots().dtype == np.result_type(dtype, 1j)


@pytest.mark.parametrize("method", [make_xp_pytest_param(AAA),
                                    make_xp_pytest_param(FloaterHormannInterpolator)])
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


class TestAAA:
    def test_input_validation(self):
        with pytest.raises(ValueError, match="`x` be of size 2 but got size 1."):
            AAA([0], [1, 1])
        with pytest.raises(ValueError, match="1-D"):
            AAA([[0], [0]], [[1], [1]])
        with pytest.raises(ValueError, match="finite"):
            AAA([np.inf], [1])
        with pytest.raises(TypeError):
            AAA([1], [1], max_terms=1.0)
        with pytest.raises(ValueError, match="greater"):
            AAA([1], [1], max_terms=-1)

    def test_convergence_error(self):
        with pytest.warns(RuntimeWarning, match="AAA failed"):
            AAA(UNIT_INTERVAL, np.exp(UNIT_INTERVAL),  max_terms=1)

    def test_output_iteration(self):
        x = UNIT_INTERVAL
        f = np.abs(x)
        with pytest.warns(RuntimeWarning, match="AAA failed"):
            final = AAA(x, f, max_terms=4, clean_up=False)
        with pytest.warns(RuntimeWarning, match="AAA failed"):
            best = AAA(x, f, max_terms=4, clean_up=False, return_best=True)

        assert_equal(best.errors, final.errors)
        assert_equal(final.support_points.size, 4)
        assert_equal(best.support_points.size, np.argmin(final.errors) + 1)
        final_error = np.max(np.abs(f - final(x)))
        best_error = np.max(np.abs(f - best(x)))
        assert_allclose(final_error, final.errors[-1])
        assert_allclose(best_error, np.min(final.errors))
        assert best_error < final_error

    def test_constant_function(self):
        z = np.linspace(1, 5, 5)
        f = np.array([0, 0, 0, 0, 1])
        r = AAA(z, f)
        assert_equal(np.sort(r.support_points), z)
        assert_equal(np.sort(r.support_values), f)

    # The following tests are based on:
    # https://github.com/chebfun/chebfun/blob/master/tests/chebfun/test_aaa.m
    def test_exp(self):
        f = np.exp(UNIT_INTERVAL)
        r = AAA(UNIT_INTERVAL, f)

        assert_allclose(r(UNIT_INTERVAL), f, atol=TOL)
        assert_equal(r(np.nan), np.nan)
        assert np.isfinite(r(np.inf))

        m1 = r.support_points.size
        r = AAA(UNIT_INTERVAL, f, rtol=1e-3)
        assert r.support_points.size < m1

    def test_tan(self):
        f = np.tan(np.pi * UNIT_INTERVAL)
        r = AAA(UNIT_INTERVAL, f)

        assert_allclose(r(UNIT_INTERVAL), f, atol=10 * TOL, rtol=1.4e-7)
        assert_allclose(np.min(np.abs(r.roots())), 0, atol=3e-10)
        assert_allclose(np.min(np.abs(r.poles() - 0.5)), 0, atol=TOL)
        # Test for spurious poles (poles with tiny residue are likely spurious)
        assert np.min(np.abs(r.residues())) > 1e-13

    def test_short_cases(self):
        # Computed using Chebfun:
        # >> format long
        # >> [r, pol, res, zer, zj, fj, wj, errvec] = aaa([1 2], [0 1])
        z = np.array([0, 1])
        f = np.array([1, 2])
        r = AAA(z, f, rtol=1e-13)
        assert_allclose(r(z), f, atol=TOL)
        assert_allclose(r.poles(), 0.5)
        assert_allclose(r.residues(), 0.25)
        assert_allclose(r.roots(), 1/3)
        assert_equal(r.support_points, z)
        assert_equal(r.support_values, f)
        assert_allclose(r.weights, [0.707106781186547, 0.707106781186547])
        assert_equal(r.errors, [1, 0])

        # >> format long
        # >> [r, pol, res, zer, zj, fj, wj, errvec] = aaa([1 0 0], [0 1 2])
        z = np.array([0, 1, 2])
        f = np.array([1, 0, 0])
        r = AAA(z, f, rtol=1e-13)
        assert_allclose(r(z), f, atol=TOL)
        assert_allclose(np.sort(r.poles()),
                        np.sort([1.577350269189626, 0.422649730810374]))
        assert_allclose(np.sort(r.residues()),
                        np.sort([-0.070441621801729, -0.262891711531604]))
        assert_allclose(np.sort(r.roots()), np.sort([2, 1]))
        assert_equal(r.support_points, z)
        assert_equal(r.support_values, f)
        assert_allclose(r.weights, [0.577350269189626, 0.577350269189626,
                                    0.577350269189626])
        assert_equal(r.errors, [1, 1, 0])

    def test_scale_invariance(self):
        z = np.linspace(0.3, 1.5)
        f = np.exp(z) / (1 + 1j)
        r1 = AAA(z, f)
        r2 = AAA(z, (2**311 * f).astype(np.complex128))
        r3 = AAA(z, (2**-311 * f).astype(np.complex128))
        assert_equal(r1(0.2j), 2**-311 * r2(0.2j))
        assert_equal(r1(1.4), 2**311 * r3(1.4))

    def test_log_func(self):
        rng = np.random.default_rng(1749382759832758297)
        z = rng.standard_normal(10000) + 3j * rng.standard_normal(10000)

        def f(z):
            return np.log(5 - z) / (1 + z**2)

        r = AAA(z, f(z))
        assert_allclose(r(0), f(0), atol=TOL)

    def test_infinite_data(self):
        z = np.linspace(-1, 1)
        r = AAA(z, scipy.special.gamma(z))
        assert_allclose(r(0.63), scipy.special.gamma(0.63), atol=1e-15)

    def test_nan(self):
        x = np.linspace(0, 20)
        with np.errstate(invalid="ignore"):
            f = np.sin(x) / x
        r = AAA(x, f)
        assert_allclose(r(2), np.sin(2) / 2, atol=1e-15)

    def test_residues(self):
        x = np.linspace(-1.337, 2, num=537)
        r = AAA(x, np.exp(x) / x)
        ii = np.flatnonzero(np.abs(r.poles()) < 1e-8)
        assert_allclose(r.residues()[ii], 1, atol=1e-15)

        r = AAA(x, (1 + 1j) * scipy.special.gamma(x))
        ii = np.flatnonzero(abs(r.poles() - (-1)) < 1e-8)
        assert_allclose(r.residues()[ii], -1 - 1j, atol=1e-15)

    # The following tests are based on:
    # https://github.com/complexvariables/RationalFunctionApproximation.jl/blob/main/test/interval.jl
    @pytest.mark.parametrize("func,atol,rtol",
                             [(lambda x: np.abs(x + 0.5 + 0.01j), 5e-13, 1e-7),
                              (lambda x: np.sin(1/(1.05 - x)), 2e-13, 1e-7),
                              (lambda x: np.exp(-1/(x**2)), 3.5e-11, 0),
                              (lambda x: np.exp(-100*x**2), 2e-12, 0),
                              (lambda x: np.exp(-10/(1.2 - x)), 1e-14, 0),
                              (lambda x: 1/(1+np.exp(100*(x + 0.5))), 2e-13, 1e-7),
                              (lambda x: np.abs(x - 0.95), 1e-6, 1e-7)])
    def test_basic_functions(self, func, atol, rtol):
        with np.errstate(divide="ignore"):
            f = func(PTS)
        assert_allclose(AAA(UNIT_INTERVAL, func(UNIT_INTERVAL))(PTS),
                        f, atol=atol, rtol=rtol)

    def test_poles_zeros_residues(self):
        def f(z):
            return (z+1) * (z+2) / ((z+3) * (z+4))
        r = AAA(UNIT_INTERVAL, f(UNIT_INTERVAL))
        assert_allclose(np.sum(r.poles() + r.roots()), -10, atol=1e-12)

        def f(z):
            return 2/(3 + z) + 5/(z - 2j)
        r = AAA(UNIT_INTERVAL, f(UNIT_INTERVAL))
        assert_allclose(r.residues().prod(), 10, atol=1e-8)

        r = AAA(UNIT_INTERVAL, np.sin(10*np.pi*UNIT_INTERVAL))
        assert_allclose(np.sort(np.abs(r.roots()))[18], 0.9, atol=1e-12)

        def f(z):
            return (z - (3 + 3j))/(z + 2)
        r = AAA(UNIT_INTERVAL, f(UNIT_INTERVAL))
        assert_allclose(r.poles()[0]*r.roots()[0],  -6-6j, atol=1e-12)

    @pytest.mark.parametrize("func",
                             [lambda z: np.zeros_like(z), lambda z: z, lambda z: 1j*z,
                              lambda z: z**2 + z, lambda z: z**3 + z,
                              lambda z: 1/(1.1 + z), lambda z: 1/(1 + 1j*z),
                              lambda z: 1/(3 + z + z**2), lambda z: 1/(1.01 + z**3)])
    def test_polynomials_and_reciprocals(self, func):
        assert_allclose(AAA(UNIT_INTERVAL, func(UNIT_INTERVAL))(PTS),
                        func(PTS), atol=2e-13)

    # The following tests are taken from:
    # https://github.com/macd/BaryRational.jl/blob/main/test/test_aaa.jl
    def test_spiral(self):
        z = np.exp(np.linspace(-0.5, 0.5 + 15j*np.pi, num=1000))
        r = AAA(z, np.tan(np.pi*z/2))
        assert_allclose(np.sort(np.abs(r.poles()))[:4], [1, 1, 3, 3], rtol=9e-7)

    def test_spiral_cleanup(self):
        z = np.exp(np.linspace(-0.5, 0.5 + 15j*np.pi, num=1000))
        # here we set `rtol=0` to force froissart doublets, without cleanup there
        # are many spurious poles
        with pytest.warns(RuntimeWarning):
            r = AAA(z, np.tan(np.pi*z/2), rtol=0, max_terms=60, clean_up=False)
        n_spurious = np.sum(np.abs(r.residues()) < 1e-14)
        with pytest.warns(RuntimeWarning):
            assert r.clean_up() >= 1
        # check there are less potentially spurious poles than before
        assert np.sum(np.abs(r.residues()) < 1e-14) < n_spurious
        # check accuracy
        assert_allclose(r(z), np.tan(np.pi*z/2), atol=6e-12, rtol=3e-12)

    def test_diag_scaling(self):
        # fails without diag scaling
        z = np.logspace(-15, 0, 300)
        f = np.sqrt(z)
        r = AAA(z, f)

        zz = np.logspace(-15, 0, 500)
        assert_allclose(r(zz), np.sqrt(zz), rtol=1e-5)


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

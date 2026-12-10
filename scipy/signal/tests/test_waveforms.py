import math
import numpy as np
import pytest
from pytest import raises as assert_raises

from scipy._external import array_api_extra as xpx
from scipy._lib._array_api import (
    xp_assert_less, xp_assert_equal, xp_copy_to_numpy,
    make_xp_test_case
)
from scipy._lib._array_api_no_0d import xp_assert_close

import scipy.signal._waveforms as waveforms
from scipy.signal import chirp, gausspulse, square, sawtooth, unit_impulse  # type:ignore[attr-defined]


# These chirp_* functions are the instantaneous frequencies of the signals
# returned by chirp().

def chirp_linear(t, f0, f1, t1):
    f = f0 + (f1 - f0) * t / t1
    return f


def chirp_quadratic(t, f0, f1, t1, vertex_zero=True):
    if vertex_zero:
        f = f0 + (f1 - f0) * t**2 / t1**2
    else:
        f = f1 - (f1 - f0) * (t1 - t)**2 / t1**2
    return f


def chirp_geometric(t, f0, f1, t1):
    f = f0 * (f1/f0)**(t/t1)
    return f


def chirp_hyperbolic(t, f0, f1, t1):
    f = f0*f1*t1 / ((f0 - f1)*t + f1*t1)
    return f


def compute_frequency(t, theta):
    """
    Compute theta'(t)/(2*pi), where theta'(t) is the derivative of theta(t).
    """
    # Assume that t is uniformly spaced.
    dt = t[1] - t[0]
    f = (theta[1:] - theta[:-1])/(2*math.pi) / dt
    tf = 0.5*(t[1:] + t[:-1])
    return tf, f


@make_xp_test_case(chirp)
class TestChirp:

    @pytest.mark.parametrize("t_dtype", ["float32", "float64"])
    def test_dtype(self, t_dtype, xp):
        t_dtype = getattr(xp, t_dtype)
        t = xp.linspace(0, 1, 10, dtype=t_dtype)
        y = chirp(t, f0=1.0, t1=1.0, f1=2.0)
        assert y.dtype == t_dtype

    def test_linear_at_zero(self, xp):
        w = chirp(t=xp.zeros(1), f0=1.0, f1=2.0, t1=1.0, method='linear')
        xp_assert_close(w, xp.ones_like(w))

    def test_linear_freq_01(self, xp):
        method = 'linear'
        f0 = 1.0
        f1 = 2.0
        t1 = 1.0
        t = xp.linspace(0, t1, 100, dtype=xp.float64)
        phase = waveforms._chirp_phase(t, f0, t1, f1, method)
        tf, f = compute_frequency(t, phase)
        expected = chirp_linear(tf, f0, f1, t1)
        xp_assert_close(f, expected, rtol=0, atol=1e-6)

    def test_linear_freq_02(self, xp):
        method = 'linear'
        f0 = 200.0
        f1 = 100.0
        t1 = 10.0
        t = xp.linspace(0, t1, 100, dtype=xp.float64)
        phase = waveforms._chirp_phase(t, f0, t1, f1, method)
        tf, f = compute_frequency(t, phase)
        expected = chirp_linear(tf, f0, f1, t1)
        xp_assert_close(f, expected, rtol=0, atol=1e-6)

    @pytest.mark.skip_xp_backends(
        "cupy", reason="cupyx.scipy.signal.chirp does not have `complex` argument"
    )
    def test_linear_complex_power(self, xp):
        method = 'linear'
        f0 = 1.0
        f1 = 2.0
        t1 = 1.0
        t = xp.linspace(0, t1, 100, dtype=xp.float64)
        w_real = chirp(t, f0, t1, f1, method, complex=False)
        w_complex = chirp(t, f0, t1, f1, method, complex=True)
        w_pwr_r = xp.var(w_real)
        w_pwr_c = xp.var(xp.real(w_complex))

        # Making sure that power of the real part is not affected with
        # complex conversion operation
        err = xp.asarray(w_pwr_r - w_pwr_c)

        xp_assert_less(err, xp.asarray(1e-6, dtype=err.dtype))

    @pytest.mark.skip_xp_backends(
        "cupy", reason="cupyx.scipy.signal.chirp does not have `complex` argument"
    )
    def test_linear_complex_at_zero(self, xp):
        w = chirp(t=xp.zeros(1), f0=-10.0, f1=1.0, t1=1.0, method='linear',
                  complex=True)
        xp_assert_close(w, xp.ones_like(w), check_0d=False)

    def test_quadratic_at_zero(self, xp):
        w = chirp(t=xp.zeros(1), f0=1.0, f1=2.0, t1=1.0, method='quadratic')
        xp_assert_close(w, xp.ones_like(w), check_0d=False)

    def test_quadratic_at_zero2(self, xp):
        w = chirp(t=xp.zeros(1), f0=1.0, f1=2.0, t1=1.0, method='quadratic',
                  vertex_zero=False)
        xp_assert_close(w, xp.ones_like(w), check_0d=False)

    @pytest.mark.skip_xp_backends(
        "cupy", reason="cupyx.scipy.signal.chirp does not have `complex` argument"
    )
    def test_quadratic_complex_at_zero(self, xp):
        w = chirp(t=xp.zeros(1), f0=-1.0, f1=2.0, t1=1.0, method='quadratic',
                  complex=True)
        xp_assert_close(w, xp.ones_like(w))

    def test_quadratic_freq_01(self, xp):
        method = 'quadratic'
        f0 = 1.0
        f1 = 2.0
        t1 = 1.0
        t = xp.linspace(0, t1, 2000, dtype=xp.float64)
        phase = waveforms._chirp_phase(t, f0, t1, f1, method)
        tf, f = compute_frequency(t, phase)
        expected = chirp_quadratic(tf, f0, f1, t1)
        xp_assert_close(f, expected, rtol=0, atol=1e-6)

    def test_quadratic_freq_02(self, xp):
        method = 'quadratic'
        f0 = 20.0
        f1 = 10.0
        t1 = 10.0
        t = xp.linspace(0, t1, 2000, dtype=xp.float64)
        phase = waveforms._chirp_phase(t, f0, t1, f1, method)
        tf, f = compute_frequency(t, phase)
        expected = chirp_quadratic(tf, f0, f1, t1)
        xp_assert_close(f, expected, rtol=0, atol=1e-6)

    def test_logarithmic_at_zero(self, xp):
        w = chirp(t=xp.zeros(1), f0=1.0, f1=2.0, t1=1.0, method='logarithmic')
        xp_assert_close(w, xp.ones_like(w))

    def test_logarithmic_freq_01(self, xp):
        method = 'logarithmic'
        f0 = 1.0
        f1 = 2.0
        t1 = 1.0
        t = xp.linspace(0, t1, 10000, dtype=xp.float64)
        phase = waveforms._chirp_phase(t, f0, t1, f1, method)
        tf, f = compute_frequency(t, phase)
        expected = chirp_geometric(tf, f0, f1, t1)
        xp_assert_close(f, expected, rtol=0, atol=1e-6)

    def test_logarithmic_freq_02(self, xp):
        method = 'logarithmic'
        f0 = 200.0
        f1 = 100.0
        t1 = 10.0
        t = xp.linspace(0, t1, 10000, dtype=xp.float64)
        phase = waveforms._chirp_phase(t, f0, t1, f1, method)
        tf, f = compute_frequency(t, phase)
        expected = chirp_geometric(tf, f0, f1, t1)
        xp_assert_close(f, expected, rtol=0, atol=1e-6)

    def test_logarithmic_freq_03(self, xp):
        method = 'logarithmic'
        f0 = 100.0
        f1 = 100.0
        t1 = 10.0
        t = xp.linspace(0, t1, 10000, dtype=xp.float64)
        phase = waveforms._chirp_phase(t, f0, t1, f1, method)
        tf, f = compute_frequency(t, phase)
        expected = chirp_geometric(tf, f0, f1, t1)
        xp_assert_close(f, expected, rtol=0, atol=1e-6)

    def test_hyperbolic_at_zero(self, xp):
        w = chirp(t=xp.zeros(1), f0=10.0, f1=1.0, t1=1.0,
                  method='hyperbolic')
        xp_assert_close(w, xp.ones_like(w))

    def test_hyperbolic_freq_01(self, xp):
        method = 'hyperbolic'
        t1 = 1.0
        t = xp.linspace(0, t1, 10000, dtype=xp.float64)
        #           f0     f1
        cases = [[10.0, 1.0],
                 [1.0, 10.0],
                 [-10.0, -1.0],
                 [-1.0, -10.0]]
        for f0, f1 in cases:
            phase = waveforms._chirp_phase(t, f0, t1, f1, method)
            tf, f = compute_frequency(t, phase)
            expected = chirp_hyperbolic(tf, f0, f1, t1)
            xp_assert_close(f, expected, atol=1e-7)

    def test_hyperbolic_zero_freq(self, xp):
        # f0=0 or f1=0 must raise a ValueError.
        method = 'hyperbolic'
        t1 = 1.0
        t = xp.linspace(0, t1, 5, dtype=xp.float64)
        assert_raises(ValueError, chirp, t, 0, t1, 1, method)
        assert_raises(ValueError, chirp, t, 1, t1, 0, method)

    def test_unknown_method(self, xp):
        method = "foo"
        f0 = 10.0
        f1 = 20.0
        t1 = 1.0
        t = xp.linspace(0, t1, 10, dtype=xp.float64)
        assert_raises(ValueError, chirp, t, f0, t1, f1, method)

    def test_integer_t1(self, xp):
        f0 = 10.0
        f1 = 20.0
        t = xp.linspace(-1, 1, 11, dtype=xp.float64)
        t1 = 3.0
        float_result = chirp(t, f0, t1, f1)
        t1 = 3
        int_result = chirp(t, f0, t1, f1)
        err_msg = "Integer input 't1=3' gives wrong result"
        xp_assert_equal(int_result, float_result, err_msg=err_msg)

    def test_integer_f0(self, xp):
        f1 = 20.0
        t1 = 3.0
        t = xp.linspace(-1, 1, 11, dtype=xp.float64)
        f0 = 10.0
        float_result = chirp(t, f0, t1, f1)
        f0 = 10
        int_result = chirp(t, f0, t1, f1)
        err_msg = "Integer input 'f0=10' gives wrong result"
        xp_assert_equal(int_result, float_result, err_msg=err_msg)

    def test_integer_f1(self, xp):
        f0 = 10.0
        t1 = 3.0
        t = xp.linspace(-1, 1, 11, dtype=xp.float64)
        f1 = 20.0
        float_result = chirp(t, f0, t1, f1)
        f1 = 20
        int_result = chirp(t, f0, t1, f1)
        err_msg = "Integer input 'f1=20' gives wrong result"
        xp_assert_equal(int_result, float_result, err_msg=err_msg)

    def test_integer_all(self, xp):
        f0 = 10
        t1 = 3
        f1 = 20
        t = xp.linspace(-1, 1, 11, dtype=xp.float64)
        float_result = chirp(t, float(f0), float(t1), float(f1))
        int_result = chirp(t, f0, t1, f1)
        err_msg = "Integer input 'f0=10, t1=3, f1=20' gives wrong result"
        xp_assert_equal(int_result, float_result, err_msg=err_msg)


class TestSweepPoly:

    def test_sweep_poly_quad1(self):
        p = np.poly1d([1.0, 0.0, 1.0])
        t = np.linspace(0, 3.0, 10000)
        phase = waveforms._sweep_poly_phase(t, p)
        tf, f = compute_frequency(t, phase)
        expected = p(tf)
        abserr = np.max(np.abs(f - expected))
        assert abserr < 1e-6

    def test_sweep_poly_const(self):
        p = np.poly1d(2.0)
        t = np.linspace(0, 3.0, 10000)
        phase = waveforms._sweep_poly_phase(t, p)
        tf, f = compute_frequency(t, phase)
        expected = p(tf)
        abserr = np.max(np.abs(f - expected))
        assert abserr < 1e-6

    def test_sweep_poly_linear(self):
        p = np.poly1d([-1.0, 10.0])
        t = np.linspace(0, 3.0, 10000)
        phase = waveforms._sweep_poly_phase(t, p)
        tf, f = compute_frequency(t, phase)
        expected = p(tf)
        abserr = np.max(np.abs(f - expected))
        assert abserr < 1e-6

    def test_sweep_poly_quad2(self):
        p = np.poly1d([1.0, 0.0, -2.0])
        t = np.linspace(0, 3.0, 10000)
        phase = waveforms._sweep_poly_phase(t, p)
        tf, f = compute_frequency(t, phase)
        expected = p(tf)
        abserr = np.max(np.abs(f - expected))
        assert abserr < 1e-6

    def test_sweep_poly_cubic(self):
        p = np.poly1d([2.0, 1.0, 0.0, -2.0])
        t = np.linspace(0, 2.0, 10000)
        phase = waveforms._sweep_poly_phase(t, p)
        tf, f = compute_frequency(t, phase)
        expected = p(tf)
        abserr = np.max(np.abs(f - expected))
        assert abserr < 1e-6

    def test_sweep_poly_cubic2(self):
        """Use an array of coefficients instead of a poly1d."""
        p = np.array([2.0, 1.0, 0.0, -2.0])
        t = np.linspace(0, 2.0, 10000)
        phase = waveforms._sweep_poly_phase(t, p)
        tf, f = compute_frequency(t, phase)
        expected = np.poly1d(p)(tf)
        abserr = np.max(np.abs(f - expected))
        assert abserr < 1e-6

    def test_sweep_poly_cubic3(self):
        """Use a list of coefficients instead of a poly1d."""
        p = [2.0, 1.0, 0.0, -2.0]
        t = np.linspace(0, 2.0, 10000)
        phase = waveforms._sweep_poly_phase(t, p)
        tf, f = compute_frequency(t, phase)
        expected = np.poly1d(p)(tf)
        abserr = np.max(np.abs(f - expected))
        assert abserr < 1e-6


@make_xp_test_case(gausspulse)
class TestGaussPulse:

    def test_integer_fc(self):
        float_result = gausspulse('cutoff', fc=1000.0)
        int_result = gausspulse('cutoff', fc=1000)
        err_msg = "Integer input 'fc=1000' gives wrong result"
        xp_assert_equal(int_result, float_result, err_msg=err_msg)

    def test_integer_bw(self):
        float_result = gausspulse('cutoff', bw=1.0)
        int_result = gausspulse('cutoff', bw=1)
        err_msg = "Integer input 'bw=1' gives wrong result"
        xp_assert_equal(int_result, float_result, err_msg=err_msg)

    def test_integer_bwr(self):
        float_result = gausspulse('cutoff', bwr=-6.0)
        int_result = gausspulse('cutoff', bwr=-6)
        err_msg = "Integer input 'bwr=-6' gives wrong result"
        xp_assert_equal(int_result, float_result, err_msg=err_msg)

    def test_integer_tpr(self):
        float_result = gausspulse('cutoff', tpr=-60.0)
        int_result = gausspulse('cutoff', tpr=-60)
        err_msg = "Integer input 'tpr=-60' gives wrong result"
        xp_assert_equal(int_result, float_result, err_msg=err_msg)

    @pytest.mark.parametrize("t_dtype", ["float32", "float64"])
    def test_dtype(self, t_dtype, xp):
        t_dtype = getattr(xp, t_dtype)
        t = xp.linspace(-1, 1, 11, dtype=t_dtype)
        y = gausspulse(t, fc=5)
        assert y.dtype == t_dtype

    @pytest.mark.parametrize("retquad, retenv, n_outputs", [
        (False, False, 1),
        (False, True, 2),
        (True, False, 2),
        (True, True, 3),
    ])
    def test_output_shapes(self, retquad, retenv, n_outputs, xp):
        t = xp.linspace(-1, 1, 11)
        y = gausspulse(t, fc=5, retquad=retquad, retenv=retenv)

        ys = (y,) if n_outputs == 1 else y
        assert len(ys) == n_outputs
        for yi in ys:
            assert yi.shape == t.shape

    def test_scalar_array_input(self, xp):
        # NumPy returns a scalar; other backends return a 0-D array.
        from scipy._lib._array_api_no_0d import xp_assert_close as xp_assert_close_no_0d
        t = xp.asarray(0.0)
        y = gausspulse(t, fc=5)
        xp_assert_close_no_0d(y, xp.asarray(1.0))

    def test_known_values(self, xp):
        t = xp.asarray([0.0, 0.25, 0.5], dtype=xp.float64)
        actual = gausspulse(t, fc=5, retquad=True, retenv=True)
        # For default bw=0.5 and bwr=-6:
        # yenv = exp(-a*t**2), yI = yenv*cos(2*pi*fc*t),
        # yQ = yenv*sin(2*pi*fc*t), a = -(pi*fc*bw)**2/(4*log(10**(bwr/20))).
        expected = [
            xp.asarray([1.0, 0.0, -0.0037682711177376835], dtype=xp.float64),
            xp.asarray([0.0, 0.24776247887933997, 0.0], dtype=xp.float64),
            xp.asarray([1.0, 0.24776247887933997, 0.0037682711177376835],
                       dtype=xp.float64),
        ]
        for actual_i, expected_i in zip(actual, expected):
            xp_assert_close(actual_i, expected_i, atol=1e-15)

@make_xp_test_case(unit_impulse)
class TestUnitImpulse:

    def test_no_index(self, xp):
        xp_assert_equal(unit_impulse(7, xp=xp),
                        xp.asarray([1.0, 0, 0, 0, 0, 0, 0]))
        xp_assert_equal(unit_impulse((3, 3), xp=xp),
                        xp.asarray([[1.0, 0, 0], [0, 0, 0], [0, 0, 0]]))

    def test_index(self, xp):
        xp_assert_equal(
            unit_impulse(10, 3, xp=xp),
            xp.asarray([0.0, 0, 0, 1, 0, 0, 0, 0, 0, 0])
        )
        xp_assert_equal(
            unit_impulse((3, 3), (1, 1), xp=xp),
            xp.asarray([[0.0, 0, 0], [0, 1, 0], [0, 0, 0]])
        )

        # Broadcasting
        imp = unit_impulse((4, 4), 2, xp=xp)
        xp_assert_equal(imp, xp.asarray([[0.0, 0, 0, 0],
                                         [0.0, 0, 0, 0],
                                         [0.0, 0, 1, 0],
                                         [0.0, 0, 0, 0]]))

    def test_mid(self, xp):
        xp_assert_equal(
            unit_impulse((3, 3), 'mid', xp=xp),
            xp.asarray([[0.0, 0, 0], [0, 1, 0], [0, 0, 0]])
        )
        xp_assert_equal(
            unit_impulse(9, 'mid', xp=xp),
            xp.asarray([0.0, 0, 0, 0, 1, 0, 0, 0, 0])
        )

    @pytest.mark.parametrize("dtype_name", [
        "float32", "float64", "int64", "complex128"
    ])
    def test_dtype(self, dtype_name, xp):
        dtype = getattr(xp, dtype_name)
        imp = unit_impulse(7, dtype=dtype, xp=xp)
        assert imp.dtype == dtype
        imp = unit_impulse(5, 3, dtype=dtype, xp=xp)
        assert imp.dtype == dtype
        imp = unit_impulse((5, 2), (3, 1), dtype=dtype, xp=xp)
        assert imp.dtype == dtype

    @pytest.mark.parametrize("dtype, name", [(float, "float64"), (np.int8, "int8")])
    def test_numpy_dtype(self, dtype, name, xp):
        # NumPy/Python dtypes are translated to the `xp` dtype of the same name
        assert unit_impulse(5, 3, dtype=dtype, xp=xp).dtype == getattr(xp, name)


@make_xp_test_case(sawtooth)
class TestSawtoothWaveform:
    @pytest.mark.xfail_xp_backends("cupy", reason="cupy/cupy/issues/9541")
    @pytest.mark.parametrize("t_dtype", ["float32", "float64"])
    @pytest.mark.parametrize("width_dtype", ["float32", "float64"])
    def test_dtype(self, t_dtype, width_dtype, xp):
        t_dtype = getattr(xp, t_dtype)
        width_dtype = getattr(xp, width_dtype)
        waveform = sawtooth(
            xp.asarray(1, dtype=t_dtype), width=xp.asarray(0.5, dtype=width_dtype)
        )
        assert waveform.dtype == xp.result_type(t_dtype, width_dtype)

    def test_periodic(self, xp):
        t = xp.linspace(0, 2*xp.pi, 100, dtype=xp.float64)
        y1 = sawtooth(t, width=0.4)
        y2 = sawtooth(t + 2*xp.pi, width=0.4)
        xp_assert_close(y1, y2)

    def test_known_values(self, xp):
        eps = xp.finfo(xpx.default_dtype(xp)).eps
        t = xp.asarray([0, xp.pi, 2*xp.pi - 10*eps, 2*xp.pi])
        y = sawtooth(t)
        xp_assert_close(y, xp.asarray([-1., 0., 1., -1.]))

    def test_invalid_width_nan(self, xp):
        t = xp.linspace(0, 2*xp.pi, 10)
        y = sawtooth(t, width=1.5)
        assert xp.all(xp.isnan(y))

    def test_triangle_symmetry(self, xp):
        t = xp.linspace(0, 2*xp.pi, 1000)
        y = sawtooth(t, width=0.5)
        xp_assert_close(y, xp.flip(y))
        xp_assert_close(sawtooth(-t, 0.)[1:-1], sawtooth(t)[1:-1])


@make_xp_test_case(square)
class TestSquareWaveform:
    def test_unique(self, xp):
        t = xp.linspace(0, 2*np.pi, 1000)
        y = square(t)
        assert y.shape == t.shape
        unique = np.unique(xp_copy_to_numpy(y))
        assert set(unique).issubset({-1.0, 1.0})

    @pytest.mark.xfail_xp_backends("cupy", reason="cupy/cupy/issues/9541")
    @pytest.mark.parametrize("t_dtype", ["float32", "float64"])
    @pytest.mark.parametrize("duty_dtype", ["float32", "float64"])
    def test_dtype(self, t_dtype, duty_dtype, xp):
        t_dtype = getattr(xp, t_dtype)
        duty_dtype = getattr(xp, duty_dtype)
        waveform = square(xp.asarray(1, dtype=t_dtype),
                          duty=xp.asarray(0.5, dtype=duty_dtype))
        assert waveform.dtype == xp.result_type(t_dtype, duty_dtype)

    @pytest.mark.xfail_xp_backends("cupy", reason="cupy/cupy/issues/9541")
    @pytest.mark.parametrize("dtype", [None, "float32", "float64"])
    @pytest.mark.parametrize("duty", [0.1, 0.25, 0.5, 0.75])
    def test_duty_cycle_fraction(self, dtype, duty, xp):
        dtype = dtype if dtype is None else getattr(xp, dtype)  # duty is Python float
        # imperfect arithmetic w/ JAX `float32` causes trouble with duty=0.5
        # t = xp.linspace(0, 2*xp.pi, 10000, endpoint=False, dtype=dtype)
        t = xp.arange(10000., dtype=dtype) / 10000 * 2*xp.pi
        y = square(t, duty=duty)

        dtype = xpx.default_dtype(xp) if dtype is None else dtype
        fraction_high = xp.mean(xp.asarray(y == 1.0, dtype=dtype))
        xp_assert_close(fraction_high, xp.asarray(duty, dtype=dtype)[()])
        xp_assert_close(xp.mean(y), xp.asarray(2*duty - 1, dtype=dtype)[()])

    @pytest.mark.parametrize("duty, expected", [(1., 1.), (0., -1.)])
    def test_duty_edge_cases(self, duty, expected, xp):
        t = xp.linspace(0, 2*xp.pi, 100)
        y = square(t, duty=duty)
        xp_assert_equal(y, xp.full(t.shape, expected))

    def test_periodic(self, xp):
        t = xp.linspace(0, 2*xp.pi, 10, endpoint=False, dtype=xp.float64)
        y1 = square(t, duty=0.4)
        y2 = square(t + 2*xp.pi, duty=0.4)

        xp_assert_equal(y1, y2)

    @pytest.mark.parametrize("duty", [-0.1, 1.1, 2.0])
    def test_invalid_duty(self, duty, xp):
        t = xp.linspace(0, 2*np.pi, 10)
        y = square(t, duty=duty)

        assert xp.all(xp.isnan(y))

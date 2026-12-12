# This program is public domain
# Authors: Paul Kienzle, Nadav Horesh
'''
A unit test module for czt.py
'''
import pytest
from scipy._lib._array_api import (
    is_numpy, make_xp_test_case, xp_assert_close, xp_result_device,
)
import scipy._external.array_api_extra as xpx
from scipy.fft import fft
from scipy.signal import (czt, zoom_fft, czt_points, CZT, ZoomFFT)
import numpy as np


def check_czt(x, xp):
    a = xp.asarray(1., dtype=xp.float64)
    # Check that czt is the equivalent of normal fft
    y = fft(x)
    y1 = czt(x, a=a)
    xp_assert_close(y1, y, rtol=1e-13)

    # Check that interpolated czt is the equivalent of normal fft
    y = fft(x, 100*x.shape[0])
    y1 = czt(x, 100*x.shape[0], a=a)
    xp_assert_close(y1, y, rtol=1e-12)


def check_zoom_fft(x, xp):
    # Ensure double-precision chirps, including for scalar fn.
    fs = xp.asarray(2., dtype=xp.float64)
    # Check that zoom_fft is the equivalent of normal fft
    y = fft(x)
    y1 = zoom_fft(x, xp.asarray([0, 2-2./y.shape[0]], dtype=xp.float64),
                  endpoint=True)
    xp_assert_close(y1, y, rtol=1e-11, atol=1e-14)
    y1 = zoom_fft(x, xp.asarray([0, 2], dtype=xp.float64))
    xp_assert_close(y1, y, rtol=1e-11, atol=1e-14)

    # Test fn scalar
    y1 = zoom_fft(x, 2-2./y.shape[0], fs=fs, endpoint=True)
    xp_assert_close(y1, y, rtol=1e-11, atol=1e-14)
    y1 = zoom_fft(x, 2, fs=fs)
    xp_assert_close(y1, y, rtol=1e-11, atol=1e-14)

    # Check that zoom_fft with oversampling is equivalent to zero padding
    over = 10
    yover = fft(x, over*x.shape[0])
    y2 = zoom_fft(x, xp.asarray([0, 2-2./yover.shape[0]], dtype=xp.float64),
                  m=yover.shape[0], endpoint=True)
    xp_assert_close(y2, yover, rtol=1e-12, atol=1e-10)
    y2 = zoom_fft(x, xp.asarray([0, 2], dtype=xp.float64), m=yover.shape[0])
    xp_assert_close(y2, yover, rtol=1e-12, atol=1e-10)

    # Check that zoom_fft works on a subrange
    w = np.linspace(0, 2-2./x.shape[0], x.shape[0])
    f1, f2 = w[3], w[6]
    y3 = zoom_fft(x, xp.asarray([f1, f2], dtype=xp.float64),
                  m=3*over+1, endpoint=True)
    idx3 = slice(3*over, 6*over+1)
    xp_assert_close(y3, yover[idx3], rtol=1e-13)


@pytest.mark.skip_xp_backends("jax.numpy", reason="Excessive compilation time")
@make_xp_test_case(czt, zoom_fft)
def test_1D(xp):
    # Test of 1D version of the transforms

    rng = np.random.RandomState(0)  # Deterministic randomness

    # Random signals
    lengths = rng.randint(8, 200, 20)
    for length in lengths:
        x = xp.asarray(rng.random(length), dtype=xp.float64)
        check_zoom_fft(x, xp)
        check_czt(x, xp)

    # Gauss
    t = np.linspace(-2, 2, 128)
    x = xp.asarray(np.exp(-t**2/0.01), dtype=xp.float64)
    check_zoom_fft(x, xp)

    # Linear
    x = xp.asarray([1, 2, 3, 4, 5, 6, 7], dtype=xp.float64)
    check_zoom_fft(x, xp)

    # Check near powers of two
    for n in range(126-31, 131-31):
        check_zoom_fft(xp.arange(n, dtype=xp.float64), xp)

    # Check transform on n-D array input
    x = xp.reshape(xp.arange(3*2*28, dtype=xp.float64), (3, 2, 28))
    fn = xp.asarray([0, 2-2./28], dtype=xp.float64)
    y1 = zoom_fft(x, fn)
    y2 = zoom_fft(x[2, 0, :], fn)
    xp_assert_close(y1[2, 0, :], y2, rtol=1e-13, atol=1e-12)

    fn = xp.asarray([0, 2], dtype=xp.float64)
    y1 = zoom_fft(x, fn, endpoint=False)
    y2 = zoom_fft(x[2, 0, :], fn, endpoint=False)
    xp_assert_close(y1[2, 0, :], y2, rtol=1e-13, atol=1e-12)

    # Random (not a test condition)
    x = xp.asarray(rng.rand(101), dtype=xp.float64)
    check_zoom_fft(x, xp)

    # Spikes
    t = np.linspace(0, 1, 128)
    x = xp.asarray(np.sin(2*np.pi*t*5)+np.sin(2*np.pi*t*13),
                   dtype=xp.float64)
    check_zoom_fft(x, xp)

    # Sines
    x = np.zeros(100, dtype=complex)
    x[[1, 5, 21]] = 1
    check_zoom_fft(xp.asarray(x, dtype=xp.complex128), xp)

    # Sines plus complex component
    x += 1j*np.linspace(0, 0.5, x.shape[0])
    check_zoom_fft(xp.asarray(x, dtype=xp.complex128), xp)


@pytest.mark.parametrize("x", [[1, 2, 3, 4, 5, 6, 7]]
                         + [range(n) for n in range(95, 100)])
def test_array_like(x):
    xp_assert_close(czt(x), fft(x), rtol=1e-13)
    xp_assert_close(zoom_fft(x, [0, 2]), fft(x), rtol=1e-11, atol=1e-14)


@make_xp_test_case(czt, zoom_fft)
def test_default_args(xp):
    x = xp.asarray([1., 0., 0., 0.], dtype=xpx.default_dtype(xp))
    device = xp_result_device(x)
    expected = xp.ones(4, dtype=xpx.default_dtype(xp, kind="complex floating"),
                       device=device)
    for res in (czt(x), zoom_fft(x, 2)):
        xp_assert_close(res, expected, rtol=2e-6, atol=2e-6)
        assert xp_result_device(res) == device


@make_xp_test_case(czt)
def test_large_prime_lengths(xp):
    rng = np.random.RandomState(0)  # Deterministic randomness
    a = xp.asarray(1., dtype=xp.float64)
    for N in (101, 1009, 10007):
        x = xp.asarray(rng.rand(N), dtype=xp.float64)
        y = fft(x)
        y1 = czt(x, a=a)
        xp_assert_close(y, y1, rtol=1e-12)


@make_xp_test_case(czt)
@pytest.mark.slow
def test_czt_vs_fft(xp):
    rng = np.random.RandomState(123)  # Deterministic randomness
    random_lengths = rng.exponential(100000, size=10).astype('int')
    a = xp.asarray(1., dtype=xp.float64)
    for n in random_lengths:
        x = xp.asarray(rng.randn(n), dtype=xp.float64)
        xp_assert_close(czt(x, a=a), fft(x), rtol=1e-11)


@make_xp_test_case(czt, zoom_fft)
def test_empty_input(xp):
    x = [] if is_numpy(xp) else xp.empty(0)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        czt(x)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        zoom_fft(x, 0.5)


@make_xp_test_case(czt, zoom_fft)
def test_0_rank_input(xp):
    x = 5 if is_numpy(xp) else xp.asarray(5)
    with pytest.raises(IndexError, match='tuple index out of range'):
        czt(x)
    with pytest.raises(IndexError, match='tuple index out of range'):
        zoom_fft(x, 0.5)


@pytest.mark.skip_xp_backends("jax.numpy", reason="Excessive compilation time")
@make_xp_test_case(czt, czt_points)
@pytest.mark.parametrize('impulse', ([0, 0, 1], [0, 0, 1, 0, 0],
                                     np.concatenate((np.array([0, 0, 1]),
                                                     np.zeros(100)))))
@pytest.mark.parametrize('m', (1, 3, 5, 8, 101, 1021))
@pytest.mark.parametrize('a', (1, 2, 0.5, 1.1))
# Step that tests away from the unit circle, but not so far it explodes from
# numerical error
@pytest.mark.parametrize('w', (None, 0.98534 + 0.17055j))
def test_czt_math(xp, impulse, m, w, a):
    impulse = xp.asarray(impulse, dtype=xp.float64)
    a = xp.asarray(a, dtype=xp.float64)
    # z-transform of an impulse is 1 everywhere
    xp_assert_close(czt(impulse[2:], m=m, w=w, a=a),
                    xp.ones(m, dtype=xp.complex128), rtol=1e-10)

    # z-transform of a delayed impulse is z**-1
    xp_assert_close(czt(impulse[1:], m=m, w=w, a=a),
                    czt_points(m=m, w=w, a=a, xp=xp)**-1, rtol=1e-10)

    # z-transform of a 2-delayed impulse is z**-2
    xp_assert_close(czt(impulse, m=m, w=w, a=a),
                    czt_points(m=m, w=w, a=a, xp=xp)**-2, rtol=1e-10)


@make_xp_test_case(czt)
def test_czt_int_args(xp):
    # Integer argument `a` was producing all 0s
    x = xp.asarray([0, 1], dtype=xp.int32)
    res = xp.abs(czt(x, m=10, a=2))
    rtol = 2e-6 if xpx.default_dtype(xp) == xp.float32 else 1e-15
    xp_assert_close(res, xp.full(10, 0.5, dtype=res.dtype), rtol=rtol)


@make_xp_test_case(czt_points)
def test_czt_points_int_args(xp):
    res = czt_points(11, w=2, a=1, xp=xp, dtype=xp.complex128)
    expected = xp.asarray(2.0**-np.arange(11), dtype=xp.complex128)
    xp_assert_close(res, expected, rtol=1e-14)


@make_xp_test_case(czt_points)
@pytest.mark.parametrize("dtype_name, rtol", [
    ("complex64", 2e-6),
    ("complex128", 1e-14),
])
def test_czt_points(xp, dtype_name, rtol):
    dtype = getattr(xp, dtype_name)

    for N in (1, 2, 3, 8, 11, 100, 101, 10007):
        res = czt_points(N, xp=xp, dtype=dtype)
        expected = np.exp(2j * np.pi * np.arange(N) / N)
        xp_assert_close(res, xp.asarray(expected, dtype=dtype), rtol=rtol)

    res = czt_points(7, w=1, xp=xp, dtype=dtype)
    xp_assert_close(res, xp.ones(7, dtype=dtype), rtol=rtol)

    a, w = 0.8 + 0.2j, 0.99 - 0.05j
    res = czt_points(11, w=w, a=a, xp=xp, dtype=dtype)
    expected = a * w**-np.arange(11)
    xp_assert_close(res, xp.asarray(expected, dtype=dtype), rtol=rtol)


@make_xp_test_case(czt_points)
@pytest.mark.parametrize("dtype_name", [
    "bool", "int32", "int64", "float32", "float64",
    "complex64", "complex128",
])
def test_czt_points_dtype(xp, dtype_name):
    dtype = getattr(xp, dtype_name)
    value = xp.asarray(1, dtype=dtype)
    default_dtype = xpx.default_dtype(xp, kind="complex floating")

    expected_dtype = default_dtype
    if dtype_name in ("float64", "complex128"):
        expected_dtype = xp.complex128

    res = czt_points(7, w=value, a=value, xp=xp)
    xp_assert_close(res, xp.ones(7, dtype=expected_dtype))


@make_xp_test_case(czt_points)
def test_czt_points_default_dtype(xp):
    dtype = xpx.default_dtype(xp, kind="complex floating")
    assert czt_points(7, xp=xp).dtype == dtype


@make_xp_test_case(czt_points)
def test_czt_points_scalar_precision(xp):
    # Check that Python scalars are not rounded to the default dtype
    # before conversion to the explicitly requested dtype.
    a = 1.0 + 2**-29
    w = 1.0 + 2**-30
    res = czt_points(7, w=w, a=a, xp=xp, dtype=xp.complex128)
    expected = xp.asarray(a * w**-np.arange(7), dtype=xp.complex128)
    xp_assert_close(res, expected, rtol=1e-14, atol=0)


@make_xp_test_case(czt_points)
@pytest.mark.parametrize("dtype_name", ["int64", "float32", "float64"])
def test_czt_points_invalid_dtype(xp, dtype_name):
    with pytest.raises(ValueError, match="complex floating-point dtype"):
        czt_points(7, xp=xp, dtype=getattr(xp, dtype_name))


@make_xp_test_case(czt_points)
@pytest.mark.parametrize("arg", ["a", "w"])
def test_czt_points_nonscalar(xp, arg):
    kwargs = {arg: xp.asarray([1.0])}

    if is_numpy(xp):
        with pytest.warns(DeprecationWarning, match=f"non-scalar `{arg}`"):
            czt_points(7, xp=xp, **kwargs)
    else:
        with pytest.raises(ValueError, match=f"`{arg}` must be a scalar"):
            czt_points(7, xp=xp, **kwargs)


@pytest.mark.parametrize("dtype", [np.longdouble, np.clongdouble])
def test_czt_points_extended_precision(dtype):
    a = dtype(1) + dtype(4) * np.finfo(np.longdouble).eps
    res = czt_points(7, w=1, a=a)
    expected = np.full(7, a, dtype=np.clongdouble)
    xp_assert_close(res, expected, rtol=0, atol=0)


@make_xp_test_case(czt_points)
@pytest.mark.parametrize('m', [0, -11, 5.5, 4.0])
def test_czt_points_errors(xp, m):
    # Invalid number of points
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        czt_points(m, xp=xp)


@make_xp_test_case((CZT, "points"))
@pytest.mark.parametrize("dtype_name, rtol", [
    ("complex64", 2e-6),
    ("complex128", 1e-14),
])
@pytest.mark.parametrize("w", [None, 2., 0.99 - 0.05j])
def test_CZT_points(xp, dtype_name, rtol, w):
    dtype = getattr(xp, dtype_name)
    a, m = 1, 11
    func = CZT(12, m=m, w=w, a=a, xp=xp, dtype=dtype)
    k = np.arange(m)
    expected = np.exp(2j * np.pi * k / m) if w is None else a * w**-k
    xp_assert_close(func.points(), xp.asarray(expected, dtype=dtype), rtol=rtol)


@make_xp_test_case((CZT, "__call__"))
@pytest.mark.parametrize("dtype_name, rtol, atol", [
    ("complex64", 5e-6, 5e-6),
    ("complex128", 1e-13, 1e-13),
])
@pytest.mark.parametrize("axis", [0, 1, -1])
@pytest.mark.parametrize("m", [None, 11])
def test_CZT_vs_fft(xp, dtype_name, rtol, atol, axis, m):
    dtype = getattr(xp, dtype_name)
    rng = np.random.default_rng(0)
    shape = (3, 7, 5)
    func = None
    for _ in range(2):
        x = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
        x = x.astype(dtype_name)
        x_array = xp.asarray(x, dtype=dtype)
        device = xp_result_device(x_array)
        if func is None:
            func = CZT(shape[axis], m=m, xp=xp, device=device, dtype=dtype)

        res = func(x_array, axis=axis)
        expected = xp.asarray(fft(x, n=m, axis=axis), dtype=dtype, device=device)
        xp_assert_close(res, expected, rtol=rtol, atol=atol)
        assert xp_result_device(res) == device
        assert xp_result_device(func.points()) == device


@make_xp_test_case((CZT, "__call__"))
@pytest.mark.parametrize("dtype_name, rtol, atol", [
    ("complex64", 5e-6, 5e-6),
    ("complex128", 1e-13, 1e-13),
])
def test_CZT_spiral(xp, dtype_name, rtol, atol):
    dtype = getattr(xp, dtype_name)
    a, w = 0.8 + 0.2j, 0.99 - 0.05j
    x = np.array([1., -2., 3., -4., 5.])
    m = 11
    func = CZT(len(x), m=m, w=w, a=a, xp=xp, dtype=dtype)
    real_dtype = xp.float32 if dtype_name == "complex64" else xp.float64
    res = func(xp.asarray(x, dtype=real_dtype))

    # Evaluate the z-transform directly at the sampling points.
    z = a * w**-np.arange(m)
    expected = np.polynomial.polynomial.polyval(1 / z, x)
    xp_assert_close(res, xp.asarray(expected, dtype=dtype), rtol=rtol, atol=atol)


@make_xp_test_case((CZT, "__call__"))
@pytest.mark.parametrize("dtype_name", ["bool", "int32", "float64", "complex128"])
def test_CZT_input_promotion(xp, dtype_name):
    dtype = getattr(xp, dtype_name)
    # Double-precision chirps must support integral and boolean signals, and
    # single-precision chirps must not narrow double-precision signals.
    chirp_dtype = (xp.complex128 if dtype_name in ("bool", "int32")
                   else xp.complex64)
    func = CZT(4, xp=xp, dtype=chirp_dtype)
    x = xp.asarray([1, 0, 0, 0], dtype=dtype)
    res = func(x)
    xp_assert_close(res, xp.ones(4, dtype=xp.complex128), rtol=2e-6, atol=2e-6)
    assert func.points().dtype == chirp_dtype


@make_xp_test_case((CZT, "__init__"))
@pytest.mark.parametrize("dtype_name", [
    "float32", "float64", "complex64", "complex128",
])
def test_CZT_default_dtype(xp, dtype_name):
    value = xp.asarray(1, dtype=getattr(xp, dtype_name))
    expected_dtype = xpx.default_dtype(xp, kind="complex floating")
    if dtype_name in ("float64", "complex128"):
        expected_dtype = xp.complex128
    func = CZT(4, w=value, a=value, xp=xp)
    x = xp.asarray([1, 0, 0, 0], dtype=expected_dtype)
    xp_assert_close(func(x), xp.ones(4, dtype=expected_dtype), rtol=2e-6)
    xp_assert_close(func.points(), xp.ones(4, dtype=expected_dtype))


@make_xp_test_case((CZT, "__call__"))
def test_CZT_scalar_precision(xp):
    # Do not round Python scalars to the default dtype during construction.
    a = 1.0 + 2**-29
    w = 1.0 + 2**-30
    func = CZT(2, m=7, w=w, a=a, xp=xp, dtype=xp.complex128)
    res = func(xp.asarray([0, 1], dtype=xp.float64))
    expected = xp.asarray(w**np.arange(7) / a, dtype=xp.complex128)
    xp_assert_close(res, expected, rtol=1e-14, atol=0)


@make_xp_test_case((CZT, "__call__"))
def test_CZT_backend_size_mismatch(xp):
    func = CZT(100, xp=xp)
    with pytest.raises(ValueError, match="CZT defined for"):
        func(xp.zeros(5))


@make_xp_test_case((ZoomFFT, "__call__"))
def test_ZoomFFT_size_mismatch(xp):
    func = ZoomFFT(100, xp.asarray(0.2))
    with pytest.raises(ValueError, match='CZT defined for'):
        func(xp.arange(5))


@make_xp_test_case((ZoomFFT, "__init__"))
def test_invalid_range(xp):
    with pytest.raises(ValueError, match='2-length sequence'):
        ZoomFFT(100, xp.asarray([1, 2, 3]))


@make_xp_test_case((CZT, "__init__"), (ZoomFFT, "__init__"), czt, zoom_fft)
@pytest.mark.parametrize('size', [0, -5, 3.5, 4.0])
def test_nonsense_size(xp, size):
    # Numpy and Scipy fft() give ValueError for 0 output size, so we do, too
    fn = xp.asarray(0.2)
    x = xp.asarray([1, 2, 3])
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        CZT(size, 3, xp=xp)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        ZoomFFT(size, fn, 3)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        CZT(3, size, xp=xp)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        ZoomFFT(3, fn, size)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        czt(x, size)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        zoom_fft(x, fn, size)


@make_xp_test_case((ZoomFFT, "__call__"), (ZoomFFT, "points"))
@pytest.mark.parametrize("endpoint", [False, True])
@pytest.mark.parametrize("dtype_name", ["float32", "float64"])
def test_ZoomFFT(xp, endpoint, dtype_name):
    dtype = getattr(xp, dtype_name)
    fn = xp.asarray([0.2, 0.8], dtype=dtype)
    device = xp_result_device(fn)
    real_dtype = xp.result_type(dtype, xpx.default_dtype(xp))
    complex_dtype = xp.complex64 if real_dtype == xp.float32 else xp.complex128
    rtol = 5e-6 if complex_dtype == xp.complex64 else 1e-13
    n, m = 8, 11
    func = ZoomFFT(n, fn, m=m, endpoint=endpoint)
    # Use the rounded input frequencies in the reference computation.
    f1, f2 = np.asarray([0.2, 0.8], dtype=dtype_name).astype(float)
    f = np.linspace(f1, f2, m, endpoint=endpoint)
    z = np.exp(1j * np.pi * f)
    x = np.arange(n, dtype=dtype_name)
    expected = np.polynomial.polynomial.polyval(1 / z, x)
    res = func(xp.asarray(x, dtype=dtype, device=device))
    xp_assert_close(res, xp.asarray(expected, dtype=complex_dtype, device=device),
                    rtol=rtol, atol=rtol)
    xp_assert_close(func.points(), xp.asarray(z, dtype=complex_dtype, device=device),
                    rtol=rtol, atol=rtol)
    assert xp_result_device(res) == device
    assert xp_result_device(func.points()) == device

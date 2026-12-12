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


def check_czt(x):
    # Check that czt is the equivalent of normal fft
    y = fft(x)
    y1 = czt(x)
    xp_assert_close(y1, y, rtol=1e-13)

    # Check that interpolated czt is the equivalent of normal fft
    y = fft(x, 100*len(x))
    y1 = czt(x, 100*len(x))
    xp_assert_close(y1, y, rtol=1e-12)


def check_zoom_fft(x):
    # Check that zoom_fft is the equivalent of normal fft
    y = fft(x)
    y1 = zoom_fft(x, [0, 2-2./len(y)], endpoint=True)
    xp_assert_close(y1, y, rtol=1e-11, atol=1e-14)
    y1 = zoom_fft(x, [0, 2])
    xp_assert_close(y1, y, rtol=1e-11, atol=1e-14)

    # Test fn scalar
    y1 = zoom_fft(x, 2-2./len(y), endpoint=True)
    xp_assert_close(y1, y, rtol=1e-11, atol=1e-14)
    y1 = zoom_fft(x, 2)
    xp_assert_close(y1, y, rtol=1e-11, atol=1e-14)

    # Check that zoom_fft with oversampling is equivalent to zero padding
    over = 10
    yover = fft(x, over*len(x))
    y2 = zoom_fft(x, [0, 2-2./len(yover)], m=len(yover), endpoint=True)
    xp_assert_close(y2, yover, rtol=1e-12, atol=1e-10)
    y2 = zoom_fft(x, [0, 2], m=len(yover))
    xp_assert_close(y2, yover, rtol=1e-12, atol=1e-10)

    # Check that zoom_fft works on a subrange
    w = np.linspace(0, 2-2./len(x), len(x))
    f1, f2 = w[3], w[6]
    y3 = zoom_fft(x, [f1, f2], m=3*over+1, endpoint=True)
    idx3 = slice(3*over, 6*over+1)
    xp_assert_close(y3, yover[idx3], rtol=1e-13)


def test_1D():
    # Test of 1D version of the transforms

    rng = np.random.RandomState(0)  # Deterministic randomness

    # Random signals
    lengths = rng.randint(8, 200, 20)
    np.append(lengths, 1)
    for length in lengths:
        x = rng.random(length)
        check_zoom_fft(x)
        check_czt(x)

    # Gauss
    t = np.linspace(-2, 2, 128)
    x = np.exp(-t**2/0.01)
    check_zoom_fft(x)

    # Linear
    x = [1, 2, 3, 4, 5, 6, 7]
    check_zoom_fft(x)

    # Check near powers of two
    check_zoom_fft(range(126-31))
    check_zoom_fft(range(127-31))
    check_zoom_fft(range(128-31))
    check_zoom_fft(range(129-31))
    check_zoom_fft(range(130-31))

    # Check transform on n-D array input
    x = np.reshape(np.arange(3*2*28), (3, 2, 28))
    y1 = zoom_fft(x, [0, 2-2./28])
    y2 = zoom_fft(x[2, 0, :], [0, 2-2./28])
    xp_assert_close(y1[2, 0], y2, rtol=1e-13, atol=1e-12)

    y1 = zoom_fft(x, [0, 2], endpoint=False)
    y2 = zoom_fft(x[2, 0, :], [0, 2], endpoint=False)
    xp_assert_close(y1[2, 0], y2, rtol=1e-13, atol=1e-12)

    # Random (not a test condition)
    x = rng.rand(101)
    check_zoom_fft(x)

    # Spikes
    t = np.linspace(0, 1, 128)
    x = np.sin(2*np.pi*t*5)+np.sin(2*np.pi*t*13)
    check_zoom_fft(x)

    # Sines
    x = np.zeros(100, dtype=complex)
    x[[1, 5, 21]] = 1
    check_zoom_fft(x)

    # Sines plus complex component
    x += 1j*np.linspace(0, 0.5, x.shape[0])
    check_zoom_fft(x)


def test_large_prime_lengths():
    rng = np.random.RandomState(0)  # Deterministic randomness
    for N in (101, 1009, 10007):
        x = rng.rand(N)
        y = fft(x)
        y1 = czt(x)
        xp_assert_close(y, y1, rtol=1e-12)


@pytest.mark.slow
def test_czt_vs_fft():
    rng = np.random.RandomState(123)  # Deterministic randomness
    random_lengths = rng.exponential(100000, size=10).astype('int')
    for n in random_lengths:
        a = rng.randn(n)
        xp_assert_close(czt(a), fft(a), rtol=1e-11)


def test_empty_input():
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        czt([])
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        zoom_fft([], 0.5)


def test_0_rank_input():
    with pytest.raises(IndexError, match='tuple index out of range'):
        czt(5)
    with pytest.raises(IndexError, match='tuple index out of range'):
        zoom_fft(5, 0.5)


@pytest.mark.parametrize('impulse', ([0, 0, 1], [0, 0, 1, 0, 0],
                                     np.concatenate((np.array([0, 0, 1]),
                                                     np.zeros(100)))))
@pytest.mark.parametrize('m', (1, 3, 5, 8, 101, 1021))
@pytest.mark.parametrize('a', (1, 2, 0.5, 1.1))
# Step that tests away from the unit circle, but not so far it explodes from
# numerical error
@pytest.mark.parametrize('w', (None, 0.98534 + 0.17055j))
def test_czt_math(impulse, m, w, a):
    # z-transform of an impulse is 1 everywhere
    xp_assert_close(czt(impulse[2:], m=m, w=w, a=a),
                    np.ones(m, dtype=np.complex128), rtol=1e-10)

    # z-transform of a delayed impulse is z**-1
    xp_assert_close(czt(impulse[1:], m=m, w=w, a=a),
                    czt_points(m=m, w=w, a=a)**-1, rtol=1e-10)

    # z-transform of a 2-delayed impulse is z**-2
    xp_assert_close(czt(impulse, m=m, w=w, a=a),
                    czt_points(m=m, w=w, a=a)**-2, rtol=1e-10)


def test_czt_int_args():
    # Integer argument `a` was producing all 0s
    xp_assert_close(abs(czt([0, 1], m=10, a=2)), 0.5*np.ones(10), rtol=1e-15)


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


@pytest.mark.parametrize('m', [0, -11, 5.5, 4.0])
def test_czt_points_errors(m):
    # Invalid number of points
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        czt_points(m)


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


@pytest.mark.parametrize('cls, args', [(CZT, (100,)), (ZoomFFT, (100, 0.2))])
def test_CZT_size_mismatch(cls, args):
    # Data size doesn't match function's expected size
    myfunc = cls(*args)
    with pytest.raises(ValueError, match='CZT defined for'):
        myfunc(np.arange(5))


def test_invalid_range():
    with pytest.raises(ValueError, match='2-length sequence'):
        ZoomFFT(100, [1, 2, 3])


@pytest.mark.parametrize('size', [0, -5, 3.5, 4.0])
def test_nonsense_size(size):
    # Numpy and Scipy fft() give ValueError for 0 output size, so we do, too
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        CZT(size, 3)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        ZoomFFT(size, 0.2, 3)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        CZT(3, size)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        ZoomFFT(3, 0.2, size)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        czt([1, 2, 3], size)
    with pytest.raises(ValueError, match='Invalid number of CZT'):
        zoom_fft([1, 2, 3], 0.2, size)

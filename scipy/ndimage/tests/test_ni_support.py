import pytest

import numpy as np
from scipy import ndimage
from .._ni_support import _get_output, _skip_if_dtype


@pytest.mark.parametrize(
    'dtype',
    [
        # String specifiers
        'f4', 'float32', 'complex64', 'complex128',
        # Type and dtype specifiers
        np.float32, float, np.dtype('f4'),
        # Derive from input
        None,
    ],
)
def test_get_output_basic(dtype):
    shape = (2, 3)

    input_ = np.zeros(shape, dtype='float32')

    # For None, derive dtype from input
    expected_dtype = 'float32' if dtype is None else dtype

    # Output is dtype-specifier, retrieve shape from input
    result = _get_output(dtype, input_)
    assert result.shape == shape
    assert result.dtype == np.dtype(expected_dtype)

    # Output is dtype specifier, with explicit shape, overriding input
    result = _get_output(dtype, input_, shape=(3, 2))
    assert result.shape == (3, 2)
    assert result.dtype == np.dtype(expected_dtype)

    # Output is pre-allocated array, return directly
    output = np.zeros(shape, dtype=dtype)
    result = _get_output(output, input_)
    assert result is output


def test_get_output_complex():
    shape = (2, 3)

    input_ = np.zeros(shape)

    # None, promote input type to complex
    result = _get_output(None, input_, complex_output=True)
    assert result.shape == shape
    assert result.dtype == np.dtype('complex128')

    # Explicit type, promote type to complex
    with pytest.warns(UserWarning, match='promoting specified output dtype to complex'):
        result = _get_output(float, input_, complex_output=True)
    assert result.shape == shape
    assert result.dtype == np.dtype('complex128')

    # String specifier, simply verify complex output
    result = _get_output('complex64', input_, complex_output=True)
    assert result.shape == shape
    assert result.dtype == np.dtype('complex64')


def test_get_output_error_cases():
    input_ = np.zeros((2, 3), 'float32')

    # Two separate paths can raise the same error
    with pytest.raises(RuntimeError, match='output must have complex dtype'):
        _get_output('float32', input_, complex_output=True)
    with pytest.raises(RuntimeError, match='output must have complex dtype'):
        _get_output(np.zeros((2, 3)), input_, complex_output=True)

    with pytest.raises(RuntimeError, match='output must have numeric dtype'):
        _get_output('void', input_)

    with pytest.raises(RuntimeError, match='shape not correct'):
        _get_output(np.zeros((3, 2)), input_)


@pytest.mark.parametrize(
    'dtype',
    ['f4', 'float32', np.float32, np.dtype('f4'), float, int, bool, complex],
)
def test_skip_if_dtype(dtype):
    assert _skip_if_dtype(dtype) is None


def test_skip_if_dtype_array():
    output = np.zeros(3)
    assert _skip_if_dtype(output) is output


@pytest.mark.parametrize('dtype', [float, int, bool])
@pytest.mark.parametrize('func, args', [
    (ndimage.correlate, (np.ones((2, 2)),)),
    (ndimage.gaussian_filter, (1,)),
    (ndimage.sobel, ()),
    (ndimage.median_filter, (3,)),
    (ndimage.zoom, (2,)),
    (ndimage.map_coordinates, ([[0.5, 1.5], [1, 2]],)),
])
def test_python_type_output(dtype, func, args):
    # Python types are valid dtype specifiers for `output`, like NumPy types
    x = np.arange(12.).reshape(3, 4)
    result = func(x, *args, output=dtype)
    expected = func(x, *args, output=np.dtype(dtype))
    assert result.dtype == np.dtype(dtype)
    np.testing.assert_array_equal(result, expected)


def test_python_complex_output():
    x = np.arange(12.).reshape(3, 4) * (1 + 1j)
    result = ndimage.correlate(x, np.ones((2, 2)), output=complex)
    expected = ndimage.correlate(x, np.ones((2, 2)), output=np.complex128)
    assert result.dtype == np.complex128
    np.testing.assert_array_equal(result, expected)

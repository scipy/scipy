import numpy as np
import pytest
from numpy.testing import assert_allclose

from scipy.optimize import OptimizeResult, aberth
from scipy.optimize._aberth import (
    _cauchy_bound,
    _initial_guesses,
    _validate_polynomial,
)


def test_validate_polynomial_errors():
    with pytest.raises(ValueError):
        _validate_polynomial([1])
    with pytest.raises(ValueError):
        _validate_polynomial([0, 0])
    with pytest.raises(ValueError):
        _validate_polynomial([1, np.nan, 2])
    with pytest.raises(ValueError):
        _validate_polynomial([[1, 2], [3, 4]])
    with pytest.raises(TypeError):
        _validate_polynomial(["a", "b", "c"])


def test_x0_validation_errors():
    p = np.poly([1, 2, 3])
    with pytest.raises(ValueError):
        aberth(p, x0=[1.0, 2.0])
    with pytest.raises(ValueError):
        aberth(p, x0=[0.0, 0.0, 1.0])
    with pytest.raises(ValueError):
        aberth(p, x0=[1.0, np.nan, 2.0])


def test_cauchy_circle_shape_and_rotation():
    p = np.poly([1, 2, 3])
    z = _initial_guesses(p, None, is_real=True)
    assert z.shape == (3,)
    assert np.iscomplexobj(z)
    assert not np.any(np.abs(z.imag) < 1e-12)


def test_aberth_known_roots():
    roots = np.array([1.0, 2.0, 3.0], dtype=complex)
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(np.sort_complex(got), np.sort_complex(roots),
                    rtol=1e-10, atol=1e-10)


def test_vieta():
    roots = np.array([1.0, 2.0, 3.0], dtype=complex)
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(np.sum(got), -p[1] / p[0], rtol=1e-10, atol=1e-10)


def test_conjugate_symmetry():
    roots = np.array([1 + 2j, 1 - 2j, -3.0, 0.5], dtype=complex)
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(
        np.sort_complex(got),
        np.sort_complex(got.conj()),
        rtol=1e-10,
        atol=1e-10,
    )


def test_round_trip_from_known_roots():
    roots = np.array([1 + 1j, 1 - 1j, -2 + 0.5j, -2 - 0.5j, 3.0])
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(np.sort_complex(got), np.sort_complex(roots),
                    rtol=1e-9, atol=1e-9)


def test_complex_coefficients():
    roots = np.array([1 + 1j, 2 - 3j, -1.0], dtype=complex)
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(np.sort_complex(got), np.sort_complex(roots),
                    rtol=1e-10, atol=1e-10)


def test_degree_one():
    got = aberth([2, -4])
    assert_allclose(got, [2.0])


def test_leading_zeros():
    p = np.array([0, 0, 1, -3, 2])
    got = aberth(p)
    assert_allclose(np.sort_complex(got), np.sort_complex([1, 2]),
                    rtol=1e-10, atol=1e-10)


def test_symmetric_real_roots():
    roots = np.array([1.0, -1.0, 1.0j, -1.0j], dtype=complex)
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(np.sort_complex(got), np.sort_complex(roots),
                    rtol=1e-10, atol=1e-10)


def test_symmetric_roots_of_unity():
    p = [1, 1, 1, 1, 1, 1]
    got = aberth(p)
    expected = np.roots(p)
    assert_allclose(np.sort_complex(got), np.sort_complex(expected),
                    rtol=1e-10, atol=1e-10)


def test_wilkinson():
    roots = np.arange(1, 21)
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(np.sum(got), -p[1] / p[0], rtol=1e-8, atol=1e-8)


@pytest.mark.parametrize("degree", [2, 3, 5, 8, 10])
def test_sweep_against_numpy_roots(degree):
    rng = np.random.default_rng(degree)
    roots = rng.normal(size=degree) + 1j * rng.normal(size=degree)
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(np.sort_complex(got), np.sort_complex(roots),
                    rtol=1e-6, atol=1e-6)


def test_full_output():
    p = np.poly([1, 2, 3])
    roots, info = aberth(p, full_output=True)
    assert isinstance(info, OptimizeResult)
    assert info.converged
    assert info.iterations >= 1
    assert info.function_calls >= 2
    assert_allclose(roots, info.roots)


def test_nonconvergence_raises():
    p = np.poly([1, 2, 3])
    with pytest.raises(RuntimeError):
        aberth(p, tol=1e-30, maxiter=1)


def test_derivative_vanishes_raises():
    with pytest.raises(RuntimeError):
        aberth([1, 0, 0], x0=[0.0, 1.0])


def test_repeated_roots():
    p = [1, -4, 4]
    got = aberth(p)
    assert_allclose(np.sort_complex(got), np.sort_complex([2.0, 2.0]),
                    rtol=1e-5, atol=1e-5)


def test_clustered_roots():
    """Clustered roots: the case where aberth is expected to beat numpy.roots."""
    roots = np.array([1.0, 1.0 + 1e-6, -2.0 + 1e-6, -2.0])
    p = np.poly(roots)
    got = aberth(p)
    assert_allclose(np.sort_complex(got), np.sort_complex(roots),
                    rtol=1e-6, atol=1e-8)
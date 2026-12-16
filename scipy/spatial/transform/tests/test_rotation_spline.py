from itertools import product
import pickle
import numpy as np
from numpy.testing import assert_allclose
import pytest
from scipy._lib._array_api import (
    array_namespace, make_xp_test_case, xp_assert_close,
)
import scipy._external.array_api_extra as xpx
from scipy.spatial.transform import Rotation, RotationSpline
from scipy.spatial.transform._rotation_spline import (
    _angular_rate_to_rotvec_dot_matrix,
    _rotvec_dot_to_angular_rate_matrix,
    _matrix_vector_product_of_stacks,
    _angular_acceleration_nonlinear_term,
    _create_block_3_diagonal_matrix)


@make_xp_test_case((RotationSpline, "__init__"))
def test_angular_rate_to_rotvec_conversions(xp):
    rng = np.random.default_rng(0)
    rv = xp.asarray(rng.standard_normal((4, 3)))
    A = _angular_rate_to_rotvec_dot_matrix(rv)
    A_inv = _rotvec_dot_to_angular_rate_matrix(rv)

    # When the rotation vector is aligned with the angular rate, then
    # the rotation vector rate and angular rate are the same.
    xp_assert_close(_matrix_vector_product_of_stacks(A, rv), rv)
    xp_assert_close(_matrix_vector_product_of_stacks(A_inv, rv), rv)

    # A and A_inv must be reciprocal to each other.
    I_stack = xp.broadcast_to(xp.eye(3, dtype=A.dtype), (4, 3, 3))
    atol = 1e-15 if A.dtype == xp.float64 else 1e-6
    xp_assert_close(A @ A_inv, I_stack, atol=atol)


@make_xp_test_case((RotationSpline, "__init__"))
def test_angular_rate_nonlinear_term(xp):
    # The only simple test is to check that the term is zero when
    # the rotation vector and its derivative are aligned.
    rng = np.random.default_rng(0)
    rv = xp.asarray(rng.random((4, 3)))
    res = _angular_acceleration_nonlinear_term(rv, rv)
    atol = 1e-19 if res.dtype == xp.float64 else 1e-7
    xp_assert_close(res, xp.zeros_like(res), atol=atol)


@make_xp_test_case((RotationSpline, "__init__"))
def test_create_block_3_diagonal_matrix(xp):
    A_np = np.arange(1, 37, dtype=float).reshape(4, 3, 3)
    B_np = -A_np
    d_np = 10.0 * np.arange(10, 15, dtype=float)

    banded = _create_block_3_diagonal_matrix(
        xp.asarray(A_np), xp.asarray(B_np), xp.asarray(d_np)
    )
    banded_np = np.asarray(banded)

    # Convert the banded matrix to the full matrix.
    k, l = list(zip(*product(np.arange(banded_np.shape[0]),
                             np.arange(banded_np.shape[1]))))
    k = np.asarray(k)
    l = np.asarray(l)

    i = k - 5 + l
    j = l
    values = banded_np.ravel()
    mask = (i >= 0) & (i < 15)
    i = i[mask]
    j = j[mask]
    values = values[mask]
    full = np.zeros((15, 15))
    full[i, j] = values

    zero = np.zeros((3, 3))
    eye = np.eye(3)

    # Create the reference full matrix in the most straightforward manner.
    ref = np.block([
        [d_np[0] * eye, B_np[0], zero, zero, zero],
        [A_np[0], d_np[1] * eye, B_np[1], zero, zero],
        [zero, A_np[1], d_np[2] * eye, B_np[2], zero],
        [zero, zero, A_np[2], d_np[3] * eye, B_np[3]],
        [zero, zero, zero, A_np[3], d_np[4] * eye],
    ])

    atol = 1e-19 if banded.dtype == xp.float64 else 1e-5
    assert_allclose(full, ref, atol=atol)


@make_xp_test_case((RotationSpline, "__init__"), (RotationSpline, "__call__"))
def test_spline_2_rotations(xp):
    dtype = xpx.default_dtype(xp)
    times = xp.asarray([0, 10], dtype=dtype)
    angles = xp.asarray([[0, 0, 0], [10, -20, 30]], dtype=dtype)
    rotations = Rotation.from_euler('xyz', angles, degrees=True)
    spline = RotationSpline(times, rotations)

    rv = (rotations[0].inv() * rotations[1]).as_rotvec()
    rate = rv / (times[1] - times[0])
    times_check = xp.asarray([-1, 5, 12], dtype=dtype)
    dt = times_check - times[0]
    rv_ref = rate * dt[:, None]

    atol = 1e-16 if dtype == xp.float64 else 1e-6
    xp_assert_close(spline(times_check).as_rotvec(), rv_ref)
    xp_assert_close(
        spline(times_check, 1),
        xp.broadcast_to(rate, (3, 3)),
    )
    xp_assert_close(
        spline(times_check, 2),
        xp.zeros((3, 3), dtype=dtype),
        atol=atol,
    )


@make_xp_test_case((RotationSpline, "__init__"), (RotationSpline, "__call__"))
def test_constant_attitude(xp):
    dtype = xpx.default_dtype(xp)
    times = xp.arange(10, dtype=dtype)
    rotations = Rotation.from_rotvec(xp.ones((10, 3), dtype=dtype))
    spline = RotationSpline(times, rotations)

    times_check = xp.linspace(-1, 11, 50, dtype=dtype)
    rtol = 1e-15 if dtype == xp.float64 else 1e-6
    atol = 1e-16 if dtype == xp.float64 else 1e-6

    xp_assert_close(
        spline(times_check).as_rotvec(),
        xp.ones((50, 3), dtype=dtype),
        rtol=rtol,
    )
    xp_assert_close(
        spline(times_check, 1),
        xp.zeros((50, 3), dtype=dtype),
        atol=atol,
    )
    xp_assert_close(
        spline(times_check, 2),
        xp.zeros((50, 3), dtype=dtype),
        atol=atol,
    )

    xp_assert_close(
        spline(5.5).as_rotvec(),
        xp.ones((3,), dtype=dtype),
        rtol=rtol,
    )
    xp_assert_close(
        spline(5.5, 1),
        xp.zeros((3,), dtype=dtype),
        atol=atol,
    )
    xp_assert_close(
        spline(5.5, 2),
        xp.zeros((3,), dtype=dtype),
        atol=atol,
    )


@make_xp_test_case((RotationSpline, "__init__"), (RotationSpline, "__call__"))
def test_spline_properties(xp):
    dtype = xpx.default_dtype(xp)
    times = xp.asarray([0, 5, 15, 27], dtype=dtype)
    angles = xp.asarray(
        [[-5, 10, 27], [3, 5, 38], [-12, 10, 25], [-15, 20, 11]],
        dtype=dtype,
    )

    rotations = Rotation.from_euler('xyz', angles, degrees=True)
    spline = RotationSpline(times, rotations)

    rtol_euler = 1e-7 if dtype == xp.float64 else 1e-5
    xp_assert_close(
        spline(times).as_euler('xyz', degrees=True), angles, rtol=rtol_euler
    )
    xp_assert_close(
        spline(0).as_euler('xyz', degrees=True), angles[0, :], rtol=rtol_euler
    )

    if dtype == xp.float64:
        h = 1e-8
        rv0 = spline(times).as_rotvec()
        rvm = spline(times - h).as_rotvec()
        rvp = spline(times + h).as_rotvec()
        # rtol bumped from 1e-15 to 1.5e-15 in gh18414 for linux 32 bit
        xp_assert_close(rv0, 0.5 * (rvp + rvm), rtol=1.5e-15)

        r0 = spline(times, 1)
        rm = spline(times - h, 1)
        rp = spline(times + h, 1)
        xp_assert_close(r0, 0.5 * (rm + rp), rtol=1e-14)

        a0 = spline(times, 2)
        am = spline(times - h, 2)
        ap = spline(times + h, 2)
        xp_assert_close(a0, am, rtol=1e-7)
        xp_assert_close(a0, ap, rtol=1e-7)
    else:
        h = 1e-3
        rv0 = spline(times).as_rotvec()
        rvm = spline(times - h).as_rotvec()
        rvp = spline(times + h).as_rotvec()
        xp_assert_close(rv0, 0.5 * (rvp + rvm), rtol=1e-4, atol=1e-5)

        r0 = spline(times, 1)
        rm = spline(times - h, 1)
        rp = spline(times + h, 1)
        xp_assert_close(r0, 0.5 * (rm + rp), rtol=1e-4, atol=1e-5)

        a0 = spline(times, 2)
        am = spline(times - h, 2)
        ap = spline(times + h, 2)
        xp_assert_close(a0, am, rtol=1e-2, atol=1e-4)
        xp_assert_close(a0, ap, rtol=1e-2, atol=1e-4)


@make_xp_test_case((RotationSpline, "__init__"), (RotationSpline, "__call__"))
def test_error_handling(xp):
    r_single = Rotation.from_quat(xp.asarray(Rotation.random().as_quat()))
    with pytest.raises(ValueError):
        RotationSpline([1.0], r_single)

    r = Rotation.from_quat(xp.asarray(Rotation.random(10).as_quat()))
    t = xp.reshape(xp.arange(10), (5, 2))
    with pytest.raises(ValueError):
        RotationSpline(t, r)

    t = xp.arange(9)
    with pytest.raises(ValueError):
        RotationSpline(t, r)

    t = xp.asarray([0, 1, 2, 3, 4, 0, 6, 7, 8, 9])
    with pytest.raises(ValueError):
        RotationSpline(t, r)

    t = xp.arange(10)
    s = RotationSpline(t, r)
    with pytest.raises(ValueError):
        s(10, -1)

    with pytest.raises(ValueError):
        s(xp.reshape(xp.arange(10), (5, 2)))

    r = Rotation.from_quat(xp.asarray([[[0.0, 0, 0, 1], [1, 0, 0, 0]]]))
    t = xp.arange(2)
    with pytest.raises(ValueError):
        RotationSpline(t, r)  # More than 2 dimensions


@make_xp_test_case((RotationSpline, "__init__"), (RotationSpline, "__call__"))
@pytest.mark.parametrize("dtype_name", ["float32", "float64"])
def test_dtype_and_pickle(xp, dtype_name):
    dtype = getattr(xp, dtype_name)
    times = xp.asarray([0, 5, 15, 27], dtype=dtype)
    angles = xp.asarray(
        [[-5, 10, 27], [3, 5, 38], [-12, 10, 25], [-15, 20, 11]],
        dtype=dtype,
    )
    rotations = Rotation.from_euler('xyz', angles, degrees=True)
    spline = RotationSpline(times, rotations)
    # PPoly internally casts float32 inputs/coefficients to float64.
    expected_dtype = spline.interpolator.c.dtype

    t_eval = xp.asarray([2.5, 10.0, 20.0], dtype=dtype)
    rot_out = spline(t_eval)
    rate_out = spline(t_eval, 1)
    acc_out = spline(t_eval, 2)

    assert array_namespace(rot_out.as_quat()) is xp
    assert array_namespace(rate_out) is xp
    assert array_namespace(acc_out) is xp
    assert rot_out.as_quat().dtype == expected_dtype
    assert rate_out.dtype == expected_dtype
    assert acc_out.dtype == expected_dtype

    spline_unpickled = pickle.loads(pickle.dumps(spline))
    xp_assert_close(spline_unpickled(t_eval).as_quat(), rot_out.as_quat())
    xp_assert_close(spline_unpickled(t_eval, 1), rate_out)
    xp_assert_close(spline_unpickled(t_eval, 2), acc_out)

    # 0-d xp array scalar time evaluation
    t0 = xp.asarray(10.0, dtype=dtype)
    xp_assert_close(spline(t0).as_quat(), spline(10.0).as_quat())
    xp_assert_close(spline(t0, 1), spline(10.0, 1))
    xp_assert_close(spline(t0, 2), spline(10.0, 2))


@make_xp_test_case((RotationSpline, "__init__"), (RotationSpline, "__call__"))
def test_small_rotation_vectors(xp):
    # Exercise small-angle Taylor branches (norm <= 1e-4)
    dtype = xpx.default_dtype(xp)
    rv = xp.asarray([[0.0, 0.0, 0.0], [1e-6, -2e-6, 3e-6],
                     [2e-6, -4e-6, 6e-6], [3e-6, -6e-6, 9e-6]], dtype=dtype)
    times = xp.asarray([0.0, 1.0, 2.0, 3.0], dtype=dtype)
    rotations = Rotation.from_rotvec(rv)
    spline = RotationSpline(times, rotations)
    atol = 1e-12 if dtype == xp.float64 else 1e-6
    xp_assert_close(spline(times).as_rotvec(), rv, atol=atol)
    xp_assert_close(spline(1.5, 2), xp.zeros((3,), dtype=dtype), atol=atol)


@make_xp_test_case((RotationSpline, "__init__"), (RotationSpline, "__call__"))
def test_spline_3_rotations(xp):
    # Regression test: len(rotations) == 3 passes empty A/B (shape (0, 3, 3))
    # to _create_block_3_diagonal_matrix with m == 3.
    dtype = xpx.default_dtype(xp)
    times_np = np.array([0.0, 2.0, 5.0])
    angles_np = np.array([[0.0, 0.0, 0.0], [10.0, -5.0, 20.0], [-15.0, 12.0, 5.0]])
    rot_np = Rotation.from_euler('xyz', angles_np, degrees=True)
    ref = RotationSpline(times_np, rot_np)

    times = xp.asarray(times_np, dtype=dtype)
    rotations = Rotation.from_euler('xyz', xp.asarray(angles_np, dtype=dtype),
                                    degrees=True)
    spline = RotationSpline(times, rotations)

    t_check_np = np.array([0.0, 1.0, 2.0, 3.5, 5.0])
    t_check = xp.asarray(t_check_np, dtype=dtype)
    rtol = 1e-12 if dtype == xp.float64 else 1e-5
    atol = 1e-12 if dtype == xp.float64 else 1e-5

    xp_assert_close(spline(t_check).as_quat(),
                    xp.asarray(ref(t_check_np).as_quat(), dtype=dtype),
                    rtol=rtol, atol=atol)
    xp_assert_close(spline(t_check, 1),
                    xp.asarray(ref(t_check_np, 1), dtype=dtype),
                    rtol=rtol, atol=atol)
    xp_assert_close(spline(t_check, 2),
                    xp.asarray(ref(t_check_np, 2), dtype=dtype),
                    rtol=rtol, atol=atol)
    xp_assert_close(spline(2.0).as_quat(),
                    xp.asarray(ref(2.0).as_quat(), dtype=dtype),
                    rtol=rtol, atol=atol)
    xp_assert_close(spline(2.0, 1),
                    xp.asarray(ref(2.0, 1), dtype=dtype),
                    rtol=rtol, atol=atol)
    xp_assert_close(spline(2.0, 2),
                    xp.asarray(ref(2.0, 2), dtype=dtype),
                    rtol=rtol, atol=atol)

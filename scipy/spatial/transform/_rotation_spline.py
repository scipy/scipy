from scipy._lib._array_api import (
    array_namespace, xp_capabilities, xp_copy, xp_device, xp_promote, xp_ravel,
)
import scipy._external.array_api_extra as xpx
from scipy.linalg import solve_banded
from ._rotation import Rotation


def _create_skew_matrix(x, xp=None):
    """Create skew-symmetric matrices corresponding to vectors.

    Parameters
    ----------
    x : ndarray, shape (n, 3)
        Set of vectors.

    Returns
    -------
    ndarray, shape (n, 3, 3)
    """
    xp = array_namespace(x) if xp is None else xp
    x = xp.asarray(x)
    zero = xp.zeros_like(x[:, 0])
    row0 = xp.stack([zero, -x[:, 2], x[:, 1]], axis=-1)
    row1 = xp.stack([x[:, 2], zero, -x[:, 0]], axis=-1)
    row2 = xp.stack([-x[:, 1], x[:, 0], zero], axis=-1)
    return xp.stack([row0, row1, row2], axis=-2)


def _matrix_vector_product_of_stacks(A, b, xp=None):
    """Compute the product of stack of matrices and vectors."""
    xp = array_namespace(A, b) if xp is None else xp
    return (A @ b[..., None])[..., 0]


def _angular_rate_to_rotvec_dot_matrix(rotvecs, xp=None):
    """Compute matrices to transform angular rates to rot. vector derivatives.

    The matrices depend on the current attitude represented as a rotation
    vector.

    Parameters
    ----------
    rotvecs : ndarray, shape (n, 3)
        Set of rotation vectors.

    Returns
    -------
    ndarray, shape (n, 3, 3)
    """
    xp = array_namespace(rotvecs) if xp is None else xp
    rotvecs = xp_promote(rotvecs, force_floating=True, xp=xp)
    norm = xp.linalg.vector_norm(rotvecs, axis=1)
    mask = norm > 1e-4
    safe_nm = xp.where(mask, norm, xp.ones_like(norm))
    k = xp.where(
        mask,
        (1.0 - 0.5 * safe_nm / xp.tan(0.5 * safe_nm)) / safe_nm**2,
        1.0 / 12.0 + 1.0 / 720.0 * norm**2,
    )

    skew = _create_skew_matrix(rotvecs, xp=xp)
    eye = xp.eye(3, dtype=rotvecs.dtype, device=xp_device(rotvecs))
    return eye + 0.5 * skew + k[:, None, None] * (skew @ skew)


def _rotvec_dot_to_angular_rate_matrix(rotvecs, xp=None):
    """Compute matrices to transform rot. vector derivatives to angular rates.

    The matrices depend on the current attitude represented as a rotation
    vector.

    Parameters
    ----------
    rotvecs : ndarray, shape (n, 3)
        Set of rotation vectors.

    Returns
    -------
    ndarray, shape (n, 3, 3)
    """
    xp = array_namespace(rotvecs) if xp is None else xp
    rotvecs = xp_promote(rotvecs, force_floating=True, xp=xp)
    norm = xp.linalg.vector_norm(rotvecs, axis=1)
    mask = norm > 1e-4
    safe_nm = xp.where(mask, norm, xp.ones_like(norm))
    k1 = xp.where(
        mask,
        (1.0 - xp.cos(safe_nm)) / safe_nm**2,
        0.5 - norm**2 / 24.0,
    )
    k2 = xp.where(
        mask,
        (safe_nm - xp.sin(safe_nm)) / safe_nm**3,
        1.0 / 6.0 - norm**2 / 120.0,
    )

    skew = _create_skew_matrix(rotvecs, xp=xp)
    eye = xp.eye(3, dtype=rotvecs.dtype, device=xp_device(rotvecs))
    return (
        eye
        - k1[:, None, None] * skew
        + k2[:, None, None] * (skew @ skew)
    )


def _angular_acceleration_nonlinear_term(rotvecs, rotvecs_dot, xp=None):
    """Compute the non-linear term in angular acceleration.

    The angular acceleration contains a quadratic term with respect to
    the derivative of the rotation vector. This function computes that.

    Parameters
    ----------
    rotvecs : ndarray, shape (n, 3)
        Set of rotation vectors.
    rotvecs_dot : ndarray, shape (n, 3)
        Set of rotation vector derivatives.

    Returns
    -------
    ndarray, shape (n, 3)
    """
    xp = array_namespace(rotvecs, rotvecs_dot) if xp is None else xp
    rotvecs, rotvecs_dot = xp_promote(rotvecs, rotvecs_dot, force_floating=True, xp=xp)
    norm = xp.linalg.vector_norm(rotvecs, axis=1)
    dp = xp.sum(rotvecs * rotvecs_dot, axis=1, keepdims=True)
    cp = xp.linalg.cross(rotvecs, rotvecs_dot)
    ccp = xp.linalg.cross(rotvecs, cp)
    dccp = xp.linalg.cross(rotvecs_dot, cp)

    mask = norm > 1e-4
    safe_nm = xp.where(mask, norm, xp.ones_like(norm))
    k1 = xp.where(
        mask,
        (-safe_nm * xp.sin(safe_nm) - 2.0 * (xp.cos(safe_nm) - 1.0)) / safe_nm**4,
        1.0 / 12.0 - norm**2 / 180.0,
    )
    k2 = xp.where(
        mask,
        (-2.0 * safe_nm + 3.0 * xp.sin(safe_nm) - safe_nm * xp.cos(safe_nm))
        / safe_nm**5,
        -1.0 / 60.0 + norm**2 / 12604.0,
    )
    k3 = xp.where(
        mask,
        (safe_nm - xp.sin(safe_nm)) / safe_nm**3,
        1.0 / 6.0 - norm**2 / 120.0,
    )

    k1 = k1[:, None]
    k2 = k2[:, None]
    k3 = k3[:, None]

    return dp * (k1 * cp + k2 * ccp) + k3 * dccp


def _compute_angular_rate(rotvecs, rotvecs_dot, xp=None):
    """Compute angular rates given rotation vectors and its derivatives.

    Parameters
    ----------
    rotvecs : ndarray, shape (n, 3)
        Set of rotation vectors.
    rotvecs_dot : ndarray, shape (n, 3)
        Set of rotation vector derivatives.

    Returns
    -------
    ndarray, shape (n, 3)
    """
    xp = array_namespace(rotvecs, rotvecs_dot) if xp is None else xp
    return _matrix_vector_product_of_stacks(
        _rotvec_dot_to_angular_rate_matrix(rotvecs, xp=xp), rotvecs_dot, xp=xp
    )


def _compute_angular_acceleration(rotvecs, rotvecs_dot, rotvecs_dot_dot, xp=None):
    """Compute angular acceleration given rotation vector and its derivatives.

    Parameters
    ----------
    rotvecs : ndarray, shape (n, 3)
        Set of rotation vectors.
    rotvecs_dot : ndarray, shape (n, 3)
        Set of rotation vector derivatives.
    rotvecs_dot_dot : ndarray, shape (n, 3)
        Set of rotation vector second derivatives.

    Returns
    -------
    ndarray, shape (n, 3)
    """
    xp = array_namespace(rotvecs, rotvecs_dot, rotvecs_dot_dot) if xp is None else xp
    return (
        _compute_angular_rate(rotvecs, rotvecs_dot_dot, xp=xp)
        + _angular_acceleration_nonlinear_term(rotvecs, rotvecs_dot, xp=xp)
    )


def _create_block_3_diagonal_matrix(A, B, d, xp=None):
    """Create a 3-diagonal block matrix as banded.

    The matrix has the following structure:

        DB...
        ADB..
        .ADB.
        ..ADB
        ...AD

    The blocks A, B and D are 3-by-3 matrices. The D matrices has the form
    d * I.

    Parameters
    ----------
    A : ndarray, shape (n, 3, 3)
        Stack of A blocks.
    B : ndarray, shape (n, 3, 3)
        Stack of B blocks.
    d : ndarray, shape (n + 1,)
        Values for diagonal blocks.

    Returns
    -------
    ndarray, shape (11, 3 * (n + 1))
        Matrix in the banded form as used by `scipy.linalg.solve_banded`.
    """
    xp = array_namespace(A, B, d) if xp is None else xp
    A, B, d = xp_promote(A, B, d, force_floating=True, xp=xp)
    n = A.shape[0]
    m = 3 * d.shape[0]
    result = xp.zeros((11, m), dtype=A.dtype, device=xp_device(A))
    if n > 0:
        for r in range(3):
            for c in range(3):
                result = xpx.at(result)[8 + r - c, c:3 * n:3].set(A[:, r, c])
                result = xpx.at(result)[2 + r - c, 3 + c::3].set(B[:, r, c])
    diag_rep = xp.reshape(xp.stack([d, d, d], axis=-1), (-1,))
    result = xpx.at(result)[5, :].set(diag_rep)
    return result


@xp_capabilities(
    cpu_only=True,
    jax_jit=False,
    skip_backends=[("dask.array", "missing linalg.cross function")],
)
class RotationSpline:
    """Interpolate rotations with continuous angular rate and acceleration.

    The rotation vectors between each consecutive orientation are cubic
    functions of time and it is guaranteed that angular rate and acceleration
    are continuous. Such interpolation are analogous to cubic spline
    interpolation.

    Refer to [1]_ for math and implementation details.

    Parameters
    ----------
    times : array_like, shape (N,)
        Times of the known rotations. At least 2 times must be specified.
    rotations : `Rotation` instance
        Rotations to perform the interpolation between. Must contain N
        rotations.

    Methods
    -------
    __call__

    References
    ----------
    .. [1] `Smooth Attitude Interpolation
            <https://github.com/scipy/scipy/files/2932755/attitude_interpolation.pdf>`_

    Examples
    --------
    >>> from scipy.spatial.transform import Rotation, RotationSpline
    >>> import numpy as np

    Define the sequence of times and rotations from the Euler angles:

    >>> times = [0, 10, 20, 40]
    >>> angles = [[-10, 20, 30], [0, 15, 40], [-30, 45, 30], [20, 45, 90]]
    >>> rotations = Rotation.from_euler('XYZ', angles, degrees=True)

    Create the interpolator object:

    >>> spline = RotationSpline(times, rotations)

    Interpolate the Euler angles, angular rate and acceleration:

    >>> angular_rate = np.rad2deg(spline(times, 1))
    >>> angular_acceleration = np.rad2deg(spline(times, 2))
    >>> times_plot = np.linspace(times[0], times[-1], 100)
    >>> angles_plot = spline(times_plot).as_euler('XYZ', degrees=True)
    >>> angular_rate_plot = np.rad2deg(spline(times_plot, 1))
    >>> angular_acceleration_plot = np.rad2deg(spline(times_plot, 2))

    On this plot you see that Euler angles are continuous and smooth:

    >>> import matplotlib.pyplot as plt
    >>> plt.plot(times_plot, angles_plot)
    >>> plt.plot(times, angles, 'x')
    >>> plt.title("Euler angles")
    >>> plt.show()

    The angular rate is also smooth:

    >>> plt.plot(times_plot, angular_rate_plot)
    >>> plt.plot(times, angular_rate, 'x')
    >>> plt.title("Angular rate")
    >>> plt.show()

    The angular acceleration is continuous, but not smooth. Also note that
    the angular acceleration is not a piecewise-linear function, because
    it is different from the second derivative of the rotation vector (which
    is a piecewise-linear function as in the cubic spline).

    >>> plt.plot(times_plot, angular_acceleration_plot)
    >>> plt.plot(times, angular_acceleration, 'x')
    >>> plt.title("Angular acceleration")
    >>> plt.show()
    """
    # Parameters for the solver for angular rate.
    MAX_ITER = 10
    TOL = 1e-9

    def _solve_for_angular_rates(self, dt, angular_rates, rotvecs, xp):
        angular_rate_first = xp_copy(angular_rates[0, :], xp=xp)

        A = _angular_rate_to_rotvec_dot_matrix(rotvecs, xp=xp)
        A_inv = _rotvec_dot_to_angular_rate_matrix(rotvecs, xp=xp)
        M = _create_block_3_diagonal_matrix(
            2 * A_inv[1:-1, ...] / dt[1:-1, None, None],
            2 * A[1:-1, ...] / dt[1:-1, None, None],
            4 * (1 / dt[:-1] + 1 / dt[1:]),
            xp=xp,
        )

        b0 = 6 * (rotvecs[:-1, :] * dt[:-1, None] ** -2 +
                  rotvecs[1:, :] * dt[1:, None] ** -2)
        b0 = xpx.at(b0)[0, :].subtract(
            2 / dt[0] * (A_inv[0, ...] @ angular_rate_first)
        )
        b0 = xpx.at(b0)[-1, :].subtract(
            2 / dt[-1] * (A[-1, ...] @ angular_rates[-1, :])
        )

        for iteration in range(self.MAX_ITER):
            rotvecs_dot = _matrix_vector_product_of_stacks(A, angular_rates, xp=xp)
            delta_beta = _angular_acceleration_nonlinear_term(
                rotvecs[:-1, :], rotvecs_dot[:-1, :], xp=xp
            )
            b = b0 - delta_beta
            angular_rates_new = solve_banded((5, 5), M, xp_ravel(b, xp=xp))
            angular_rates_new = xp.reshape(angular_rates_new, (-1, 3))

            delta = xp.abs(angular_rates_new - angular_rates[:-1, :])
            angular_rates = xpx.at(angular_rates)[:-1, :].set(angular_rates_new)
            if xp.all(delta < self.TOL * (1 + xp.abs(angular_rates_new))):
                break

        rotvecs_dot = _matrix_vector_product_of_stacks(A, angular_rates, xp=xp)
        angular_rates = xp.concat(
            (angular_rate_first[None, :], angular_rates[:-1, :]), axis=0
        )

        return angular_rates, rotvecs_dot

    def __init__(self, times, rotations):
        from scipy.interpolate import PPoly

        if rotations.single:
            raise ValueError("`rotations` must be a sequence of rotations.")

        if len(rotations.shape) > 1:
            raise ValueError(
                "Rotations with more than 1 leading dimension are not supported."
            )

        if len(rotations) == 1:
            raise ValueError("`rotations` must contain at least 2 rotations.")

        q = rotations.as_quat()
        xp = array_namespace(q)
        times = xp.asarray(times, dtype=q.dtype, device=xp_device(q))
        if times.ndim != 1:
            raise ValueError("`times` must be 1-dimensional.")

        if times.shape[0] != len(rotations):
            raise ValueError("Expected number of rotations to be equal to "
                             "number of timestamps given, "
                             f"got {len(rotations)} rotations "
                             f"and {times.shape[0]} timestamps.")

        dt = xp.diff(times)
        if xp.any(dt <= 0):
            raise ValueError("Values in `times` must be in a strictly "
                             "increasing order.")

        rotvecs = (rotations[:-1].inv() * rotations[1:]).as_rotvec()
        angular_rates = rotvecs / dt[:, None]

        if len(rotations) == 2:
            rotvecs_dot = angular_rates
        else:
            angular_rates, rotvecs_dot = self._solve_for_angular_rates(
                dt, angular_rates, rotvecs, xp=xp
            )

        dt = dt[:, None]
        c0 = (-2 * rotvecs + dt * angular_rates + dt * rotvecs_dot) / dt ** 3
        c1 = (3 * rotvecs - 2 * dt * angular_rates - dt * rotvecs_dot) / dt ** 2
        c2 = angular_rates
        c3 = xp.zeros_like(angular_rates)
        coeff = xp.stack([c0, c1, c2, c3], axis=0)

        self.times = times
        self.rotations = rotations
        self.interpolator = PPoly(coeff, times)

    def __call__(self, times, order=0):
        """Compute interpolated values.

        Parameters
        ----------
        times : float or array_like
            Times of interest.
        order : {0, 1, 2}, optional
            Order of differentiation:

            * 0 (default) : return Rotation
            * 1 : return the angular rate in rad/sec
            * 2 : return the angular acceleration in rad/sec/sec

        Returns
        -------
        Interpolated Rotation, angular rate or acceleration.
        """
        if order not in [0, 1, 2]:
            raise ValueError("`order` must be 0, 1 or 2.")

        xp = array_namespace(self.times)
        times = xp.asarray(times, dtype=self.times.dtype, device=xp_device(self.times))
        if times.ndim > 1:
            raise ValueError("`times` must be at most 1-dimensional.")

        single_time = times.ndim == 0
        times = xpx.atleast_nd(times, ndim=1, xp=xp)

        rotvecs = self.interpolator(times)
        if order == 0:
            index = xp.searchsorted(self.times, times, side='right')
            index = xp.clip(index - 1, 0, self.times.shape[0] - 2)
            result = self.rotations[index] * Rotation.from_rotvec(rotvecs)
        elif order == 1:
            rotvecs_dot = self.interpolator(times, 1)
            result = _compute_angular_rate(rotvecs, rotvecs_dot, xp=xp)
        elif order == 2:
            rotvecs_dot = self.interpolator(times, 1)
            rotvecs_dot_dot = self.interpolator(times, 2)
            result = _compute_angular_acceleration(rotvecs, rotvecs_dot,
                                                   rotvecs_dot_dot, xp=xp)
        else:
            assert False

        if single_time:
            result = result[0] if order == 0 else result[0, :]

        return result

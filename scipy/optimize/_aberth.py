"""Aberth-Ehrlich polynomial root finder."""

from collections import deque

import numpy as np

from scipy.optimize._optimize import OptimizeResult

__all__ = ["aberth"]


def _validate_polynomial(p):
    p_orig = np.asarray(p)

    if p_orig.ndim != 1:
        raise ValueError("p must be a one-dimensional array of coefficients")
    if p_orig.size < 2:
        raise ValueError("p must contain at least two coefficients")
    if not np.issubdtype(p_orig.dtype, np.number):
        raise TypeError("p must contain numeric coefficients")
    if not np.all(np.isfinite(p_orig)):
        raise ValueError("p must contain only finite values")

    is_real = np.isrealobj(p_orig)

    nonzero = np.nonzero(p_orig)[0]
    if nonzero.size == 0:
        raise ValueError("p must contain at least one nonzero coefficient")
    p_trimmed = p_orig[nonzero[0]:]
    if p_trimmed.size < 2:
        raise ValueError("p must have degree at least one")

    return p_trimmed.astype(np.complex128, copy=False), is_real


def _fujiwara_bound(p):
    """Fujiwara bound on the moduli of the roots of p."""
    n = p.size - 1
    ratios = np.abs(p[1:] / p[0])
    k = np.arange(1, n + 1)
    return np.max(2.0 * (ratios ** (1.0 / k)))


def _initial_guesses(p, x0, *, is_real):
    degree = p.size - 1

    if x0 is not None:
        x0 = np.asarray(x0, dtype=np.complex128)
        if x0.ndim != 1 or x0.size != degree:
            raise ValueError("x0 must be one-dimensional with length len(p) - 1")
        if not np.all(np.isfinite(x0)):
            raise ValueError("x0 must contain only finite values")
        if np.unique(x0).size != x0.size:
            raise ValueError("x0 must contain distinct initial guesses")
        return x0

    radius = _fujiwara_bound(p)
    angles = 2.0 * np.pi * np.arange(degree) / degree
    if is_real:
        angles = angles + np.pi / degree
    return radius * np.exp(1j * angles)


def _aberth_iteration(f, fp, z0, *, tol, maxiter):
    z = np.asarray(z0, dtype=np.complex128).copy()
    if z.ndim != 1:
        raise ValueError("z0 must be one-dimensional")
    if np.unique(z).size != z.size:
        raise ValueError("z0 must contain distinct values")

    # maxlen=4 catches period-2 and period-4 cycles
    history = deque(maxlen=4)
    best_alpha = np.inf
    stall = 0
    nfev = 0

    for iteration in range(1, maxiter + 1):
        fz = np.asarray(f(z), dtype=np.complex128)
        fpz = np.asarray(fp(z), dtype=np.complex128)
        nfev += 2

        if np.any(fpz == 0):
            raise RuntimeError("derivative vanished at an iterate")

        alpha = -fz / fpz

        dx = z[:, None] - z[None, :]
        np.fill_diagonal(dx, np.inf)
        with np.errstate(divide="ignore", invalid="ignore"):
            beta = np.sum(1.0 / dx, axis=1)

        step = alpha / (1.0 + alpha * beta)
        z = z + step

        if not np.all(np.isfinite(z)):
            raise RuntimeError("Aberth iteration produced non-finite values")

        if np.all(np.abs(step) <= tol * np.maximum(1.0, np.abs(z))):
            return z, True, iteration, nfev

        max_alpha = np.max(np.abs(alpha))

        # Skip cycle check during convergence to avoid false positives
        if max_alpha > 1e-6:
            for previous in history:
                if np.allclose(z, previous, rtol=1e-8, atol=1e-12):
                    raise RuntimeError("Aberth iteration entered a periodic cycle")
        history.append(z.copy())

        # Track alpha (Newton step) not step (repulsion-influenced)
        if max_alpha < best_alpha * (1.0 - 1e-6) or max_alpha < 1e-8:
            best_alpha = max_alpha
            stall = 0
        else:
            stall += 1
            if stall >= 50 and max_alpha > 1e-6:
                raise RuntimeError("Aberth iteration stagnated")

    raise RuntimeError(f"Aberth iteration failed to converge in {maxiter} iterations")


def aberth(p, x0=None, *, tol=1e-12, maxiter=100, full_output=False):
    """Find the roots of a polynomial using the Aberth-Ehrlich method.

    Parameters
    ----------
    p : array_like
        One-dimensional array of polynomial coefficients in descending order.
    x0 : array_like, optional
        Initial root estimates. Must have length ``len(p) - 1``.
    tol : float, optional
        Relative convergence tolerance. Default is 1e-12.
    maxiter : int, optional
        Maximum number of Aberth iterations. Default is 100.
    full_output : bool, optional
        If True, return ``(roots, info)`` where ``info`` is an ``OptimizeResult``.

    Returns
    -------
    roots : ndarray of complex
        Array of length ``len(p) - 1`` containing all roots of ``p``.
    info : OptimizeResult, optional
        Only returned when ``full_output=True``.

    Raises
    ------
    ValueError
        If ``p`` is invalid or ``x0`` has the wrong shape.
    RuntimeError
        If the iteration encounters a zero derivative, produces non-finite 
        values, enters a periodic cycle, stagnates, or fails to converge.

    Notes
    -----
    The repulsion term is vectorized and costs O(n^2) memory per iteration.
    For polynomials with repeated roots, convergence is linear.

    References
    ----------
    .. [1] O. Aberth, "Iteration methods for finding all zeros of a 
           polynomial simultaneously", Mathematics of Computation, 27(122), 339-344 (1973).
    .. [2] L. W. Ehrlich, "A modified Newton method for polynomials", 
           Communications of the ACM, 10(2), 107-108 (1967).
    .. [3] D. A. Bini, "Numerical computation of polynomial zeros by 
           means of Aberth's method", Numerical Algorithms, 13, 179-200 (1996).

    Examples
    --------
    >>> import numpy as np
    >>> from scipy.optimize import aberth
    >>> roots = aberth([1, -6, 11, -6])
    >>> np.sort_complex(roots)
    array([1.+0.j, 2.+0.j, 3.+0.j])
    """
    if tol < 0:
        raise ValueError("tol must be non-negative")
    if maxiter < 1:
        raise ValueError("maxiter must be positive")

    p_arr, is_real = _validate_polynomial(p)
    dp = np.polyder(p_arr)
    z0 = _initial_guesses(p_arr, x0, is_real=is_real)

    roots, converged, iterations, nfev = _aberth_iteration(
        lambda z: np.polyval(p_arr, z),
        lambda z: np.polyval(dp, z),
        z0,
        tol=tol,
        maxiter=maxiter,
    )

    if full_output:
        info = OptimizeResult(
            roots=roots,
            converged=converged,
            iterations=iterations,
            function_calls=nfev,
        )
        return roots, info

    return roots
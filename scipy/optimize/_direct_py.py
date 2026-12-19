import math
from collections.abc import Callable, Iterable

import numpy as np
from numpy.typing import DTypeLike
from scipy.optimize._optimize import OptimizeResult
from ._constraints import old_bound_to_new, Bounds
from ._direct import minimize as _direct  # pyrefly: ignore[missing-module-attribute]

__all__ = ['direct']


def _validate_direct_inputs(
    bounds, maxfun, maxiter, locally_biased, f_min_rtol, vol_tol, len_tol,
    func, args, callback, eps, f_min,
):
    if not callable(func):
        raise TypeError("func must be callable")
    if not isinstance(args, tuple):
        raise TypeError("args must be a tuple")
    if callback is not None and not callable(callback):
        raise TypeError("callback must be callable")

    if not isinstance(bounds, Bounds):
        if isinstance(bounds, (list, tuple)):
            lb, ub = old_bound_to_new(bounds)
            bounds = Bounds(lb, ub)
        else:
            raise ValueError("bounds must be a sequence or instance of Bounds class")

    lb = np.ascontiguousarray(bounds.lb, dtype=np.float64)
    ub = np.ascontiguousarray(bounds.ub, dtype=np.float64)
    if lb.ndim != 1 or ub.ndim != 1 or lb.shape != ub.shape:
        raise ValueError("lower and upper bounds must be 1-D arrays of equal length")
    if lb.size == 0:
        raise ValueError("DIRECT requires at least one dimension, got 0")
    if not np.all(lb < ub):
        raise ValueError('Bounds are not consistent min < max')
    if np.any(np.isinf(lb)) or np.any(np.isinf(ub)):
        raise ValueError("Bounds must not be inf.")

    if vol_tol < 0 or vol_tol > 1:
        raise ValueError("vol_tol must be between 0 and 1.")
    if len_tol < 0 or len_tol > 1:
        raise ValueError("len_tol must be between 0 and 1.")
    if f_min_rtol < 0 or f_min_rtol > 1:
        raise ValueError("f_min_rtol must be between 0 and 1.")
    if not math.isfinite(eps) or eps < 0:
        raise ValueError("eps must be finite and non-negative.")
    if math.isnan(f_min):
        raise ValueError("f_min must not be NaN.")

    if maxfun is None:
        maxfun = 1000 * lb.shape[0]
    if not isinstance(maxfun, int):
        raise ValueError("maxfun must be of type int.")
    if maxfun <= 0:
        raise ValueError("maxfun must be > 0.")
    if maxfun > np.iinfo(np.intc).max:
        raise ValueError("maxfun is too large for the native solver.")
    if not isinstance(maxiter, int):
        raise ValueError("maxiter must be of type int.")
    if maxiter <= 0:
        raise ValueError("maxiter must be > 0.")
    if maxiter > np.iinfo(np.intc).max:
        raise ValueError("maxiter is too large for the native solver.")
    if not isinstance(locally_biased, bool):
        raise ValueError("locally_biased must be True or False.")

    return lb, ub, maxfun


def direct(
    func: Callable[..., float],
    bounds: Iterable | Bounds,
    *,
    args: tuple = (),
    eps: float = 1e-4,
    maxfun: int | None = None,
    maxiter: int = 1000,
    locally_biased: bool = True,
    f_min: float = -np.inf,
    f_min_rtol: float = 1e-4,
    vol_tol: float = 1e-16,
    len_tol: float = 1e-6,
    callback: Callable[[np.ndarray], object] | None = None,
    dtype: DTypeLike = np.float64,
) -> OptimizeResult:
    """
    Finds the global minimum of a function using the
    DIRECT algorithm.

    Parameters
    ----------
    func : callable
        The objective function to be minimized.
        ``func(x, *args) -> float``
        where ``x`` is a 1-D array with shape (n,) and ``args`` is a tuple of
        the fixed parameters needed to completely specify the function.
        NaN objective values are treated as positive infinity.
    bounds : sequence or `Bounds`
        Bounds for variables. There are two ways to specify the bounds:

        1. Instance of `Bounds` class.
        2. ``(min, max)`` pairs for each element in ``x``.

    args : tuple, optional
        Any additional fixed parameters needed to
        completely specify the objective function.
    eps : float, optional
        Minimal required difference of the objective function values
        between the current best hyperrectangle and the next potentially
        optimal hyperrectangle to be divided. In consequence, `eps` serves as a
        tradeoff between local and global search: the smaller, the more local
        the search becomes. Default is 1e-4.
    maxfun : int or None, optional
        Maximum number of objective function evaluations, including
        initialization. If `None`, use ``1000 * N``, where ``N`` is the
        number of dimensions. Must be positive and fit in a C ``int``.
        The budget may stop a subdivision before its sample pair is complete.
    maxiter : int, optional
        Maximum number of iterations. Must be positive. Default is 1000.
        Initialization counts as one iteration, and each subsequent iteration
        is one subdivision round.
    locally_biased : bool, optional
        If `True` (default), use the locally biased variant of the
        algorithm known as DIRECT_L. If `False`, use the original unbiased
        DIRECT algorithm. For hard problems with many local minima,
        `False` is recommended.
    f_min : float, optional
        Function value of the global optimum. Set this value only if the
        global optimum is known. Default is ``-np.inf``, so that this
        termination criterion is deactivated.
    f_min_rtol : float, optional
        Terminate the optimization once the relative error between the
        current best minimum `f` and the supplied global minimum `f_min`
        is smaller than `f_min_rtol`. This parameter is only used if
        `f_min` is also set. Must lie between 0 and 1. Default is 1e-4.
    vol_tol : float, optional
        Terminate the optimization once the volume of the hyperrectangle
        containing the lowest function value is smaller than `vol_tol`
        of the complete search space. Must lie between 0 and 1.
        Default is 1e-16.
    len_tol : float, optional
        If ``locally_biased=True``, terminate the optimization once the
        normalized maximal side length of the hyperrectangle containing
        the lowest function value is smaller than `len_tol`.
        If ``locally_biased=False``, terminate the optimization once half of
        the normalized diagonal of the hyperrectangle containing the lowest
        function value is smaller than `len_tol`. Must lie between 0 and 1.
        Default is 1e-6.
    callback : callable, optional
        Called as ``callback(xk)`` after each completed subdivision round
        unless a convergence, evaluation, or precision limit was reached.
        ``xk`` is the last evaluated point, not necessarily the best point.
    dtype : {numpy.float32, numpy.float64}, optional
        Arithmetic precision of the solver, objective and callback input
        arrays, and the returned ``x`` and ``fun``. Default is `numpy.float64`,
        regardless of the bounds' dtype. Single precision requires explicitly
        selecting `numpy.float32`. Finite objective values, bounds and options
        must be representable in the selected precision. An out-of-range
        finite objective value raises `OverflowError`.

    Returns
    -------
    res : OptimizeResult
        The optimization result represented as a ``OptimizeResult`` object.
        Important attributes are: ``x`` the solution array, ``fun`` the
        objective value as a scalar of the selected dtype, ``success`` a
        Boolean flag indicating if the optimizer exited successfully and
        ``message`` which describes the cause of the termination. See
        `OptimizeResult` for a description of other attributes. If no
        objective value below positive infinity was found, ``fun`` is positive
        infinity and ``x`` is the first sampled point. Precision exhaustion
        reports ``success=False`` with status 6. ``nit`` counts completed
        iterations; if the evaluation budget interrupts initialization or a
        subdivision round, that incomplete iteration is not counted.

    Notes
    -----
    DIviding RECTangles (DIRECT) is a deterministic global
    optimization algorithm capable of minimizing a black box function with
    its variables subject to lower and upper bound constraints by sampling
    potential solutions in the search space [1]_. The algorithm starts by
    normalising the search space to an n-dimensional unit hypercube.
    It normally samples the function at the center of this hypercube and at 2n
    (n is the number of variables) more points, 2 in each coordinate
    direction, subject to the `maxfun` limit. Using these function values,
    DIRECT then divides the domain into hyperrectangles, each having one of
    the sampling points as its center. In each iteration, DIRECT chooses
    some of the existing hyperrectangles to be further divided using `eps`.
    This division process continues until either the
    maximum number of iterations or maximum function evaluations allowed
    is reached, or the hyperrectangle containing the minimal value found
    so far becomes small enough. If `f_min` is specified, the optimization
    will stop once this function value is reached within a relative tolerance.
    The locally biased variant of DIRECT (originally called DIRECT_L) [2]_ is
    used by default. It makes the search more locally biased and more
    efficient for cases with only a few local minima.

    A note about termination criteria: `vol_tol` refers to the volume of the
    hyperrectangle containing the lowest function value found so far. This
    volume decreases exponentially with increasing dimensionality of the
    problem. Therefore `vol_tol` should be decreased to avoid premature
    termination of the algorithm for higher dimensions. This does not hold
    for `len_tol`: it refers either to the maximal side length
    (for ``locally_biased=True``) or half of the diagonal of the
    hyperrectangle (for ``locally_biased=False``).

    This code is based on the DIRECT 2.0.4 Fortran code by Gablonsky et al. at
    https://ctk.math.ncsu.edu/SOFTWARE/DIRECTv204.tar.gz .
    This original version was initially converted via f2c and then cleaned up
    and reorganized by Steven G. Johnson, August 2007, for the NLopt project.
    This implementation uses dynamically growing storage and has no fixed
    limit on the number of rectangles selected per iteration. A strict
    evaluation budget bounds objective calls, not the memory needed for
    selection or storage.

    Hyperrectangles are removed from further selection when subdivision
    cannot produce distinct samples along any axis at floating-point
    precision. When both samples round to the center, its objective value is
    reused without additional evaluations. If no rectangles remain eligible,
    the solver stops with status 6; this does not establish global convergence.

    Objective functions and callbacks receive independent, writable arrays
    that they may retain or modify without changing the solver's state. The
    bounds used for the search are fixed before the first objective call.
    Single-precision runs use float32 coordinates, scales, objective values,
    and selection arithmetic and need not follow the float64 evaluation order.
    The objective's own arithmetic is under the user's control. Positive
    options that round to zero raise `ValueError`.

    .. versionadded:: 1.9.0

    References
    ----------
    .. [1] Jones, D.R., Perttunen, C.D. & Stuckman, B.E. Lipschitzian
        optimization without the Lipschitz constant. J Optim Theory Appl
        79, 157-181 (1993).
    .. [2] Gablonsky, J., Kelley, C. A Locally-Biased form of the DIRECT
        Algorithm. Journal of Global Optimization 21, 27-37 (2001).

    Examples
    --------
    The following example is a 2-D problem with four local minima: minimizing
    the Styblinski-Tang function
    (https://en.wikipedia.org/wiki/Test_functions_for_optimization).

    >>> from scipy.optimize import direct, Bounds
    >>> def styblinski_tang(pos):
    ...     x, y = pos
    ...     return 0.5 * (x**4 - 16*x**2 + 5*x + y**4 - 16*y**2 + 5*y)
    >>> bounds = Bounds([-4., -4.], [4., 4.])
    >>> result = direct(styblinski_tang, bounds)
    >>> result.x, float(result.fun), result.nfev
    (array([-2.90321597, -2.90321597]), -78.3323279095383, 2000)

    The correct global minimum was found but with a large number of function
    evaluations (2000). Loosening the termination tolerances `vol_tol` and
    `len_tol` can be used to stop DIRECT earlier.

    >>> result = direct(styblinski_tang, bounds, len_tol=1e-3)
    >>> result.x, float(result.fun), result.nfev
    (array([-2.9044353, -2.9044353]), -78.33230330754142, 173)

    """
    dtype = np.dtype(dtype)
    if dtype not in (np.dtype(np.float32), np.dtype(np.float64)):
        raise ValueError("dtype must be numpy.float32 or numpy.float64.")
    lb, ub, maxfun = _validate_direct_inputs(
        bounds, maxfun, maxiter, locally_biased, f_min_rtol, vol_tol, len_tol,
        func, args, callback, eps, f_min,
    )
    if dtype == np.dtype(np.float32):
        limit = np.finfo(np.float32).max
        if np.any(np.abs(lb) > limit) or np.any(np.abs(ub) > limit):
            raise ValueError("bounds cannot be represented in float32.")
        lb = np.ascontiguousarray(lb, dtype=dtype)
        ub = np.ascontiguousarray(ub, dtype=dtype)

    return OptimizeResult(**_direct(
        func, lb, ub, args=args, eps=eps, maxfun=maxfun, maxiter=maxiter,
        locally_biased=locally_biased, f_min=f_min, f_min_rtol=f_min_rtol,
        vol_tol=vol_tol, len_tol=len_tol, callback=callback,
    ))

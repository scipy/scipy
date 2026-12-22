"""
Locally Optimal Block Preconditioned Conjugate Gradient Method (LOBPCG).

References
----------
.. [1] A. V. Knyazev (2001),
       Toward the Optimal Preconditioned Eigensolver: Locally Optimal
       Block Preconditioned Conjugate Gradient Method.
       SIAM Journal on Scientific Computing 23, no. 2,
       pp. 517-541. :doi:`10.1137/S1064827500366124`

.. [2] A. V. Knyazev, I. Lashuk, M. E. Argentati, and E. Ovchinnikov (2007),
       Block Locally Optimal Preconditioned Eigenvalue Xolvers (BLOPEX)
       in hypre and PETSc.  :arxiv:`0705.2626`

.. [3] A. V. Knyazev's C and MATLAB implementations:
       https://github.com/lobpcg/blopex
"""

import os
import warnings
import numpy as np
from scipy.linalg import (inv, eigh, cho_factor, cho_solve,
                          cholesky, svdvals, LinAlgError)
from scipy.sparse.linalg._interface import LinearOperator
from scipy.sparse import issparse

__all__ = ["lobpcg"]


def _report_nonhermitian(M, name):
    """
    Report if `M` is not a Hermitian matrix given its type.
    """
    from scipy.linalg import norm

    md = M - M.T.conj()
    # Skip the finiteness check: this diagnostic must not raise on non-finite
    # values, which lobpcg itself reports, gh-27272.
    nmd = norm(md, 1, check_finite=False)
    tol = 10 * np.finfo(M.dtype).eps
    tol = max(tol, tol * norm(M, 1, check_finite=False))
    if nmd > tol:
        warnings.warn(
              f"Matrix {name} of the type {M.dtype} is not Hermitian: "
              f"condition: {nmd} < {tol} fails.",
              UserWarning, stacklevel=4
         )

def _as2d(ar):
    """
    If the input array is 2D return it, if it is 1D, append a dimension,
    making it a column vector.
    """
    if ar.ndim == 2:
        return ar
    else:  # Assume 1!
        aux = np.asarray(ar).reshape((ar.shape[0], 1))
        return aux


def _makeMatMat(m):
    if m is None:
        return None
    elif callable(m):
        return lambda v: m(v)
    else:
        return lambda v: m @ v


def _matmul_inplace(x, y, verbosityLevel=0):
    """Perform 'np.matmul' in-place if possible.

    If some sufficient conditions for inplace matmul are met, do so.
    Otherwise try inplace update and fall back to overwrite if that fails.
    """
    if x.flags["CARRAY"] and x.shape[1] == y.shape[1] and x.dtype == y.dtype:
        # conditions where we can guarantee that inplace updates will work;
        # i.e. x is not a view/slice, x & y have compatible dtypes, and the
        # shape of the result of x @ y matches the shape of x.
        np.matmul(x, y, out=x)
    else:
        # ideally, we'd have an exhaustive list of conditions above when
        # inplace updates are possible; since we don't, we opportunistically
        # try if it works, and fall back to overwriting if necessary
        try:
            np.matmul(x, y, out=x)
        except Exception:
            if verbosityLevel:
                warnings.warn(
                    "Inplace update of x = x @ y failed, "
                    "x needs to be overwritten.",
                    UserWarning, stacklevel=3
                )
            x = x @ y
    return x


def _applyConstraints(blockVectorV, factYBY, blockVectorBY, blockVectorY):
    """Changes blockVectorV in-place."""
    YBV = blockVectorBY.T.conj() @ blockVectorV
    tmp = cho_solve(factYBY, YBV)
    blockVectorV -= blockVectorY @ tmp


def _b_orthonormalize(B, blockVectorV, blockVectorBV=None,
                      verbosityLevel=0, checkHermitian=False):
    """in-place B-orthonormalize the given block vector using Cholesky.

    With `checkHermitian`, also fail if ``V^H B V`` is not Hermitian, as when
    ``B V`` is updated by a recurrence and may have drifted from ``B`` times
    ``V``.
    """
    if blockVectorBV is None:
        if B is None:
            blockVectorBV = blockVectorV
        else:
            # Let an exception raised by B propagate, gh-27271.
            blockVectorBV = B(blockVectorV)
            if blockVectorBV.shape != blockVectorV.shape:
                raise ValueError(
                    f"The shape {blockVectorV.shape} "
                    f"of the orthogonalized matrix not preserved\n"
                    f"and changed to {blockVectorBV.shape} "
                    f"after multiplying by the secondary matrix.\n"
                )

    VBV = blockVectorV.T.conj() @ blockVectorBV
    if checkHermitian and _is_skewed(VBV):
        if verbosityLevel:
            warnings.warn(
                "B times the block vector drifted from its update.",
                UserWarning, skip_file_prefixes=(os.path.dirname(__file__),)
            )
        return None, None, None
    try:
        # VBV is a Cholesky factor from now on...
        VBV = cholesky(VBV, overwrite_a=True)
        VBV = inv(VBV, overwrite_a=True)
        blockVectorV = _matmul_inplace(
            blockVectorV, VBV,
            verbosityLevel=verbosityLevel
        )
        if B is not None:
            blockVectorBV = _matmul_inplace(
                blockVectorBV, VBV,
                verbosityLevel=verbosityLevel
            )
        return blockVectorV, blockVectorBV, VBV
    except LinAlgError:
        if verbosityLevel:
            warnings.warn(
                "Cholesky has failed.",
                UserWarning, stacklevel=3
            )
        return None, None, None


def _log_cond(gramB):
    """Return 1 + log10 of the condition number of `gramB`, at most 1 - log10(eps)."""
    s = svdvals(gramB, check_finite=False)
    with np.errstate(divide='ignore'):
        logcond = np.log10(s[0] / s[-1])
    return min(logcond, -np.log10(np.finfo(gramB.dtype).eps)) + 1


def _is_ill_conditioned(condestG, condestGmean, dtype):
    """Test if `gramB` is ill-conditioned, as in A. V. Knyazev's lobpcg.m.

    `condestG` is ``_log_cond(gramB)`` and `condestGmean` its mean in the recent
    iterations. The thresholds 2 and 8 for double precision are scaled to the
    precision of `dtype`.
    """
    condScale = np.log10(np.finfo(dtype).eps) / np.log10(np.finfo(np.float64).eps)
    return ((condestG / condestGmean > 2 and condestG > 1 + condScale)
            or condestG > 1 + 7 * condScale)


def _is_skewed(gram):
    """Test if `gram`, a Gram matrix of a Hermitian operator, is not Hermitian.

    True if the Frobenius norm of the skew-Hermitian part of `gram` exceeds
    the square root of the machine epsilon of its dtype times that of its
    Hermitian part, as in A. V. Knyazev's lobpcg.m. As
    ``|gram + gram^H|^2 = 4 |gram|^2 - |gram - gram^H|^2``, this needs only
    two squared norms and one temporary, the cheapest test for any size.
    """
    skew = gram - gram.T.conj()
    eps = np.finfo(gram.dtype).eps
    return (np.vdot(skew, skew).real * (1 + eps)
            > 4 * eps * np.vdot(gram, gram).real)


def _get_indx(_lambda, num, largest):
    """Get `num` indices into `_lambda` depending on `largest` option."""
    ii = np.argsort(_lambda)
    if largest:
        ii = ii[:-num - 1:-1]
    else:
        ii = ii[:num]

    return ii


def _redo_rayleigh_ritz(step, sizeX, largest):
    """Redo a Rayleigh-Ritz step that used P, with ``X^H (A P)`` and
    ``X^H (B P)`` as the blocks of X and P in its Gram matrices.

    `step` holds the inputs of the step, as `lobpcg` keeps them: the blocks
    X, A X, B X, R, A R, B R, P, A P and B P, the Gram matrices and the size
    of R. Return the eigenvalues and the blocks X, A X, B X, P, A P and B P
    that the Ritz vector update in `lobpcg` computes from them, or None if
    the Gram matrix of B is not positive definite, gh-27325.
    """
    k, r = sizeX, step["sizeR"]
    gramA = step["gramA"].copy()
    gramB = step["gramB"].copy()
    gramXAP = step["X"].T.conj() @ step["AP"]
    gramXBP = step["X"].T.conj() @ step["BP"]
    gramA[:k, k + r:] = gramXAP
    gramA[k + r:, :k] = gramXAP.T.conj()
    gramB[:k, k + r:] = gramXBP
    gramB[k + r:, :k] = gramXBP.T.conj()
    try:
        _lambda, eigBlockVector = eigh(gramA, gramB, lower=False,
                                       check_finite=False)
    except LinAlgError:
        return None
    ii = _get_indx(_lambda, sizeX, largest)
    _lambda = _lambda[ii]
    eigBlockVector = eigBlockVector[:, ii]
    eigX, eigR, eigP = (eigBlockVector[:k], eigBlockVector[k:k + r],
                        eigBlockVector[k + r:])
    pp = step["R"] @ eigR + step["P"] @ eigP
    app = step["AR"] @ eigR + step["AP"] @ eigP
    blockVectorX = step["X"] @ eigX + pp
    blockVectorAX = step["AX"] @ eigX + app
    if step["hasB"]:
        bpp = step["BR"] @ eigR + step["BP"] @ eigP
        blockVectorBX = step["BX"] @ eigX + bpp
    else:
        bpp, blockVectorBX = pp, blockVectorX
    return _lambda, blockVectorX, blockVectorAX, blockVectorBX, pp, app, bpp


def _handle_gramA_gramB_verbosity(gramA, gramB, verbosityLevel):
    if verbosityLevel:
        _report_nonhermitian(gramA, "gramA")
        _report_nonhermitian(gramB, "gramB")


def lobpcg(
    A,
    X,
    B=None,
    M=None,
    Y=None,
    tol=None,
    maxiter=None,
    largest=True,
    verbosityLevel=0,
    retLambdaHistory=False,
    retResidualNormsHistory=False,
    restartControl=20,
):
    """Locally Optimal Block Preconditioned Conjugate Gradient Method (LOBPCG).

    LOBPCG is a preconditioned eigensolver for large real symmetric and complex
    Hermitian definite generalized eigenproblems.

    Parameters
    ----------
    A : {sparse matrix, ndarray, LinearOperator, callable object}
        The Hermitian linear operator of the problem, usually given by a
        sparse matrix.  Often called the "stiffness matrix".
    X : ndarray, float32 or float64
        Initial approximation to the ``k`` eigenvectors (non-sparse).
        If `A` has ``shape=(n,n)`` then `X` must have ``shape=(n,k)``.
    B : {sparse matrix, ndarray, LinearOperator, callable object}
        Optional. By default ``B = None``, which is equivalent to identity.
        The right hand side operator in a generalized eigenproblem if present.
        Often called the "mass matrix". Must be Hermitian positive definite.
    M : {sparse matrix, ndarray, LinearOperator, callable object}
        Optional. By default ``M = None``, which is equivalent to identity.
        Preconditioner aiming to accelerate convergence.
    Y : ndarray, float32 or float64, default: None
        An ``n-by-sizeY`` ndarray of constraints with ``sizeY < n``.
        The iterations will be performed in the ``B``-orthogonal complement
        of the column-space of `Y`. `Y` must be full rank if present.
    tol : scalar, optional
        The default is ``tol=n*sqrt(eps)``.
        Solver tolerance for the stopping criterion.
        A ``tol <= 0`` is replaced by the default.
    maxiter : int, default: 20
        Maximum number of iterations, followed by a final iteration;
        see Notes.
    largest : bool, default: True
        When True, solve for the largest eigenvalues, otherwise the smallest.
    verbosityLevel : int, optional
        By default ``verbosityLevel=0`` no output.
        Controls the solver standard/screen output.
    retLambdaHistory : bool, default: False
        Whether to return iterative eigenvalue history.
    retResidualNormsHistory : bool, default: False
        Whether to return iterative history of residual norms.
    restartControl : int, optional
        Iterations restart if the residuals jump ``2**restartControl`` times
        compared to the smallest recorded in ``retResidualNormsHistory``.
        The default is ``restartControl=20``, making the restarts rare for
        backward compatibility.

    Returns
    -------
    lambda : ndarray of the shape ``(k, )``.
        Array of ``k`` approximate eigenvalues.
    v : ndarray of the same shape as ``X.shape``.
        An array of ``k`` approximate eigenvectors.
    lambdaHistory : ndarray, optional.
        The eigenvalue history, if `retLambdaHistory` is ``True``.
    ResidualNormsHistory : ndarray, optional.
        The history of residual norms, if `retResidualNormsHistory`
        is ``True``.

    Notes
    -----
    The iterative loop runs at most ``maxiter + 1`` iterations (21 if
    ``maxiter=None``), counting the final one, and finishes earlier if the
    tolerance is met.
    Breaking backward compatibility with the previous version, LOBPCG
    now returns the block of iterative vectors with the best accuracy rather
    than the last one iterated, as a cure for possible divergence.

    If ``X.dtype == np.float32`` and user-provided operations/multiplications
    by `A`, `B`, and `M` all preserve the ``np.float32`` data type,
    all the calculations and the output are in ``np.float32``.

    The size of the iteration history output equals to the number of the best
    (limited by `maxit`) iterations plus 3: initial, final, and postprocessing.

    If both `retLambdaHistory` and `retResidualNormsHistory` are ``True``,
    the return tuple has the following format
    ``(lambda, V, lambda history, residual norms history)``.

    In the following ``n`` denotes the matrix size and ``k`` the number
    of required eigenvalues (smallest or largest).

    The LOBPCG code internally solves eigenproblems of the size ``3k`` on every
    iteration by calling the dense eigensolver `eigh`, so if ``k`` is not
    small enough compared to ``n``, it makes no sense to call the LOBPCG code.
    Moreover, if one calls the LOBPCG algorithm for ``5k > n``, it would likely
    break internally, so the code calls the standard function `eigh` instead.
    It is not that ``n`` should be large for the LOBPCG to work, but rather the
    ratio ``n / k`` should be large. It you call LOBPCG with ``k=1``
    and ``n=10``, it works though ``n`` is small. The method is intended
    for extremely large ``n / k``.

    The convergence speed depends basically on three factors:

    1. Quality of the initial approximations `X` to the seeking eigenvectors.
       Randomly distributed around the origin vectors work well if no better
       choice is known.

    2. Relative separation of the desired eigenvalues from the rest
       of the eigenvalues. One can vary ``k`` to improve the separation.

    3. Proper preconditioning to shrink the spectral spread.
       For example, a rod vibration test problem (under tests
       directory) is ill-conditioned for large ``n``, so convergence will be
       slow, unless efficient preconditioning is used. For this specific
       problem, a good simple preconditioner function would be a linear solve
       for `A`, which is easy to code since `A` is tridiagonal.

    References
    ----------
    .. [1] A. V. Knyazev (2001),
           Toward the Optimal Preconditioned Eigensolver: Locally Optimal
           Block Preconditioned Conjugate Gradient Method.
           SIAM Journal on Scientific Computing 23, no. 2,
           pp. 517-541. :doi:`10.1137/S1064827500366124`

    .. [2] A. V. Knyazev, I. Lashuk, M. E. Argentati, and E. Ovchinnikov
           (2007), Block Locally Optimal Preconditioned Eigenvalue Xolvers
           (BLOPEX) in hypre and PETSc. :arxiv:`0705.2626`

    .. [3] A. V. Knyazev's C and MATLAB implementations:
           https://github.com/lobpcg/blopex

    Examples
    --------
    Our first example is minimalistic - find the largest eigenvalue of
    a diagonal matrix by solving the non-generalized eigenvalue problem
    ``A x = lambda x`` without constraints or preconditioning.

    >>> import numpy as np
    >>> from scipy.sparse import diags_array
    >>> from scipy.sparse.linalg import LinearOperator, aslinearoperator
    >>> from scipy.sparse.linalg import lobpcg

    The square matrix size is

    >>> n = 100

    and its diagonal entries are 1, ..., 100 defined by

    >>> vals = np.arange(1, n + 1).astype(np.int16)

    The first mandatory input parameter in this test is
    the sparse diagonal matrix `A`
    of the eigenvalue problem ``A x = lambda x`` to solve.

    >>> A = diags_array(vals, offsets=0, shape=(n, n), dtype=None)
    >>> A.toarray()
    array([[  1,   0,   0, ...,   0,   0,   0],
           [  0,   2,   0, ...,   0,   0,   0],
           [  0,   0,   3, ...,   0,   0,   0],
           ...,
           [  0,   0,   0, ...,  98,   0,   0],
           [  0,   0,   0, ...,   0,  99,   0],
           [  0,   0,   0, ...,   0,   0, 100]], shape=(100, 100), dtype=int16)

    The second mandatory input parameter `X` is a 2D array with the
    row dimension determining the number of requested eigenvalues.
    `X` is an initial guess for targeted eigenvectors.
    `X` must have linearly independent columns.
    If no initial approximations available, randomly oriented vectors
    commonly work best, e.g., with components normally distributed
    around zero or uniformly distributed on the interval [-1 1].
    Setting the initial approximations to dtype ``np.float32``
    forces all iterative values to dtype ``np.float32`` speeding up
    the run while still allowing accurate eigenvalue computations.

    >>> k = 1
    >>> rng = np.random.default_rng()
    >>> X = rng.normal(size=(n, k))
    >>> X = X.astype(np.float32)

    >>> eigenvalues, _ = lobpcg(A, X, maxiter=60)
    >>> eigenvalues
    array([100.], dtype=float32)

    `lobpcg` needs only access the matrix product with `A` rather
    then the matrix itself. Since the matrix `A` is diagonal in
    this example, one can write a function of the matrix product
    ``A @ X`` using the diagonal values ``vals`` only, e.g., by
    element-wise multiplication with broadcasting in the lambda-function

    >>> A_lambda = lambda X: vals[:, np.newaxis] * X

    or the regular function

    >>> def A_matmat(X):
    ...     return vals[:, np.newaxis] * X

    and use the handle to one of these callables as an input

    >>> eigenvalues, _ = lobpcg(A_lambda, X, maxiter=60)
    >>> eigenvalues
    array([100.], dtype=float32)
    >>> eigenvalues, _ = lobpcg(A_matmat, X, maxiter=60)
    >>> eigenvalues
    array([100.], dtype=float32)

    The traditional callable `LinearOperator` is no longer
    necessary but still supported as the input to `lobpcg`.
    Specifying ``matmat=A_matmat`` explicitly improves performance.

    >>> A_lo = LinearOperator((n, n), matvec=A_matmat, matmat=A_matmat, dtype=np.int16)
    >>> eigenvalues, _ = lobpcg(A_lo, X, maxiter=80)
    >>> eigenvalues
    array([100.], dtype=float32)

    The least efficient callable option is `aslinearoperator`:

    >>> eigenvalues, _ = lobpcg(aslinearoperator(A), X, maxiter=80)
    >>> eigenvalues
    array([100.], dtype=float32)

    We now switch to computing the three smallest eigenvalues specifying

    >>> k = 3
    >>> X = np.random.default_rng().normal(size=(n, k))

    and ``largest=False`` parameter

    >>> eigenvalues, _ = lobpcg(A, X, largest=False, maxiter=90)
    >>> print(eigenvalues)
    [1. 2. 3.]

    The next example illustrates computing 3 smallest eigenvalues of
    the same matrix `A` given by the function handle ``A_matmat`` but
    with constraints and preconditioning.

    Constraints - an optional input parameter is a 2D array comprising
    of column vectors that the eigenvectors must be orthogonal to

    >>> Y = np.eye(n, 3)

    The preconditioner acts as the inverse of `A` in this example, but
    in the reduced precision ``np.float32`` even though the initial `X`
    and thus all iterates and the output are in full ``np.float64``.

    >>> inv_vals = 1./vals
    >>> inv_vals = inv_vals.astype(np.float32)
    >>> M = lambda X: inv_vals[:, np.newaxis] * X

    Let us now solve the eigenvalue problem for the matrix `A` first
    without preconditioning requesting 80 iterations

    >>> eigenvalues, _ = lobpcg(A_matmat, X, Y=Y, largest=False, maxiter=80)
    >>> eigenvalues
    array([4., 5., 6.])
    >>> eigenvalues.dtype
    dtype('float64')

    With preconditioning we need only 20 iterations from the same `X`

    >>> eigenvalues, _ = lobpcg(A_matmat, X, Y=Y, M=M, largest=False, maxiter=20)
    >>> eigenvalues
    array([4., 5., 6.])

    Note that the vectors passed in `Y` are the eigenvectors of the 3
    smallest eigenvalues. The results returned above are orthogonal to those.

    The primary matrix `A` may be indefinite, e.g., after shifting
    ``vals`` by 50 from 1, ..., 100 to -49, ..., 50, we still can compute
    the 3 smallest or largest eigenvalues.

    >>> vals = vals - 50
    >>> X = rng.normal(size=(n, k))
    >>> eigenvalues, _ = lobpcg(A_matmat, X, largest=False, maxiter=99)
    >>> eigenvalues
    array([-49., -48., -47.])
    >>> eigenvalues, _ = lobpcg(A_matmat, X, largest=True, maxiter=99)
    >>> eigenvalues
    array([50., 49., 48.])

    """
    blockVectorX = X
    blockVectorY = Y
    residualTolerance = tol
    if maxiter is None:
        maxiter = 20

    bestIterationNumber = maxiter

    sizeY = 0
    if blockVectorY is not None:
        if len(blockVectorY.shape) != 2:
            warnings.warn(
                f"Expected rank-2 array for argument Y, instead got "
                f"{len(blockVectorY.shape)}, "
                f"so ignore it and use no constraints.",
                UserWarning, stacklevel=2
            )
            blockVectorY = None
        else:
            sizeY = blockVectorY.shape[1]

    # Block size.
    if blockVectorX is None:
        raise ValueError("The mandatory initial matrix X cannot be None")
    if len(blockVectorX.shape) != 2:
        raise ValueError("expected rank-2 array for argument X")

    n, sizeX = blockVectorX.shape

    # Data type of iterates, determined by X, must be inexact
    if not np.issubdtype(blockVectorX.dtype, np.inexact):
        warnings.warn(
            f"Data type for argument X is {blockVectorX.dtype}, "
            f"which is not inexact, so casted to np.float32.",
            UserWarning, stacklevel=2
        )
        blockVectorX = np.asarray(blockVectorX, dtype=np.float32)
    else:
        # The iterations update blockVectorX in place: do not modify X, gh-27264.
        blockVectorX = blockVectorX.copy()
    bestblockVectorX = blockVectorX

    if retLambdaHistory:
        lambdaHistory = np.zeros((maxiter + 3, sizeX),
                                 dtype=blockVectorX.dtype)
    if retResidualNormsHistory:
        residualNormsHistory = np.zeros((maxiter + 3, sizeX),
                                        dtype=blockVectorX.dtype)

    if verbosityLevel:
        aux = "Solving "
        if B is None:
            aux += "standard"
        else:
            aux += "generalized"
        aux += " eigenvalue problem with"
        if M is None:
            aux += "out"
        aux += " preconditioning\n\n"
        aux += f"matrix size {n}\n"
        aux += f"block size {sizeX}\n\n"
        if blockVectorY is None:
            aux += "No constraints\n\n"
        else:
            if sizeY > 1:
                aux += f"{sizeY} constraints\n\n"
            else:
                aux += f"{sizeY} constraint\n\n"
        print(aux)

    if (n - sizeY) < (5 * sizeX):
        warnings.warn(
            f"The problem size {n} minus the constraints size {sizeY} "
            f"is too small relative to the block size {sizeX}. "
            f"Using a dense eigensolver instead of LOBPCG iterations."
            f"No output of the history of the iterations.",
            UserWarning, stacklevel=2
        )

        sizeX = min(sizeX, n)

        if blockVectorY is not None:
            raise NotImplementedError(
                "The dense eigensolver does not support constraints."
            )

        # Define the closed range of indices of eigenvalues to return.
        if largest:
            eigvals = (n - sizeX, n - 1)
        else:
            eigvals = (0, sizeX - 1)

        try:
            if isinstance(A, LinearOperator):
                A = A(np.eye(n, dtype=int))
            elif callable(A):
                A = A(np.eye(n, dtype=int))
                if A.shape != (n, n):
                    raise ValueError(
                        f"The shape {A.shape} of the primary matrix\n"
                        f"defined by a callable object is wrong.\n"
                        f"Expected {(n, n)}."
                    )
            elif issparse(A):
                A = A.toarray()
            else:
                A = np.asarray(A)
        except Exception as e:
            raise Exception(
                f"Primary MatMul call failed with error\n"
                f"{e}\n")

        if B is not None:
            try:
                if isinstance(B, LinearOperator):
                    B = B(np.eye(n, dtype=int))
                elif callable(B):
                    B = B(np.eye(n, dtype=int))
                    if B.shape != (n, n):
                        raise ValueError(
                            f"The shape {B.shape} of the secondary matrix\n"
                            f"defined by a callable object is wrong.\n"
                        )
                elif issparse(B):
                    B = B.toarray()
                else:
                    B = np.asarray(B)
            except Exception as e:
                raise Exception(
                    f"Secondary MatMul call failed with error\n"
                    f"{e}\n")

        try:
            vals, vecs = eigh(A,
                              B,
                              subset_by_index=eigvals,
                              check_finite=False)
            if largest:
                # Reverse order to be compatible with eigs() in 'LM' mode.
                vals = vals[::-1]
                vecs = vecs[:, ::-1]

            return vals, vecs
        except Exception as e:
            raise Exception(
                f"Dense eigensolver failed with error\n"
                f"{e}\n"
            )

    if (residualTolerance is None) or (residualTolerance <= 0.0):
        residualTolerance = np.sqrt(np.finfo(blockVectorX.dtype).eps) * n

    A = _makeMatMat(A)
    B = _makeMatMat(B)
    M = _makeMatMat(M)

    # Apply constraints to X.
    if blockVectorY is not None:

        if B is not None:
            blockVectorBY = B(blockVectorY)
            if blockVectorBY.shape != blockVectorY.shape:
                raise ValueError(
                    f"The shape {blockVectorY.shape} "
                    f"of the constraint not preserved\n"
                    f"and changed to {blockVectorBY.shape} "
                    f"after multiplying by the secondary matrix.\n"
                )
        else:
            blockVectorBY = blockVectorY

        # gramYBY is a dense array.
        gramYBY = blockVectorY.T.conj() @ blockVectorBY
        try:
            # gramYBY is a Cholesky factor from now on...
            gramYBY = cho_factor(gramYBY, overwrite_a=True)
        except LinAlgError as e:
            raise ValueError("Linearly dependent constraints") from e

        _applyConstraints(blockVectorX, gramYBY, blockVectorBY, blockVectorY)

    ##
    # B-orthonormalize X.
    blockVectorX, blockVectorBX, _ = _b_orthonormalize(
        B, blockVectorX, verbosityLevel=verbosityLevel)
    if blockVectorX is None:
        raise ValueError("Linearly dependent initial approximations")

    ##
    # Compute the initial Ritz vectors: solve the eigenproblem.
    blockVectorAX = A(blockVectorX)
    if blockVectorAX.shape != blockVectorX.shape:
        raise ValueError(
            f"The shape {blockVectorX.shape} "
            f"of the initial approximations not preserved\n"
            f"and changed to {blockVectorAX.shape} "
            f"after multiplying by the primary matrix.\n"
        )

    gramXAX = blockVectorX.T.conj() @ blockVectorAX
    # Report non-finite values, gh-27272.
    if not np.isfinite(gramXAX).all():
        raise ValueError(
            "Non-finite values after multiplying the initial approximations "
            "by the primary matrix."
        )

    # The upper triangle, as in the Rayleigh-Ritz steps of the iterations
    # below, gh-27325.
    _lambda, eigBlockVector = eigh(gramXAX, lower=False, check_finite=False)
    ii = _get_indx(_lambda, sizeX, largest)
    _lambda = _lambda[ii]
    if retLambdaHistory:
        lambdaHistory[0, :] = _lambda

    eigBlockVector = np.asarray(eigBlockVector[:, ii])
    blockVectorX = _matmul_inplace(
        blockVectorX, eigBlockVector,
        verbosityLevel=verbosityLevel
    )
    blockVectorAX = _matmul_inplace(
        blockVectorAX, eigBlockVector,
        verbosityLevel=verbosityLevel
    )
    if B is not None:
        blockVectorBX = _matmul_inplace(
            blockVectorBX, eigBlockVector,
            verbosityLevel=verbosityLevel
        )

    ##
    # Active index set.
    activeMask = np.ones((sizeX,), dtype=bool)

    ##
    # Main iteration loop.

    blockVectorP = None  # set during iteration
    blockVectorAP = None
    blockVectorBP = None

    smallestResidualNorm = np.abs(np.finfo(blockVectorX.dtype).max)
    # Logarithmic condition estimates of gramB in the past iterations,
    # starting from a moderate value, as in lobpcg.m.
    condestGhistory = [-np.log10(np.finfo(_lambda.dtype).eps) / 2]

    iterationNumber = -1
    restart = True
    explicitGramFlag = False
    # The inputs of the last Rayleigh-Ritz step that used P, kept to redo it,
    # and whether the next step with P uses X^H (A P) and X^H (B P) instead
    # of (A X)^H P and (B X)^H P: see where the residuals lose rank, gh-27325.
    lastStepWithP = None
    useOldBlockXP = False
    while iterationNumber < maxiter:
        iterationNumber += 1
        # A residual-jump restart drops P for this iteration only, gh-27266.
        forcedRestart = False

        if B is not None:
            aux = blockVectorBX * _lambda[np.newaxis, :]
        else:
            aux = blockVectorX * _lambda[np.newaxis, :]

        blockVectorR = blockVectorAX - aux
        if blockVectorY is not None:
            # Project the residuals onto the complement of span(B Y),
            # by _applyConstraints with the roles of Y and B Y swapped, gh-27265.
            _applyConstraints(blockVectorR, gramYBY, blockVectorY, blockVectorBY)

        aux = np.sum(blockVectorR.conj() * blockVectorR, 0)
        residualNorms = np.sqrt(np.abs(aux))
        if retResidualNormsHistory:
            residualNormsHistory[iterationNumber, :] = residualNorms
        residualNorm = np.sum(np.abs(residualNorms)) / sizeX

        if residualNorm < smallestResidualNorm:
            smallestResidualNorm = residualNorm
            bestIterationNumber = iterationNumber
            bestblockVectorX = blockVectorX
        elif residualNorm > 2**restartControl * smallestResidualNorm:
            forcedRestart = True
            blockVectorAX = A(blockVectorX)
            if blockVectorAX.shape != blockVectorX.shape:
                raise ValueError(
                    f"The shape {blockVectorX.shape} "
                    f"of the restarted iterate not preserved\n"
                    f"and changed to {blockVectorAX.shape} "
                    f"after multiplying by the primary matrix.\n"
                )
            if B is not None:
                blockVectorBX = B(blockVectorX)
                if blockVectorBX.shape != blockVectorX.shape:
                    raise ValueError(
                        f"The shape {blockVectorX.shape} "
                        f"of the restarted iterate not preserved\n"
                        f"and changed to {blockVectorBX.shape} "
                        f"after multiplying by the secondary matrix.\n"
                    )

        # NaN residual norms do not count as converged, gh-27272.
        ii = ~(residualNorms <= residualTolerance)
        activeMask = activeMask & ii
        currentBlockSize = activeMask.sum()

        if verbosityLevel:
            print(f"iteration {iterationNumber}")
            print(f"current block size: {currentBlockSize}")
            print(f"eigenvalue(s):\n{_lambda}")
            print(f"residual norm(s):\n{residualNorms}")

        if currentBlockSize == 0:
            break

        activeBlockVectorR = _as2d(blockVectorR[:, activeMask])

        if iterationNumber > 0:
            activeBlockVectorP = _as2d(blockVectorP[:, activeMask])
            activeBlockVectorAP = _as2d(blockVectorAP[:, activeMask])
            if B is not None:
                activeBlockVectorBP = _as2d(blockVectorBP[:, activeMask])

        if M is not None:
            # Apply preconditioner T to the active residuals.
            activeBlockVectorR = M(activeBlockVectorR)

        ##
        # Apply constraints to the preconditioned residuals.
        if blockVectorY is not None:
            _applyConstraints(activeBlockVectorR,
                              gramYBY,
                              blockVectorBY,
                              blockVectorY)

        ##
        # B-orthogonalize the preconditioned residuals to X.
        if B is not None:
            activeBlockVectorR = activeBlockVectorR - (
                blockVectorX @
                (blockVectorBX.T.conj() @ activeBlockVectorR)
            )
        else:
            activeBlockVectorR = activeBlockVectorR - (
                blockVectorX @
                (blockVectorX.T.conj() @ activeBlockVectorR)
            )

        ##
        # B-orthonormalize the preconditioned residuals.
        aux = _b_orthonormalize(
            B, activeBlockVectorR, verbosityLevel=verbosityLevel)
        activeBlockVectorR, activeBlockVectorBR, _ = aux

        if (activeBlockVectorR is None and lastStepWithP is not None
                and iterationNumber - lastStepWithP["iteration"] <= 3):
            # The residuals are not of full rank, so the last Rayleigh-Ritz
            # step that used P, at most 3 iterations back, is redone as SciPy
            # computed it before gh-27325, and this iteration starts over
            # from its new X.
            #
            # Why this works. The blocks (A X)^H P and (B X)^H P of the Gram
            # matrices, see "Common submatrices" below, keep the rows of X
            # consistent with the residuals, which in float32 prevents Ritz
            # values far below the smallest eigenvalue, gh-27325. But in
            # ill-conditioned problems without a good preconditioner, such as
            # svds of a sparse matrix with singular values from 1e-6 to 5,
            # i.e., lobpcg for A = S^H S, of condition number 3e13, in
            # test_small_sigma_sparse, the residuals of the columns can turn
            # nearly parallel long before the attainable accuracy, all
            # dominated by the same eigenvectors at the top of the spectrum,
            # so that their Gram matrix is singular in double precision too.
            # Nor does it come from the drift of A X or A P, updated by the
            # recurrence: computing both exactly in every iteration does not
            # prevent it. What prevents it are the blocks X^H (A P) and
            # X^H (B P), as SciPy had them, precisely because A P and B P are
            # updated by the recurrence: they then differ from (A X)^H P and
            # (B X)^H P by the drift of A P and B P, and this small
            # perturbation moves the iterations off the path on which the
            # residuals align; with A P computed exactly, the two forms agree
            # and the residuals align too. Used in every step, however, these
            # blocks bring back the Ritz values below the smallest eigenvalue
            # in float32, in most runs on the Sakurai matrix. So they are
            # used only to redo the step that produced the dependent
            # residuals, and in the next step with P, see useOldBlockXP
            # below. P, built from the residuals, often loses rank first: its
            # Cholesky factorization fails a step or two earlier, and those
            # steps drop P. So the redo goes back to the last step that used
            # P, discarding the steps without P after it, though not more
            # than 3 iterations back, as these steps still count as
            # iterations. Over 800 runs of the problem of
            # test_small_sigma_sparse (50 starts, 4 dtypes, 4 OpenBLAS
            # kernels), the early stops fell from 29 without a redo to 3 with
            # a redo of the previous step only, and to none with this, with
            # eigenvalues as accurate as in the runs without a stop; the other
            # results tested kept the same accuracy. The redo needs no
            # products by A, B or M: the inputs of the step are kept, see
            # lastStepWithP below. If the residuals of the new X are not of
            # full rank either, A X and B X are recomputed next, and only then
            # do the iterations stop.
            redo = _redo_rayleigh_ritz(lastStepWithP, sizeX, largest)
            if redo is not None:
                if verbosityLevel:
                    warnings.warn(
                        f"Residuals not of full rank at iteration "
                        f"{iterationNumber}; redoing iteration "
                        f"{lastStepWithP['iteration']} with X^H (A P).",
                        UserWarning,
                        skip_file_prefixes=(os.path.dirname(__file__),)
                    )
                (_lambda, blockVectorX, blockVectorAX, blockVectorBX,
                 blockVectorP, blockVectorAP, blockVectorBP) = redo
                if retLambdaHistory:
                    lambdaHistory[iterationNumber, :] = _lambda
                # The columns that the residuals of the discarded X marked
                # as converged are checked again for the new X.
                activeMask = lastStepWithP["activeMask"]
                lastStepWithP = None
                useOldBlockXP = True
                iterationNumber -= 1
                continue

        if activeBlockVectorR is None:
            # The residuals, computed from A X and B X updated by the
            # recurrence, can be nearly dependent near attainable accuracy,
            # more so in float32, while those of A and B times X are not.
            # If the previous step could not be redone, or the residuals of
            # its new X are not of full rank either, then, as in lobpcg.m,
            # recompute A X and B X, the residuals and their norms, drop P in
            # this iteration, and stop only if the residuals are still not of
            # full rank, gh-27325.
            if verbosityLevel:
                warnings.warn(
                    f"Residuals not of full rank at iteration "
                    f"{iterationNumber}; recomputing A X and B X.",
                    UserWarning, skip_file_prefixes=(os.path.dirname(__file__),)
                )
            forcedRestart = True
            # As after a redo, the next step with P uses X^H (A P).
            useOldBlockXP = True
            blockVectorAX = A(blockVectorX)
            if B is not None:
                blockVectorBX = B(blockVectorX)
                aux = blockVectorBX * _lambda[np.newaxis, :]
            else:
                aux = blockVectorX * _lambda[np.newaxis, :]
            blockVectorR = blockVectorAX - aux
            if blockVectorY is not None:
                _applyConstraints(blockVectorR, gramYBY, blockVectorY,
                                  blockVectorBY)
            aux = np.sum(blockVectorR.conj() * blockVectorR, 0)
            residualNorms = np.sqrt(np.abs(aux))
            if retResidualNormsHistory:
                residualNormsHistory[iterationNumber, :] = residualNorms
            if bestIterationNumber == iterationNumber:
                smallestResidualNorm = np.sum(np.abs(residualNorms)) / sizeX
            activeBlockVectorR = _as2d(blockVectorR[:, activeMask])
            if M is not None:
                activeBlockVectorR = M(activeBlockVectorR)
            if blockVectorY is not None:
                _applyConstraints(activeBlockVectorR, gramYBY, blockVectorBY,
                                  blockVectorY)
            if B is not None:
                activeBlockVectorR = activeBlockVectorR - (
                    blockVectorX @ (blockVectorBX.T.conj() @ activeBlockVectorR)
                )
            else:
                activeBlockVectorR = activeBlockVectorR - (
                    blockVectorX @ (blockVectorX.T.conj() @ activeBlockVectorR)
                )
            aux = _b_orthonormalize(
                B, activeBlockVectorR, verbosityLevel=verbosityLevel)
            activeBlockVectorR, activeBlockVectorBR, _ = aux

        if activeBlockVectorR is None:
            warnings.warn(
                f"Failed at iteration {iterationNumber} with accuracies "
                f"{residualNorms}\n not reaching the requested "
                f"tolerance {residualTolerance}.",
                UserWarning, stacklevel=2
            )
            break
        activeBlockVectorAR = A(activeBlockVectorR)

        if iterationNumber > 0:
            if B is not None:
                # B P is updated by the recurrence, as A P is (see the test
                # of P^H A P below): drop P also once P^H B P is not
                # Hermitian, as in lobpcg.m, gh-27325.
                aux = _b_orthonormalize(
                    B, activeBlockVectorP, activeBlockVectorBP,
                    verbosityLevel=verbosityLevel, checkHermitian=True
                )
                activeBlockVectorP, activeBlockVectorBP, invR = aux
            else:
                aux = _b_orthonormalize(B, activeBlockVectorP,
                                        verbosityLevel=verbosityLevel)
                activeBlockVectorP, _, invR = aux
            # Function _b_orthonormalize returns None if Cholesky fails
            if activeBlockVectorP is not None:
                activeBlockVectorAP = _matmul_inplace(
                    activeBlockVectorAP, invR,
                    verbosityLevel=verbosityLevel
                )
                restart = forcedRestart
            else:
                restart = True

        # Mean of the recent condition estimates of gramB, as in lobpcg.m.
        recent = max(0, iterationNumber - 10 - int(np.log(currentBlockSize) + 0.5))
        condestGmean = np.mean(condestGhistory[recent:])

        ##
        # Perform the Rayleigh Ritz Procedure:
        # Compute symmetric Gram matrices:

        if activeBlockVectorAR.dtype == "float32":
            myeps = 1
        else:
            myeps = np.sqrt(np.finfo(activeBlockVectorR.dtype).eps)

        if residualNorms.max() > myeps and not explicitGramFlag:
            explicitGramFlag = False
        else:
            # Once explicitGramFlag, forever explicitGramFlag.
            explicitGramFlag = True

        # Shared memory assignments to simplify the code
        if B is None:
            blockVectorBX = blockVectorX
            activeBlockVectorBR = activeBlockVectorR
            if not restart:
                activeBlockVectorBP = activeBlockVectorP

        # Common submatrices. As in lobpcg.m, each block is the image of its
        # row block times its column block, e.g., (A X)^H R, not X^H (A R):
        # the rows of X then use only A X and B X, updated by the recurrence.
        # Mixing them with the computed A R and B R made the Rayleigh-Ritz
        # matrix inconsistent, with Ritz values below the smallest
        # eigenvalue in float32, gh-27325.
        gramXAR = np.dot(blockVectorAX.T.conj(), activeBlockVectorR)
        gramRAR = np.dot(activeBlockVectorR.T.conj(), activeBlockVectorAR)

        gramDtype = activeBlockVectorAR.dtype
        if explicitGramFlag:
            gramRAR = (gramRAR + gramRAR.T.conj()) / 2
            gramXAX = np.dot(blockVectorX.T.conj(), blockVectorAX)
            gramXAX = (gramXAX + gramXAX.T.conj()) / 2
            gramXBX = np.dot(blockVectorX.T.conj(), blockVectorBX)
            gramRBR = np.dot(activeBlockVectorR.T.conj(), activeBlockVectorBR)
            gramXBR = np.dot(blockVectorBX.T.conj(), activeBlockVectorR)
        else:
            gramXAX = np.diag(_lambda).astype(gramDtype)
            gramXBX = np.eye(sizeX, dtype=gramDtype)
            gramRBR = np.eye(currentBlockSize, dtype=gramDtype)
            gramXBR = np.zeros((sizeX, currentBlockSize), dtype=gramDtype)

        if not restart:
            if useOldBlockXP:
                # Right after a redo of the previous step, or a recomputation
                # of A X and B X, because the residuals lost rank: use
                # X^H (A P) and X^H (B P) once more, as in the redo, to keep
                # the iterations off the path on which the residuals turned
                # nearly parallel, gh-27325. Using them for more steps let the
                # Ritz values fall further below the smallest eigenvalue in
                # float32 on the Sakurai matrix, without fewer early stops.
                gramXAP = np.dot(blockVectorX.T.conj(), activeBlockVectorAP)
                gramXBP = np.dot(blockVectorX.T.conj(), activeBlockVectorBP)
                useOldBlockXP = False
            else:
                gramXAP = np.dot(blockVectorAX.T.conj(), activeBlockVectorP)
                gramXBP = np.dot(blockVectorBX.T.conj(), activeBlockVectorP)
            gramRAP = np.dot(activeBlockVectorAR.T.conj(), activeBlockVectorP)
            gramPAP = np.dot(activeBlockVectorP.T.conj(), activeBlockVectorAP)
            gramRBP = np.dot(activeBlockVectorBR.T.conj(), activeBlockVectorP)
            # A P is updated by the recurrence, not recomputed, so P^H A P is
            # Hermitian only while A P stays consistent with A times P. After
            # stagnation, P is rounding noise, its update nearly cancels, and
            # the drift of A P can grow until the Rayleigh-Ritz step gives
            # Ritz values below the exact ones. As in lobpcg.m, P is dropped
            # once P^H A P is not Hermitian, gh-27325; P^H B P is tested in
            # the B-orthonormalization of P above.
            driftedP = _is_skewed(gramPAP)
            if explicitGramFlag:
                gramPAP = (gramPAP + gramPAP.T.conj()) / 2
                gramPBP = np.dot(activeBlockVectorP.T.conj(),
                                 activeBlockVectorBP)
            else:
                gramPBP = np.eye(currentBlockSize, dtype=gramDtype)

            gramA = np.block(
                [
                    [gramXAX, gramXAR, gramXAP],
                    [gramXAR.T.conj(), gramRAR, gramRAP],
                    [gramXAP.T.conj(), gramRAP.T.conj(), gramPAP],
                ]
            )
            gramB = np.block(
                [
                    [gramXBX, gramXBR, gramXBP],
                    [gramXBR.T.conj(), gramRBR, gramRBP],
                    [gramXBP.T.conj(), gramRBP.T.conj(), gramPBP],
                ]
            )

            _handle_gramA_gramB_verbosity(gramA, gramB, verbosityLevel)

            try:
                if not (np.isfinite(gramA).all() and np.isfinite(gramB).all()):
                    raise LinAlgError("non-finite Gram matrices")
                if driftedP:
                    # Restart, dropping P from the Rayleigh-Ritz procedure.
                    raise LinAlgError("A P drifted from A times P")
                condestG = _log_cond(gramB)
                if _is_ill_conditioned(condestG, condestGmean, gramB.dtype):
                    # Restart, dropping P from the Rayleigh-Ritz procedure, gh-27268.
                    raise LinAlgError("ill-conditioned Gram matrix")
                # Read the upper triangles, as eig in lobpcg.m does in MATLAB
                # and Octave. The components of the Ritz vectors of converged
                # columns along R and P are tiny; reading the lower triangles,
                # eigh returns them as exact zeros, so P gets zero columns and
                # is dropped in most iterations after stagnation, gh-27325.
                _lambda, eigBlockVector = eigh(gramA,
                                               gramB,
                                               lower=False,
                                               check_finite=False)
            except LinAlgError as e:
                # raise ValueError("eigh failed in lobpcg iterations") from e
                if verbosityLevel:
                    warnings.warn(
                        f"eigh failed at iteration {iterationNumber} \n"
                        f"with error {e} causing a restart.\n",
                        UserWarning, stacklevel=2
                    )
                # try again after dropping the direction vectors P from RR
                restart = True

        if restart:
            gramA = np.block([[gramXAX, gramXAR], [gramXAR.T.conj(), gramRAR]])
            gramB = np.block([[gramXBX, gramXBR], [gramXBR.T.conj(), gramRBR]])

            _handle_gramA_gramB_verbosity(gramA, gramB, verbosityLevel)

            try:
                if not (np.isfinite(gramA).all() and np.isfinite(gramB).all()):
                    raise LinAlgError("non-finite Gram matrices")
                condestG = _log_cond(gramB)
                # The upper triangles also without P: the coefficients of R
                # give the next P, which would get zero columns from exactly
                # zero coefficients, gh-27325.
                _lambda, eigBlockVector = eigh(gramA,
                                               gramB,
                                               lower=False,
                                               check_finite=False)
            except LinAlgError as e:
                # raise ValueError("eigh failed in lobpcg iterations") from e
                warnings.warn(
                    f"eigh failed at iteration {iterationNumber} with error\n"
                    f"{e}\n",
                    UserWarning, stacklevel=2
                )
                break
            if verbosityLevel and _is_ill_conditioned(condestG, condestGmean,
                                                      gramB.dtype):
                warnings.warn(
                    f"Gram matrix ill-conditioned at iteration {iterationNumber}: "
                    f"results unpredictable.",
                    UserWarning, stacklevel=2
                )

        ii = _get_indx(_lambda, sizeX, largest)
        _lambda = _lambda[ii]
        eigBlockVector = eigBlockVector[:, ii]
        condestGhistory.append(condestG)
        if retLambdaHistory:
            lambdaHistory[iterationNumber + 1, :] = _lambda

        # Keep the inputs of this Rayleigh-Ritz step if it used P, to redo
        # it with X^H (A P) and X^H (B P) should the residuals not be of full
        # rank within the next 3 iterations, see there, gh-27325; a step
        # without P keeps those of the last step with P. These are
        # references, not copies: the code below and the next iterations
        # assign new arrays to all these names instead of changing the
        # arrays, so keeping them costs only the memory of the blocks of one
        # more iteration.
        if not restart:
            lastStepWithP = {
                "iteration": iterationNumber, "activeMask": activeMask,
                "sizeR": currentBlockSize, "hasB": B is not None,
                "gramA": gramA, "gramB": gramB,
                "X": blockVectorX, "AX": blockVectorAX, "BX": blockVectorBX,
                "R": activeBlockVectorR, "AR": activeBlockVectorAR,
                "BR": activeBlockVectorBR, "P": activeBlockVectorP,
                "AP": activeBlockVectorAP, "BP": activeBlockVectorBP,
            }

        # Compute Ritz vectors.
        if B is not None:
            if not restart:
                eigBlockVectorX = eigBlockVector[:sizeX]
                eigBlockVectorR = eigBlockVector[sizeX:
                                                 sizeX + currentBlockSize]
                eigBlockVectorP = eigBlockVector[sizeX + currentBlockSize:]

                pp = np.dot(activeBlockVectorR, eigBlockVectorR)
                pp += np.dot(activeBlockVectorP, eigBlockVectorP)

                app = np.dot(activeBlockVectorAR, eigBlockVectorR)
                app += np.dot(activeBlockVectorAP, eigBlockVectorP)

                bpp = np.dot(activeBlockVectorBR, eigBlockVectorR)
                bpp += np.dot(activeBlockVectorBP, eigBlockVectorP)
            else:
                eigBlockVectorX = eigBlockVector[:sizeX]
                eigBlockVectorR = eigBlockVector[sizeX:]

                pp = np.dot(activeBlockVectorR, eigBlockVectorR)
                app = np.dot(activeBlockVectorAR, eigBlockVectorR)
                bpp = np.dot(activeBlockVectorBR, eigBlockVectorR)

            blockVectorX = np.dot(blockVectorX, eigBlockVectorX) + pp
            blockVectorAX = np.dot(blockVectorAX, eigBlockVectorX) + app
            blockVectorBX = np.dot(blockVectorBX, eigBlockVectorX) + bpp

            blockVectorP, blockVectorAP, blockVectorBP = pp, app, bpp

        else:
            if not restart:
                eigBlockVectorX = eigBlockVector[:sizeX]
                eigBlockVectorR = eigBlockVector[sizeX:
                                                 sizeX + currentBlockSize]
                eigBlockVectorP = eigBlockVector[sizeX + currentBlockSize:]

                pp = np.dot(activeBlockVectorR, eigBlockVectorR)
                pp += np.dot(activeBlockVectorP, eigBlockVectorP)

                app = np.dot(activeBlockVectorAR, eigBlockVectorR)
                app += np.dot(activeBlockVectorAP, eigBlockVectorP)
            else:
                eigBlockVectorX = eigBlockVector[:sizeX]
                eigBlockVectorR = eigBlockVector[sizeX:]

                pp = np.dot(activeBlockVectorR, eigBlockVectorR)
                app = np.dot(activeBlockVectorAR, eigBlockVectorR)

            blockVectorX = np.dot(blockVectorX, eigBlockVectorX) + pp
            blockVectorAX = np.dot(blockVectorAX, eigBlockVectorX) + app

            blockVectorP, blockVectorAP = pp, app

    if B is not None:
        aux = blockVectorBX * _lambda[np.newaxis, :]
    else:
        aux = blockVectorX * _lambda[np.newaxis, :]

    blockVectorR = blockVectorAX - aux
    if blockVectorY is not None:
        _applyConstraints(blockVectorR, gramYBY, blockVectorY, blockVectorBY)

    aux = np.sum(blockVectorR.conj() * blockVectorR, 0)
    residualNorms = np.sqrt(np.abs(aux))
    # Use old lambda in case of early loop exit.
    if retLambdaHistory:
        lambdaHistory[iterationNumber + 1, :] = _lambda
    if retResidualNormsHistory:
        residualNormsHistory[iterationNumber + 1, :] = residualNorms
    residualNorm = np.sum(np.abs(residualNorms)) / sizeX
    if residualNorm < smallestResidualNorm:
        smallestResidualNorm = residualNorm
        bestIterationNumber = iterationNumber + 1
        bestblockVectorX = blockVectorX

    if np.max(np.abs(residualNorms)) > residualTolerance:
        warnings.warn(
            f"Exited at iteration {iterationNumber} with accuracies \n"
            f"{residualNorms}\n"
            f"not reaching the requested tolerance {residualTolerance}.\n"
            f"Use iteration {bestIterationNumber} instead with accuracy \n"
            f"{smallestResidualNorm}.\n",
            UserWarning, stacklevel=2
        )

    if verbosityLevel:
        print(f"Final iterative eigenvalue(s):\n{_lambda}")
        print(f"Final iterative residual norm(s):\n{residualNorms}")

    blockVectorX = bestblockVectorX
    # Making eigenvectors "exactly" satisfy the blockVectorY constrains
    if blockVectorY is not None:
        _applyConstraints(blockVectorX,
                          gramYBY,
                          blockVectorBY,
                          blockVectorY)

    # Making eigenvectors "exactly" othonormalized by final "exact" RR
    blockVectorAX = A(blockVectorX)
    if blockVectorAX.shape != blockVectorX.shape:
        raise ValueError(
            f"The shape {blockVectorX.shape} "
            f"of the postprocessing iterate not preserved\n"
            f"and changed to {blockVectorAX.shape} "
            f"after multiplying by the primary matrix.\n"
        )
    gramXAX = np.dot(blockVectorX.T.conj(), blockVectorAX)

    blockVectorBX = blockVectorX
    if B is not None:
        blockVectorBX = B(blockVectorX)
        if blockVectorBX.shape != blockVectorX.shape:
            raise ValueError(
                f"The shape {blockVectorX.shape} "
                f"of the postprocessing iterate not preserved\n"
                f"and changed to {blockVectorBX.shape} "
                f"after multiplying by the secondary matrix.\n"
            )

    gramXBX = np.dot(blockVectorX.T.conj(), blockVectorBX)
    _handle_gramA_gramB_verbosity(gramXAX, gramXBX, verbosityLevel)
    gramXAX = (gramXAX + gramXAX.T.conj()) / 2
    gramXBX = (gramXBX + gramXBX.T.conj()) / 2
    if not (np.isfinite(gramXAX).all() and np.isfinite(gramXBX).all()):
        raise ValueError(
            "Non-finite values after multiplying the postprocessing iterate "
            "by the primary or secondary matrix."
        )
    try:
        # The upper triangles, as in the Rayleigh-Ritz steps of the
        # iterations, gh-27325.
        _lambda, eigBlockVector = eigh(gramXAX,
                                       gramXBX,
                                       lower=False,
                                       check_finite=False)
    except LinAlgError as e:
        raise ValueError("eigh has failed in lobpcg postprocessing") from e

    ii = _get_indx(_lambda, sizeX, largest)
    _lambda = _lambda[ii]
    eigBlockVector = np.asarray(eigBlockVector[:, ii])

    blockVectorX = np.dot(blockVectorX, eigBlockVector)
    blockVectorAX = np.dot(blockVectorAX, eigBlockVector)

    if B is not None:
        blockVectorBX = np.dot(blockVectorBX, eigBlockVector)
        aux = blockVectorBX * _lambda[np.newaxis, :]
    else:
        aux = blockVectorX * _lambda[np.newaxis, :]

    blockVectorR = blockVectorAX - aux
    if blockVectorY is not None:
        _applyConstraints(blockVectorR, gramYBY, blockVectorY, blockVectorBY)

    aux = np.sum(blockVectorR.conj() * blockVectorR, 0)
    residualNorms = np.sqrt(np.abs(aux))

    if retLambdaHistory:
        lambdaHistory[bestIterationNumber + 1, :] = _lambda
    if retResidualNormsHistory:
        residualNormsHistory[bestIterationNumber + 1, :] = residualNorms

    if retLambdaHistory:
        lambdaHistory = lambdaHistory[
            : bestIterationNumber + 2, :]
    if retResidualNormsHistory:
        residualNormsHistory = residualNormsHistory[
            : bestIterationNumber + 2, :]

    if np.max(np.abs(residualNorms)) > residualTolerance:
        warnings.warn(
            f"Exited postprocessing with accuracies \n"
            f"{residualNorms}\n"
            f"not reaching the requested tolerance {residualTolerance}.",
            UserWarning, stacklevel=2
        )

    if verbosityLevel:
        print(f"Final postprocessing eigenvalue(s):\n{_lambda}")
        print(f"Final residual norm(s):\n{residualNorms}")

    if retLambdaHistory:
        lambdaHistory = np.vsplit(lambdaHistory, np.shape(lambdaHistory)[0])
        lambdaHistory = [np.squeeze(i) for i in lambdaHistory]
    if retResidualNormsHistory:
        residualNormsHistory = np.vsplit(residualNormsHistory,
                                         np.shape(residualNormsHistory)[0])
        residualNormsHistory = [np.squeeze(i) for i in residualNormsHistory]

    if retLambdaHistory:
        if retResidualNormsHistory:
            return _lambda, blockVectorX, lambdaHistory, residualNormsHistory
        else:
            return _lambda, blockVectorX, lambdaHistory
    else:
        if retResidualNormsHistory:
            return _lambda, blockVectorX, residualNormsHistory
        else:
            return _lambda, blockVectorX

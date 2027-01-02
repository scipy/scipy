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
import weakref
import numpy as np
from scipy.linalg import (eigh, cho_factor, cho_solve, cholesky, svdvals,
                          LinAlgError, get_lapack_funcs, get_blas_funcs)
from scipy.sparse.linalg._interface import LinearOperator
from scipy.sparse import issparse

__all__ = ["lobpcg"]


def _untracked(name, array):
    """Return `array`: the `track` of `lobpcg` without memory monitoring."""
    return array


class _MemoryMonitor:
    """Report, with ``verbosityLevel > 1``, every multivector (an array with
    the ``n`` rows of ``X``) and every small block (a Gram matrix or
    coefficients) that `lobpcg` allocates or releases, gh-27362.

    `track` registers an array where `lobpcg` makes it, under a name, and
    reports it; ``weakref.finalize`` reports its release when NumPy frees it,
    so that a block no longer used but still referenced stays counted until
    it is released. A view or an alias of a registered array is not counted
    again. Each report ends with the numbers and the memory of the active
    multivectors and small blocks. Temporaries inside an expression are not
    reported.
    """

    def __init__(self, n):
        self.n = n
        self.stage = "setup"
        self.active = {}

    def track(self, name, array):
        """Register `array` under `name`, unless it is already registered,
        and return it."""
        if not isinstance(array, np.ndarray) or array.ndim != 2:
            return array
        # The memory is that of the array owning the data, but its shape may
        # differ: a copy of selected columns is a transposed view.
        owner = array
        while isinstance(owner.base, np.ndarray):
            owner = owner.base
        key = id(owner)
        if key not in self.active:
            finalizer = weakref.finalize(owner, self._release, key)
            finalizer.atexit = False
            self.active[key] = (name, array.shape, owner.nbytes, finalizer)
            self._report("+", name, array.shape)
        return array

    def _release(self, key):
        name, shape, _, _ = self.active.pop(key)
        self._report("-", name, shape)

    def _report(self, sign, name, shape):
        number, nbytes, columns = [0, 0], [0, 0], 0
        for _, (rows, cols), size, _ in self.active.values():
            small = int(rows != self.n)
            number[small] += 1
            nbytes[small] += size
            columns += 0 if small else cols
        kind = "multivector" if shape[0] == self.n else "block"
        print(f"lobpcg memory, {self.stage}: {sign} {name} ({kind} "
              f"{shape[0]} x {shape[1]}); active: {number[0]} multivectors "
              f"with {columns} columns ({nbytes[0] / 2**20:.4g} MiB), "
              f"{number[1]} blocks ({nbytes[1] / 2**10:.4g} KiB)")

    def close(self):
        """Stop monitoring and report the blocks still referenced, which
        `lobpcg` returns."""
        names = [name for name, _, _, _ in self.active.values()]
        for _, _, _, finalizer in self.active.values():
            finalizer.detach()
        self.active.clear()
        print(f"lobpcg memory, {self.stage}: still referenced at return: "
              f"{', '.join(names) if names else 'none'}")


def _report_nonhermitian(M, name, track=_untracked):
    """
    Report if `M` is not a Hermitian matrix given its type.
    """
    from scipy.linalg import norm

    md = track(f"{name} - {name}^H", M - M.T.conj())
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


def _ufunc_inplace(ufunc, x, y):
    """Return ``ufunc(x, y)``, computed in the memory of `x` if `x` has the
    dtype of the result, else in a new array, with the same values either way.

    `x` must be a new array, made by `lobpcg`, that is not needed afterwards.
    This saves one block in memory, gh-27362.
    """
    if np.result_type(x, y) == x.dtype:
        return ufunc(x, y, out=x)
    return ufunc(x, y)


def _subtract_into(x, y):
    """Return ``x - y``, computed in the memory of `y` if `y` has the dtype of
    the result, else in a new array, with the same values either way.

    `y` must be a new array, made by `lobpcg`, that is not needed afterwards.
    This saves one block in memory, gh-27362.
    """
    if np.result_type(x, y) == y.dtype:
        return np.subtract(x, y, out=y)
    return x - y


def _add_product_inplace(C, A, B):
    """Add ``A @ B`` to `C` in the memory of `C`, by BLAS ``gemm`` with
    ``beta = 1``, without a temporary of the size of `C`, and return `C`.

    `C` must be a new, writeable array, made by `lobpcg`, with a dtype at
    least as wide as that of ``A @ B``. If `C`, `A` and `B` do not have the
    same BLAS dtype, or `C` is neither C- nor F-contiguous, this is
    ``C += A @ B``. ``gemm`` adds the product to `C` in blocks of the inner
    dimension, so once that dimension exceeds one block, the result can
    differ from ``C + A @ B`` by rounding. This saves one block in memory at
    the update of P, A P and B P, gh-27362.
    """
    # gemm writes into C only if C is writeable; for a read-only C, f2py
    # would write into a copy and leave C unchanged, where C += A @ B raises.
    if (C.dtype == A.dtype == B.dtype and C.dtype.char in "fdFD"
            and C.flags.writeable
            and (C.flags.c_contiguous or C.flags.f_contiguous)):
        gemm = get_blas_funcs("gemm", (C,))
        if C.flags.f_contiguous:
            a, ta = (A, 0) if A.flags.f_contiguous else (A.T, 1)
            b, tb = (B, 0) if B.flags.f_contiguous else (B.T, 1)
            gemm(1.0, a, b, beta=1.0, c=C, trans_a=ta, trans_b=tb,
                 overwrite_c=True)
        else:
            # C^T += B^T A^T in the Fortran-ordered memory of C^T, with plain
            # transposes also in complex arithmetic.
            a, ta = (B.T, 0) if B.T.flags.f_contiguous else (B, 1)
            b, tb = (A.T, 0) if A.T.flags.f_contiguous else (A, 1)
            gemm(1.0, a, b, beta=1.0, c=C.T, trans_a=ta, trans_b=tb,
                 overwrite_c=True)
        return C
    C += A @ B
    return C


def _fortran_block(blocks):
    """Return the block matrix of `blocks`, a list of lists of arrays, as
    ``np.block`` does, but in Fortran order, so that ``eigh`` can overwrite
    it in place, gh-27362."""
    dtype = np.result_type(*[block for row in blocks for block in row])
    rows = [row[0].shape[0] for row in blocks]
    cols = [block.shape[1] for block in blocks[0]]
    matrix = np.empty((sum(rows), sum(cols)), dtype=dtype, order="F")
    r0 = 0
    for row, nr in zip(blocks, rows):
        c0 = 0
        for block, nc in zip(row, cols):
            matrix[r0:r0 + nr, c0:c0 + nc] = block
            c0 += nc
        r0 += nr
    return matrix


def _gram_xr(blockVectorX, blockVectorAX, blockVectorBX, blockVectorR,
             blockVectorAR, blockVectorBR, explicitGramFlag, explicitStep,
             _lambda, normPAP, activeMask, track=_untracked):
    """Return `explicitGramFlag`, updated, and the Gram blocks of ``[X R]``:
    ``X^H A X``, ``(A X)^H R``, ``R^H A R``, ``X^H B X``, ``(B X)^H R`` and
    ``R^H B R``, explicit with `explicitStep` or `explicitGramFlag`, else
    from the Ritz values and the B-orthonormality of X and R.

    `lobpcg` computes them for each Rayleigh-Ritz step, and again if ``eigh``
    fails in a step with P, as they are released before it, gh-27362.
    """
    gramDtype = blockVectorAR.dtype
    gramXAR = track("gramXAR", np.dot(blockVectorAX.T.conj(), blockVectorR))
    gramRAR = track("gramRAR", np.dot(blockVectorR.T.conj(), blockVectorAR))
    # Once explicitGramFlag, forever explicitGramFlag. The implicit Gram
    # matrices take X^H A X as the diagonal matrix of the Ritz values, X as
    # B-orthonormal, and R as B-orthogonal to X, so X stops improving once its
    # residuals reach the errors of that. The residuals are measured by the
    # rows of gramXAR, as the Rayleigh-Ritz method sees them, relative to the
    # norms of the Ritz values and of P^H A P, which does not depend on the
    # scaling of A, B and M, unlike the residual norms. As in lobpcg.m, the
    # Gram matrices become explicit once all active columns of X have
    # converged to sqrt(eps), or one of them to eps^0.7: its residual is soon
    # rounding noise, so that R is not B-orthogonal to X, and X would be lost
    # while other columns still converge, gh-27325.
    if not explicitGramFlag:
        eps = max(np.finfo(block.dtype).eps for block in (
            blockVectorR, blockVectorAR, blockVectorBR))
        scale = max(_frobenius_norm(_lambda), normPAP)
        rowNorms = np.linalg.norm(gramXAR[activeMask], axis=1)
        explicitGramFlag = not (rowNorms.max() > eps**0.5 * scale
                                and rowNorms.min() > eps**0.7 * scale)
    if explicitGramFlag or explicitStep:
        gramRAR = track("gramRAR", (gramRAR + gramRAR.T.conj()) / 2)
        gramXAX = track("gramXAX", np.dot(blockVectorX.T.conj(), blockVectorAX))
        gramXAX = track("gramXAX", (gramXAX + gramXAX.T.conj()) / 2)
        gramXBX = track("gramXBX", np.dot(blockVectorX.T.conj(), blockVectorBX))
        gramRBR = track("gramRBR", np.dot(blockVectorR.T.conj(), blockVectorBR))
        gramXBR = track("gramXBR", np.dot(blockVectorBX.T.conj(), blockVectorR))
    else:
        sizeX, rSize = blockVectorX.shape[1], blockVectorR.shape[1]
        gramXAX = track("gramXAX", np.diag(_lambda).astype(gramDtype))
        gramXBX = track("gramXBX", np.eye(sizeX, dtype=gramDtype))
        gramRBR = track("gramRBR", np.eye(rSize, dtype=gramDtype))
        gramXBR = track("gramXBR", np.zeros((sizeX, rSize), dtype=gramDtype))
    return (explicitGramFlag, gramXAX, gramXAR, gramRAR, gramXBX, gramXBR,
            gramRBR)


def _applyConstraints(blockVectorV, factYBY, blockVectorBY, blockVectorY,
                      track=_untracked):
    """Changes blockVectorV in-place."""
    YBV = track("constraint products", blockVectorBY.T.conj() @ blockVectorV)
    tmp = track("constraint coefficients", cho_solve(factYBY, YBV))
    blockVectorV -= track("constraint correction", blockVectorY @ tmp)


def _b_orthonormalize(B, blockVectorV, blockVectorBV=None,
                      verbosityLevel=0, checkHermitian=False, checkRank=False,
                      track=_untracked, label="V"):
    """in-place B-orthonormalize the given block vector using Cholesky.

    With `checkHermitian`, also fail if ``V^H B V`` is not Hermitian, as when
    ``B V`` is updated by a recurrence and may have drifted from ``B`` times
    ``V``. With `checkRank`, also fail if the columns of ``V`` are
    numerically dependent, see `_factor_rcond`, gh-27325.

    Returns ``V``, ``B V``, the inverse Cholesky factor, and whether ``V`` is
    B-orthonormal to about ``sqrt(eps)``, see `_factor_rcond`. On failure,
    ``V`` and ``B V`` are unchanged, and it returns None, ``B V``, with
    `checkRank` ``V^H B V`` for `_b_orthonormalize_reduce`, or None if
    ``V^H B V`` is not Hermitian, and False.
    `track` reports the blocks made here, named after `label`, see
    `_MemoryMonitor`, gh-27362.
    """
    if blockVectorBV is None:
        if B is None:
            blockVectorBV = blockVectorV
        else:
            # Let an exception raised by B propagate, gh-27271.
            blockVectorBV = track(f"B {label}", B(blockVectorV))
            if blockVectorBV.shape != blockVectorV.shape:
                raise ValueError(
                    f"The shape {blockVectorV.shape} "
                    f"of the orthogonalized matrix not preserved\n"
                    f"and changed to {blockVectorBV.shape} "
                    f"after multiplying by the secondary matrix.\n"
                )

    VBV = track(f"{label}^H B {label}", blockVectorV.T.conj() @ blockVectorBV)
    if checkHermitian and _is_skewed(VBV, track)[0]:
        if verbosityLevel:
            warnings.warn(
                "B times the block vector drifted from its update.",
                UserWarning, skip_file_prefixes=(os.path.dirname(__file__),)
            )
        return None, blockVectorBV, None, False
    try:
        # The Cholesky factor of VBV, which is kept with checkRank.
        factor = track(f"Cholesky factor of {label}^H B {label}",
                       cholesky(VBV, overwrite_a=not checkRank))
        rcond, eps = _factor_rcond(factor, track), np.finfo(factor.dtype).eps
        if checkRank and not rcond > eps ** (1 / 3):
            return None, blockVectorBV, VBV, False
        factor = track(f"inverse Cholesky factor of {label}^H B {label}",
                       _inverse_factor(factor))
        blockVectorV = track(label, _matmul_inplace(
            blockVectorV, factor,
            verbosityLevel=verbosityLevel
        ))
        if B is not None:
            blockVectorBV = track(f"B {label}", _matmul_inplace(
                blockVectorBV, factor,
                verbosityLevel=verbosityLevel
            ))
        return blockVectorV, blockVectorBV, factor, rcond > eps ** (1 / 4)
    except LinAlgError:
        if verbosityLevel:
            warnings.warn(
                "Cholesky has failed.",
                UserWarning, stacklevel=3
            )
        return None, blockVectorBV, VBV if checkRank else None, False


def _inverse_factor(U):
    """Inverse of the Cholesky factor `U` of a Gram matrix, which may be
    overwritten, gh-27325.

    ``scipy.linalg.inv`` gives the same numbers, but warns that `U` is
    ill-conditioned if the columns of the block have very different norms.
    That is a false alarm: the scaling of the columns of a triangular matrix
    does not affect the accuracy of its inverse by LAPACK ``?trtri``.
    """
    trtri = get_lapack_funcs('trtri', (U,))
    invU, info = trtri(U, overwrite_c=True)
    if info != 0:
        raise LinAlgError(f"trtri returned info {info}")
    return invU


def _factor_rcond(U, track=_untracked):
    """Reciprocal 1-norm condition number of the Cholesky factor `U` of a Gram
    matrix ``U^H U``, with the columns of `U` scaled to unit norm, i.e., of
    the factor of the Gram matrix with unit diagonal, by LAPACK ``?trcon``,
    O(m^2) for m columns; 0 if it cannot be computed, gh-27325.

    The orthonormalization of a block by `U` is invariant to the scaling of
    its columns, and loses about ``eps / rcond**2`` of orthogonality. At
    ``rcond <= eps**(1/4)``, that is ``sqrt(eps)`` or more, too much for the
    implicit Gram matrices, see `_gram_xr`. At ``rcond <= eps**(1/3)``, that
    is ``eps**(1/3)`` or more, and the columns count as numerically dependent:
    Cholesky can pass on a numerically singular Gram matrix, and the
    triangular solve then turns rounding errors into new directions, as when
    the iterations run out of space.
    """
    d = np.linalg.norm(U, axis=0)
    if not (np.isfinite(d).all() and (d > 0).all()):
        return 0.0
    U = track("scaled Cholesky factor", U / d)
    trcon = get_lapack_funcs('trcon', (U,))
    rcond, info = trcon(U, norm='1', uplo='U', diag='N')
    return rcond if info == 0 else 0.0


def _b_orthonormalize_reduce(B, blocks, gramVBV, blockVectorX=None,
                             blockVectorBX=None, constraints=None,
                             checkHermitian=False, track=_untracked,
                             label="V"):
    """B-orthonormalize the numerically independent part of `blockVectorV`,
    whose B-orthonormalization by `_b_orthonormalize` failed, gh-27325.

    With ``D`` the B-norms of the columns of ``V``, and ``w`` and ``Q`` the
    eigenvalues and eigenvectors of ``D^{-1} V^H B V D^{-1}``, the columns of
    ``V T``, with ``T = D^{-1} Q w^{-1/2}`` for ``w`` above ``eps`` times the
    largest, are B-orthonormal up to rounding errors, which ``T`` amplifies
    by up to ``eps**(-1/2)``. A column of ``V T`` that was mostly rounding
    errors is dropped too: one whose squared B-norm, times its ``w``, is at
    most ``eps`` times the largest ``w``. ``V T`` is then projected onto the
    B-orthogonal complement of the `constraints`, as ``T`` amplifies the
    rounding errors in their span too, B-orthogonalized against
    `blockVectorX`, if given, and B-orthonormalized by Cholesky, checked as
    in `_b_orthonormalize`; if that fails, the reduction is repeated once.
    ``B V`` and ``A V``, if given, are transformed alike.

    `blocks` is the list ``[V, B V, A V]``, with None for no ``A V``. The
    function takes the blocks out of the list, so that the caller keeps no
    reference to them and each is released once transformed, and projects
    in place the reduced blocks, which it makes, gh-27362. `gramVBV` is
    ``V^H B V`` from `_b_orthonormalize`, and `constraints` is
    ``(factYBY, blockVectorBY, blockVectorY, blockVectorAY)``, where
    `blockVectorAY` is needed only with ``A V``. With
    `checkHermitian`, ``V`` is dropped if ``V^H B V`` is not Hermitian after
    ``T``, which amplifies the drift of a ``B V`` updated by a recurrence.

    Returns ``V``, ``B V`` and ``A V`` with fewer columns, or Nones if no
    column is left. `track` reports the blocks made here, named after
    `label`, gh-27362.
    """
    blockVectorV, blockVectorBV, blockVectorAV = blocks
    blocks.clear()
    gram = gramVBV
    eps = np.finfo(gram.dtype).eps
    for _ in range(2):
        gram = track(f"{label}^H B {label}, symmetrized",
                     (gram + gram.T.conj()) / 2)
        diagonal = np.real(np.diag(gram))
        # Positive B-norms only: a negative diagonal entry, from an
        # indefinite B or a drifted B V, gives no direction.
        ok = np.isfinite(diagonal) & (diagonal > 0)
        d = np.sqrt(np.where(ok, diagonal, 1))
        gram = track(f"{label}^H B {label}, scaled", gram / np.outer(d, d))
        gram[~ok, :] = 0
        gram[:, ~ok] = 0
        if not (ok.any() and np.isfinite(gram).all()):
            break
        try:
            w, Q = eigh(gram, check_finite=False)
            track(f"eigenvectors of {label}^H B {label}", Q)
        except LinAlgError:
            break
        keep = w > eps * w[-1]
        if not (w[-1] > 0 and keep.any()):
            break
        T = track(f"reduction of {label}",
                  Q[:, keep] / np.sqrt(w[keep]) / d[:, np.newaxis])
        blockVectorV = track(f"{label}, reduced", blockVectorV @ T)
        blockVectorBV = (blockVectorV if B is None else
                         track(f"B {label}, reduced", blockVectorBV @ T))
        if blockVectorAV is not None:
            blockVectorAV = track(f"A {label}, reduced", blockVectorAV @ T)
        if constraints is not None:
            factYBY, blockVectorBY, blockVectorY, blockVectorAY = constraints
            coef = track("constraint coefficients", cho_solve(
                factYBY, blockVectorBY.T.conj() @ blockVectorV))
            blockVectorV = track(f"{label}, reduced",
                                 _ufunc_inplace(np.subtract, blockVectorV,
                                                blockVectorY @ coef))
            if B is None:
                blockVectorBV = blockVectorV
            else:
                blockVectorBV = track(f"B {label}, reduced",
                                      _ufunc_inplace(
                                          np.subtract, blockVectorBV,
                                          blockVectorBY @ coef))
            if blockVectorAV is not None:
                blockVectorAV = track(f"A {label}, reduced",
                                      _ufunc_inplace(
                                          np.subtract, blockVectorAV,
                                          blockVectorAY @ coef))
        if blockVectorX is not None:
            if B is None:
                coef = track("coefficients of X",
                             blockVectorX.T.conj() @ blockVectorV)
                blockVectorV = track(f"{label}, reduced",
                                     _ufunc_inplace(np.subtract, blockVectorV,
                                                    blockVectorX @ coef))
                blockVectorBV = blockVectorV
            else:
                coef = track("coefficients of X",
                             blockVectorBX.T.conj() @ blockVectorV)
                blockVectorV = track(f"{label}, reduced",
                                     _ufunc_inplace(np.subtract, blockVectorV,
                                                    blockVectorX @ coef))
                blockVectorBV = track(f"B {label}, reduced",
                                      _ufunc_inplace(
                                          np.subtract, blockVectorBV,
                                          blockVectorBX @ coef))
        gram = track(f"{label}^H B {label}, reduced",
                     blockVectorV.T.conj() @ blockVectorBV)
        if checkHermitian and _is_skewed(gram, track)[0]:
            break
        good = w[keep] * np.real(np.diag(gram)) > eps * w[-1]
        if not good.any():
            break
        if not good.all():
            blockVectorV = track(f"{label}, reduced", blockVectorV[:, good])
            blockVectorBV = (blockVectorV if B is None else
                             track(f"B {label}, reduced", blockVectorBV[:, good]))
            if blockVectorAV is not None:
                blockVectorAV = track(f"A {label}, reduced",
                                      blockVectorAV[:, good])
            gram = track(f"{label}^H B {label}, reduced", gram[np.ix_(good, good)])
        try:
            factor = track(f"Cholesky factor of {label}^H B {label}",
                           cholesky((gram + gram.T.conj()) / 2))
        except LinAlgError:
            # Repeat the reduction, with gram for the new V.
            continue
        if not _factor_rcond(factor, track) > eps ** (1 / 3):
            continue
        factor = track(f"inverse Cholesky factor of {label}^H B {label}",
                       _inverse_factor(factor))
        blockVectorV = track(label, blockVectorV @ factor)
        blockVectorBV = (blockVectorV if B is None else
                         track(f"B {label}", blockVectorBV @ factor))
        if blockVectorAV is not None:
            blockVectorAV = track(f"A {label}", blockVectorAV @ factor)
        return blockVectorV, blockVectorBV, blockVectorAV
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


def _frobenius_norm(M):
    """Frobenius norm of the array `M` by BLAS ``nrm2``, which scales, so it
    does not overflow or underflow, unlike a sum of squares, gh-27325."""
    nrm2 = get_blas_funcs("nrm2", dtype=M.dtype)
    return nrm2(M.ravel(order="K"))


def _is_skewed(gram, track=_untracked):
    """Whether the Gram matrix `gram` of a Hermitian operator is not Hermitian
    beyond ``sqrt(eps)``, relative to the norm of its Hermitian part, and the
    norm of `gram`, both in the Frobenius norm, as in lobpcg.m, gh-27325.

    As ``norm(gram + gram^H)**2 = 4*norm(gram)**2 - norm(gram - gram^H)**2``,
    this needs only one temporary and two norms.
    """
    skew = track("skew-Hermitian part", gram - gram.T.conj())
    eps = np.finfo(gram.dtype).eps
    normGram = _frobenius_norm(gram)
    return (_frobenius_norm(skew) * np.sqrt(1 + eps)
            > 2 * np.sqrt(eps) * normGram), normGram


def _get_indx(_lambda, num, largest):
    """Get `num` indices into `_lambda` depending on `largest` option."""
    ii = np.argsort(_lambda)
    if largest:
        ii = ii[:-num - 1:-1]
    else:
        ii = ii[:num]

    return ii


def _handle_gramA_gramB_verbosity(gramA, gramB, verbosityLevel,
                                  track=_untracked):
    if verbosityLevel:
        _report_nonhermitian(gramA, "gramA", track)
        _report_nonhermitian(gramB, "gramB", track)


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
        With ``verbosityLevel > 1``, every multivector and small block that
        is allocated or released is also reported, with the numbers and the
        memory of those still referenced.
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
    # Keep no reference to the input, which may be a temporary, gh-27362.
    X = None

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

    # Report the blocks allocated and released, gh-27362.
    monitor = _MemoryMonitor(n) if verbosityLevel > 1 else None
    track = _untracked if monitor is None else monitor.track
    track("blockVectorX", blockVectorX)

    A = _makeMatMat(A)
    B = _makeMatMat(B)
    M = _makeMatMat(M)

    # Apply constraints to X.
    if blockVectorY is not None:

        if B is not None:
            blockVectorBY = track("blockVectorBY", B(blockVectorY))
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
        gramYBY = track("gramYBY", blockVectorY.T.conj() @ blockVectorBY)
        try:
            # gramYBY is a Cholesky factor from now on...
            gramYBY = cho_factor(gramYBY, overwrite_a=True)
            track("gramYBY", gramYBY[0])
        except LinAlgError as e:
            raise ValueError("Linearly dependent constraints") from e

        _applyConstraints(blockVectorX, gramYBY, blockVectorBY, blockVectorY,
                          track)

    ##
    # B-orthonormalize X. `accurate` tells whether X, and R and P in the
    # iterations, are B-orthonormal to about sqrt(eps), as the implicit Gram
    # matrices take them, see `_factor_rcond`, gh-27325.
    blockVectorX, blockVectorBX, _, accurate = _b_orthonormalize(
        B, blockVectorX, verbosityLevel=verbosityLevel, track=track,
        label="blockVectorX")
    if blockVectorX is None:
        raise ValueError("Linearly dependent initial approximations")

    ##
    # Compute the initial Ritz vectors: solve the eigenproblem.
    blockVectorAX = track("blockVectorAX", A(blockVectorX))
    if blockVectorAX.shape != blockVectorX.shape:
        raise ValueError(
            f"The shape {blockVectorX.shape} "
            f"of the initial approximations not preserved\n"
            f"and changed to {blockVectorAX.shape} "
            f"after multiplying by the primary matrix.\n"
        )

    gramXAX = track("gramXAX", blockVectorX.T.conj() @ blockVectorAX)
    # Report non-finite values, gh-27272.
    if not np.isfinite(gramXAX).all():
        raise ValueError(
            "Non-finite values after multiplying the initial approximations "
            "by the primary matrix."
        )

    # The upper triangle, as in the Rayleigh-Ritz steps of the iterations
    # below, gh-27325.
    _lambda, eigBlockVector = eigh(gramXAX, lower=False, check_finite=False)
    track("eigBlockVector", eigBlockVector)
    ii = _get_indx(_lambda, sizeX, largest)
    _lambda = _lambda[ii]
    if retLambdaHistory:
        lambdaHistory[0, :] = _lambda

    eigBlockVector = track("eigBlockVector", np.asarray(eigBlockVector[:, ii]))
    blockVectorX = track("blockVectorX", _matmul_inplace(
        blockVectorX, eigBlockVector,
        verbosityLevel=verbosityLevel
    ))
    blockVectorAX = track("blockVectorAX", _matmul_inplace(
        blockVectorAX, eigBlockVector,
        verbosityLevel=verbosityLevel
    ))
    if B is not None:
        blockVectorBX = track("blockVectorBX", _matmul_inplace(
            blockVectorBX, eigBlockVector,
            verbosityLevel=verbosityLevel
        ))
    # The initial Rayleigh-Ritz matrices are not needed anymore, gh-27362.
    gramXAX = eigBlockVector = None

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
    # Whether A X and B X were just computed, not updated by the recurrence,
    # whether their last recomputation for dependent residuals did not help,
    # and A Y, computed only once P with constraints is reduced, gh-27325.
    axFresh = True
    retryUseless = False
    blockVectorAY = None
    while iterationNumber < maxiter:
        iterationNumber += 1
        if monitor is not None:
            monitor.stage = f"iteration {iterationNumber}"
        # A residual-jump restart drops P for this iteration only, gh-27266.
        forcedRestart = False

        if B is not None:
            aux = track("aux", blockVectorBX * _lambda[np.newaxis, :])
        else:
            aux = track("aux", blockVectorX * _lambda[np.newaxis, :])

        blockVectorR = track("blockVectorR", blockVectorAX - aux)
        aux = None  # released before the residual norms, gh-27362
        if blockVectorY is not None:
            # Project the residuals onto the complement of span(B Y),
            # by _applyConstraints with the roles of Y and B Y swapped, gh-27265.
            _applyConstraints(blockVectorR, gramYBY, blockVectorY, blockVectorBY,
                              track)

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
            # The residuals stay those of the updated A X and B X, so axFresh
            # is not set: if they are dependent, they are recomputed below, not
            # taken as out of space, gh-27325.
            forcedRestart = True
            blockVectorAX = track("blockVectorAX", A(blockVectorX))
            if blockVectorAX.shape != blockVectorX.shape:
                raise ValueError(
                    f"The shape {blockVectorX.shape} "
                    f"of the restarted iterate not preserved\n"
                    f"and changed to {blockVectorAX.shape} "
                    f"after multiplying by the primary matrix.\n"
                )
            if B is not None:
                blockVectorBX = track("blockVectorBX", B(blockVectorX))
                if blockVectorBX.shape != blockVectorX.shape:
                    raise ValueError(
                        f"The shape {blockVectorX.shape} "
                        f"of the restarted iterate not preserved\n"
                        f"and changed to {blockVectorBX.shape} "
                        f"after multiplying by the secondary matrix.\n"
                    )

        # NaN residual norms do not count as converged, gh-27272. A converged
        # vector iterates again if its residual norm exceeds the tolerance: the
        # Rayleigh-Ritz method rotates the vectors in the eigenspace of a
        # multiple eigenvalue arbitrarily, so that a converged one can change
        # places with one still iterated, gh-27325.
        activeMask = ~(residualNorms <= residualTolerance)
        currentBlockSize = activeMask.sum()

        if verbosityLevel:
            print(f"iteration {iterationNumber}")
            print(f"current block size: {currentBlockSize}")
            print(f"eigenvalue(s):\n{_lambda}")
            print(f"residual norm(s):\n{residualNorms}")

        if currentBlockSize == 0:
            break

        activeBlockVectorR = track("activeBlockVectorR",
                                   _as2d(blockVectorR[:, activeMask]))
        # Only the active columns of R are used from here on: release the
        # full block, gh-27362.
        blockVectorR = None

        # Likewise for P, also named pp, app and bpp: each full block is
        # released once its active columns are copied, and a residual-jump
        # restart drops them, gh-27362.
        if iterationNumber > 0 and not forcedRestart:
            activeBlockVectorP = track("activeBlockVectorP",
                                       _as2d(blockVectorP[:, activeMask]))
            blockVectorP = pp = None
            activeBlockVectorAP = track("activeBlockVectorAP",
                                        _as2d(blockVectorAP[:, activeMask]))
            blockVectorAP = app = None
            if B is not None:
                activeBlockVectorBP = track("activeBlockVectorBP",
                                            _as2d(blockVectorBP[:, activeMask]))
        blockVectorP = blockVectorAP = blockVectorBP = pp = app = bpp = None

        if M is not None:
            # Apply preconditioner T to the active residuals.
            activeBlockVectorR = track("activeBlockVectorR", M(activeBlockVectorR))

        ##
        # Apply constraints to the preconditioned residuals.
        if blockVectorY is not None:
            _applyConstraints(activeBlockVectorR,
                              gramYBY,
                              blockVectorBY,
                              blockVectorY,
                              track)

        ##
        # B-orthogonalize the preconditioned residuals to X.
        if B is not None:
            coef = track("coefficients of X",
                         blockVectorBX.T.conj() @ activeBlockVectorR)
        else:
            coef = track("coefficients of X",
                         blockVectorX.T.conj() @ activeBlockVectorR)
        # R - X coef in the memory of X coef, gh-27362.
        activeBlockVectorR = track("activeBlockVectorR", _subtract_into(
            activeBlockVectorR, track("X times its coefficients",
                                      blockVectorX @ coef)))
        coef = None

        ##
        # B-orthonormalize the preconditioned residuals by Cholesky, unless it
        # fails or its factor is too ill-conditioned, gh-27325. The residuals,
        # computed from A X and B X updated by the recurrence, can be nearly
        # dependent near attainable accuracy, more so in float32, while those
        # of A and B times X are not: as in lobpcg.m, A X and B X, the
        # residuals and their norms are then recomputed, P is dropped in this
        # iteration, and the residuals are B-orthonormalized again. If they
        # are still dependent, the iterations have run out of space, e.g.,
        # in an invariant subspace of dimension less than twice the block
        # size: they go on in the space that is left, with the independent
        # directions of the residuals. A X and B X are not recomputed if they
        # are fresh, nor after a recomputation that did not help, until the
        # residuals are independent again; but they are recomputed before
        # the iterations stop, if no direction is left.
        constraintsR = (None if blockVectorY is None
                        else (gramYBY, blockVectorBY, blockVectorY, None))
        for residualPass in range(2):
            if residualPass == 1:
                if verbosityLevel:
                    warnings.warn(
                        f"Residuals not of full rank at iteration "
                        f"{iterationNumber}; recomputing A X and B X.",
                        UserWarning,
                        skip_file_prefixes=(os.path.dirname(__file__),)
                    )
                forcedRestart = True
                axFresh = True
                # P is dropped in this iteration, see below, gh-27362.
                activeBlockVectorP = activeBlockVectorAP = None
                activeBlockVectorBP = None
                blockVectorAX = track("blockVectorAX", A(blockVectorX))
                if B is not None:
                    blockVectorBX = track("blockVectorBX", B(blockVectorX))
                    aux = track("aux", blockVectorBX * _lambda[np.newaxis, :])
                else:
                    aux = track("aux", blockVectorX * _lambda[np.newaxis, :])
                blockVectorR = track("blockVectorR", blockVectorAX - aux)
                aux = None  # as above, gh-27362
                if blockVectorY is not None:
                    _applyConstraints(blockVectorR, gramYBY, blockVectorY,
                                      blockVectorBY, track)
                aux = np.sum(blockVectorR.conj() * blockVectorR, 0)
                residualNorms = np.sqrt(np.abs(aux))
                if retResidualNormsHistory:
                    residualNormsHistory[iterationNumber, :] = residualNorms
                # The recomputed residual norms replace those of this iterate,
                # so they can also make it the best one, gh-27325.
                residualNorm = np.sum(np.abs(residualNorms)) / sizeX
                if (residualNorm < smallestResidualNorm
                        or bestIterationNumber == iterationNumber):
                    smallestResidualNorm = residualNorm
                    bestIterationNumber = iterationNumber
                    bestblockVectorX = blockVectorX
                # The recomputed residual norms also update the active set.
                activeMask = ~(residualNorms <= residualTolerance)
                currentBlockSize = activeMask.sum()
                if currentBlockSize == 0:
                    break
                activeBlockVectorR = track("activeBlockVectorR",
                                           _as2d(blockVectorR[:, activeMask]))
                blockVectorR = None  # as above, gh-27362
                if M is not None:
                    activeBlockVectorR = track("activeBlockVectorR",
                                               M(activeBlockVectorR))
                if blockVectorY is not None:
                    _applyConstraints(activeBlockVectorR, gramYBY,
                                      blockVectorBY, blockVectorY, track)
                if B is not None:
                    coef = track("coefficients of X",
                                 blockVectorBX.T.conj() @ activeBlockVectorR)
                else:
                    coef = track("coefficients of X",
                                 blockVectorX.T.conj() @ activeBlockVectorR)
                activeBlockVectorR = track(
                    "activeBlockVectorR", _subtract_into(activeBlockVectorR, track(
                        "X times its coefficients", blockVectorX @ coef)))
                coef = None
            aux = _b_orthonormalize(B, activeBlockVectorR,
                                    verbosityLevel=verbosityLevel,
                                    checkRank=True, track=track,
                                    label="activeBlockVectorR")
            accurate = accurate and aux[3]
            if aux[0] is not None:
                activeBlockVectorR, activeBlockVectorBR, *_ = aux
                retryUseless = False
                break
            if residualPass == 0 and not (axFresh or retryUseless):
                continue
            # R and B R are handed over to the reduction, which releases
            # each once reduced, gh-27362.
            blocks, gramVBV = [activeBlockVectorR, aux[1], None], aux[2]
            activeBlockVectorR = aux = None
            aux = _b_orthonormalize_reduce(
                B, blocks, gramVBV,
                blockVectorX=blockVectorX, blockVectorBX=blockVectorBX,
                constraints=constraintsR, track=track,
                label="activeBlockVectorR")
            blocks = gramVBV = None
            activeBlockVectorR, activeBlockVectorBR, _ = aux
            if activeBlockVectorR is not None:
                if residualPass == 1:
                    retryUseless = True
                break
            if axFresh:
                break

        if currentBlockSize == 0:
            break
        if activeBlockVectorR is None:
            warnings.warn(
                f"Failed at iteration {iterationNumber} with accuracies "
                f"{residualNorms}\n not reaching the requested "
                f"tolerance {residualTolerance}.",
                UserWarning, stacklevel=2
            )
            break

        if iterationNumber > 0 and forcedRestart:
            # P is dropped in an iteration with A X recomputed, as it comes
            # from the residuals of the updated A X, so it is not
            # B-orthonormalized, gh-27325.
            restart = True
        elif iterationNumber > 0:
            if B is not None:
                # B P is updated by the recurrence, as A P is (see the test
                # of P^H A P below): drop P also once P^H B P is not
                # Hermitian, as in lobpcg.m, gh-27325.
                aux = _b_orthonormalize(
                    B, activeBlockVectorP, activeBlockVectorBP,
                    verbosityLevel=verbosityLevel, checkHermitian=True,
                    checkRank=True, track=track, label="activeBlockVectorP"
                )
            else:
                aux = _b_orthonormalize(B, activeBlockVectorP,
                                        verbosityLevel=verbosityLevel,
                                        checkRank=True, track=track,
                                        label="activeBlockVectorP")
            accurate = accurate and aux[3]
            # Function _b_orthonormalize returns None if Cholesky fails
            restart = aux[0] is None
            if not restart:
                activeBlockVectorP, bp, invR, _ = aux
                activeBlockVectorAP = track("activeBlockVectorAP", _matmul_inplace(
                    activeBlockVectorAP, invR,
                    verbosityLevel=verbosityLevel
                ))
            elif aux[2] is not None:
                # P is numerically dependent, but has not drifted: keep its
                # independent directions, gh-27325, with A Y to project A P
                # onto the constraints with P.
                constraintsP = None
                if blockVectorY is not None:
                    if blockVectorAY is None:
                        blockVectorAY = track("blockVectorAY", A(blockVectorY))
                        if blockVectorAY.shape != blockVectorY.shape:
                            raise ValueError(
                                f"The shape {blockVectorY.shape} "
                                f"of the constraint not preserved\n"
                                f"and changed to {blockVectorAY.shape} "
                                f"after multiplying by the primary matrix.\n"
                            )
                    constraintsP = (gramYBY, blockVectorBY, blockVectorY,
                                    blockVectorAY)
                # P, B P and A P are handed over likewise, gh-27362.
                blocks = [activeBlockVectorP, aux[1], activeBlockVectorAP]
                gramVBV = aux[2]
                activeBlockVectorP = activeBlockVectorAP = None
                activeBlockVectorBP = aux = None
                aux = _b_orthonormalize_reduce(
                    B, blocks, gramVBV,
                    constraints=constraintsP, checkHermitian=B is not None,
                    track=track, label="activeBlockVectorP")
                blocks = gramVBV = None
                restart = aux[0] is None
                if not restart:
                    activeBlockVectorP, bp, activeBlockVectorAP = aux
            if B is not None and not restart:
                activeBlockVectorBP = bp
        # The tuples and aliases of the results of the B-orthonormalizations
        # would keep R and P, and P is not used after a failed one, gh-27362.
        aux = bp = invR = _ = None
        if restart:
            activeBlockVectorP = activeBlockVectorAP = activeBlockVectorBP = None

        # A R is computed only after P is B-orthonormalized, so that it is not
        # alive together with the temporaries of that step, gh-27362.
        activeBlockVectorAR = track("activeBlockVectorAR", A(activeBlockVectorR))

        # The R and P blocks have fewer columns than the active part of X if
        # some were dependent, gh-27325.
        rSize = activeBlockVectorR.shape[1]
        pSize = 0 if restart else activeBlockVectorP.shape[1]

        # Mean of the recent condition estimates of gramB, as in lobpcg.m.
        recent = max(0, iterationNumber - 10 - int(np.log(currentBlockSize) + 0.5))
        condestGmean = np.mean(condestGhistory[recent:])

        ##
        # Perform the Rayleigh Ritz Procedure:
        # Compute symmetric Gram matrices:

        # Shared memory assignments to simplify the code
        if B is None:
            blockVectorBX = blockVectorX
            activeBlockVectorBR = activeBlockVectorR
            if not restart:
                activeBlockVectorBP = activeBlockVectorP

        normPAP = 0
        if not restart:
            # A P is updated by the recurrence, not recomputed, so P^H A P is
            # Hermitian only while A P stays consistent with A times P. After
            # stagnation, P is rounding noise, its update nearly cancels, and
            # the drift of A P can grow until the Rayleigh-Ritz step gives
            # Ritz values below the exact ones. As in lobpcg.m, P is dropped
            # once P^H A P is not Hermitian, gh-27325; P^H B P is tested in
            # the B-orthonormalization of P above. As in lobpcg.m, P^H A P is
            # tested before the other Gram blocks of P are made, and released
            # with the restart, gh-27362.
            gramPAP = track("gramPAP",
                            np.dot(activeBlockVectorP.T.conj(), activeBlockVectorAP))
            skewed, normPAP = _is_skewed(gramPAP, track)
            if skewed:
                gramPAP = None
                # Do not pass the drifted norm to the scale check in _gram_xr,
                # as P is dropped for this step, gh-27325.
                normPAP = 0
                if verbosityLevel:
                    warnings.warn(
                        f"Restart at iteration {iterationNumber} without P: "
                        "A P drifted from A times P.",
                        UserWarning,
                        skip_file_prefixes=(os.path.dirname(__file__),)
                    )
                restart = True

        # Common submatrices. As in lobpcg.m, each block is the image of its
        # row block times its column block, e.g., (A X)^H R, not X^H (A R):
        # the rows of X then use only A X and B X, updated by the recurrence.
        # Mixing them with the computed A R and B R made the Rayleigh-Ritz
        # matrix inconsistent, with Ritz values below the smallest
        # eigenvalue in float32, gh-27325.
        gramDtype = activeBlockVectorAR.dtype
        # After an inaccurate B-orthonormalization of X, R or P, the Gram
        # matrices of the step are explicit: implicit ones would give X errors
        # that later implicit ones never correct. In single precision (including
        # mixed precision where R or B R is single while A R is double, matching
        # _gram_xr), they are explicit in all steps, as the errors of implicit
        # ones can reach sqrt(eps), so X could stop improving before the switch
        # in _gram_xr. But the first step is implicit, and the next one then
        # corrects X: explicit Gram matrices are symmetrized, which would hide a
        # non-Hermitian A from _report_nonhermitian, gh-27325.
        explicitStep = iterationNumber > 0 and not (
            accurate and all(b.dtype.char in "dD" for b in (
                activeBlockVectorR, activeBlockVectorAR,
                activeBlockVectorBR)))
        (explicitGramFlag, gramXAX, gramXAR, gramRAR, gramXBX, gramXBR,
         gramRBR) = _gram_xr(blockVectorX, blockVectorAX, blockVectorBX,
                             activeBlockVectorR, activeBlockVectorAR,
                             activeBlockVectorBR, explicitGramFlag,
                             explicitStep, _lambda, normPAP, activeMask, track)
        explicitStep = explicitStep or explicitGramFlag
        # An explicit step also B-orthonormalizes X.
        accurate = accurate or explicitStep

        if not restart:
            gramXAP = track("gramXAP",
                            np.dot(blockVectorAX.T.conj(), activeBlockVectorP))
            gramRAP = track("gramRAP",
                            np.dot(activeBlockVectorAR.T.conj(), activeBlockVectorP))
            gramXBP = track("gramXBP",
                            np.dot(blockVectorBX.T.conj(), activeBlockVectorP))
            gramRBP = track("gramRBP",
                            np.dot(activeBlockVectorBR.T.conj(), activeBlockVectorP))
            if explicitStep:
                gramPAP = track("gramPAP", (gramPAP + gramPAP.T.conj()) / 2)
                gramPBP = track("gramPBP", np.dot(activeBlockVectorP.T.conj(),
                                                  activeBlockVectorBP))
            else:
                gramPBP = track("gramPBP", np.eye(pSize, dtype=gramDtype))

            gramA = track("gramA", _fortran_block(
                [
                    [gramXAX, gramXAR, gramXAP],
                    [gramXAR.T.conj(), gramRAR, gramRAP],
                    [gramXAP.T.conj(), gramRAP.T.conj(), gramPAP],
                ]
            ))
            gramB = track("gramB", _fortran_block(
                [
                    [gramXBX, gramXBR, gramXBP],
                    [gramXBR.T.conj(), gramRBR, gramRBP],
                    [gramXBP.T.conj(), gramRBP.T.conj(), gramPBP],
                ]
            ))
            # Only gramA and gramB use the blocks of P from here on, gh-27362.
            gramXAP = gramRAP = gramPAP = gramXBP = gramRBP = gramPBP = None

            _handle_gramA_gramB_verbosity(gramA, gramB, verbosityLevel, track)

            # A step rejected before eigh, for the reason given, or a failed
            # eigh restarts without P; a rejection is not reported as a
            # failure of eigh, which is not called then, gh-27362.
            reason = None
            if not (np.isfinite(gramA).all() and np.isfinite(gramB).all()):
                reason = "non-finite Gram matrices"
            else:
                try:
                    condestG = _log_cond(gramB)
                    if _is_ill_conditioned(condestG, condestGmean, gramB.dtype):
                        # Restart, dropping P from the Rayleigh-Ritz procedure,
                        # gh-27268.
                        reason = "ill-conditioned Gram matrix"
                    else:
                        # Read the upper triangles, as eig in lobpcg.m does in
                        # MATLAB and Octave. The components of the Ritz vectors
                        # of converged columns along R and P are tiny; reading
                        # the lower triangles, eigh returns them as exact
                        # zeros, so P gets zero columns and is dropped in most
                        # iterations after stagnation, gh-27325. In place,
                        # gh-27362: eigh writes the eigenvectors over gramA and
                        # the Cholesky factor of gramB over its upper triangle,
                        # which is why both are in Fortran order; neither is
                        # read afterwards. The Gram blocks of [X R] are
                        # released before eigh and recomputed only if it
                        # fails, for the restart.
                        gramXAX = gramXAR = gramRAR = None
                        gramXBX = gramXBR = gramRBR = None
                        _lambda, eigBlockVector = eigh(gramA,
                                                       gramB,
                                                       lower=False,
                                                       overwrite_a=True,
                                                       overwrite_b=True,
                                                       check_finite=False)
                        track("eigBlockVector", eigBlockVector)
                except LinAlgError as e:
                    # raise ValueError("eigh failed in lobpcg iterations") from e
                    if verbosityLevel:
                        warnings.warn(
                            f"eigh failed at iteration {iterationNumber} \n"
                            f"with error {e} causing a restart.\n",
                            UserWarning, stacklevel=2
                        )
                    restart = True
            if reason is not None:
                if verbosityLevel:
                    warnings.warn(
                        f"Restart at iteration {iterationNumber} without P: "
                        f"{reason}.",
                        UserWarning,
                        skip_file_prefixes=(os.path.dirname(__file__),)
                    )
                restart = True
            if restart:
                # Try again after dropping the direction vectors P from RR,
                # with the Gram blocks of [X R] recomputed if released, gh-27362.
                if gramXAX is None:
                    (explicitGramFlag, gramXAX, gramXAR, gramRAR, gramXBX,
                     gramXBR, gramRBR) = _gram_xr(
                         blockVectorX, blockVectorAX, blockVectorBX,
                         activeBlockVectorR, activeBlockVectorAR,
                         activeBlockVectorBR, explicitGramFlag,
                         explicitStep, _lambda, normPAP, activeMask, track)

        if restart:
            # P is not used: release it, and the Gram matrices with it, gh-27362.
            activeBlockVectorP = activeBlockVectorAP = activeBlockVectorBP = None
            gramA = gramB = None
            gramA = track("gramA", _fortran_block([[gramXAX, gramXAR],
                                             [gramXAR.T.conj(), gramRAR]]))
            gramB = track("gramB", _fortran_block([[gramXBX, gramXBR],
                                             [gramXBR.T.conj(), gramRBR]]))
            # No other attempt follows: the Gram blocks of [X R] are released
            # before eigh, as in lobpcg.m, gh-27362.
            gramXAX = gramXAR = gramRAR = None
            gramXBX = gramXBR = gramRBR = None

            _handle_gramA_gramB_verbosity(gramA, gramB, verbosityLevel, track)

            if not (np.isfinite(gramA).all() and np.isfinite(gramB).all()):
                # Not reported as a failure of eigh, which is not called,
                # gh-27362.
                warnings.warn(
                    "The Gram matrices are non-finite at iteration "
                    f"{iterationNumber}: the iterations stop.",
                    UserWarning,
                    skip_file_prefixes=(os.path.dirname(__file__),)
                )
                break
            try:
                condestG = _log_cond(gramB)
                # The upper triangles also without P: the coefficients of R
                # give the next P, which would get zero columns from exactly
                # zero coefficients, gh-27325. In place as above, gh-27362.
                _lambda, eigBlockVector = eigh(gramA,
                                               gramB,
                                               lower=False,
                                               overwrite_a=True,
                                               overwrite_b=True,
                                               check_finite=False)
                track("eigBlockVector", eigBlockVector)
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
        eigBlockVector = track("eigBlockVector", eigBlockVector[:, ii])
        condestGhistory.append(condestG)
        if retLambdaHistory:
            lambdaHistory[iterationNumber + 1, :] = _lambda
        # The update of the Ritz vectors needs only eigBlockVector, gh-27362.
        gramA = gramB = gramXAX = gramXAR = gramRAR = None
        gramXBX = gramXBR = gramRBR = None

        # Compute Ritz vectors.
        if B is not None:
            if not restart:
                eigBlockVectorX = eigBlockVector[:sizeX]
                eigBlockVectorR = eigBlockVector[sizeX:sizeX + rSize]
                eigBlockVectorP = eigBlockVector[sizeX + rSize:]

                # Each block of R and P is released once used, and P times its
                # coefficients is added in place, gh-27362.
                pp = track("blockVectorP",
                           np.dot(activeBlockVectorR, eigBlockVectorR))
                pp = _add_product_inplace(pp, activeBlockVectorP, eigBlockVectorP)
                activeBlockVectorR = activeBlockVectorP = None

                app = track("blockVectorAP",
                            np.dot(activeBlockVectorAR, eigBlockVectorR))
                app = _add_product_inplace(app, activeBlockVectorAP, eigBlockVectorP)
                activeBlockVectorAR = activeBlockVectorAP = None

                bpp = track("blockVectorBP",
                            np.dot(activeBlockVectorBR, eigBlockVectorR))
                bpp = _add_product_inplace(bpp, activeBlockVectorBP, eigBlockVectorP)
                activeBlockVectorBR = activeBlockVectorBP = None
            else:
                eigBlockVectorX = eigBlockVector[:sizeX]
                eigBlockVectorR = eigBlockVector[sizeX:]

                pp = track("blockVectorP",
                           np.dot(activeBlockVectorR, eigBlockVectorR))
                activeBlockVectorR = None
                app = track("blockVectorAP",
                            np.dot(activeBlockVectorAR, eigBlockVectorR))
                activeBlockVectorAR = None
                bpp = track("blockVectorBP",
                            np.dot(activeBlockVectorBR, eigBlockVectorR))
                activeBlockVectorBR = None

            # X, A X and B X are updated in place of their new parts, gh-27362.
            blockVectorX = track("blockVectorX", _ufunc_inplace(
                np.add, np.dot(blockVectorX, eigBlockVectorX), pp))
            blockVectorAX = track("blockVectorAX", _ufunc_inplace(
                np.add, np.dot(blockVectorAX, eigBlockVectorX), app))
            blockVectorBX = track("blockVectorBX", _ufunc_inplace(
                np.add, np.dot(blockVectorBX, eigBlockVectorX), bpp))

            blockVectorP, blockVectorAP, blockVectorBP = pp, app, bpp

        else:
            if not restart:
                eigBlockVectorX = eigBlockVector[:sizeX]
                eigBlockVectorR = eigBlockVector[sizeX:sizeX + rSize]
                eigBlockVectorP = eigBlockVector[sizeX + rSize:]

                # Each block of R and P is released once used, and P times its
                # coefficients is added in place; B R and B P are R and P,
                # gh-27362.
                pp = track("blockVectorP",
                           np.dot(activeBlockVectorR, eigBlockVectorR))
                pp = _add_product_inplace(pp, activeBlockVectorP, eigBlockVectorP)
                activeBlockVectorR = activeBlockVectorBR = None
                activeBlockVectorP = activeBlockVectorBP = None

                app = track("blockVectorAP",
                            np.dot(activeBlockVectorAR, eigBlockVectorR))
                app = _add_product_inplace(app, activeBlockVectorAP, eigBlockVectorP)
                activeBlockVectorAR = activeBlockVectorAP = None
            else:
                eigBlockVectorX = eigBlockVector[:sizeX]
                eigBlockVectorR = eigBlockVector[sizeX:]

                pp = track("blockVectorP",
                           np.dot(activeBlockVectorR, eigBlockVectorR))
                activeBlockVectorR = activeBlockVectorBR = None
                app = track("blockVectorAP",
                            np.dot(activeBlockVectorAR, eigBlockVectorR))
                activeBlockVectorAR = None

            # As above, gh-27362; B X is X: the alias must not keep the
            # previous X.
            blockVectorX = track("blockVectorX", _ufunc_inplace(
                np.add, np.dot(blockVectorX, eigBlockVectorX), pp))
            blockVectorAX = track("blockVectorAX", _ufunc_inplace(
                np.add, np.dot(blockVectorAX, eigBlockVectorX), app))
            blockVectorBX = blockVectorX

            blockVectorP, blockVectorAP = pp, app
        # A X and B X are now updated by the recurrence, gh-27325.
        axFresh = False
        # Release the coefficients of the Ritz vectors, gh-27362.
        eigBlockVector = eigBlockVectorX = eigBlockVectorR = None
        eigBlockVectorP = None

    # Release what only the iterations use, gh-27362.
    blockVectorP = blockVectorAP = blockVectorBP = pp = app = bpp = None
    activeBlockVectorR = activeBlockVectorAR = activeBlockVectorBR = None
    activeBlockVectorP = activeBlockVectorAP = activeBlockVectorBP = None
    aux = bp = invR = _ = coef = None
    eigBlockVector = eigBlockVectorX = eigBlockVectorR = eigBlockVectorP = None
    gramA = gramB = gramXAX = gramXAR = gramRAR = None
    gramXBX = gramXBR = gramRBR = None
    # The tuples of the constraints would keep their blocks, and A Y is used
    # only to reduce P, gh-27362.
    constraintsR = constraintsP = blockVectorAY = None
    if monitor is not None:
        monitor.stage = "postprocessing"

    if B is not None:
        aux = track("aux", blockVectorBX * _lambda[np.newaxis, :])
    else:
        aux = track("aux", blockVectorX * _lambda[np.newaxis, :])

    blockVectorR = track("blockVectorR", blockVectorAX - aux)
    if blockVectorY is not None:
        _applyConstraints(blockVectorR, gramYBY, blockVectorY, blockVectorBY,
                          track)

    aux = np.sum(blockVectorR.conj() * blockVectorR, 0)
    residualNorms = np.sqrt(np.abs(aux))
    # Only the norms of R are used, and A X and B X are computed again for
    # the returned X, gh-27362.
    blockVectorR = blockVectorAX = blockVectorBX = None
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
    bestblockVectorX = None  # the next update of X releases it, gh-27362
    # Making eigenvectors "exactly" satisfy the blockVectorY constrains
    if blockVectorY is not None:
        _applyConstraints(blockVectorX,
                          gramYBY,
                          blockVectorBY,
                          blockVectorY,
                          track)

    # Making eigenvectors "exactly" othonormalized by final "exact" RR
    blockVectorAX = track("blockVectorAX", A(blockVectorX))
    if blockVectorAX.shape != blockVectorX.shape:
        raise ValueError(
            f"The shape {blockVectorX.shape} "
            f"of the postprocessing iterate not preserved\n"
            f"and changed to {blockVectorAX.shape} "
            f"after multiplying by the primary matrix.\n"
        )
    gramXAX = track("gramXAX", np.dot(blockVectorX.T.conj(), blockVectorAX))

    blockVectorBX = blockVectorX
    if B is not None:
        blockVectorBX = track("blockVectorBX", B(blockVectorX))
        if blockVectorBX.shape != blockVectorX.shape:
            raise ValueError(
                f"The shape {blockVectorX.shape} "
                f"of the postprocessing iterate not preserved\n"
                f"and changed to {blockVectorBX.shape} "
                f"after multiplying by the secondary matrix.\n"
            )

    gramXBX = track("gramXBX", np.dot(blockVectorX.T.conj(), blockVectorBX))
    _handle_gramA_gramB_verbosity(gramXAX, gramXBX, verbosityLevel, track)
    gramXAX = track("gramXAX", (gramXAX + gramXAX.T.conj()) / 2)
    gramXBX = track("gramXBX", (gramXBX + gramXBX.T.conj()) / 2)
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
        track("eigBlockVector", eigBlockVector)
    except LinAlgError as e:
        raise ValueError("eigh has failed in lobpcg postprocessing") from e

    ii = _get_indx(_lambda, sizeX, largest)
    _lambda = _lambda[ii]
    eigBlockVector = track("eigBlockVector", np.asarray(eigBlockVector[:, ii]))

    blockVectorX = track("blockVectorX", np.dot(blockVectorX, eigBlockVector))
    blockVectorAX = track("blockVectorAX", np.dot(blockVectorAX, eigBlockVector))

    if B is not None:
        blockVectorBX = track("blockVectorBX",
                              np.dot(blockVectorBX, eigBlockVector))
        aux = track("aux", blockVectorBX * _lambda[np.newaxis, :])
    else:
        aux = track("aux", blockVectorX * _lambda[np.newaxis, :])

    blockVectorR = track("blockVectorR", blockVectorAX - aux)
    if blockVectorY is not None:
        _applyConstraints(blockVectorR, gramYBY, blockVectorY, blockVectorBY,
                          track)

    aux = np.sum(blockVectorR.conj() * blockVectorR, 0)
    residualNorms = np.sqrt(np.abs(aux))
    # Only blockVectorX is returned, gh-27362.
    blockVectorR = blockVectorAX = blockVectorBX = None
    gramXAX = gramXBX = eigBlockVector = None
    gramYBY = blockVectorBY = None
    if monitor is not None:
        monitor.close()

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

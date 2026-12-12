# Copyright (c) 2017, The Chancellor, Masters and Scholars of the University
# of Oxford, and the Chebfun Developers. All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#     * Redistributions of source code must retain the above copyright
#       notice, this list of conditions and the following disclaimer.
#     * Redistributions in binary form must reproduce the above copyright
#       notice, this list of conditions and the following disclaimer in the
#       documentation and/or other materials provided with the distribution.
#     * Neither the name of the University of Oxford nor the names of its
#       contributors may be used to endorse or promote products derived from
#       this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
# ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
# WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
# ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
# (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
# LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
# ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
# (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
# SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

import warnings
import operator
from types import GenericAlias
import math

import numpy as np
import scipy
from scipy._lib._array_api import (array_namespace, xp_ravel, is_numpy, xp_capabilities,
                                   xp_promote, xp_result_device)
import scipy._external.array_api_extra as xpx


__all__ = ["AAA", "FloaterHormannInterpolator"]


class _BarycentricRational:
    """Base class for barycentric representation of a rational function."""

    # generic type compatibility with scipy-stubs
    __class_getitem__: classmethod = classmethod(GenericAlias)

    def __init__(self, x, y, axis=0, **kwargs):
        xp = array_namespace(x, y)
        self._xp = xp
        self._axis = axis
        self._device = xp_result_device(x, y)

        # input validation
        z = xp.asarray(x)
        f = xp.asarray(y)

        self._input_validation(z, f, **kwargs)

        f = xp.moveaxis(f, self._axis, 0)

        # Remove infinite or NaN function values and repeated entries
        to_keep = xp.all(xp.reshape(xp.isfinite(f), (f.shape[0], -1)), axis=-1)
        f = xp.take(f, xp.nonzero(to_keep)[0], axis=0)
        z = z[to_keep]
        z, uni, _, _ = xp.unique_all(z)
        f = xp.take(f, uni, axis=0)

        self._shape = f.shape[1:]
        self._support_points, self._support_values, self.weights = (
            self._compute_weights(z, f, **kwargs)
        )

        # only compute once
        self._poles = None
        self._residues = None
        self._roots = None

    def _input_validation(self, x, y, **kwargs):
        xp = self._xp
        if x.ndim != 1:
            raise ValueError("`x` must be 1-D.")

        if not y.ndim >= 1:
            raise ValueError("`y` must be at least 1-D.")

        if x.shape[0] != y.shape[self._axis]:
            msg = f"`x` be of size {y.shape[self._axis]} but got size {x.shape[0]}."
            raise ValueError(msg)

        if not xp.all(xp.isfinite(x)):
            raise ValueError("`x` must be finite.")

    def _compute_weights(self, z, f, **kwargs):
        raise NotImplementedError

    def __call__(self, z):
        """Evaluate the rational approximation at given values.

        Parameters
        ----------
        z : array_like
            Input values.
        """
        xp = self._xp
        # evaluate rational function in barycentric form.
        z = xp_promote(z, force_floating=True, xp=xp)
        zv = xp_ravel(z, xp=xp)

        support_values = xp.reshape(self._support_values,
                                    (self._support_values.shape[0], -1))
        weights = self.weights[..., xp.newaxis]

        # Cauchy matrix
        # Ignore errors due to inf/inf at support points, these will be fixed later
        with np.errstate(invalid="ignore", divide="ignore"):
            CC = 1 / (zv[:, None] - self._support_points[None, :])
            # Vector of values
            # NOTE: optimized matrix multiplications are avoided here
            # to prevent the platform-specific deviations noted in
            # gh-23707
            if is_numpy(xp):
                num = np.einsum('ik,kj->ij', CC, weights * support_values)
                denom = np.einsum('ik,kj->ij', CC, weights)
            else:
                num = CC @ (weights * support_values)
                denom = CC @ weights
            r = num / denom

        # Deal with input inf: `r(inf) = lim r(z) = sum(w*f) / sum(w)`
        inf = xp.isinf(zv)
        if xp.any(inf):
            r = xpx.at(r)[inf].set(xp.sum(weights * support_values) / xp.sum(weights))

        # Deal with NaN
        ii = xp.nonzero(xp.isnan(r))[0]
        for jj in ii:
            jj = int(jj)
            if xp.isnan(zv[jj]) or not xp.any(zv[jj] == self._support_points):
                # r(NaN) = NaN is fine.
                # The second case may happen if `r(zv[ii]) = 0/0` at some point.
                pass
            else:
                # Clean up values `NaN = inf/inf` at support points.
                # Find the corresponding node and set entry to correct value:
                values = support_values[zv[jj] == self._support_points]
                r = xpx.at(r)[jj, :].set(xp.squeeze(values, axis=0))

        res = xp.reshape(r, z.shape + self._shape)
        return xp.moveaxis(res, 0, self._axis) if z.ndim > 0 else res

    def __getstate__(self):
        state = self.__dict__.copy()
        del state["_xp"]
        del state["_device"]
        default_state = object.__getstate__(self)
        return (state, default_state[1]) if isinstance(default_state, tuple) else state

    def __setstate__(self, state):
        state, slots = state if isinstance(state, tuple) else (state, None)
        self.__dict__.update(state)
        self._xp = array_namespace(self._support_points, self._support_values,
                                   self.weights)
        self._device = xp_result_device(self._support_points)
        # AAA originally interpolated along the first axis.
        self.__dict__.setdefault("_axis", 0)
        for name, value in (slots or {}).items():
            setattr(self, name, value)

    def poles(self):
        """Compute the poles of the rational approximation.

        Returns
        -------
        poles : array
            Poles of the approximation, repeated according to their multiplicity
            but not in any specific order.
        """
        if self._poles is None:
            xp = self._xp
            device = self._device
            # Compute poles via generalized eigenvalue problem
            m = self.weights.shape[0]
            B = xp.eye(m + 1, dtype=self.weights.dtype, device=device)
            B = xpx.at(B)[0, 0].set(0)

            E = xp.zeros_like(B, dtype=xp.result_type(self.weights.dtype,
                                                      self._support_points.dtype))
            E = xpx.at(E)[0, 1:].set(self.weights)
            E = xpx.at(E)[1:, 0].set(1)
            E = xpx.at(E)[1:, 1:].set(xpx.create_diagonal(self._support_points, xp=xp))

            pol = scipy.linalg.eigvals(E, B)
            self._poles = pol[xp.isfinite(pol)]
        return self._poles

    def residues(self):
        """Compute the residues of the poles of the approximation.

        Returns
        -------
        residues : array
            Residues associated with the `poles` of the approximation
        """
        if self._support_values.ndim > 1:
            raise NotImplementedError("Residues not implemented for multi-dimensional"
                                      " data.")
        if self._residues is None:
            poles = self.poles()
            # Compute residues via formula for res of quotient of analytic functions
            with np.errstate(divide="ignore", invalid="ignore"):
                reciprocal = 1 / (poles[:, None] - self._support_points[None, :])
                weighted_values = self._support_values * self.weights
                N = reciprocal @ weighted_values
                Ddiff = -(reciprocal**2) @ self.weights
                self._residues = N / Ddiff
        return self._residues

    def roots(self):
        """Compute the roots of the rational approximation.

        Returns
        -------
        zeros : array
            Zeros of the approximation, repeated according to their multiplicity
            but not in any specific order.
        """
        if self._support_values.ndim > 1:
            raise NotImplementedError("Roots not implemented for multi-dimensional"
                                      " data.")
        if self._roots is None:
            # Compute zeros via generalized eigenvalue problem
            xp = self._xp
            device = self._device
            m = self.weights.shape[0]
            B = xp.eye(m + 1, dtype=self.weights.dtype, device=device)
            B = xpx.at(B)[0, 0].set(0)
            E = xp.zeros_like(B, dtype=xp.result_type(self.weights.dtype,
                                                      self._support_values.dtype,
                                                      self._support_points.dtype))
            E = xpx.at(E)[0, 1:].set(self.weights * self._support_values)
            E = xpx.at(E)[1:, 0].set(1)
            E = xpx.at(E)[1:, 1:].set(xpx.create_diagonal(self._support_points, xp=xp))

            zer = scipy.linalg.eigvals(E, B)
            self._roots = zer[xp.isfinite(zer)]
        return self._roots

sandwich_skips = dict(cpu_only=True, jax_jit=False, allow_dask_compute=True)
method_capabilities = {"poles" : sandwich_skips, "roots" : sandwich_skips,
                       "residues" : sandwich_skips}

@xp_capabilities(
    **sandwich_skips, method_capabilities=method_capabilities,
    skip_backends=[("dask.array", "depioritised"),
                   ("torch", "https://github.com/pytorch/pytorch/issues/36748"),
                   ("jax.numpy", "tests timeout, needs investigation")],
)
class AAA(_BarycentricRational):
    r"""
    AAA real or complex rational approximation.

    As described in [1]_, the AAA algorithm is a greedy algorithm for approximation by
    rational functions on a real or complex set of points. The rational approximation is
    represented in a barycentric form from which the roots (zeros), poles, and residues
    can be computed.

    Parameters
    ----------
    x : 1D array_like, shape (n,)
        1-D array containing values of the independent variable. Values may be real or
        complex but must be finite.
    y : 1D array_like, shape (n,)
        Function values ``f(x)``. Infinite and NaN values of `values` and
        corresponding values of `points` will be discarded.
    rtol : float, optional
        Relative tolerance, defaults to ``eps**0.75``. If a small subset of the entries
        in `values` are much larger than the rest the default tolerance may be too
        loose. If the tolerance is too tight then the approximation may contain
        Froissart doublets or the algorithm may fail to converge entirely.
    max_terms : int, optional
        Maximum number of terms in the barycentric representation, defaults to ``100``.
        Must be greater than or equal to one.
    clean_up : bool, optional
        Automatic removal of Froissart doublets, defaults to ``True``. See notes for
        more details.
    clean_up_tol : float, optional
        Poles with residues less than this number times the geometric mean
        of `values` times the minimum distance to `points` are deemed spurious by the
        cleanup procedure, defaults to 1e-13. See notes for more details.
    return_best : bool, optional
        If True, use the iteration with the smallest maximum error on the input
        points, before any cleanup. Only differs from the final iteration when
        `max_terms` is reached before the desired tolerance is achieved.
        If False (default), use the final iteration.

    Attributes
    ----------
    support_points : array
        Support points of the approximation. These are a subset of the provided `x` at
        which the approximation strictly interpolates `y`.
        See notes for more details.
    support_values : array
        Value of the approximation at the `support_points`.
    weights : array
        Weights of the barycentric approximation.
    errors : array
        Error :math:`|f(z) - r(z)|_\infty` over `points` in the successive iterations
        of AAA, including iterations after the one selected by `return_best`.

    Warns
    -----
    RuntimeWarning
        If `rtol` is not achieved in `max_terms` iterations.

    See Also
    --------
    FloaterHormannInterpolator : Floater-Hormann barycentric rational interpolation.
    pade : Padé approximation.

    Notes
    -----
    At iteration :math:`m` (at which point there are :math:`m` terms in the both the
    numerator and denominator of the approximation), the
    rational approximation in the AAA algorithm takes the barycentric form

    .. math::

        r(z) = n(z)/d(z) =
        \frac{\sum_{j=1}^m\ w_j f_j / (z - z_j)}{\sum_{j=1}^m w_j / (z - z_j)},

    where :math:`z_1,\dots,z_m` are real or complex support points selected from
    `x`, :math:`f_1,\dots,f_m` are the corresponding real or complex data values
    from `y`, and :math:`w_1,\dots,w_m` are real or complex weights.

    Each iteration of the algorithm has two parts: the greedy selection the next support
    point and the computation of the weights. The first part of each iteration is to
    select the next support point to be added :math:`z_{m+1}` from the remaining
    unselected `x`, such that the nonlinear residual
    :math:`|f(z_{m+1}) - n(z_{m+1})/d(z_{m+1})|` is maximised. The algorithm terminates
    when this maximum is less than ``rtol * np.linalg.norm(f, ord=np.inf)``. This means
    the interpolation property is only satisfied up to a tolerance, except at the
    support points where approximation exactly interpolates the supplied data.

    In the second part of each iteration, the weights :math:`w_j` are selected to solve
    the least-squares problem

    .. math::

        \text{minimise}_{w_j}|fd - n| \quad \text{subject to} \quad
        \sum_{j=1}^{m+1} w_j = 1,

    over the unselected elements of `x`.

    One of the challenges with working with rational approximations is the presence of
    Froissart doublets, which are either poles with vanishingly small residues or
    pole-zero pairs that are close enough together to nearly cancel, see [2]_. The
    greedy nature of the AAA algorithm means Froissart doublets are rare. However, if
    `rtol` is set too tight then the approximation will stagnate and many Froissart
    doublets will appear. Froissart doublets can usually be removed by removing support
    points and then resolving the least squares problem. The support point :math:`z_j`,
    which is the closest support point to the pole :math:`a` with residue
    :math:`\alpha`, is removed if the following is satisfied

    .. math::

        |\alpha| / |z_j - a| < \verb|clean_up_tol| \cdot \tilde{f},

    where :math:`\tilde{f}` is the geometric mean of `support_values`.


    References
    ----------
    .. [1] Y. Nakatsukasa, O. Sete, and L. N. Trefethen, "The AAA algorithm for
            rational approximation", SIAM J. Sci. Comp. 40 (2018), A1494-A1522.
            :doi:`10.1137/16M1106122`
    .. [2] J. Gilewicz and M. Pindor, Pade approximants and noise: rational functions,
           J. Comp. Appl. Math. 105 (1999), pp. 285-297.
           :doi:`10.1016/S0377-0427(02)00674-X`

    Examples
    --------

    Here we reproduce a number of the numerical examples from [1]_ as a demonstration
    of the functionality offered by this method.

    >>> import numpy as np
    >>> import matplotlib.pyplot as plt
    >>> from scipy.interpolate import AAA
    >>> import warnings

    For the first example we approximate the gamma function on ``[-3.5, 4.5]`` by
    extrapolating from 100 samples in ``[-1.5, 1.5]``.

    >>> from scipy.special import gamma
    >>> sample_points = np.linspace(-1.5, 1.5, num=100)
    >>> r = AAA(sample_points, gamma(sample_points))
    >>> z = np.linspace(-3.5, 4.5, num=1000)
    >>> fig, ax = plt.subplots()
    >>> ax.plot(z, gamma(z), label="Gamma")
    >>> ax.plot(sample_points, gamma(sample_points), label="Sample points")
    >>> ax.plot(z, r(z).real, '--', label="AAA approximation")
    >>> ax.set(xlabel="z", ylabel="r(z)", ylim=[-8, 8], xlim=[-3.5, 4.5])
    >>> ax.legend()
    >>> plt.show()

    We can also view the poles of the rational approximation and their residues:

    >>> order = np.argsort(r.poles())
    >>> r.poles()[order]
    array([-3.81591039e+00+0.j        , -3.00269049e+00+0.j        ,
           -1.99999988e+00+0.j        , -1.00000000e+00+0.j        ,
            5.85842812e-17+0.j        ,  4.77485458e+00-3.06919376j,
            4.77485458e+00+3.06919376j,  5.29095868e+00-0.97373072j,
            5.29095868e+00+0.97373072j])
    >>> r.residues()[order]
    array([ 0.03658074 +0.j        , -0.16915426 -0.j        ,
            0.49999915 +0.j        , -1.         +0.j        ,
            1.         +0.j        , -0.81132013 -2.30193429j,
           -0.81132013 +2.30193429j,  0.87326839+10.70148546j,
            0.87326839-10.70148546j])

    For the second example, we call `AAA` with a spiral of 1000 points that wind 7.5
    times around the origin in the complex plane.

    >>> z = np.exp(np.linspace(-0.5, 0.5 + 15j*np.pi, 1000))
    >>> r = AAA(z, np.tan(np.pi*z/2), rtol=1e-13)

    We see that AAA takes 12 steps to converge with the following errors:

    >>> r.errors.size
    12
    >>> r.errors
    array([2.49261500e+01, 4.28045609e+01, 1.71346935e+01, 8.65055336e-02,
           1.27106444e-02, 9.90889874e-04, 5.86910543e-05, 1.28735561e-06,
           3.57007424e-08, 6.37007837e-10, 1.67103357e-11, 1.17112299e-13])

    We can also plot the computed poles:

    >>> fig, ax = plt.subplots()
    >>> ax.plot(z.real, z.imag, '.', markersize=2, label="Sample points")
    >>> ax.plot(r.poles().real, r.poles().imag, '.', markersize=5,
    ...         label="Computed poles")
    >>> ax.set(xlim=[-3.5, 3.5], ylim=[-3.5, 3.5], aspect="equal")
    >>> ax.legend()
    >>> plt.show()

    We now demonstrate the removal of Froissart doublets using the `clean_up` method
    using an example from [1]_. Here we approximate the function
    :math:`f(z)=\log(2 + z^4)/(1 + 16z^4)` by sampling it at 1000 roots of unity. The
    algorithm is run with ``rtol=0`` and ``clean_up=False`` to deliberately cause
    Froissart doublets to appear.

    >>> z = np.exp(1j*2*np.pi*np.linspace(0,1, num=1000))
    >>> def f(z):
    ...     return np.log(2 + z**4)/(1 - 16*z**4)
    >>> with warnings.catch_warnings():  # filter convergence warning due to rtol=0
    ...     warnings.simplefilter('ignore', RuntimeWarning)
    ...     r = AAA(z, f(z), rtol=0, max_terms=50, clean_up=False)
    >>> mask = np.abs(r.residues()) < 1e-13
    >>> fig, axs = plt.subplots(ncols=2)
    >>> axs[0].plot(r.poles().real[~mask], r.poles().imag[~mask], '.')
    >>> axs[0].plot(r.poles().real[mask], r.poles().imag[mask], 'r.')

    Now we call the `clean_up` method to remove Froissart doublets.

    >>> with warnings.catch_warnings():
    ...     warnings.simplefilter('ignore', RuntimeWarning)
    ...     r.clean_up()
    4  # may vary
    >>> mask = np.abs(r.residues()) < 1e-13
    >>> axs[1].plot(r.poles().real[~mask], r.poles().imag[~mask], '.')
    >>> axs[1].plot(r.poles().real[mask], r.poles().imag[mask], 'r.')
    >>> plt.show()

    The left image shows the poles prior of the approximation ``clean_up=False`` with
    poles with residue less than ``10^-13`` in absolute value shown in red. The right
    image then shows the poles after the `clean_up` method has been called.
    """
    def __init__(self, x, y, *, rtol=None, max_terms=100, clean_up=True,
                 clean_up_tol=1e-13, return_best=False):
        super().__init__(x, y, rtol=rtol, max_terms=max_terms, return_best=return_best)

        if clean_up:
            self.clean_up(clean_up_tol)

    # pyrefly:ignore[bad-override]
    def _input_validation(self, x, y, rtol=None, max_terms=100, clean_up=True,
                          clean_up_tol=1e-13, return_best=False):
        max_terms = operator.index(max_terms)
        if max_terms < 1:
            raise ValueError("`max_terms` must be an integer value greater than or "
                             "equal to one.")

        if y.ndim != 1:
            raise ValueError("`y` must be 1-D.")

        super()._input_validation(x, y)

    @property
    def support_points(self):
        return self._support_points

    @property
    def support_values(self):
        return self._support_values

    # pyrefly:ignore[bad-override]
    def _compute_weights(self, z, f, rtol, max_terms, return_best):
        # Initialization for AAA iteration
        xp = self._xp
        device = self._device
        M = z.shape[0]
        mask = xp.ones(M, dtype=xp.bool, device=device)
        z, f = xp_promote(z, f, force_floating=True, xp=xp)
        dtype = z.dtype
        rtol = xp.finfo(dtype).eps**0.75 if rtol is None else rtol
        atol = rtol * xp.linalg.vector_norm(f, ord=xp.inf)
        zj = xp.empty(max_terms, dtype=dtype, device=device)
        fj = xp.empty(max_terms, dtype=dtype, device=device)
        best_error = xp.inf
        best_wj = None
        # Cauchy matrix
        C = xp.empty((M, max_terms), dtype=dtype, device=device)
        # Loewner matrix
        A = xp.empty((M, max_terms), dtype=dtype, device=device)
        errors = xp.empty(max_terms, dtype=xp.real(A).dtype, device=device)
        R = xp.repeat(xp.mean(f), M)
        ill_conditioned = False
        ill_conditioned_tol = 1/(3*xp.finfo(dtype).eps)

        # AAA iteration
        for m in range(max_terms):
            # Introduce next support point
            # Select next support point
            jj = xp.argmax(xp.abs(f[mask] - R[mask]))
            idx = int(xp.nonzero(mask)[0][jj])
            # Update support points
            zj = xpx.at(zj)[m].set(z[idx])
            # Update data values
            fj = xpx.at(fj)[m].set(f[idx])
            # Next column of Cauchy matrix
            # Ignore errors as we manually interpolate at support points
            with np.errstate(divide="ignore", invalid="ignore"):
                C = xpx.at(C)[:, m].set(1 / (z - z[idx]))
            # Update mask
            mask = xpx.at(mask)[idx].set(False)
            # Update Loewner matrix
            # Ignore errors as inf values will be masked out in SVD call
            with np.errstate(invalid="ignore"):
                A = xpx.at(A)[:, m].set((f - f[idx]) * C[:, m])

            # Compute weights
            rows = xp.count_nonzero(mask)
            A_m = A[:, : m + 1][mask]
            if rows >= m + 1:
                # The usual tall-skinny case
                if not ill_conditioned:
                    _, s, V = scipy.linalg.svd(
                        A_m, full_matrices=False, check_finite=False,
                    )
                    with np.errstate(invalid="ignore", divide="ignore"):
                        if s[0]/s[-1] > ill_conditioned_tol:
                            ill_conditioned = True
                if ill_conditioned:
                    col_norm = xp.linalg.vector_norm(A_m, axis=0)
                    col_norm = xp.where(col_norm == 0, xp.ones_like(col_norm), col_norm)
                    _, s, V = scipy.linalg.svd(
                        A_m/col_norm, full_matrices=False,
                        check_finite=False,
                    )
                # Treat case of multiple min singular values
                mm = s == xp.min(s)
                mm_count = xp.astype(xp.count_nonzero(mm), dtype)
                # Aim for non-sparse weight vector
                wj = xp.sum(xp.conj(V[mm]), axis=0) / xp.sqrt(mm_count)
                if ill_conditioned:
                    wj /= col_norm
            else:
                # Fewer rows than columns
                V = scipy.linalg.null_space(A_m, check_finite=False)
                nm = V.shape[-1]
                # Aim for non-sparse wt vector
                wj = xp.sum(V, axis=-1) / math.sqrt(nm)

            # Compute rational approximant
            # Omit columns with `wj == 0`
            i0 = wj != 0
            C_m = xp.take(C[:, : m + 1], xp.nonzero(i0)[0], axis=1)
            # Ignore errors as we manually interpolate at support points
            with np.errstate(invalid="ignore"):
                # Numerator
                N = C_m @ (wj[i0] * fj[: m + 1][i0])
                # Denominator
                D = C_m @ wj[i0]
            # Interpolate at support points with `wj !=0`
            D_inf = ~xp.isfinite(D)
            D = xp.where(D_inf, xp.ones_like(D), D)
            N = xp.where(D_inf, f, N)
            R = N / D

            # Check if converged
            max_error = xp.linalg.vector_norm(f - R, ord=xp.inf)
            errors = xpx.at(errors)[m].set(max_error)
            if return_best and max_error < best_error:
                best_error = max_error
                best_wj = wj

            if max_error <= atol:
                break

        if m == max_terms - 1:
            warnings.warn(f"AAA failed to converge within {max_terms} iterations.",
                          RuntimeWarning, stacklevel=2)

        if best_wj is not None:
            wj = best_wj
        zj = zj[: wj.shape[0]]
        fj = fj[: wj.shape[0]]

        # Remove support points with zero weight
        i_non_zero = wj != 0
        self.errors = errors[: m + 1]
        self._points = z
        self._values = f
        return zj[i_non_zero], fj[i_non_zero], wj[i_non_zero]

    def clean_up(self, cleanup_tol=1e-13):
        """Automatic removal of Froissart doublets.

        Parameters
        ----------
        cleanup_tol : float, optional
            Poles with residues less than this number times the geometric mean
            of `values` times the minimum distance to `points` are deemed spurious by
            the cleanup procedure, defaults to 1e-13.

        Returns
        -------
        int
            Number of Froissart doublets detected
        """
        xp = self._xp
        poles = self.poles()
        # Find negligible residues
        geom_mean_abs_f = scipy.stats.gmean(xp.abs(self._values))
        distances = xp.min(xp.abs(poles[:, None] - self._points[None, :]), axis=1)

        with np.errstate(divide="ignore", invalid="ignore"):
            spurious = (xp.abs(self.residues()) / distances <
                        cleanup_tol * geom_mean_abs_f)

        ni = int(xp.count_nonzero(spurious))
        if ni == 0:
            return ni

        warnings.warn(f"{ni} Froissart doublets detected.", RuntimeWarning,
                        stacklevel=2)

        # For each spurious pole find and remove closest support point
        closest_spt_point = xp.argmin(
            xp.abs(self._support_points[:, None] - poles[spurious][None, :]), axis=0
        )
        indices = xp.arange(self._support_points.shape[0],
                            dtype=closest_spt_point.dtype, device=self._device)
        keep = xp.all(indices[:, None] != closest_spt_point[None, :], axis=1)
        self._support_points = self._support_points[keep]
        self._support_values = self._support_values[keep]

        # Remove support points z from sample set
        mask = xp.all(self._points[:, None] != self._support_points[None, :], axis=1)
        f = self._values[mask]
        z = self._points[mask]

        # recompute weights, we resolve the least squares problem for the remaining
        # support points

        m = self._support_points.shape[0]

        # Cauchy matrix
        C = 1 / (z[:, None] - self._support_points[None, :])
        # Loewner matrix
        A = f[:, None] * C - C * self._support_values

        # Solve least-squares problem to obtain weights
        _, _, V = scipy.linalg.svd(A, check_finite=False)
        self.weights = xp.conj(V[m - 1, :])

        # reset roots, poles, residues as cached values will be wrong with new weights
        self._poles = None
        self._residues = None
        self._roots = None

        return ni


@xp_capabilities(
    skip_backends=[("dask.array", "depioritised"),
                   ("torch", "https://github.com/pytorch/pytorch/issues/36748")],
    method_capabilities=method_capabilities,
    jax_jit=False
)
class FloaterHormannInterpolator(_BarycentricRational):
    r"""Floater-Hormann barycentric rational interpolator (C∞ smooth on real axis).

    As described in [1]_, the method of Floater and Hormann computes weights for a
    barycentric rational interpolant with no poles on the real axis.

    Parameters
    ----------
    points : 1D array_like, shape (n,)
        1-D array containing values of the independent variable. Values may be real or
        complex but must be finite.
    values : array_like, shape (n, ...)
        Array containing values of the dependent variable. Infinite and NaN values
        of `y` and corresponding values of `x` will be discarded.
    d : int, default: 3
        Integer satisfying ``0 <= d < n``. Floater-Hormann interpolation blends
        ``n - d`` polynomials of degree `d` together; for ``d = n - 1``, this is
        equivalent to polynomial interpolation.
    axis : int, default: 0
        Axis of `y` corresponding to `x`.

    Attributes
    ----------
    weights : array
        Weights of the barycentric approximation.

    See Also
    --------
    AAA : Barycentric rational approximation of real and complex functions.
    pade : Padé approximation.

    Notes
    -----
    The Floater-Hormann interpolant is a rational function that interpolates the data
    with approximation order :math:`O(h^{d+1})`. The rational function blends ``n - d``
    polynomials of degree `d` together to produce a rational interpolant that contains
    no poles on the real axis, unlike `AAA`. The interpolant is given
    by

    .. math::

        r(x) = \frac{\sum_{i=0}^{n-d} \lambda_i(x) p_i(x)}
        {\sum_{i=0}^{n-d} \lambda_i(x)},

    where :math:`p_i(x)` is an interpolating polynomial of at most degree `d` through
    the points :math:`(x_i,y_i),\dots,(x_{i+d},y_{i+d})`, and :math:`\lambda_i(z)` are
    blending functions defined by

    .. math::

        \lambda_i(x) = \frac{(-1)^i}{(x - x_i)\cdots(x - x_{i+d})}.

    When ``d = n - 1`` this reduces to polynomial interpolation.

    Due to its stability, the following barycentric representation of the above equation
    is used for computation

    .. math::

        r(z) = \frac{\sum_{k=1}^m\ w_k f_k / (x - x_k)}{\sum_{k=1}^m w_k / (x - x_k)},

    where the weights :math:`w_j` are computed as

    .. math::

        w_k &= (-1)^{k - d} \sum_{i \in J_k} \prod_{j = i, j \neq k}^{i + d}
        1/|x_k - x_j|, \\
        J_k &= \{ i \in I: k - d \leq i \leq k\},\\
        I &= \{0, 1, \dots, n - d\}.

    References
    ----------
    .. [1] M.S. Floater and K. Hormann, "Barycentric rational interpolation with no
           poles and high rates of approximation", Numer. Math. 107, 315 (2007).
           :doi:`10.1007/s00211-007-0093-y`

    Examples
    --------

    Here we compare the method against polynomial interpolation for an example where
    the polynomial interpolation fails due to Runge's phenomenon.

    >>> import numpy as np
    >>> from scipy.interpolate import (FloaterHormannInterpolator,
    ...                                BarycentricInterpolator)
    >>> def f(x):
    ...     return 1/(1 + x**2)
    >>> x = np.linspace(-5, 5, num=15)
    >>> r = FloaterHormannInterpolator(x, f(x))
    >>> rng = np.random.default_rng()
    >>> p = BarycentricInterpolator(x, f(x), rng=rng)
    >>> xx = np.linspace(-5, 5, num=1000)
    >>> import matplotlib.pyplot as plt
    >>> fig, ax = plt.subplots()
    >>> ax.plot(xx, f(xx), label="f(x)")
    >>> ax.plot(xx, r(xx), "--", label="Floater-Hormann")
    >>> ax.plot(xx, p(xx), "--", label="Polynomial")
    >>> ax.legend()
    >>> plt.show()
    """
    def __init__(self, points, values, *, d=3, axis=0):
        super().__init__(points, values, d=d, axis=axis)

    # pyrefly:ignore[bad-override]
    def _input_validation(self, x, y, d):
        d = operator.index(d)
        if not (0 <= d < x.shape[0]):
            raise ValueError("`d` must satisfy 0 <= d < n")

        super()._input_validation(x, y)

    # pyrefly:ignore[bad-override]
    def _compute_weights(self, z, f, d):
        xp = self._xp
        z, f = xp_promote(z, f, force_floating=True, xp=xp)
        # Floater and Hormann 2007 Eqn. (18) 3 equations later
        w = xp.zeros_like(z)
        n = w.size
        for k in range(n):
            for i in range(max(k-d, 0), min(k+1, n-d)):
                diff = z[k] - z[i : i + d + 1]
                diff = xpx.at(diff)[k - i].set(1.0)
                w = xpx.at(w)[k].add(1/xp.prod(xp.abs(diff)))
        k = xp.arange(n, device=self._device)
        sign = 1 - 2 * ((k - d) % 2)
        w *= xp.astype(sign, w.dtype)

        return z, f, w

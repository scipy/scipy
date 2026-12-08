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

import numpy as np
import scipy
from scipy._lib._array_api import (array_namespace, xp_ravel, is_numpy, xp_capabilities,
                                   xp_device, xp_promote)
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

        support_values = self._support_values.reshape(
            (self._support_values.shape[0], -1)
        )
        weights = self.weights[..., np.newaxis]
        m = self._support_points.size
        if self.weights.size == 2*m:
            denominator_weights = self.weights[m:, np.newaxis]
        elif self.weights.size == m:
            denominator_weights = self.weights[..., np.newaxis]
        else:
            raise ValueError(
                'weight vector must have length=length(support_points), or '
                '2*length(support_points)'
            )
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
                support_mask = zv[jj] == self._support_points
                if self.weights.size == 2*m:
                    # Free weights: handle numerator and denominator separately
                    num_w = weights[:m].ravel()
                    den_w = weights[m:].ravel()
                    r[jj] = (
                        support_values[support_mask] * num_w[support_mask]
                        / den_w[support_mask]
                    ).squeeze()
                else:
                    # Shared weights
                    r[jj] = support_values[support_mask].squeeze()
                values = support_values[zv[jj] == self._support_points]
                r = xpx.at(r)[jj, :].set(xp.squeeze(values, axis=0))

        res = xp.reshape(r, z.shape + self._shape)
        return xp.moveaxis(res, 0, self._axis) if z.ndim > 0 else res

    def __getstate__(self):
        state = self.__dict__.copy()
        state.pop("_xp")
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._xp = array_namespace(self._support_points, self._support_values,
                                   self.weights)

    def poles(self):
        """Compute the poles of the rational approximation.

        Returns
        -------
        poles : array
            Poles of the approximation, repeated according to their multiplicity
            but not in any specific order.
        """
        m = self._support_points.size
        if self.weights.size == 2*m:
            denominator_weights = self.weights[m:]
        elif self.weights.size == m:
            denominator_weights = self.weights
        else:
            raise ValueError(
                'weight vector must have length = length(support_points) or '
                '2*length(support_points)'
            )
        if self._poles is None:
            # Compute poles via generalized eigenvalue problem
            m = self.weights.size
            B = np.eye(m + 1, dtype=self.weights.dtype)
            B[0, 0] = 0

            E = np.zeros_like(B, dtype=np.result_type(denominator_weights,
                                                      self._support_points))
            E[0, 1:] = self.weights
            E[1:, 0] = 1
            np.fill_diagonal(E[1:, 1:], self._support_points)

            pol = scipy.linalg.eigvals(E, B)
            self._poles = pol[np.isfinite(pol)]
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
            # Compute residues via formula for res of quotient of analytic functions
            m = self._support_points.size
            if self.weights.size == 2*m:
                denominator_weights = self.weights[m:]
            elif self.weights.size == m:
                denominator_weights = self.weights
            else:
                raise ValueError(
                    'weight vector must have length=length(support_points) or '
                    '2*length(support_points)'
                )
            with np.errstate(divide="ignore", invalid="ignore"):
                N = (1/(np.subtract.outer(self.poles(), self._support_points))) @ (
                    self._support_values * self.weights[:m]
                )
                Ddiff = (
                    -((1/np.subtract.outer(self.poles(), self._support_points))**2)
                    @ denominator_weights
                )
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
            m = self._support_points.size
            B = np.eye(m + 1, dtype=self.weights.dtype)
            B[0, 0] = 0
            E = np.zeros_like(B, dtype=np.result_type(self.weights[:m],
                                                      self._support_values,
                                                      self._support_points))
            E[0, 1:] = self.weights[:m] * self._support_values
            E[1:, 0] = 1
            np.fill_diagonal(E[1:, 1:], self._support_points)

            zer = scipy.linalg.eigvals(E, B)
            self._roots = zer[np.isfinite(zer)]
        return self._roots


@xp_capabilities(np_only=True)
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
    lawson_iters : int, optional
        Number of Lawson iterations to perform after the initial AAA approximation,
        defaults to ``None`` (no Lawson optimization).
    lawson_damping : float, optional
        Damping factor for Lawson iterations, defaults to ``1.0``.
    sign_improvement : bool, optional
        Whether to apply sign improvement to the weights during Lawson
        optimization, defaults to ``False``.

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
        of AAA.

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
                 clean_up_tol=1e-13, lawson_iters=0, lawson_damping=1.0,
                 sign_improvement=False):
        super().__init__(x, y, rtol=rtol, max_terms=max_terms,
                         lawson_iters=lawson_iters, lawson_damping=lawson_damping,
                         sign_improvement=sign_improvement)

        if clean_up:
            self.clean_up(clean_up_tol)

        if lawson_iters > 0:
            self.lawson_optimization(
                lawson_iters=lawson_iters, lawson_damping=lawson_damping
            )

    # pyrefly:ignore[bad-override]
    def _input_validation(self, x, y, rtol=None, max_terms=100, clean_up=True,
                          clean_up_tol=1e-13, lawson_iters=0, lawson_damping=1.0,
                          sign_improvement=False):
        max_terms = operator.index(max_terms)
        if max_terms < 1:
            raise ValueError("`max_terms` must be an integer value greater than or "
                             "equal to one.")

        if y.ndim != 1:
            raise ValueError("`y` must be 1-D.")

        if sign_improvement not in (True, False):
            raise ValueError("`sign_improvement` must be a boolean value.")

        if not (isinstance(lawson_iters, (int, np.integer)) or np.isinf(lawson_iters)):
            raise ValueError("`lawson_iters` must be a non-negative integer or np.inf.")

        if np.isfinite(lawson_iters) and lawson_iters < 0:
            raise ValueError("`lawson_iters` must be a non-negative integer or np.inf.")

        if np.isinf(lawson_iters) and lawson_iters < 0:
            raise ValueError("`lawson_iters` must be a non-negative integer or np.inf.")

        if lawson_damping <= 0:
            raise ValueError("`lawson_damping` must be a positive number.")

        super()._input_validation(x, y)

    @property
    def support_points(self):
        return self._support_points

    @property
    def support_values(self):
        return self._support_values

    # pyrefly:ignore[bad-override]
    def _compute_weights(
        self, z, f, rtol, max_terms, lawson_iters, lawson_damping=1.0,
        sign_improvement=False
    ):
        # Initialization for AAA iteration
        M = np.size(z)
        mask = np.ones(M, dtype=np.bool_)
        dtype = np.result_type(z, f, 1.0)
        rtol = np.finfo(dtype).eps**0.75 if rtol is None else rtol
        atol = rtol * np.linalg.norm(f, ord=np.inf)
        zj = np.empty(max_terms, dtype=dtype)
        fj = np.empty(max_terms, dtype=dtype)
        # Cauchy matrix
        C = np.empty((M, max_terms), dtype=dtype)
        # Loewner matrix
        A = np.empty((M, max_terms), dtype=dtype)
        errors = np.empty(max_terms, dtype=A.real.dtype)
        R = np.repeat(np.mean(f), M)
        ill_conditioned = False
        ill_conditioned_tol = 1/(3*np.finfo(dtype).eps)

        # AAA iteration
        for m in range(max_terms):
            # Introduce next support point
            # Select next support point
            jj = np.argmax(np.abs(f[mask] - R[mask]))
            # Update support points
            zj[m] = z[mask][jj]
            # Update data values
            fj[m] = f[mask][jj]
            # Next column of Cauchy matrix
            # Ignore errors as we manually interpolate at support points
            with np.errstate(divide="ignore", invalid="ignore"):
                C[:, m] = 1 / (z - z[mask][jj])
            # Update mask
            mask[np.nonzero(mask)[0][jj]] = False
            # Update Loewner matrix
            # Ignore errors as inf values will be masked out in SVD call
            with np.errstate(invalid="ignore"):
                A[:, m] = (f - fj[m]) * C[:, m]

            # Compute weights
            rows = mask.sum()
            if rows >= m + 1:
                # The usual tall-skinny case
                if not ill_conditioned:
                    _, s, V = scipy.linalg.svd(
                        A[mask, : m + 1], full_matrices=False, check_finite=False,
                    )
                    with np.errstate(invalid="ignore", divide="ignore"):
                        if s[0]/s[-1] > ill_conditioned_tol:
                            ill_conditioned = True
                if ill_conditioned:
                    col_norm = np.linalg.norm(A[mask, : m + 1], axis=0)
                    col_norm[col_norm == 0] = 1
                    _, s, V = scipy.linalg.svd(
                        A[mask, : m + 1]/col_norm, full_matrices=False,
                        check_finite=False,
                    )
                # Treat case of multiple min singular values
                mm = s == np.min(s)
                # Aim for non-sparse weight vector
                wj = (V.conj()[mm, :].sum(axis=0) / np.sqrt(mm.sum())).astype(dtype)
                if ill_conditioned:
                    wj /= col_norm
            else:
                # Fewer rows than columns
                V = scipy.linalg.null_space(A[mask, : m + 1], check_finite=False)
                nm = V.shape[-1]
                # Aim for non-sparse wt vector
                wj = V.sum(axis=-1) / np.sqrt(nm)

            # Compute rational approximant
            # Omit columns with `wj == 0`
            i0 = wj != 0
            # Ignore errors as we manually interpolate at support points
            with np.errstate(invalid="ignore"):
                # Numerator
                N = C[:, : m + 1][:, i0] @ (wj[i0] * fj[: m + 1][i0])
                # Denominator
                D = C[:, : m + 1][:, i0] @ wj[i0]
            # Interpolate at support points with `wj !=0`
            D_inf = np.isinf(D) | np.isnan(D)
            D[D_inf] = 1
            N[D_inf] = f[D_inf]
            R = N / D

            # Check if converged
            max_error = np.linalg.norm(f - R, ord=np.inf)
            errors[m] = max_error
            if max_error <= atol:
                break

        if m == max_terms - 1:
            warnings.warn(f"AAA failed to converge within {max_terms} iterations.",
                          RuntimeWarning, stacklevel=2)

        # Trim off unused array allocation
        zj = zj[: m + 1]
        fj = fj[: m + 1]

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
        # Find negligible residues
        geom_mean_abs_f = scipy.stats.gmean(np.abs(self._values))

        Z_distances = np.min(
            np.abs(np.subtract.outer(self.poles(), self._points)), axis=1
        )

        with np.errstate(divide="ignore", invalid="ignore"):
            ii = np.nonzero(
                np.abs(self.residues()) / Z_distances < cleanup_tol * geom_mean_abs_f
            )

        ni = ii[0].size
        if ni == 0:
            return ni

        warnings.warn(f"{ni} Froissart doublets detected.", RuntimeWarning,
                        stacklevel=2)

        # For each spurious pole find and remove closest support point
        closest_spt_point = np.argmin(
            np.abs(np.subtract.outer(self._support_points, self.poles()[ii])), axis=0
        )
        self._support_points = np.delete(self._support_points, closest_spt_point)
        self._support_values = np.delete(self._support_values, closest_spt_point)

        # Remove support points z from sample set
        mask = np.logical_and.reduce(
            np.not_equal.outer(self._points, self._support_points), axis=1
        )
        f = self._values[mask]
        z = self._points[mask]

        # recompute weights, we resolve the least squares problem for the remaining
        # support points

        m = self._support_points.size

        # Cauchy matrix
        C = 1 / np.subtract.outer(z, self._support_points)
        # Loewner matrix
        A = f[:, np.newaxis] * C - C * self._support_values

        # Solve least-squares problem to obtain weights
        _, _, V = scipy.linalg.svd(A, check_finite=False)
        self.weights = np.conj(V[m - 1,:])

        # reset roots, poles, residues as cached values will be wrong with new weights
        self._poles = None
        self._residues = None
        self._roots = None

        return ni

    def lawson_optimization(
        self, lawson_iters, lawson_damping=1.0, sign_improvement=False
    ):
        """Lawson iterative weighted least squares optimization. Allows numerator and denominator
        weights of the barycentric interpolant to be different. Applies interative weighted least
        squares to find closer to mini-max approximation. 
        
        Parameters
        ----------
        lawson_iters : int
                Number of Lawson iterations to perform after the initial AAA approximation,
                defaults to ``None`` (no Lawson optimization).
        lawson_damping : float, optional
                Damping factor for Lawson iterations, defaults to ``1.0``.
        sign_improvement : bool, optional
                Whether to apply sign improvement to the weights during Lawson
                optimization, defaults to ``False``.
        
        Returns
        -------
            float
                Improvement in the error after Lawson Iterations
        """
        # Apply Lawson IRLS optimization iterations
        original_weights = self.weights.copy()
        m_opt = len(self.support_points)
        M = self._points.size

        # Construct the Lawson matrix A for all data points with 2*m columns
        A_lawson = np.zeros((M, 2*m_opt), dtype=self.support_points.dtype)
        support_row = np.full(M, -1, dtype=int)

        # Find which rows correspond to support points
        for j, point in enumerate(self.support_points):
            matches = np.flatnonzero(
                np.isclose(self._points, point, rtol=0, atol=1e-14)
            )
            support_row[matches] = j

        # Fill matrix for regular (non-support) points
        regular = support_row < 0
        C_lawson = 1.0 / (
            self._points[regular, np.newaxis]
            - self.support_points[np.newaxis, :]
        )
        A_lawson[regular, :m_opt] = -C_lawson * self.support_values[np.newaxis, :]
        A_lawson[regular, m_opt:] = self._values[regular, np.newaxis] * C_lawson

        # Fill matrix for support points
        for row in np.flatnonzero(~regular):
            j = support_row[row]
            A_lawson[row, j] = -self.support_values[j]
            A_lawson[row, m_opt+j] = self._values[row]

        # Lawson IRLS with damping
        row_weights = np.ones(M, dtype=self.support_points.dtype)

        # Compute initial error
        max_error = np.max(np.abs(self._values - self(self._points)))
        original_error = max_error
        best_error = max_error


        # Determine iteration limits based on lawson_iters
        # If lawson_iters is np.inf, use adaptive mode (Chebfun-style)
        # Otherwise, use fixed number of iterations
        is_adaptive = np.isinf(lawson_iters)
        max_iters = 1000 if is_adaptive else lawson_iters
        min_iters = 20 if is_adaptive else 1

        iteration = 0
        while iteration < max_iters:
            # Check stopping criteria for adaptive mode
            if is_adaptive and iteration >= min_iters:
                # Stop if error is not improving (< 0.1% relative improvement)
                if max_error / best_error >= 0.999:
                    break

            # SVD with weighted rows
            weighted_A = np.sqrt(row_weights)[:, np.newaxis] * A_lawson

            # Check for invalid values
            if not np.all(np.isfinite(weighted_A)):
                # If weighted matrix has issues, skip further iterations
                break

            try:
                _, s_values, Vh = scipy.linalg.svd(
                    weighted_A,
                    full_matrices=False,
                    check_finite=False
                )
            except ValueError:
                # SVD convergence issues, return best found so far
                break

            # Extract coefficients from right singular vector
            V = Vh.conj().T  # Convert from row-major to column vectors
            coefficients = V[:, -1]  # Rightmost singular vector

            # Apply sign improvement if requested and all singular values positive
            if sign_improvement and np.all(s_values > 0):
                # Weight by inverse square of singular values
                coefficients = V @ (1.0 / (s_values ** 2))
                coefficients = coefficients / np.linalg.norm(coefficients)


            self.weights = coefficients
            absolute_error = np.abs(self._values - self(self._points))
            max_error = np.max(absolute_error)

            # Track best solution
            if max_error < best_error:
                best_error = max_error
                best_coefficients = coefficients.copy()

            # Stop if error is zero
            if max_error == 0:
                break

            # Update row weights for next iteration
            relative_error = absolute_error / max_error
            row_weights *= (
                (1 - lawson_damping) + lawson_damping * relative_error
            )
            row_weights /= np.max(row_weights)

            iteration += 1

        if(best_error < original_error):
            #new weights change poles, residues, and zeros and they must be recomputed
            self.weights = best_coefficients
            self._poles=None
            self._residues=None
            self._zeros=None
            return original_error-best_error
        else:
            warnings.warn(
                "Lawson optimization did not improve the error from "
                f"{original_error}", RuntimeWarning, stacklevel=2
            )
            self.weights = original_weights
            return 0

        


@xp_capabilities(
    skip_backends=[("dask.array", "depioritised"),
                   ("torch", "https://github.com/pytorch/pytorch/issues/36748")],
    method_capabilities={"poles" : dict(np_only=True),
                         "roots" : dict(np_only=True),
                         "residues" : dict(np_only=True)},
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
    >>> p = BarycentricInterpolator(x, f(x))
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
        k = xp.arange(n, device=xp_device(z))
        sign = 1 - 2 * ((k - d) % 2)
        w *= xp.astype(sign, w.dtype)

        return z, f, w

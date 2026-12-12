import itertools
import functools
import operator
import numpy as np

from math import prod
from types import GenericAlias

from . import _dierckx
from ._polyint import _get_delegate_pickle_state, _set_delegate_pickle_state

import scipy.sparse.linalg as ssl
from scipy.sparse import csr_array, diags_array
from scipy._lib._array_api import (
    array_namespace, enter_numpy_sandwich_with_sequence_args, xp_capabilities,
    xp_result_device, tuple_aware_to_xp, is_numpy, scipy_namespace_for,
)

from ._bsplines import (
    _not_a_knot, make_interp_spline, make_lsq_spline, BSpline
)


__all__ = [
    "NdBSpline",
    "make_lsq_ndbspline",
]


def _get_dtype(dtype):
    """Return np.complex128 for complex dtypes, np.float64 otherwise."""
    if np.issubdtype(dtype, np.complexfloating):
        return np.complex128
    else:
        return np.float64


class _NdBSpline:
    """NumPy backend for NdBSpline."""

    # generic type compatibility with scipy-stubs
    __class_getitem__: classmethod = classmethod(GenericAlias)

    def __init__(self, t, c, k, *, extrapolate=None):
        self._k, self._indices_k1d, (self._t, self._len_t) = _preprocess_inputs(k, t)

        if extrapolate is None:
            extrapolate = True
        self.extrapolate = bool(extrapolate)

        self._c = np.asarray(c)

        ndim = self._t.shape[0]   # == len(self.t)
        if self._c.ndim < ndim:
            raise ValueError(f"Coefficients must be at least {ndim}-dimensional.")

        for d in range(ndim):
            td = self.t[d]
            kd = self.k[d]
            n = td.shape[0] - kd - 1

            if self._c.shape[d] != n:
                raise ValueError(f"Knots, coefficients and degree in dimension"
                                 f" {d} are inconsistent:"
                                 f" got {self._c.shape[d]} coefficients for"
                                 f" {len(td)} knots, need at least {n} for"
                                 f" k={k}.")

        dt = _get_dtype(self._c.dtype)
        self._c = np.ascontiguousarray(self._c, dtype=dt)

    @property
    def k(self):
        return tuple(self._k)

    @property
    def t(self):
        # repack the knots into a tuple
        return tuple(
            self._t[d, :self._len_t[d]] for d in range(self._t.shape[0])
        )

    @property
    def c(self):
        return self._c

    def __call__(self, xi, *, nu=None, extrapolate=None):
        ndim = self._t.shape[0]  # == len(self.t)

        if extrapolate is None:
            extrapolate = self.extrapolate
        extrapolate = bool(extrapolate)

        if nu is None:
            nu = np.zeros((ndim,), dtype=np.int64)
        else:
            nu = np.asarray(nu, dtype=np.int64)
            if nu.ndim != 1 or nu.shape[0] != ndim:
                raise ValueError(
                    f"invalid number of derivative orders {nu = } for "
                    f"ndim = {len(self.t)}.")
            if any(nu < 0):
                raise ValueError(f"derivatives must be non-negative, got {nu = }")

        # prepare xi : shape (..., m1, ..., md) -> (1, m1, ..., md)
        xi = np.asarray(xi, dtype=float)
        xi_shape = xi.shape
        xi = xi.reshape(-1, xi_shape[-1])
        xi = np.ascontiguousarray(xi)

        if xi_shape[-1] != ndim:
            raise ValueError(f"Shapes: xi.shape={xi_shape} and ndim={ndim}")

        # complex -> double
        was_complex = self._c.dtype.kind == 'c'
        cc = self._c
        if was_complex and self._c.ndim == ndim:
            # make sure that core dimensions are intact, and complex->float
            # size doubling only adds a trailing dimension
            cc = self._c[..., None]
        cc = cc.view(float)

        # prepare the coefficients: flatten the trailing dimensions
        c1 = cc.reshape(cc.shape[:ndim] + (-1,))
        c1r = c1.ravel()

        # replacement for np.ravel_multi_index for indexing of `c1`:
        _strides_c1 = np.asarray([s // c1.dtype.itemsize
                                  for s in c1.strides], dtype=np.int64)

        num_c_tr = c1.shape[-1]  # # of trailing coefficients
        out = _dierckx.evaluate_ndbspline(xi,
                                 self._t,
                                 self._len_t,
                                 self._k,
                                 nu,
                                 extrapolate,
                                 c1r,
                                 num_c_tr,
                                 _strides_c1,
                                 self._indices_k1d,
        )
        out = out.view(self._c.dtype)
        return out.reshape(xi_shape[:-1] + self._c.shape[ndim:])

    @classmethod
    def design_matrix(cls, xvals, t, k, extrapolate=True):
        xvals = np.asarray(xvals, dtype=float)
        npts, ndim = xvals.shape
        if len(t) != ndim:
            raise ValueError(
                f"Data and knots are inconsistent: len(t) = {len(t)} for "
                f" {ndim = }."
            )

        # tabulate the flat indices for iterating over the (k+1)**ndim subarray
        k, _indices_k1d, (_t, len_t) = _preprocess_inputs(k, t)

        # Precompute the shape and strides of the 'coefficients array'.
        # This would have been the NdBSpline coefficients; in the present context
        # this is a helper to compute the indices into the colocation matrix.
        c_shape = tuple(len_t[d] - k[d] - 1 for d in range(ndim))

        # The strides of the coeffs array: the computation is equivalent to
        # >>> cstrides = [s // 8 for s in np.empty(c_shape).strides]
        cs = c_shape[1:] + (1,)
        cstrides = np.cumprod(cs[::-1], dtype=np.int64)[::-1].copy()

        # heavy lifting happens here
        data, indices, indptr = _dierckx._coloc_nd(xvals,
                _t, len_t, k, _indices_k1d, cstrides)

        return csr_array((data, indices, indptr), shape=(npts, prod(c_shape)))

    def _bspline_derivative_along_axis(self, c, t, k, axis, nu=1):
        # Move the selected axis to front
        c = np.moveaxis(c, axis, 0)
        n = c.shape[0]
        trailing_shape = c.shape[1:]
        c_flat = c.reshape(n, -1)

        new_c_list = []
        new_t = None

        for i in range(c_flat.shape[1]):
            if k >= nu:
                b = BSpline.construct_fast(t, c_flat[:, i], k)
                db = b.derivative(nu)
                # truncate coefficients to match new knot/degree size
                db.c = db.c[:len(db.t) - db.k - 1]
            else:
                db = BSpline.construct_fast(t, np.zeros(len(t) - 1), 0)

            if new_t is None:
                new_t = db.t

            new_c_list.append(db.c)

        new_c = np.stack(new_c_list, axis=1).reshape(
            (len(new_c_list[0]),) + trailing_shape)
        new_c = np.moveaxis(new_c, 0, axis)

        return new_c, new_t

    def derivative(self, nu):
        nu_arr = np.asarray(nu, dtype=np.int64)
        ndim = len(self.t)

        if nu_arr.ndim != 1 or nu_arr.shape[0] != ndim:
            raise ValueError(
                f"invalid number of derivative orders {nu = } for "
                f"ndim = {len(self.t)}.")

        if any(nu_arr < 0):
            raise ValueError(f"derivative orders must be non-negative, got {nu = }")

        # extract t and c as numpy arrays
        t_new = [self._t[d, :self._len_t[d]] for d in range(self._t.shape[0])]
        k_new = list(self.k)
        c_new = self._c.copy()

        for axis, n in enumerate(nu_arr):
            if n == 0:
                continue

            c_new, t_new[axis] = self._bspline_derivative_along_axis(
                c_new, t_new[axis], k_new[axis], axis, nu=n
            )
            k_new[axis] = max(k_new[axis] - n, 0)

        return _NdBSpline(tuple(t_new), c_new, tuple(k_new),
                          extrapolate=self.extrapolate)


@functools.lru_cache(16)
def _get_xp_ndbspline_cls(xp):
    """Returns ndbspline class to delegate to for xp along with internal namespace.

    Parameters
    ----------
    xp : module

    Returns
    -------
    cls : type
        The ndbspline class to delegate to for namespace `xp`.
    namespace : module
        The internal namespace that calculations are performed with
        (may differ from `xp`, e.g. numpy delegation for torch on CPU).
    """
    if is_numpy(xp):
        return _NdBSpline, xp
    spx = scipy_namespace_for(xp)
    cls = getattr(getattr(spx, "interpolate", None), "NdBSpline", None)
    if cls is not None:
        return cls, xp
    return _NdBSpline, np


_ndbspline_extra_note = (
    """If an NdBSpline object is called on input arrays ``xi`` with namespace
    different from the namespace ``xp`` of the knots and coefficients with
    which the object was instantiated, an attempt will be made to coerce ``xi``
    to the ``xp`` namespace. If the conversion succeeds, the output will be an
    array from the ``xp`` namespace. Mixing namespaces in this way is not
    recommended.

    With CuPy, the work is delegated to ``cupyx.scipy.interpolate.NdBSpline``,
    which does not provide ``derivative``.

    """
)


@xp_capabilities(
    cpu_only=True, jax_jit=False,
    exceptions=["cupy"],
    skip_backends=[
        ("dask.array",
         "https://github.com/scipy/scipy/issues/24205")
    ],
    extra_note=_ndbspline_extra_note,
)
class NdBSpline:
    """Tensor product spline object.

    The value at point ``xp = (x1, x2, ..., xN)`` is evaluated as a linear
    combination of products of one-dimensional b-splines in each of the ``N``
    dimensions::

       c[i1, i2, ..., iN] * B(x1; i1, t1) * B(x2; i2, t2) * ... * B(xN; iN, tN)


    Here ``B(x; i, t)`` is the ``i``-th b-spline defined by the knot vector
    ``t`` evaluated at ``x``.

    Parameters
    ----------
    t : tuple of 1D ndarrays
        knot vectors in directions 1, 2, ... N,
        ``len(t[i]) == n[i] + k + 1``
    c : ndarray, shape (n1, n2, ..., nN, ...)
        b-spline coefficients
    k : int or length-d tuple of integers
        spline degrees.
        A single integer is interpreted as having this degree for
        all dimensions.
    extrapolate : bool, optional
        Whether to extrapolate out-of-bounds inputs, or return `nan`.
        Default is to extrapolate.

    Attributes
    ----------
    t : tuple of ndarrays
        Knots vectors.
    c : ndarray
        Coefficients of the tensor-product spline.
    k : tuple of integers
        Degrees for each dimension.
    extrapolate : bool, optional
        Whether to extrapolate or return nans for out-of-bounds inputs.
        Defaults to true.

    Methods
    -------
    __call__
    derivative
    design_matrix

    See Also
    --------
    BSpline : a one-dimensional B-spline object
    NdPPoly : an N-dimensional piecewise tensor product polynomial

    """

    # generic type compatibility with scipy-stubs
    __class_getitem__: classmethod = classmethod(GenericAlias)

    def __init__(self, t, c, k, *, extrapolate=None):
        xp = array_namespace(c, *t)
        xp_ndbspline_cls, xp_internal = _get_xp_ndbspline_cls(xp)
        # a NumPy round-trip in the delegate must return results on the
        # device of the inputs, not on the backend's default device
        device = xp_result_device(c, *t)
        if not is_numpy(xp):
            c = xp_internal.asarray(c)
            t = tuple(xp_internal.asarray(ti) for ti in t)
        self._delegate_to = xp_ndbspline_cls(t, c, k, extrapolate=extrapolate)
        self._xp = xp
        self._xp_internal = xp_internal
        self._device = device

    def __getstate__(self):
        return _get_delegate_pickle_state(self, self._delegate_to.c)

    def __setstate__(self, state):
        state, slots = state if isinstance(state, tuple) else (state, None)
        if "_delegate_to" not in state:
            # The old implementation used packed NumPy arrays and optionally
            # an asarray function (possibly with the output device bound).
            state = state.copy()
            asarray = state.pop("_asarray", None)
            delegate = _NdBSpline.__new__(_NdBSpline)
            for name in ("_k", "_indices_k1d", "_t", "_len_t", "extrapolate"):
                setattr(delegate, name, state.pop(name))
            # The NumPy-only implementation stored coefficients under c.
            delegate._c = state.pop("_c" if "_c" in state else "c")
            state["_delegate_to"] = delegate
            state["_xp"] = (delegate.c if asarray is None
                            else asarray(np.empty(0, dtype=bool)))
        _set_delegate_pickle_state(self, state, slots, state["_delegate_to"].c)

    @classmethod
    def _construct_from_xp(cls, xp_ndbspline, *, xp_external, device=None):
        self = object.__new__(cls)
        self._delegate_to = xp_ndbspline
        self._xp = xp_external
        self._xp_internal = array_namespace(xp_ndbspline.c)
        self._device = device
        return self

    @property
    def k(self):
        return self._delegate_to.k

    @property
    def t(self):
        return tuple(
            self._xp.asarray(ti, device=self._device) for ti in self._delegate_to.t
        )

    @property
    def c(self):
        return self._xp.asarray(self._delegate_to.c, device=self._device)

    @property
    def extrapolate(self):
        return self._delegate_to.extrapolate

    @extrapolate.setter
    def extrapolate(self, extrapolate):
        self._delegate_to.extrapolate = extrapolate

    def __call__(self, xi, *, nu=None, extrapolate=None):
        """Evaluate the tensor product b-spline at ``xi``.

        Parameters
        ----------
        xi : array_like, shape(..., ndim)
            The coordinates to evaluate the interpolator at.
            This can be a list or tuple of ndim-dimensional points
            or an array with the shape (num_points, ndim).
        nu : sequence of length ``ndim``, optional
            Orders of derivatives to evaluate. Each must be non-negative.
            Defaults to the zeroth derivivative.
        extrapolate : bool, optional
            Whether to exrapolate based on first and last intervals in each
            dimension, or return `nan`. Default is to ``self.extrapolate``.

        Returns
        -------
        values : ndarray, shape ``xi.shape[:-1] + self.c.shape[ndim:]``
            Interpolated values at ``xi``
        """
        device = xp_result_device(xi)
        xi = self._xp_internal.asarray(xi)
        if device is None:
            device = self._device
        return self._xp.asarray(
            self._delegate_to(xi, nu=nu, extrapolate=extrapolate),
            device=device,
        )

    @classmethod
    def design_matrix(cls, xvals, t, k, extrapolate=True):
        """Construct the design matrix as a CSR format sparse array.

        Parameters
        ----------
        xvals :  ndarray, shape(npts, ndim)
            Data points. ``xvals[j, :]`` gives the ``j``-th data point as an
            ``ndim``-dimensional array.
        t : tuple of 1D ndarrays, length-ndim
            Knot vectors in directions 1, 2, ... ndim,
        k : int
            B-spline degree.
        extrapolate : bool, optional
            Whether to extrapolate out-of-bounds values of raise a `ValueError`

        Returns
        -------
        design_matrix : a CSR array
            Each row of the design matrix corresponds to a value in `xvals` and
            contains values of b-spline basis elements which are non-zero
            at this value.

        """
        xp = array_namespace(xvals, *t)
        xp_ndbspline_cls, xp_internal = _get_xp_ndbspline_cls(xp)
        if not is_numpy(xp):
            xvals = xp_internal.asarray(xvals)
            t = tuple(xp_internal.asarray(ti) for ti in t)
        return xp_ndbspline_cls.design_matrix(xvals, t, k, extrapolate=extrapolate)

    def derivative(self, nu):
        """
        Construct a new NdBSpline representing the partial derivative.

        Parameters
        ----------
        nu : array_like of shape (ndim,)
            Orders of the partial derivatives to compute along each dimension.

        Returns
        -------
        NdBSpline
            A new NdBSpline representing the partial derivative of the original spline.

        """
        return self._construct_from_xp(
            self._delegate_to.derivative(nu),
            xp_external=self._xp,
            device=self._device,
        )


def _preprocess_inputs(k, t_tpl):
    """Helpers: validate and preprocess NdBSpline inputs.

       Parameters
       ----------
       k : int or tuple
          Spline orders
       t_tpl : tuple or array-likes
          Knots.
    """
    # 1. Make sure t_tpl is a tuple
    if not isinstance(t_tpl, tuple):
        raise ValueError(f"Expect `t` to be a tuple of array-likes. "
                         f"Got {t_tpl} instead."
        )

    # 2. Make ``k`` a tuple of integers
    ndim = len(t_tpl)
    try:
        len(k)
    except TypeError:
        # make k a tuple
        k = (k,)*ndim

    k = np.asarray([operator.index(ki) for ki in k], dtype=np.int64)

    if len(k) != ndim:
        raise ValueError(f"len(t) = {len(t_tpl)} != {len(k) = }.")

    # 3. Validate inputs
    ndim = len(t_tpl)
    for d in range(ndim):
        td = np.asarray(t_tpl[d])
        kd = k[d]
        n = td.shape[0] - kd - 1
        if kd < 0:
            raise ValueError(f"Spline degree in dimension {d} cannot be"
                             f" negative.")
        if td.ndim != 1:
            raise ValueError(f"Knot vector in dimension {d} must be"
                             f" one-dimensional.")
        if n < kd + 1:
            raise ValueError(f"Need at least {2*kd + 2} knots for degree"
                             f" {kd} in dimension {d}.")
        if (np.diff(td) < 0).any():
            raise ValueError(f"Knots in dimension {d} must be in a"
                             f" non-decreasing order.")
        if len(np.unique(td[kd:n + 1])) < 2:
            raise ValueError(f"Need at least two internal knots in"
                             f" dimension {d}.")
        if not np.isfinite(td).all():
            raise ValueError(f"Knots in dimension {d} should not have"
                             f" nans or infs.")

    # 4. tabulate the flat indices for iterating over the (k+1)**ndim subarray
    # non-zero b-spline elements
    shape = tuple(kd + 1 for kd in k)
    indices = np.unravel_index(np.arange(prod(shape)), shape)
    _indices_k1d = np.asarray(indices, dtype=np.int64).T.copy()

    # 5. pack the knots into a single array:
    #    ([1, 2, 3, 4], [5, 6], (7, 8, 9)) -->
    #    array([[1, 2, 3, 4],
    #           [5, 6, nan, nan],
    #           [7, 8, 9, nan]])
    t_tpl = [np.asarray(t) for t in t_tpl]
    ndim = len(t_tpl)
    len_t = [len(ti) for ti in t_tpl]
    _t = np.empty((ndim, max(len_t)), dtype=float)
    _t.fill(np.nan)
    for d in range(ndim):
        _t[d, :len(t_tpl[d])] = t_tpl[d]
    len_t = np.asarray(len_t, dtype=np.int64)

    return k, _indices_k1d, (_t, len_t)


def _iter_solve(a, b, solver=ssl.gcrotmk, **solver_args):
    # work around iterative solvers not accepting multiple r.h.s.

    # also work around a.dtype == float64 and b.dtype == complex128
    # cf https://github.com/scipy/scipy/issues/19644
    if np.issubdtype(b.dtype, np.complexfloating):
        real = _iter_solve(a, b.real, solver, **solver_args)
        imag = _iter_solve(a, b.imag, solver, **solver_args)
        return real + 1j*imag

    if b.ndim == 2 and b.shape[1] !=1:
        res = np.empty_like(b)
        for j in range(b.shape[1]):
            res[:, j], info = solver(a, b[:, j], **solver_args)
            if info != 0:
                raise ValueError(f"{solver = } returns {info =} for column {j}.")
        return res
    else:
        res, info = solver(a, b, **solver_args)
        if info != 0:
            raise ValueError(f"{solver = } returns {info = }.")
        return res


def _make_lsq_ndbspl(
    x, y, t, k=3, *, w=None, solver=ssl.lsqr, **solver_args
):
    """Construct a least-squares ``NdBSpline`` from scattered data.

    Parameters
    ----------
    x : array_like, shape (npts, ndim)
        Data point coordinates. Each row gives one point in ``ndim``
        dimensions.
    y : array_like, shape (npts, ...)
        Data values at `x`. Any trailing dimensions are treated as batch
        dimensions and fitted with the same design matrix.
    t : tuple of array_like, shape (ndim,)
        Full knot vectors for each dimension. Boundary knots must already be
        included.
    k : int or array_like, shape (ndim,), optional
        Spline degree for each dimension. A scalar value is applied to all
        dimensions. Default is cubic, ``k=3``.
    w : array_like, shape (npts,), optional
        Non-negative weights for weighted least squares.
    solver : callable, optional
        Sparse least-squares solver. Default is `scipy.sparse.linalg.lsqr`.
        The solver is called as ``solver(A, b, **solver_args)``, where
        ``A`` is the sparse design matrix with shape ``(npts, ncoeffs)`` and
        ``b`` is a 1D right-hand side with shape ``(npts,)``. It must return
        the same result format as `scipy.sparse.linalg.lsqr` and
        `scipy.sparse.linalg.lsmr`: the fitted coefficients are read from
        ``result[0]`` and the convergence status from ``result[1]``.
        Status values ``0``, ``1``, and ``2`` are treated as successful
        termination, following the conventions of `~scipy.sparse.linalg.lsqr`
        and `~scipy.sparse.linalg.lsmr`.
    **solver_args
        Additional keyword arguments passed to `solver`.

    Returns
    -------
    spl : NdBSpline
        Tensor-product spline with coefficients fitted by least squares.

    Notes
    -----
    This solves the sparse least-squares problem

    ``min_c || W @ (A @ c - y) ||_2``,

    where ``A`` is the sparse tensor-product B-spline design matrix built by
    `NdBSpline.design_matrix` and ``W`` is a diagonal matrix of weights.

    The default solver is `scipy.sparse.linalg.lsqr`. The related
    `scipy.sparse.linalg.lsmr` solver has the same basic interface and can be
    useful as a comparison when convergence depends on the conditioning of the
    least-squares problem or on the selected tolerances. Solver tolerances are
    not modified by this helper; pass them explicitly through `solver_args` if
    the solver defaults are not appropriate.

    Other least-squares estimators can be used through a small wrapper, as
    long as the wrapper accepts a sparse matrix ``A`` and a one-dimensional
    right-hand side ``b`` and returns coefficients in ``result[0]`` and a
    status in ``result[1]``. Status values other than ``0``, ``1``, or ``2``
    are treated as solver failures.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 2:
        raise ValueError("`x` must be a 2D array with shape (npts, ndim).")
    if not np.isfinite(x).all():
        raise ValueError("`x` must contain only finite values.")

    npts, ndim = x.shape
    if npts == 0:
        raise ValueError("`x` must contain at least one data point.")
    if not callable(solver):
        raise ValueError("`solver` must be callable.")

    if not isinstance(t, tuple):
        raise ValueError(
            f"Expect `t` to be a tuple of array-likes. Got {t} instead."
        )
    if len(t) != ndim:
        raise ValueError(
            f"Data and knots are inconsistent: len(t) = {len(t)} for "
            f"ndim = {ndim}."
        )

    y = np.asarray(y)
    if y.ndim == 0 or y.shape[0] != npts:
        raise ValueError("`y` must have shape (npts, ...) matching `x`.")
    if 0 in y.shape[1:]:
        raise ValueError("`y` must not have empty trailing dimensions.")
    if not np.isfinite(y).all():
        raise ValueError("`y` must contain only finite values.")

    k, _, (_t, len_t) = _preprocess_inputs(k, t)
    t = tuple(np.asarray(t[d], dtype=float) for d in range(ndim))
    coeff_shape = tuple(len_t[d] - k[d] - 1 for d in range(ndim))
    ncoeff = prod(coeff_shape)
    if npts < ncoeff:
        raise ValueError(
            "There are fewer data points than spline coefficients; the "
            "least-squares problem is underdetermined."
        )

    matr = NdBSpline.design_matrix(x, t, tuple(k), extrapolate=False)
    matr.eliminate_zeros()

    y_shape = y.shape
    y_trailing_shape = y_shape[1:]
    rhs = y.reshape((npts, prod(y_trailing_shape)))
    if w is not None:
        w = _validate_lsq_weights(w, npts)
        matr = diags_array(w, format="csr") @ matr
        matr.eliminate_zeros()
        rhs = rhs * w[:, np.newaxis]

    _check_lsq_design_matrix(matr, ncoeff)

    coef = []
    for j in range(rhs.shape[1]):
        result = solver(matr, rhs[:, j], **solver_args)
        coef_j, istop = result[0], result[1]
        if istop not in {0, 1, 2}:
            raise ValueError(f"{solver = } returns {istop = }.")
        coef.append(coef_j)

    coef = np.column_stack(coef)
    coef = coef.reshape(coeff_shape + y_trailing_shape)

    return NdBSpline(t, coef, tuple(k))


def _make_lsq_ndbspl_from_grid(
    points, values, t, k=3, *, w=None, solver=None, **solver_args
):
    """Construct a least-squares ``NdBSpline`` from gridded data.

    Without weights and solver, the coefficients are computed with one
    one-dimensional least-squares fit per axis, see
    `_make_lsq_ndbspl_separable`. Otherwise, the grid is converted to
    scattered points and the full sparse problem is solved with `solver`,
    `scipy.sparse.linalg.lsqr` by default.
    """
    if not isinstance(points, tuple):
        raise ValueError("`points` must be a tuple of 1D arrays.")
    if len(points) == 0:
        raise ValueError("`points` must contain at least one dimension.")

    points = tuple(np.asarray(point, dtype=float) for point in points)
    for d, point in enumerate(points):
        if point.ndim != 1:
            raise ValueError(f"`points[{d}]` must be 1D.")
        if point.size == 0:
            raise ValueError(f"`points[{d}]` must not be empty.")
        if not np.isfinite(point).all():
            raise ValueError(f"`points[{d}]` must contain only finite values.")

    grid_shape = tuple(point.size for point in points)
    values = np.asarray(values)
    ndim = len(points)
    if values.ndim < ndim or values.shape[:ndim] != grid_shape:
        raise ValueError(
            "`values` must have shape points[0].shape + ... + "
            "points[-1].shape + trailing dimensions."
        )

    if w is None and solver is None and not solver_args:
        return _make_lsq_ndbspl_separable(points, values, t, k)
    if solver is None:
        solver = ssl.lsqr

    grids = np.meshgrid(*points, indexing="ij")
    x = np.column_stack([grid.ravel() for grid in grids])
    y = values.reshape((prod(grid_shape),) + values.shape[ndim:])

    if w is not None:
        w = np.asarray(w, dtype=float)
        if w.shape != grid_shape:
            raise ValueError("`w` must have shape matching the grid.")
        w = w.ravel()

    return _make_lsq_ndbspl(
        x, y, t, k=k, w=w, solver=solver, **solver_args
    )


def _make_lsq_ndbspl_separable(points, values, t, k):
    """Construct an unweighted least-squares ``NdBSpline`` on a grid.

    `points` and `values` must already be validated by
    `_make_lsq_ndbspl_from_grid`.
    """
    ndim = len(points)
    if not isinstance(t, tuple):
        raise ValueError(
            f"Expect `t` to be a tuple of array-likes. Got {t} instead."
        )
    if len(t) != ndim:
        raise ValueError(
            f"Data and knots are inconsistent: len(t) = {len(t)} for "
            f"ndim = {ndim}."
        )
    k, _, _ = _preprocess_inputs(k, t)
    t = tuple(np.asarray(t[d], dtype=float) for d in range(ndim))

    # With the 1D design matrices A_d[r, i] = B(x_d[r]; i, t_d), the design
    # matrix on the grid is the Kronecker product A_1 kron ... kron A_N, and
    # the least-squares problem is
    #
    #   min_c || (A_1 kron ... kron A_N) @ c.ravel() - values.ravel() ||_2.
    #
    # The pseudoinverse of a Kronecker product is the Kronecker product of the
    # pseudoinverses, so `c` follows from applying pinv(A_d) along each axis d,
    # in any order, i.e. from one 1D least-squares fit per axis, with
    # values.size / len(x_d) right-hand sides. The full design matrix is never
    # assembled. `make_lsq_spline` checks the Schoenberg-Whitney conditions,
    # so every A_d has full column rank and each fit is unique. If they are
    # only barely satisfied, A_d is ill-conditioned and the coefficients can
    # become very large, the same as with `make_lsq_spline` in 1D.
    # See C. F. Van Loan, The ubiquitous Kronecker product, J. Comput. Appl.
    # Math. 123, 2000, https://doi.org/10.1016/S0377-0427(00)00393-9
    c = values
    for d in range(ndim):
        x = points[d]
        if (np.diff(x) < 0).any():
            # the order of the data points does not change the fit, but
            # `make_lsq_spline` expects them sorted
            order = np.argsort(x, kind="stable")
            x, c = x[order], np.take(c, order, axis=d)
        c = make_lsq_spline(x, c, t[d], k=k[d], axis=d).c
        c = np.moveaxis(c, 0, d)
    return NdBSpline(t, c, tuple(k))


def _validate_lsq_weights(w, npts):
    """Validate least-squares weights."""
    w = np.asarray(w, dtype=float)
    if w.ndim != 1 or w.shape[0] != npts:
        raise ValueError("`w` must be a 1D array with shape (npts,).")
    if np.any(w < 0):
        raise ValueError("`w` must contain only non-negative values.")
    if not np.isfinite(w).all():
        raise ValueError("`w` must contain only finite values.")
    if not np.any(w > 0):
        raise ValueError("At least one weight must be positive.")
    return w


def _check_lsq_design_matrix(matr, ncoeff):
    """Check that every basis function is supported by the data."""
    msg = (
        "Data points do not support every tensor-product basis function. "
        "At least one basis function is zero at all data points. Add data "
        "points in the unsupported knot intervals, remove or move knots, "
        "reduce the spline degree, or shrink the fitting domain."
    )
    ncoeff = operator.index(ncoeff)
    if matr.shape[1] != ncoeff:
        raise ValueError(msg)

    indices = np.asarray(matr.indices, dtype=np.intp)
    supported = np.bincount(indices, minlength=ncoeff) > 0
    if not supported.all():
        raise ValueError(msg)


@xp_capabilities(
    cpu_only=True, jax_jit=False,
    skip_backends=[
        ("dask.array",
         "https://github.com/scipy/scipy/issues/24205")
    ],
    extra_note= ("Non-separable solvers operate on SciPy sparse arrays "
                 "even when an alternative backend is being used.")
)
def make_lsq_ndbspline(
    x, y, t, k=3, *, w=None, grid=False, solver=None, **solver_args
):
    r"""Construct a least-squares tensor-product B-spline.

    Parameters
    ----------
    x : array_like, shape (npts, ndim), or tuple of array_like
        Coordinates of the data points. If ``grid=False``, each row contains
        one point in ``ndim`` dimensions. If ``grid=True``, `x` is a tuple of
        one-dimensional coordinate arrays with shapes ``(m1,), ..., (mN,)``
        defining a rectilinear grid.
    y : array_like, shape (npts, ...) or (m1, ..., mN, ...)
        Data values at `x`. If ``grid=True``, the leading dimensions must
        match the lengths of the grid axes. Trailing dimensions are treated
        as separate outputs and are fitted using the same design matrix.
    t : tuple of ndim array_like
        Full knot vectors for each dimension, including boundary knots.
    k : int or array_like, shape (ndim,), optional
        Spline degree in each dimension. A scalar applies the same degree to
        every dimension. Default is ``3``.
    w : array_like, shape (npts,) or (m1, ..., mN), optional
        Non-negative residual weights. If ``grid=True``, the shape must match
        the grid. Zero-weighted data points do not contribute to the fit. By
        default, all data points have equal weight.
    grid : bool, optional
        If False (default), `x` contains scattered coordinate rows. If True,
        `x` contains the one-dimensional axes of a complete rectilinear grid.
    solver : callable, optional
        Sparse least-squares solver. By default,
        `scipy.sparse.linalg.lsqr` is currently used, except for unweighted
        data on a grid, see Notes. The solver must accept a
        sparse design matrix and one-dimensional right-hand side and return a
        result with the coefficients and termination status in its first two
        entries. Status values ``0``, ``1``, and ``2`` indicate successful
        termination.
    **solver_args
        Additional keyword arguments passed to `solver`.

    Returns
    -------
    spl : NdBSpline
        Tensor-product B-spline with coefficients fitted by least squares.

    See Also
    --------
    NdBSpline : Tensor-product B-spline representation and evaluation.
    make_lsq_spline : Construct a least-squares B-spline in one dimension.
    RegularGridInterpolator : Interpolate data on a rectilinear grid.

    Notes
    -----
    .. versionadded:: 2.0.0

    Let ``A[i, j]`` be the value of the ``j``-th tensor-product basis
    function evaluated at the ``i``-th data point ``x[i]``, and let
    ``W = diag(w)``. This function solves

    .. math::

        \min_c \lVert W (A c - y) \rVert_2.

    Thus, `w` multiplies the residual directly; the corresponding squared
    objective contains ``w[i]**2``. The design matrix is sparse because each
    B-spline basis function has local support.

    Every tensor-product basis function must be supported by at least one
    data point with positive weight, and there must be at least as many data
    points as spline coefficients. Violating either condition makes the
    design matrix rank-deficient, so the coefficients cannot be determined
    uniquely and a `ValueError` is raised. These conditions are necessary,
    but do not by themselves guarantee that the design matrix has full rank.
    Coordinates in dimension ``d`` must lie in the base interval. With
    ``grid=False``, this means
    ``t[d][k[d]] <= x[:, d] <= t[d][-k[d] - 1]``; with ``grid=True``, it
    means ``t[d][k[d]] <= x[d] <= t[d][-k[d] - 1]``.

    With ``grid=True``, the design matrix is the Kronecker product of the
    one-dimensional design matrices of the grid axes, and its pseudoinverse is
    the Kronecker product of their pseudoinverses. So if none of `w`,
    `solver` and `solver_args` are given, the coefficients are computed with
    one one-dimensional least-squares fit along each axis, using
    `make_lsq_spline`. This is exact up to rounding and much faster than
    solving the full problem. The grid axes and knots must then satisfy the
    conditions of `make_lsq_spline` in each dimension, including the
    Schoenberg-Whitney conditions. Otherwise, the grid is converted to
    scattered coordinate rows internally, so both input forms have the same
    least-squares and solver semantics.

    Examples
    --------
    Fit a linear function to scattered two-dimensional samples. For a linear
    spline, each boundary is repeated twice in the full knot vectors.

    >>> import numpy as np
    >>> from scipy.interpolate import make_lsq_ndbspline
    >>> x = np.array([[0., 0.], [0., 1.], [1., 0.],
    ...               [1., 1.], [0.5, 0.5]])
    >>> y = x[:, 0] + 2*x[:, 1]
    >>> t = (np.array([0., 0., 1., 1.]),
    ...      np.array([0., 0., 1., 1.]))
    >>> spl = make_lsq_ndbspline(x, y, t, k=1)
    >>> spl([[0.25, 0.75]])
    array([1.75])

    Fit data sampled on a complete rectilinear grid by passing its axes and
    setting ``grid=True``.

    >>> points = (np.linspace(0., 1., 4), np.linspace(-1., 1., 5))
    >>> x0, x1 = np.meshgrid(*points, indexing="ij")
    >>> values = x0 + 2*x1
    >>> t_grid = (np.array([0., 0., 1., 1.]),
    ...           np.array([-1., -1., 1., 1.]))
    >>> spl = make_lsq_ndbspline(
    ...     points, values, t_grid, k=1, grid=True
    ... )
    >>> spl([[0.25, 0.5]])
    array([1.25])
    """
    (x, y, t, w), xp, device = enter_numpy_sandwich_with_sequence_args(
        x, y, t, w, sequence_args=(0, 2) if grid else (2,)
    )
    if grid:
        spl = _make_lsq_ndbspl_from_grid(
            x, y, t, k=k, w=w, solver=solver, **solver_args
        )
    else:
        if solver is None:
            solver = ssl.lsqr
        spl = _make_lsq_ndbspl(
            x, y, t, k=k, w=w, solver=solver, **solver_args
        )

    if is_numpy(xp):
        return spl

    *t, c = tuple_aware_to_xp((*spl.t, spl.c), xp, device=device)
    return NdBSpline(
        tuple(t), c, spl.k
    )


def make_ndbspl(points, values, k=3, *, solver=None, **solver_args):
    r"""Construct an interpolating NdBspline.

    Parameters
    ----------
    points : tuple of ndarrays of float, with shapes (m1,), ... (mN,)
        The points defining the regular grid in N dimensions. The points in
        each dimension (i.e. every element of the `points` tuple) must be
        strictly ascending or descending.
    values : ndarray of float, shape (m1, ..., mN, ...)
        The data on the regular grid in n dimensions.
    k : int, optional
        The spline degree. Must be positive. Default is cubic, k=3
    solver : a `scipy.sparse.linalg` solver (iterative or direct), optional.
        By default, the coefficients are computed with a separable solver,
        see Notes. If given, the full sparse linear system
        ``design_matrix @ coefficients = rhs`` is assembled and solved with
        `solver`, either an iterative solver from `scipy.sparse.linalg` or the
        direct solver `scipy.sparse.linalg.spsolve`.
    solver_args : dict, optional
        Additional arguments for the solver. The call signature is
        ``solver(csr_array, rhs_vector, **solver_args)``.
        Only allowed if `solver` is given.

    Returns
    -------
    spl : NdBSpline object

    Notes
    -----
    Boundary conditions are not-a-knot in all dimensions.

    By default, the interpolation conditions are solved separably, with one
    banded solve per dimension [1]_. The derivation is in the tutorial, see
    :ref:`tutorial-interpolate_RGI_solver`.

    .. versionchanged:: 2.0.0
        The separable solver is the default. Previously, the default was
        `scipy.sparse.linalg.gcrotmk`, which only solves the system up to its
        tolerance, and `solver_args` given without `solver` were passed to
        it. Now passing `solver_args` without `solver` raises a `TypeError`.

    References
    ----------
    .. [1] C. de Boor, "Efficient Computer Manipulation of Tensor Products",
           ACM Trans. Math. Softw., 5(2), pp. 173-182, 1979.
           :doi:`10.1145/355826.355831`
    """
    ndim = len(points)
    xi_shape = tuple(len(x) for x in points)

    try:
        len(k)
    except TypeError:
        # make k a tuple
        k = (k,)*ndim

    for d, point in enumerate(points):
        numpts = len(np.atleast_1d(point))
        if numpts <= k[d]:
            raise ValueError(f"There are {numpts} points in dimension {d},"
                             f" but order {k[d]} requires at least "
                             f" {k[d]+1} points per dimension.")

    t = tuple(_not_a_knot(np.asarray(points[d], dtype=float), k[d])
              for d in range(ndim))

    if solver is None:
        if solver_args:
            raise TypeError(
                f"Got solver arguments {sorted(solver_args)} without a "
                "`solver`. Pass a `scipy.sparse.linalg` solver as well."
            )

        # With the 1D collocation matrices A_d[r, i] = B(x_d[r]; i, t_d), the
        # interpolation conditions on the grid are
        #
        #   values[r1, ..., rN] = sum_{i1, ..., iN}
        #       A_1[r1, i1] * ... * A_N[rN, iN] * c[i1, ..., iN]
        #
        # which is (A_1 kron ... kron A_N) @ c.ravel() = values.ravel(). The
        # inverse of a Kronecker product is the Kronecker product of the
        # inverses, so `c` follows from applying inv(A_d) along each axis d, in
        # any order. That is one banded solve per axis, with
        # values.size / len(x_d) right-hand sides.
        # See de Boor, Efficient Computer Manipulation of Tensor Products,
        # ACM TOMS 5(2), 1979, https://doi.org/10.1145/355826.355831
        # The Lemma on p. 174 is exactly this procedure, one 1-D solve per
        # axis and p. 182 applies it to bicubic spline interpolation.
       # See also https://github.com/scipy/scipy/pull/26961 for a discussion.
        c = np.asarray(values)
        for d in range(ndim):
            c = make_interp_spline(points[d], c, k=k[d], t=t[d], axis=d).c
            c = np.moveaxis(c, 0, d)
        return NdBSpline(t, c, k)

    xvals = np.asarray([xv for xv in itertools.product(*points)], dtype=float)

    # construct the colocation matrix
    matr = NdBSpline.design_matrix(xvals, t, k)

    # Remove zeros from the sparse matrix
    # If k=1, then solve() doesn't take long enough for this to help
    if k[0] >= 3:
        matr.eliminate_zeros()

    # Solve for the coefficients given `values`.
    # Trailing dimensions: first ndim dimensions are data, the rest are batch
    # dimensions, so stack `values` into a 2D array for `spsolve` to understand.
    v_shape = values.shape
    vals_shape = (prod(v_shape[:ndim]), prod(v_shape[ndim:]))
    vals = values.reshape(vals_shape)

    if solver != ssl.spsolve:
        solver = functools.partial(_iter_solve, solver=solver)
        if "atol" not in solver_args:
            # avoid a DeprecationWarning, grumble grumble
            solver_args["atol"] = 1e-6

    coef = solver(matr, vals, **solver_args)
    coef = coef.reshape(xi_shape + v_shape[ndim:])
    return NdBSpline(t, coef, k)

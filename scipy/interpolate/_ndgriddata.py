"""
Convenience interface to N-D interpolation

.. versionadded:: 0.9

"""
import functools
from types import GenericAlias

import numpy as np
from ._interpnd import (
    LinearNDInterpolator as _LinearNDInterpolator, NDInterpolatorBase,
    CloughTocher2DInterpolator as _CloughTocher2DInterpolator,
    _ndim_coords_from_arrays
)
from scipy.spatial import Delaunay, KDTree
from scipy._lib._array_api import (
    array_namespace, enter_numpy_sandwich, exit_numpy_sandwich, is_numpy,
    is_numeric_scalar_or_ndarray, np_compat, scipy_namespace_for, xp_capabilities,
    xp_result_device
)

__all__ = ['griddata', 'NearestNDInterpolator', 'LinearNDInterpolator',
           'CloughTocher2DInterpolator']

#------------------------------------------------------------------------------
# Nearest-neighbor interpolation
#------------------------------------------------------------------------------


class _NearestNDInterpolator(NDInterpolatorBase):
    """NumPy implementation of `NearestNDInterpolator`."""

    def __init__(self, x, y, rescale=False, tree_options=None):
        NDInterpolatorBase.__init__(self, x, y, rescale=rescale,
                                    need_contiguous=False,
                                    need_values=False)
        if tree_options is None:
            tree_options = dict()
        self.tree = KDTree(self.points, **tree_options)
        self.values = np.asarray(y)

    def __call__(self, *args, **query_options):
        # For the sake of enabling subclassing, NDInterpolatorBase._set_xi performs
        # some operations which are not required by NearestNDInterpolator.__call__,
        # hence here we operate on xi directly, without calling a parent class function.
        xi = _ndim_coords_from_arrays(args, ndim=self.points.shape[1])
        xi = self._check_call_shape(xi)
        xi = self._scale_x(xi)

        # We need to handle two important cases:
        # (1) the case where xi has trailing dimensions (..., ndim), and
        # (2) the case where y has trailing dimensions
        # We will first flatten xi to deal with case (1),
        # do the computation in flattened array while retaining y's dimensionality,
        # and then reshape the interpolated values back to match xi's shape.

        # Flatten xi for the query
        xi_flat = xi.reshape(-1, xi.shape[-1])
        original_shape = xi.shape
        flattened_shape = xi_flat.shape

        # if distance_upper_bound is set to not be infinite,
        # then we need to consider the case where KDtree
        # does not find any points within distance_upper_bound to return.
        # It marks those points as having infinite distance, which is what will be used
        # below to mask the array and return only the points that were deemed
        # to have a close enough neighbor to return something useful.
        dist, i = self.tree.query(xi_flat, **query_options)
        valid_mask = np.isfinite(dist)

        # create a holder interp_values array and fill with nans.
        if self.values.ndim > 1:
            interp_shape = flattened_shape[:-1] + self.values.shape[1:]
        else:
            interp_shape = flattened_shape[:-1]

        if np.issubdtype(self.values.dtype, np.complexfloating):
            interp_values = np.full(interp_shape, np.nan, dtype=self.values.dtype)
        else:
            interp_values = np.full(interp_shape, np.nan)

        interp_values[valid_mask] = self.values[i[valid_mask], ...]

        if self.values.ndim > 1:
            new_shape = original_shape[:-1] + self.values.shape[1:]
        else:
            new_shape = original_shape[:-1]
        interp_values = interp_values.reshape(new_shape)

        return interp_values


@functools.lru_cache(16)
def _get_xp_cls(xp, name, np_cls):
    """Returns the class to delegate to for xp along with the internal namespace.

    Parameters
    ----------
    xp : module
    name : str
        The name of the interpolator class.
    np_cls : type
        The NumPy implementation of the interpolator.

    Returns
    -------
    cls : type
        The interpolator class to delegate to for namespace `xp`.
    namespace : module
        The internal namespace that calculations are performed with
        (may differ from `xp`, e.g. numpy delegation for torch on CPU).
    """
    if is_numpy(xp):
        return np_cls, xp
    spx = scipy_namespace_for(xp)
    cls = getattr(getattr(spx, "interpolate", None), name, None)
    if cls is not None:
        return cls, xp
    return np_cls, np


class _NDInterpolatorWrapper:
    """Base class of the interpolators which delegate to the NumPy implementation
    or, if there is one, to the implementation of the backend, e.g. CuPy."""

    # generic type compatibility with scipy-stubs
    __class_getitem__: classmethod = classmethod(GenericAlias)

    def _set_delegate(self, name, np_cls, x, y, **kwargs):
        if isinstance(x, Delaunay):
            arrays = ()  # the triangulation is passed on as is
        else:
            # a tuple holds one coordinate array per dimension
            arrays = x if isinstance(x, tuple) else (x,)
        if all(is_numeric_scalar_or_ndarray(a) for a in (*arrays, y)):
            # NumPy only: no namespace to infer, nothing to convert
            self._delegate_to = np_cls(x, y, **kwargs)
            self._xp = self._xp_internal = np_compat
            self._device = None
            self._is_numpy = True
            return

        xp = array_namespace(*arrays, y)
        self._device = xp_result_device(*arrays, y)
        self._is_numpy = is_numpy(xp)

        if isinstance(x, Delaunay) and not self._is_numpy:
            raise TypeError("A Delaunay triangulation requires values which are a "
                            "NumPy array.")
        xp_cls, xp_internal = _get_xp_cls(xp, name, np_cls)
        if not isinstance(x, Delaunay):
            x = tuple(xp_internal.asarray(xi) for xi in arrays)
        if y is not None:
            y = xp_internal.asarray(y)
        self._delegate_to = xp_cls(x, y, **kwargs)
        # The user facing namespace and the internal namespace used by
        # ``self._delegate_to`` may differ. Track the user facing namespace in
        # ``self._xp`` and the internal namespace in ``self._xp_internal``.
        # Custom ``__getstate__`` and ``__setstate__`` are needed to allow for
        # pickling while keeping modules in attributes like this.
        self._xp = xp
        self._xp_internal = xp_internal

    @property
    def points(self):
        return self._xp.asarray(self._delegate_to.points, device=self._device)

    @property
    def values(self):
        if self._delegate_to.values is None:
            return None
        return self._xp.asarray(self._delegate_to.values, device=self._device)

    @property
    def scale(self):
        if self._delegate_to.scale is None:
            return None
        return self._xp.asarray(self._delegate_to.scale, device=self._device)

    @property
    def offset(self):
        return self._xp.asarray(self._delegate_to.offset, device=self._device)

    @property
    def tri(self):
        return self._delegate_to.tri

    @property
    def fill_value(self):
        return self._delegate_to.fill_value

    @property
    def is_complex(self):
        return self._delegate_to.is_complex

    @property
    def values_shape(self):
        return self._delegate_to.values_shape

    def __getstate__(self):
        # need custom __getstate__ and __setstate__ methods to allow pickling
        # while holding onto namespaces.
        return (
            self._delegate_to,
            self._xp.empty(0),  # skip device check
            self._device,
        )

    def __setstate__(self, state):
        self._delegate_to, sentinel_array, self._device = state
        self._xp_internal = array_namespace(self._delegate_to.points)
        self._xp = array_namespace(sentinel_array)
        self._is_numpy = is_numpy(self._xp)

    def _call(self, args, **kwargs):
        if self._is_numpy and all(is_numeric_scalar_or_ndarray(a) for a in args):
            # NumPy only: the result is returned as is
            return self._delegate_to(*args, **kwargs)
        if len(args) == 1 and isinstance(args[0], tuple):
            args = args[0]  # a tuple holds one coordinate array per dimension
        device = xp_result_device(*args)
        if device is None:
            device = self._device
        return self._xp.asarray(
            self._delegate_to(
                *(self._xp_internal.asarray(a) for a in args), **kwargs
            ),
            device=device,
        )

    def __call__(self, *args, simplex_tolerance=1.0):
        """
        interpolator(xi)

        Evaluate interpolator at given points.

        Parameters
        ----------
        x1, x2, ... xn: array-like of float
            Points where to interpolate data at.
            x1, x2, ... xn can be array-like of float with broadcastable shape.
            or x1 can be array-like of float with shape ``(..., ndim)``
        simplex_tolerance: float, optional
            Multiplier for the default tolerance QHull uses to assign
            a simplex to the xi in :meth:`scipy.spatial.Delaunay.find_simplex`.
            Default is 1.0.  Increase if there are difficulties assigning points
            to simplexes; this is most reproducible with points exactly on the
            border of a very oblique triangle.  Only relevant for linear and 2-D
            cubic interpolation.

            .. versionadded:: 1.18.0

        Raises
        ------
        ValueError
            If simplex_tolerance <= 0
        """
        # the CuPy implementations do not have the `simplex_tolerance` argument
        kwargs = {}
        if simplex_tolerance != 1.0:
            kwargs["simplex_tolerance"] = simplex_tolerance
        return self._call(args, **kwargs)


_nearest_extra_note = (
    """With CuPy, the interpolation is delegated to
    ``cupyx.scipy.interpolate.NearestNDInterpolator``, which does not support
    the ``workers`` option of ``__call__``.

    If the object is called on arrays ``xi`` with namespace different from the
    namespace ``xp`` of the data points ``y`` and their coordinates ``x``, an attempt
    will be made to coerce ``xi`` to the ``xp`` namespace. Mixing namespaces in this
    way is not recommended.
    """
)


@xp_capabilities(
    cpu_only=True, jax_jit=False,
    exceptions=["cupy"],
    skip_backends=[
        ("dask.array",
         "https://github.com/scipy/scipy/issues/24205")
    ],
    extra_note=_nearest_extra_note,
)
class NearestNDInterpolator(_NDInterpolatorWrapper):
    """Nearest-neighbor interpolator in N > 1 dimensions.

    Parameters
    ----------
    x : (npoints, ndims) 2-D ndarray of floats
        Data point coordinates.
    y : (npoints, ...) N-D ndarray of float or complex
        Data values. The length of `y` along the first axis must be equal to
        the length of `x`.
    rescale : bool, optional
        Rescale points to unit cube before performing interpolation.
        This is useful if some of the input dimensions have
        incommensurable units and differ by many orders of magnitude.

        .. versionadded:: 0.14.0
    tree_options : dict, optional
        Options passed to the underlying ``KDTree``.

        .. versionadded:: 0.17.0

    Methods
    -------
    __call__

    See Also
    --------
    griddata :
        Interpolate unstructured D-D data.
    LinearNDInterpolator :
        Piecewise linear interpolator in N dimensions.
    CloughTocher2DInterpolator :
        Piecewise cubic, C1 smooth, curvature-minimizing interpolator in 2D.
    interpn : Interpolation on a regular grid or rectilinear grid.
    RegularGridInterpolator : Interpolator on a regular or rectilinear grid
                              in arbitrary dimensions (`interpn` wraps this
                              class).

    Notes
    -----
    Uses ``scipy.spatial.KDTree``

    .. note:: For data on a regular grid use `interpn` instead.

    Examples
    --------
    We can interpolate values on a 2D plane:

    >>> from scipy.interpolate import NearestNDInterpolator
    >>> import numpy as np
    >>> import matplotlib.pyplot as plt
    >>> rng = np.random.default_rng()
    >>> x = rng.random(10) - 0.5
    >>> y = rng.random(10) - 0.5
    >>> z = np.hypot(x, y)
    >>> X = np.linspace(min(x), max(x))
    >>> Y = np.linspace(min(y), max(y))
    >>> X, Y = np.meshgrid(X, Y)  # 2D grid for interpolation
    >>> interp = NearestNDInterpolator(list(zip(x, y)), z)
    >>> Z = interp(X, Y)
    >>> plt.pcolormesh(X, Y, Z, shading='auto')
    >>> plt.plot(x, y, "ok", label="input point")
    >>> plt.legend()
    >>> plt.colorbar()
    >>> plt.axis("equal")
    >>> plt.show()
    """

    def __init__(self, x, y, rescale=False, tree_options=None):
        self._set_delegate("NearestNDInterpolator", _NearestNDInterpolator, x, y,
                           rescale=rescale, tree_options=tree_options)

    @property
    def tree(self):
        return self._delegate_to.tree

    def __call__(self, *args, **query_options):
        """
        Evaluate interpolator at given points.

        Parameters
        ----------
        x1, x2, ... xn : array-like of float
            Points where to interpolate data at.
            x1, x2, ... xn can be array-like of float with broadcastable shape.
            or x1 can be array-like of float with shape ``(..., ndim)``
        **query_options
            This allows ``eps``, ``p``, ``distance_upper_bound``, and ``workers``
            being passed to the KDTree's query function to be explicitly set.
            See `scipy.spatial.KDTree.query` for an overview of the different options.

            .. versionadded:: 1.12.0

        """
        return self._call(args, **query_options)


#------------------------------------------------------------------------------
# Piecewise linear and Clough-Tocher interpolation
#------------------------------------------------------------------------------

_simplex_extra_note = (
    """With CuPy, the interpolation is delegated to the class of the same name in
    ``cupyx.scipy.interpolate``, which does not support the ``simplex_tolerance``
    option of ``__call__``. Precomputed Delaunay triangulations are only supported
    with NumPy.

    CuPy's Delaunay triangulations only work in 2D.

    If the object is called on arrays ``xi`` with namespace different from the
    namespace ``xp`` of ``points`` and ``values``, an attempt
    will be made to coerce ``xi`` to the ``xp`` namespace. Mixing namespaces in this
    way is not recommended.

    """
)


@xp_capabilities(
    cpu_only=True, jax_jit=False,
    exceptions=["cupy"],
    skip_backends=[
        ("dask.array",
         "https://github.com/scipy/scipy/issues/24205")
    ],
    extra_note=_simplex_extra_note,
)
class LinearNDInterpolator(_NDInterpolatorWrapper):
    __doc__ = _LinearNDInterpolator.__doc__

    def __init__(self, points, values, fill_value=np.nan, rescale=False):
        self._set_delegate("LinearNDInterpolator", _LinearNDInterpolator,
                           points, values, fill_value=fill_value, rescale=rescale)


@xp_capabilities(
    cpu_only=True, jax_jit=False,
    exceptions=["cupy"],
    skip_backends=[
        ("dask.array",
         "https://github.com/scipy/scipy/issues/24205")
    ],
    extra_note=_simplex_extra_note,
)
class CloughTocher2DInterpolator(_NDInterpolatorWrapper):
    __doc__ = _CloughTocher2DInterpolator.__doc__

    def __init__(self, points, values, fill_value=np.nan,
                 tol=1e-6, maxiter=400, rescale=False):
        self._set_delegate("CloughTocher2DInterpolator", _CloughTocher2DInterpolator,
                           points, values, fill_value=fill_value, tol=tol,
                           maxiter=maxiter, rescale=rescale)

    @property
    def grad(self):
        return self._xp.asarray(self._delegate_to.grad, device=self._device)


#------------------------------------------------------------------------------
# Convenience interface function
#------------------------------------------------------------------------------


@xp_capabilities(
    cpu_only=True, jax_jit=False,
    skip_backends=[
        ("dask.array",
         "https://github.com/scipy/scipy/issues/24205")
    ]
)
def griddata(points, values, xi, method='linear', fill_value=np.nan,
             rescale=False, simplex_tolerance=1.0):
    """
    Convenience function for interpolating unstructured data in multiple dimensions.

    Parameters
    ----------
    points : 2-D ndarray of floats with shape (n, D), or length D tuple of 1-D ndarrays with shape (n,)
        Data point coordinates.
    values : ndarray of float or complex, shape (n,)
        Data values.
    xi : 2-D ndarray of floats with shape (m, D), or length D tuple of ndarrays broadcastable to the same shape
        Points at which to interpolate data.
    method : {'linear', 'nearest', 'cubic'}, optional
        Method of interpolation. One of

        ``nearest``
          return the value at the data point closest to
          the point of interpolation. See `NearestNDInterpolator` for
          more details.

        ``linear``
          tessellate the input point set to N-D
          simplices, and interpolate linearly on each simplex. See
          `LinearNDInterpolator` for more details.

        ``cubic`` (1-D)
          return the value determined from a cubic
          spline.

        ``cubic`` (2-D)
          return the value determined from a
          piecewise cubic, continuously differentiable (C1), and
          approximately curvature-minimizing polynomial surface. See
          `CloughTocher2DInterpolator` for more details.
    fill_value : float, optional
        Value used to fill in for requested points outside of the
        convex hull of the input points. If not provided, then the
        default is ``nan``. This option has no effect for the
        'nearest' method.
    rescale : bool, optional
        Rescale points to unit cube before performing interpolation.
        This is useful if some of the input dimensions have
        incommensurable units and differ by many orders of magnitude.

        .. versionadded:: 0.14.0
    simplex_tolerance : float, optional
        Multiplier for the default tolerance QHull uses to assign
        a simplex to the xi.  Default is 1.0.  Increase if there are
        difficulties assigning points to simplexes; this is most
        reproducible with points exactly on the border of a very
        oblique triangle.  Only relevant for linear and 2-D cubic
        interpolation.

        .. versionadded:: 1.18.0

    Returns
    -------
    ndarray
        Array of interpolated values.

    Raises
    ------
    ValueError
        If simplex_tolerance <= 0

    See Also
    --------
    LinearNDInterpolator :
        Piecewise linear interpolator in N dimensions.
    NearestNDInterpolator :
        Nearest-neighbor interpolator in N dimensions.
    CloughTocher2DInterpolator :
        Piecewise cubic, C1 smooth, curvature-minimizing interpolator in 2D.
    interpn : Interpolation on a regular grid or rectilinear grid.
    RegularGridInterpolator : Interpolator on a regular or rectilinear grid
                              in arbitrary dimensions (`interpn` wraps this
                              class).

    Notes
    -----

    .. versionadded:: 0.9

    .. note:: For data on a regular grid use `interpn` instead.

    For ``method='linear'`` and ``method='cubic'``, the input points are
    tessellated into simplices using a Delaunay triangulation (via Qhull).
    When the input points lie on a rectilinear grid, the Delaunay
    triangulation may not be unique. For example, the four points of a
    rectangle lie on the same circle and can be triangulated using either
    diagonal.

    The choice of diagonal can depend on floating-point rounding and may
    therefore differ across platforms or between SciPy and Qhull versions.
    This can result in slightly different interpolated values for the same
    input data, particularly when the query point is near a configuration
    where the triangulation is ambiguous.

    If the data is defined on a regular grid, consider using
    `RegularGridInterpolator` (or `interpn`) instead. These methods do
    not require a Delaunay triangulation and use the structure of the
    regular grid directly.

    Examples
    --------

    Suppose we want to interpolate the 2-D function

    >>> import numpy as np
    >>> def func(x, y):
    ...     return x*(1-x)*np.cos(4*np.pi*x) * np.sin(4*np.pi*y**2)**2

    on a grid in [0, 1]x[0, 1]

    >>> grid_x, grid_y = np.mgrid[0:1:100j, 0:1:200j]

    but we only know its values at 1000 data points:

    >>> rng = np.random.default_rng()
    >>> points = rng.random((1000, 2))
    >>> values = func(points[:,0], points[:,1])

    This can be done with `griddata` -- below we try out all of the
    interpolation methods:

    >>> from scipy.interpolate import griddata
    >>> grid_z0 = griddata(points, values, (grid_x, grid_y), method='nearest')
    >>> grid_z1 = griddata(points, values, (grid_x, grid_y), method='linear')
    >>> grid_z2 = griddata(points, values, (grid_x, grid_y), method='cubic')

    One can see that the exact result is reproduced by all of the
    methods to some degree, but for this smooth function the piecewise
    cubic interpolant gives the best results:

    >>> import matplotlib.pyplot as plt
    >>> plt.subplot(221)
    >>> plt.imshow(func(grid_x, grid_y).T, extent=(0,1,0,1), origin='lower')
    >>> plt.plot(points[:,0], points[:,1], 'k.', ms=1)
    >>> plt.title('Original')
    >>> plt.subplot(222)
    >>> plt.imshow(grid_z0.T, extent=(0,1,0,1), origin='lower')
    >>> plt.title('Nearest')
    >>> plt.subplot(223)
    >>> plt.imshow(grid_z1.T, extent=(0,1,0,1), origin='lower')
    >>> plt.title('Linear')
    >>> plt.subplot(224)
    >>> plt.imshow(grid_z2.T, extent=(0,1,0,1), origin='lower')
    >>> plt.title('Cubic')
    >>> plt.gcf().set_size_inches(6, 6)
    >>> plt.show()

    """ # numpy/numpydoc#87  # noqa: E501
    if simplex_tolerance <= 0:
        raise ValueError("simplex_tolerance must be positive")

    if isinstance(points, tuple) and len(points) > 1:
        ndim = len(points)
    else:
        shape = np.shape(points[0] if isinstance(points, tuple) else points)
        ndim = shape[-1] if len(shape) > 1 else len(shape)

    if ndim == 1 and method in ('nearest', 'linear', 'cubic'):
        from ._interpolate import interp1d
        if isinstance(points, tuple):
            points, = points
        if isinstance(xi, tuple):
            if len(xi) != 1:
                raise ValueError("invalid number of dimensions in xi")
            xi, = xi
        (points, values, xi), xp, device = enter_numpy_sandwich(points, values, xi)
        points = _ndim_coords_from_arrays(points).ravel()
        # Sort points/values together, necessary as input for interp1d
        idx = np.argsort(points)
        points = points[idx]
        values = values[idx]
        if method == 'nearest':
            fill_value = 'extrapolate'
        ip = interp1d(points, values, kind=method, axis=0, bounds_error=False,
                      fill_value=fill_value)
        return exit_numpy_sandwich(ip(xi), xp, device)
    elif method == 'nearest':
        ip = NearestNDInterpolator(points, values, rescale=rescale)
        return ip(xi)
    elif method == 'linear':
        ip = LinearNDInterpolator(points, values, fill_value=fill_value,
                                  rescale=rescale)
        return ip(xi, simplex_tolerance=simplex_tolerance)
    elif method == 'cubic' and ndim == 2:
        ip = CloughTocher2DInterpolator(points, values, fill_value=fill_value,
                                        rescale=rescale)
        return ip(xi, simplex_tolerance=simplex_tolerance)
    else:
        raise ValueError(
            f"Unknown interpolation method {method!r} for {ndim} dimensional data"
        )

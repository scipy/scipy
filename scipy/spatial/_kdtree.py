# Copyright Anne M. Archibald 2008
# Released under the scipy license
import warnings
import os

import numpy as np
from ._ckdtree import cKDTree, cKDTreeNode
from .distance import minkowski
from scipy._lib._util import get_pickle_state, set_pickle_state
from scipy._lib._array_api import (
    array_namespace, is_cupy, is_numeric_scalar_or_ndarray, is_numpy, np_compat,
    xp_capabilities, xp_promote, xp_result_device
)
from scipy._external import array_api_extra as xpx

from scipy._lib.deprecation import _NoValue

__all__ = ['minkowski_distance_p', 'minkowski_distance',
           'distance_matrix',
           'Rectangle', 'KDTree']


@xp_capabilities(out_of_scope=True)
def minkowski_distance_p(x, y, p=2.0):
    """Compute the pth power of the L**p distance between two arrays.

    For efficiency, this function computes the L**p distance but does
    not extract the pth root. If `p` is 1 or infinity, this is equal to
    the actual L**p distance.

    The last dimensions of `x` and `y` must be the same length.  Any
    other dimensions must be compatible for broadcasting.

    .. deprecated:: 1.18.0
        This function is deprecated in favor of `scipy.spatial.distance.minkowski`
        and will be removed in SciPy 2.1.0.

    Parameters
    ----------
    x : (..., K) array_like
        Input array.
    y : (..., K) array_like
        Input array.
    p : float, 1 <= p <= infinity
        Which Minkowski p-norm to use.

    Returns
    -------
    dist : ndarray
        pth power of the distance between the input arrays.

    Examples
    --------
    >>> from scipy.spatial import minkowski_distance_p
    >>> minkowski_distance_p([[0, 0], [0, 0]], [[1, 1], [0, 1]])
    array([2., 1.])

    """
    msg = ("`minkowski_distance_p` is deprecated in favor of "
           "`scipy.spatial.distance.minkowski` as of SciPy 1.18.0 and will be removed "
           "in SciPy 2.1.0.")
    warnings.warn(msg, DeprecationWarning,
                  skip_file_prefixes=(os.path.dirname(__file__),))
    x = np.asarray(x)
    y = np.asarray(y)

    # Find smallest common datatype with float64 (return type of this
    # function) - addresses #10262.
    # Don't just cast to float64 for complex input case.
    common_datatype = np.promote_types(np.promote_types(x.dtype, y.dtype),
                                       'float64')

    # Make sure x and y are NumPy arrays of correct datatype.
    x = x.astype(common_datatype)
    y = y.astype(common_datatype)

    if p == np.inf:
        return np.amax(np.abs(y-x), axis=-1)
    elif p == 1:
        return np.sum(np.abs(y-x), axis=-1)
    else:
        return np.sum(np.abs(y-x)**p, axis=-1)


@xp_capabilities(out_of_scope=True)
def minkowski_distance(x, y, p=2.0):
    """Compute the L**p distance between two arrays.

    The last dimensions of `x` and `y` must be the same length.  Any
    other dimensions must be compatible for broadcasting.

    .. deprecated:: 1.18.0
        This function is deprecated in favor of `scipy.spatial.distance.minkowski`
        and will be removed in SciPy 2.1.0.

    Parameters
    ----------
    x : (..., K) array_like
        Input array.
    y : (..., K) array_like
        Input array.
    p : float, 1 <= p <= infinity
        Which Minkowski p-norm to use.

    Returns
    -------
    dist : ndarray
        Distance between the input arrays.

    Examples
    --------
    >>> from scipy.spatial import minkowski_distance
    >>> minkowski_distance([[0, 0], [0, 0]], [[1, 1], [0, 1]])
    array([ 1.41421356,  1.        ])

    """
    msg = ("`minkowski_distance` is deprecated in favor of "
           "`scipy.spatial.distance.minkowski` as of SciPy 1.18.0 and will be removed "
           "in SciPy 2.1.0.")
    warnings.warn(msg, DeprecationWarning,
                  skip_file_prefixes=(os.path.dirname(__file__),))
    x = np.asarray(x)
    y = np.asarray(y)
    if p == np.inf or p == 1:
        return minkowski_distance_p(x, y, p)
    else:
        return minkowski_distance_p(x, y, p)**(1./p)


@xp_capabilities()
class Rectangle[T]:
    """Hyperrectangle class.

    Represents a Cartesian product of intervals.

    Parameters
    ----------
    maxes : array_like of shape (m,)
        Upper bounds of the hyperrectangle along each dimension.
    mins : array_like of shape (m,)
        Lower bounds of the hyperrectangle along each dimension.

    Attributes
    ----------
    maxes : ndarray of shape (m,)
        Upper bounds for each dimension.
    mins : ndarray of shape (m,)
        Lower bounds for each dimension.
    m : int
        Dimensionality of the hyperrectangle.

    Notes
    -----
    If any element of `maxes` is smaller than the corresponding element in `mins`, the
    values are swapped automatically.
    """
    def __init__(self, maxes, mins):
        """Construct a hyperrectangle."""
        xp = array_namespace(maxes, mins)
        self._xp = xp
        maxes, mins = xp_promote(maxes, mins, force_floating=True, xp=xp)
        self.maxes = xp.maximum(maxes, mins)
        self.mins = xp.minimum(maxes, mins)
        self.m, = self.maxes.shape

    def __getstate__(self):
        return get_pickle_state(self, exclude=("_xp",))

    def __setstate__(self, state):
        set_pickle_state(self, state)
        self._xp = array_namespace(self.maxes, self.mins)

    def __repr__(self):
        return f"<Rectangle {list(zip(self.mins, self.maxes))}>"

    def volume(self):
        """Compute the total volume of the hyperrectangle.

        Returns
        -------
        vol : float
            Volume of the hyperrectangle.
        """
        xp = self._xp
        return xp.prod(self.maxes - self.mins)

    def split(self, d, split):
        """Produce two hyperrectangles by splitting.

        In general, if you need to compute maximum and minimum
        distances to the children, it can be done more efficiently
        by updating the maximum and minimum distances to the parent.

        Parameters
        ----------
        d : int
            Axis to split hyperrectangle along.
        split : float
            Position along axis `d` to split at.

        Returns
        -------
        less : Rectangle
            Rectangle with `d`-th axis less than `split`.
        greater : Rectangle
            Rectangle with `d`-th axis greater than `split`.
        """
        xp = self._xp
        mid = xpx.at(self.maxes)[d].set(split, copy=True, xp=xp)
        less = Rectangle(self.mins, mid)
        mid = xpx.at(self.mins)[d].set(split, copy=True, xp=xp)
        greater = Rectangle(mid, self.maxes)
        return less, greater

    def min_distance_point(self, x, p=2.0):
        """
        Return the minimum distance between input and points in the
        hyperrectangle.

        Parameters
        ----------
        x : (..., m) array_like
            Input.
        p : float, optional
            Input.

        Returns
        -------
        dist : ndarray
            Minimum distance.
        """
        xp = self._xp
        mins, maxes, x = xp_promote(
            self.mins, self.maxes, x, force_floating=True, xp=xp
        )
        delta = xp.maximum(mins - x, x - maxes)
        delta = xp.clip(delta, 0, None)
        return minkowski(0, delta, p)

    def max_distance_point(self, x, p=2.0):
        """
        Return the maximum distance between input and points in the hyperrectangle.

        Parameters
        ----------
        x : (..., m) array_like
            Input array.
        p : float, optional
            Input.

        Returns
        -------
        dist : ndarray
            Maximum distance.
        """
        xp = self._xp
        mins, maxes, x = xp_promote(
            self.mins, self.maxes, x, force_floating=True, broadcast=True, xp=xp
        )
        delta = xp.maximum(maxes - x, x - mins)
        return minkowski(0, delta, p)

    def min_distance_rectangle(self, other, p=2.0):
        """
        Compute the minimum distance between points in the two hyperrectangles.

        Parameters
        ----------
        other : hyperrectangle
            Input.
        p : float
            Input.

        Returns
        -------
        dist : float
            Minimum distance between the two hyperrectangles.
        """
        xp = self._xp
        mins, maxes, other_mins, other_maxes = xp_promote(
            self.mins, self.maxes, other.mins, other.maxes, force_floating=True, xp=xp
        )
        delta = xp.maximum(mins - other_maxes, other_mins - maxes)
        delta = xp.clip(delta, 0, None)
        return minkowski(0, delta, p)

    def max_distance_rectangle(self, other, p=2.0):
        """
        Compute the maximum distance between points in the two hyperrectangles.

        Parameters
        ----------
        other : hyperrectangle
            Input.
        p : float, optional
            Input.

        Returns
        -------
        dist : float
            Maximum distance between the two hyperrectangles.
        """
        xp = self._xp
        mins, maxes, other_mins, other_maxes = xp_promote(
            self.mins, self.maxes, other.mins, other.maxes, force_floating=True, xp=xp
        )
        delta = xp.maximum(maxes - other_mins, other_maxes - mins)
        return minkowski(0, delta, p)


# `cKDTree` is a Cython extension type, which cannot carry a Python decorator
# in Cython; register its capabilities here instead.
xp_capabilities(out_of_scope=True)(cKDTree)


_kdtree_extra_note = (
    """All array arguments, and both trees in the methods which take another tree,
    must use the same array type as `data`.

    Results which are not regular arrays do not depend on the array type: lists of
    neighbors from ``query_ball_point`` and ``query_ball_tree``, sets from
    ``query_pairs``, and the output of ``sparse_distance_matrix`` are the same as
    for NumPy. The nodes of the ``tree`` attribute also hold NumPy arrays.

    With CuPy, all calculations are delegated to ``cupyx.scipy.spatial.KDTree``,
    which does not support ``count_neighbors``, the ``workers`` argument, and the
    ``leafsize``, ``size`` and ``indices`` attributes. The return types follow CuPy.

    """
)


@xp_capabilities(
    cpu_only=True, jax_jit=False,
    exceptions=["cupy"],
    skip_backends=[
        ("dask.array",
         "https://github.com/scipy/scipy/issues/24205")
    ],
    extra_note=_kdtree_extra_note,
)
class KDTree(cKDTree):
    """
    kd-tree for quick nearest-neighbor lookup.

    This class provides an index into a set of k-dimensional points
    which can be used to rapidly look up the nearest neighbors of any
    point.

    Parameters
    ----------
    data : array_like, shape (n,m)
        The n data points of dimension m to be indexed. This array is
        not copied unless this is necessary to produce a contiguous
        array of doubles. The data are also copied if the kd-tree is built
        with copy_data=True. Concurrently modifying the data while constructing
        a KDTree is not well-defined and may lead to crashes or data
        corruption. If no copy happens, modifying the data *after* creating
        the KDTree may lead to data corruption or incorrect answers when
        searching the tree.
    leafsize : positive int, optional
        The number of points at which the algorithm switches over to
        brute-force.  Default: 10.
    compact_nodes : bool, optional
        If True, the kd-tree is built to shrink the hyperrectangles to
        the actual data range. This usually gives a more compact tree that
        is robust against degenerated input data and gives faster queries
        at the expense of longer build time. Default: True.
    copy_data : bool, optional
        If True the data is always copied to protect the kd-tree against
        data corruption. Default: False.
    balanced_tree : bool, optional
        If True, the median is used to split the hyperrectangles instead of
        the midpoint. This usually gives a more compact tree and
        faster queries at the expense of longer build time. Default: True.
    boxsize : array_like or scalar, optional
        Apply an m-d toroidal topology to the KDTree. The topology is generated
        by :math:`x_i + n_i L_i` where :math:`n_i` are integers and :math:`L_i`
        is the boxsize along i-th dimension. The input data shall be wrapped
        into :math:`[0, L_i)`. A ValueError is raised if any of the data is
        outside of this bound.

    Attributes
    ----------
    data : ndarray, shape (n,m)
        The n data points of dimension m to be indexed. This array is
        not copied unless this is necessary to produce a contiguous
        array of doubles. The data are also copied if the kd-tree is built
        with ``copy_data=True``.
    leafsize : positive int
        The number of points at which the algorithm switches over to
        brute-force.
    m : int
        The dimension of a single data-point.
    n : int
        The number of data points.
    maxes : ndarray, shape (m,)
        The maximum value in each dimension of the n data points.
    mins : ndarray, shape (m,)
        The minimum value in each dimension of the n data points.
    size : int
        The number of nodes in the tree.
    boxsize : None or ndarray, shape (m.)
        If boxsize is passed to the initializer, this will be set to the bounds
        of the periodic box. None if no boxsize is passed.

    Notes
    -----
    The algorithm used is described in [1]_.
    The general idea is that the kd-tree is a binary tree, each of whose
    nodes represents an axis-aligned hyperrectangle. Each node specifies
    an axis and splits the set of points based on whether their coordinate
    along that axis is greater than or less than a particular value.

    During construction, the axis and splitting point are chosen by the
    "sliding midpoint" rule, which ensures that the cells do not all
    become long and thin.

    The tree can be queried for the r closest neighbors of any given point
    (optionally returning only those within some maximum distance of the
    point). It can also be queried, with a substantial gain in efficiency,
    for the r approximate closest neighbors.

    For large dimensions (20 is already large) do not expect this to run
    significantly faster than brute force. High-dimensional nearest-neighbor
    queries are a substantial open problem in computer science.

    References
    ----------
    .. [1] S. Maneewongvatana and D.E. Mount, "Analysis of approximate
           nearest neighbor searching with clustered point sets,"
           Arxiv e-print, 1999, https://arxiv.org/pdf/cs.CG/9901013
    """  # numpydoc ignore=SS02

    class node:
        @staticmethod
        def _create(ckdtree_node=None):
            """Create either an inner or leaf node, wrapping a cKDTreeNode instance"""
            if ckdtree_node is None:
                return KDTree.node(ckdtree_node)
            elif ckdtree_node.split_dim == -1:
                return KDTree.leafnode(ckdtree_node)
            else:
                return KDTree.innernode(ckdtree_node)

        def __init__(self, ckdtree_node=None):
            if ckdtree_node is None:
                ckdtree_node = cKDTreeNode()
            self._node = ckdtree_node

        def __lt__(self, other):
            return id(self) < id(other)

        def __gt__(self, other):
            return id(self) > id(other)

        def __le__(self, other):
            return id(self) <= id(other)

        def __ge__(self, other):
            return id(self) >= id(other)

        def __eq__(self, other):
            return id(self) == id(other)

    class leafnode(node):
        @property
        def idx(self):
            return self._node.indices

        @property
        def children(self):
            return self._node.children

    class innernode(node):
        def __init__(self, ckdtreenode):
            assert isinstance(ckdtreenode, cKDTreeNode)
            super().__init__(ckdtreenode)
            self.less = KDTree.node._create(ckdtreenode.lesser)
            self.greater = KDTree.node._create(ckdtreenode.greater)

        @property
        def split_dim(self):
            return self._node.split_dim

        @property
        def split(self):
            return self._node.split

        @property
        def children(self):
            return self._node.children

    # The defaults are for NumPy, `__init__` overrides them for other array types.
    _xp = np_compat
    _device = None
    _delegate_to = None  # the CuPy implementation, if `data` is a CuPy array

    @property
    def tree(self):
        if self._delegate_to is not None:
            return self._delegate_to.tree

        if not hasattr(self, "_tree"):
            self._tree = KDTree.node._create(super().tree)

        return self._tree

    def __init__(self, data, leafsize=10, compact_nodes=True, copy_data=False,
                 balanced_tree=True, boxsize=None):
        if not (is_numeric_scalar_or_ndarray(data)
                and is_numeric_scalar_or_ndarray(boxsize)):
            xp = array_namespace(data, boxsize)
            if not is_numpy(xp):
                self._xp = xp
                self._device = xp_result_device(data, boxsize)

        if is_cupy(self._xp):
            from cupyx.scipy.spatial import KDTree as cupyx_KDTree
            self._set_delegate(cupyx_KDTree(
                self._asarray_cupy(data), leafsize, compact_nodes, copy_data,
                balanced_tree, boxsize))
            return

        data = np.asarray(data)
        if data.dtype.kind == 'c':
            raise TypeError("KDTree does not work with complex data")
        if boxsize is not None:
            boxsize = np.asarray(boxsize)

        # Note KDTree has different default leafsize from cKDTree
        super().__init__(data, leafsize, compact_nodes, copy_data,
                         balanced_tree, boxsize)

    def _set_delegate(self, delegate):
        # The base class is not used, but its methods are not safe to call if it is
        # not initialized. It reads `n` and `m`, so this has to come first.
        super().__init__(np.empty((0, delegate.m)))
        self._delegate_to = delegate

    def _get_attribute(self, name):
        if self._delegate_to is not None:
            return getattr(self._delegate_to, name)
        value = getattr(super(), name)
        if is_numpy(self._xp) or not isinstance(value, np.ndarray):
            return value
        # Copy: not all array types can be read-only, and changing the data of
        # the tree would corrupt it.
        return self._xp.asarray(value.copy(), device=self._device)

    n = property(lambda self: self._get_attribute("n"))
    m = property(lambda self: self._get_attribute("m"))
    leafsize = property(lambda self: self._get_attribute("leafsize"))
    size = property(lambda self: self._get_attribute("size"))
    data = property(lambda self: self._get_attribute("data"))
    maxes = property(lambda self: self._get_attribute("maxes"))
    mins = property(lambda self: self._get_attribute("mins"))
    indices = property(lambda self: self._get_attribute("indices"))
    boxsize = property(lambda self: self._get_attribute("boxsize"))

    def __getstate__(self):
        if is_numpy(self._xp):
            return super().__getstate__()
        # Modules cannot be pickled, so store an empty array instead of `_xp`.
        marker = self._xp.empty(0, device=self._device)
        if self._delegate_to is not None:
            return {"xp": marker, "delegate_to": self._delegate_to}
        return {"xp": marker, "ckdtree": super().__getstate__()}

    def __setstate__(self, state):
        if isinstance(state, dict):
            self._xp = array_namespace(state["xp"])
            self._device = xp_result_device(state["xp"])
            if "delegate_to" in state:
                self._set_delegate(state["delegate_to"])
                return
            state = state["ckdtree"]
        super().__setstate__(state)

    def _check_namespace(self, *args):
        """Raise if the array type of `args` is not the one of the data."""
        if not (is_numpy(self._xp)
                and all(is_numeric_scalar_or_ndarray(arg) for arg in args)):
            array_namespace(self._xp.empty(0, device=self._device), *args)

    def _check_other(self, other):
        """Raise if the array type of the tree `other` is not the one of `self`."""
        if getattr(other, "_xp", np_compat) is not self._xp:
            raise TypeError("Both trees must be built from the same array type.")

    def _asarray_cupy(self, x):
        xp = self._xp
        x = xp.asarray(x)
        if xp.isdtype(x.dtype, "complex floating"):
            raise TypeError("KDTree does not work with complex data")
        return xp_promote(x, force_floating=True, xp=xp)

    def _from_numpy(self, res, *args):
        """Convert `res` to the array type of the data, on the device of `args`."""
        if is_numpy(self._xp):
            return res
        device = xp_result_device(*args)
        if device is None:
            device = self._device
        # `res` can be a Python scalar, `np.asarray` keeps it in double precision.
        return self._xp.asarray(np.asarray(res), device=device)

    def query(self, x, k=1, eps=0.0, p=2.0, distance_upper_bound=np.inf,
              workers=1):
        r"""Query the kd-tree for nearest neighbors.

        Parameters
        ----------
        x : array_like, last dimension self.m
            An array of points to query.
        k : int or Sequence[int], optional
            Either the number of nearest neighbors to return, or a list of the
            k-th nearest neighbors to return, starting from 1.
        eps : nonnegative float, optional
            Return approximate nearest neighbors; the kth returned value
            is guaranteed to be no further than (1+eps) times the
            distance to the real kth nearest neighbor.
        p : float, 1<=p<=infinity, optional
            Which Minkowski p-norm to use.
            1 is the sum-of-absolute-values distance ("Manhattan" distance).
            2 is the usual Euclidean distance.
            infinity is the maximum-coordinate-difference distance.
            A large, finite p may cause a ValueError if overflow can occur.
        distance_upper_bound : nonnegative float, optional
            Return only neighbors within this distance. This is used to prune
            tree searches, so if you are doing a series of nearest-neighbor
            queries, it may help to supply the distance to the nearest neighbor
            of the most recent point.
        workers : int, optional
            Number of workers to use for parallel processing. If -1 is given
            all CPU threads are used. Default: 1.

            .. versionadded:: 1.6.0

        Returns
        -------
        d : float or array of floats
            The distances to the nearest neighbors.
            If ``x`` has shape ``tuple+(self.m,)``, then ``d`` has shape
            ``tuple+(k,)``.
            When k == 1, the last dimension of the output is squeezed.
            Missing neighbors are indicated with infinite distances.
            Hits are sorted by distance (nearest first).

            .. versionchanged:: 1.9.0
               Previously if ``k=None``, then `d` was an object array of
               shape ``tuple``, containing lists of distances. This behavior
               has been removed, use `query_ball_point` instead.

        i : int or array of integers
            The index of each neighbor in ``self.data``.
            ``i`` is the same shape as d.
            Missing neighbors are indicated with ``self.n``.

        Examples
        --------

        >>> import numpy as np
        >>> from scipy.spatial import KDTree
        >>> x, y = np.mgrid[0:5, 2:8]
        >>> tree = KDTree(np.c_[x.ravel(), y.ravel()])

        To query the nearest neighbours and return squeezed result, use

        >>> dd, ii = tree.query([[0, 0], [2.2, 2.9]], k=1)
        >>> print(dd, ii, sep='\n')
        [2.         0.2236068]
        [ 0 13]

        To query the nearest neighbours and return unsqueezed result, use

        >>> dd, ii = tree.query([[0, 0], [2.2, 2.9]], k=[1])
        >>> print(dd, ii, sep='\n')
        [[2.        ]
         [0.2236068]]
        [[ 0]
         [13]]

        To query the second nearest neighbours and return unsqueezed result,
        use

        >>> dd, ii = tree.query([[0, 0], [2.2, 2.9]], k=[2])
        >>> print(dd, ii, sep='\n')
        [[2.23606798]
         [0.80622577]]
        [[ 6]
         [19]]

        To query the first and second nearest neighbours, use

        >>> dd, ii = tree.query([[0, 0], [2.2, 2.9]], k=2)
        >>> print(dd, ii, sep='\n')
        [[2.         2.23606798]
         [0.2236068  0.80622577]]
        [[ 0  6]
         [13 19]]

        or, be more specific

        >>> dd, ii = tree.query([[0, 0], [2.2, 2.9]], k=[1, 2])
        >>> print(dd, ii, sep='\n')
        [[2.         2.23606798]
         [0.2236068  0.80622577]]
        [[ 0  6]
         [13 19]]

        """
        self._check_namespace(x)
        if k is None:
            raise ValueError("k must be an integer or a sequence of integers")

        if self._delegate_to is not None:
            if workers != 1:
                raise NotImplementedError("`workers` is not supported with CuPy.")
            if np.ndim(k) > 0:
                k = list(k)  # CuPy does not accept other sequences
            return self._delegate_to.query(
                self._asarray_cupy(x), k, eps, p, distance_upper_bound)

        x_np = np.asarray(x)
        if x_np.dtype.kind == 'c':
            raise TypeError("KDTree does not work with complex data")

        d, i = super().query(x_np, k, eps, p, distance_upper_bound, workers)
        if isinstance(i, int):
            i = np.intp(i)
        return self._from_numpy(d, x), self._from_numpy(i, x)

    def query_ball_point(self, x, r, p=2.0, eps=0.0, workers=1,
                         return_sorted=None, return_length=False):
        """Find all points within distance r of point(s) x.

        Parameters
        ----------
        x : array_like, shape tuple + (self.m,)
            The point or points to search for neighbors of.
        r : array_like, float
            The radius of points to return, must broadcast to the length of x.
        p : float, optional
            Which Minkowski p-norm to use.  Should be in the range [1, inf].
            A finite large p may cause a ValueError if overflow can occur.
        eps : nonnegative float, optional
            Approximate search. Branches of the tree are not explored if their
            nearest points are further than ``r / (1 + eps)``, and branches are
            added in bulk if their furthest points are nearer than
            ``r * (1 + eps)``.
        workers : int, optional
            Number of jobs to schedule for parallel processing. If -1 is given
            all processors are used. Default: 1.

            .. versionadded:: 1.6.0
        return_sorted : bool, optional
            Sorts returned indices if True and does not sort them if False. If
            None, does not sort single point queries, but does sort
            multi-point queries which was the behavior before this option
            was added.

            .. versionadded:: 1.6.0
        return_length : bool, optional
            Return the number of points inside the radius instead of a list
            of the indices.

            .. versionadded:: 1.6.0

        Returns
        -------
        results : list or array of lists
            If `x` is a single point, returns a list of the indices of the
            neighbors of `x`. If `x` is an array of points, returns an object
            array of shape tuple containing lists of neighbors.

        Notes
        -----
        If you have many points whose neighbors you want to find, you may save
        substantial amounts of time by putting them in a KDTree and using
        query_ball_tree.

        Examples
        --------
        >>> import numpy as np
        >>> from scipy import spatial
        >>> x, y = np.mgrid[0:5, 0:5]
        >>> points = np.c_[x.ravel(), y.ravel()]
        >>> tree = spatial.KDTree(points)
        >>> sorted(tree.query_ball_point([2, 0], 1))
        [5, 10, 11, 15]

        Query multiple points and plot the results:

        >>> import matplotlib.pyplot as plt
        >>> points = np.asarray(points)
        >>> plt.plot(points[:,0], points[:,1], '.')
        >>> for results in tree.query_ball_point(([2, 0], [3, 3]), 1):
        ...     nearby_points = points[results]
        ...     plt.plot(nearby_points[:,0], nearby_points[:,1], 'o')
        >>> plt.margins(0.1, 0.1)
        >>> plt.show()

        """
        self._check_namespace(x, r)
        if self._delegate_to is not None:
            if workers != 1:
                raise NotImplementedError("`workers` is not supported with CuPy.")
            return self._delegate_to.query_ball_point(
                self._asarray_cupy(x), r, p, eps, return_sorted, return_length)

        x_np = np.asarray(x)
        if x_np.dtype.kind == 'c':
            raise TypeError("KDTree does not work with complex data")
        res = super().query_ball_point(
            x_np, np.asarray(r), p, eps, workers, return_sorted, return_length)
        return self._from_numpy(res, x, r) if return_length else res

    def query_ball_tree(self, other, r, p=2.0, eps=0.0):
        """
        Find all pairs of points between `self` and `other` whose distance is
        at most r.

        Parameters
        ----------
        other : KDTree instance
            The tree containing points to search against.
        r : float
            The maximum distance, has to be positive.
        p : float, optional
            Which Minkowski norm to use.  `p` has to meet the condition
            ``1 <= p <= infinity``.
        eps : float, optional
            Approximate search.  Branches of the tree are not explored
            if their nearest points are further than ``r/(1+eps)``, and
            branches are added in bulk if their furthest points are nearer
            than ``r * (1+eps)``.  `eps` has to be non-negative.

        Returns
        -------
        results : list of lists
            For each element ``self.data[i]`` of this tree, ``results[i]`` is a
            list of the indices of its neighbors in ``other.data``.

        Examples
        --------
        You can search all pairs of points between two kd-trees within a distance:

        >>> import matplotlib.pyplot as plt
        >>> import numpy as np
        >>> from scipy.spatial import KDTree
        >>> rng = np.random.default_rng()
        >>> points1 = rng.random((15, 2))
        >>> points2 = rng.random((15, 2))
        >>> plt.figure(figsize=(6, 6))
        >>> plt.plot(points1[:, 0], points1[:, 1], "xk", markersize=14)
        >>> plt.plot(points2[:, 0], points2[:, 1], "og", markersize=14)
        >>> kd_tree1 = KDTree(points1)
        >>> kd_tree2 = KDTree(points2)
        >>> indexes = kd_tree1.query_ball_tree(kd_tree2, r=0.2)
        >>> for i in range(len(indexes)):
        ...     for j in indexes[i]:
        ...         plt.plot([points1[i, 0], points2[j, 0]],
        ...             [points1[i, 1], points2[j, 1]], "-r")
        >>> plt.show()

        """
        self._check_other(other)
        if self._delegate_to is not None:
            return self._delegate_to.query_ball_tree(other._delegate_to, r, p, eps)
        return super().query_ball_tree(other, r, p, eps)

    def query_pairs(self, r, p=2.0, eps=0.0, output_type='set'):
        """Find all pairs of points in `self` whose distance is at most r.

        Parameters
        ----------
        r : positive float
            The maximum distance.
        p : float, optional
            Which Minkowski norm to use.  `p` has to meet the condition
            ``1 <= p <= infinity``.
        eps : float, optional
            Approximate search.  Branches of the tree are not explored
            if their nearest points are further than ``r/(1+eps)``, and
            branches are added in bulk if their furthest points are nearer
            than ``r * (1+eps)``.  `eps` has to be non-negative.
        output_type : str, optional
            Choose the output container, 'set' or 'ndarray'. Default: 'set'

            .. versionadded:: 1.6.0

        Returns
        -------
        results : set or ndarray
            Set of pairs ``(i,j)``, with ``i < j``, for which the corresponding
            positions are close. If output_type is 'ndarray', an ndarray is
            returned instead of a set.

        Examples
        --------
        You can search all pairs of points in a kd-tree within a distance:

        >>> import matplotlib.pyplot as plt
        >>> import numpy as np
        >>> from scipy.spatial import KDTree
        >>> rng = np.random.default_rng()
        >>> points = rng.random((20, 2))
        >>> plt.figure(figsize=(6, 6))
        >>> plt.plot(points[:, 0], points[:, 1], "xk", markersize=14)
        >>> kd_tree = KDTree(points)
        >>> pairs = kd_tree.query_pairs(r=0.2)
        >>> for (i, j) in pairs:
        ...     plt.plot([points[i, 0], points[j, 0]],
        ...             [points[i, 1], points[j, 1]], "-r")
        >>> plt.show()

        """
        if self._delegate_to is not None:
            return self._delegate_to.query_pairs(r, p, eps, output_type)
        res = super().query_pairs(r, p, eps, output_type)
        return self._from_numpy(res) if output_type == 'ndarray' else res

    def count_neighbors(self, other, r, p=2.0, weights=None, cumulative=True):
        """Count how many nearby pairs can be formed.

        Count the number of pairs ``(x1,x2)`` can be formed, with ``x1`` drawn
        from ``self`` and ``x2`` drawn from ``other``, and where
        ``distance(x1, x2, p) <= r``.

        Data points on ``self`` and ``other`` are optionally weighted by the
        ``weights`` argument. (See below)

        This is adapted from the "two-point correlation" algorithm described by
        Gray and Moore [1]_.  See notes for further discussion.

        Parameters
        ----------
        other : KDTree
            The other tree to draw points from, can be the same tree as self.
        r : float or one-dimensional array of floats
            The radius to produce a count for. Multiple radii are searched with
            a single tree traversal.
            If the count is non-cumulative (``cumulative=False``), ``r``
            defines the edges of the bins, and must be non-decreasing.
        p : float, optional
            1<=p<=infinity.
            Which Minkowski p-norm to use.
            Default 2.0.
            A finite large p may cause a ValueError if overflow can occur.
        weights : tuple, array_like, or None, optional
            If None, the pair-counting is unweighted.
            If given as a tuple, weights[0] is the weights of points in
            ``self``, and weights[1] is the weights of points in ``other``;
            either can be None to indicate the points are unweighted.
            If given as an array_like, weights is the weights of points in
            ``self`` and ``other``. For this to make sense, ``self`` and
            ``other`` must be the same tree. If ``self`` and ``other`` are two
            different trees, a ``ValueError`` is raised.
            Default: None

            .. versionadded:: 1.6.0
        cumulative : bool, optional
            Whether the returned counts are cumulative. When cumulative is set
            to ``False`` the algorithm is optimized to work with a large number
            of bins (>10) specified by ``r``. When ``cumulative`` is set to
            True, the algorithm is optimized to work with a small number of
            ``r``. Default: True

            .. versionadded:: 1.6.0

        Returns
        -------
        result : scalar or 1-D array
            The number of pairs. For unweighted counts, the result is integer.
            For weighted counts, the result is float.
            If cumulative is False, ``result[i]`` contains the counts with
            ``(-inf if i == 0 else r[i-1]) < R <= r[i]``

        Notes
        -----
        Pair-counting is the basic operation used to calculate the two point
        correlation functions from a data set composed of position of objects.

        Two point correlation function measures the clustering of objects and
        is widely used in cosmology to quantify the large scale structure
        in our Universe, but it may be useful for data analysis in other fields
        where self-similar assembly of objects also occur.

        The Landy-Szalay estimator for the two point correlation function of
        ``D`` measures the clustering signal in ``D``. [2]_

        For example, given the position of two sets of objects,

        - objects ``D`` (data) contains the clustering signal, and

        - objects ``R`` (random) that contains no signal,

        .. math::

             \\xi(r) = \\frac{<D, D> - 2 f <D, R> + f^2<R, R>}{f^2<R, R>},

        where the brackets represents counting pairs between two data sets
        in a finite bin around ``r`` (distance), corresponding to setting
        `cumulative=False`, and ``f = float(len(D)) / float(len(R))`` is the
        ratio between number of objects from data and random.

        The algorithm implemented here is loosely based on the dual-tree
        algorithm described in [1]_. We switch between two different
        pair-cumulation scheme depending on the setting of ``cumulative``.
        The computing time of the method we use when for
        ``cumulative == False`` does not scale with the total number of bins.
        The algorithm for ``cumulative == True`` scales linearly with the
        number of bins, though it is slightly faster when only
        1 or 2 bins are used. [5]_.

        As an extension to the naive pair-counting,
        weighted pair-counting counts the product of weights instead
        of number of pairs.
        Weighted pair-counting is used to estimate marked correlation functions
        ([3]_, section 2.2),
        or to properly calculate the average of data per distance bin
        (e.g. [4]_, section 2.1 on redshift).

        .. [1] Gray and Moore,
               "N-body problems in statistical learning",
               Mining the sky, 2000,
               https://arxiv.org/abs/astro-ph/0012333

        .. [2] Landy and Szalay,
               "Bias and variance of angular correlation functions",
               The Astrophysical Journal, 1993,
               http://adsabs.harvard.edu/abs/1993ApJ...412...64L

        .. [3] Sheth, Connolly and Skibba,
               "Marked correlations in galaxy formation models",
               Arxiv e-print, 2005,
               https://arxiv.org/abs/astro-ph/0511773

        .. [4] Hawkins, et al.,
               "The 2dF Galaxy Redshift Survey: correlation functions,
               peculiar velocities and the matter density of the Universe",
               Monthly Notices of the Royal Astronomical Society, 2002,
               http://adsabs.harvard.edu/abs/2003MNRAS.346...78H

        .. [5] https://github.com/scipy/scipy/pull/5647#issuecomment-168474926

        Examples
        --------
        You can count neighbors number between two kd-trees within a distance:

        >>> import numpy as np
        >>> from scipy.spatial import KDTree
        >>> rng = np.random.default_rng()
        >>> points1 = rng.random((5, 2))
        >>> points2 = rng.random((5, 2))
        >>> kd_tree1 = KDTree(points1)
        >>> kd_tree2 = KDTree(points2)
        >>> kd_tree1.count_neighbors(kd_tree2, 0.2)
        1

        This number is same as the total pair number calculated by
        `query_ball_tree`:

        >>> indexes = kd_tree1.query_ball_tree(kd_tree2, r=0.2)
        >>> sum([len(i) for i in indexes])
        1

        """
        self._check_other(other)
        arrays = weights if isinstance(weights, tuple) else (weights,)
        self._check_namespace(r, *arrays)
        if self._delegate_to is not None:
            return self._delegate_to.count_neighbors(
                other._delegate_to, r, p, weights, cumulative)

        if is_numpy(self._xp):
            return super().count_neighbors(other, r, p, weights, cumulative)
        # Copy: the base class needs writable weights, and JAX arrays are read-only.
        arrays = tuple(None if w is None else np.asarray(w).copy() for w in arrays)
        res = super().count_neighbors(
            other, np.asarray(r), p,
            arrays if isinstance(weights, tuple) else arrays[0], cumulative)
        return self._from_numpy(res, r)

    def sparse_distance_matrix(
            self, other, max_distance, p=2.0, output_type=_NoValue):
        """Compute a sparse distance matrix.

        Computes a distance matrix between two KDTrees, leaving as zero
        any distance greater than max_distance.

        Parameters
        ----------
        other : KDTree
            The other `KDTree` to compute distances against.
        max_distance : positive float
            Maximum distance within which neighbors are returned. Distances above this
            value are returned as zero.
        p : float, 1<=p<=infinity
            Which Minkowski p-norm to use.
            A finite large p may cause a ValueError if overflow can occur.
        output_type : str, optional
            Which container to use for output data. Options: ``'dok_array'``,
            ``'coo_array'``, ``'dict'``, or ``'ndarray'``.
            Legacy options ``'dok_matrix'`` and ``'coo_matrix'`` are still available.
            Default: ``'dok_matrix'``.

            .. warning:: dok_matrix and coo_matrix are being replaced.

               All new code using scipy sparse should use sparse array
               types 'dok_array' or 'coo_array'. The default value of
               `output_type` will be deprecated at v2.0 and switch from
               'dok_matrix' to 'dok_array' in v2.2.
               The values 'dok_matrix' and 'coo_matrix' continue
               to work now, but will go away too.

            .. versionadded:: 1.6.0

        Returns
        -------
        result : dok_array, coo_array, dict or ndarray
            Sparse matrix representing the results in "dictionary of keys"
            format. If a dict is returned the keys are ``(i,j)`` tuples of indices.
            If output_type is ``'ndarray'`` a record array with fields ``'i'``, ``'j'``,
            and ``'v'`` is returned,

        Examples
        --------
        You can compute a sparse distance matrix between two kd-trees:

        >>> import numpy as np
        >>> from scipy.spatial import KDTree
        >>> rng = np.random.default_rng()
        >>> points1 = rng.random((5, 2))
        >>> points2 = rng.random((5, 2))
        >>> kdtree1 = KDTree(points1)
        >>> kdtree2 = KDTree(points2)
        >>> sdm = kdtree1.sparse_distance_matrix(kdtree2, 0.3, output_type="dok_array")
        >>> sdm.toarray()
        array([[0.        , 0.        , 0.12295571, 0.        , 0.        ],
           [0.        , 0.        , 0.        , 0.        , 0.        ],
           [0.28942611, 0.        , 0.        , 0.2333084 , 0.        ],
           [0.        , 0.        , 0.        , 0.        , 0.        ],
           [0.24617575, 0.29571802, 0.26836782, 0.        , 0.        ]])

        You can check distances above the `max_distance` are zeros:

        >>> from scipy.spatial.distance import cdist
        >>> cdist(points1, points2)
        array([[0.56906522, 0.39923701, 0.12295571, 0.8658745 , 0.79428925],
           [0.37327919, 0.7225693 , 0.87665969, 0.32580855, 0.75679479],
           [0.28942611, 0.30088013, 0.6395831 , 0.2333084 , 0.33630734],
           [0.31994999, 0.72658602, 0.71124834, 0.55396483, 0.90785663],
           [0.24617575, 0.29571802, 0.26836782, 0.57714465, 0.6473269 ]])

        """
        def_msg = """The default value for `output_type` will become `dok_array` in v2.2
             That means the default return type will become a sparse array.
             Unless you use * instead of @, ** for matrix power, or you depend
             on 2D shapes from e.g. `A.sum(axis=0)` it may not matter to you.
             See the spmatrix to sparray migration guide for details.
             https://docs.scipy.org/doc/scipy/reference/sparse.migration_to_sparray.html
             To silence this message, set `output_type="dok_array"`.
             """
        dok_msg = """The keyword output_type="dok_matrix" will not be supported in v2.2
             The intended replacement is output_type="dok_array".
             Unless you use * instead of @, ** for matrix power, or you depend
             on 2D shapes from e.g. `A.sum(axis=0)` it may not matter to you.
             See the spmatrix to sparray migration guide for details.
             https://docs.scipy.org/doc/scipy/reference/sparse.migration_to_sparray.html
             To silence this message, set to "dok_array" and, if needed, wrap the
             return in dok_matrix().
             """
        coo_msg = """The keyword output_type="coo_matrix" will not be supported in v2.2
             The intended replacement is output_type="coo_array".
             Unless you use * instead of @, ** for matrix power, or you depend
             on 2D shapes from e.g. `A.sum(axis=0)` it may not matter to you.
             See the spmatrix to sparray migration guide for details.
             https://docs.scipy.org/doc/scipy/reference/sparse.migration_to_sparray.html
             To silence this message, set to "coo_array" and, if needed, wrap the
             return in coo_matrix().
             """
        self._check_other(other)
        if self._delegate_to is not None:
            # CuPy has its own default, and its own set of output types
            kwargs = {} if output_type is _NoValue else {"output_type": output_type}
            return self._delegate_to.sparse_distance_matrix(
                other._delegate_to, max_distance, p, **kwargs)

        prefixes = (os.path.dirname(__file__),)
        if output_type == _NoValue:
            warnings.warn(def_msg, DeprecationWarning, skip_file_prefixes=prefixes)
            warnings.warn(dok_msg, DeprecationWarning, skip_file_prefixes=prefixes)
            output_type = "caught_dok_matrix"
        elif output_type == "dok_matrix":
            warnings.warn(dok_msg, DeprecationWarning, skip_file_prefixes=prefixes)
            output_type = "caught_dok_matrix"
        elif output_type == "coo_matrix":
            warnings.warn(coo_msg, DeprecationWarning, skip_file_prefixes=prefixes)
            output_type = "caught_coo_matrix"
        return super().sparse_distance_matrix(other, max_distance, p, output_type)


@xp_capabilities(out_of_scope=True)
def distance_matrix(x, y, p=2.0, threshold=1000000):
    """Compute the distance matrix.

    Returns the matrix of all pair-wise distances.

    .. deprecated:: 1.18.0
        This function is deprecated in favor of `scipy.spatial.distance.cdist`
        and will be removed in SciPy 2.1.0.

    Parameters
    ----------
    x : (M, K) array_like
        Matrix of M vectors in K dimensions.
    y : (N, K) array_like
        Matrix of N vectors in K dimensions.
    p : float, 1 <= p <= infinity
        Which Minkowski p-norm to use.
    threshold : positive int
        If ``M * N * K`` > `threshold`, algorithm uses a Python loop instead
        of large temporary arrays.

    Returns
    -------
    result : (M, N) ndarray
        Matrix containing the distance from every vector in `x` to every vector
        in `y`.

    Examples
    --------
    >>> from scipy.spatial import distance_matrix
    >>> distance_matrix([[0,0],[0,1]], [[1,0],[1,1]])
    array([[ 1.        ,  1.41421356],
           [ 1.41421356,  1.        ]])

    """
    msg = ("`distance_matrix` is deprecated in favor of "
           "`scipy.spatial.distance.cdist` as of SciPy 1.18.0 and will be removed "
           "in SciPy 2.1.0.")
    warnings.warn(msg, DeprecationWarning,
                  skip_file_prefixes=(os.path.dirname(__file__),))
    x = np.asarray(x)
    m, k = x.shape
    y = np.asarray(y)
    n, kk = y.shape

    if k != kk:
        raise ValueError(f"x contains {k}-dimensional vectors but y contains "
                         f"{kk}-dimensional vectors")

    if m*n*k <= threshold:
        return minkowski_distance(x[:,np.newaxis,:],y[np.newaxis,:,:],p)
    else:
        result = np.empty((m,n),dtype=float)  # FIXME: figure out the best dtype
        if m < n:
            for i in range(m):
                result[i,:] = minkowski_distance(x[i],y,p)
        else:
            for j in range(n):
                result[:,j] = minkowski_distance(x,y[j],p)
        return result

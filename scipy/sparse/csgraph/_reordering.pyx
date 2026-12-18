# Author: Paul Nation  -- <nonhermitian@gmail.com>
# Original Source: QuTiP: Quantum Toolbox in Python (qutip.org)
# License: New BSD, (C) 2014

import numpy as np
cimport numpy as np
cimport cython
from warnings import warn
from scipy.sparse import csr_array, issparse, SparseEfficiencyWarning
from scipy.sparse._sputils import convert_pydata_sparse_to_scipy
from scipy.sparse.csgraph import maximum_bipartite_matching

np.import_array()

include 'parameters.pxi'

def reverse_cuthill_mckee(graph, symmetric_mode=False):
    """
    reverse_cuthill_mckee(graph, symmetric_mode=False)

    Returns the permutation array that orders a sparse CSR or CSC matrix
    in Reverse-Cuthill McKee ordering.

    It is assumed by default, ``symmetric_mode=False``, that the input matrix
    is not symmetric and works on the matrix ``A+A.T``. If you are
    guaranteed that the matrix is symmetric in structure (values of matrix
    elements do not matter) then set ``symmetric_mode=True``.

    Parameters
    ----------
    graph : sparse array or matrix
        Input sparse in CSC or CSR sparse array or matrix format.
    symmetric_mode : bool, optional
        Is input matrix guaranteed to be symmetric.

    Returns
    -------
    perm : ndarray
        Array of permuted row and column indices.

    Notes
    -----
    .. versionadded:: 0.15.0

    References
    ----------
    E. Cuthill and J. McKee, "Reducing the Bandwidth of Sparse Symmetric Matrices",
    ACM '69 Proceedings of the 1969 24th national conference, (1969).

    Examples
    --------
    >>> from scipy.sparse import csr_array
    >>> from scipy.sparse.csgraph import reverse_cuthill_mckee

    >>> graph = [
    ... [0, 1, 2, 0],
    ... [0, 0, 0, 1],
    ... [2, 0, 0, 3],
    ... [0, 0, 0, 0]
    ... ]
    >>> graph = csr_array(graph)
    >>> print(graph)
    <Compressed Sparse Row sparse array of dtype 'int64'
        with 5 stored elements and shape (4, 4)>
        Coords	Values
        (0, 1)	1
        (0, 2)	2
        (1, 3)	1
        (2, 0)	2
        (2, 3)	3

    >>> reverse_cuthill_mckee(graph)
    array([3, 2, 1, 0], dtype=int32)

    """
    graph = convert_pydata_sparse_to_scipy(graph)
    if not issparse(graph):
        raise TypeError("Input graph must be sparse")
    if graph.format not in ("csc", "csr"):
        raise TypeError('Input must be in CSC or CSR sparse format.')
    nrows = graph.shape[0]
    if not symmetric_mode:
        graph = graph+graph.transpose()
    # For sparse graphs the linear scan is cheap. On denser graphs,
    # try a direct diagonal probe before checking index sortedness.
    dense_graph = graph if graph.nnz > 16 * nrows else None
    return _reverse_cuthill_mckee(graph.indices, graph.indptr, nrows,
                                 dense_graph)


@cython.wraparound(False)
cdef _node_degrees(
        np.ndarray[int32_or_int64, ndim=1, mode="c"] ind,
        np.ndarray[int32_or_int64, ndim=1, mode="c"] ptr,
        np.npy_intp num_rows, object dense_graph):
    """
    Find the degree of each node (matrix row) in a graph represented
    by a sparse CSR or CSC matrix.
    """
    cdef np.npy_intp ii, jj, lo, hi, mid, end, offset
    cdef np.ndarray[int32_or_int64, ndim=1, mode="c"] degree = np.empty(num_rows, dtype=ind.dtype)

    cdef int sorted_indices = -1

    if dense_graph is None:
        for ii in range(num_rows):
            degree[ii] = ptr[ii + 1] - ptr[ii]
            for jj in range(ptr[ii], ptr[ii + 1]):
                if ind[jj] == ii:
                    degree[ii] += 1
                    break
        return degree

    for ii in range(num_rows):
        lo = ptr[ii]
        end = ptr[ii + 1]
        degree[ii] = end - lo
        if end - lo > 16:
            # A successful probe proves the diagonal exists even when
            # indices are unsorted. Delay checking sortedness until a miss.
            offset = ii - ind[lo]
            if 0 <= offset < end - lo and ind[lo + offset] == ii:
                degree[ii] += 1
                continue

            if sorted_indices < 0:
                sorted_indices = dense_graph.has_sorted_indices
            if sorted_indices:
                if ind[lo] <= ii <= ind[end - 1]:
                    hi = end
                    while lo < hi:
                        mid = lo + (hi - lo) // 2
                        if ind[mid] < ii:
                            lo = mid + 1
                        else:
                            hi = mid
                    if lo < end and ind[lo] == ii:
                        degree[ii] += 1
                continue

        for jj in range(lo, end):
            if ind[jj] == ii:
                degree[ii] += 1
                break
    return degree


@cython.wraparound(False)
def _reverse_cuthill_mckee(np.ndarray[int32_or_int64, ndim=1, mode="c"] ind,
        np.ndarray[int32_or_int64, ndim=1, mode="c"] ptr,
        np.npy_intp num_rows, object dense_graph=None):
    """
    Reverse Cuthill-McKee ordering of a sparse symmetric CSR or CSC matrix.
    We follow the original Cuthill-McKee paper and always start the routine
    at a node of lowest degree for each connected component.
    """
    cdef np.npy_intp N = 0, head = 0, first, zz = 0, jj, kk, ll
    cdef np.npy_intp d, lo, hi, prev, total, pos, count, width, k
    cdef np.npy_intp count_capacity = 0, scratch_capacity = 0
    cdef np.ndarray[int32_or_int64, ndim=1, mode="c"] order = np.empty(num_rows, dtype=ind.dtype)
    cdef np.ndarray[int32_or_int64, ndim=1, mode="c"] degree = _node_degrees(ind, ptr, num_rows, dense_graph)
    cdef np.ndarray[np.npy_intp, ndim=1, mode="c"] inds = None
    cdef np.npy_intp[::1] counts = None
    cdef int32_or_int64[::1] scratch = None
    cdef bint sorted_degrees
    cdef int32_or_int64 i, j, seed = 0, minimum
    cdef bint unique = False

    # A unique minimum-degree vertex is the first seed of any sort.
    # Defer sorting until it becomes necessary for another component.
    if num_rows >= 4096:
        seed = np.argmin(degree)
        minimum = degree[seed]
        unique = True
        for kk in range(num_rows):
            if kk != seed and degree[kk] == minimum:
                unique = False
                break
    if not unique:
        inds = np.argsort(degree)

    # Complementing a degree marks a vertex as visited without losing
    # its degree. Preserve NumPy's original seed order for degree ties.
    while zz < num_rows:
        if inds is not None:
            seed = inds[zz]
            zz += 1
        if degree[seed] < 0:
            continue
        degree[seed] = ~degree[seed]
        order[N] = seed
        N += 1

        while head < N and N < num_rows:
            i = order[head]
            head += 1
            first = N
            for jj in range(ptr[i], ptr[i + 1]):
                j = ind[jj]
                if degree[j] >= 0:
                    degree[j] = ~degree[j]
                    order[N] = j
                    N += 1

            if N - first <= 16:
                # Insertion sort is efficient for small neighborhoods.
                for kk in range(first + 1, N):
                    j = order[kk]
                    d = ~degree[j]
                    ll = kk
                    while ll > first and d < ~degree[order[ll - 1]]:
                        order[ll] = order[ll - 1]
                        ll -= 1
                    order[ll] = j
                continue

            lo = hi = prev = ~degree[order[first]]
            sorted_degrees = True
            for kk in range(first + 1, N):
                d = ~degree[order[kk]]
                if d < lo:
                    lo = d
                if d > hi:
                    hi = d
                if d < prev:
                    sorted_degrees = False
                prev = d
            if sorted_degrees:
                continue

            # Stable counting sort over the local degree range. Each
            # vertex enters exactly one neighborhood, so the sum of
            # these ranges is bounded by the sum of all vertex degrees.
            width = hi - lo + 1
            k = N - first
            if width // k > 16:
                order[first:N] = order[first:N][np.argsort(
                    ~degree[order[first:N]], kind="stable")]
                continue
            if width > count_capacity:
                count_capacity = max(width, 2 * count_capacity)
                counts = np.empty(count_capacity, dtype=np.intp)
            if k > scratch_capacity:
                scratch_capacity = max(k, 2 * scratch_capacity)
                scratch = np.empty(scratch_capacity, dtype=ind.dtype)

            for d in range(width):
                counts[d] = 0
            for kk in range(first, N):
                counts[(~degree[order[kk]]) - lo] += 1
            total = 0
            for d in range(width):
                count = counts[d]
                counts[d] = total
                total += count
            for kk in range(first, N):
                j = order[kk]
                d = (~degree[j]) - lo
                pos = counts[d]
                scratch[pos] = j
                counts[d] = pos + 1
            for kk in range(N - first):
                order[first + kk] = scratch[kk]

        if N == num_rows:
            break
        if inds is None:
            # Restore degrees before sorting so ties behave exactly as
            # in the eager seed sort, then restore the visited marks.
            for kk in range(N):
                j = order[kk]
                degree[j] = ~degree[j]
            inds = np.argsort(degree)
            for kk in range(N):
                j = order[kk]
                degree[j] = ~degree[j]
    return order[::-1]


def structural_rank(graph):
    """
    structural_rank(graph)

    Compute the structural rank of a graph (matrix) with a given
    sparsity pattern.

    The structural rank of a matrix is the number of entries in the maximum
    transversal of the corresponding bipartite graph, and is an upper bound
    on the numerical rank of the matrix. A graph has full structural rank
    if it is possible to permute the elements to make the diagonal zero-free.

    .. versionadded:: 0.19.0

    Parameters
    ----------
    graph : sparse array or matrix
        Input sparse array.

    Returns
    -------
    rank : int
        The structural rank of the sparse graph.

    References
    ----------
    .. [1] I. S. Duff, "Computing the Structural Index", SIAM J. Alg. Disc.
            Meth., Vol. 7, 594 (1986).

    .. [2] http://www.cise.ufl.edu/research/sparse/matrices/legend.html

    Examples
    --------
    >>> from scipy.sparse import csr_array
    >>> from scipy.sparse.csgraph import structural_rank

    >>> graph = [
    ... [0, 1, 2, 0],
    ... [1, 0, 0, 1],
    ... [2, 0, 0, 3],
    ... [0, 1, 3, 0]
    ... ]
    >>> graph = csr_array(graph)
    >>> print(graph)
    <Compressed Sparse Row sparse array of dtype 'int64'
        with 8 stored elements and shape (4, 4)>
        Coords	Values
        (0, 1)	1
        (0, 2)	2
        (1, 0)	1
        (1, 3)	1
        (2, 0)	2
        (2, 3)	3
        (3, 1)	1
        (3, 2)	3

    >>> structural_rank(graph)
    4

    """
    graph = convert_pydata_sparse_to_scipy(graph)
    if not issparse(graph):
        raise TypeError('Input must be sparse')
    if graph.format != "csr":
        if graph.format not in ("csc", "coo"):
            warn('Input matrix should be in CSC, CSR, or COO matrix format',
                    SparseEfficiencyWarning)
        graph = csr_array(graph)
    # If A is a tall matrix, then transpose.
    if graph.shape[0] > graph.shape[1]:
        graph = graph.T.tocsr()
    rank = np.sum(maximum_bipartite_matching(graph) >= 0)
    return rank

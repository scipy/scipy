# cython: profile=False
# cython: linetrace=False

# Code adapted from github.com/adrianveres/Polo, licensed:
#
# The MIT License (MIT)
# Copyright (c) 2016 Adrian Veres
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

import numpy as np
cimport numpy as np
cimport cython
from libc.math cimport INFINITY
from libc.stdlib cimport malloc, free

from scipy.spatial.distance import squareform, is_valid_y, is_valid_dm

np.import_array()

@cython.profile(False)
@cython.boundscheck(False)
@cython.wraparound(False)
cdef inline void dual_swap(double* darr, int* iarr,
                           int i1, int i2) noexcept:
    """
    [Taken from Scikit-learn.]

    swap the values at index i1 and i2 of both darr and iarr"""
    cdef double dtmp = darr[i1]
    darr[i1] = darr[i2]
    darr[i2] = dtmp

    cdef int itmp = iarr[i1]
    iarr[i1] = iarr[i2]
    iarr[i2] = itmp


@cython.profile(False)
@cython.boundscheck(False)
@cython.wraparound(False)
cdef int _simultaneous_sort(double* dist, int* idx,
                            int size) except -1:
    """
    [Taken from Scikit-learn.]


    Perform a recursive quicksort on the dist array, simultaneously
    performing the same swaps on the idx array.  The equivalent in
    numpy (though quite a bit slower) is
    def simultaneous_sort(dist, idx):
        i = np.argsort(dist)
        return dist[i], idx[i]
    """
    cdef int pivot_idx, i, store_idx
    cdef double pivot_val

    # in the small-array case, do things efficiently
    if size <= 1:
        pass
    elif size == 2:
        if dist[0] > dist[1]:
            dual_swap(dist, idx, 0, 1)
    elif size == 3:
        if dist[0] > dist[1]:
            dual_swap(dist, idx, 0, 1)
        if dist[1] > dist[2]:
            dual_swap(dist, idx, 1, 2)
            if dist[0] > dist[1]:
                dual_swap(dist, idx, 0, 1)
    else:
        # Determine the pivot using the median-of-three rule.
        # The smallest of the three is moved to the beginning of the array,
        # the middle (the pivot value) is moved to the end, and the largest
        # is moved to the pivot index.
        pivot_idx = size // 2
        if dist[0] > dist[size - 1]:
            dual_swap(dist, idx, 0, size - 1)
        if dist[size - 1] > dist[pivot_idx]:
            dual_swap(dist, idx, size - 1, pivot_idx)
            if dist[0] > dist[size - 1]:
                dual_swap(dist, idx, 0, size - 1)
        pivot_val = dist[size - 1]

        # partition indices about pivot.  At the end of this operation,
        # pivot_idx will contain the pivot value, everything to the left
        # will be smaller, and everything to the right will be larger.
        store_idx = 0
        for i in range(size - 1):
            if dist[i] < pivot_val:
                dual_swap(dist, idx, i, store_idx)
                store_idx += 1
        dual_swap(dist, idx, store_idx, size - 1)
        pivot_idx = store_idx

        # recursively sort each side of the pivot
        if pivot_idx > 1:
            _simultaneous_sort(dist, idx, pivot_idx)
        if pivot_idx + 2 < size:
            _simultaneous_sort(dist + pivot_idx + 1,
                               idx + pivot_idx + 1,
                               size - pivot_idx - 1)
    return 0


cdef inline void _sort_M_slice(double[:, ::1] M,
                               double* vals, int* idx,
                               int start, int stop, int row) noexcept:
    """Sort a copy of M[row, start:stop] together with its column indices."""
    cdef int i
    for i in range(stop - start):
        vals[i] = M[row, start + i]
        idx[i] = start + i
    _simultaneous_sort(vals, idx, stop - start)


@cython.boundscheck(False)
@cython.wraparound(False)
cdef int[:] identify_swaps(int[:, ::1] sorted_Z,
                           double[:, ::1] sorted_D,
                           int[:, ::1] cluster_ranges):
    """
    Implements the Optimal Leaf Ordering algorithm described in
    "Fast Optimal leaf ordering for hierarchical clustering"
        Ziv Bar-Joseph, David K. Gifford, Tommi S. Jaakkola
        Bioinformatics, 2001, :doi:`10.1093/bioinformatics/17.suppl_1.S22`

    `sorted_Z` : Linkage list, with 'height' column removed.

    """
    cdef int n_points = len(sorted_Z) + 1

    cdef:
        # M[u, w] is the minimum cost for endpoints u and w.
        double[:, ::1] M = np.zeros((n_points, n_points), dtype=np.float64)
        # Reversing the order reverses the join (m, k), so both endpoints
        # fit in one matrix, m at [u, w] and k at [w, u].
        int[:, ::1] join = np.empty((n_points, n_points), dtype=np.intc)
        int[:, ::1] endpoints = np.empty((2 * n_points - 1, 2), dtype=np.intc)
        int[:] must_swap = np.zeros(len(sorted_Z), dtype=np.intc)

        int i, v_l, v_r, root, split
        int best_m, best_k

        int u_clusters[2]
        int m_clusters[2]
        int w_clusters[2]
        int k_clusters[2]
        int total_u_clusters, total_w_clusters

        int u, w, m, k
        int u_min, u_max, m_min, m_max, w_min, w_max, k_min, k_max
        int swap_L, swap_R

        double* m_vals
        int* m_idx
        double* k_vals
        int* k_idx
        int mi, ki

        double min_km_dist
        double cur_min_M, current_M

    for i in range(len(sorted_Z)):
        # Process node V = n_points + i after both of its children.
        #
        #                V
        #              /   \
        #           --       --
        #          /            \
        #        V_l            V_r
        #       /   \          /   \
        #     V_l1  V_l2     V_r1  V_r2
        #     (u)   (m)      (k)   (w)
        #
        # For each pair of outer endpoints (u, w), minimize
        #     M[u, m] + M[k, w] + D[m, k]
        # over the inner endpoints (m, k). Unless a child is a singleton,
        # its two endpoints must be in opposite grandchildren of V.
        # Only the root is free to choose both outer endpoints.

        v_l = sorted_Z[i, 0]
        v_r = sorted_Z[i, 1]

        if v_l < n_points:
            # V_l is a singleton, so U = M = V_L.
            total_u_clusters = 1

            # This could be handled more efficiently, but in practice the code
            # would get longer for no speed gain.
            u_clusters[0] = v_l
            m_clusters[0] = v_l

        else:
            total_u_clusters = 2

            # First look for U from V_LL and M from V_LR
            u_clusters[0] = sorted_Z[v_l - n_points, 0]
            m_clusters[0] = sorted_Z[v_l - n_points, 1]

            # Then look for U from V_LR and M from V_LL
            u_clusters[1] = sorted_Z[v_l - n_points, 1]
            m_clusters[1] = sorted_Z[v_l - n_points, 0]

        if v_r < n_points:
            total_w_clusters = 1
            # V_r is a singleton, so W = K = V_R.
            w_clusters[0] = v_r
            k_clusters[0] = v_r

        else:
            total_w_clusters = 2

            # Pair W from V_RR with K from V_RL, and vice versa.
            w_clusters[0] = sorted_Z[v_r - n_points, 1]
            w_clusters[1] = sorted_Z[v_r - n_points, 0]

            k_clusters[0] = sorted_Z[v_r - n_points, 0]
            k_clusters[1] = sorted_Z[v_r - n_points, 1]

        for swap_L in range(total_u_clusters):
            for swap_R in range(total_w_clusters):
                # Get bounds for the clusters from which we'll sample u, m, w, k
                u_min = cluster_ranges[u_clusters[swap_L], 0]
                u_max = cluster_ranges[u_clusters[swap_L], 1]
                m_min = cluster_ranges[m_clusters[swap_L], 0]
                m_max = cluster_ranges[m_clusters[swap_L], 1]
                w_min = cluster_ranges[w_clusters[swap_R], 0]
                w_max = cluster_ranges[w_clusters[swap_R], 1]
                k_min = cluster_ranges[k_clusters[swap_R], 0]
                k_max = cluster_ranges[k_clusters[swap_R], 1]

                # Find the minimum of D[m, k] for the appropriate sets {m}, {k}.
                # This is C[{m}, {k}] in the paper's notation.
                min_km_dist = INFINITY
                for m in range(m_min, m_max):
                    for k in range(k_min, k_max):
                        if sorted_D[m, k] < min_km_dist:
                            min_km_dist = sorted_D[m, k]

                m_vals = <double*>malloc(sizeof(double) * (m_max - m_min))
                m_idx = <int*>malloc(sizeof(int) * (m_max - m_min))
                k_vals = <double*>malloc(sizeof(double) * (k_max - k_min))
                k_idx = <int*>malloc(sizeof(int) * (k_max - k_min))
                if not m_vals or not m_idx or not k_vals or not k_idx:
                    free(m_vals)
                    free(m_idx)
                    free(k_vals)
                    free(k_idx)
                    raise MemoryError("failed to allocate memory in identify_swaps().")

                for u in range(u_min, u_max):
                    # Sort the values of M[u, {m}]
                    _sort_M_slice(M, m_vals, m_idx, m_min, m_max, u)

                    for w in range(w_min, w_max):
                        # Sort the values of M[w, {k}]
                        _sort_M_slice(M, k_vals, k_idx, k_min, k_max, w)

                        # Start with a valid join even if the cost overflows.
                        best_m = m_idx[0]
                        best_k = k_idx[0]
                        cur_min_M = m_vals[0] + k_vals[0] + sorted_D[best_m, best_k]

                        for mi in range(0, m_max - m_min):
                            m = m_idx[mi]

                            if (m_vals[mi] + k_vals[0] + min_km_dist
                                    >= cur_min_M):
                                # Terminate the outer loop early, there will not
                                # be a better 'k' in the current k list.
                                break
                            for ki in range(0, k_max - k_min):
                                k = k_idx[ki]

                                if m_vals[mi] + k_vals[ki] + min_km_dist >= cur_min_M:
                                    # Terminate the inner loop early
                                    break

                                current_M = m_vals[mi] + k_vals[ki] + sorted_D[m, k]
                                if current_M < cur_min_M:
                                    # We found a better m, k than previously.
                                    cur_min_M = current_M
                                    best_m = m
                                    best_k = k

                        # For the chosen (u, w), record the resulting minimal
                        # M[u, w] = M[u, m] + M[k, w] + D[m, k]
                        M[u, w] = cur_min_M
                        M[w, u] = cur_min_M
                        join[u, w] = best_m
                        join[w, u] = best_k

                free(m_vals)
                free(m_idx)
                free(k_vals)
                free(k_idx)

    # Select the best root endpoints, keeping the root's original orientation.
    root = 2 * n_points - 2
    split = cluster_ranges[sorted_Z[n_points - 2, 1], 0]
    endpoints[root, 0] = 0
    endpoints[root, 1] = split
    cur_min_M = M[0, split]
    for u in range(split):
        for w in range(split, n_points):
            if M[u, w] < cur_min_M:
                cur_min_M = M[u, w]
                endpoints[root, 0] = u
                endpoints[root, 1] = w

    # No ordering has a representable cost. Retry with scaled distances.
    if cur_min_M == INFINITY:
        return None

    # Visit parents before children. The parent fixes each child's endpoints,
    # even if a different pair would be cheaper in isolation.
    for i in range(n_points - 2, -1, -1):
        u = endpoints[n_points + i, 0]
        w = endpoints[n_points + i, 1]
        v_l = sorted_Z[i, 0]
        v_r = sorted_Z[i, 1]
        # Leaves are numbered in the original traversal order.
        if u > w:
            must_swap[i] = 1
            v_l, v_r = v_r, v_l
        endpoints[v_l, 0] = u
        endpoints[v_l, 1] = join[u, w]
        endpoints[v_r, 0] = join[w, u]
        endpoints[v_r, 1] = w

    return must_swap


def optimal_leaf_ordering(Z, D):
    """
    Compute the optimal leaf order for Z (according to D) and return an
    optimally sorted Z.

    We start by sorting and relabelling Z and D according to the current leaf
    order in Z.

    This is because when everything is sorted each cluster (including
    singletons) can be defined by its range over (0...n_points).

    This is used extensively to loop efficiently over the various arrays in the
    algorithm.

    """
    # Import here to avoid import cycles
    from scipy.cluster.hierarchy import leaves_list, is_valid_linkage

    is_valid_linkage(Z, throw=True, name='Z')

    if is_valid_y(D):
        sorted_D = squareform(D)
    elif is_valid_dm(D):
        sorted_D = D
    else:
        raise("Not a valid distance matrix (neither condensed nor square form)")

    n_points = Z.shape[0] + 1
    n_clusters = 2*n_points - 1

    # Get the current linear ordering
    sorted_leaves = leaves_list(Z)

    # Create map from original order to sorted order.
    original_order_to_sorted_order = {orig_i: sorted_i for sorted_i, orig_i
                                      in enumerate(sorted_leaves)}


    # Re-write linkage map so it refers to sorted positions, rather than input
    # positions. Remove the 'height' column so we can cast the whole thing as
    # integer and simplify passing to C function above.
    sorted_Z = []
    for (v_l, v_r, _, v_size) in Z:
        if v_l < n_points:
            v_l = original_order_to_sorted_order[int(v_l)]
        if v_r < n_points:
            v_r = original_order_to_sorted_order[int(v_r)]

        sorted_Z.append([v_l, v_r, v_size])
    sorted_Z = np.array(sorted_Z, dtype=np.int32)

    # Sort distance matrix D by the leaf order
    sorted_D = sorted_D[sorted_leaves, :]
    sorted_D = sorted_D[:, sorted_leaves].copy(order='C')

    # Defines the range of each cluster over (0... n_points) as explained above.
    cluster_ranges = np.zeros((n_clusters, 2))
    cluster_ranges[np.arange(n_points), 0] = np.arange(n_points)
    cluster_ranges[np.arange(n_points), 1] = np.arange(n_points) + 1
    for link_i, (v_l, v_r, v_size) in enumerate(sorted_Z):
        v = link_i + n_points
        cluster_ranges[v, 0] = cluster_ranges[v_l, 0]
        cluster_ranges[v, 1] = cluster_ranges[v_r, 1]
    cluster_ranges = cluster_ranges.astype(np.int32).copy(order='C')

    swaps = identify_swaps(sorted_Z, sorted_D, cluster_ranges)
    if swaps is None:
        # Each path has n_points - 1 edges. Scale the private copy by a
        # power of two so their sum fits in float64 without rounding each
        # normal distance. Only do this if the optimal cost overflowed.
        with np.errstate(under='ignore'):
            np.ldexp(sorted_D, -n_points.bit_length(), out=sorted_D)
        swaps = identify_swaps(sorted_Z, sorted_D, cluster_ranges)
    swaps = np.asarray(swaps, dtype=bool)
    swapped_Z = Z.copy()
    swapped_Z[swaps, :2] = Z[swaps, 1::-1]
    return swapped_Z

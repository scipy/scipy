# cython: boundscheck=False, wraparound=False, cdivision=True
"""
Ward linkage of observation vectors in O(n*d) memory, without the pairwise
distance matrix.

The cost of merging clusters x and z is

    cost(x, z) = 2*size_x*size_z / (size_x + size_z) * |centroid_x - centroid_z|^2,

the squared height in the linkage matrix. Ward's linkage is reducible: merging
reciprocal nearest neighbors (NN) brings no other cluster closer than the
nearer of the two was. So all reciprocal NN pairs can be merged at once, and
only the new clusters and those whose NN merged need a new NN:

1. Each cluster keeps a list of its LIST_LEN best candidates and a lower bound
   on the cost to all others. If the best candidate is below the bound, it is
   the NN (`resolve`).
2. Otherwise, dgemm gives a lower bound on the cost to every cluster, and the
   most promising ones are rescored with `cost` (`search`). If that does not
   settle it, all clusters that the bound does not exclude are rescored, with
   centroids taken relative to a nearby cluster for accuracy (`search_again`).

With many ties, one merge can invalidate the NN of almost every cluster, and
this would take O(n^3*d) time. In that case the remaining clusters are merged
by a nearest-neighbor chain (`chain`), which takes O(n^2*d).

NNs are always chosen by `cost`, never by the dgemm results, and the bounds
allow for all rounding errors. So the result does not depend on the BLAS
library or its number of threads. Ties go to the cluster whose largest
observation index is smallest, except that `chain` prefers the previous cluster
in the chain; ``nn_chain`` does the same. Duplicate observations are merged
first, at height 0.
"""
import numpy as np
cimport numpy as np
from libc.float cimport DBL_MAX
from libc.math cimport INFINITY, fabs, sqrt
from libc.stdint cimport uint64_t
from libc.stdlib cimport qsort
from libc.string cimport memcpy, memset
from scipy.linalg.cython_blas cimport blas_int, dgemm

np.import_array()

cdef enum:
    LIST_LEN = 8          # candidates kept per cluster
    CHUNK = 8             # clusters tested at a time in vectorized loops
    QUERY_BLOCK = 256     # queries per matrix product
    TARGET_BLOCK = 2048   # clusters per matrix product
    # `search_again` limits its blocks of clusters to about this many doubles
    # (2 MB), but not to fewer than MIN_SHIFTED_BLOCK clusters.
    SHIFTED_BLOCK_DOUBLES = 262144
    MIN_SHIFTED_BLOCK = 128

# Unit roundoff of float64.
cdef double EPS = 2.0 ** -53

# If the centered data exceed SCALE_MAX, or are all below SCALE_MIN, squared
# norms could overflow or underflow: `ward_linkage` returns None.
cdef double SCALE_MAX = 2.0 ** 400
cdef double SCALE_MIN = 2.0 ** -400

# Costs up to COST_MIN may be inaccurate from underflow and are not used as
# bounds. NORM_UNDERFLOW is the allowance for underflow in squared norms.
cdef double COST_MIN = 2.0 ** -900
cdef double NORM_UNDERFLOW = 2.0 ** -1000

# Switch to `chain` when the merges have invalidated more than LOST_PER_MERGE NNs
# each, by a total of over LOST_MAX times the number of remaining clusters.
cdef double LOST_PER_MERGE = 16.0
cdef double LOST_MAX = 0.5

# Memory of the arrays in `ward_linkage` other than the work space.
cdef Py_ssize_t OTHER_BYTES_PER_ROW = 116
# Allowance for BLAS memory other than the packed matrices. Measured: up to
# 1.5 MB with Accelerate or 8 OpenBLAS threads. Each further OpenBLAS thread
# adds 0.1 to 0.4 MB, which is not accounted for.
cdef Py_ssize_t BLAS_BYTES = 2 ** 21

# Slots and cluster ids are C ints.
cdef Py_ssize_t MAX_ROWS = 2 ** 28

# Multiplier for hashing: 2^64 divided by the golden ratio.
cdef uint64_t GOLDEN_RATIO_64 = 0x9e3779b97f4a7c15


cdef struct Cluster:
    int id                          # -1 if the slot is empty
    int row                         # one of the observations in the cluster
    int max_row                     # the largest one; breaks ties
    int nn_id                       # nearest neighbor, see `nn_slot`
    double nn_cost
    double size
    double height                   # height at which the cluster was formed
    double offset_norm2             # |offset|^2, see `Ward`
    double error                    # bound on |stored - exact centroid|
    int n_listed
    int listed_id[LIST_LEN]         # best candidates for the NN, sorted by cost
    double listed_cost[LIST_LEN]


cdef struct Candidates:
    int n
    int slot[LIST_LEN]
    double value[LIST_LEN]          # cost, or a lower bound on it; sorted


cdef struct SortItem:
    double value
    int slot


cdef struct Ward:
    Py_ssize_t d
    int n_slots                     # slots in use, including empty ones
    int n_clusters
    int n_merges
    int next_id
    int shifted_block               # clusters per matrix product in `search_again`
    # Maxima over all clusters formed so far.
    double max_size
    double max_offset               # of |offset|
    double max_error
    # Relative rounding allowances, for `cost` and for the matrix product.
    double cost_error
    double product_error
    const double *rows              # observations (n x d)
    const double *mean              # mean of the observations
    double *row_norm2               # |row - mean|^2
    # Per slot. A merged cluster takes the slot of one of the two it was made
    # from; the other slot is empty until `compact`.
    Cluster *clusters
    double *offset                  # centroid minus rows[cluster.row] (x d)
    double *centroid                # centroid minus mean (x d), only for dgemm
    double *norm2_low               # |centroid|^2, rounded down; inf if empty
    double *half_inv_size           # 0.5 / size
    double *unlisted_bound          # lower bound on exact costs to other clusters
    # Per cluster id.
    int *slot_of                    # -1 if the cluster has been merged
    int *parent                     # the cluster it was merged into, or itself
    int *in_chain
    # Merges: an observation from each side, and the height.
    int *merge_a
    int *merge_b
    double *merge_height
    # Work space.
    int *queue
    int *changed                    # ids of the clusters with a new NN
    int *retry
    int *pairs
    Candidates *candidates          # per query
    double *queries                 # query centroids (QUERY_BLOCK x d)
    double *query_norm2_low
    double *products                # (QUERY_BLOCK x TARGET_BLOCK)
    double *shifted                 # shifted centroids (shifted_block x d)
    double *shifted_norm2_low
    double *direction               # queries are sorted along this vector
    SortItem *sort_items


cdef inline int find(int *parent, int i) noexcept nogil:
    """Root of i in a union-find forest."""
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


cdef inline int nn_slot(Ward *w, int x) noexcept nogil:
    """Slot of the NN of x, or -1 if it is not known or has been merged."""
    cdef int nn_id = w.clusters[x].nn_id
    return w.slot_of[nn_id] if nn_id >= 0 else -1


cdef inline double cost(Ward *w, int x, int z) noexcept nogil:
    """Cost of merging slots x and z; exactly symmetric in x and z.

    Uses differences of observations, which keeps it accurate for tight
    clusters far from the origin.
    """
    cdef Py_ssize_t d = w.d, k
    cdef const Cluster *cluster_x = &w.clusters[x]
    cdef const Cluster *cluster_z = &w.clusters[z]
    cdef const double *row_x = w.rows + cluster_x.row * d
    cdef const double *row_z = w.rows + cluster_z.row * d
    cdef const double *offset_x = w.offset + x * d
    cdef const double *offset_z = w.offset + z * d
    cdef double diff
    cdef double total[4]
    cdef int t
    # Four partial sums, so that compilers can vectorize the loop.
    total[0] = total[1] = total[2] = total[3] = 0.0
    for k in range(0, d - 3, 4):
        for t in range(4):
            diff = (row_x[k + t] - row_z[k + t]) + (offset_x[k + t] - offset_z[k + t])
            total[t] += diff * diff
    for k in range(d - d % 4, d):
        diff = (row_x[k] - row_z[k]) + (offset_x[k] - offset_z[k])
        total[0] += diff * diff
    return (2.0 * cluster_x.size * cluster_z.size / (cluster_x.size + cluster_z.size)
            * ((total[0] + total[1]) + (total[2] + total[3])))


cdef inline double less_error(Ward *w, int x, double bound) noexcept nogil:
    """Lower ``bound`` by the largest error of a computed cost from x.

    Turns a lower bound on computed costs from x into one on the exact costs,
    and the reverse. The exact cost is that of the exact cluster means, for
    which the Lance-Williams formula and reducibility hold.

    Let t = centroid_x - centroid_z for the stored centroids,
    f = 2*size_x*size_z/(size_x + size_z) < 2*size_x and
    e = error_x + error_z. Then

        |computed - f*|t|^2| <= f*((d + 10)*EPS*|t|^2
                                   + 4*EPS*|t|*(|offset_x| + |offset_z|)),
        |f*|t|^2 - exact| <= f*(2*|t|*e + e^2),

    and |t| >= sqrt(bound/(2*size_x)) roughly. The constants used are at least
    twice as large.
    """
    cdef const Cluster *cluster = &w.clusters[x]
    cdef double relative_error
    if bound == INFINITY:
        return INFINITY
    if not bound > COST_MIN:
        return 0.0
    relative_error = w.cost_error + (
        16.0 * EPS * (sqrt(cluster.offset_norm2) + w.max_offset)
        + 6.0 * (cluster.error + w.max_error)) * sqrt(2.0 * cluster.size / bound)
    return bound * (1.0 - relative_error)


cdef inline double round_down(Ward *w, double norm2, double b) noexcept nogil:
    """The squared norm of a vector y_x, less a rounding allowance.

    Let y_x approximate C_x - O, for any origin O and the stored centroid C_x,
    with |y_x - (C_x - O)| <= 2*EPS*(|y_x| + r_x) and
    r_x^2 + |offset_x|^2 <= b. Let G be the BLAS result for y_x.y_z, with the
    usual error bound gamma_d*|y_x|*|y_z|. Then the computed cost satisfies

        cost(x, z) >= f*(round_down(|y_x|^2, b_x) + round_down(|y_z|^2, b_z)
                         - 2*G),

    f = 2*size_x*size_z/(size_x + size_z), including the rounding of the
    right-hand side. This needs about EPS*((4*d + 48)*norm2 + 4*b); the code
    uses more than twice that, and NORM_UNDERFLOW for underflow.
    """
    return norm2 - EPS * (w.product_error * norm2 + 32.0 * b) - NORM_UNDERFLOW


cdef inline void set_norm2_low(Ward *w, int x, double norm2) noexcept nogil:
    """See `round_down`; O is the mean and r_x = |rows[row] - mean|."""
    cdef const Cluster *cluster = &w.clusters[x]
    w.norm2_low[x] = round_down(w, norm2,
                                w.row_norm2[cluster.row] + cluster.offset_norm2)


cdef double shift(Ward *w, int z, int ref, double *out) noexcept nogil:
    """out = centroid of z minus centroid of ref, computed as in `cost`.

    Returns |out|^2 less the allowance of `round_down`, for O = centroid of ref
    and r_z = |offset_z| + |offset_ref|, or inf if slot z is empty.
    """
    cdef Py_ssize_t d = w.d, k
    cdef const Cluster *cluster_z = &w.clusters[z]
    cdef const Cluster *cluster_ref = &w.clusters[ref]
    cdef const double *row_z = w.rows + cluster_z.row * d
    cdef const double *row_ref = w.rows + cluster_ref.row * d
    cdef const double *offset_z = w.offset + z * d
    cdef const double *offset_ref = w.offset + ref * d
    cdef double norm2 = 0.0
    if cluster_z.id < 0:
        memset(out, 0, d * sizeof(double))
        return INFINITY
    for k in range(d):
        out[k] = (row_z[k] - row_ref[k]) + (offset_z[k] - offset_ref[k])
        norm2 += out[k] * out[k]
    return round_down(w, norm2, (3.0 * cluster_z.offset_norm2
                                 + 2.0 * cluster_ref.offset_norm2))


cdef inline bint contains(const int *slots, int n, int slot) noexcept nogil:
    cdef int i
    for i in range(n):
        if slots[i] == slot:
            return True
    return False


cdef inline int insert(Ward *w, double *values, int *slots, int n, int capacity,
                       double value, int slot) noexcept nogil:
    """Insert into n entries sorted by value, then by max_row, keeping at most
    ``capacity``. Returns the new number of entries."""
    cdef int i = n, max_row = w.clusters[slot].max_row
    while i > 0 and (value < values[i - 1]
                     or (value == values[i - 1]
                         and max_row < w.clusters[slots[i - 1]].max_row)):
        if i < capacity:
            values[i] = values[i - 1]
            slots[i] = slots[i - 1]
        i -= 1
    if i < capacity:
        values[i] = value
        slots[i] = slot
    return n + 1 if n < capacity else n


cdef inline double threshold(const double *values, int n) noexcept nogil:
    """What a new value has to be below to enter a list of n candidates."""
    return values[LIST_LEN - 1] if n == LIST_LEN else INFINITY


cdef void store_list(Ward *w, int x, const double *costs, const int *slots,
                     int n, double bound) noexcept nogil:
    """Set the list of x, the bound for all other clusters, and the NN, which
    is the first in the list."""
    cdef Cluster *cluster = &w.clusters[x]
    cdef int t
    for t in range(n):
        cluster.listed_id[t] = w.clusters[slots[t]].id
        cluster.listed_cost[t] = costs[t]
    cluster.n_listed = n
    w.unlisted_bound[x] = bound
    cluster.nn_id = cluster.listed_id[0] if n > 0 else -1
    cluster.nn_cost = cluster.listed_cost[0]


cdef bint resolve(Ward *w, int x, int y) noexcept nogil:
    """Try to find the NN of slot x from cached lists.

    If y >= 0, x was just merged from x and y, and both lists are used.
    Otherwise the NN of x has merged.
    Updates the list of x, and returns whether its first cluster is certain to
    be the NN.
    """
    cdef double costs[LIST_LEN + 1]
    cdef int slots[LIST_LEN + 1]
    cdef const Cluster *source = &w.clusters[x]
    cdef int n = 0, side, t, old_id, new_id, slot
    cdef double c, bound = w.unlisted_bound[x]
    for side in range(2 if y >= 0 else 1):
        if side == 1:
            source = &w.clusters[y]
        for t in range(source.n_listed):
            old_id = source.listed_id[t]
            new_id = find(w.parent, old_id)
            slot = w.slot_of[new_id]
            if slot == x or contains(slots, n, slot):
                continue
            if y >= 0 or new_id != old_id:
                c = cost(w, x, slot)
            else:
                c = source.listed_cost[t]
            n = insert(w, costs, slots, n, LIST_LEN + 1, c, slot)
    if n > LIST_LEN:
        n = LIST_LEN
        bound = min(bound, less_error(w, x, costs[LIST_LEN]))
    store_list(w, x, costs, slots, n, bound)
    return n > 0 and costs[0] < less_error(w, x, bound)


cdef void multiply(Ward *w, const double *a, int na, const double *b,
                   int nb) noexcept nogil:
    """products[i, j] = a[i] . b[j], for a (na x d) and b (nb x d)."""
    cdef blas_int m = nb, n = na, k = w.d
    cdef double one = 1.0, zero = 0.0
    dgemm("T", "N", &m, &n, &k, &one, <double *>b, &k, <double *>a, &k, &zero,
          w.products, &m)


cdef inline int next_chunk(const double *norm2_low, const double *half_inv_size,
                           const double *products, int j, int n, double limit,
                           double limit_x) noexcept nogil:
    """Start of the first chunk of clusters, from j, in which the lower bound

        (norm2_low_x + norm2_low_z - 2*product) / (half_inv_size_x + half_inv_size_z)

    on the cost is at most ``limit`` for some z. Here
    limit_x = limit*half_inv_size_x - norm2_low_x. Returns the start of the
    incomplete last chunk if there is none.
    """
    cdef int t, hit
    while j + CHUNK <= n:
        hit = 0
        for t in range(j, j + CHUNK):
            hit |= ((norm2_low[t] - limit * half_inv_size[t])
                    - 2.0 * products[t] <= limit_x)
        if hit:
            return j
        j += CHUNK
    return j


cdef void nominate(Ward *w, int x, Candidates *candidates, const double *products,
                   int start, int n) noexcept nogil:
    """Update the candidates of query x with the clusters in slots start to
    start + n - 1 that have the smallest lower bounds."""
    cdef const double *norm2_low = w.norm2_low + start
    cdef const double *half_inv_size = w.half_inv_size + start
    cdef double norm2_low_x = w.norm2_low[x], bound
    cdef double half_inv_size_x = w.half_inv_size[x]
    cdef double limit = threshold(candidates.value, candidates.n)
    cdef int j = 0, end
    while j < n:
        j = next_chunk(norm2_low, half_inv_size, products, j, n, limit,
                       limit * half_inv_size_x - norm2_low_x)
        end = min(j + CHUNK, n)
        while j < end:
            bound = ((norm2_low_x + norm2_low[j] - 2.0 * products[j])
                     / (half_inv_size_x + half_inv_size[j]))
            if (bound < limit and start + j != x
                    and not contains(candidates.slot, candidates.n, start + j)):
                candidates.n = insert(w, candidates.value, candidates.slot,
                                      candidates.n, LIST_LEN, bound, start + j)
                limit = threshold(candidates.value, candidates.n)
            j += 1


cdef void rescore(Ward *w, int x, Candidates *candidates, double norm2_low_x,
                  const double *norm2_low, const double *products, int start,
                  int n) noexcept nogil:
    """Update the candidates of query x, whose values are costs, with the
    clusters in slots start to start + n - 1. `cost` is computed where the lower
    bound does not exceed the last candidate's cost."""
    cdef const double *half_inv_size = w.half_inv_size + start
    cdef double half_inv_size_x = w.half_inv_size[x]
    cdef double limit = candidates.value[LIST_LEN - 1]
    cdef int j = 0, end
    while j < n:
        j = next_chunk(norm2_low, half_inv_size, products, j, n, limit,
                       limit * half_inv_size_x - norm2_low_x)
        end = min(j + CHUNK, n)
        while j < end:
            if (norm2_low_x + norm2_low[j] - 2.0 * products[j]
                    <= limit * (half_inv_size_x + half_inv_size[j])
                    and start + j != x
                    and not contains(candidates.slot, LIST_LEN, start + j)):
                insert(w, candidates.value, candidates.slot, LIST_LEN, LIST_LEN,
                       cost(w, x, start + j), start + j)
                limit = candidates.value[LIST_LEN - 1]
            j += 1


cdef bint finish(Ward *w, int x, const double *bounds, const int *slots,
                 int n) noexcept nogil:
    """Rescore the n candidates of query x and store them as its list. Returns
    whether the best one is certain to be the NN."""
    cdef double costs[LIST_LEN]
    cdef int sorted_slots[LIST_LEN]
    cdef int t
    # All other clusters have a computed cost of at least this.
    cdef double limit = threshold(bounds, n)
    for t in range(n):
        insert(w, costs, sorted_slots, t, LIST_LEN, cost(w, x, slots[t]), slots[t])
    store_list(w, x, costs, sorted_slots, n, less_error(w, x, limit))
    return costs[0] < limit


cdef int compare_items(const void *a, const void *b) noexcept nogil:
    cdef const SortItem *x = <const SortItem *>a
    cdef const SortItem *y = <const SortItem *>b
    if x.value != y.value:
        return -1 if x.value < y.value else 1
    return (x.slot > y.slot) - (x.slot < y.slot)


cdef void load_candidates(Ward *w, int x, Candidates *candidates) noexcept nogil:
    """Start from the clusters in the list of x that have not been merged."""
    cdef const Cluster *cluster = &w.clusters[x]
    cdef int t, slot
    candidates.n = 0
    for t in range(cluster.n_listed):
        slot = w.slot_of[cluster.listed_id[t]]
        if slot >= 0:
            candidates.n = insert(w, candidates.value, candidates.slot,
                                  candidates.n, LIST_LEN,
                                  cluster.listed_cost[t], slot)


cdef void search_again(Ward *w, int *slots, int n) noexcept nogil:
    """Find the NNs that `search` could not settle.

    This happens in groups of clusters much tighter than their distance from
    the mean, where the lower bounds are weak. Taking centroids relative to a
    query of the same block makes them sharp near that query. The queries are
    sorted along a fixed direction, so that those in a block are close.
    """
    cdef int query_start, n_queries, q, x, ref, start, block_size, t
    cdef Py_ssize_t d = w.d, k
    cdef Candidates *candidates
    for t in range(n):
        x = slots[t]
        w.sort_items[t].slot = x
        w.sort_items[t].value = 0.0
        for k in range(d):
            w.sort_items[t].value += w.centroid[x * d + k] * w.direction[k]
    qsort(w.sort_items, n, sizeof(SortItem), compare_items)
    for t in range(n):
        slots[t] = w.sort_items[t].slot
    query_start = 0
    while query_start < n:
        n_queries = min(QUERY_BLOCK, n - query_start)
        ref = slots[query_start + n_queries // 2]
        for q in range(n_queries):
            x = slots[query_start + q]
            w.query_norm2_low[q] = shift(w, x, ref, w.queries + q * d)
            load_candidates(w, x, &w.candidates[q])
        start = 0
        while start < w.n_slots:
            block_size = min(w.shifted_block, w.n_slots - start)
            for t in range(block_size):
                w.shifted_norm2_low[t] = shift(w, start + t, ref, w.shifted + t * d)
            multiply(w, w.queries, n_queries, w.shifted, block_size)
            for q in range(n_queries):
                rescore(w, slots[query_start + q], &w.candidates[q],
                        w.query_norm2_low[q], w.shifted_norm2_low,
                        w.products + q * block_size, start, block_size)
            start += w.shifted_block
        for q in range(n_queries):
            x = slots[query_start + q]
            candidates = &w.candidates[q]
            store_list(w, x, candidates.value, candidates.slot, LIST_LEN,
                       less_error(w, x, candidates.value[LIST_LEN - 1]))
        query_start += QUERY_BLOCK


cdef int search(Ward *w, const int *slots, int n) noexcept nogil:
    """Find the NN of the given slots. Those that are not settled are stored in
    w.retry; returns their number."""
    cdef int query_start, n_queries, q, x, start, block_size, n_retry = 0
    cdef Py_ssize_t d = w.d
    cdef Candidates *candidates
    query_start = 0
    while query_start < n:
        n_queries = min(QUERY_BLOCK, n - query_start)
        for q in range(n_queries):
            x = slots[query_start + q]
            memcpy(w.queries + q * d, w.centroid + x * d, d * sizeof(double))
            load_candidates(w, x, &w.candidates[q])
        start = 0
        while start < w.n_slots:
            block_size = min(TARGET_BLOCK, w.n_slots - start)
            multiply(w, w.queries, n_queries, w.centroid + start * d, block_size)
            for q in range(n_queries):
                nominate(w, slots[query_start + q], &w.candidates[q],
                         w.products + q * block_size, start, block_size)
            start += TARGET_BLOCK
        for q in range(n_queries):
            x = slots[query_start + q]
            candidates = &w.candidates[q]
            if not finish(w, x, candidates.value, candidates.slot, candidates.n):
                w.retry[n_retry] = x
                n_retry += 1
        query_start += QUERY_BLOCK
    return n_retry


cdef inline void add_first(Ward *w, int x, double bound, int z) noexcept nogil:
    """Add z to the candidates of x in `first_search`."""
    cdef Cluster *cluster = &w.clusters[x]
    cluster.n_listed = insert(w, cluster.listed_cost, cluster.listed_id,
                              cluster.n_listed, LIST_LEN, bound, z)
    w.unlisted_bound[x] = threshold(cluster.listed_cost, cluster.n_listed)


cdef void first_search(Ward *w) noexcept nogil:
    """`search` for all clusters at the start, computing each pair once.

    Until `finish`, the lists hold slots and lower bounds, and unlisted_bound
    holds their thresholds. At this point ids and slots are the same.
    """
    cdef int n = w.n_slots, query_start, n_queries, start, block_size, x, z
    cdef int j, end, t, hit, n_retry = 0
    cdef double norm2_low_x, half_inv_size_x, bound, limit
    cdef const double *products
    cdef const double *norm2_low
    cdef const double *half_inv_size
    cdef const double *limits
    cdef Cluster *cluster
    for x in range(n):
        w.clusters[x].n_listed = 0
        w.unlisted_bound[x] = INFINITY
    query_start = 0
    while query_start < n:
        n_queries = min(QUERY_BLOCK, n - query_start)
        start = query_start
        while start < n:
            block_size = min(TARGET_BLOCK, n - start)
            multiply(w, w.centroid + query_start * w.d, n_queries,
                     w.centroid + start * w.d, block_size)
            norm2_low = w.norm2_low + start
            half_inv_size = w.half_inv_size + start
            limits = w.unlisted_bound + start
            for x in range(query_start, query_start + n_queries):
                products = w.products + <Py_ssize_t>(x - query_start) * block_size
                norm2_low_x = w.norm2_low[x]
                half_inv_size_x = w.half_inv_size[x]
                j = max(x + 1 - start, 0)
                while j < block_size:
                    # Skip chunks where no bound is below either threshold.
                    while j + CHUNK <= block_size:
                        hit = 0
                        limit = w.unlisted_bound[x]
                        for t in range(j, j + CHUNK):
                            hit |= ((norm2_low[t] - 2.0 * products[t])
                                    - (limit if limit > limits[t] else limits[t])
                                    * (half_inv_size_x + half_inv_size[t])
                                    < -norm2_low_x)
                        if hit:
                            break
                        j += CHUNK
                    end = min(j + CHUNK, block_size)
                    while j < end:
                        z = start + j
                        bound = ((norm2_low_x + norm2_low[j] - 2.0 * products[j])
                                 / (half_inv_size_x + half_inv_size[j]))
                        if bound < w.unlisted_bound[x]:
                            add_first(w, x, bound, z)
                        if bound < w.unlisted_bound[z]:
                            add_first(w, z, bound, x)
                        j += 1
            start += TARGET_BLOCK
        query_start += QUERY_BLOCK
    for x in range(n):
        cluster = &w.clusters[x]
        if not finish(w, x, cluster.listed_cost, cluster.listed_id, cluster.n_listed):
            w.retry[n_retry] = x
            n_retry += 1
    search_again(w, w.retry, n_retry)


cdef double merged_bound(Ward *w, int x, int y) noexcept nogil:
    """Lower bound on the exact cost from x | y to every cluster listed by
    neither x nor y, from the Lance-Williams formula

        cost(x|y, z) = ((size_x + size_z) cost(x, z)
                        + (size_y + size_z) cost(y, z)
                        - size_z cost(x, y)) / (size_x + size_y + size_z).

    It increases with cost(x, z) and cost(y, z) and is monotone in size_z, so
    the minimum is at size_z = 1 or size_z = max_size.
    """
    cdef const Cluster *cluster_x = &w.clusters[x]
    cdef const Cluster *cluster_y = &w.clusters[y]
    cdef double bound_x = w.unlisted_bound[x], bound_y = w.unlisted_bound[y]
    cdef double size = cluster_x.size + cluster_y.size, size_z = w.max_size
    cdef double cost_xy = cluster_x.nn_cost, at_one, at_max, bound
    if bound_x == INFINITY or bound_y == INFINITY:
        # All clusters are listed.
        return INFINITY
    if cost_xy > 0:
        # Upper bound on the exact cost, see `less_error`.
        cost_xy = (cost_xy * (1.0 + w.cost_error)
                   + (16.0 * EPS * (sqrt(cluster_x.offset_norm2)
                                    + sqrt(cluster_y.offset_norm2))
                      + 6.0 * (cluster_x.error + cluster_y.error))
                   * sqrt(2.0 * cluster_x.size * cluster_y.size / size * cost_xy))
    at_one = ((cluster_x.size + 1.0) * bound_x + (cluster_y.size + 1.0) * bound_y
              - cost_xy) / (size + 1.0)
    at_max = ((cluster_x.size + size_z) * bound_x + (cluster_y.size + size_z) * bound_y
              - size_z * cost_xy) / (size + size_z)
    bound = min(at_one, at_max)
    return bound * (1.0 - 8.0 * EPS) if bound > 0 else 0.0


cdef void merge(Ward *w, int x, int y) noexcept nogil:
    """Merge slot y into slot x. The list of y is kept for `resolve`."""
    cdef Py_ssize_t d = w.d, k
    cdef Cluster *cluster_x = &w.clusters[x]
    cdef Cluster *cluster_y = &w.clusters[y]
    cdef double size = cluster_x.size + cluster_y.size, diff, offset, centroid
    cdef double diff_norm2 = 0.0, offset_norm2 = 0.0, norm2 = 0.0
    cdef int big = x, small = y, new_id = w.next_id
    cdef const double *big_row
    cdef const double *small_row
    cdef const double *big_offset
    cdef const double *small_offset

    w.unlisted_bound[x] = merged_bound(w, x, y)
    # Keep heights monotone after rounding.
    cluster_x.height = max(sqrt(cluster_x.nn_cost), cluster_x.height, cluster_y.height)
    w.merge_a[w.n_merges] = cluster_x.row
    w.merge_b[w.n_merges] = cluster_y.row
    w.merge_height[w.n_merges] = cluster_x.height

    # Keep the observation of the larger cluster, or of the one with the smaller
    # max_row, so that rounding does not depend on the order of x and y.
    if (cluster_y.size > cluster_x.size
            or (cluster_y.size == cluster_x.size
                and cluster_y.max_row < cluster_x.max_row)):
        big = y
        small = x
    big_row = w.rows + w.clusters[big].row * d
    small_row = w.rows + w.clusters[small].row * d
    big_offset = w.offset + big * d
    small_offset = w.offset + small * d
    for k in range(d):
        diff = small_row[k] - big_row[k]
        offset = (w.clusters[big].size * big_offset[k]
                  + w.clusters[small].size * (small_offset[k] + diff)) / size
        centroid = (big_row[k] - w.mean[k]) + offset
        w.offset[x * d + k] = offset
        w.centroid[x * d + k] = centroid
        diff_norm2 += diff * diff
        offset_norm2 += offset * offset
        norm2 += centroid * centroid
    # The rounding error of offset is at most
    # 5*EPS*(|offset_x| + |offset_y| + |diff|).
    cluster_x.error = ((cluster_x.size * cluster_x.error
                        + cluster_y.size * cluster_y.error) / size
                       + 10.0 * EPS * (sqrt(cluster_x.offset_norm2)
                                       + sqrt(cluster_y.offset_norm2)
                                       + sqrt(diff_norm2)))
    cluster_x.offset_norm2 = offset_norm2
    cluster_x.row = w.clusters[big].row
    cluster_x.max_row = max(cluster_x.max_row, cluster_y.max_row)
    cluster_x.size = size
    cluster_x.nn_id = -1
    w.half_inv_size[x] = 0.5 / size
    set_norm2_low(w, x, norm2)
    w.max_size = max(w.max_size, size)
    w.max_offset = max(w.max_offset, sqrt(offset_norm2))
    w.max_error = max(w.max_error, cluster_x.error)

    w.parent[cluster_x.id] = w.parent[cluster_y.id] = new_id
    w.slot_of[cluster_x.id] = w.slot_of[cluster_y.id] = -1
    w.slot_of[new_id] = x
    cluster_x.id = new_id
    # Searches skip slot y because its bounds are infinite.
    cluster_y.id = -1
    w.norm2_low[y] = INFINITY
    w.next_id += 1
    w.n_merges += 1
    w.n_clusters -= 1


cdef void compact(Ward *w) noexcept nogil:
    """Move the clusters to the first slots."""
    cdef Py_ssize_t d = w.d
    cdef int i, j = 0
    for i in range(w.n_slots):
        if w.clusters[i].id < 0:
            continue
        if i != j:
            w.clusters[j] = w.clusters[i]
            w.norm2_low[j] = w.norm2_low[i]
            w.half_inv_size[j] = w.half_inv_size[i]
            w.unlisted_bound[j] = w.unlisted_bound[i]
            memcpy(w.offset + j * d, w.offset + i * d, d * sizeof(double))
            memcpy(w.centroid + j * d, w.centroid + i * d, d * sizeof(double))
            w.slot_of[w.clusters[j].id] = j
        j += 1
    w.n_slots = j


cdef void scan(Ward *w, int x) noexcept nogil:
    """Find the NN of x by computing the cost to every cluster. For one query
    that `search` did not settle, this is cheaper than `search_again`."""
    cdef double costs[LIST_LEN]
    cdef int slots[LIST_LEN]
    cdef int z, n = 0
    for z in range(w.n_slots):
        if z != x and w.clusters[z].id >= 0:
            n = insert(w, costs, slots, n, LIST_LEN, cost(w, x, z), z)
    store_list(w, x, costs, slots, n, less_error(w, x, threshold(costs, n)))


cdef void merge_lists(Ward *w, int x, int y) noexcept nogil:
    """After `merge`, combine the lists but leave the NN to be found later."""
    resolve(w, x, y)
    w.clusters[x].nn_id = -1


cdef void chain(Ward *w) noexcept nogil:
    """Merge the remaining clusters with a nearest-neighbor chain.

    A cluster is searched only when the chain reaches it, about 3 times per
    merge at most. On a tie the previous cluster in the chain is preferred, so
    costs decrease strictly along it. NNs are found at the same points whether
    or not the cached lists settle them, so that the result does not depend on
    BLAS.
    """
    cdef int *stack = w.queue       # ids of the clusters in the chain
    cdef int top = 0, start = 0, n_ids = w.n_merges + w.n_clusters, x, y
    while w.n_clusters > 1:
        if top == 0:
            # Take the initial clusters in turn.
            stack[0] = find(w.parent, start)
            w.in_chain[stack[0]] = True
            start = (start + 1) % n_ids
            top = 1
        x = w.slot_of[stack[top - 1]]
        if (nn_slot(w, x) < 0 and not resolve(w, x, -1)
                and search(w, &x, 1) > 0):
            scan(w, x)
        y = nn_slot(w, x)
        if top > 1 and (w.clusters[w.slot_of[stack[top - 2]]].nn_cost
                        <= w.clusters[x].nn_cost):
            y = w.slot_of[stack[top - 2]]
            w.clusters[x].nn_cost = w.clusters[y].nn_cost
        elif not w.in_chain[w.clusters[y].id]:
            stack[top] = w.clusters[y].id
            w.in_chain[stack[top]] = True
            top += 1
            continue
        # Otherwise y is already in the chain. By rounding, x is closer to it than
        # the NN it had there, so x and y are reciprocal NNs.
        while True:
            top -= 1
            w.in_chain[stack[top]] = False
            if stack[top] == w.clusters[y].id:
                break
        merge(w, x, y)
        merge_lists(w, x, y)
        if 4 * (w.n_slots - w.n_clusters) > w.n_slots:
            compact(w)


cdef void run(Ward *w) noexcept nogil:
    """Merge all clusters."""
    cdef double excess = 0.0
    cdef int t, x, y, n_changed = w.n_slots, n_pairs, n_lost, n_queue, n_empty
    first_search(w)
    for x in range(w.n_slots):
        w.changed[x] = w.clusters[x].id
    while w.n_clusters > 1:
        # Merge all pairs. In a new pair, at least one NN has changed.
        n_pairs = 0
        for t in range(n_changed):
            x = w.slot_of[w.changed[t]]
            if x < 0:
                # Already merged as the second of a pair.
                continue
            y = nn_slot(w, x)
            if y >= 0 and w.clusters[y].nn_id == w.clusters[x].id:
                merge(w, x, y)
                w.pairs[2 * n_pairs] = x
                w.pairs[2 * n_pairs + 1] = y
                n_pairs += 1
        if n_pairs == 0:
            # Only possible with ties.
            chain(w)
            return

        # Clusters whose NN has merged.
        n_lost = 0
        for x in range(w.n_slots):
            if (w.clusters[x].id >= 0 and w.clusters[x].nn_id >= 0
                    and nn_slot(w, x) < 0):
                w.queue[n_lost] = x
                n_lost += 1
        excess = max(excess + n_lost - LOST_PER_MERGE * n_pairs, 0.0)
        if excess > LOST_MAX * w.n_clusters:
            for t in range(n_pairs):
                merge_lists(w, w.pairs[2 * t], w.pairs[2 * t + 1])
            compact(w)
            chain(w)
            return

        # Queue the ids of those that need a search.
        n_queue = 0
        for t in range(n_lost):
            x = w.queue[t]
            w.changed[t] = w.clusters[x].id
            if not resolve(w, x, -1):
                w.queue[n_queue] = w.clusters[x].id
                n_queue += 1
        for t in range(n_pairs):
            x = w.pairs[2 * t]
            w.changed[n_lost + t] = w.clusters[x].id
            if not resolve(w, x, w.pairs[2 * t + 1]):
                w.queue[n_queue] = w.clusters[x].id
                n_queue += 1
        n_changed = n_lost + n_pairs
        # Compact if that is cheaper than searching the empty slots, or if a
        # quarter of the slots is empty.
        n_empty = w.n_slots - w.n_clusters
        if (<double>n_queue * n_empty > 4.0 * w.n_slots
                or 4 * n_empty > w.n_slots):
            compact(w)
        for t in range(n_queue):
            w.queue[t] = w.slot_of[w.queue[t]]
        if w.n_clusters > 1:
            search_again(w, w.retry, search(w, w.queue, n_queue))


cdef int hash_rows(const double[:, ::1] X, uint64_t[::1] hashes) noexcept nogil:
    """Hash every row, with -0.0 == 0.0. Returns -1 if a value is not
    finite."""
    cdef Py_ssize_t i, k
    cdef uint64_t h, bits
    cdef double v
    for i in range(X.shape[0]):
        h = 0
        for k in range(X.shape[1]):
            v = X[i, k]
            if not fabs(v) <= DBL_MAX:
                return -1
            if v == 0.0:
                v = 0.0
            memcpy(&bits, &v, sizeof(double))
            h = (h ^ bits) * GOLDEN_RATIO_64
            h ^= h >> 32
        hashes[i] = h
    return 0


cdef void find_duplicates(const double[:, ::1] X, const uint64_t[::1] hashes,
                          const np.intp_t[::1] order, int[::1] first) noexcept nogil:
    """Set first[i] to the smallest index of a row equal to row i. On entry,
    first[i] = i, and ``order`` sorts the hashes stably."""
    cdef Py_ssize_t n = X.shape[0], i, j, k, a, b
    for i in range(n):
        a = order[i]
        if first[a] != a:
            continue
        # Compare with the later rows that have the same hash.
        for j in range(i + 1, n):
            b = order[j]
            if hashes[b] != hashes[a]:
                break
            if first[b] != b:
                continue
            for k in range(X.shape[1]):
                if X[a, k] != X[b, k]:
                    break
            else:
                first[b] = <int>a


cdef void label(const int[:, ::1] merges, const double[::1] heights,
                const np.intp_t[::1] order, int[::1] parent,
                double[:, ::1] Z) noexcept nogil:
    """Fill Z from merges in the given order. ``merges`` holds any observation
    of each side. On entry, parent[i] = i."""
    cdef int n = <int>Z.shape[0] + 1, i, x, y
    for i in range(n - 1):
        x = find(&parent[0], merges[0, order[i]])
        y = find(&parent[0], merges[1, order[i]])
        parent[x] = parent[y] = n + i
        Z[i, 0] = min(x, y)
        Z[i, 1] = max(x, y)
        Z[i, 2] = heights[order[i]]
        Z[i, 3] = ((Z[x - n, 3] if x >= n else 1.0)
                   + (Z[y - n, 3] if y >= n else 1.0))


cdef void *take(size_t *address, Py_ssize_t count, Py_ssize_t itemsize) noexcept:
    """Reserve space for an array at ``address`` and advance it."""
    cdef void *start = <void *>address[0]
    address[0] += (count * itemsize + 7) // 8 * 8
    return start


cdef Py_ssize_t allocate(Ward *w, void *buffer, Py_ssize_t n_distinct,
                         Py_ssize_t n, Py_ssize_t d) noexcept:
    """Place the arrays of w in ``buffer``. Returns the number of bytes needed;
    call it with NULL to find out."""
    cdef size_t p = <size_t>buffer
    cdef Py_ssize_t real = sizeof(double), integer = sizeof(int)
    cdef Py_ssize_t n_ids = 2 * n_distinct - 1
    w.shifted_block = <int>min(n_distinct, TARGET_BLOCK,
                               max(MIN_SHIFTED_BLOCK, SHIFTED_BLOCK_DOUBLES // d))
    # First, because dgemm can be slower if this is not aligned to cache lines.
    w.centroid = <double *>take(&p, n_distinct * d, real)
    w.row_norm2 = <double *>take(&p, n, real)
    w.clusters = <Cluster *>take(&p, n_distinct, sizeof(Cluster))
    w.offset = <double *>take(&p, n_distinct * d, real)
    w.norm2_low = <double *>take(&p, n_distinct, real)
    w.half_inv_size = <double *>take(&p, n_distinct, real)
    w.unlisted_bound = <double *>take(&p, n_distinct, real)
    w.slot_of = <int *>take(&p, n_ids, integer)
    w.parent = <int *>take(&p, n_ids, integer)
    w.in_chain = <int *>take(&p, n_ids, integer)
    w.queue = <int *>take(&p, n_distinct, integer)
    w.changed = <int *>take(&p, n_distinct, integer)
    w.retry = <int *>take(&p, n_distinct, integer)
    w.pairs = <int *>take(&p, n_distinct, integer)
    w.candidates = <Candidates *>take(&p, QUERY_BLOCK, sizeof(Candidates))
    w.queries = <double *>take(&p, QUERY_BLOCK * d, real)
    w.query_norm2_low = <double *>take(&p, QUERY_BLOCK, real)
    w.products = <double *>take(&p, min(QUERY_BLOCK, n_distinct)
                                * min(TARGET_BLOCK, n_distinct), real)
    w.shifted = <double *>take(&p, w.shifted_block * d, real)
    w.shifted_norm2_low = <double *>take(&p, w.shifted_block, real)
    w.direction = <double *>take(&p, d, real)
    w.sort_items = <SortItem *>take(&p, n_distinct, sizeof(SortItem))
    return p - <size_t>buffer


def memory_bound(Py_ssize_t n, Py_ssize_t d, bint include_blas=True):
    """Upper bound in bytes on the memory that `ward_linkage` needs for n
    observations with d features. Includes a copy of the observations, made if
    they are not C-contiguous, and by default the memory used by dgemm."""
    if n < 2 or d < 1:
        raise ValueError("memory_bound needs at least 2 observations and "
                         "1 feature")
    cdef Ward w
    cdef Py_ssize_t row_bytes = d * sizeof(double)
    # The work space, a copy of the observations, and their mean.
    cdef Py_ssize_t total = (allocate(&w, NULL, n, n, d) + (n + 1) * row_bytes
                             + n * OTHER_BYTES_PER_ROW)
    if include_blas:
        # dgemm packs both matrices.
        total += ((min(QUERY_BLOCK, n) + min(TARGET_BLOCK, n)) * row_bytes
                  + BLAS_BYTES)
    return total


def ward_linkage(X):
    """
    Ward linkage of the rows of X, without the distance matrix.

    Parameters
    ----------
    X : ndarray, shape (n, d)
        Observations, float64, any strides; n >= 2, d >= 1.

    Returns
    -------
    Z : ndarray, shape (n - 1, 4), or None
        The linkage matrix. None if n is 2**28 or more, or if squared
        distances could overflow or underflow.

    Raises
    ------
    ValueError
        If X has a non-finite value.
    """
    cdef Py_ssize_t n, d, i, k
    n, d = X.shape
    if n < 2 or d < 1:
        raise ValueError("ward_linkage needs at least 2 observations and "
                         "1 feature")
    if n >= MAX_ROWS:
        return None
    cdef const double[:, ::1] rows = np.ascontiguousarray(X)

    # Find duplicate rows.
    hashes = np.empty(n, dtype=np.uint64)
    cdef uint64_t[::1] hashes_view = hashes
    cdef int status
    with nogil:
        status = hash_rows(rows, hashes_view)
    if status != 0:
        raise ValueError("The condensed distance matrix must contain only "
                         "finite values.")
    order = np.argsort(hashes, kind='stable')
    index = np.arange(n, dtype=np.intc)
    first = index.copy()
    cdef const np.intp_t[::1] order_view = order
    cdef int[::1] first_view = first
    with nogil:
        find_duplicates(rows, hashes_view, order_view, first_view)
    duplicates = np.flatnonzero(first != index)
    # One cluster per distinct row, in the order of the hashes. In sorted data,
    # almost every candidate would beat the current best ones.
    cdef const np.intp_t[::1] distinct = order[first[order] == order]
    cdef const np.intp_t[::1] counts = np.bincount(first, minlength=n)
    max_row = index.copy()
    np.maximum.at(max_row, first, index)
    cdef const int[::1] max_row_view = max_row
    cdef Py_ssize_t n_distinct = distinct.shape[0], n_duplicates = n - n_distinct

    # Merge the duplicates at height 0, in index order as in nn_chain.
    merges = np.empty((2, n - 1), dtype=np.intc)
    heights = np.zeros(n - 1)
    merges[0, :n_duplicates] = first[duplicates]
    merges[1, :n_duplicates] = duplicates
    cdef int[:, ::1] merges_view = merges
    cdef double[::1] heights_view = heights

    cdef Ward w
    buffer = np.zeros(allocate(&w, NULL, n_distinct, n, d) // 8)
    allocate(&w, np.PyArray_DATA(buffer), n_distinct, n, d)
    cdef double[::1] mean = np.zeros(d)
    cdef const double[::1] direction = np.random.default_rng(0).standard_normal(d)
    cdef double v, scale = 0.0, norm2
    cdef Cluster *cluster
    if n_distinct > 1:
        w.d = d
        w.n_slots = w.n_clusters = w.next_id = <int>n_distinct
        w.n_merges = 0
        w.max_size = 1.0
        w.max_offset = w.max_error = 0.0
        w.cost_error = 2.0 * (d + 10) * EPS
        w.product_error = 8.0 * d + 128.0
        w.rows = &rows[0, 0]
        w.mean = &mean[0]
        w.merge_a = &merges_view[0, n_duplicates]
        w.merge_b = &merges_view[1, n_duplicates]
        w.merge_height = &heights_view[n_duplicates]
        memcpy(w.direction, &direction[0], d * sizeof(double))
        with nogil:
            # Averaging differences to one row avoids overflow for large offsets.
            for i in range(n_distinct):
                v = <double>counts[distinct[i]] / n
                for k in range(d):
                    mean[k] += v * (rows[distinct[i], k] - rows[0, k])
            for k in range(d):
                mean[k] += rows[0, k]
            for i in range(2 * n_distinct - 1):
                w.parent[i] = <int>i
                w.slot_of[i] = <int>i if i < n_distinct else -1
            for i in range(n_distinct):
                cluster = &w.clusters[i]
                cluster.id = <int>i
                cluster.row = <int>distinct[i]
                cluster.max_row = max_row_view[cluster.row]
                cluster.nn_id = -1
                cluster.size = counts[cluster.row]
                w.max_size = max(w.max_size, cluster.size)
                w.half_inv_size[i] = 0.5 / cluster.size
                norm2 = 0.0
                for k in range(d):
                    v = rows[cluster.row, k] - mean[k]
                    w.centroid[i * d + k] = v
                    norm2 += v * v
                    if not fabs(v) <= scale:
                        scale = fabs(v) if v == v else INFINITY
                w.row_norm2[cluster.row] = norm2
                set_norm2_low(&w, <int>i, norm2)
        if not SCALE_MIN <= scale <= SCALE_MAX:
            return None
        with nogil:
            run(&w)

    Z = np.empty((n - 1, 4))
    order_view = np.argsort(heights, kind='stable')
    cdef int[::1] parent = np.arange(2 * n - 1, dtype=np.intc)
    cdef double[:, ::1] Z_view = Z
    with nogil:
        label(merges_view, heights_view, order_view, parent, Z_view)
    return Z

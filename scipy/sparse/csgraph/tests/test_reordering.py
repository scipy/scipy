import numpy as np
from numpy.testing import assert_equal
from scipy.sparse.csgraph import reverse_cuthill_mckee, structural_rank
from scipy.sparse import csc_array, csr_array, coo_array


def test_graph_reverse_cuthill_mckee():
    A = np.array([[1, 0, 0, 0, 1, 0, 0, 0],
                [0, 1, 1, 0, 0, 1, 0, 1],
                [0, 1, 1, 0, 1, 0, 0, 0],
                [0, 0, 0, 1, 0, 0, 1, 0],
                [1, 0, 1, 0, 1, 0, 0, 0],
                [0, 1, 0, 0, 0, 1, 0, 1],
                [0, 0, 0, 1, 0, 0, 1, 0],
                [0, 1, 0, 0, 0, 1, 0, 1]], dtype=int)

    graph = csr_array(A)
    perm = reverse_cuthill_mckee(graph)
    correct_perm = np.array([6, 3, 7, 5, 1, 2, 4, 0])
    assert_equal(perm, correct_perm)

    # Test int64 indices input
    graph.indices = graph.indices.astype('int64')
    graph.indptr = graph.indptr.astype('int64')
    perm = reverse_cuthill_mckee(graph, True)
    assert_equal(perm, correct_perm)


def test_graph_reverse_cuthill_mckee_ordering():
    data = np.ones(63,dtype=int)
    rows = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2,
                2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5,
                6, 6, 6, 7, 7, 7, 7, 8, 8, 8, 8, 9, 9,
                9, 10, 10, 10, 10, 10, 11, 11, 11, 11,
                12, 12, 12, 13, 13, 13, 13, 14, 14, 14,
                14, 15, 15, 15, 15, 15])
    cols = np.array([0, 2, 5, 8, 10, 1, 3, 9, 11, 0, 2,
                7, 10, 1, 3, 11, 4, 6, 12, 14, 0, 7, 13,
                15, 4, 6, 14, 2, 5, 7, 15, 0, 8, 10, 13,
                1, 9, 11, 0, 2, 8, 10, 15, 1, 3, 9, 11,
                4, 12, 14, 5, 8, 13, 15, 4, 6, 12, 14,
                5, 7, 10, 13, 15])
    graph = csr_array((data, (rows,cols)))
    perm = reverse_cuthill_mckee(graph)
    correct_perm = np.array([12, 14, 4, 6, 10, 8, 2, 15,
                0, 13, 7, 5, 9, 11, 1, 3])
    assert_equal(perm, correct_perm)


def test_graph_structural_rank():
    # Test square matrix #1
    A = csc_array([[1, 1, 0],
                   [1, 0, 1],
                   [0, 1, 0]])
    assert_equal(structural_rank(A), 3)

    # Test square matrix #2
    rows = np.array([0,0,0,0,0,1,1,2,2,3,3,3,3,3,3,4,4,5,5,6,6,7,7])
    cols = np.array([0,1,2,3,4,2,5,2,6,0,1,3,5,6,7,4,5,5,6,2,6,2,4])
    data = np.ones_like(rows)
    B = coo_array((data,(rows,cols)), shape=(8,8))
    assert_equal(structural_rank(B), 6)

    #Test non-square matrix
    C = csc_array([[1, 0, 2, 0],
                   [2, 0, 4, 0]])
    assert_equal(structural_rank(C), 2)

    #Test tall matrix
    assert_equal(structural_rank(C.T), 2)


def test_graph_reverse_cuthill_mckee_large_neighborhood():
    # A unique degree-one seed leads to a hub whose neighbors occur
    # in descending degree order, with many ties in each degree group.
    k = 128
    high = np.arange(3, k + 3)
    low = np.arange(k + 3, 2*k + 3)
    seed = 2*k + 3
    rows = np.repeat([0, 1, 2], [2*k + 1, 2*k, k])
    cols = np.concatenate([high, low, [seed], high, low, high])
    graph = csr_array((np.ones(rows.size), (rows, cols)),
                      shape=(seed + 1, seed + 1))
    graph = graph + graph.T
    expected = np.concatenate([[2, 1], high[::-1], low[::-1], [0, seed]])

    for dtype in (np.int32, np.int64):
        for fmt in ('csr', 'csc'):
            g = graph.asformat(fmt).copy()
            g.indices = g.indices.astype(dtype)
            g.indptr = g.indptr.astype(dtype)
            perm = reverse_cuthill_mckee(g, symmetric_mode=True)
            assert_equal(perm, expected)


def test_graph_reverse_cuthill_mckee_empty():
    for dtype in (np.int32, np.int64):
        g = csr_array((0, 0))
        g.indices = g.indices.astype(dtype)
        g.indptr = g.indptr.astype(dtype)
        perm = reverse_cuthill_mckee(g, symmetric_mode=True)
        assert_equal(perm, np.empty(0, dtype=dtype))
        assert perm.dtype == dtype


def test_graph_reverse_cuthill_mckee_dense_neighborhood():
    # A full graph discovers every node on the first expansion.
    n = 64
    rows = np.repeat(np.arange(n), n)
    cols = np.tile(np.arange(n), n)
    g = csr_array((np.ones(rows.size), (rows, cols)), shape=(n, n))
    seed = np.argsort(np.full(n, n + 1, dtype=g.indices.dtype))[0]
    expected = np.r_[seed, np.delete(np.arange(n), seed)][::-1]
    assert_equal(reverse_cuthill_mckee(g, symmetric_mode=True), expected)

    # Diagonal holes force a miss in the direct probe.
    g = csr_array(np.ones((n, n)) - np.eye(n))
    seed = np.argsort(np.full(n, n - 1, dtype=g.indices.dtype))[0]
    expected = np.r_[seed, np.delete(np.arange(n), seed)][::-1]
    assert_equal(reverse_cuthill_mckee(g, symmetric_mode=True), expected)


def test_graph_reverse_cuthill_mckee_unique_seed_wide_degree_range():
    n = 8192
    low = np.arange(2, 35)
    leaves = np.arange(35, n - 1)
    rows = np.concatenate(([1, 1], np.ones(low.size, dtype=int),
                           np.zeros(low.size + leaves.size, dtype=int),
                           leaves))
    cols = np.concatenate(([0, n - 1], low, low, leaves,
                           np.roll(leaves, -1)))
    g = csr_array((np.ones(rows.size), (rows, cols)), shape=(n, n))
    g = g + g.T
    expected = np.concatenate((leaves[::-1], [0], low[::-1], [1, n - 1]))
    assert_equal(reverse_cuthill_mckee(g, symmetric_mode=True), expected)


def test_graph_reverse_cuthill_mckee_unique_seed_disconnected():
    # Vertex zero is isolated; the remaining component is a path with
    # self-loops. After visiting zero, the original seed tie order matters.
    n = 4096
    rows = np.concatenate((np.arange(1, n - 1), np.arange(1, n)))
    cols = np.concatenate((np.arange(2, n), np.arange(1, n)))
    g = csr_array((np.ones(rows.size), (rows, cols)), shape=(n, n))
    g = g + g.T
    degree = np.diff(g.indptr) + (g.diagonal() != 0)
    seed = np.argsort(degree)[1]
    path = np.arange(1, n)
    if seed == n - 1:
        path = path[::-1]
    expected = np.concatenate((path[::-1], [0]))
    assert_equal(reverse_cuthill_mckee(g, symmetric_mode=True), expected)


def test_graph_reverse_cuthill_mckee_dense_unsorted():
    # Some direct probes succeed even when other rows are unsorted.
    # Neighbor ties must preserve the input row's traversal order.
    n = 64
    degree = np.full(n, n + 1, dtype=np.int32)
    degree[0] += 1
    indices = np.r_[np.arange(n - 1, -1, -1), 0,
                    np.tile(np.arange(n - 1, -1, -1), n - 1)]
    indptr = np.r_[0, 1 + n * np.arange(1, n + 1)]
    seed = np.argsort(degree)[0]
    remaining = np.arange(1, n)
    expected = np.r_[0, remaining[remaining != seed], seed]
    for dtype in (np.int32, np.int64):
        g = csr_array((np.ones(indices.size), indices.astype(dtype),
                       indptr.astype(dtype)), shape=(n, n))
        assert_equal(reverse_cuthill_mckee(g, symmetric_mode=True), expected)

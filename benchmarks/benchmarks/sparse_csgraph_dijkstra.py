"""benchmarks for the scipy.sparse.csgraph module"""
import numpy as np
import scipy.sparse

from .common import Benchmark, safe_import, is_xslow

with safe_import():
    from scipy.sparse.csgraph import dijkstra, shortest_path


class Dijkstra(Benchmark):
    params = [
        [30, 300, 900],
        [True, False],
        ['random', 'star']
    ]
    param_names = ['n', 'min_only', 'format']

    def setup(self, n, min_only, format):
        rng = np.random.default_rng(1234)
        if format == 'random':
            # make a random connectivity matrix
            data = scipy.sparse.rand(n, n, density=0.2, format='lil',
                                     random_state=42, dtype=np.bool_)
            data.setdiag(np.zeros(n, dtype=np.bool_))
            self.data = data
        elif format == 'star':
            rows = [0 for i in range(n - 1)] + [i + 1 for i in range(n - 1)]
            cols = [i + 1 for i in range(n - 1)] + [0 for i in range(n - 1)]
            weights = [i + 1 for i in range(n - 1)] * 2
            self.data = scipy.sparse.csr_array((weights, (rows, cols)),
                                                shape=(n, n))
        # choose some random vertices
        v = np.arange(n)
        rng.shuffle(v)
        self.indices = v[:int(n*.1)]

    def time_dijkstra_multi(self, n, min_only, format):
        dijkstra(self.data,
                 directed=False,
                 indices=self.indices,
                 min_only=min_only)


class DijkstraDensity(Benchmark):
    """
    Benchmark performance of Dijkstra, adapted from [^1]

    [^1]: https://github.com/scipy/scipy/pull/20717#issuecomment-2562795171
    """
    params = [
        [10, 100, 1000],
        [0.1, 0.3, 0.5, 0.9],
    ]
    param_names = ["n", "density"]

    def setup(self, n, density):
        if n >= 1000 and not is_xslow():
            raise NotImplementedError("skipped")

        rng = np.random.default_rng(42)
        self.graph = scipy.sparse.random_array(
            shape=(n, n),
            density=density,
            format='csr',
            rng=rng,
            data_sampler=lambda size: rng.integers(100, size=size, dtype=np.uint32),
        )


    def time_test_shortest_path(self, n, density):
        shortest_path(self.graph, method="D", directed=False)


def _sparse_graph(n, kind, weights):
    """Construct sparse graphs without allocating a dense connectivity array."""
    rng = np.random.default_rng(1234)
    vertices = np.arange(n, dtype=np.int32)
    if kind == 'random':
        # A cycle guarantees reachability; seven extra edges per vertex give
        # a broad queue frontier without increasing density with graph size.
        rows = np.repeat(vertices, 8)
        cols = rng.integers(n, size=8 * n, dtype=np.int32)
        cols[::8] = (vertices + 1) % n
    elif kind == 'grid':
        width = int(np.sqrt(n))
        horizontal = vertices[(vertices % width != width - 1)
                              & (vertices + 1 < n)]
        vertical = vertices[vertices + width < n]
        starts = np.concatenate((horizontal, vertical))
        ends = np.concatenate((horizontal + 1, vertical + width))
        rows = np.concatenate((starts, ends))
        cols = np.concatenate((ends, starts))
    elif kind == 'star':
        leaves = vertices[1:]
        rows = np.concatenate((np.zeros(n - 1, dtype=np.int32), leaves))
        cols = np.concatenate((leaves, np.zeros(n - 1, dtype=np.int32)))
    else:
        raise ValueError(f"Unknown graph kind: {kind}")

    data = rng.uniform(0.25, 1.0, size=rows.size)
    graph = scipy.sparse.csr_array((data, (rows, cols)), shape=(n, n))
    if weights == 'unit':
        # Fill after CSR construction so coalesced duplicate edges also have
        # weight one. 'unweighted' deliberately retains nonuniform data.
        graph.data.fill(1)
    return graph


class DijkstraSparse(Benchmark):
    """Large sparse workloads, including implicit and explicit unit weights."""

    params = [
        ['random', 'grid', 'star'],
        ['random', 'unit', 'unweighted'],
    ]
    param_names = ['kind', 'weights']

    def setup(self, kind, weights):
        n = 100_000
        self.graph = _sparse_graph(n, kind, weights)
        self.indices = np.linspace(0, n - 1, 16, dtype=np.int32)
        self.unweighted = weights == 'unweighted'

    def time_single_source(self, kind, weights):
        dijkstra(self.graph, indices=0, unweighted=self.unweighted)

    def time_multiple_sources(self, kind, weights):
        dijkstra(self.graph, indices=self.indices, unweighted=self.unweighted)

    def time_min_only(self, kind, weights):
        dijkstra(self.graph, indices=self.indices, unweighted=self.unweighted,
                 min_only=True)


class DijkstraLimited(Benchmark):
    """Include transpose preparation, bounded search, and path reconstruction."""

    params = [
        ['random', 'unit', 'unweighted'],
        [0, 4, np.inf],
    ]
    param_names = ['weights', 'limit']

    def setup(self, weights, limit):
        self.graph = _sparse_graph(100_000, 'grid', weights)
        self.unweighted = weights == 'unweighted'

    def time_dijkstra(self, weights, limit):
        dijkstra(self.graph, indices=50_000, directed=False,
                 unweighted=self.unweighted, limit=limit,
                 return_predecessors=True)


class DijkstraDuplicateSources(Benchmark):
    """Repeated source indices must not cause repeated adjacency scans."""

    params = [[1, 16, 256]]
    param_names = ['repeats']

    def setup(self, repeats):
        self.graph = _sparse_graph(100_000, 'star', 'random')
        self.indices = np.tile(np.array([0, 99_999], dtype=np.int32), repeats)

    def time_min_only(self, repeats):
        dijkstra(self.graph, indices=self.indices, min_only=True,
                 return_predecessors=True)

"""benchmarks for the scipy.sparse.csgraph module"""
import numpy as np
import scipy.sparse

from .common import Benchmark, require_memory, safe_import

with safe_import():
    from scipy.sparse.csgraph import (laplacian, connected_components,
                                       reverse_cuthill_mckee)


class Laplacian(Benchmark):
    params = [
        [30, 300, 900],
        ['dense', 'coo', 'csc', 'csr', 'dia'],
        [True, False]
    ]
    param_names = ['n', 'format', 'normed']

    def setup(self, n, format, normed):
        data = scipy.sparse.rand(9, n, density=0.5, rng=42).toarray()
        data = np.vstack((data, data))
        diags = list(range(-9, 0)) + list(range(1, 10))
        A = scipy.sparse.spdiags(data, diags, n, n)
        if format == 'dense':
            self.A = A.toarray()
        else:
            self.A = A.asformat(format)

    def time_laplacian(self, n, format, normed):
        laplacian(self.A, normed=normed)

class StronglyConnectedComponents(Benchmark):
    params = [["random", "single_scc", "chain"]]
    param_names = ["kind"]

    def setup(self, kind):
        n = 1_000_000
        rng = np.random.default_rng(42)
        if kind == "random":
            # measured 3.2 GB: 100*n nnz at ~32 B each (int32 indices)
            require_memory(32 * 100 * n)
            self.G = scipy.sparse.random_array(
                shape=(n, n),
                density=100 / n,
                format="csr",
                rng=rng,
            )
        elif kind == "single_scc":
            # measured 4.0 GB: 100*n nnz at ~40 B each (int64 indices, COO build)
            require_memory(40 * 100 * n)
            # Hamiltonian cycle (one giant SCC) plus random edges.
            perm = rng.permutation(n)
            row = np.concatenate([perm, rng.integers(0, n, size=99 * n)])
            col = np.concatenate([np.roll(perm, -1), rng.integers(0, n, size=99 * n)])
            self.G = scipy.sparse.csr_array(
                (np.ones(len(row)), (row, col)), shape=(n, n)
            )
        elif kind == "chain":
            row = np.arange(n - 1)
            self.G = scipy.sparse.csr_array(
                (np.ones(n - 1), (row, row + 1)), shape=(n, n)
            )

    def time_strongly_connected_components(self, kind):
        connected_components(self.G, directed=True, connection="strong")


class ReverseCuthillMcKee(Benchmark):
    params = [['hub', 'grid'], [32, 128]]
    param_names = ['kind', 'size']

    def setup(self, kind, size):
        if kind == 'hub':
            k = size**2
            rows = np.repeat([0, 1], [2*k, k])
            cols = np.concatenate([np.arange(2, 2*k + 2),
                                   np.arange(2, k + 2)])
            g = scipy.sparse.csr_array(
                (np.ones(rows.size), (rows, cols)), shape=(2*k + 2, 2*k + 2)
            )
            self.graph = g + g.T
        else:
            line = scipy.sparse.diags_array(
                [np.ones(size - 1)] * 2, offsets=[-1, 1]
            )
            identity = scipy.sparse.eye_array(size)
            self.graph = (scipy.sparse.kron(identity, line)
                          + scipy.sparse.kron(line, identity)).tocsr()

    def time_reverse_cuthill_mckee(self, kind, size):
        reverse_cuthill_mckee(self.graph, symmetric_mode=True)


class ReverseCuthillMcKeeDense(Benchmark):
    params = [512, 2048]
    param_names = ['n']

    def setup(self, n):
        # Construct sorted CSR directly, including the diagonal.
        indices = np.tile(np.arange(n, dtype=np.int32), n)
        indptr = np.arange(n + 1, dtype=np.int32) * n
        self.graph = scipy.sparse.csr_array(
            (np.ones(n*n, dtype=np.int8), indices, indptr), shape=(n, n)
        )
        # Establish sortedness before timing.
        assert self.graph.has_sorted_indices

    def time_reverse_cuthill_mckee(self, n):
        reverse_cuthill_mckee(self.graph, symmetric_mode=True)


    def time_reverse_cuthill_mckee_cold(self, n):
        # Do not carry a cached sortedness result across timed calls.
        if hasattr(self.graph, '_has_sorted_indices'):
            del self.graph._has_sorted_indices
        reverse_cuthill_mckee(self.graph, symmetric_mode=True)

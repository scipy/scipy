import warnings

import numpy as np

from .common import Benchmark, XPBenchmark, is_xslow, safe_import

with safe_import():
    from scipy.cluster.hierarchy import linkage, is_isomorphic
    from scipy.cluster.vq import kmeans, kmeans2, vq, whiten


class Linkage(XPBenchmark):
    method = ['single', 'complete', 'average', 'weighted', 'centroid', 'median', 'ward']
    param_names = (*XPBenchmark.param_names, "size", "columns", "method")
    if is_xslow():
        size = [100, 180, 325, 585, 1054, 1898, 3420, 6162, 11101, 20000]
    else:
        size = [2000]
    columns = [2, 10, 50]
    params = (*XPBenchmark.params, size, columns, method)

    def setup(self, backend, size, columns, method):
        if columns != 2 and method != 'ward':
            # Only 'ward' depends on the number of columns beyond `pdist`.
            raise NotImplementedError("Skipping columns for this method")
        super().setup(backend, linkage, static_argnames="method")

        rng = np.random.default_rng(0)
        y = self.xp.asarray(rng.standard_normal((size, columns)))
        self.y = self.synchronize(y)

        if self.warmup:
            self.func(self.y, method=method)

    def time_linkage(self, backend, size, columns, method):
        self.func(self.y, method=method)

    def peakmem_linkage(self, backend, size, columns, method):
        self.func(self.y, method=method)


class WardSlowCases(Benchmark):
    # Data that take more work than random points. Many clusters share a nearest
    # neighbor: because of equal distances, or in 'hub' because one point is close
    # to all others. In 'gaps', points on a line with growing gaps, few clusters
    # can be merged at a time. The shapes are such that no distance matrix is
    # computed.
    params = [['simplex', 'signs', 'one-hot', 'binary', 'grid', 'hub', 'gaps']]
    param_names = ['kind']

    def setup(self, kind):
        rng = np.random.default_rng(0)
        if kind == 'simplex':
            X = np.repeat(np.eye(700), 5, axis=0)
        elif kind == 'signs':
            X = np.vstack([c * np.eye(400) for c in (1, -1, 2, -2, 3, -3)])
        elif kind == 'one-hot':
            X = np.hstack([np.eye(40)[rng.integers(0, 40, 2500)]
                           for _ in range(3)])
        elif kind == 'binary':
            X = rng.integers(0, 2, (2500, 32)).astype(np.float64)
        elif kind == 'hub':
            X = rng.standard_normal((3000, 256))
            X *= (rng.uniform(1, 1.1, (3000, 1))
                  / np.linalg.norm(X, axis=1, keepdims=True))
            X[0] = 0
        elif kind == 'gaps':
            X = np.cumsum(np.arange(1.0, 10_001.0))[:, np.newaxis]
        else:
            X = np.indices((50, 50)).reshape(2, -1).T.astype(np.float64)
        self.X = X

    def time_ward(self, kind):
        linkage(self.X, method='ward')

    def peakmem_ward(self, kind):
        linkage(self.X, method='ward')


class IsIsomorphic(XPBenchmark):
    NCLUSTERS = 5
    # This is very slow and memory intensive, but necessary to
    # let _most_ backends approach O(n*logn) behaviour.
    # Note: memory usage = 16 * nobs
    if is_xslow():
        nobs = [100, 1_000, 10_000, 100_000, 1_000_000, 10_000_000, 100_000_000]
    else:
        nobs = [100, 100_000]
    # Skip cpu backends for nobs greater than this.
    # They should all have reached O(n*logn) behaviour by then.
    CPU_MAX_OBS = 1_000_000

    param_names = (*XPBenchmark.param_names, "nobs")
    params = (*XPBenchmark.params, nobs)

    def setup(self, backend, nobs):
        use_cuda = backend == "cupy" or backend.endswith(":cuda")
        if not use_cuda and nobs > self.CPU_MAX_OBS:
            raise NotImplementedError("Skipping huge size on CPU")

        super().setup(backend, is_isomorphic)

        rng = np.random.default_rng(0)
        a = self.xp.asarray(rng.integers(0, self.NCLUSTERS, size=nobs))
        p = self.xp.asarray(rng.permutation(self.NCLUSTERS))
        b = self.xp.take(p, a)
        self.a, self.b = self.synchronize(a, b)

        if self.warmup:
            self.func(self.a, self.b)

    def time_is_isomorphic(self, backend, nobs):
        self.func(self.a, self.b)


class KMeans(Benchmark):
    params = [2, 10, 50]
    param_names = ['k']

    def __init__(self):
        self.rng = np.random.default_rng(0)
        self.obs = self.rng.random((1000, 5))

    def time_kmeans(self, k):
        kmeans(self.obs, k, iter=10, rng=self.rng)


class KMeans2(Benchmark):
    params = [[2, 10, 50], ['random', 'points', '++']]
    param_names = ['k', 'init']

    def __init__(self):
        self.rng = np.random.default_rng(0)
        self.obs = self.rng.random((1000, 5))

    def time_kmeans2(self, k, init):
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                ("One of the clusters is empty. Re-run kmeans with a "
                 "different initialization"),
                UserWarning)
            kmeans2(self.obs, k, minit=init, iter=10, rng=self.rng)


class VQ(Benchmark):
    params = [[2, 10, 50], ['float32', 'float64']]
    param_names = ['k', 'dtype']

    def __init__(self):
        rnd = np.random.RandomState(0)
        self.data = rnd.rand(5000, 5)
        self.cbook_source = rnd.rand(50, 5)

    def setup(self, k, dtype):
        self.obs = self.data.astype(dtype)
        self.cbook = self.cbook_source[:k].astype(dtype)

    def time_vq(self, k, dtype):
        vq(self.obs, self.cbook)


class Whiten(XPBenchmark):
    if is_xslow():
        shape = [(10, 10), (32, 32), (100, 100), (320, 320),
                 (1000, 1000), (3200, 3200), (10_000, 10_000)]
    else:
        shape = [(10, 10), (100, 100)]

    param_names = (*XPBenchmark.param_names, "shape")
    params = (*XPBenchmark.params, shape)

    def setup(self, backend, shape):
        super().setup(backend, whiten, static_argnames="check_finite")

        rng = np.random.default_rng(0)
        obs = self.xp.asarray(rng.uniform(0, 100.0, size=shape))
        self.obs = self.synchronize(obs)

        if self.warmup:
            self.func(self.obs, check_finite=False)

    def time_whiten(self, backend, shape):
        self.func(self.obs, check_finite=False)

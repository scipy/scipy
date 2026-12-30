from itertools import product

import numpy as np

from .common import Benchmark, safe_import

with safe_import():
    import scipy.signal as signal
    from scipy import fft


class Resample(Benchmark):

    # Some slow (prime), some fast (in radix)
    param_names = ['N', 'num']
    params = [[977, 9973, 2 ** 14, 2 ** 16]] * 2

    def setup(self, N, num):
        x = np.linspace(0, 10, N, endpoint=False)
        self.y = np.cos(-x**2/6.0)

    def time_complex(self, N, num):
        signal.resample(self.y + 0j, num)

    def time_real(self, N, num):
        signal.resample(self.y, num)


class CalculateWindowedFFT(Benchmark):

    def setup(self):
        rng = np.random.default_rng(5678)
        # Create some long arrays for computation
        x = rng.standard_normal(2**20)
        y = rng.standard_normal(2**20)
        self.x = x
        self.y = y

    def time_welch(self):
        signal.welch(self.x)

    def time_csd(self):
        signal.csd(self.x, self.y)

    def time_periodogram(self):
        signal.periodogram(self.x)

    def time_spectrogram(self):
        signal.spectrogram(self.x)

    def time_coherence(self):
        signal.coherence(self.x, self.y)


class Convolve2D(Benchmark):
    param_names = ['mode', 'boundary']
    params = [
        ['full', 'valid', 'same'],
        ['fill', 'wrap', 'symm']
    ]

    def setup(self, mode, boundary):
        rng = np.random.default_rng(1234)
        # sample a bunch of pairs of 2d arrays
        pairs = []
        for ma, na, mb, nb in product((8, 13, 30, 36), repeat=4):
            a = rng.standard_normal((ma, na))
            b = rng.standard_normal((mb, nb))
            pairs.append((a, b))
        self.pairs = pairs

    def time_convolve2d(self, mode, boundary):
        for a, b in self.pairs:
            if mode == 'valid':
                if b.shape[0] > a.shape[0] or b.shape[1] > a.shape[1]:
                    continue
            signal.convolve2d(a, b, mode=mode, boundary=boundary)

    def time_correlate2d(self, mode, boundary):
        for a, b in self.pairs:
            if mode == 'valid':
                if b.shape[0] > a.shape[0] or b.shape[1] > a.shape[1]:
                    continue
            signal.correlate2d(a, b, mode=mode, boundary=boundary)


class FFTConvolve(Benchmark):
    # Square-ish cross product of small/medium sizes (a >= b), plus a
    # large-signal / small-kernel (FIR) sweep: fixed small/medium kernels
    # against signal lengths from a few thousand up to 100k. The FIR regime is
    # where overlap-add (oaconvolve) is expected to beat both direct convolve
    # and a single big FFT (fftconvolve); the small/medium grid is where the
    # pure-Python overlap-add overhead currently dominates (see gh-24834).
    _sizes = (8, 36, 65, 151, 500, 2000, 4000)
    _grid = [(a, b) for a, b in product(_sizes, repeat=2) if a >= b]
    # Build the FIR sweep with an explicit loop (not a comprehension) so we can
    # dedup against _grid: class-body comprehensions can't see class variables
    # in their body, only in the outermost iterable.
    _all_sizes = list(_grid)
    for _n in (2000, 4000, 8000, 20000, 100000):
        for _m in (65, 512, 2000):
            if _n > _m and (_n, _m) not in _all_sizes:
                _all_sizes.append((_n, _m))
    del _n, _m
    param_names = ["mode", "size"]
    params = [
        ["full", "valid", "same"],
        _all_sizes,
    ]

    def setup(self, mode, size):
        rng = np.random.default_rng(1234)
        self.a = rng.standard_normal(size[0])
        self.b = rng.standard_normal(size[1])

    def time_fftconvolve_1d(self, mode, size):
        signal.fftconvolve(self.a, self.b, mode=mode)

    def time_oaconvolve_1d(self, mode, size):
        signal.oaconvolve(self.a, self.b, mode=mode)


class OAConvolveND(Benchmark):
    # Convolve one axis of an N-D array, batching over the rest.
    param_names = ["mode", "shape_axis"]
    params = [
        ["full", "valid", "same"],
        [((64, 20000), 1), ((20000, 64), 0), ((16, 100000), 1)],
    ]

    def setup(self, mode, shape_axis):
        shape, axis = shape_axis
        rng = np.random.default_rng(1234)
        self.a = rng.standard_normal(shape)
        kshape = list(shape)
        kshape[axis] = 65
        self.b = rng.standard_normal(tuple(kshape))
        self.axis = axis

    def time_oaconvolve_nd(self, mode, shape_axis):
        signal.oaconvolve(self.a, self.b, mode=mode, axes=[self.axis])

    def time_fftconvolve_nd(self, mode, shape_axis):
        signal.fftconvolve(self.a, self.b, mode=mode, axes=[self.axis])


class OAConvolveWorkers(Benchmark):
    param_names = ["case", "dtype", "workers"]
    params = [
        [((8192,), 65, 0), ((1000000,), 65, 0),
         ((1000000,), 512, 0), ((1000000,), 2000, 0),
         ((64, 20000), 65, 1), ((20000, 64), 65, 0),
         ((16, 100000), 512, 1)],
        ["float64", "complex128"],
        [1, 2],
    ]

    def setup(self, case, dtype, workers):
        shape, kernel, self.axis = case
        kshape = list(shape)
        kshape[self.axis] = kernel
        rng = np.random.default_rng(42)
        self.a = rng.standard_normal(shape)
        self.b = rng.standard_normal(kshape)
        if dtype == "complex128":
            self.a = self.a + 1j*rng.standard_normal(shape)
            self.b = self.b + 1j*rng.standard_normal(kshape)

    def time_oaconvolve(self, case, dtype, workers):
        with fft.set_workers(workers):
            signal.oaconvolve(self.a, self.b, axes=self.axis)


class ConvolveMethod(Benchmark):
    # convolve() dispatch per method across the 1-D FIR grid. 'oa' is the
    # explicit overlap-add path (gh-24834); 'auto' is the predicted default
    # (which selects direct/fft only — it does not auto-select 'oa').
    param_names = ["method", "size"]
    params = [
        ["auto", "direct", "fft", "oa"],
        [(n, 65) for n in (2000, 8000, 20000, 100000)],
    ]

    def setup(self, method, size):
        rng = np.random.default_rng(1234)
        self.a = rng.standard_normal(size[0])
        self.b = rng.standard_normal(size[1])

    def time_convolve_method(self, method, size):
        signal.convolve(self.a, self.b, method=method)


class Convolve(Benchmark):
    param_names = ['mode']
    params = [
        ['full', 'valid', 'same']
    ]

    def setup(self, mode):
        rng = np.random.default_rng(1234)
        # sample a bunch of pairs of 2d arrays
        pairs = {'1d': [], '2d': []}
        for ma, nb in product((1, 2, 8, 13, 30, 36, 50, 75), repeat=2):
            a = rng.standard_normal(ma)
            b = rng.standard_normal(nb)
            pairs['1d'].append((a, b))

        for n_image in [256, 512, 1024]:
            for n_kernel in [3, 5, 7]:
                x = rng.standard_normal((n_image, n_image))
                h = rng.standard_normal((n_kernel, n_kernel))
                pairs['2d'].append((x, h))
        self.pairs = pairs

    def time_convolve(self, mode):
        for a, b in self.pairs['1d']:
            if b.shape[0] > a.shape[0]:
                continue
            signal.convolve(a, b, mode=mode)

    def time_convolve2d(self, mode):
        for a, b in self.pairs['2d']:
            if mode == 'valid':
                if b.shape[0] > a.shape[0] or b.shape[1] > a.shape[1]:
                    continue
            signal.convolve(a, b, mode=mode)

    def time_correlate(self, mode):
        for a, b in self.pairs['1d']:
            if b.shape[0] > a.shape[0]:
                continue
            signal.correlate(a, b, mode=mode)

    def time_correlate2d(self, mode):
        for a, b in self.pairs['2d']:
            if mode == 'valid':
                if b.shape[0] > a.shape[0] or b.shape[1] > a.shape[1]:
                    continue
            signal.correlate(a, b, mode=mode)


class LTI(Benchmark):

    def setup(self):
        self.system = signal.lti(1.0, [1, 0, 1])
        self.t = np.arange(0, 100, 0.5)
        self.u = np.sin(2 * self.t)

    def time_lsim(self):
        signal.lsim(self.system, self.u, self.t)

    def time_step(self):
        signal.step(self.system, T=self.t)

    def time_impulse(self):
        signal.impulse(self.system, T=self.t)

    def time_bode(self):
        signal.bode(self.system)


class Upfirdn1D(Benchmark):
    param_names = ['up', 'down']
    params = [
        [1, 4],
        [1, 4]
    ]

    def setup(self, up, down):
        rng = np.random.default_rng(1234)
        # sample a bunch of pairs of 2d arrays
        pairs = []
        for nfilt in [8, ]:
            for n in [32, 128, 512, 2048]:
                h = rng.standard_normal(nfilt)
                x = rng.standard_normal(n)
                pairs.append((h, x))

        self.pairs = pairs

    def time_upfirdn1d(self, up, down):
        for h, x in self.pairs:
            signal.upfirdn(h, x, up=up, down=down)


class Upfirdn2D(Benchmark):
    param_names = ['up', 'down', 'axis']
    params = [
        [1, 4],
        [1, 4],
        [0, -1],
    ]

    def setup(self, up, down, axis):
        rng = np.random.default_rng(1234)
        # sample a bunch of pairs of 2d arrays
        pairs = []
        for nfilt in [8, ]:
            for n in [32, 128, 512]:
                h = rng.standard_normal(nfilt)
                x = rng.standard_normal((n, n))
                pairs.append((h, x))

        self.pairs = pairs

    def time_upfirdn2d(self, up, down, axis):
        for h, x in self.pairs:
            signal.upfirdn(h, x, up=up, down=down, axis=axis)


class FIRLS(Benchmark):
    param_names = ['n', 'edges']
    params = [
        [21, 101, 1001, 2001],
        [(0.1, 0.9), (0.01, 0.99)],
        ]

    def time_firls(self, n, edges):
        signal.firls(n, (0,) + edges + (1,), [1, 1, 0, 0])

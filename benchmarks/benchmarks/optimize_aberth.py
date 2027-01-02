import numpy as np

try:
    from scipy.optimize import aberth
except ImportError:
    aberth = None


class BenchmarkAberth:
    params = [10, 15, 20, 25]
    param_names = ["degree"]

    def setup(self, degree):
        if aberth is None:
            raise NotImplementedError("aberth is not available")

        rng = np.random.default_rng(12345)

        # Random real polynomials (scaled to [-1, 1] to prevent np.poly overflow)
        self.p_real = np.poly(rng.uniform(-1, 1, size=degree))

        # Random complex polynomials
        real = rng.uniform(-1, 1, size=degree)
        imag = rng.uniform(-1, 1, size=degree)
        self.p_complex = np.poly(real + 1j * imag)

    def time_aberth_real(self, degree):
        aberth(self.p_real, tol=1e-6, maxiter=300)

    def time_numpy_real(self, degree):
        np.roots(self.p_real)

    def time_aberth_complex(self, degree):
        aberth(self.p_complex, tol=1e-6, maxiter=300)

    def time_numpy_complex(self, degree):
        np.roots(self.p_complex)
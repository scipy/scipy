import itertools
import math

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_equal

from scipy import stats
from scipy.stats._axis_nan_policy import SmallSampleWarning


class TestGaffkeTest:

    # Reference values: P(D_0 lb + sum_i D_i x_i <= popmean) with
    # D ~ Dirichlet(1, ..., 1). For distinct values w = (lb, x_1, ..., x_n),
    # P(sum_i D_i w_i > y) = sum_i (w_i - y)_+^n / prod_{j != i} (w_i - w_j).
    # Computed with mpmath:
    #
    #     import mpmath as mp
    #     mp.mp.dps = 60
    #     def ref(x, lb, y):
    #         w = [mp.mpf(lb)] + [mp.mpf(v) for v in x]
    #         y, n = mp.mpf(y), len(w) - 1
    #         return 1 - mp.fsum(
    #             max(wi - y, 0)**n
    #             / mp.fprod(wi - wj for j, wj in enumerate(w) if j != i)
    #             for i, wi in enumerate(w))
    x1 = [0.1, 0.25, 0.4, 0.55, 0.7, 0.9]
    x2 = [0.3, 0.5, 0.6, 0.65, 0.8, 0.95, 0.99, 0.35, 0.45, 0.72]

    @pytest.mark.parametrize("x, popmean, ref", [
        (x1, 0.3, 0.14457764457764454),
        (x1, 0.05, 4.5093795093795102e-6),
        (x1, 0.6, 0.95608239497128384),
        (x2, 0.1, 2.00346745722531e-8),
        (x2, 0.02, 2.0515506761987167e-15),
    ])
    def test_reference_values(self, x, popmean, ref):
        x = np.asarray(x)
        res = stats.gaffke_test(x, popmean, alternative='greater')
        assert_allclose(res.pvalue, ref, rtol=1e-13)
        # The reflection x -> 1 - x swaps 'less' and 'greater'.
        res = stats.gaffke_test(1 - x, 1 - popmean, alternative='less')
        assert_allclose(res.pvalue, ref, rtol=1e-13)
        assert_allclose(res.statistic, np.mean(1 - x), rtol=1e-15)

    @pytest.mark.parametrize("n", [1, 2, 5, 10, 37, 200])
    @pytest.mark.parametrize("confidence_level", [0.8, 0.95, 0.999])
    def test_clopper_pearson(self, n, confidence_level):
        # For data at the two bounds, the interval is the Clopper-Pearson
        # interval.
        for k in sorted({0, 1, n // 2, n - 1, n}):
            x = np.r_[np.ones(k), np.zeros(n - k)]
            res = stats.gaffke_test(x, 0.5)
            ci = res.confidence_interval(confidence_level)
            ref = stats.binomtest(k, n).proportion_ci(confidence_level,
                                                      method='exact')
            assert_allclose([ci.low, ci.high], [ref.low, ref.high],
                            atol=1e-12)

    @pytest.mark.parametrize("alternative", ["two-sided", "less", "greater"])
    def test_pvalue_at_the_interval_ends(self, alternative):
        # The interval is the set of `popmean` that the test does not reject.
        rng = np.random.default_rng(1)
        x = rng.beta(2, 5, size=30)
        res = stats.gaffke_test(x, 0.3, alternative=alternative)
        ci = res.confidence_interval(0.9)
        if alternative != 'less':
            res = stats.gaffke_test(x, ci.low, alternative=alternative)
            assert_allclose(res.pvalue, 0.1, rtol=1e-9)
        if alternative != 'greater':
            res = stats.gaffke_test(x, ci.high, alternative=alternative)
            assert_allclose(res.pvalue, 0.1, rtol=1e-9)

    def test_small_alpha(self):
        # Relative accuracy far in the tails
        rng = np.random.default_rng(4)
        x = rng.beta(5, 2, size=50)
        confidence_level = 1 - 1e-12
        alpha = 1 - confidence_level  # not exactly 1e-12
        ci = stats.gaffke_test(x, 0.5).confidence_interval(confidence_level)
        res = stats.gaffke_test(x, ci.low, alternative='greater')
        assert_allclose(res.pvalue, alpha / 2, rtol=1e-12)
        res = stats.gaffke_test(x, ci.high, alternative='less')
        assert_allclose(res.pvalue, alpha / 2, rtol=1e-12)

    def test_alternatives(self):
        x = np.tile([0.8, 0.9, 0.7, 0.95, 0.85], 4)
        greater = stats.gaffke_test(x, 0.5, alternative='greater')
        less = stats.gaffke_test(x, 0.5, alternative='less')
        two_sided = stats.gaffke_test(x, 0.5)
        assert greater.pvalue < 0.05
        assert less.pvalue > 0.5
        assert_allclose(two_sided.pvalue, 2 * greater.pvalue, rtol=1e-15)

        ci = greater.confidence_interval()
        assert ci.high == 1.0 and 0 < ci.low < x.mean()
        ci = less.confidence_interval()
        assert ci.low == 0.0 and x.mean() < ci.high < 1

    def test_affine_invariance(self):
        rng = np.random.default_rng(2)
        x = rng.random(25)
        res1 = stats.gaffke_test(x, 0.4)
        res2 = stats.gaffke_test(3 * x - 7, 3 * 0.4 - 7, bounds=(-7, -4))
        assert_allclose(res1.pvalue, res2.pvalue, rtol=1e-10)
        ci1, ci2 = res1.confidence_interval(), res2.confidence_interval()
        assert_allclose([3 * ci1.low - 7, 3 * ci1.high - 7],
                        [ci2.low, ci2.high], atol=1e-11)

    @staticmethod
    def _type_one_error(values, p, n, popmean, alternative, alpha):
        """P(pvalue <= alpha) for a sample of `n` values from `values` with
        probabilities `p`, by enumeration of the count vectors."""
        total = 0.0
        for counts in itertools.product(range(n + 1), repeat=len(values)):
            if sum(counts) != n:
                continue
            x = np.repeat(values, counts)
            res = stats.gaffke_test(x, popmean, alternative=alternative)
            if res.pvalue <= alpha:
                log_pmf = math.lgamma(n + 1) + sum(
                    c * math.log(q) - math.lgamma(c + 1)
                    for c, q in zip(counts, p))
                total += math.exp(log_pmf)
        return total

    @pytest.mark.parametrize("p", [(0.5, 0.3, 0.2), (0.1, 0.8, 0.1),
                                   (0.05, 0.15, 0.8)])
    @pytest.mark.parametrize("n", [3, 8])
    @pytest.mark.parametrize("alternative", ["two-sided", "less", "greater"])
    def test_level(self, p, n, alternative):
        # The probability of a false rejection is at most alpha.
        values = np.array([0.0, 0.4, 1.0])
        popmean = values @ p
        for alpha in (0.05, 0.2):
            error = self._type_one_error(values, p, n, popmean, alternative,
                                         alpha)
            assert error <= alpha + 1e-12

    def test_edge_cases(self):
        # One observation
        assert stats.gaffke_test([0.3], 0.3).pvalue == 1.0
        # All observations at a bound
        ci = stats.gaffke_test(np.zeros(10), 0.5).confidence_interval()
        ref = stats.binomtest(0, 10).proportion_ci(method='exact')
        assert_allclose([ci.low, ci.high], [ref.low, ref.high], atol=1e-12)
        res = stats.gaffke_test(np.zeros(10), 0.0, alternative='greater')
        assert res.pvalue == 1.0
        res = stats.gaffke_test(np.ones(10), 1.0, alternative='less')
        assert res.pvalue == 1.0
        # `popmean` at the mean of the reference distribution. With the lower
        # bound added, the weights are 4 on 0 and 2 on 1, so the p-value is
        # the CDF of Beta(2, 4) at its mean, 1/3.
        x = np.r_[np.ones(2), np.zeros(3)]
        res = stats.gaffke_test(x, 1 / 3, alternative='greater')
        assert_allclose(res.pvalue, stats.beta.cdf(1 / 3, 2, 4), rtol=1e-12)
        # `popmean` outside the bounds
        assert stats.gaffke_test([0.5], -1, alternative='greater').pvalue == 0
        assert stats.gaffke_test([0.5], 2, alternative='greater').pvalue == 1
        # Small and large confidence levels
        x = np.linspace(0.1, 0.9, 50)
        res = stats.gaffke_test(x, 0.5)
        ci1 = res.confidence_interval(0.5)
        ci2 = res.confidence_interval(1 - 1e-9)
        assert ci2.low < ci1.low < x.mean() < ci1.high < ci2.high

    def test_integer_input(self):
        x = [4, 5, 3, 4, 4, 2, 5, 3, 4, 1]
        res_int = stats.gaffke_test(x, 3, bounds=(1, 5))
        res_float = stats.gaffke_test(np.asarray(x, dtype=np.float64), 3.0,
                                      bounds=(1.0, 5.0))
        assert_equal(res_int.statistic, res_float.statistic)
        assert_equal(res_int.pvalue, res_float.pvalue)

    def test_large_sample(self):
        # The width is asymptotically the width of the normal interval.
        rng = np.random.default_rng(3)
        x = rng.random(20_000)
        ci = stats.gaffke_test(x, 0.5).confidence_interval()
        half_width = stats.norm.ppf(0.975) * x.std() / math.sqrt(len(x))
        assert_allclose(ci.high - ci.low, 2 * half_width, rtol=0.01)

    @pytest.mark.parametrize("axis", [0, 1, -1, None])
    @pytest.mark.parametrize("alternative", ["two-sided", "less", "greater"])
    def test_axis(self, axis, alternative):
        rng = np.random.default_rng(5)
        x = rng.random((4, 6))
        res = stats.gaffke_test(x, 0.4, alternative=alternative, axis=axis)
        ci = res.confidence_interval()

        x_1d = (x.ravel()[np.newaxis] if axis is None
                else np.moveaxis(x, axis, -1))
        for i, xi in enumerate(x_1d):
            ref = stats.gaffke_test(xi, 0.4, alternative=alternative)
            ref_ci = ref.confidence_interval()
            idx = () if axis is None else i
            assert_equal(res.statistic[idx], ref.statistic)
            assert_equal(res.pvalue[idx], ref.pvalue)
            assert_equal(ci.low[idx], ref_ci.low)
            assert_equal(ci.high[idx], ref_ci.high)

    def test_keepdims(self):
        rng = np.random.default_rng(6)
        x = rng.random((3, 5, 4))
        res = stats.gaffke_test(x, 0.5, axis=1, keepdims=True)
        ci = res.confidence_interval()
        for attr in (res.statistic, res.pvalue, ci.low, ci.high):
            assert attr.shape == (3, 1, 4)

    def test_nan_policy(self):
        rng = np.random.default_rng(7)
        x = rng.random((3, 8))
        x[1, 2] = np.nan

        res = stats.gaffke_test(x, 0.5, axis=1)
        ci = res.confidence_interval()
        for attr in (res.statistic, res.pvalue, ci.low, ci.high):
            assert np.isnan(attr[1])
            assert not np.isnan(attr[0]) and not np.isnan(attr[2])

        res = stats.gaffke_test(x, 0.5, axis=1, nan_policy='omit')
        ci = res.confidence_interval()
        ref = stats.gaffke_test(x[1, ~np.isnan(x[1])], 0.5)
        ref_ci = ref.confidence_interval()
        assert_equal(res.pvalue[1], ref.pvalue)
        assert_equal(ci.low[1], ref_ci.low)
        assert_equal(ci.high[1], ref_ci.high)

        with pytest.raises(ValueError, match="The input contains nan"):
            stats.gaffke_test(x, 0.5, axis=1, nan_policy='raise')

    def test_empty(self):
        with pytest.warns(SmallSampleWarning):
            res = stats.gaffke_test([], 0.5)
        assert np.isnan(res.statistic) and np.isnan(res.pvalue)

    def test_input_validation(self):
        with pytest.raises(ValueError, match="within `bounds`"):
            stats.gaffke_test([0.5, 1.5], 0.5)
        with pytest.raises(ValueError, match="within `bounds`"):
            stats.gaffke_test([0.5, np.inf], 0.5)
        with pytest.raises(ValueError, match="`bounds` must be finite"):
            stats.gaffke_test([0.5], 0.5, bounds=(1, 0))
        with pytest.raises(ValueError, match="`bounds` must be finite"):
            stats.gaffke_test([0.5], 0.5, bounds=(0, np.inf))
        with pytest.raises(ValueError, match="`bounds` must be a pair"):
            stats.gaffke_test([0.5], 0.5, bounds=(0, 1, 2))
        with pytest.raises(ValueError, match="`popmean` must be"):
            stats.gaffke_test([0.5], [0.5, 0.6])
        with pytest.raises(ValueError, match="`popmean` must be"):
            stats.gaffke_test([0.5], np.nan)
        with pytest.raises(ValueError, match="`popmean` must be"):
            stats.gaffke_test([0.5], 'a')
        with pytest.raises(ValueError, match="`popmean` must be"):
            stats.gaffke_test([0.5], 0.5 + 1j)
        with pytest.raises(ValueError, match="`alternative` must be"):
            stats.gaffke_test([0.5], 0.5, alternative='both')
        res = stats.gaffke_test([0.5], 0.5)
        with pytest.raises(ValueError, match="`confidence_level` must be"):
            res.confidence_interval(1.5)

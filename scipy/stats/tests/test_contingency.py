import numpy as np
from numpy.testing import (assert_equal, assert_allclose)
import pytest
from pytest import raises as assert_raises
from  scipy._external import array_api_extra as xpx
from scipy._lib._array_api import is_numpy, make_xp_test_case
from scipy._lib._array_api_no_0d import xp_assert_close
from scipy._lib._util import _apply_over_batch
from scipy import stats
from scipy.special import xlogy
from scipy.stats.contingency import (margins, expected_freq, _chi2_contingency_2d,
                                     chi2_contingency, association)

from scipy._lib._array_api_no_0d import xp_assert_equal

lazy_xp_modules = [stats]
skip_xp_backends = pytest.mark.skip_xp_backends


@make_xp_test_case(margins)
class TestMargins:

    def test_1d(self, xp):
        a = xp.asarray([1])
        m = margins(a)
        assert_equal(len(m), 1)
        xp_assert_equal(m[0], xp.asarray([1]))

    def test_2d_trivial(self, xp):
        a = xp.asarray([[1]])
        m0, m1 = margins(a)
        xp_assert_equal(m0, xp.asarray([[1]]))
        xp_assert_equal(m1, xp.asarray([[1]]))

    def test_2d(self, xp):
        a = xp.reshape(xp.arange(12), (2, 6))
        m0, m1 = margins(a)
        xp_assert_equal(m0, xp.asarray([[15], [51]]))
        xp_assert_equal(m1, xp.asarray([[6, 8, 10, 12, 14, 16]]))

    def test_3d(self, xp):
        a = xp.reshape(xp.arange(24), (2, 3, 4))
        m0, m1, m2 = margins(a)
        xp_assert_equal(m0, xp.asarray([[[66]], [[210]]]))
        xp_assert_equal(m1, xp.asarray([[[60], [92], [124]]]))
        xp_assert_equal(m2, xp.asarray([[[60, 66, 72, 78]]]))


@make_xp_test_case(expected_freq)
class TestExpectedFreq:

    def test_1d(self, xp):
        obs = xp.asarray([1])
        xp_assert_close(expected_freq(obs), xp.asarray([1.0]))

    def test_3d(self, xp):
        observed = xp.asarray([[[2, 0], [0, 2]],
                                [[0, 2], [2, 0]],
                                [[1, 1], [1, 1]]])
        e = expected_freq(observed)
        xp_assert_close(e, xp.ones_like(e))

    def test_2d(self, xp):
        observed = xp.asarray([[10, 10, 20], [20, 20, 20]])
        e = expected_freq(observed)
        correct = xp.asarray([[12., 12., 16.], [18., 18., 24.]])
        xp_assert_close(e, correct)


@make_xp_test_case(chi2_contingency)
class TestChi2Contingency:
    def test_chi2_contingency_trivial(self, xp):
        # Some very simple tests for chi2_contingency.

        # A trivial case
        obs = xp.asarray([[1, 2], [1, 2]])
        chi2, p, dof, expected = chi2_contingency(obs, correction=False)
        xp_assert_equal(chi2, xp.asarray(0.0))
        xp_assert_equal(p, xp.asarray(1.0))
        assert_equal(dof, 1)
        xp_assert_close(expected, xp.astype(obs, expected.dtype))

        # A *really* trivial case: 1-D data.
        obs = xp.asarray([1, 2, 3])
        chi2, p, dof, expected = chi2_contingency(obs, correction=False)
        xp_assert_equal(chi2, xp.asarray(0.0))
        xp_assert_equal(p, xp.asarray(1.0))
        assert_equal(dof, 0)
        xp_assert_close(expected, xp.astype(obs, expected.dtype))

    def test_chi2_contingency_R(self, xp):
        # Some test cases that were computed independently, using R.

        # Rcode = \
        # """
        # # Data vector.
        # data <- c(
        #   12, 34, 23,     4,  47,  11,
        #   35, 31, 11,    34,  10,  18,
        #   12, 32,  9,    18,  13,  19,
        #   12, 12, 14,     9,  33,  25
        #   )
        #
        # # Create factor tags:r=rows, c=columns, t=tiers
        # r <- factor(gl(4, 2*3, 2*3*4, labels=c("r1", "r2", "r3", "r4")))
        # c <- factor(gl(3, 1,   2*3*4, labels=c("c1", "c2", "c3")))
        # t <- factor(gl(2, 3,   2*3*4, labels=c("t1", "t2")))
        #
        # # 3-way Chi squared test of independence
        # s = summary(xtabs(data~r+c+t))
        # print(s)
        # """
        # Routput = \
        # """
        # Call: xtabs(formula = data ~ r + c + t)
        # Number of cases in table: 478
        # Number of factors: 3
        # Test for independence of all factors:
        #         Chisq = 102.17, df = 17, p-value = 3.514e-14
        # """
        obs = xp.asarray(
            [[[12, 34, 23],
              [35, 31, 11],
              [12, 32, 9],
              [12, 12, 14]],
             [[4, 47, 11],
              [34, 10, 18],
              [18, 13, 19],
              [9, 33, 25]]])
        chi2, p, dof, expected = chi2_contingency(obs)
        xp_assert_close(chi2, xp.asarray(102.17), rtol=1e-4)
        xp_assert_close(p, xp.asarray(3.514e-14), rtol=1e-3)
        assert_equal(dof, 17)

        # Rcode = \
        # """
        # # Data vector.
        # data <- c(
        #     #
        #     12, 17,
        #     11, 16,
        #     #
        #     11, 12,
        #     15, 16,
        #     #
        #     23, 15,
        #     30, 22,
        #     #
        #     14, 17,
        #     15, 16
        #     )
        #
        # # Create factor tags:r=rows, c=columns, d=depths(?), t=tiers
        # r <- factor(gl(2, 2,  2*2*2*2, labels=c("r1", "r2")))
        # c <- factor(gl(2, 1,  2*2*2*2, labels=c("c1", "c2")))
        # d <- factor(gl(2, 4,  2*2*2*2, labels=c("d1", "d2")))
        # t <- factor(gl(2, 8,  2*2*2*2, labels=c("t1", "t2")))
        #
        # # 4-way Chi squared test of independence
        # s = summary(xtabs(data~r+c+d+t))
        # print(s)
        # """
        # Routput = \
        # """
        # Call: xtabs(formula = data ~ r + c + d + t)
        # Number of cases in table: 262
        # Number of factors: 4
        # Test for independence of all factors:
        #         Chisq = 8.758, df = 11, p-value = 0.6442
        # """
        obs = xp.asarray(
            [[[[12, 17],
               [11, 16]],
              [[11, 12],
               [15, 16]]],
             [[[23, 15],
               [30, 22]],
              [[14, 17],
               [15, 16]]]])
        chi2, p, dof, expected = chi2_contingency(obs)
        xp_assert_close(chi2, xp.asarray(8.758), rtol=1e-3)
        xp_assert_close(p, xp.asarray(0.6442), rtol=1e-3)
        assert_equal(dof, 11)

    def test_chi2_contingency_g(self, xp):
        c_np = np.array([[15, 60], [15, 90]])
        c = xp.asarray(c_np)
        e_np = expected_freq(c_np)
        g, p, dof, e = chi2_contingency(c, lambda_='log-likelihood',
                                        correction=False)
        ref = 2 * xlogy(c_np, c_np / e_np).sum()
        xp_assert_close(g, xp.asarray(ref, dtype=g.dtype))

        g, p, dof, e = chi2_contingency(c, lambda_='log-likelihood',
                                        correction=True)
        c_corr = c_np + np.array([[-0.5, 0.5], [0.5, -0.5]])
        ref_corr = 2 * xlogy(c_corr, c_corr / e_np).sum()
        xp_assert_close(g, xp.asarray(ref_corr, dtype=g.dtype))

        c_np = np.array([[10, 12, 10], [12, 10, 10]])
        c = xp.asarray(c_np)
        e_np = expected_freq(c_np)
        g, p, dof, e = chi2_contingency(c, lambda_='log-likelihood')
        ref = 2 * xlogy(c_np, c_np / e_np).sum()
        xp_assert_close(g, xp.asarray(ref, dtype=g.dtype))

    def test_chi2_contingency_bad_args(self, xp):
        # Test that "bad" inputs raise a ValueError.

        # Negative value in the array of observed frequencies.
        obs = xp.asarray([[-1, 10], [1, 2]])
        assert_raises(ValueError, chi2_contingency, obs)

        # The zeros in this will result in zeros in the array
        # of expected frequencies.
        obs = xp.asarray([[0, 1], [0, 1]])
        assert_raises(ValueError, chi2_contingency, obs)

        # A degenerate case: `observed` has size 0.
        obs = xp.empty((0, 8))
        assert_raises(ValueError, chi2_contingency, obs)

    def test_chi2_contingency_yates_gh13875(self, xp):
        # Magnitude of Yates' continuity correction should not exceed difference
        # between expected and observed value of the statistic; see gh-13875
        observed = xp.asarray([[1573, 3], [4, 0]])
        p = chi2_contingency(observed)[1]
        xp_assert_close(p, xp.asarray(1.0), rtol=1e-12)

    @pytest.mark.parametrize("correction", [False, True])
    def test_result(self, correction, xp):
        obs = xp.asarray([[1, 2], [1, 2]])
        res = chi2_contingency(obs, correction=correction)
        xp_assert_equal(res.statistic, res[0])
        xp_assert_equal(res.pvalue, res[1])
        assert_equal(res.dof, res[2])
        xp_assert_equal(res.expected_freq, res[3])

    def test_resampling_non_numpy_raises(self, xp):
        if is_numpy(xp):
            return
        table = xp.asarray([[1, 2], [3, 4]])
        with pytest.raises(NotImplementedError, match="NumPy"):
            chi2_contingency(table, correction=False,
                             method=stats.PermutationMethod())

    @pytest.mark.slow
    def test_exact_permutation(self, xp):
        if not is_numpy(xp):
            pytest.skip("Resampling method is NumPy-only")
        table = np.arange(4).reshape(2, 2)
        ref_statistic = chi2_contingency(table, correction=False).statistic
        ref_pvalue = stats.fisher_exact(table).pvalue
        method = stats.PermutationMethod(n_resamples=50000)
        res = chi2_contingency(table, correction=False, method=method)
        assert_equal(res.statistic, ref_statistic)
        assert_allclose(res.pvalue, ref_pvalue, rtol=1e-15)

    @pytest.mark.slow
    @pytest.mark.parametrize('method', (stats.PermutationMethod,
                                        stats.MonteCarloMethod))
    def test_resampling_randomized(self, method, xp):
        if not is_numpy(xp):
            pytest.skip("Resampling method is NumPy-only")
        rng = np.random.default_rng(2592340925)
        # need to have big sum for asymptotic approximation to be good
        rows = [300, 1000, 800]
        cols = [200, 400, 800, 700]
        table = stats.random_table(rows, cols, seed=rng).rvs()
        res = chi2_contingency(table, correction=False, method=method(rng=rng))
        ref = chi2_contingency(table, correction=False)
        assert_equal(res.statistic, ref.statistic)
        assert_allclose(res.pvalue, ref.pvalue, atol=5e-3)
        assert_equal(res.dof, np.nan)
        assert_equal(res.expected_freq, ref.expected_freq)

    def test_resampling_invalid_args(self, xp):
        if not is_numpy(xp):
            pytest.skip("Resampling method is NumPy-only")
        table = np.arange(8).reshape(2, 2, 2)

        method = stats.PermutationMethod()
        message = "Use of `method` is only compatible with two-way tables."
        with pytest.raises(ValueError, match=message):
            chi2_contingency(table, correction=False, method=method)

        table = np.arange(4).reshape(2, 2)

        method = stats.PermutationMethod()
        message = "`correction=True` is not compatible with..."
        with pytest.raises(ValueError, match=message):
            chi2_contingency(table, method=method)

        method = stats.MonteCarloMethod()
        message = "`lambda_=2` is not compatible with..."
        with pytest.raises(ValueError, match=message):
            chi2_contingency(table, correction=False, lambda_=2, method=method)

        method = 'herring'
        message = "`method='herring'` not recognized; if provided, `method`..."
        with pytest.raises(ValueError, match=message):
            chi2_contingency(table, correction=False, method=method)

        method = stats.MonteCarloMethod(rvs=stats.norm.rvs)
        message = "If the `method` argument of `chi2_contingency` is..."
        with pytest.raises(ValueError, match=message):
            chi2_contingency(table, correction=False, method=method)


@_apply_over_batch(("observed", 2))
def _chi2_contingency_ref(observed, correction=True, lambda_=1):
    return tuple(chi2_contingency(observed, correction=correction, lambda_=lambda_))


@make_xp_test_case(_chi2_contingency_2d)
class TestChi2Contingency2d:
    # test vectorized _chi2_contengency_2d
    @pytest.mark.parametrize("correction", [False, True])
    @pytest.mark.parametrize("lambda_", [None, 2])
    @pytest.mark.parametrize("shape", [(1, 1), (1, 2), (2, 1), (2, 2),
                                       (3, 2, 2), (3, 3, 4), (3, 4, 5, 6)])
    def test_against_ref(self, correction, lambda_, shape, xp):
        rng = np.random.default_rng(735847239109239455)
        observed = rng.integers(10, size=shape)
        dtype = xpx.default_dtype(xp)
        ref = _chi2_contingency_ref(observed, correction=correction, lambda_=lambda_)
        res = _chi2_contingency_2d(xp.asarray(observed, dtype=dtype),
                                   correction=correction, lambda_=lambda_)
        xp_assert_close(res[0], xp.asarray(ref[0], dtype=dtype))
        xp_assert_close(res[1], xp.asarray(ref[1], dtype=dtype))


@make_xp_test_case(association)
def test_bad_association_args(xp):
    # Invalid Test Statistic
    assert_raises(ValueError, association, xp.asarray([[1, 2], [3, 4]]), "X")
    # Invalid array shape
    assert_raises(ValueError, association, xp.asarray([[[1, 2]], [[3, 4]]]), "cramer")
    # chi2_contingency exception
    assert_raises(ValueError, association, xp.asarray([[-1, 10], [1, 2]]), 'cramer')
    # Float dtype rejected
    assert_raises(ValueError, association, xp.asarray([[1.0, 2.0], [3.0, 4.0]]),
                  'cramer')
    # Invalid Array Item Data Type (NumPy object array)
    if is_numpy(xp):
        assert_raises(ValueError, association,
                      np.array([[1, 2], ["dd", 4]], dtype=object), 'cramer')


@make_xp_test_case(association)
@pytest.mark.parametrize('stat, expected',
                         [('cramer', 0.09222412010290792),
                          ('tschuprow', 0.0775509319944633),
                          ('pearson', 0.12932925727138758)])
def test_assoc(stat, expected, xp):
    # 2d Array
    obs1 = xp.asarray([[12, 13, 14, 15, 16],
                       [17, 16, 18, 19, 11],
                       [9, 15, 14, 12, 11]])
    a = association(observed=obs1, method=stat)
    xp_assert_close(a, xp.asarray(expected))

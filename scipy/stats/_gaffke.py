"""Gaffke's test and confidence interval for the mean of bounded data."""
import math
from dataclasses import dataclass, field

import numpy as np

from scipy._lib._array_api import xp_capabilities
from ._axis_nan_policy import _axis_nan_policy_factory
from ._common import ConfidenceInterval
from ._dirichlet_sum import _dirichlet_sum_cdf, _dirichlet_sum_ppf


@dataclass
class GaffkeTestResult:
    """Result of `scipy.stats.gaffke_test`.

    Attributes
    ----------
    statistic : float or ndarray
        The sample mean.
    pvalue : float or ndarray
        The p-value of the test.
    """
    statistic: float
    pvalue: float
    _x: np.ndarray = field(repr=False)
    _bounds: tuple = field(repr=False)
    _alternative: str = field(repr=False)
    _axis_nan_policy_kwds: dict = field(repr=False)

    def confidence_interval(self, confidence_level=0.95):
        """Confidence interval for the mean.

        The interval is the set of values of ``popmean`` that the test does
        not reject at level ``1 - confidence_level``, with the same
        ``alternative``. Its coverage is at least ``confidence_level`` for
        every distribution on ``bounds`` and every sample size.

        Parameters
        ----------
        confidence_level : float, default: 0.95
            Confidence level of the interval.

        Returns
        -------
        ci : ``ConfidenceInterval`` object
            The object has attributes ``low`` and ``high`` that hold the
            lower and upper bounds of the confidence interval. For
            ``alternative='less'``, ``low`` is the lower bound of
            ``bounds``; for ``alternative='greater'``, ``high`` is the upper
            bound of ``bounds``.
        """
        if not 0 < confidence_level < 1:
            raise ValueError("`confidence_level` must be a number between 0 "
                             "and 1.")
        lb, ub = self._bounds
        low, high = _gaffke_ci_nd(self._x, lb=lb, ub=ub,
                                  alternative=self._alternative,
                                  confidence_level=confidence_level,
                                  **self._axis_nan_policy_kwds)
        return ConfidenceInterval(low=low, high=high)


def _check_sample(x, lb, ub):
    x = np.asarray(x, dtype=np.float64)
    if np.any(x < lb) or np.any(x > ub):
        raise ValueError("All observations must be within `bounds`.")
    return x


def _cdf_with_bound(x, bound, y):
    """P(D_0 bound + sum_i D_i x_i <= y) with D ~ Dirichlet(1, ..., 1)."""
    return _dirichlet_sum_cdf(np.ones(x.size + 1), np.append(x, bound), y)


def _ppf_with_bound(x, bound, q):
    """Quantile function of D_0 bound + sum_i D_i x_i at q."""
    return _dirichlet_sum_ppf(np.ones(x.size + 1), np.append(x, bound), q)


def _gaffke_test_1d(x, popmean, lb, ub, alternative):
    """Sample mean and p-value of Gaffke's test for a 1-D sample."""
    x = _check_sample(x, lb, ub)
    # The p-value for 'less' is P(D_0 ub + sum_i D_i x_i >= popmean). With
    # the reflection x -> -x, it is the p-value for 'greater' with -x, -ub
    # and -popmean.
    if alternative == 'greater':
        pvalue = _cdf_with_bound(x, lb, popmean)
    elif alternative == 'less':
        pvalue = _cdf_with_bound(-x, -ub, -popmean)
    else:
        pvalue = min(1.0, 2 * min(_cdf_with_bound(x, lb, popmean),
                                  _cdf_with_bound(-x, -ub, -popmean)))
    return np.float64(np.mean(x)), np.float64(pvalue)


def _gaffke_ci_1d(x, lb, ub, alternative, confidence_level):
    """Gaffke's confidence interval for a 1-D sample."""
    x = _check_sample(x, lb, ub)
    alpha = 1 - confidence_level
    if alternative == 'two-sided':
        alpha = alpha / 2
    low = lb if alternative == 'less' else _ppf_with_bound(x, lb, alpha)
    high = ub if alternative == 'greater' else -_ppf_with_bound(-x, -ub, alpha)
    return np.float64(low), np.float64(high)


_gaffke_test_nd = _axis_nan_policy_factory(
    lambda statistic, pvalue: (statistic, pvalue))(_gaffke_test_1d)
_gaffke_ci_nd = _axis_nan_policy_factory(
    lambda low, high: (low, high))(_gaffke_ci_1d)


def _gaffke_test_iv(popmean, bounds, alternative):
    message = "`popmean` must be a real number."
    if np.ndim(popmean) != 0 or np.iscomplexobj(popmean):
        raise ValueError(message)
    try:
        popmean = float(popmean)
    except (TypeError, ValueError) as e:
        raise ValueError(message) from e
    if math.isnan(popmean):
        raise ValueError(message)
    try:
        lb, ub = (float(b) for b in bounds)
    except (TypeError, ValueError) as e:
        raise ValueError("`bounds` must be a pair of real numbers.") from e
    if not (np.isfinite(lb) and np.isfinite(ub) and lb < ub):
        raise ValueError("`bounds` must be finite, with "
                         "`bounds[0] < bounds[1]`.")
    alternatives = {'two-sided', 'less', 'greater'}
    if alternative not in alternatives:
        raise ValueError(f"`alternative` must be one of {alternatives}.")
    return popmean, lb, ub


@xp_capabilities(np_only=True)
def gaffke_test(x, popmean, *, bounds=(0, 1), alternative='two-sided',
                axis=0, nan_policy='propagate', keepdims=False):
    r"""Gaffke's test for the mean of a bounded random variable.

    For independent observations with values in a known interval
    ``bounds = (lb, ub)``, test the null hypothesis that their mean is
    ``popmean``. The test makes no other assumption on the distribution, and
    its probability of a false rejection is at most the nominal level for
    every sample size.

    Parameters
    ----------
    x : array_like
        Sample, with values in ``bounds``.
    popmean : float
        Mean under the null hypothesis.
    bounds : tuple of two floats, default: (0, 1)
        Lower and upper bounds of the support of the distribution,
        ``bounds[0] < bounds[1]``.
    alternative : {'two-sided', 'less', 'greater'}, default: 'two-sided'
        Defines the alternative hypothesis. The following options are
        available:

        * 'two-sided': the mean of the distribution is not ``popmean``.
        * 'less': the mean of the distribution is less than ``popmean``.
        * 'greater': the mean of the distribution is greater than
          ``popmean``.

    axis : int or None, default: 0
        If an int, the axis of the input along which to compute the
        statistic. The statistic of each axis-slice (e.g. row) of the input
        will appear in a corresponding element of the output. If ``None``,
        the input will be raveled before computing the statistic.
    nan_policy : {'propagate', 'omit', 'raise'}, default: 'propagate'
        Defines how to handle input NaNs.

        - ``propagate``: if a NaN is present in the axis slice (e.g. row)
          along which the statistic is computed, the corresponding entry of
          the output will be NaN.
        - ``omit``: NaNs will be omitted when performing the calculation.
          If insufficient data remains in the axis slice along which the
          statistic is computed, the corresponding entry of the output will
          be NaN.
        - ``raise``: if a NaN is present, a ``ValueError`` will be raised.

    keepdims : bool, default: False
        If this is set to True, the axes which are reduced are left in the
        result as dimensions with size one. With this option, the result
        will broadcast correctly against the input array.

    Returns
    -------
    result : `~scipy.stats._result_classes.GaffkeTestResult`
        An object with the following attributes:

        statistic : float or ndarray
            The sample mean.
        pvalue : float or ndarray
            The p-value of the test.

        The object also has the following method:

        confidence_interval(confidence_level=0.95)
            Computes a confidence interval for the mean of the distribution.
            The interval is the set of values of ``popmean`` that the test
            does not reject at level ``1 - confidence_level``.

    See Also
    --------
    ttest_1samp : the one-sample t-test, which is approximate.
    binomtest : the test for data with only two values; for such data, the
        confidence interval of `gaffke_test` is the ``'exact'``
        (Clopper-Pearson) interval of `binomtest`.

    Notes
    -----
    Let :math:`x_1, \dots, x_n` be the sample and let
    :math:`D = (D_0, \dots, D_n)` follow the uniform Dirichlet distribution
    (the spacings of :math:`n` independent uniform variables), independent
    of the sample. For ``alternative='greater'`` the p-value is

    .. math::

        p = \Pr_D\left(D_0\,\mathrm{lb} + \sum_{i=1}^n D_i x_i
            \le \mu_0\right),

    the probability that a random weighted mean of the sample, with one
    more observation at the lower bound, is at most :math:`\mu_0` =
    ``popmean``. For ``alternative='less'`` the additional observation is at
    the upper bound and the inequality is reversed. The two-sided p-value is
    twice the smaller one-sided p-value, and at most 1.

    The test was proposed by Gaffke [1]_ with the conjecture that it is
    valid: that its probability of a false rejection is at most the level
    for every distribution on ``bounds``. Vlassis and Thomas [2]_ proved the
    conjecture. Learned-Miller and Thomas [3]_ study the confidence
    interval, and Ming et al. [4]_ show that its width is asymptotically
    that of the interval of the normal approximation; they also show that
    it is not admissible. For observations at the two bounds only, the
    confidence interval is the Clopper-Pearson interval.

    The p-value is the cumulative distribution function of a weighted sum
    of Dirichlet variables. It is computed by a Fourier inversion integral
    on a line through the saddle point, which gives a small relative error
    also far in the tails [5]_.

    References
    ----------
    .. [1] N. Gaffke, "Three test statistics for a nonparametric one-sided
           hypothesis on the mean of a nonnegative variable", Mathematical
           Methods of Statistics 14(4), 451-467, 2005.
    .. [2] N. Vlassis and P. S. Thomas, "An exact distribution-free test for
           means of nonnegative random variables", arXiv:2607.08415, 2026.
    .. [3] E. Learned-Miller and P. S. Thomas, "A new confidence interval for
           the mean of a bounded random variable", arXiv:1905.06208, 2019.
    .. [4] J. Ming, A. Ramdas, Y. Shen, R. Wang and I. Waudby-Smith,
           "Gaffke's confidence interval for the mean of bounded data is
           inadmissible but asymptotically efficient", arXiv:2607.18661,
           2026.
    .. [5] L. Abraham, "Exact, narrow and fast: Use the Gaffke confidence
           interval for the mean of a discrete bounded variable",
           arXiv:2611.29512, 2026.

    Examples
    --------
    Ten people rate a product on a scale from 1 to 5. We test the null
    hypothesis that the mean rating in the population is 3 against the
    alternative that it is greater than 3.

    >>> import numpy as np
    >>> from scipy import stats
    >>> x = np.array([4, 5, 3, 4, 4, 2, 5, 3, 4, 1])
    >>> res = stats.gaffke_test(x, popmean=3, bounds=(1, 5),
    ...                         alternative='greater')
    >>> res.statistic, res.pvalue
    (np.float64(3.5), np.float64(0.23739711934156388))

    The p-value is more than 0.05, so we cannot reject the null hypothesis
    at the 5% level. The one-sided confidence interval contains the values
    of the mean that the test does not reject.

    >>> ci = res.confidence_interval(confidence_level=0.95)
    >>> ci.low, ci.high
    (np.float64(2.594491714305463), np.float64(5.0))

    For a small sample with a mean near a bound, the interval of the t-test
    can extend past the bound, and its coverage can be much less than its
    confidence level. The interval of `gaffke_test` is in the bounds, and its
    coverage is at least its confidence level.

    >>> x = np.array([5, 5, 4, 5, 5, 5])
    >>> ci = stats.ttest_1samp(x, popmean=4).confidence_interval()
    >>> ci.low, ci.high
    (np.float64(4.404903027393948), np.float64(5.2617636392727185))
    >>> ci = stats.gaffke_test(x, popmean=4, bounds=(1, 5)).confidence_interval()
    >>> ci.low, ci.high
    (np.float64(3.061706641772889), np.float64(4.99578925548551))

    For data at the two bounds only, the interval is the Clopper-Pearson
    interval.

    >>> x = np.array([1, 1, 1, 1, 0, 0, 0, 0, 0, 0])
    >>> ci = stats.gaffke_test(x, popmean=0.5).confidence_interval()
    >>> ci_cp = stats.binomtest(4, 10).proportion_ci(method='exact')
    >>> np.allclose([ci.low, ci.high], [ci_cp.low, ci_cp.high])
    True
    """
    popmean, lb, ub = _gaffke_test_iv(popmean, bounds, alternative)
    axis_nan_policy_kwds = dict(axis=axis, nan_policy=nan_policy,
                                keepdims=keepdims)
    statistic, pvalue = _gaffke_test_nd(x, popmean=popmean, lb=lb, ub=ub,
                                        alternative=alternative,
                                        **axis_nan_policy_kwds)
    return GaffkeTestResult(statistic=statistic, pvalue=pvalue,
                            _x=np.asanyarray(x).copy(), _bounds=(lb, ub),
                            _alternative=alternative,
                            _axis_nan_policy_kwds=axis_nan_policy_kwds)

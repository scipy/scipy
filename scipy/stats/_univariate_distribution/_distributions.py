import cmath
import math
from math import inf
import sys

import numpy as np

from scipy._lib._array_api import xp_capabilities, is_cupy
from scipy._external import array_api_extra as xpx
from scipy import special
from scipy.special import _ufuncs as scu
from scipy.stats._univariate_distribution._util import (
    _RealInterval, _IntegerInterval, _RealParameter, _Parameterization)
from scipy.stats._univariate_distribution._core import (
    ContinuousDistribution, DiscreteDistribution, CircularDistribution, _combine_docs)

__all__ = ['Normal', 'Logistic', 'Uniform', 'Binomial', 'VonMises']


rv_capabilities_w_torch = xp_capabilities(
    skip_backends=[('array_api_strict', "fancy indexing in EIM"),
                   ("jax.numpy", 'mutation'),
                   ('dask.array', 'no attempt')],
    method_capabilities={
            "plot": dict(np_only=True),
            "lmoment": dict(cpu_only=True, exceptions=['cupy']),
            "moment": dict(cpu_only=True, exceptions=['cupy']),
    }
)

rv_capabilities = xp_capabilities(
    cpu_only=True,
    exceptions=['cupy'],
    skip_backends=[('array_api_strict', "fancy indexing in EIM"),
                   ("jax.numpy", 'mutation'),
                   ('dask.array', 'no attempt')],
    method_capabilities={
            "plot": dict(np_only=True),
    }
)


@rv_capabilities_w_torch
class Normal(ContinuousDistribution):
    r"""Normal distribution with prescribed mean and standard deviation.

    The probability density function of the normal distribution is:

    .. math::

        f(x) = \frac{1}{\sigma \sqrt{2 \pi}} \exp {
            \left( -\frac{1}{2}\left( \frac{x - \mu}{\sigma} \right)^2 \right)}

    Notes
    -----

    This distribution is a subclass of the :class:`UnivariateDistribution
    <scipy.stats._univariate_distribution._core.UnivariateDistribution>` class.

    """
    # `ShiftedScaledDistribution` allows this to be generated automatically from
    # an instance of `StandardNormal`, but the normal distribution is so frequently
    # used that it's worth a bit of code duplication to get better performance.
    _mu_domain = _RealInterval(endpoints=(-inf, inf))
    _sigma_domain = _RealInterval(endpoints=(0, inf))
    _x_support = _RealInterval(endpoints=(-inf, inf))

    _mu_param = _RealParameter(
        "mu",
        symbol=r"\mu",
        domain=_mu_domain,
        typical=(-1, 1),
        docstring="The location parameter, which is also the mean, median, and mode. "\
                  "Default: 0.0.",
    )

    _sigma_param = _RealParameter(
        'sigma',
        symbol=r'\sigma',
        domain=_sigma_domain,
        typical=(0.5, 1.5),
        docstring="The scale parameter, which is also the standard deviation. "\
                  "Default: 1.0.",
    )
    _x_param = _RealParameter('x', domain=_x_support, typical=(-1, 1))

    _parameterizations = [_Parameterization(_mu_param, _sigma_param)]

    _variable = _x_param
    _normalization = 1/math.sqrt(2*math.pi)
    _log_normalization = math.log(2*math.pi)/2

    def __new__(cls, mu=None, sigma=None, **kwargs):
        if mu is None and sigma is None:
            return super().__new__(StandardNormal)
        return super().__new__(cls)

    def __init__(self, *, mu=0., sigma=1., **kwargs):
        super().__init__(mu=mu, sigma=sigma, **kwargs)

    def __getnewargs__(self):
        # Pickle calls __new__ without __init__. A non-None argument keeps
        # Normal.__new__ from substituting StandardNormal during allocation.
        return (0.,) if type(self).__new__ is Normal.__new__ else ()

    def _logpdf_formula(self, x, *, mu, sigma, **kwargs):
        xp = self._xp
        return StandardNormal._logpdf_formula(self, (x - mu)/sigma) - xp.log(sigma)

    def _pdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._pdf_formula(self, (x - mu)/sigma) / sigma

    def _logcdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._logcdf_formula(self, (x - mu)/sigma)

    def _logcdf2_formula(self, x, y, **params):
        xp = self._xp
        out = xp.asarray(self._logcdf2_subtraction(x, y, **params))
        mask = (xp.isinf(xp.real(out)) & (xp.real(out) < 0)
                & xp.isfinite(x) & xp.isfinite(y) & (x != y))
        if xp.any(mask):
            a, b = xp.minimum(x, y)[mask], xp.maximum(x, y)[mask]
            width = b - a
            params = {key: xp.broadcast_to(val, mask.shape)[mask]
                      for key, val in params.items()}

            def integrand(t, a, width, **params):
                return self._logpdf_dispatch(a + width*t, **params)

            # Preserve the original width, even when its half underflows or
            # separately standardized endpoints round to the same value.
            integral = self._quadrature(integrand, limits=(0., 1.),
                                        args=(a, width), params=params, log=True)
            logmass = integral + xp.log(width)
            if xp.isdtype(out.dtype, "complex floating"):
                logmass = logmass + xp.where(x[mask] > y[mask], xp.pi*1j, 0j)
            out[mask] = logmass
        return out[()]

    def _cdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._cdf_formula(self, (x - mu)/sigma)

    def _logccdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._logccdf_formula(self, (x - mu)/sigma)

    def _ccdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._ccdf_formula(self, (x - mu)/sigma)

    def _icdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._icdf_formula(self, x) * sigma + mu

    def _ilogcdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._ilogcdf_formula(self, x) * sigma + mu

    def _iccdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._iccdf_formula(self, x) * sigma + mu

    def _ilogccdf_formula(self, x, *, mu, sigma, **kwargs):
        return StandardNormal._ilogccdf_formula(self, x) * sigma + mu

    def _entropy_formula(self, *, mu, sigma, **kwargs):
        xp = self._xp
        with np.errstate(invalid='ignore'):
            log_abs_sigma = xp.log(abs(sigma))
        return StandardNormal._entropy_formula(self) + log_abs_sigma

    def _logentropy_formula(self, *, mu, sigma, **kwargs):
        xp = self._xp
        lH0 = xp.asarray(StandardNormal._logentropy_formula(self),
                         dtype=self._dtype, device=self._device)
        with np.errstate(divide='ignore', invalid='ignore'):
            # sigma = 1 -> log(sigma) = 0 -> log(log(sigma)) = -inf -> divide
            # sigma = NaN -> invalid
            # Silence the unnecessary runtime warnings
            lls = xp.log(xp.log(abs(sigma))+0j)
        return special.logsumexp(xp.stack(xp.broadcast_arrays(lH0, lls)), axis=0)

    def _median_formula(self, *, mu, sigma, **kwargs):
        return mu

    def _mode_formula(self, *, mu, sigma, **kwargs):
        return mu

    def _moment_raw_formula(self, order, *, mu, sigma, **kwargs):
        xp = self._xp
        if order == 0:
            return xp.ones_like(mu)
        elif order == 1:
            return mu
        else:
            return None
    _moment_raw_formula.orders = [0, 1]  # pyrefly: ignore[missing-attribute]

    def _moment_central_formula(self, order, *, mu, sigma, **kwargs):
        xp = self._xp
        if order == 0:
            return xp.ones_like(mu)
        elif order % 2:
            return xp.zeros_like(mu)
        else:
            # exact is faster (and obviously more accurate) for reasonable orders
            return sigma**order * special.factorial2(int(order) - 1, exact=True)

    def _lmoment_formula(self, order, *, mu, sigma, **kwargs):
        xp = self._xp
        lscale = sigma / xp.pi**0.5
        lkurtosis = 30*math.atan(2**0.5)/xp.pi - 9
        lmoments = {1: mu, 2: lscale, 3: 0, 4: lkurtosis * lscale}
        return lmoments.get(order, None)

    def _sample_formula(self, full_shape, rng, *, mu, sigma, **kwargs):
        xp = self._xp
        return xp.asarray(rng.normal(loc=mu, scale=sigma, size=full_shape))[()]


def _log_diff(log_p, log_q, xp):
    return special.logsumexp(xp.stack([log_p, log_q+xp.pi*1j]), axis=0)


@rv_capabilities_w_torch
class StandardNormal(Normal):
    r"""Standard normal distribution.

    The probability density function of the standard normal distribution is:

    .. math::

        f(x) = \frac{1}{\sqrt{2 \pi}} \exp \left( -\frac{1}{2} x^2 \right)

    """
    _x_support = _RealInterval(endpoints=(-inf, inf))
    _x_param = _RealParameter('x', domain=_x_support, typical=(-1.5, 1.5))
    _variable = _x_param
    _parameterizations = []
    _normalization = 1/math.sqrt(2*math.pi)
    _log_normalization = math.log(2*math.pi)/2
    mu = 0.
    sigma = 1.

    def __init__(self, xp=np, **kwargs):
        ContinuousDistribution.__init__(self, xp=xp, **kwargs)

    def _logpdf_formula(self, x, **kwargs):
        return -(self._log_normalization + x**2/2)

    def _pdf_formula(self, x, **kwargs):
        xp = self._xp
        return self._normalization * xp.exp(-x**2/2)

    def _logcdf_formula(self, x, **kwargs):
        return special.log_ndtr(x)

    def _cdf_formula(self, x, **kwargs):
        return special.ndtr(x)

    def _logccdf_formula(self, x, **kwargs):
        return special.log_ndtr(-x)

    def _ccdf_formula(self, x, **kwargs):
        return special.ndtr(-x)

    def _icdf_formula(self, x, **kwargs):
        return special.ndtri(x)

    def _ilogcdf_formula(self, x, **kwargs):
        return special.ndtri_exp(x)

    def _iccdf_formula(self, x, **kwargs):
        return -special.ndtri(x)

    def _ilogccdf_formula(self, x, **kwargs):
        return -special.ndtri_exp(x)

    def _entropy_formula(self, **kwargs):
        xp = self._xp
        pi = xp.asarray(xp.pi, dtype=self._dtype, device=self._device)
        return (1 + xp.log(2*pi))/2

    def _logentropy_formula(self, **kwargs):
        xp = self._xp
        two = xp.asarray(2, dtype=self._dtype, device=self._device)
        return xp.log1p(xp.log(two*xp.pi)) - xp.log(two)

    def _median_formula(self, **kwargs):
        return 0

    def _mode_formula(self, **kwargs):
        return 0

    def _moment_raw_formula(self, order, **kwargs):
        raw_moments = {0: 1, 1: 0, 2: 1, 3: 0, 4: 3, 5: 0}
        return raw_moments.get(order, None)

    def _moment_central_formula(self, order, **kwargs):
        return self._moment_raw_formula(order, **kwargs)

    def _moment_standardized_formula(self, order, **kwargs):
        return self._moment_raw_formula(order, **kwargs)

    def _lmoment_formula(self, order, **kwargs):
        return super()._lmoment_formula(order, mu=0., sigma=1., **kwargs)

    def _sample_formula(self, full_shape, rng, **kwargs):
        xp = self._xp
        return xp.asarray(rng.normal(size=full_shape))[()]


class _StandardCauchy(ContinuousDistribution):
    r"""Standard Cauchy distribution."""
    _x_support = _RealInterval(endpoints=(-inf, inf))
    _x_param = _RealParameter('x', domain=_x_support, typical=(-5, 5))
    _variable = _x_param
    _parameterizations = []

    def __init__(self, xp=np, **kwargs):
        ContinuousDistribution.__init__(self, xp=xp, **kwargs)

    def _pdf_formula(self, x, **kwargs):
        xp = self._xp
        return 1 / (xp.pi*(1 + x**2))

    def _cdf_formula(self, x, **kwargs):
        xp = self._xp
        return 1/xp.pi*xp.atan2(1, -x)

    def _moment_raw_formula(self, order, **kwargs):
        xp = self._xp
        return xp.full(self._shape, xp.nan, dtype=self._dtype, device=self._device)


@rv_capabilities
class Logistic(ContinuousDistribution):
    r"""Standard logistic distribution.

    The probability density function of the standard logistic distribution is:

    .. math::

        f(x) = \frac{1}{\left( e^{x / 2} + e^{-x / 2} \right)^2}

    """
    _x_support = _RealInterval(endpoints=(-inf, inf))
    _variable = _x_param = _RealParameter('x', domain=_x_support, typical=(-9, 9))
    _parameterizations = ()   # type:ignore[assignment]

    _scale = math.pi / math.sqrt(3)

    def _logpdf_formula(self, x, **kwargs):
        xp = self._xp
        y = -xp.abs(x)
        return y - 2 * xp.log1p(xp.exp(y))

    def _pdf_formula(self, x, **kwargs):
        # f(x) = sech(x / 2)**2 / 4
        xp = self._xp
        return (.5 / xp.cosh(x / 2))**2

    def _logcdf_formula(self, x, **kwargs):
        return special.log_expit(x)

    def _cdf_formula(self, x, **kwargs):
        return special.expit(x)

    def _logccdf_formula(self, x, **kwargs):
        return special.log_expit(-x)

    def _ccdf_formula(self, x, **kwargs):
        return special.expit(-x)

    def _icdf_formula(self, x, **kwargs):
        return special.logit(x)

    def _iccdf_formula(self, x, **kwargs):
        return -special.logit(x)

    def _entropy_formula(self, **kwargs):
        return 2.0

    def _logentropy_formula(self, **kwargs):
        return math.log(2.)

    def _median_formula(self, **kwargs):
        return 0

    def _mode_formula(self, **kwargs):
        return 0

    def _moment_raw_formula(self, order, **kwargs):
        xp = self._xp
        n = int(order)
        if n % 2:
            return 0.0
        return xp.pi**n * abs((2**n - 2) * float(special.bernoulli(n)[-1]))

    def _moment_central_formula(self, order, **kwargs):
        return self._moment_raw_formula(order, **kwargs)

    def _moment_standardized_formula(self, order, **kwargs):
        return self._moment_raw_formula(order, **kwargs) / self._scale**order

    def _lmoment_formula(self, order, **kwargs):
        lmoments = {1: 0, 2: 1, 3: 0, 4: 1/6}
        return lmoments.get(order, None)

    def _sample_formula(self, full_shape, rng, **kwargs):
        xp = self._xp
        return xp.asarray(rng.logistic(size=full_shape))[()]


# currently for testing only
@rv_capabilities
class _LogUniform(ContinuousDistribution):
    r"""Log-uniform distribution.

    The probability density function of the log-uniform distribution is:

    .. math::

        f(x; a, b) = \frac{1}
                          {x (\log(b) - \log(a))}

    If :math:`\log(X)` is a random variable that follows a uniform distribution
    between :math:`\log(a)` and :math:`\log(b)`, then :math:`X` is log-uniformly
    distributed with shape parameters :math:`a` and :math:`b`.

    """

    _a_domain = _RealInterval(endpoints=(0, inf))
    _b_domain = _RealInterval(endpoints=('a', inf))
    _log_a_domain = _RealInterval(endpoints=(-inf, inf))
    _log_b_domain = _RealInterval(endpoints=('log_a', inf))
    _x_support = _RealInterval(endpoints=('a', 'b'), inclusive=(True, True))

    _a_param = _RealParameter('a', domain=_a_domain, typical=(1e-3, 0.9))
    _b_param = _RealParameter('b', domain=_b_domain, typical=(1.1, 1e3))
    _log_a_param = _RealParameter('log_a', symbol=r'\log(a)',
                                  domain=_log_a_domain, typical=(-3, -0.1))
    _log_b_param = _RealParameter('log_b', symbol=r'\log(b)',
                                  domain=_log_b_domain, typical=(0.1, 3))
    _x_param = _RealParameter('x', domain=_x_support, typical=('a', 'b'))

    _b_domain.define_parameters(_a_param)
    _log_b_domain.define_parameters(_log_a_param)
    _x_support.define_parameters(_a_param, _b_param)

    _parameterizations = [_Parameterization(_log_a_param, _log_b_param),
                          _Parameterization(_a_param, _b_param)]
    _variable = _x_param

    def __init__(self, *, a=None, b=None, log_a=None, log_b=None, **kwargs):
        super().__init__(a=a, b=b, log_a=log_a, log_b=log_b, **kwargs)

    def _process_parameters(self, a=None, b=None, log_a=None, log_b=None, **kwargs):
        xp = self._xp
        a = xp.exp(log_a) if a is None else a
        b = xp.exp(log_b) if b is None else b
        log_a = xp.log(a) if log_a is None else log_a
        log_b = xp.log(b) if log_b is None else log_b
        kwargs.update(dict(a=a, b=b, log_a=log_a, log_b=log_b))
        return kwargs

    def _pdf_formula(self, x, *, log_a, log_b, **kwargs):
        return ((log_b - log_a)*x)**-1

    def _moment_raw_formula(self, order, log_a, log_b, **kwargs):
        xp = self._xp
        if order == 0:
            return self._one
        t1 = self._one / (log_b - log_a) / order
        t2 = xp.real(xp.exp(_log_diff(order * log_b, order * log_a, xp=xp)))
        return t1 * t2


@rv_capabilities
class Uniform(ContinuousDistribution):
    r"""Uniform distribution.

    The probability density function of the uniform distribution is:

    .. math::

        f(x; a, b) = \frac{1}
                          {b - a}

    Notes
    -----

    This distribution is a subclass of the :class:`UnivariateDistribution
    <scipy.stats._univariate_distribution._core.UnivariateDistribution>` class.

    """

    _a_domain = _RealInterval(endpoints=(-inf, inf))
    _b_domain = _RealInterval(endpoints=('a', inf))
    _x_support = _RealInterval(endpoints=('a', 'b'), inclusive=(True, True))

    _a_param = _RealParameter('a', domain=_a_domain, typical=(1e-3, 0.9))
    _b_param = _RealParameter('b', domain=_b_domain, typical=(1.1, 1e3))
    _x_param = _RealParameter('x', domain=_x_support, typical=('a', 'b'))

    _b_domain.define_parameters(_a_param)
    _x_support.define_parameters(_a_param, _b_param)

    _parameterizations = [_Parameterization(_a_param, _b_param)]
    _variable = _x_param

    def __init__(self, *, a=None, b=None, **kwargs):
        super().__init__(a=a, b=b, **kwargs)

    def _process_parameters(self, a=None, b=None, ab=None, **kwargs):
        ab = b - a
        kwargs.update(dict(a=a, b=b, ab=ab))
        return kwargs

    def _logpdf_formula(self, x, *, ab, **kwargs):
        xp = self._xp
        return xp.where(xp.isnan(x), xp.nan, -xp.log(ab))

    def _pdf_formula(self, x, *, ab, **kwargs):
        xp = self._xp
        return xp.where(xp.isnan(x), xp.nan, 1/ab)

    def _logcdf_formula(self, x, *, a, ab, **kwargs):
        xp = self._xp
        with np.errstate(divide='ignore'):
            return xp.log(x - a) - xp.log(ab)

    def _cdf_formula(self, x, *, a, ab, **kwargs):
        return (x - a) / ab

    def _logccdf_formula(self, x, *, b, ab, **kwargs):
        xp = self._xp
        with np.errstate(divide='ignore'):
            return xp.log(b - x) - xp.log(ab)

    def _ccdf_formula(self, x, *, b, ab, **kwargs):
        return (b - x) / ab

    def _icdf_formula(self, p, *, a, ab, **kwargs):
        return a + ab*p

    def _iccdf_formula(self, p, *, b, ab, **kwargs):
        return b - ab*p

    def _entropy_formula(self, *, ab, **kwargs):
        xp = self._xp
        return xp.log(ab)

    def _mode_formula(self, *, a, b, ab, **kwargs):
        return a + 0.5*ab

    def _median_formula(self, *, a, b, ab, **kwargs):
        return a + 0.5*ab

    def _moment_raw_formula(self, order, a, b, ab, **kwargs):
        np1 = order + 1
        return (b**np1 - a**np1) / (np1 * ab)

    def _moment_central_formula(self, order, ab, **kwargs):
        return ab**2/12 if order == 2 else None

    _moment_central_formula.orders = [2]  # pyrefly: ignore[missing-attribute]

    def _lmoment_formula(self, order, *, a, b, ab, **kwargs):
        xp = self._xp
        lmoments = {1: 0.5*(a + b), 2: ab / 6}
        return lmoments.get(order, xp.zeros_like(ab))

    def _sample_formula(self, full_shape, rng, a, b, ab, **kwargs):
        xp = self._xp
        return xp.asarray(rng.uniform(0, 1, size=full_shape),
                          dtype=self._dtype, device=self._device)*ab + a


class _Gamma(ContinuousDistribution):
    # Gamma distribution for testing only
    _a_domain = _RealInterval(endpoints=(0, inf))
    _x_support = _RealInterval(endpoints=(0, inf), inclusive=(False, False))

    _a_param = _RealParameter('a', domain=_a_domain, typical=(0.1, 10))
    _x_param = _RealParameter('x', domain=_x_support, typical=(0.1, 10))

    _parameterizations = [_Parameterization(_a_param)]
    _variable = _x_param

    def _pdf_formula(self, x, *, a, **kwargs):
        xp = self._xp
        return x ** (a - 1) * xp.exp(-x) / special.gamma(a)


@xp_capabilities(cpu_only=True, skip_backends=[
    ('cupy', 'needs special functions'),
    ('array_api_strict', 'fancy indexing in EIM'),
    ('jax.numpy', 'mutation'),
    ('dask.array', 'no attempt')],
)
class Binomial(DiscreteDistribution):
    r"""Binomial distribution with prescribed success probability and number of trials

    The probability density function of the binomial distribution is:

    .. math::

        f(x) = {n \choose x} p^x (1 - p)^{n-x}

    Notes
    -----

    This distribution is a subclass of the :class:`DiscreteDistribution
    <scipy.stats._univariate_distribution._core.UnivariateDistribution>` class.

    """
    _n_domain = _IntegerInterval(endpoints=(0, inf), inclusive=(True, False))
    _p_domain = _RealInterval(endpoints=(0, 1), inclusive=(True, True))
    _x_support = _IntegerInterval(endpoints=(0, 'n'), inclusive=(True, True))

    _n_param = _RealParameter('n', domain=_n_domain, typical=(10, 20))
    _p_param = _RealParameter('p', domain=_p_domain, typical=(0.25, 0.75))
    _x_param = _RealParameter('x', domain=_x_support, typical=(0, 10))

    _parameterizations = [_Parameterization(_n_param, _p_param)]
    _variable = _x_param

    def __init__(self, *, n, p, **kwargs):
        super().__init__(n=n, p=p, **kwargs)

    def _support(self, *, n, p, **kwargs):
        xp = self._xp
        a, b = super()._support(n=n, p=p, **kwargs)
        return xp.where(p == 1, b, a), xp.where(p == 0, a, b)

    def _pmf_formula(self, x, *, n, p, **kwargs):
        return scu._binom_pmf(x, n, p)

    def _logpmf_formula(self, x, *, n, p, **kwargs):
        # This implementation is from the ``scipy.stats.binom`` and could be improved
        # by using a more numerically sound implementation of the absolute value of
        # the binomial coefficient.
        combiln = (
            special.gammaln(n+1) - (special.gammaln(x+1) + special.gammaln(n-x+1))
        )
        return combiln + special.xlogy(x, p) + special.xlog1py(n-x, -p)

    def _cdf_formula(self, x, *, n, p, **kwargs):
        return scu._binom_cdf(x, n, p)

    def _logcdf_formula(self, x, *, n, p, **kwargs):
        # todo: add this strategy to infrastructure more generally, but allow dist
        #   author to specify threshold other than median in case median is expensive
        xp = self._xp
        median = self._icdf_formula(0.5, n=n, p=p)
        return xpx.apply_where(x < median, (x, n, p),
            lambda *args: xp.log(scu._binom_cdf(*args)),
            lambda *args: xp.log1p(-scu._binom_sf(*args))
        )

    def _ccdf_formula(self, x, *, n, p, **kwargs):
        return scu._binom_sf(x, n, p)

    def _logccdf_formula(self, x, *, n, p, **kwargs):
        xp = self._xp
        median = self._icdf_formula(0.5, n=n, p=p)
        return xpx.apply_where(x < median, (x, n, p),
            lambda *args: xp.log1p(-scu._binom_cdf(*args)),
            lambda *args: xp.log(scu._binom_sf(*args))
        )

    def _icdf_formula(self, x, *, n, p, **kwargs):
        return scu._binom_ppf(x, n, p)

    def _iccdf_formula(self, x, *, n, p, **kwargs):
        return scu._binom_isf(x, n, p)

    def _mode_formula(self, *, n, p, **kwargs):
        # https://en.wikipedia.org/wiki/Binomial_distribution#Mode
        xp = self._xp
        mode = xp.floor((n+1)*p)
        mode = xp.where(p == 1, mode - 1, mode)
        return mode[()]

    def _moment_raw_formula(self, order, *, n, p, **kwargs):
        # https://en.wikipedia.org/wiki/Binomial_distribution#Higher_moments
        if order == 1:
            return n*p
        if order == 2:
            return n*p*(1 - p + n*p)
        return None
    _moment_raw_formula.orders = [1, 2]  # pyrefly: ignore[missing-attribute]

    def _moment_central_formula(self, order, *, n, p, **kwargs):
        # https://en.wikipedia.org/wiki/Binomial_distribution#Higher_moments
        xp = self._xp
        if order == 1:
            return xp.zeros_like(n)
        if order == 2:
            return n*p*(1 - p)
        if order == 3:
            return n*p*(1 - p)*(1 - 2*p)
        if order == 4:
            return n*p*(1 - p)*(1 + (3*n - 6)*p*(1 - p))
        return None
    _moment_central_formula.orders = [1, 2, 3, 4]  # pyrefly: ignore[missing-attribute]


@rv_capabilities
class VonMises(ContinuousDistribution, CircularDistribution):
    r"""von Mises distribution.

    Denoting the modified Bessel function of the first kind of order zero as
    :math:`I_0(\cdot)`, the probability density function of the von Mises distribution
    is:

    .. math::

         f(x; \mu, \kappa) = \frac{\exp( \kappa \cos(x - \mu))}
                                  {2\pi I_0(\kappa)           }

    This is a circular distribution. Although the interface is the same as distributions
    defined on the real line, functions of distributions defined on a unit circle often
    follow different conventions (e.g., the mean, variance, and more general moments are
    defined in terms of trigonometric moments), and some methods are not yet implemented
    (e.g., ``lmoment``, ``log(c)cdf``, and ``ilog(c)cdf``).

    See method docstrings for details.
    """

    _mu_domain = _RealInterval(endpoints=(0, 2*math.pi), inclusive=(True, True))
    _kappa_domain = _RealInterval(endpoints=(0, inf))
    _x_support = _RealInterval(endpoints=(0, 2*math.pi), inclusive=(True, True))

    _mu_param = _RealParameter('mu', domain=_mu_domain, symbol=r'\mu',
                               typical=(0, 2*math.pi))
    _kappa_param = _RealParameter('kappa', domain=_kappa_domain, symbol=r'\kappa',
                                  typical=(0.5, 5))
    _x_param = _RealParameter('x', domain=_x_support, typical=(0, 2*math.pi))

    _x_support.define_parameters(_mu_param, _kappa_param)

    _parameterizations = [_Parameterization(_mu_param, _kappa_param)]
    _variable = _x_param

    def __init__(self, *, mu=None, kappa=None, **kwargs):
        super().__init__(mu=mu, kappa=kappa, **kwargs)

    # could use _process_parameters to cache i_0(kappa), etc..., but let's leave
    # that to future optimizations

    def _pdf_formula(self, x, *, mu, kappa, **kwargs):
        xp = self._xp
        return xp.exp(kappa * xp.cos(x - mu)) / (2 * xp.pi * special.i0(kappa))

    def _cdf_formula(self, x, *, mu, kappa, **kwargs):
        # compensate for von_mises_cdf defined on [-pi, pi) and =0 at x = mu
        # x0 = x.copy()
        # x = (x + np.pi) % (2*np.pi) - np.pi
        xp = self._xp

        if is_cupy(xp):  # would be good to get this added to CuPy from xsf
            return self._cdf_quadrature(x, mu=mu, kappa=kappa, **kwargs)

        x = xp.where(x < 0, x + 2*xp.pi, x)
        res = xp.asarray(scu._von_mises_cdf(kappa, x - mu)
                         - scu._von_mises_cdf(kappa, -mu))
        # return res % 1  # doesn't work because 1 % 1 = 0
        res[res < 0] += 1
        return res

    def _entropy_formula(self, *, mu, kappa, **kwargs):
        xp = self._xp
        i0k = special.i0(kappa)
        i1k = special.i1(kappa)
        return -kappa * i1k/i0k + xp.log(xp.abs(2*xp.pi*i0k))

    def _median_formula(self, *, mu, kappa, **kwargs):
        return mu

    def _mode_formula(self, *, mu, kappa, **kwargs):
        return mu

    def _moment_raw_formula(self, order, *, mu, kappa, **kwargs):
        xp = self._xp
        if order == 0:
            return xp.ones_like(mu) + 0j

        if is_cupy(xp):
            return None

        i0k = special.i0(kappa)
        ink = special.iv(order, kappa)
        return ink/i0k * xp.exp(1j*order*mu)

    def _moment_central_formula(self, order, *, mu, kappa, **kwargs):
        xp = self._xp
        if order == 0:
            return xp.ones_like(mu) + 0j

        if is_cupy(xp):
            return None

        i0k = special.i0(kappa)
        ink = special.iv(order, kappa)
        return ink/i0k + 0j

    def _sample_formula(self, full_shape, rng, *, mu, kappa, **kwargs):
        xp = self._xp
        return xp.asarray(rng.vonmises(mu=mu, kappa=kappa, size=full_shape))[()]


@rv_capabilities
class _TestCircular(ContinuousDistribution, CircularDistribution):
    r"""Distribution with very simple formulas for testing.
    """

    _x_support = _RealInterval(endpoints=(-1, 1), inclusive=(True, True))
    _x_param = _RealParameter('x', domain=_x_support, typical=(-1, 1))
    _variable = _x_param
    _parameterizations = []

    def __init__(self, **kwargs):
        super().__init__(**kwargs)

    def _logpdf_formula(self, x, **kwargs):
        xp = self._xp
        assert not xp.any(xp.abs(x) > 1)
        with np.errstate(divide='ignore'):
            return math.log(0.75) + xp.log1p(-x**2)

    def _pdf_formula(self, x, **kwargs):
        xp = self._xp
        assert not xp.any(xp.abs(x) > 1)
        return 0.75 * (1 - x**2)

    def _cdf_formula(self, x, **kwargs):
        xp = self._xp
        assert not xp.any(xp.abs(x) > 1)
        return 0.5 + 0.75*x - 0.25*x**3

    def _ccdf_formula(self, x, **kwargs):
        xp = self._xp
        assert not xp.any(xp.abs(x) > 1)
        return 0.5 - 0.75*x + 0.25*x**3

    def _icdf_formula(self, p, **kwargs):
        xp = self._xp
        return 2*xp.cos(1/3 * xp.acos(1 - 2*p) + 4*xp.pi/3)

    def _iccdf_formula(self, p, **kwargs):
        xp = self._xp
        return 2*xp.cos(1/3 * xp.acos(2*p - 1) + 4*xp.pi/3)

    def _moment_raw_formula(self, order, **kwargs):
        res = self._moment_central_formula(order, **kwargs)
        # infrastructure considers the origin to be the left endpoint
        # of the support.
        return res * cmath.exp(1j*order*math.pi)

    def _moment_central_formula(self, order, **kwargs):
        xp = self._xp
        if order == 0:
            moment = 1.0 + 0.0j
        else:
            moment = 3*(-1)**(order + 1) / (xp.pi * order)**2 + 0j
        dtype = xp.result_type(self._dtype, 0j)
        return xp.asarray(moment, dtype=dtype, device=self._device)

    def _entropy_formula(self):
        return 5/3 - math.log(3)

    def _logentropy_formula(self, **kwargs):
        return math.log(5/3 - math.log(3))

    def _median_formula(self, **kwargs):
        return 0.0

    def _mode_formula(self, **kwargs):
        return 0.0

    def _sample_formula(self, full_shape, rng, **kwargs):
        xp = self._xp
        return xp.asarray(self._icdf_formula(rng.random(size=full_shape), **kwargs))[()]


# Distribution classes need only define the summary and beginning of the extended
# summary portion of the class documentation. All other documentation, including
# examples, is generated automatically.
_module = sys.modules[__name__].__dict__
for dist_name in __all__:
    _module[dist_name].__doc__ = _combine_docs(_module[dist_name])

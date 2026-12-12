"""Import locations used by pickles written before the distribution modules moved."""

from ._univariate_distribution._distributions import (
    Binomial as Binomial,
    Logistic as Logistic,
    Normal as Normal,
    StandardNormal as StandardNormal,
    Uniform as Uniform,
    VonMises as VonMises,
    _Gamma as _Gamma,
    _LogUniform as _LogUniform,
    _StandardCauchy as _StandardCauchy,
    _TestCircular as _TestCircular,
)

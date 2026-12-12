"""Import locations used by pickles written before the distribution modules moved."""

from ._univariate_distribution._core import (
    CircularDistribution as CircularDistribution,
    ContinuousDistribution as ContinuousDistribution,
    DiscreteDistribution as DiscreteDistribution,
    FoldedDistribution as FoldedDistribution,
    MonotonicTransformedDistribution as MonotonicTransformedDistribution,
    ShiftedScaledDistribution as ShiftedScaledDistribution,
    TransformedDistribution as TransformedDistribution,
    UnivariateDistribution as UnivariateDistribution,
)
from ._univariate_distribution._extensions import (
    Mixture as Mixture,
    OrderStatisticDistribution as OrderStatisticDistribution,
    TruncatedDistribution as TruncatedDistribution,
)
from ._univariate_distribution._util import (
    _IntegerInterval as _IntegerInterval,
    _Parameterization as _Parameterization,
    _RealInterval as _RealInterval,
    _RealParameter as _RealParameter,
)

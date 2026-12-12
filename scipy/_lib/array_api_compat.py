"""Resolve Array API callables pickled before the vendored package moved."""

from scipy._external import array_api_compat as _compat

# Some interpolators saved asarray from a backend-specific submodule.
__path__ = _compat.__path__

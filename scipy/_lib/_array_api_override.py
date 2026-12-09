"""
Override functions from array_api_compat, for use by array-api-extra
and internally.

See also _array_api_compat_vendor.py
"""
import enum

from functools import lru_cache
from types import ModuleType
from typing import Any

import numpy as np
import numpy.typing as npt

from scipy._external import array_api_compat
import scipy._external.array_api_compat.numpy as np_compat
from scipy._external.array_api_compat import (
    is_array_api_obj, is_jax_array, is_numpy_namespace
)
from scipy._lib._sparse import SparseABC


type Array = Any  # To be changed to a Protocol later (see array-api#589)
type ArrayLike = Array | npt.ArrayLike


class _ArrayClsInfo(enum.Enum):
    skip = 0
    numpy = 1
    array_like = 2
    linop = 3
    unknown = 4


@lru_cache(100)
def _validate_array_cls(
        cls: type, sparse_ok=False, masked_ok=False, linop_ok=False
) -> _ArrayClsInfo:
    if issubclass(cls, list | tuple):
        return _ArrayClsInfo.array_like

    # this comes from `_util._asarray_validated`
    if issubclass(cls, SparseABC):
        if not sparse_ok:
            msg = ('Sparse arrays/matrices are not supported by this function. '
                    'Perhaps one of the `scipy.sparse.linalg` functions '
                    'would work instead.')
            raise ValueError(msg)
        # `scipy.sparse` arrays are treated as compatible with NumPy
        # and assumed incompatible with other namespaces
        return _ArrayClsInfo.numpy

    if linop_ok:
        from scipy.sparse.linalg import LinearOperator
        if issubclass(cls, LinearOperator):
            return _ArrayClsInfo.linop

    if issubclass(cls, np.ma.MaskedArray):
        if not masked_ok:
            raise TypeError("Inputs of type `numpy.ma.MaskedArray` are not supported.")
        return _ArrayClsInfo.numpy

    if issubclass(cls, np.matrix):
        raise TypeError("Inputs of type `numpy.matrix` are not supported.")

    if issubclass(cls, np.ndarray | np.generic):
        return _ArrayClsInfo.numpy

    # Note: this must happen after the test for np.generic, because
    # np.float64 and np.complex128 are subclasses of float and complex respectively.
    # This matches the behavior of array_api_compat.
    if issubclass(cls, int | float | complex | bool | type(None)):
        return _ArrayClsInfo.skip

    # Allow mpmath objects for compatibility with mparray
    if 'mpmath' in str(cls):
        return _ArrayClsInfo.skip

    return _ArrayClsInfo.unknown


def array_namespace(
        *arrays: Array, sparse_ok=False, masked_ok=False, linop_ok=False
) -> ModuleType:
    """Get the array API compatible namespace for the arrays xs.

    Parameters
    ----------
    *arrays : sequence of array_like
        Arrays used to infer the common namespace.
    sparse_ok : bool
        ``True`` if `scipy.sparse` arrays should be accepted where the
        namespace would otherwise be NumPy. Default: ``False``.
    masked_ok : bool
        ``True`` if `numpy.ma.MaskedArray` arrays should be accepted where the
        namespace would otherwise be NumPy. Default: ``False``.
    linop_ok : bool | str
        ``True`` if ``scipy.sparse.linalg.LinearOperator`` instances should be
         accepted. Their associated namespaces will participate in over-all
         namespace determination and validation. If ``"np_only"``, only NumPy-backed
         ``LinearOperator``s can be accepted. Default: ``False``.

    Returns
    -------
    namespace : module
        Common namespace.

    Notes
    -----
    Wrapper around `array_api_compat.array_namespace`.

    1. ~~Check for the global switch `SCIPY_ARRAY_API`. If disabled, just~~
       ~~return array_api_compat.numpy namespace and skip all compliance checks.~~

    2. Check for known-bad array classes.
       The following subclasses are not supported and raise and error:

       - `numpy.ma.MaskedArray`
       - `numpy.matrix`
       - NumPy arrays which do not have a boolean or numerical dtype

    3. Coerce array-likes to NumPy arrays and check their dtype.
       Note that non-scalar array-likes can't be mixed with non-NumPy Array
       API objects; e.g.

       - `array_namespace([1, 2])` returns NumPy namespace;
       - `array_namespace(np.asarray([1, 2], [3, 4])` returns NumPy namespace;
       - `array_namespace(cp.asarray([1, 2], [3, 4])` raises an error.
    """
    numpy_arrays = []
    api_arrays = []
    linop_xp = None

    for array in arrays:
        arr_info = _validate_array_cls(type(array), sparse_ok=sparse_ok,  # type:ignore[arg-type]
                                       masked_ok=masked_ok, linop_ok=bool(linop_ok))
        if arr_info is _ArrayClsInfo.skip:
            pass

        elif arr_info is _ArrayClsInfo.numpy:
            if array.dtype.kind in 'iufcb':  # Numeric or bool
                numpy_arrays.append(array)
            elif array.dtype.kind == 'V' and is_jax_array(array):
                # Special case for JAX zero gradient arrays;
                # see array_api_compat._common._helpers._is_jax_zero_gradient_array
                api_arrays.append(array)  # JAX zero gradient array
            else:
                raise TypeError(f"An argument has dtype `{array.dtype!r}`; "
                                "only boolean and numerical dtypes are supported.")

        elif arr_info is _ArrayClsInfo.unknown and is_array_api_obj(array):
            api_arrays.append(array)

        elif arr_info is _ArrayClsInfo.linop:
            xp = array_api_compat.array_namespace(
                array._xp.empty(0))  # skip device check
            if linop_ok == "np_only" and not is_numpy_namespace(xp):
                raise TypeError(
                    "Only NumPy-backed LinearOperator inputs are supported."
                )
            if linop_xp is None:
                linop_xp = xp
            elif linop_xp != xp:
                raise TypeError("Multiple namespaces for array inputs.")

        else:
            # list, tuple, or arbitrary object
            try:
                array = np.asanyarray(array)
            except TypeError:
                raise TypeError("An argument is neither array API compatible nor "
                                "coercible by NumPy.")
            if array.dtype.kind not in 'iufcb':  # Numeric or bool
                raise TypeError(f"An argument has dtype `{array.dtype!r}`; "
                                "only boolean and numerical dtypes are supported.")
            numpy_arrays.append(array)

    if api_arrays:
        # In case of mix of NumPy/ArrayLike and non-NumPy Array API arrays,
        # let array_api_compat.array_namespace raise an error.
        xp = array_api_compat.array_namespace(*numpy_arrays, *api_arrays)
    else:
        # When there are exclusively NumPy and ArrayLikes, skip calling
        # array_api_compat.array_namespace for performance.
        xp = np_compat

    if linop_xp is None:
        return xp

    if not numpy_arrays and not api_arrays:
        return linop_xp

    if linop_xp != xp:
        raise TypeError("Multiple namespaces for array inputs.")

    return xp

"""Utility functions to use Python Array API compatible libraries.

For the context about the Array API see:
https://data-apis.org/array-api/latest/purpose_and_scope.html

The SciPy use case of the Array API is described on the following page:
https://data-apis.org/array-api/latest/use_cases.html#use-case-scipy
"""
import operator
import os
import dataclasses
import functools
import textwrap

from collections.abc import Generator
from contextlib import contextmanager
from contextvars import ContextVar
from types import ModuleType
from typing import Any, Literal
from collections.abc import Iterable

import numpy as np
import numpy.typing as npt

from scipy._external.array_api_compat import (
    is_array_api_obj,
    is_lazy_array,
    is_numpy_array,
    is_cupy_array,
    is_torch_array,
    is_jax_array,
    is_dask_array,
    is_pydata_sparse_array,
    size as xp_size,
    numpy as np_compat,
    device as xp_device,
    is_numpy_namespace as is_numpy,
    is_cupy_namespace as is_cupy,
    is_torch_namespace as is_torch,
    is_jax_namespace as is_jax,
    is_dask_namespace as is_dask,
    is_array_api_strict_namespace as is_array_api_strict,
)
from scipy._external.array_api_compat.common._helpers import _compat_module_name
from scipy._external.array_api_extra.testing import lazy_xp_function
from scipy._lib._array_api_override import array_namespace

import scipy._external.array_api_extra as xpx
import scipy._external.array_api_extra.testing as xpt


__all__ = [
    '_asarray', 'array_namespace', 'assert_almost_equal', 'assert_array_almost_equal',
    'default_xp', 'eager_warns', 'is_lazy_array', 'is_marray', 'is_pydata_sparse_array',
    'is_array_api_strict', 'is_complex', 'is_numeric_scalar_or_ndarray',
    'is_cupy', 'is_dask', 'is_jax', 'is_numpy', 'is_torch',
    'np_compat', 'get_native_namespace_name',
    'SCIPY_DEVICE', 'scipy_namespace_for',
    'xp_assert_close', 'xp_assert_equal', 'xp_assert_less',
    'xp_compat_namespace', 'xp_copy', 'xp_copy_to_numpy', 'xp_device',
    'xp_ravel', 'xp_size',
    'xp_unsupported_param_msg', 'xp_vector_norm', 'xp_capabilities',
    'xp_result_type', 'xp_result_device', 'xp_promote',
    'make_xp_test_case', 'make_xp_pytest_marks', 'make_xp_pytest_param',
    'xp_take', 'enter_numpy_sandwich', 'enter_numpy_sandwich_with_sequence_args',
    'exit_numpy_sandwich', 'tuple_aware_to_xp', 'tuple_aware_xp_assert_close',
]


# For use in the test suite only:
# To control the default device
SCIPY_DEVICE = os.environ.get("SCIPY_DEVICE", "cpu")


type Array = Any  # To be changed to a Protocol later (see array-api#589)
type ArrayLike = Array | npt.ArrayLike


def _check_finite(array: Array, xp: ModuleType) -> None:
    """Check for NaNs or Infs."""
    if not xp.all(xp.isfinite(array)):
        msg = "array must not contain infs or NaNs"
        raise ValueError(msg)

def _asarray(
        array: ArrayLike,
        dtype: Any = None,
        order: Literal['K', 'A', 'C', 'F'] | None = None,
        copy: bool | None = None,
        *,
        xp: ModuleType | None = None,
        check_finite: bool = False,
        subok: bool = False,
        device: Any = None,
    ) -> Array:
    """SciPy-specific replacement for `np.asarray` with `order`, `check_finite`, and
    `subok`.

    Memory layout parameter `order` is not exposed in the Array API standard.
    `order` is only enforced if the input array implementation
    is NumPy based, otherwise `order` is just silently ignored.

    `check_finite` is also not a keyword in the array API standard; included
    here for convenience rather than that having to be a separate function
    call inside SciPy functions.

    `subok` is included to allow this function to preserve the behaviour of
    `np.asanyarray` for NumPy based inputs.

    `device` places the result on the given device. It is ignored for NumPy
    based inputs, where the only device is the (default) CPU.
    """
    if xp is None:
        xp = array_namespace(array, masked_ok=subok)
    if is_numpy(xp):
        # Use NumPy API to support order
        if copy is True:
            array = np.array(array, order=order, dtype=dtype, subok=subok)
        elif subok:
            array = np.asanyarray(array, order=order, dtype=dtype)
        else:
            array = np.asarray(array, order=order, dtype=dtype)
    else:
        try:
            array = xp.asarray(array, dtype=dtype, copy=copy, device=device)
        except TypeError:
            # `xp` lacks features SciPy relies on (e.g. the `device` keyword)
            # so retry with the compat namespace
            coerced_xp = xp_compat_namespace(xp)
            array = coerced_xp.asarray(array, dtype=dtype, copy=copy, device=device)

    if check_finite:
        _check_finite(array, xp)

    return array


def xp_copy(x: Array, *, xp: ModuleType | None = None) -> Array:
    """
    Copies an array.

    Parameters
    ----------
    x : array

    xp : array_namespace

    Returns
    -------
    copy : array
        Copied array

    Notes
    -----
    This copy function does not offer all the semantics of `np.copy`, i.e. the
    `subok` and `order` keywords are not used.
    """
    # Note: for older NumPy versions, `np.asarray` did not support the `copy` kwarg,
    # so this uses our other helper `_asarray`.
    if xp is None:
        xp = array_namespace(x)

    return _asarray(x, copy=True, xp=xp)


def xp_copy_to_numpy(x: Array) -> np.ndarray:
    """Copies a possibly on device array to a NumPy array.

    This function is intended only for converting alternative backend
    arrays to numpy arrays within test code, to make it easier for use
    of the alternative backend to be isolated only to the function being
    tested. `xp_copy_to_numpy` should NEVER be used except in test code
    for the specific purpose mentioned above. In production code, attempts
    to copy device arrays to NumPy arrays should fail, or else functions
    may appear to be working on the GPU when they actually aren't.

    Parameters
    ----------
    x : array

    Returns
    -------
    ndarray
    """
    xp = array_namespace(x)
    if is_numpy(xp):
        # Just return x if it is a Python scalar without a copy attribute.
        return x.copy() if hasattr(x, "copy") else x
    if is_cupy(xp):
        return x.get()
    if is_torch(xp):
        return x.cpu().numpy()
    if is_array_api_strict(xp):
        # array api strict supports multiple devices, so need to
        # ensure x is on the cpu before copying to NumPy.
        return np.asarray(
            xp.asarray(x, device=xp.Device("CPU_DEVICE")), copy=True
        )
    if is_mparray(xp):
        return np.asarray(x._data, dtype=x.dtype)
    # Fall back to np.asarray. This works for dask.array. It
    # currently works for jax.numpy, but hopefully JAX will make
    # the transfer guard workable enough for use in scipy tests, in
    # which case, JAX will have to be handled explicitly.
    # If new backends are added, they may require explicit handling as
    # well.
    return np.asarray(x, copy=True)


_default_xp_ctxvar: ContextVar[ModuleType] = ContextVar("_default_xp")

@contextmanager
def default_xp(xp: ModuleType) -> Generator[None, None, None]:
    """In all ``xp_assert_*`` and ``assert_*`` function calls executed within this
    context manager, test by default that the array namespace is
    the provided across all arrays, unless one explicitly passes the ``xp=``
    the provided across all arrays, unless one explicitly passes the ``xp=``
    parameter.

    Without this context manager, the default value for `xp` is the namespace
    for the desired array (the second parameter of the tests).
    """
    token = _default_xp_ctxvar.set(xp)
    try:
        yield
    finally:
        _default_xp_ctxvar.reset(token)


def eager_warns(warning_type, *, match=None, xp):
    """pytest.warns context manager if arrays of specified namespace are always eager.

    Otherwise, context manager that *ignores* specified warning.
    """
    import pytest
    from scipy._lib._util import ignore_warns
    if is_numpy(xp) or is_array_api_strict(xp) or is_cupy(xp):
        return pytest.warns(warning_type, match=match)
    return ignore_warns(warning_type, match='' if match is None else match)


def _xp_or_default(xp, desired):
    __tracebackhide__ = True  # Hide traceback for py.test

    if xp is None:
        try:
            xp = _default_xp_ctxvar.get()
        except LookupError:
            xp = array_namespace(desired)
    return xp


def _convert_scalar_to_array(x, xp):
    __tracebackhide__ = True  # Hide traceback for py.test

    if isinstance(x, (list, tuple)) or type(x) in (
        int,
        float,
        complex,
        bool,
    ):
        return xp.asarray(x)
    return x


def xp_assert_equal(actual, desired, *, check_dtype=True,
                    check_shape=True, check_0d=True, err_msg='', xp=None):
    __tracebackhide__ = True  # Hide traceback for py.test

    xp = _xp_or_default(xp, desired)
    actual = _convert_scalar_to_array(actual, xp)
    desired = _convert_scalar_to_array(desired, xp)

    return xpt.assert_equal(actual, desired, err_msg=err_msg, check_dtype=check_dtype,
                            check_shape=check_shape, check_scalar=check_0d, xp=xp)


def xp_assert_close(actual, desired, *, rtol=None, atol=0, check_dtype=True,
                    check_shape=True, check_0d=True, err_msg='', xp=None):
    __tracebackhide__ = True  # Hide traceback for py.test

    xp = _xp_or_default(xp, desired)
    actual = _convert_scalar_to_array(actual, xp)
    desired = _convert_scalar_to_array(desired, xp)

    return xpt.assert_close(actual, desired,rtol=rtol, atol=atol,
                            err_msg=err_msg, check_dtype=check_dtype,
                            check_shape=check_shape, check_scalar=check_0d, xp=xp)


def xp_assert_close_nulp(actual, desired, *, nulp=1,
                         check_dtype=True, check_shape=True, check_0d=True,
                         xp=None):
    __tracebackhide__ = True  # Hide traceback for py.test


    xp = _xp_or_default(xp, desired)
    actual = _convert_scalar_to_array(actual, xp)
    desired = _convert_scalar_to_array(desired, xp)

    return xpt.assert_close_nulp(actual, desired, nulp=nulp,
                            check_dtype=check_dtype,
                            check_shape=check_shape, check_scalar=check_0d, xp=xp)

def _assert_less(
    actual, desired, *, check_dtype, check_shape, check_0d,
    err_msg, verbose, xp
):
    __tracebackhide__ = True  # Hide traceback for py.test

    actual = _convert_scalar_to_array(actual, xp)
    desired = _convert_scalar_to_array(desired, xp)
    xpt.assert_less(actual, desired, check_dtype=check_dtype,
                    check_shape=check_shape, check_scalar=check_0d, err_msg=err_msg,
                    verbose=verbose, xp=xp)


def xp_assert_less(actual, desired, *, check_dtype=True,
                   check_shape=True, check_0d=True,
                   err_msg='', verbose=True, xp=None):
    __tracebackhide__ = True  # Hide traceback for py.test

    xp = _xp_or_default(xp, desired)
    _assert_less(
        actual, desired,
        check_dtype=check_dtype, check_shape=check_shape, check_0d=check_0d,
        err_msg=err_msg, verbose=verbose, xp=xp,
    )


def xp_assert_less_equal(
    actual, desired, *, check_dtype=True,
    check_shape=True, check_0d=True, err_msg='', verbose=True, xp=None
):
    __tracebackhide__ = True  # Hide traceback for py.test

    xp = _xp_or_default(xp, desired)
    _assert_less(
        actual, xp.nextafter(desired, desired + 1),
        check_dtype=check_dtype, check_shape=check_shape, check_0d=check_0d,
        err_msg=err_msg, verbose=verbose, xp=xp,
    )


def assert_array_almost_equal(actual, desired, decimal=6, *args, **kwds):
    """Backwards compatible replacement. In new code, use xp_assert_close instead.
    """
    rtol, atol = 0, 1.5*10**(-decimal)
    return xp_assert_close(actual, desired,
                           atol=atol, rtol=rtol, check_dtype=False, check_shape=False,
                           *args, **kwds)


def assert_almost_equal(actual, desired, decimal=7, *args, **kwds):
    """Backwards compatible replacement. In new code, use xp_assert_close instead.
    """
    rtol, atol = 0, 1.5*10**(-decimal)
    return xp_assert_close(actual, desired,
                           atol=atol, rtol=rtol, check_dtype=False, check_shape=False,
                           *args, **kwds)


def xp_unsupported_param_msg(param: Any) -> str:
    return f'Providing {param!r} is only supported for numpy arrays.'


def is_complex(x: Array, xp: ModuleType) -> bool:
    return xp.isdtype(x.dtype, 'complex floating')


def get_native_namespace_name(xp: ModuleType) -> str:
    """Return name for native namespace (without array_api_compat prefix)."""
    name = xp.__name__
    return name.removeprefix(f"{_compat_module_name()}.")


def scipy_namespace_for(xp: ModuleType) -> ModuleType | None:
    """Return the `scipy`-like namespace of a non-NumPy backend

    That is, return the namespace corresponding with backend `xp` that contains
    `scipy` sub-namespaces like `linalg` and `special`. If no such namespace
    exists, return ``None``. Useful for dispatching.
    """

    if is_cupy(xp):
        import cupyx
        return cupyx.scipy

    if is_jax(xp):
        import jax  # pyrefly: ignore[missing-import]
        return jax.scipy

    if is_torch(xp):
        return xp

    if is_mparray(xp):
        return xp

    return None


# maybe use `scipy.linalg` if/when array API support is added
def xp_vector_norm(x: Array, /, *,
                   axis: int | tuple[int, int] | None = None,
                   keepdims: bool = False,
                   ord: int | float = 2,
                   xp: ModuleType | None = None) -> Array:
    xp = array_namespace(x) if xp is None else xp

    # check for optional `linalg` extension
    if hasattr(xp, 'linalg'):
        return xp.linalg.vector_norm(x, axis=axis, keepdims=keepdims, ord=ord)
    else:
        if ord != 2:
            raise ValueError(
                "only the Euclidean norm (`ord=2`) is currently supported in "
                "`xp_vector_norm` for backends not implementing the `linalg` "
                "extension."
            )
        # return (x @ x)**0.5
        # or to get the right behavior with nd, complex arrays
        return xp.sum(xp.conj(x) * x, axis=axis, keepdims=keepdims)**0.5


def xp_ravel(x: Array, /, *, xp: ModuleType | None = None) -> Array:
    # Equivalent of np.ravel written in terms of array API
    # Even though it's one line, it comes up so often that it's worth having
    # this function for readability
    # `masked_ok=True` because this is used heavily in stats
    xp = array_namespace(x, masked_ok=True) if xp is None else xp
    return xp.reshape(x, (-1,))


def xp_swapaxes(a, axis1, axis2, xp=None):
    # Equivalent of np.swapaxes written in terms of array API
    xp = array_namespace(a) if xp is None else xp
    axes = list(range(a.ndim))
    axes[axis1], axes[axis2] = axes[axis2], axes[axis1]
    a = xp.permute_dims(a, axes)
    return a


# utility to find common dtype with option to force floating
def xp_result_type(*args, force_floating=False, xp):
    """
    Returns the dtype that results from applying type promotion rules
    (see Array API Standard Type Promotion Rules) to the arguments. Augments
    standard `result_type` in a few ways:

    - There is a `force_floating` argument that ensures that the result type
      is floating point, even when all args are integer.
    - When a TypeError is raised (e.g. due to an unsupported promotion)
      and `force_floating=True`, we define a custom rule: use the result type
      of the default float and any other floats passed. See
      https://github.com/scipy/scipy/pull/22695/files#r1997905891
      for rationale.
    - This function accepts array-like iterables, which are immediately converted
      to the namespace's arrays before result type calculation. Consequently, the
      result dtype may be different when an argument is `1.` vs `[1.]`.

    Typically, this function will be called shortly after `array_namespace`
    on a subset of the arguments passed to `array_namespace`.
    """
    # prevent double conversion of iterable to array
    # avoid `np.iterable` for torch arrays due to pytorch/pytorch#143334
    # don't use `array_api_compat.is_array_api_obj` as it returns True for NumPy scalars
    args = [(_asarray(arg, subok=True, xp=xp) if is_torch_array(arg) or np.iterable(arg)
            else arg) for arg in args]
    args_not_none = [arg for arg in args if arg is not None]
    if force_floating:
        args_not_none.append(1.0)

    try:  # follow library's preferred promotion rules
        return xp.result_type(*args_not_none)
    except (ValueError, AttributeError):  # all scalars; need at least one array/dtype
        if not force_floating:
            raise
        return xp.result_type(*(args_not_none + [xp.asarray(1.0)])) # skip device check
    except TypeError:  # mixed type promotion isn't defined
        if not force_floating:
            raise
        # use `result_type` of default floating point type and any floats present
        # This can be revisited, but right now, the only backends that get here
        # are array-api-strict (which is not for production use) and PyTorch
        # (due to data-apis/array-api-compat#279).
        float_args = []
        for arg in args_not_none:
            arg_array = xp.asarray(arg) if np.isscalar(arg) else arg
            dtype = getattr(arg_array, 'dtype', arg)
            if xp.isdtype(dtype, ('real floating', 'complex floating')):
                float_args.append(arg)
        return xp.result_type(*float_args, xpx.default_dtype(xp))


def xp_promote(*args, broadcast=False, force_floating=False, order=None, xp):
    """
    Promotes elements of *args to result dtype, ignoring `None`s.
    Includes options for forcing promotion to floating point and
    broadcasting the arrays, again ignoring `None`s.
    Type promotion rules follow `xp_result_type` instead of `xp.result_type`.

    Typically, this function will be called shortly after `array_namespace`
    on a subset of the arguments passed to `array_namespace`.

    This function accepts array-like iterables, which are immediately converted
    to the namespace's arrays before result type calculation. Consequently, the
    result dtype may be different when an argument is `1.` vs `[1.]`.

    Scalars and array-like iterables are converted onto the device of the first
    array argument (if any), so that e.g. a scalar default promoted alongside a
    non-default-device array does not land on the default device (see gh-22680).
    Array arguments always keep their own device.

    See Also
    --------
    xp_result_type
    """
    if not args:
        return args

    _, devices = _xp_result_devices(*args)

    # prevent double conversion of iterable to array
    # avoid `np.iterable` for torch arrays due to pytorch/pytorch#143334
    # don't use `array_api_compat.is_array_api_obj` as it returns True for NumPy scalars
    args = [(_asarray(arg, subok=True, xp=xp, device=d, order=order)
             if is_torch_array(arg) or np.iterable(arg)
             else arg) for arg, d in zip(args, devices)]

    dtype = xp_result_type(*args, force_floating=force_floating, xp=xp)

    args = [(_asarray(arg, dtype=dtype, subok=True, xp=xp, device=d, order=order)
             if arg is not None else arg)
            for arg, d in zip(args, devices)]

    if not broadcast:
        return args[0] if len(args)==1 else tuple(args)

    args_not_none = [arg for arg in args if arg is not None]

    # determine result shape
    shapes = {arg.shape for arg in args_not_none}
    try:
        shape = (np.broadcast_shapes(*shapes) if len(shapes) != 1
                 else args_not_none[0].shape)
    except ValueError as e:
        message = "Array shapes are incompatible for broadcasting."
        raise ValueError(message) from e

    out = []
    for arg in args:
        if arg is None:
            out.append(arg)
            continue

        # broadcast only if needed
        # Even if two arguments need broadcasting, this is faster than
        # `broadcast_arrays`, especially since we've already determined `shape`
        if arg.shape != shape:
            kwargs = {'subok': True} if is_numpy(xp) else {}
            arg = xp.broadcast_to(arg, shape, **kwargs)

        # This is much faster than xp.astype(arg, dtype, copy=False)
        if arg.dtype != dtype:
            arg = xp.astype(arg, dtype)

        out.append(arg)

    return out[0] if len(out)==1 else tuple(out)


def xp_float_to_complex(arr: Array, xp: ModuleType | None = None) -> Array:
    xp = array_namespace(arr) if xp is None else xp
    arr_dtype = arr.dtype
    # The standard float dtypes are float32 and float64.
    # Convert float32 to complex64,
    # and float64 (and non-standard real dtypes) to complex128
    if xp.isdtype(arr_dtype, xp.float32):
        arr = xp.astype(arr, xp.complex64)
    elif xp.isdtype(arr_dtype, 'real floating'):
        arr = xp.astype(arr, xp.complex128)

    return arr


def xp_compat_namespace(xp: ModuleType | None) -> ModuleType:
    """Return the array-api-compat(ible) namespace corresponding to `xp`.

    A user-provided `xp` may be a "raw" namespace (e.g. bare `numpy` or `torch`) that
    lacks features SciPy relies on (such as the `device` keyword of creation functions
    on CuPy <=14.1, xref cupy#9848); resolve it through `array_namespace` with a
    throwaway array. `None` maps to the compat NumPy namespace.
    """
    if xp is None:
        return np_compat
    # the probe array is a throwaway used only to resolve the namespace;
    # its device is irrelevant
    xp_compat = array_namespace(xp.empty(0))  # skip device check
    # Return ``xp`` itself if it is already compatible. This preserves
    # test-facing namespace wrappers like ``_CpuPinningNamespace``.
    return xp if xp.__name__ == xp_compat.__name__ else xp_compat


def xp_result_device(*args):
    """Return the device for the result of a function with inputs `args`,

    The purpose of this function is to be used for input-output device propagation.

    Arguments that do not carry a device - python scalars, NumPy arrays and
    scalars (host data), and arrays of backends without a ``.device`` attribute
    - do not determine the result device and are skipped: the device of the
    first device-carrying argument is returned (combining arrays across devices
    raises inside the backend anyway). Return ``None`` if no argument carries
    a device; creation functions then use the backend's default device, which
    is the correct result device for NumPy and for purely host-data inputs.
    """
    return _xp_result_devices(*args)[0]


def _xp_result_devices(*args):
    """Like `xp_result_device`, but return ``(device, devices)``.

    ``devices[i]`` is the device on which to create argument `i`: `None` for
    arguments that carry their own device (which creation functions preserve),
    the common `device` for Python scalars and host data.
    """
    def _has_own_device(arg):
        """Whether `arg` is an array that carries its own device.

        NumPy arrays and scalars report ``device='cpu'`` but are *host data*:
        converting them to another namespace places them on that namespace's
        *default* device, so for device propagation they must be treated like
        python scalars and created on the inferred common device (see gh-22680).

        This never forwards a device across libraries: arguments reaching the
        device-anchoring call sites have been validated by `array_namespace` at
        the function boundary, which raises for arrays from multiple libraries.
        The only foreign arrays that legitimately appear alongside another
        library's arrays are NumPy arrays and scalars (e.g. numeric parameters
        computed with NumPy), and those are excluded here. A device returned
        for an argument with ``_has_own_device(arg) == True`` therefore always
        belongs to the namespace whose creation functions consume it.

        Backends whose arrays lack the ``.device`` attribute (e.g. Dask; see
        the workarounds in ``array_api_compat.device``) are treated like host
        data. They are effectively single-device, so creating on the backend
        default -- what a `None` anchor means -- is correct for them.
        """
        return (hasattr(arg, "device")
                and not isinstance(arg, (np.ndarray, np.generic, type)))


    device = next((xp_device(arg) for arg in args if _has_own_device(arg)), None)
    devices = [None if _has_own_device(arg) else device for arg in args]
    return device, devices


# np.r_ replacement
def concat_1d(xp: ModuleType | None, *arrays: Iterable[ArrayLike]) -> Array:
    """A replacement for `np.r_` as `xp.concat` does not accept python scalars
       or 0-D arrays.

    Python scalars and host data are created on the device of the first
    array argument, not on the backend's default device; array arguments
    keep their own device (see gh-22680).
    """
    _, devices = _xp_result_devices(*arrays)
    arys = [
        xpx.atleast_nd(xp.asarray(a, device=d), ndim=1, xp=xp)  # type:ignore[union-attr]
        for a, d in zip(arrays, devices)
    ]
    return xp.concat(arys)  # type:ignore[union-attr]


### MArray Helpers ###


def is_marray(xp):
    """Returns True if `xp` is an MArray namespace; False otherwise."""
    return "marray" in xp.__name__


def _count_nonmasked(x, axis, keepdims=False, xp=None):
    xp = array_namespace(x) if xp is None else xp
    if is_marray(xp):
        if np.iterable(axis):
            message = '`axis` must be an integer or None for use with `MArray`.'
            raise NotImplementedError(message)
        return xp.astype(xp.count(x, axis=axis, keepdims=keepdims), x.dtype)
    return (xp_size(x) if axis is None else
            # compact way to deal with axis tuples or ints
            int(np.prod(np.asarray(x.shape)[np.asarray(axis)])))


def _share_masks(*args, xp):
    if is_marray(xp):
        mask = functools.reduce(operator.or_, (arg.mask for arg in args))
        args = [xp.asarray(arg.data, mask=mask) for arg in args]
    return args[0] if len(args) == 1 else args


def _masked_apply(f, *, args, kwargs=None, xp):
    # Unmask array arguments, evaluate function, and apply result mask to outputs.
    # Assumes that when `xp` is an MArray namespace, there is at least one MArray
    # in `args`/`kwargs` and MArrays are the only objects in `args`/`kwargs` with
    # `data` and `mask` attributes. Could/should combine with `xpx.lazy_apply`.
    kwargs = {} if kwargs is None else kwargs

    if not is_marray(xp):
        return f(*args, **kwargs)

    arg_data = (getattr(arg, 'data', arg) for arg in args)
    kwarg_data = (getattr(val, 'data', val) for val in kwargs.values())
    res = f(*arg_data, **dict(zip(kwarg_data, kwargs.keys())))

    masks = (arr.mask for arr in (*args, *kwargs.values()) if hasattr(arr, 'mask'))
    mask = functools.reduce(operator.or_, masks)
    return ((xp.asarray(out, mask=mask) for out in res) if isinstance(res, tuple)
            else xp.asarray(res, mask=mask))


### End MArray Helpers ###


@dataclasses.dataclass(repr=False)
class _XPSphinxCapability:
    cpu: bool | None  # None if not applicable
    gpu: bool | None
    warnings: list[str] = dataclasses.field(default_factory=list)

    def _render(self, value):
        if value is None:
            return "n/a"
        if not value:
            return "⛔"
        if self.warnings:
            res = "⚠️ " + '; '.join(self.warnings)
            assert len(res) <= 20, "Warnings too long"
            return res
        return "✅"

    def __str__(self):
        cpu = self._render(self.cpu)
        gpu = self._render(self.gpu)
        return f"{cpu:20}  {gpu:20}"


def _make_sphinx_capabilities(
    # lists of tuples [(module name, reason), ...]
    skip_backends=(), xfail_backends=(),
    # @pytest.mark.skip/xfail_xp_backends kwargs
    cpu_only=False, np_only=False, out_of_scope=False, exceptions=(),
    # xpx.lazy_xp_backends kwargs
    allow_dask_compute=False, jax_jit=True,
    # list of tuples [(module name, reason), ...]
    warnings = (),
    # Whether the function supports MArrays that wrap one of the supported backends
    marray=None,
    # Whether the function support mparrays
    mparray=None,
    # unused in documentation
    reason=None,
    method_capabilities=None,
):
    if out_of_scope:
        return {"out_of_scope": True}

    exceptions = set(exceptions)

    # Default capabilities
    capabilities = {
        "numpy": _XPSphinxCapability(cpu=True, gpu=None),
        "array_api_strict": _XPSphinxCapability(cpu=True, gpu=None),
        "cupy": _XPSphinxCapability(cpu=None, gpu=True),
        "torch": _XPSphinxCapability(cpu=True, gpu=True),
        "jax.numpy": _XPSphinxCapability(cpu=True, gpu=True,
            warnings=[] if jax_jit else ["no JIT"]),
        # Note: Dask+CuPy is currently untested and unsupported
        "dask.array": _XPSphinxCapability(cpu=True, gpu=None,
            warnings=["computes graph"] if allow_dask_compute else []),
    }

    # documentation doesn't display the reason
    for module, _ in list(skip_backends) + list(xfail_backends):
        # Don't display mparray in tables for now. If desired in the future, add
        # to `capabilities` table above, _make_capabilities_note below, and
        # _process_capabilities_table_entry in _array_api_docs_tables.py
        if module == "mparray":
             continue
        backend = capabilities[module]
        if backend.cpu is not None:
            backend.cpu = False
        if backend.gpu is not None:
            backend.gpu = False

    for module, backend in capabilities.items():
        if np_only and module not in exceptions | {"numpy"}:
            if backend.cpu is not None:
                backend.cpu = False
            if backend.gpu is not None:
                backend.gpu = False
        elif cpu_only and module not in exceptions and backend.gpu is not None:
            backend.gpu = False

    for module, warning in warnings:
        backend = capabilities[module]
        backend.warnings.append(warning)

    # MArrays are either supported or not. If supported, they work with all combinations
    # of device + backend that are supported by the function and MArray itself.
    # Support for MArray and MPArray are indicated with an extra note after the backend
    # table.
    capabilities.update({'marray': marray, 'mparray': mparray})

    return capabilities


def _make_capabilities_note(fun_name, capabilities, extra_note=None):
    if "out_of_scope" in capabilities:
        # It will be better to link to a section of the dev-arrayapi docs
        # that explains what is and isn't in-scope, but such a section
        # doesn't exist yet. Using :ref:`dev-arrayapi` as a placeholder.
        note = f"""
        **Array API Standard Support**

        `{fun_name}` is not in-scope for support of Python Array API Standard compatible
        backends other than NumPy.

        See :ref:`dev-arrayapi` for more information.
        """
        return textwrap.dedent(note)

    marray_note = (f"`{fun_name}` also accepts "
        "`MArrays <https://mdhaber.github.io/marray/tutorial.html>`__ "
        "backed by the backends indicated above; masked values will be treated as "
        "though they were not present." if capabilities.get("marray", False) else "")

    mparray_note = (f"In addition, `{fun_name}` accepts "
        "`MPArrays <https://github.com/mdhaber/mparray>`__; "
        "calculations will be performed with the precision set by ``mpmath.mp.dps``. "
        if capabilities.get("mparray", False) else "")

    # Note: deliberately not documenting array-api-strict
    note = f"""

    .. dropdown:: Array API Standard Support
        :color: primary

        `{fun_name}` has support for Python Array API Standard compatible
        backends in addition to NumPy. The following
        combinations of backend and device (or other capability) are supported.

        ====================  ====================  ====================
        Library               CPU                   GPU
        ====================  ====================  ====================
        NumPy                 {capabilities['numpy']                   }
        CuPy                  {capabilities['cupy']                    }
        PyTorch               {capabilities['torch']                   }
        JAX                   {capabilities['jax.numpy']               }
        Dask                  {capabilities['dask.array']              }
        ====================  ====================  ====================

    {textwrap.indent(marray_note or "", ' '*4)}
    {textwrap.indent(mparray_note or "", ' '*4)}
    {textwrap.indent(extra_note or "",  ' '*4)}

        See :ref:`array-api` for more information.

    """

    return textwrap.dedent(note)


_FUN_NAME_PLACEHOLDER = "__SCIPY_XP_FUN_NAME__"
_DOC_SECTION_BEFORE_NOTES = frozenset(("References", "Examples"))
_CANONICAL_TAIL_ORDER = {
    "Attributes": -2,
    "Methods": -1,
    "Warnings": 0,
    "See Also": 1,
    "Notes": 2,
    "References": 3,
    "Examples": 4,
    ".. index::": 5,
}


def _find_docstring_sections(lines: list[str], base_indent: str) -> list[tuple[str, int]]:
    """Locate top-level NumPyDoc section headers as ``(normalized_name, line_idx)``."""
    sections = []
    n = len(lines)
    for i in range(n):
        if i > 0 and lines[i - 1].strip():
            continue
        raw = lines[i]
        stripped = raw.lstrip()
        if not stripped:
            continue
        indent = raw[: len(raw) - len(stripped)]
        if i > 0 and indent != base_indent:
            continue
        title = stripped.rstrip()
        if title.startswith(".. index::"):
            sections.append((".. index::", i))
            continue
        if i + 1 < n:
            raw_next = lines[i + 1]
            stripped_next = raw_next.lstrip()
            indent_next = raw_next[: len(raw_next) - len(stripped_next)]
            underline = stripped_next.rstrip()
            if (
                indent_next == indent
                and len(underline) >= len(title)
                and (
                    underline.startswith("-" * len(title))
                    or underline.startswith("=" * len(title))
                )
            ):
                norm = " ".join(s.capitalize() for s in title.split(" "))
                sections.append((norm, i))
    return sections


def _canonicalize_tail_sections(
    lines: list[str], sections: list[tuple[str, int]]
) -> tuple[list[str], list[tuple[str, int]], bool]:
    """Ensure tail sections (Warnings, See Also, Notes, References, Examples, .. index::)
    follow canonical NumPyDoc order when out of order.
    """
    first_tail_idx = next(
        (idx for idx, (name, _) in enumerate(sections) if name in _CANONICAL_TAIL_ORDER),
        None,
    )
    if first_tail_idx is None:
        return lines, sections, False

    tail_sections = sections[first_tail_idx:]
    tail_ranks = [_CANONICAL_TAIL_ORDER.get(name, 99) for name, _ in tail_sections]
    if tail_ranks == sorted(tail_ranks):
        return lines, sections, False

    prefix_end = tail_sections[0][1]
    while prefix_end > 0 and not lines[prefix_end - 1].strip():
        prefix_end -= 1
    blocks = []
    for idx, (sec_name, sec_start) in enumerate(tail_sections):
        sec_end = (
            tail_sections[idx + 1][1]
            if idx + 1 < len(tail_sections)
            else len(lines)
        )
        while sec_end > sec_start and not lines[sec_end - 1].strip():
            sec_end -= 1
        blocks.append((_CANONICAL_TAIL_ORDER.get(sec_name, 99), sec_name, lines[sec_start:sec_end]))
    blocks.sort(key=lambda item: item[0])
    rebuilt = lines[:prefix_end]
    for _, _, blk in blocks:
        if rebuilt:
            rebuilt.append("")
        rebuilt.extend(blk)

    new_sections = sections[:first_tail_idx]
    offset = prefix_end + (1 if prefix_end > 0 else 0)
    for _, sec_name, blk in blocks:
        new_sections.append((sec_name, offset))
        offset += len(blk) + 1
    return rebuilt, new_sections, True


def _base_docstring_indent(lines: list[str]) -> str:
    base_indent = ""
    min_indent = None
    for ln in lines[1:]:
        stripped = ln.lstrip()
        if stripped:
            ind_len = len(ln) - len(stripped)
            if min_indent is None or ind_len < min_indent:
                min_indent = ind_len
                base_indent = ln[:ind_len]
    return base_indent


def _insert_capabilities_note(doc: str, note: str | None) -> str | None:
    """Insert an Array API capabilities note into a NumPy-style docstring.

    Appends ``note`` to an existing ``Notes`` section, or creates a new
    ``Notes`` section before ``References``, ``Examples``, or ``.. index::``
    (or at the end of the docstring) without parsing the full docstring, while
    keeping tail sections in canonical NumPyDoc order. If ``note`` is ``None``
    and sections are already in order, returns ``None`` so ``__doc__`` is left
    untouched.
    """
    if note is None:
        if not doc or not doc.strip():
            return None
        lines = doc.splitlines()
        while lines and not lines[-1].strip():
            lines.pop()
        base_indent = _base_docstring_indent(lines)
        sections = _find_docstring_sections(lines, base_indent)
        lines, _, changed = _canonicalize_tail_sections(lines, sections)
        return ("\n".join(lines) + "\n") if changed else None

    note_lines = [ln.rstrip() for ln in note.strip().splitlines()]
    while note_lines and not note_lines[-1]:
        note_lines.pop()

    if not doc or not doc.strip():
        return "\n".join(["Notes", "-----", ""] + note_lines) + "\n"

    lines = doc.splitlines()
    while lines and not lines[-1].strip():
        lines.pop()

    base_indent = _base_docstring_indent(lines)
    indented_note = [f"{base_indent}{ln}" if ln else "" for ln in note_lines]
    sections = _find_docstring_sections(lines, base_indent)
    lines, sections, _ = _canonicalize_tail_sections(lines, sections)

    for idx, (sec_name, sec_start) in enumerate(sections):
        if sec_name == "Notes":
            end_bound = sections[idx + 1][1] if idx + 1 < len(sections) else len(lines)
            insert_after = sec_start
            for k in range(end_bound - 1, -1, -1):
                if lines[k].strip():
                    insert_after = k
                    break
            prefix = lines[: insert_after + 1]
            suffix = lines[end_bound:]
            block = [""] + indented_note + ([""] if suffix else [])
            return "\n".join(prefix + block + suffix) + "\n"

    target_start = None
    for sec_name, sec_start in sections:
        if sec_name in _DOC_SECTION_BEFORE_NOTES or sec_name == ".. index::":
            target_start = sec_start
            break

    notes_header = [f"{base_indent}Notes", f"{base_indent}-----", ""] + indented_note
    if target_start is not None:
        insert_after = -1
        for k in range(target_start - 1, -1, -1):
            if lines[k].strip():
                insert_after = k
                break
        prefix = lines[: insert_after + 1] if insert_after >= 0 else []
        suffix = lines[target_start:]
        block = ([""] if prefix else []) + notes_header + [""]
        return "\n".join(prefix + block + suffix) + "\n"

    return "\n".join(lines + [""] + notes_header) + "\n"


def xp_capabilities(
    *,
    # Alternative capabilities table.
    # Used only for testing this decorator.
    capabilities_table=None,
    # Generate pytest.mark.skip/xfail_xp_backends.
    # See documentation in conftest.py.
    # lists of tuples [(module name, reason), ...]
    skip_backends=None, xfail_backends=None,
    cpu_only=False, np_only=False, reason=None,
    out_of_scope=False, exceptions=(),
    # lists of tuples [(module name, reason), ...]
    warnings=(),
    # xpx.testing.lazy_xp_function kwargs.
    # Refer to array-api-extra documentation.
    allow_dask_compute=False, jax_jit=True,
    # Whether to update the docstring. For instance, scipy.fftpack.fftshift is
    # an alias for numpy.fft.fftshift. We would like to be able to
    # record an xp_capabilities entry for it but do not want to overwrite
    # the docstring of a NumPy function.
    update_docstring=True,
    # Extra note to inject into the docstring
    extra_note=None,
    # Dictionary mapping method names to dictionaries of method
    # specific capabilities for use when when xp_capabilities is
    # applied to a class with varying capabilities per method
    method_capabilities=None,
    # Whether the function supports MArrays that wrap one of the supported backends
    marray=False,
    # Whether the function supports arbitrary precision via mparray.
    mparray=False
):
    """Decorator for a function that states its support among various
    Array API compatible backends.

    This decorator has two effects:
    1. It allows tagging tests with ``@make_xp_test_case`` or
       ``make_xp_pytest_param`` (see below) to automatically generate
       SKIP/XFAIL markers and perform additional backend-specific
       testing, such as extra validation for Dask and JAX;
    2. It automatically adds a note to the function's docstring, containing
       a table matching what has been tested (except in cases where
       ``update_docstring=False, or when the decorator is applied to
       things (like some builtins) whose docstrings cannot be modified.)


    See Also
    --------
    make_xp_test_case
    make_xp_pytest_param
    array_api_extra.testing.lazy_xp_function
    """
    skip_backends = [] if skip_backends is None else skip_backends
    xfail_backends = [] if xfail_backends is None else xfail_backends

    capabilities_table = (xp_capabilities_table if capabilities_table is None
                          else capabilities_table)

    if out_of_scope:
        np_only = True

    if method_capabilities is None:
        method_capabilities = {}
    for method, capabilities in method_capabilities.items():
        # Fill in missing entries of method capabilities with
        # defaults if any entries are missing.
        method_capabilities[method] = dict(
            skip_backends=[],
            xfail_backends=[],
            cpu_only=False,
            np_only=False,
            out_of_scope=False,
            reason=None,
            exceptions=(),
            warnings=(),
            allow_dask_compute=False,
            jax_jit=True,
            marray=False,
            mparray=False,
        ) | capabilities
        if not method_capabilities[method]["mparray"]:
            method_capabilities[method]["skip_backends"] += (
                [("mparray", "mparray not supported for this method")])

    if not mparray:
        skip_backends += [("mparray", "mparray not supported for this function")]
    capabilities = dict(
        skip_backends=skip_backends,
        xfail_backends=xfail_backends,
        cpu_only=cpu_only,
        np_only=np_only,
        out_of_scope=out_of_scope,
        reason=reason,
        exceptions=exceptions,
        allow_dask_compute=allow_dask_compute,
        jax_jit=jax_jit,
        warnings=warnings,
        method_capabilities=method_capabilities,
        marray=marray,
        mparray=mparray,
    )
    add_note = update_docstring and (not np_only or out_of_scope)
    note_template = (
        _make_capabilities_note(
            _FUN_NAME_PLACEHOLDER,
            _make_sphinx_capabilities(**capabilities),
            extra_note,
        )
        if add_note
        else None
    )

    def decorator(f):
        # Don't use a wrapper, as in some cases @xp_capabilities is
        # applied to a ufunc
        capabilities_table[f] = capabilities
        if not update_docstring:
            return f
        note = note_template.replace(_FUN_NAME_PLACEHOLDER, f.__name__) if note_template else None
        doc = _insert_capabilities_note(getattr(f, "__doc__", None) or "", note)
        if doc is not None:
            try:
                f.__doc__ = doc
            except (AttributeError, TypeError):
                # Can't update __doc__ on ufuncs if SciPy was compiled against
                # NumPy < 2.2 (AttributeError), nor on extension types such as
                # Cython ``cdef class``es (TypeError: immutable type). The
                # capabilities are still recorded in the table.
                pass

        return f
    return decorator


def make_xp_test_case(*funcs, capabilities_table=None):
    capabilities_table = (xp_capabilities_table if capabilities_table is None
                          else capabilities_table)
    """Generate pytest decorator for a test function that tests functionality
    of one or more Array API compatible functions.

    Read the parameters of the ``@xp_capabilities`` decorator applied to the
    listed functions and:

    - Generate the ``@pytest.mark.skip_xp_backends`` and
      ``@pytest.mark.xfail_xp_backends`` decorators
      for the decorated test function
    - Tag the function with `xpx.testing.lazy_xp_function`

    Example::

        @make_xp_test_case(f1)
        def test_f1(xp):
            ...

        @make_xp_test_case(f2)
        def test_f2(xp):
            ...

        @make_xp_test_case(f1, f2)
        def test_f1_and_f2(xp):
            ...

    The above is equivalent to::
        @pytest.mark.skip_xp_backends(...)
        @pytest.mark.skip_xp_backends(...)
        @pytest.mark.xfail_xp_backends(...)
        @pytest.mark.xfail_xp_backends(...)
        def test_f1(xp):
            ...

    etc., where the arguments of ``skip_xp_backends`` and ``xfail_xp_backends`` are
    determined by the ``@xp_capabilities`` decorator applied to the functions.

    Notes
    -----

    To allow use of ``make_xp_test_case`` with classes, elements of ``funcs`` may
    also be tuples of the form ``(cls, method_name)`` consisting of a ``type`` and
    a string giving the name of a method. ``lazy_xp_function`` will be applied to the
    method of interest. Capabilities for the method with name ``method_name`` can
    be specified in the ``method_capabilities`` kwarg in the application of
    ``xp_capabilities`` to ``cls``. If no ``method_capabilities`` entry is given
    for ``method_name``, then the capabilities default to the class level
    capabilities.

    Tuples of the form ``(cls, method_name)`` are used instead of ``cls.method`` in
    order to handle inheritance gracefully, since if ``cls`` derives from a parent
    class, ``cls.method`` will be a reference to the parent method, potentially
    causing problems for ``lazy_xp_function``.

    See Also
    --------
    xp_capabilities
    make_xp_pytest_marks
    make_xp_pytest_param
    array_api_extra.testing.lazy_xp_function
    """
    marks = make_xp_pytest_marks(*funcs, capabilities_table=capabilities_table)
    return lambda func: functools.reduce(lambda f, g: g(f), marks, func)


def make_xp_pytest_param(func, *args, additional_marks=None, capabilities_table=None):
    """Variant of ``make_xp_test_case`` that returns a pytest.param for a function,
    with all necessary skip_xp_backends and xfail_xp_backends marks applied::

        @pytest.mark.parametrize(
            "func", [make_xp_pytest_param(f1), make_xp_pytest_param(f2)]
        )
        def test(func, xp):
            ...

    The above is equivalent to::

        @pytest.mark.parametrize(
            "func", [
                pytest.param(f1, marks=[
                    pytest.mark.skip_xp_backends(...),
                    pytest.mark.xfail_xp_backends(...), ...]),
                pytest.param(f2, marks=[
                    pytest.mark.skip_xp_backends(...),
                    pytest.mark.xfail_xp_backends(...), ...]),
        )
        def test(func, xp):
            ...

    Parameters
    ----------
    func : Callable | tuple[type, str]
        Function to be tested. It must be decorated with ``@xp_capabilities``.
        Alternatively, a tuple of the form ``(cls, method_name)``, where
        ``cls`` must be decorated with ``@xp_capabilities``, specifying
        that one wants marks for a particular method of the given class.
        See the Notes section of the docstring for ``make_xp_test_case`` for
        more info.

        Note that if func is a tuple, then only the first entry is actually
        used in the resulting pytest param, and the second entry is only
        used to specify capabilities for a particular given method and tell
        the testing infra to apply ``lazy_xp_function`` to that method.::

        @pytest.mark.parametrize("cls", [(A, "f"), (B, "f"), C])
        def test(cls, xp):
            # cls iterates over A, B, C.
    *args : Any, optional
        Extra pytest parameters for the use case, e.g.::

        @pytest.mark.parametrize("func,verb", [
            make_xp_pytest_param(f1, "hello"),
            make_xp_pytest_param(f2, "world")])
        def test(func, verb, xp):
            # iterates on (func=f1, verb="hello")
            # and (func=f2, verb="world")
    additional_marks : pytest.MarkDecorator | list[pytest.MarkDecorator]
        Additional pytest marks to add to the parameter, e.g.
        ``pytest.mark.slow``.

    See Also
    --------
    xp_capabilities
    make_xp_test_case
    make_xp_pytest_marks
    array_api_extra.testing.lazy_xp_function
    """
    import pytest

    marks = make_xp_pytest_marks(func, capabilities_table=capabilities_table)
    if additional_marks is not None:
        if isinstance(additional_marks, pytest.MarkDecorator):
            additional_marks = [additional_marks]
        marks.extend(additional_marks)
    if isinstance(func, tuple):
        func, _ = func
    return pytest.param(func, *args, marks=marks, id=func.__name__)


def make_xp_pytest_marks(*funcs, capabilities_table=None):
    """Variant of ``make_xp_test_case`` that returns a list of pytest marks,
    which can be used with the module-level `pytestmark = ...` variable::

        pytestmark = make_xp_pytest_marks(f1, f2)

        def test(xp):
            ...

    In this example, the whole test module is dedicated to testing `f1` or `f2`,
    and the two functions have the same capabilities, so it's unnecessary to
    cherry-pick which test tests which function.
    The above is equivalent to::

        pytestmark = [
            pytest.mark.skip_xp_backends(...),
            pytest.mark.xfail_xp_backends(...), ...]),
        ]

        def test(xp):
            ...

    See Also
    --------
    xp_capabilities
    make_xp_test_case
    make_xp_pytest_param
    array_api_extra.testing.lazy_xp_function
    """
    capabilities_table = (xp_capabilities_table if capabilities_table is None
                          else capabilities_table)
    import pytest

    marks = []
    # func may be a (cls, method_name) pair. This objs list will store cls
    # if the corresponding entry of funcs is such a tuple, and func otherwise.
    # the objs list is passed to the uses_xp_capabilities mark and used in
    # check_xp_untested. The intention is that all classes ``cls`` which advertise
    # support must have at least one test that uses the ``xp`` fixture along
    # with ``make_xp_test_case(cls)``. Testing is not enforced at the method level
    # since the documentation of capabilities is done at the class level.
    objs = []

    for func in funcs:
        if isinstance(func, tuple):
            cls, method = func
            capabilities = capabilities_table[cls]
            if method in capabilities["method_capabilities"]:
                capabilities = capabilities["method_capabilities"][method]
            objs.append(cls)
        else:
            capabilities = capabilities_table[func]
            objs.append(func)

        exceptions = capabilities['exceptions']
        reason = capabilities['reason']

        if capabilities['cpu_only']:
            marks.append(pytest.mark.skip_xp_backends(
                cpu_only=True, exceptions=exceptions, reason=reason))
        if capabilities['np_only']:
            marks.append(pytest.mark.skip_xp_backends(
                np_only=True, exceptions=exceptions, reason=reason))

        for mod_name, reason in capabilities['skip_backends']:
            marks.append(pytest.mark.skip_xp_backends(mod_name, reason=reason))
        for mod_name, reason in capabilities['xfail_backends']:
            marks.append(pytest.mark.xfail_xp_backends(mod_name, reason=reason))

        lazy_kwargs = {k: capabilities[k]
                       for k in ('allow_dask_compute', 'jax_jit')}
        lazy_xp_function(func, **lazy_kwargs)

    # Inject a marker which will help us identify tests using the xp
    # fixture which do not use xp_capabilities.
    marks.append(pytest.mark.uses_xp_capabilities(True, funcs=objs))

    return marks


# Is it OK to have a dictionary that is mutated (once upon import) in many places?
xp_capabilities_table = {}


def xp_device_type(a: Array) -> Literal["cpu", "cuda", None]:
    if is_numpy_array(a):
        return "cpu"
    if is_cupy_array(a):
        return "cuda"
    if is_torch_array(a):
        # TODO this can return other backends e.g. tpu but they're unsupported in scipy
        return a.device.type
    if is_jax_array(a):
        # TODO this can return other backends e.g. tpu but they're unsupported in scipy
        return "cuda" if (p := a.device.platform) == "gpu" else p
    if is_dask_array(a):
        return xp_device_type(a._meta)
    # array-api-strict is a stand-in for unknown libraries; don't special-case it
    return None


def xp_isscalar(x):
    return np.isscalar(x) or (is_array_api_obj(x) and x.ndim == 0)


def is_mparray(xp):
    return "mparray" in str(xp)


def xp_interp(x1, x, y, *, left=None, right=None, xp=None):
    # vectorized, array API interpolation along last axis
    xp = array_namespace(x1, x, y) if xp is None else xp
    x1, x, y = xp_promote(x1, x, y, force_floating=True, xp=xp)
    out_shape = x1.shape

    if is_numpy(xp) and x.ndim <= 1 and y.ndim <= 1:
        res = np.interp(x1, x, y, left=left, right=right)
        return res.astype(x1.dtype)

    ndim = max(x1.ndim, x.ndim, y.ndim)
    x1 = xpx.atleast_nd(x1, ndim=ndim)
    x = xpx.atleast_nd(x, ndim=ndim)
    y = xpx.atleast_nd(y, ndim=ndim)

    # sort x in ascending order for efficient binary search
    j = xp.argsort(x, axis=-1)
    x = xp.take_along_axis(x, j, axis=-1)
    y = xp.take_along_axis(y, j, axis=-1)

    # binary search for adjacent elements of `x` that bound elements of `x1`
    i = xp.clip(xpx.searchsorted(x, x1) - 1, 0, x.shape[-1]-2)

    # interpolation
    xi = xp.take_along_axis(x, i, axis=-1)
    xip1 = xp.take_along_axis(x, i+1, axis=-1)
    yi = xp.take_along_axis(y, i, axis=-1)
    yip1 = xp.take_along_axis(y, i+1, axis=-1)
    res = yi + (x1 - xi) * (yip1 - yi) / (xip1 - xi)

    # clip to bounds, don't extrapolate
    xl = x[..., 0:1]
    xr = x[..., -1:]
    left = y[..., 0:1] if left is None else left
    right = y[..., -1:] if right is None else right
    res, left, right = xp.broadcast_arrays(res, left, right)
    res = xp.where(x1 < xl, left, res)
    res = xp.where(x1 > xr, right, res)
    return xp.reshape(res, out_shape)


def xp_spacing(x, xp=None):
    xp = array_namespace(x) if xp is None else xp

    if is_numpy(xp) or is_jax(xp):
        return xp.spacing(x)

    return xp.nextafter(x, xp.copysign(xp.inf, x)) - x


def xp_take(data, indices, axis=None, mode='raise', *, xp):
    # like xp.take, except supports the ``mode`` kwarg.
    if is_numpy(xp):
        return np.take(data, indices, axis=axis, mode=mode)

    if axis is None:
        data = xp.reshape(data, (-1,))
        axis = 0

    if mode not in ('raise', 'clip', 'wrap'):
        raise ValueError(f"Unsupported mode: {mode!r}")

    n = data.shape[axis]
    if n == 0:
        if indices.shape[0] != 0:
            raise IndexError("cannot take from an empty axis")
        return xp.take(data, indices, axis=axis)

    if mode == 'clip':
        indices = xp.clip(indices, 0, n - 1)
    elif mode == 'wrap':
        indices = indices % n
    elif xp.any((indices < -n) | (indices >= n)):
        # mode == 'raise', this will lead to a tracer failure
        # under the JAX JIT and so shouldn't be used in functions
        # where we aim to provide JAX support.
        raise IndexError("index out of bounds")

    return xp.take(data, indices, axis=axis)


def is_numeric_scalar_or_ndarray(x):
    """Return True if x is None, a numerical scalar, or a numerical ndarray.

    These inputs can bypass array_namespace validation when all inputs
    satisfy this predicate.
    """
    if x is None or type(x) in (bool, int, float, complex):
        return True
    if type(x) is np.ndarray or isinstance(x, np.generic):
        return x.dtype.kind in 'iufcb'
    return False


def enter_numpy_sandwich(*args, sparse_ok=False, linop_ok=False):
    """Returns args converted to NumPy along with target xp backend and device.

    Helper for the NumPy sandwich pattern for baseline ``xp``
    support. The sandwich converts inputs to NumPy arrays, keeps track
    of the desired output backend and device, and converts back after
    calculation is finished. Python scalars and non-array objects are
    left unconverted in order to ensure proper NEP-50 support.

    Parameters
    ----------
    *args : tuple, optional
    sparse_ok : bool
        ``True`` if function can support SciPy sparse arrays when ``xp`` is NumPy.
    linop_ok : bool
        ``True`` if function can accept (NumPy-backed)
        ``scipy.sparse.linalg.LinearOperator`` instances.

    Returns
    -------
    converted_args : tuple
    xp : ModuleType
    device : object

    """
    if all(is_numeric_scalar_or_ndarray(arg) for arg in args):
        return args, np_compat, None

    xp = array_namespace(*args, sparse_ok=sparse_ok, linop_ok=linop_ok)

    if is_numpy(xp):
        return args, xp, None

    if linop_ok:
        from scipy.sparse.linalg import LinearOperator
        if any(isinstance(arg, LinearOperator) for arg in args):
            raise TypeError(
                "Only NumPy-backed LinearOperator inputs are supported."
            )

    device = xp_result_device(*args)

    converted = tuple(
        np.asarray(arg) if is_array_api_obj(arg) else arg for arg in args
    )

    return converted, xp, device


def enter_numpy_sandwich_with_sequence_args(
        *args, sequence_args=(), sparse_ok=False, linop_ok=False
):
    """Like enter_numpy_sandwich but args that take sequences of arrays.

    Parameters
    ----------
    *args : tuple, optional
    sequence_args : tuple of int, optional
        Indices for args which contain a sequence of arrays whose array
        members must participate individually in ``array_namespace`` and
        ``xp_result_device`` and which should be converted to NumPy arrays
        if needed.
    sparse_ok : bool
        ``True`` if function can support SciPy sparse arrays when ``xp`` is NumPy.
    linop_ok : bool
        ``True`` if function can accept (NumPy-backed)
        ``scipy.sparse.linalg.LinearOperator`` instances.

    Returns
    -------
    converted_args : tuple
        Input args with arrays and array members of sequences corresponding
        to ``sequence_args`` converted to NumPy ``ndarray``.
    xp : ModuleType
    device : object

    Examples
    --------
    >>> import jax.numpy as jnp
    >>> from scipy._lib._array_api import enter_numpy_sandwich_with_sequence_args
    >>> x = jnp.ones(3, dtype=jnp.float32)

    With `sequence_args`, `(1, 2)` is treated as a sequence of two scalars.

    >>> enter_numpy_sandwich_with_sequence_args(x, (1, 2), sequence_args=(1,))[0]
    (array([1., 1., 1.], dtype=float32), (1, 2))

    """
    array_inputs = []
    for i, arg in enumerate(args):
        if arg is None:
            continue
        if i in sequence_args:
            array_inputs.extend(arg)
        else:
            array_inputs.append(arg)

    xp = array_namespace(*array_inputs, sparse_ok=sparse_ok, linop_ok=linop_ok)
    if is_numpy(xp):
        return args, xp, None
    if linop_ok:
        from scipy.sparse.linalg import LinearOperator
        if any(isinstance(arg, LinearOperator) for arg in array_inputs):
            raise TypeError(
                "Only NumPy-backed LinearOperator inputs are supported."
            )
    device = xp_result_device(*array_inputs)

    converted = list(args)
    for i, arg in enumerate(args):
        if arg is None:
            continue
        if i in sequence_args:
            converted[i] = tuple(
                np.asarray(x) if is_array_api_obj(x) else x for x in arg
            )
        elif is_array_api_obj(arg):
            converted[i] = np.asarray(arg)

    return tuple(converted), xp, device


def exit_numpy_sandwich(res, xp, device):
    """Convert results of a NumPy computation to the original namespace.

    If the namespace is NumPy, return the result unchanged, preserving
    scalar return types.
    """
    if is_numpy(xp):
        return res
    return tuple_aware_to_xp(res, xp, device=device)


def _copy_if_negative_strides(x):
    if isinstance(x, np.ndarray) and min(x.strides, default=0) < 0:
        return x.copy()
    return x


def tuple_aware_to_xp(x, xp, *, device=None):
    """Convert array x to xp array and tuple of arrays to tuple of xp arrays."""
    if is_torch(xp):
        # Work around PyTorch's lack of support for negative strides.
        if isinstance(x, tuple):
            return tuple(xp.asarray(_copy_if_negative_strides(x_i), device=device)
                         for x_i in x)
        return xp.asarray(_copy_if_negative_strides(x), device=device)
    if isinstance(x, tuple):
        return tuple(xp.asarray(x_i, device=device) for x_i in x)
    return xp.asarray(x, device=device)


def tuple_aware_xp_assert_close(actual, desired, **kwargs):
    # like xp_assert_close, but can handle tuples of arrays.
    assert isinstance(actual, tuple) == isinstance(desired, tuple)

    if not isinstance(desired, tuple):
        actual, desired = (actual,), (desired,)
    for actual_i, desired_i in zip(actual, desired):
        xp_assert_close(actual_i, desired_i, **kwargs)

def xp_arange(start, /, stop=None, step=1, *, dtype=None, device=None, xp):
    """
    Array API arange with explicit device support for CuPy.
    https://github.com/cupy/cupy/issues/9848
    """
    if device is None:
        return xp.arange(start, stop, step, dtype=dtype)  # skip device check

    if is_cupy(xp):
        # Work around https://github.com/cupy/cupy/issues/9848.
        if int(device) == xp.cuda.runtime.getDevice():
            return xp.arange(start, stop, step, dtype=dtype)  # skip device check

        with xp.cuda.Device(device):
            return xp.arange(start, stop, step, dtype=dtype)  # skip device check

    return xp.arange(start, stop, step, dtype=dtype, device=device)

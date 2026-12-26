import pytest

from scipy._lib._array_api import np_compat as np
from scipy._lib._array_api import (
    array_namespace, make_xp_pytest_param, xp_assert_close, xp_capabilities,
    xp_result_device
)

local_capabilities_table = {}  # type:ignore[var-annotated]

# B is a child of A which inherits the method g which is array-agnostic
# so long as the method f is supported. A.f does not support the JAX jit but
# B.f does support the JAX jit. Test that this inheritance does not
# cause problems when testing with JAX jit.

@xp_capabilities(
    capabilities_table=local_capabilities_table,
    cpu_only=True,
    jax_jit=False,
    skip_backends=[
        ("dask.array", ""),
    ],
)
class A:
    def __init__(self, x):
        xp = array_namespace(x)
        self._xp = xp
        # the NumPy round-trip must return results on the input's device
        self._device = xp_result_device(x)
        self.x = np.asarray(x)

    def f(self, y):
        y = np.asarray(y)
        return self._xp.asarray(np.matmul(self.x, y), device=self._device)

    def g(self, y, z):
        return self.f(y) + self.f(z)


@xp_capabilities(
    capabilities_table=local_capabilities_table,
    cpu_only=True,
    skip_backends=[("dask.array", "")],
)
class B(A):
    def __init__(self, x):
        xp = array_namespace(x)
        self._xp = xp
        self.x = xp.asarray(x)

    def f(self, y):
        return self._xp.matmul(self.x, y)


@pytest.mark.parametrize(
    "cls",
    [
        make_xp_pytest_param((A, "g"), capabilities_table=local_capabilities_table),
        make_xp_pytest_param((B, "g"), capabilities_table=local_capabilities_table),
    ],
)
def test_no_spooky_action_at_a_distance(cls, xp):
    # test that application of lazy_xp_function to a method which is inherited
    # from a parent class do not propagate to the parent class. Calls to A.g
    # will raise here if A.g was accidentally jitted.
    x = xp.asarray([1.1, 2.2, 3.3])
    y = xp.asarray([1.0, 2.0, 3.0])
    z = xp.asarray([3.0, 4.0, 5.0])
    foo = cls(x)
    observed = foo.g(y, z)
    expected = xp.asarray(44.0)[()]
    xp_assert_close(observed, expected)


def test_extension_type():
    # Extension types (e.g. Cython ``cdef class``es) have an immutable
    # ``__doc__``; the decorator must still record their capabilities.
    from scipy.spatial import cKDTree

    table = {}
    doc = cKDTree.__doc__
    assert xp_capabilities(np_only=True, capabilities_table=table)(cKDTree) is cKDTree
    assert table[cKDTree]["np_only"] is True
    assert cKDTree.__doc__ == doc


def test_docstring_note_insertion():
    from scipy._lib._docscrape import FunctionDoc

    def f_with_notes():
        """Summary.

        Parameters
        ----------
        x : array_like

        Notes
        -----
        Existing note.

        Examples
        --------
        >>> 1 + 1
        2
        """

    def f_without_notes():
        """Summary.

        Examples
        --------
        >>> 1 + 1
        2
        """

    def f_np_only():
        """Summary.

        Unmodified custom docstring.
        """

    table = {}
    xp_capabilities(cpu_only=True, capabilities_table=table)(f_with_notes)
    xp_capabilities(cpu_only=True, capabilities_table=table)(f_without_notes)
    orig_np_doc = f_np_only.__doc__
    xp_capabilities(np_only=True, capabilities_table=table)(f_np_only)

    parsed_with = FunctionDoc(f_with_notes)
    notes_with = "\n".join(parsed_with["Notes"])
    assert "Existing note." in notes_with
    assert "Array API Standard Support" in notes_with
    assert "`f_with_notes`" in notes_with
    assert ">>> 1 + 1" in "\n".join(parsed_with["Examples"])

    parsed_without = FunctionDoc(f_without_notes)
    notes_without = "\n".join(parsed_without["Notes"])
    assert "Array API Standard Support" in notes_without
    assert "`f_without_notes`" in notes_without
    assert f_without_notes.__doc__.index("Notes") < f_without_notes.__doc__.index("Examples")

    assert f_np_only.__doc__ == orig_np_doc


def test_docstring_tail_section_ordering():
    def f_out_of_order():
        """Summary.

        Notes
        -----
        Existing note.

        References
        ----------
        .. [1] Ref

        See Also
        --------
        other_fn

        Examples
        --------
        >>> 1 + 1
        2
        """

    table = {}
    xp_capabilities(cpu_only=True, capabilities_table=table)(f_out_of_order)
    doc = f_out_of_order.__doc__
    assert doc.index("See Also") < doc.index("Notes") < doc.index("References") < doc.index("Examples")
    assert "Array API Standard Support" in doc

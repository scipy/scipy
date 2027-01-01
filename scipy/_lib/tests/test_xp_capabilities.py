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


def test_append_notes_section_equivalence():
    from scipy._lib._array_api import _append_notes_section
    from scipy._lib._docscrape import NumpyDocString

    note = "\n\n.. dropdown:: Array API Standard Support\n    :color: primary\n\n    Details.\n"

    docstrings = [
        # Single-line summary only
        "Single line summary.",
        # Empty / None-equivalent
        "",
        # Summary + Notes at end
        """Summary.

        Extended summary.

        Notes
        -----
        Existing note.
        """,
        # Notes followed by References and Examples
        """Summary.

        Notes
        -----
        Existing note.

        References
        ----------
        .. [1] Ref.

        Examples
        --------
        >>> 1 + 1
        2
        """,
        # No Notes, has References and Examples
        """Summary.

        Parameters
        ----------
        x : array_like
            Input.

        References
        ----------
        .. [1] Ref.

        Examples
        --------
        >>> 1 + 1
        2
        """,
        # No Notes, Examples only
        """Summary.

        Examples
        --------
        >>> 1 + 1
        2
        """,
        # Unindented multi-section docstring with === underline
        "Summary.\n\nNotes\n=====\nExisting.\n\nExamples\n========\n>>> 1\n1\n",
        # Notes followed by .. index::
        """Summary.

        Notes
        -----
        Existing.

        .. index::
           single: foo
        """,
    ]

    for raw in docstrings:
        updated = _append_notes_section(raw, note)
        ref = NumpyDocString(raw)
        ref["Notes"].append(note)
        parsed_updated = NumpyDocString(updated)
        parsed_ref = NumpyDocString(str(ref))
        assert parsed_updated["Notes"] == parsed_ref["Notes"]
        assert parsed_updated["Summary"] == parsed_ref["Summary"]
        assert parsed_updated["References"] == parsed_ref["References"]
        assert parsed_updated["Examples"] == parsed_ref["Examples"]
        # Ensure Notes comes before References/Examples/index when present
        if "References" in updated:
            assert updated.index("Notes") < updated.index("References")
        if "Examples" in updated:
            assert updated.index("Notes") < updated.index("Examples")
        if ".. index::" in updated:
            assert updated.index("Notes") < updated.index(".. index::")

    # Verify original indentation is preserved without dedenting.
    indented = (
        "Summary.\n\n"
        "        Notes\n"
        "        -----\n"
        "        Existing note.\n\n"
        "        References\n"
        "        ----------\n"
        "        .. [1] Ref.\n"
    )
    updated_indented = _append_notes_section(indented, "Line 1.\n\nLine 2.\n")
    assert updated_indented == (
        "Summary.\n\n"
        "        Notes\n"
        "        -----\n"
        "        Existing note.\n\n"
        "        Line 1.\n\n"
        "        Line 2.\n\n"
        "        References\n"
        "        ----------\n"
        "        .. [1] Ref.\n"
    )


def test_xp_capabilities_skips_np_only_docstring():
    original = "Summary.\n\n    Notes\n    -----\n    Unchanged.\n"

    def f(x):
        return x

    f.__doc__ = original
    table = {}
    g = xp_capabilities(capabilities_table=table, np_only=True)(f)
    assert g.__doc__ is original

    # out_of_scope still gets the Array API note even with None docstring
    table_oos = {}

    @xp_capabilities(capabilities_table=table_oos, out_of_scope=True)
    def h(x):
        return x

    assert h.__doc__ is not None
    assert "not in-scope" in h.__doc__
    assert "Notes\n-----" in h.__doc__

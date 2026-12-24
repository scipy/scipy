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


def test_xp_capabilities_avoids_functiondoc(monkeypatch):
    # Regression test for gh-27359: xp_capabilities must not invoke
    # FunctionDoc at import time.
    import scipy._lib._array_api as array_api_mod
    import scipy._lib._docscrape as docscrape

    def _fail(*args, **kwargs):
        raise AssertionError("FunctionDoc should not be called by xp_capabilities")

    monkeypatch.setattr(docscrape, "FunctionDoc", _fail)
    if hasattr(array_api_mod, "FunctionDoc"):
        monkeypatch.setattr(array_api_mod, "FunctionDoc", _fail)

    table = {}

    @xp_capabilities(capabilities_table=table)
    def f_supported(x):
        """Summary line.

        Parameters
        ----------
        x : array_like
            Input array.

        Examples
        --------
        >>> f_supported([1, 2])
        """

    @xp_capabilities(out_of_scope=True, capabilities_table=table)
    def f_out_of_scope(x):
        """Out of scope summary."""

    @xp_capabilities(np_only=True, capabilities_table=table)
    def f_np_only(x):
        """NumPy only summary.

        Parameters
        ----------
        x : array_like
            Input.
        """

    assert "Array API Standard Support" in f_supported.__doc__
    assert "not in-scope" in f_out_of_scope.__doc__
    assert "Array API Standard Support" not in f_np_only.__doc__


def test_xp_capabilities_np_only_leaves_docstring_untouched():
    table = {}
    original = "Summary.\n\n    Custom formatting  preserved.\n"

    def f(x):
        pass

    f.__doc__ = original
    xp_capabilities(np_only=True, capabilities_table=table)(f)
    assert f.__doc__ == original


@pytest.mark.parametrize(
    "raw_doc, expected_section_order",
    [
        # Existing Notes at end
        (
            """Summary.

            Parameters
            ----------
            x : array_like
                Input.

            Notes
            -----
            Existing note.
            """,
            ["Notes"],
        ),
        # Existing Notes followed by References and Examples
        (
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
            ["Notes", "References", "Examples"],
        ),
        # Existing Notes containing an rST subsection and table must not split Notes
        (
            """Summary.

            Notes
            -----
            Intro text.

            Algorithm Details
            ~~~~~~~~~~~~~~~~~
            ====  ====
            Col1  Col2
            ====  ====
            1     2
            ====  ====

            Examples
            --------
            >>> 1 + 1
            2
            """,
            ["Notes", "Examples"],
        ),
        # Case-insensitive Notes header (no duplicate Notes section)
        (
            """Summary.

            NOTES
            -----
            Upper-case notes.

            Examples
            --------
            >>> 1 + 1
            2
            """,
            ["Notes", "Examples"],
        ),
        # Existing Notes followed by .. index::
        (
            """Summary.

            Notes
            -----
            Existing note.

            .. index:: array api
            """,
            ["Notes", ".. index::"],
        ),
        # No Notes, has References and Examples -> Notes inserted before References
        (
            """Summary.

            References
            ----------
            .. [1] Ref.

            Examples
            --------
            >>> 1 + 1
            2
            """,
            ["Notes", "References", "Examples"],
        ),
        # No Notes or References, has Examples -> Notes inserted before Examples
        (
            """Summary.

            Parameters
            ----------
            x : array_like
                Input.

            Examples
            --------
            >>> 1 + 1
            2
            """,
            ["Notes", "Examples"],
        ),
        # No Notes/References/Examples, has .. index:: -> Notes inserted before index
        (
            """Summary.

            Parameters
            ----------
            x : array_like
                Input.

            .. index:: something
            """,
            ["Notes", ".. index::"],
        ),
        # Indented Notes inside Examples must not confuse section placement
        (
            """Summary.

            Examples
            --------
            >>> print("Notes\\n-----")
                Notes
                -----
                Not a top-level section.
            """,
            ["Notes", "Examples"],
        ),
        # Only Summary and Parameters -> Notes appended at end
        (
            """Summary.

            Parameters
            ----------
            x : array_like
                Input.
            """,
            ["Notes"],
        ),
        # Summary only (no sections)
        ("Summary only.", ["Notes"]),
        # Empty and None docstrings
        ("", ["Notes"]),
        (None, ["Notes"]),
    ],
)
@pytest.mark.parametrize(
    "kwargs",
    [
        {},
        {"out_of_scope": True},
        {"marray": True, "mparray": True, "extra_note": "Extra capability note."},
    ],
)
def test_xp_capabilities_docstring_matches_functiondoc(
    raw_doc, expected_section_order, kwargs
):
    from scipy._lib._docscrape import FunctionDoc

    def f(x):
        pass

    f.__doc__ = raw_doc
    table = {}
    xp_capabilities(capabilities_table=table, **kwargs)(f)

    parsed = FunctionDoc(f)
    notes_text = "\n".join(parsed["Notes"])
    assert "Array API Standard Support" in notes_text
    if kwargs.get("out_of_scope"):
        assert "not in-scope" in notes_text
    else:
        assert ".. dropdown:: Array API Standard Support" in notes_text
    if kwargs.get("extra_note"):
        assert kwargs["extra_note"] in notes_text
    if raw_doc and "Algorithm Details" in raw_doc:
        # Note must appear after the subsection, not before it.
        assert notes_text.index("Algorithm Details") < notes_text.index(
            "Array API Standard Support"
        )
    if raw_doc and "Existing note." in raw_doc:
        assert notes_text.index("Existing note.") < notes_text.index(
            "Array API Standard Support"
        )

    # Check relative ordering of sections in the rendered docstring
    positions = []
    for sec in expected_section_order:
        needle = sec if sec == ".. index::" else f"{sec}\n"
        idx = f.__doc__.lower().find(needle.lower())
        assert idx != -1, f"Missing section {sec!r} in:\n{f.__doc__}"
        positions.append(idx)
    assert positions == sorted(positions), (
        f"Sections out of order {expected_section_order} in:\n{f.__doc__}"
    )


def test_xp_capabilities_class_inherits_docstring():
    from scipy._lib._docscrape import FunctionDoc

    class Base:
        """Base summary.

        Examples
        --------
        >>> Base()
        """

    table = {}

    @xp_capabilities(capabilities_table=table)
    class Child(Base):
        pass

    parsed = FunctionDoc(Child)
    assert "Base summary." in "\n".join(parsed["Summary"])
    assert "Array API Standard Support" in "\n".join(parsed["Notes"])
    assert Child.__doc__.index("Notes\n-----") < Child.__doc__.index(
        "Examples\n--------"
    )

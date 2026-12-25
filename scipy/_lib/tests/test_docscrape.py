import textwrap

import pytest

from scipy._lib._docscrape import FunctionDoc, dedent_lines


@pytest.mark.parametrize("lines", [
    [], [""], [" \t", ""], ["    ", "    first", "      second", ""],
    ["\tfirst", "\t  second", "\t"], ["\t first", "  \tsecond"],
    ["first", "  second", " \t"], ["\u00a0", "\v", "\r"],
    ["  first\n    next", "  last"], ("\tfirst", "\tsecond"),
])
def test_dedent_lines_matches_textwrap(lines):
    expected = textwrap.dedent("\n".join(lines)).split("\n") if lines else lines
    assert dedent_lines(lines) == expected


def test_dedent_lines_iterator():
    lines = ["  first", "    second\n  third"]
    assert dedent_lines(iter(lines)) == textwrap.dedent("\n".join(lines)).split("\n")


def test_function_doc_line_dedent(monkeypatch):
    from scipy._lib import _docscrape

    def func():
        """Summary.

        Parameters
        ----------
        x : float
            A value.

            Extra paragraph.

        Returns
        -------
        float
            The result.

        Notes
        -----
        Existing note.
        """

    doc = FunctionDoc(func)
    doc["Notes"].append("Another note.")
    actual = str(doc)
    monkeypatch.setattr(_docscrape, "dedent_lines", lambda lines: (
        textwrap.dedent("\n".join(lines)).split("\n") if lines else lines
    ))
    ref = FunctionDoc(func)
    ref["Notes"].append("Another note.")
    assert actual == str(ref)

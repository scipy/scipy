#!/usr/bin/env python
"""Check that Python.h is included before any stdlib headers.

May be a bit overzealous, but it should get the job done.
"""
import argparse
import fnmatch
import os.path
from pathlib import Path
import re
import subprocess
import sys
from get_submodule_paths import get_submodule_paths

ROOT_DIR = Path(__file__).resolve().parents[2]

HEADER_PATTERN = re.compile(
    r'^\s*#\s*include\s*[<"]((?:\w+/)*\w+(?:\.h[hp+]{0,2})?)[>"]\s*$'
)
COMMENT_PATTERN = re.compile(
    r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|//[^\n]*|/\*.*?(?:\*/|\Z)',
    re.DOTALL,
)

PYTHON_INCLUDING_HEADERS = [
    "Python.h",
    # This isn't all of Python.h, but it is the visibility macros
    "pyconfig.h",
    "numpy/arrayobject.h",
    "numpy/ndarrayobject.h",
    "numpy/npy_common.h",
    "numpy/npy_math.h",
    "numpy/random/distributions.h",
    "pybind11/pybind11.h",
    "pybind11/numpy.h",
    # Boost::Python
    "boost/python.hpp",
    "boost/python/args.hpp",
    "boost/python/detail/prefix.hpp",
    "boost/python/detail/wrap_python.hpp",
    "boost/python/ssize_t.hpp",
    "boost/python/object.hpp",
    "boost/mpi/python.hpp",
    # Pythran
    "pythonic/core.hpp",
    # Python-including headers the sort doesn't pick up
    "ni_support.h",
    # xsf::numpy
    "xsf/numpy.h",
    # ducc0's Python bindings
    "ducc0/bindings/pybind_utils.h",
]

C_CPP_EXTENSIONS = (".c", ".h", ".cpp", ".hpp", ".cc", ".hh", ".cxx", ".hxx")
# check against list in diff_files

PARSER = argparse.ArgumentParser(description=__doc__)
PARSER.add_argument(
    "--diff-against",
    dest="branch",
    type=str,
    default=None,
    help="Diff against "
    "this branch and lint modified files. Use either "
    "`--diff-against` or `--files`, but not both. "
    "Likely to produce false positives.",
)
PARSER.add_argument(
    "files",
    nargs="*",
    help="Lint these files or directories; " "use **/*.py to lint all files",
)


def strip_comments(source: str) -> str:
    """Remove comments while preserving quoted strings and line numbers."""
    def replace(match):
        text = match.group()
        if text.startswith(("//", "/*")):
            return re.sub(r"[^\n]", " ", text)
        return text

    return COMMENT_PATTERN.sub(replace, source)


def check_python_h_included_first(name_to_check: str, python_headers: set[str]) -> int:
    """Check that the passed file includes Python.h first if it does at all.

    Perhaps overzealous, but that should work around concerns with
    recursion.

    Parameters
    ----------
    name_to_check : str
        The name of the file to check.
    python_headers : set of str
        Headers known to include Python.h, directly or indirectly.

    Returns
    -------
    int
        The number of headers before Python.h
    """
    included_python = False
    included_non_python_header = []
    warned_python_construct = False
    basename_to_check = os.path.basename(name_to_check)
    with open(name_to_check) as in_file:
        for i, line in enumerate(strip_comments(in_file.read()).splitlines(), 1):
            match = HEADER_PATTERN.match(line)
            if match:
                this_header = match.group(1)
                if this_header in python_headers:
                    if included_non_python_header and not included_python:
                        print(
                            f"Header before Python.h in file {name_to_check:s}\n"
                            f"Python.h on line {i:d}, other header(s) on line(s)"
                            f" {included_non_python_header}",
                            file=sys.stderr,
                        )
                    included_python = True
                elif not included_python and (
                    "numpy" in this_header
                    and this_header != "numpy/utils.h"
                    or "python" in this_header
                ):
                    print(
                        f"Python.h not included before python-including header "
                        f"in file {name_to_check:s}\n"
                        f"{this_header:s} on line {i:d}",
                        file=sys.stderr,
                    )
                elif not included_python:
                    included_non_python_header.append(i)
            elif (
                not included_python
                and not warned_python_construct
                and ".h" not in basename_to_check
            ) and ("py::" in line or "PYBIND11_" in line or "npy_" in line):
                print(
                    "Python-including header not used before python constructs "
                    f"in file {name_to_check:s}\nConstruct on line {i:d}",
                    file=sys.stderr,
                )
                warned_python_construct = True
    return included_python and len(included_non_python_header)


def process_files(file_list: list[str]) -> int:
    n_out_of_order = 0
    submodule_paths = get_submodule_paths()
    files = [str(ROOT_DIR / name) for name in file_list]
    files = [name for name in files
             if not any(submodule_path in name for submodule_path in submodule_paths)]

    # Discover indirect Python includes before checking order. A header may be
    # encountered before the headers it includes, so follow chains to a fixed point.
    # Include unchanged headers too, for explicit-file and diff-only checks.
    header_files = set(files) | set(find_c_cpp_files(ROOT_DIR / "scipy"))
    header_includes = {}
    for name in sorted(header_files):
        if any(submodule_path in name for submodule_path in submodule_paths):
            continue
        if os.path.splitext(name)[1].lower() not in (".h", ".hpp", ".hh", ".hxx"):
            continue
        try:
            with open(name) as in_file:
                header_includes[os.path.basename(name)] = [
                    match.group(1)
                    for line in strip_comments(in_file.read()).splitlines()
                    if (match := HEADER_PATTERN.match(line))
                ]
        except UnicodeDecodeError:
            continue
    python_headers = set(PYTHON_INCLUDING_HEADERS)
    while True:
        discovered = {name for name, includes in header_includes.items()
                      if any(header in python_headers for header in includes)}
        if discovered <= python_headers:
            break
        python_headers.update(discovered)

    for name_to_check in files:
        try:
            n_out_of_order += check_python_h_included_first(
                name_to_check, python_headers
            )
        except UnicodeDecodeError:
            print(f"File {name_to_check:s} not utf-8", sys.stdout)
    return n_out_of_order


def find_c_cpp_files(root: str) -> list[str]:

    result = []

    for dirpath, dirnames, filenames in os.walk(root):
        # I'm assuming other people have checked boost
        for name in ("build", ".git", "boost"):
            try:
                dirnames.remove(name)
            except ValueError:
                pass
        for name in fnmatch.filter(dirnames, "*.p"):
            dirnames.remove(name)
        result.extend(
            [
                os.path.join(dirpath, name)
                for name in filenames
                if os.path.splitext(name)[1].lower() in C_CPP_EXTENSIONS
            ]
        )
    return result


def diff_files(sha: str) -> list[str]:
    """Find the diff since the given SHA.

    Adapted from lint.py
    """
    res = subprocess.run(
        [
            "git",
            "diff",
            "--name-only",
            "--diff-filter=ACMR",
            "-z",
            sha,
            "--",
            # Check against C_CPP_EXTENSIONS
            "*.[chCH]",
            "*.[ch]pp",
            "*.[ch]xx",
            "*.cc",
            "*.hh",
        ],
        stdout=subprocess.PIPE,
        encoding="utf-8",
        cwd=ROOT_DIR,
    )
    res.check_returncode()
    return [f for f in res.stdout.split("\0") if f]


def main(argv=None):
    args = PARSER.parse_args(argv)

    if not ((len(args.files) == 0) ^ (args.branch is None)):
        files = find_c_cpp_files(ROOT_DIR / "scipy")
        if not files:
            PARSER.error(f"No C/C++ source files found under {ROOT_DIR / 'scipy'}")
    elif args.branch:
        from lint import find_branch_point

        branch_point = find_branch_point(args.branch)
        files = diff_files(branch_point)
    else:
        files = args.files

    # See which of the headers include Python.h and add them to the list
    return int(bool(process_files(files)))


if __name__ == "__main__":
    sys.exit(main())

"""Regression tests for the source-checkout Python header-order checker."""

import importlib.util
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


@pytest.fixture
def checker(tmp_path, monkeypatch):
    tools = Path(__file__).resolve().parents[1]
    tool = tools / "check_python_h_first.py"
    monkeypatch.syspath_prepend(str(tools))
    spec = importlib.util.spec_from_file_location("check_python_h_first", tool)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    monkeypatch.setattr(mod, "ROOT_DIR", tmp_path)
    monkeypatch.setattr(mod, "get_submodule_paths", lambda: [])
    (tmp_path / "scipy").mkdir()
    return mod


@pytest.mark.parametrize("fixed", [False, True])
def test_header_chain_and_inline_comment(checker, fixed):
    # Discover unchanged headers even when they precede their dependencies.
    src = checker.ROOT_DIR / "scipy"
    (src / "blas_helpers.hpp").write_text('#include "wrapper_helpers.hpp"\n')
    (src / "wrapper_helpers.hpp").write_text('#include <Python.h>\n')
    includes = [
        '#include "blas_helpers.hpp" /* Python.h and NumPy */\n',
        '#include <cstddef>\n',
    ]
    (src / "blas_module.cpp").write_text(
        "".join(includes if fixed else reversed(includes))
    )
    assert checker.process_files(["scipy/blas_module.cpp"]) == int(not fixed)


@pytest.mark.parametrize("comment", [
    "/* trailing block comment */",
    "// trailing line comment",
    "/* first line\n   second line */",
])
def test_comments_preserve_includes_and_line_numbers(checker, comment, capsys):
    source = checker.ROOT_DIR / "scipy/example.cpp"
    source.write_text(
        'const char *url = "https://example.com/*";\n'
        '/*\n#include <Python.h>\n*/\n'
        '#include <vector>\n'
        f'#include <Python.h> {comment}\n'
    )
    assert checker.check_python_h_included_first(str(source), {"Python.h"}) == 1
    diagnostics = capsys.readouterr().err
    assert "Python.h on line 6, other header(s) on line(s) [5]" in diagnostics


def test_standard_header_not_ignored_after_another_file(checker):
    first = "scipy/first.cpp"
    second = "scipy/second.cpp"
    (checker.ROOT_DIR / first).write_text('#include <Python.h>\n#include <cstddef>\n')
    (checker.ROOT_DIR / second).write_text('#include <cstddef>\n#include <Python.h>\n')
    assert checker.process_files([first, second]) == 1


def test_empty_full_scan_fails(checker, capsys):
    with pytest.raises(SystemExit) as exc:
        checker.main([])
    assert exc.value.code == 2
    assert "No C/C++ source files found" in capsys.readouterr().err


def test_ci_working_directory(checker):
    # Run the actual CLI from tools/linting, as the Pixi task does. It must find
    # the bad source under the repository root rather than silently scan nothing.
    root = checker.ROOT_DIR
    scripts = root / "tools/linting"
    scripts.mkdir(parents=True)
    for name in ("check_python_h_first.py", "get_submodule_paths.py"):
        shutil.copyfile(Path(checker.__file__).parent / name, scripts / name)
    (root / ".gitmodules").write_text("")
    (root / "scipy/example.cpp").write_text(
        '#include <vector>\n#include <Python.h>\n'
    )
    result = subprocess.run(
        [sys.executable, "check_python_h_first.py"], cwd=scripts,
        capture_output=True, text=True,
    )
    assert result.returncode == 1, result.stderr
    assert "example.cpp" in result.stderr

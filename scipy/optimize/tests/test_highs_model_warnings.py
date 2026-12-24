"""Regression tests for the shared HiGHS model-loading diagnostics."""
import warnings

import pytest
from numpy.testing import assert_equal
from scipy.optimize import LinearConstraint, OptimizeWarning, linprog, milp


@pytest.mark.parametrize("disp", [False, True])
@pytest.mark.parametrize("coefficient", [0.0, 1e-10, 1e-8])
@pytest.mark.parametrize("solver", ["linprog", "milp"])
def test_highs_small_matrix_warning(solver, coefficient, disp, capfd):
    # gh-20336: a nonzero matrix coefficient below the HiGHS load threshold
    # can be discarded without preventing a successful solve.
    a = [[1.0, coefficient]]
    with warnings.catch_warnings(record=True) as records:
        warnings.simplefilter("always", OptimizeWarning)
        if solver == "linprog":
            res = linprog([1, 2], A_eq=a, b_eq=[1], options={"disp": disp})
        else:
            res = milp([1, 2], integrality=[1, 1],
                       constraints=LinearConstraint(a, 1, 1),
                       options={"disp": disp})

    assert res.success
    assert_equal(res.x, [1, 0])
    solver_warnings = [w for w in records if w.category is OptimizeWarning]
    if coefficient == 1e-10:
        assert len(solver_warnings) == 1
        assert "contains 1 |value" in str(solver_warnings[0].message)
        assert "ignored" in str(solver_warnings[0].message)
        assert solver_warnings[0].filename == __file__
    else:
        assert not solver_warnings
    stdout = capfd.readouterr().out
    if disp:
        assert "Presolving model" in stdout
        assert stdout.count("ignored") == int(coefficient == 1e-10)
    else:
        assert not stdout


def test_highs_model_warning_can_be_promoted_to_error():
    with warnings.catch_warnings():
        warnings.simplefilter("error", OptimizeWarning)
        with pytest.raises(OptimizeWarning, match="ignored"):
            linprog([1, 2], A_eq=[[1, 1e-10]], b_eq=[1])
        assert linprog([1, 2], A_eq=[[1, 0]], b_eq=[1]).success


def test_highs_model_warning_with_log_file_option(tmp_path, capfd):
    log = tmp_path / "highs.log"
    with warnings.catch_warnings(record=True) as records:
        warnings.simplefilter("always")
        res = milp([1, 2], integrality=[1, 1],
                   constraints=LinearConstraint([[1, 1e-10]], 1, 1),
                   options={"log_file": str(log)})
    assert res.success
    assert_equal(res.x, [1, 0])
    solver_warnings = [str(w.message) for w in records
                       if w.category is OptimizeWarning]
    assert len(solver_warnings) == 1
    assert "ignored" in solver_warnings[0]
    assert not capfd.readouterr().out


def test_highs_model_warning_when_all_native_logging_is_disabled(capfd):
    with warnings.catch_warnings(record=True) as records:
        warnings.simplefilter("always", OptimizeWarning)
        res = linprog([1, 2], A_eq=[[1, 1e-10]], b_eq=[1],
                      options={"disp": True, "output_flag": False})

    assert res.success
    notices = [str(w.message) for w in records if w.category is OptimizeWarning
               and "while loading the model" in str(w.message)]
    assert notices == ["HiGHS reported a warning while loading the model."]
    assert not capfd.readouterr().out

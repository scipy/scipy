"""Deprecation warnings must be attributed to the code calling SciPy.

By default, Python only displays a `DeprecationWarning` attributed to `__main__`, so
one attributed to e.g. a decorator inside SciPy is never seen by users.
"""
import re
import sys

import numpy as np
import pytest

from scipy import linalg, optimize, signal, sparse, spatial, stats

A = np.array([[4., 1.], [1., 3.]])
NAMESPACE = dict(
    np=np, linalg=linalg, optimize=optimize, signal=signal, sparse=sparse,
    spatial=spatial, stats=stats, A=A,
    A_float16=A.astype(np.float16),  # `longdouble` is `float64` on some platforms
    masked=np.ma.masked_array(np.arange(10.), mask=[1] + [0]*9),
    points=np.array([[0., 0.], [1., 0.], [0., 1.]]),
)


def check_attributed_to_caller(code, match):
    # Frames from SciPy, including this file, are skipped, so compile the code with
    # another filename. `outer` checks that we don't go one frame too far.
    namespace = dict(NAMESPACE)
    exec(compile(f"def user():\n    {code}", "user_code.py", "exec"), namespace)
    exec(compile("def outer():\n    user()", "outer_code.py", "exec"), namespace)
    # Don't pass `match` here: unmatched warnings would be re-emitted.
    with pytest.warns(DeprecationWarning) as record:
        namespace["outer"]()
    assert any(re.search(match, str(w.message)) for w in record)
    # Other warnings, about SciPy's internal use of deprecated features, are allowed as
    # long as they are not attributed to the caller.
    for w in record:
        expected = re.search(match, str(w.message)) is not None
        assert (w.filename == "user_code.py") == expected, (w.filename, w.message)


@pytest.mark.parametrize("call, match", [
    # `_transition_to_rng`
    ("sparse.random(3, 4, density=0.2, rng=1)", "`random` is being replaced"),
    ("sparse.rand(3, 4, density=0.2, rng=1)", "`rand` is being replaced"),
    # `_apply_over_batch`
    ("linalg.rq(A, lwork=5)", "`lwork` keyword"),
    ("linalg.schur(A, lwork=5)", "`lwork` keyword"),
    ("linalg.qz(A, A, lwork=5)", "`lwork` keyword"),
    ("linalg.schur(np.stack([A, A]), lwork=5)", "`lwork` keyword"),
    # `_deprecate_dtypes`: without wrapper, with wrapper, via another function
    ("linalg.inv(A_float16)", "with arguments of dtype"),
    ("linalg.hessenberg(A_float16)", "with arguments of dtype"),
    ("linalg.svdvals(A_float16)", "with arguments of dtype"),
    # alternative backend wrapper, via another function
    ("signal.czt_points(3, a=np.ones(1))", "non-scalar `a`"),
    ("signal.czt(np.ones(3), w=np.ones(1))", "non-scalar `w`"),
    # `_axis_nan_policy_factory`, alone and with `_rename_parameter`
    ("stats.skew(masked)", "masked arrays"),
    ("stats.moment(masked)", "masked arrays"),
    # Cython function
    ("spatial.tsearch(spatial.Delaunay(points), points)", "`tsearch`"),
    # validation of the user's callback, deep inside `optimize`
    ("optimize.minimize(lambda x: x.reshape(1, 1)**2, [1.])",
     "more than one dimension"),
])
def test_attributed_to_caller(call, match):
    check_attributed_to_caller(call, match)


@pytest.mark.thread_unsafe(reason="modifies sys.modules")
@pytest.mark.parametrize("statement", [
    "import scipy.stats.mstats",
    "from scipy.stats.mstats import gmean",
    "from scipy.stats import mstats",
    "stats.mstats",
    "import importlib; importlib.import_module('scipy.stats.mstats')",
])
def test_mstats_import_attributed_to_caller(statement, monkeypatch):
    # The warning is only emitted when the module is executed, so forget it first.
    monkeypatch.delitem(sys.modules, "scipy.stats.mstats", raising=False)
    monkeypatch.delitem(stats.__dict__, "mstats", raising=False)
    check_attributed_to_caller(statement, "`scipy.stats.mstats` is deprecated")

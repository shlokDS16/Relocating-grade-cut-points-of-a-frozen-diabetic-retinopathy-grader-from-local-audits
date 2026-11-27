"""Tests of the pure functions of patient0_shift.py; synthetic arrays, no data read."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import patient0_shift as P  # noqa: E402


def test_flows_and_split():
    ymax = np.array([0, 0, 1, 2, 3, 4, 1, 0])
    ps = np.array([1, 0, 1, 2, 3, 0, 0, 0])
    pr = np.array([0, 1, 1, 0, 3, 1, 0, 0])
    f = P.flows(ps, pr, ymax, np.ones(8))
    # leaving grade 0: patients 0 (true 0) and 3 (true >= 2); entering: patients 1 (true 0) and 5 (true >= 2)
    assert abs(f["ship_ge1_to0.all"] - 250.0) < 1e-9
    assert f["ship_ge1_to0.y0"] == 125.0 and f["ship_ge1_to0.y1"] == 0.0 and f["ship_ge1_to0.yge2"] == 125.0
    assert abs(f["ship0_to_ge1.all"] - 250.0) < 1e-9 and f["ship0_to_ge1.y0"] == 125.0 and f["ship0_to_ge1.yge2"] == 125.0
    assert abs(f["chg01"] - 500.0) < 1e-9
    assert abs(sum(f["ship_ge1_to0." + k] for k in P.CLASSES) - f["ship_ge1_to0.all"]) < 1e-9


def test_weights_exclude_audit():
    ymax = np.array([0, 0, 0, 0])
    ps = np.array([1, 1, 0, 0])
    pr = np.array([0, 0, 0, 0])
    w = np.array([0.0, 1.0, 1.0, 2.0])
    assert abs(P.flows(ps, pr, ymax, w)["ship_ge1_to0.all"] - 250.0) < 1e-9


def _vals(a_cls, b_cls):
    v = {}
    for fam, cl in (("ship_ge1_to0", a_cls), ("ship0_to_ge1", b_cls)):
        for k, x in zip(P.CLASSES, cl):
            v[fam + "." + k] = float(x)
        v[fam + ".all"] = float(sum(cl))
    v["chg01"] = v["ship_ge1_to0.all"] + v["ship0_to_ge1.all"]
    return v


def test_implied_small():
    assert P.implied_small(20.0, 500) and P.implied_small(2.0, 500) and P.implied_small(0.1, 500)
    assert not P.implied_small(22.0, 500) and not P.implied_small(0.0, 500)


def test_old_rule_was_differencable_new_is_not():
    n = 5000
    v = _vals((700.0, 1.0, 6.0), (0.0, 0.0, 0.0))           # true-1 cell implies 5 patients; others large
    old = {q: False for q in P.CELLS[:-1]}
    old["ship_ge1_to0.y1"] = True
    assert P.differencing_violations(v, old, n)               # lone S recovered from total minus classes
    new = P.suppress_linked(v, n, True)
    assert not P.differencing_violations(v, new, n)
    assert new["ship_ge1_to0.y1"] and sum(new[q] for q in new if q.startswith("ship_ge1_to0.y")) >= 2


def test_linked_table_cases_pass_check():
    n = 5000
    for a_cls, b_cls in [((700.0, 1.0, 6.0), (0.0, 0.0, 0.0)), ((167.0, 21.0, 11.0), (0.05, 0.1, 0.08)), ((50.0, 40.0, 30.0), (2.0, 0.0, 0.0)),
                         ((3.0, 2.0, 1.0), (1.0, 1.0, 1.0)), ((400.0, 300.0, 100.0), (0.0, 0.0, 0.0))]:
        v = _vals(a_cls, b_cls)
        sup = P.suppress_linked(v, n, True)
        assert not P.differencing_violations(v, sup, n), (a_cls, b_cls, sup)
        assert "chg01" not in sup
        assert not any(P.suppress_linked(v, n, False).values())


def test_exact_zero_not_hidden():
    v = _vals((500.0, 300.0, 200.0), (0.0, 0.0, 0.0))
    assert not any(P.suppress_linked(v, 5000, True).values())


def test_pct_ci_and_class():
    lo, hi = P.pct_ci(np.arange(101.0))
    assert abs(lo - 2.5) < 1e-9 and abs(hi - 97.5) < 1e-9
    assert list(P.true_class([0, 1, 2, 4])) == [0, 1, 2, 2]

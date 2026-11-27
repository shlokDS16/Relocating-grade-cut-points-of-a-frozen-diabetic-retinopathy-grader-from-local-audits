"""Test of the per-1,000 formula (analysis/exploratory/per1000_sesp01.py); no data read."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import per1000_sesp01 as P  # noqa: E402


def test_formula():
    a, n = P.per1000(0.2, 0.9, 0.7, 0.3, 0.8)
    assert abs(a - 40.0) < 1e-9 and abs(n - 400.0) < 1e-9


def test_run_file_matches_ledger_inputs():
    import json
    sm = json.loads((P.ROOT / "runs" / "per1000-sesp01-2026-11-26" / "summary.json").read_text())
    import csv
    sesp = {r["stratum"]: r for r in csv.DictReader(open(P.SESP)) if r["rule"] == "rule_n"}
    for st, v in sm["per_stratum"].items():
        r = sesp[st]
        a, n = P.per1000(v["prevalence_any_dr"], float(r["Se1_shipped"]), float(r["Se1_rule"]), float(r["Sp1_shipped"]), float(r["Sp1_rule"]))
        assert abs(a - v["per1000_anydr_to0_exact"]) < 0.01 and abs(n - v["per1000_nodr_to0_exact"]) < 0.01

"""Tests of src/tables/make_numbers_tex.py (NUM_CONTRACT s.3): every ledger row emitted, rounding, no credentialed 1-10 count leaves as a number.
Run: python -m pytest tests/test_make_numbers_tex.py"""
import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "tables"))
import make_numbers_tex as M  # noqa: E402

PFX = chr(92) + "NUMdef"
COLS = ["key", "value", "ci_lo", "ci_hi", "unit", "status", "family_id", "source_run", "freeze_hash"]


def row(key, value, lo="", hi="", unit="", status="exploratory"):
    return dict(key=key, value=value, ci_lo=lo, ci_hi=hi, unit=unit, status=status, family_id="T", source_run="r", freeze_hash="h")


def parse(lines):
    d = {}
    for ln in lines:
        m = re.match("^" + re.escape(PFX) + r"\{(.+?)\}\{(.*)\}$", ln)
        assert m, ln
        d[m.group(1)] = m.group(2)
    return d


def test_every_ledger_row_emitted_real_ledger():
    rows = M.read_ledger(ROOT / "tables" / "summary.csv")
    d = parse(M.build_lines(rows))
    for r in rows:
        assert r["key"] in d, r["key"]
        if r["ci_lo"] != "":
            assert r["key"] + ".lo" in d
        if r["ci_hi"] != "":
            assert r["key"] + ".hi" in d
    assert len(d) == len(rows) + sum(1 for r in rows for c in ("ci_lo", "ci_hi") if r[c] != "")


def test_rounding_and_formats():
    rows = [row("h1.x.b01.rule_n.n100.dL", "-0.293771", "-0.319317", "-0.261206", "balanced error, rule minus shipped", "confirmatory"),
            row("h1.x.b01.rule_n.n100.dL.p_two", "0.001998", unit="two-sided bootstrap p; smallest possible value 2/1001 = 0.001998 (floor)"),
            row("h1.x.b01.rule_n.n100.dL.p_holm", "0.00799201", unit="Holm-adjusted p"),
            row("x.disc.assoc.a.spearman_auc_k1_vs_L_after_01", "-0.8929", unit="Spearman rho"),
            row("x.deepdrid.all.rule_n.n100.chg_any", "373.989", unit="patients per 1,000 held-out"),
            row("t1.ddr.images", "13673", unit="images"), row("sesp.deepdrid.b01.rule_n.n100.Se1_shipped", "0.9036"),
            row("h1.x.b01.rule_n.n100.decision", "beneficial"), row("gates.deepdrid.n_clusters", "1234")]
    d = parse(M.build_lines(rows))
    assert d["h1.x.b01.rule_n.n100.dL"] == r"\ensuremath{-}0.294"
    assert d["h1.x.b01.rule_n.n100.dL.lo"] == r"\ensuremath{-}0.319" and d["h1.x.b01.rule_n.n100.dL.hi"] == r"\ensuremath{-}0.261"
    assert d["h1.x.b01.rule_n.n100.dL.p_two"] == r"\ensuremath{<}\,0.002"
    assert d["h1.x.b01.rule_n.n100.dL.p_holm"] == "0.008"
    assert d["x.disc.assoc.a.spearman_auc_k1_vs_L_after_01"] == r"\ensuremath{-}0.89"
    assert d["x.deepdrid.all.rule_n.n100.chg_any"] == "374"
    assert d["t1.ddr.images"] == "13,673" and d["gates.deepdrid.n_clusters"] == "1,234"
    assert d["sesp.deepdrid.b01.rule_n.n100.Se1_shipped"] == "0.904"
    assert d["h1.x.b01.rule_n.n100.decision"] == "beneficial"


def test_no_unicode_minus_and_no_bad_key_chars():
    d = M.build_lines(M.read_ledger(ROOT / "tables" / "summary.csv"))
    txt = "\n".join(d)
    assert "\u2212" not in txt and "\u2013" not in txt and "\u2014" not in txt
    assert not any(M.BAD_KEY.search(k) for k in parse(d))


def test_small_credentialed_counts_suppressed_with_complement():
    rows = [row("gates.brset_nikon.n_ge3_not4", "7"), row("gates.brset_nikon.n_ge4", "67"), row("gates.brset_nikon.n_severe_ge3", "74"),
            row("gates.brset_nikon.n_clusters", "2263"), row("gates.mbrset.n_ge4", "9"), row("t1.pool.mbrset.clusters_ge3_not4", "18"),
            row("t1.pool.brset_canon.clusters_ge3", "S", status="suppressed"), row("t1.pool.brset_canon.clusters_ge4", "50"),
            row("gates.deepdrid.n_ge4", "7"), row("t1.idrid.n_g1", "5")]
    d = parse(M.build_lines(rows))
    assert d["gates.brset_nikon.n_ge3_not4"] == "S" and d["gates.brset_nikon.n_ge4"] == "S" and d["gates.brset_nikon.n_severe_ge3"] == "S"
    assert d["gates.brset_nikon.n_clusters"] == "2,263"
    assert d["gates.mbrset.n_ge4"] == "S"
    assert d["t1.pool.mbrset.clusters_ge3_not4"] == "18"
    assert d["t1.pool.brset_canon.clusters_ge3"] == "S" and d["t1.pool.brset_canon.clusters_ge4"] == "S"
    assert d["gates.deepdrid.n_ge4"] == "7"  # DeepDRiD is not credentialed


def test_real_ledger_no_credentialed_count_1_to_10():
    rows = M.read_ledger(ROOT / "tables" / "summary.csv")
    d = parse(M.build_lines(rows))
    for r in rows:
        k = r["key"]
        if M.is_cred(k) and M.is_count(k, r["unit"]):
            assert not re.fullmatch(r"([1-9]|10)", d[k]), (k, d[k])


def test_deterministic_and_written_file(tmp_path):
    out1, out2 = tmp_path / "a.tex", tmp_path / "b.tex"
    for o in (out1, out2):
        M.main(["--out", str(o)])
    assert out1.read_bytes() == out2.read_bytes()
    lines = out1.read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith("%") and all(l.startswith(("%", PFX + "{")) for l in lines)
    keys = [re.match(re.escape(PFX) + r"\{(.+?)\}", l).group(1) for l in lines if l.startswith(PFX)]
    assert keys == sorted(keys)


def test_design_constants_format():
    d = parse(M.build_lines([row("const.audit_n", "100"), row("const.boot_B", "1000"), row("const.holm_alpha", "0.05"), row("const.n_strata", "4"),
                             row("const.audit_sizes_s8", "25, 50, 100 and 200")]))
    assert d["const.audit_n"] == "100" and d["const.boot_B"] == "1,000" and d["const.holm_alpha"] == "0.05"
    assert d["const.n_strata"] == "4" and d["const.audit_sizes_s8"] == "25, 50, 100 and 200"


def test_per1000_integer_and_small_cell():
    d = parse(M.build_lines([row("sesp.mbrset.b01.rule_n.n100.per1000_anydr_to0", "30", unit="patients per 1,000 held-out"),
                             row("sesp.mbrset.b01.rule_n.n100.per1000_nodr_to0", "S", unit="patients per 1,000 held-out", status="suppressed")]))
    assert d["sesp.mbrset.b01.rule_n.n100.per1000_anydr_to0"] == "30" and d["sesp.mbrset.b01.rule_n.n100.per1000_nodr_to0"] == "S"


def test_new_ledger_rows_have_source():
    rows = {r["key"]: r for r in M.read_ledger(ROOT / "tables" / "summary.csv")}
    need = ["const.audit_n", "const.audit_draws", "const.audit_sizes_s8", "const.boot_B", "const.boot_inner", "const.holm_alpha", "const.margin", "const.s6_draws",
            "const.n_strata", "const.n_graders", "x.disc.assoc.all_32_cells.n_cells", "x.disc.assoc.all_32_cells.n_distinct_auc"]
    need += [f"sesp.{s}.b01.rule_n.n100.per1000_{k}_to0" for s in ("brset_canon", "brset_nikon", "mbrset", "deepdrid") for k in ("anydr", "nodr")]
    for k in need:
        assert k in rows and rows[k]["source_run"] != "", k
    assert [rows["const.audit_n"]["value"], rows["const.boot_B"]["value"], rows["const.boot_inner"]["value"], rows["const.s6_draws"]["value"]] == ["100", "1000", "10", "3000"]

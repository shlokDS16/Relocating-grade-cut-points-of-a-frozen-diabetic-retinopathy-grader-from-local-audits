"""Ledger writer (PREREG s.10): builds tables/summary.csv from runs/confirm-2026-11-25 (results.csv, h1_h2.json, gates.json,
meta.json) and, when given, from the sensitivity run directories. Columns: key, value, ci_lo, ci_hi, unit, status, family_id,
source_run, freeze_hash (md5 of research/FREEZE_MANIFEST.json). Reads only aggregate run outputs, never a score parquet.
Labels (PREREG s.16): confirmatory = F1 only (four H1 strata: dL at 0|1, n = 100, two-sided p, Holm p, decision, paper-level
branch); the H2 estimate = exploratory, family D-H2; harm panel = exploratory, family D-HARM; clinical reading = X-CLIN;
budget curves = X-BUDGET; other rules and rule contrasts = X-COMP; rule_n secondary quantities at n = 100 = D-SEC; gates = GATE
(the gates that enter the H1 decision are F1). Sensitivity rows: status sensitivity, family S1 or S2, no p-values.
Small cells: any integer 1 to 10 in a gates or meta record is written S (OI-017). Deterministic: sorted by key, rebuilt in full.
Usage: python analysis/ledger/write_ledger.py [--confirm DIR] [--sens DIR ...] [--out CSV] [--root ROOT]"""
import argparse
import csv
import glob
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "src" / "run"))
import design as G  # noqa: E402  (holm, h1_decide: the same functions the confirmatory run used)

COLS = ["key", "value", "ci_lo", "ci_hi", "unit", "status", "family_id", "source_run", "freeze_hash"]
SLUG = {"BRSET-Canon": "brset_canon", "BRSET-Nikon": "brset_nikon", "mBRSET": "mbrset", "DeepDRiD": "deepdrid"}
BND = {1: "b01", 2: "b12", 3: "b23", 4: "b34"}
SMALL_THR = 11


def md5_file(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def small(i):
    return "S" if 0 < i < SMALL_THR else i


def fmt(x):
    """One rounding rule: six significant digits; strings pass; non-finite -> NA; integers 1 to 10 -> S."""
    if isinstance(x, (bool, np.bool_)):
        return "true" if x else "false"
    if isinstance(x, str):
        return x
    if x is None:
        return "NA"
    if isinstance(x, (int, np.integer)):
        return str(small(int(x)))
    x = float(x)
    return "NA" if not math.isfinite(x) else format(x, ".6g")


def split_quantity(q):
    """results.csv quantity -> (boundary, name, unit)."""
    if q.startswith("L_shipped_"):
        return BND[int(q[-1])], "L_shipped", "balanced error"
    if q.startswith("cut_t"):
        return BND[int(q[-1])], "cut", "score units"
    for p, u in (("dL", "balanced error, rule minus shipped"), ("dSe", "sensitivity, rule minus shipped"), ("dSp", "specificity, rule minus shipped")):
        if q.startswith(p) and q[len(p):].isdigit():
            return BND[int(q[len(p):])], p, u
    return {"chg01": ("b01", "chg01", "patients per 1,000 held-out"), "chg_any": ("all", "chg_any", "patients per 1,000 held-out"),
            "dQWK": ("all", "dQWK", "QWK, rule minus shipped"), "dU": ("severe", "dU", "under-graded image share, rule minus shipped")}[q]


def family_of(n, rule, q, primary_n):
    if rule == "shipped":
        return "exploratory", "D-SEC"
    if n != primary_n:
        return "exploratory", "X-BUDGET"
    if "_minus_" in rule or rule != "rule_n":
        return "exploratory", "X-COMP"
    if q == "dL1":
        return "confirmatory", "F1"
    if q in ("dL3", "dL4", "dSe3", "dSe4", "dSp3", "dSp4"):
        return "exploratory", "D-HARM"
    if q in ("chg01", "chg_any", "dQWK", "dU"):
        return "exploratory", "X-CLIN"
    return "exploratory", "D-SEC"


def holm_adjusted(p_eff, alpha):
    """Holm step-down adjusted p (monotone), input order; asserts agreement with design.holm at alpha."""
    p = np.asarray(p_eff, float)
    m = len(p)
    order = np.argsort(p, kind="stable")
    adj = np.empty(m)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (m - rank) * p[i]))
        adj[i] = run
    assert list(adj <= alpha) == list(G.holm(p, alpha)), "Holm adjusted p disagrees with design.holm"
    return adj


def flatten(obj, prefix):
    if isinstance(obj, dict):
        for k in obj:
            yield from flatten(obj[k], f"{prefix}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            yield from flatten(v, f"{prefix}.{i}")
    else:
        yield prefix, obj


class Ledger:
    def __init__(self, freeze_hash):
        self.rows, self.fh = {}, freeze_hash

    def add(self, key, value, lo=None, hi=None, unit="", status="exploratory", family="", src=""):
        assert key not in self.rows, f"duplicate key {key}"
        self.rows[key] = dict(key=key, value=fmt(value), ci_lo="" if lo is None else fmt(lo), ci_hi="" if hi is None else fmt(hi), unit=unit,
                              status=status, family_id=family, source_run=src, freeze_hash=self.fh)

    def write(self, path):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
            w.writeheader()
            for k in sorted(self.rows):
                w.writerow(self.rows[k])


def load_run(d):
    d = Path(d)
    return (pd.read_csv(d / "results.csv"), json.loads((d / "h1_h2.json").read_text()), json.loads((d / "gates.json").read_text()),
            json.loads((d / "meta.json").read_text()))


def add_confirmatory(L, rundir, primary_n=100, alpha=0.05):
    res, h, gj, _meta = load_run(rundir)
    src = Path(rundir).name
    strata = list(h["h1_p_two_sided"])
    # F1 decision recomputed from the stored p-values with the functions the confirmatory run used (design.h1_decide, design.holm)
    ok = {s: bool(h["h1_gate_ok"][s]) for s in strata}
    p_by = {s: float(h["h1_p_two_sided"][s]) for s in strata}
    d_by = {s: float(h["h1_delta_L01"][s]) for s in strata}
    dec, passed = G.h1_decide(p_by, d_by, ok, alpha)
    assert dec == h["h1_decision"], f"recomputed decision {dec} differs from h1_h2.json {h['h1_decision']}"
    assert bool(passed) == bool(h["h1_paper_pass"]), "recomputed paper-level pass differs from h1_h2.json"
    p_eff = [p_by[s] if ok[s] else 1.0 for s in strata]
    adj = dict(zip(strata, holm_adjusted(p_eff, alpha)))
    n_b = sum(v == "beneficial" for v in dec.values())
    n_h = sum(v == "harm" for v in dec.values())
    assert n_b == h["N_b"] and n_h == h["N_h"], "N_b / N_h differ from h1_h2.json"
    for r in res.itertuples(index=False):
        s = SLUG[r.stratum]
        b, name, unit = split_quantity(r.quantity)
        status, fam = family_of(int(r.n), r.rule, r.quantity, primary_n)
        pre = "h1" if fam == "F1" else ("d" if fam in ("D-HARM", "D-SEC") else "x")
        key = f"{pre}.{s}.{b}.{r.rule}.n{int(r.n)}.{name}"
        lo = None if pd.isna(r.lo) else r.lo
        hi = None if pd.isna(r.hi) else r.hi
        # gate-audit F3 (PREREG 3.7): rule_t1 and rule_t1_minus_rule_n at boundaries 3 and 4, and any rule_t1 row with a degenerate
        # interval (lo = hi), are point values only
        if r.rule in ("rule_t1", "rule_t1_minus_rule_n") and (b in ("b23", "b34") or (lo is not None and hi is not None and lo == hi)):
            lo = hi = None
        L.add(key, r.est, lo, hi, unit, status, fam, src)
        if fam == "F1":
            assert abs(float(r.est) - d_by[r.stratum]) < 1e-12, "results.csv dL differs from h1_delta_L01"
            L.add(key + ".p_two", r.p_two, unit="two-sided bootstrap p, Monte Carlo, B = 1000; smallest possible value 2/1001 = 0.001998 (floor)", status="confirmatory", family="F1", src=src)
            L.add(key + ".p_holm", adj[r.stratum], unit="Holm-adjusted p over 4 (from Monte Carlo p, B = 1000); 1 if gate (a) or (e) failed", status="confirmatory", family="F1", src=src)
            L.add(f"h1.{s}.b01.rule_n.n{int(r.n)}.decision", dec[r.stratum], unit="beneficial | harm | not rejected", status="confirmatory", family="F1", src=src)
            L.add(f"h1.{s}.b01.rule_n.n{int(r.n)}.G", -float(r.est), -float(r.hi), -float(r.lo), "balanced error gain (negative of dL)", "confirmatory", "F1", src)
        if isinstance(getattr(r, "gate_b", None), str):
            L.add(key + ".gate_b", r.gate_b, unit="gate (b) state", status=status, family=fam, src=src)
    for s in strata:
        sl = SLUG[s]
        L.add(f"h1.{sl}.gate_ok", ok[s], unit="gates (a) and (e) hold", status="confirmatory", family="F1", src=src)
        for k, v in flatten(gj["gates"][s], f"gates.{sl}"):
            conf = k.endswith(".gate_a") or k.endswith(".gate_e")
            L.add(k, v, unit="gate record", status="confirmatory" if conf else "exploratory", family="F1" if conf else "GATE", src=src)
    for sec in ("clusters", "split"):
        for k, v in flatten(gj[sec], f"gates.{sec}"):
            L.add(k, v, unit="count (1 to 10 written S)", status="exploratory", family="GATE", src=src)
    L.add("h1.paper.pass", passed, unit="at least 3 of 4 strata beneficial and one of mBRSET, DeepDRiD", status="confirmatory", family="F1", src=src)
    L.add("h1.paper.N_b", str(n_b), unit="strata rejected beneficial", status="confirmatory", family="F1", src=src)
    L.add("h1.paper.N_h", str(n_h), unit="strata rejected harm", status="confirmatory", family="F1", src=src)
    L.add("h1.paper.branch", h["branch"], unit="branch id (PREREG 13b)", status="confirmatory", family="F1", src=src)
    h2 = h["h2"]
    base = "h2.brset.severe.refit_free_minus_rule_n.n100"
    if isinstance(h2, dict):
        L.add(f"{base}.mean_D", h2["est"], h2["lo"], h2["hi"], "under-graded image share, refit_free minus rule_n", "exploratory", "D-H2", src)
        for k in ("mc_se", "B", "n_empty_S_point", "n_empty_S_nested", "mean_severe_heldout_per_draw"):
            if k in h2:
                L.add(f"{base}.{k}", h2[k], unit="H2 record", status="exploratory", family="D-H2", src=src)
    else:
        L.add(f"{base}.mean_D", str(h2), unit="H2 not estimated", status="exploratory", family="D-H2", src=src)


def add_sensitivity(L, rundir):
    """Headline sensitivity rows (dL at 0|1, n = 100, rule_n, nested 95 % interval; gates a and e). No p-values."""
    res, h, gj, meta = load_run(rundir)
    assert meta.get("label") == "sensitivity" and h.get("label") == "sensitivity", f"{rundir} is not a sensitivity run"
    run_id = meta["sens_run_id"]
    fam = "S1" if run_id.startswith("convnext_tiny__") else "S2"
    tag = run_id.replace("__pooled_public__", "_")
    src = Path(rundir).name
    for r in res[(res.rule == "rule_n") & (res.quantity == "dL1") & (res.n == 100)].itertuples(index=False):
        s = SLUG[r.stratum]
        pre = f"{fam.lower()}.{tag}.{s}"
        L.add(f"{pre}.b01.rule_n.n100.dL", r.est, r.lo, r.hi, "balanced error, rule minus shipped", "sensitivity", fam, src)
        g = gj["gates"][r.stratum]
        L.add(f"{pre}.gate_a", g["gate_a"], unit="gate (a)", status="sensitivity", family=fam, src=src)
        L.add(f"{pre}.gate_e", g.get("gate_e", "NA"), unit="gate (e)", status="sensitivity", family=fam, src=src)


CAMSLUG = {"BRSET-Canon": "brset_canon", "BRSET-Nikon": "brset_nikon"}


def _row(res, stratum, rule, q, n=100):
    x = res[(res.stratum == stratum) & (res.rule == rule) & (res.quantity == q) & (res.n == n)]
    assert len(x) == 1, f"{stratum} {rule} {q} n{n}: {len(x)} rows"
    return x.iloc[0]


def add_sens_s3_s7(L, rundir):
    """S3a, S4, S5, S6, S7 runs of analysis/sensitivity/run_sens_s3s9.py (D0019): status sensitivity, no p-values, no adjusted p."""
    res, h, gj, meta = load_run(rundir)
    assert meta.get("label") == "sensitivity" and h.get("label") == "sensitivity", f"{rundir} is not a sensitivity run"
    item = meta["item"]
    src = Path(rundir).name
    fam = {"s3a": "S3", "s4": "S4", "s5": "S5", "s6": "S6", "s7": "S7"}[item]
    unit_dL = "balanced error, rule minus shipped"
    if item in ("s3a", "s4"):
        for st in ("BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"):
            s = SLUG[st]
            for b, q in (("b01", "dL1"), ("b23", "dL3"), ("b34", "dL4")):
                r = _row(res, st, "rule_n", q)
                L.add(f"{item}.{s}.{b}.rule_n.n100.dL", r.est, r.lo, r.hi, unit_dL + (", equal image weight in L_k" if item == "s3a" else ", candidate set without the two end candidates"), "sensitivity", fam, src)
            if item == "s4":
                for k, fbk in enumerate(gj[st]["variant"]["fallback_share_by_boundary"], start=1):
                    L.add(f"s4.{s}.{BND[k]}.rule_n.n100.fallback_share", fbk, unit="share of the R = 1,000 n = 100 draws that kept the source cut (empty class or no interior candidate)", status="sensitivity", family=fam, src=src)
    elif item == "s5":
        h2 = h["h2"]
        base = "s5.brset.severe.refit_free_minus_rule_n.n100"
        L.add(f"{base}.mean_D", h2["est"], h2["lo"], h2["hi"], "under-graded image share (g < 3 for y >= 3), refit_free minus rule_n", "sensitivity", fam, src)
        L.add(f"{base}.mc_se", h2["mc_se"], unit="H2 record (S5)", status="sensitivity", family=fam, src=src)
    elif item == "s6":
        for st in ("BRSET-Canon", "BRSET-Nikon"):
            s = CAMSLUG[st]
            for rule, b, q in (("rule_n", "b01", "dL1"), ("refit_free", "b23", "dL3"), ("refit_free", "b34", "dL4"), ("rule_n", "b23", "dL3"), ("rule_n", "b34", "dL4")):
                r = _row(res, st, rule, q)
                L.add(f"s6.{s}.{b}.{rule}.n100.dL", r.est, r.lo, r.hi, unit_dL + ", R_point = 3,000 (interval: the unchanged nested interval)", "sensitivity", fam, src)
                L.add(f"s6.{s}.{b}.{rule}.n100.mc_se", r.mc_se, unit="Monte Carlo SE of the point estimate at R_point = 3,000", status="sensitivity", family=fam, src=src)
        h2 = h["h2"]
        base = "s6.brset.severe.refit_free_minus_rule_n.n100"
        L.add(f"{base}.mean_D", h2["est"], h2["lo"], h2["hi"], "under-graded image share, refit_free minus rule_n, R_point = 3,000", "sensitivity", fam, src)
        L.add(f"{base}.mc_se", h2["mc_se"], unit="Monte Carlo SE of D-hat at R_point = 3,000", status="sensitivity", family=fam, src=src)
    elif item == "s7":
        for lab in sorted(set(res.stratum)):
            ev, au = lab.split("<-")
            s = f"{SLUG[ev]}_from_{SLUG[au]}"
            for rule in ("rule_n", "refit_free"):
                for b, q in (("b01", "dL1"), ("b23", "dL3"), ("b34", "dL4")):
                    r = _row(res, lab, rule, q)
                    L.add(f"s7.{s}.{b}.{rule}.n100.dL", r.est, r.lo, r.hi, unit_dL + ", audit from the other camera", "sensitivity", fam, src)
                r = _row(res, lab, rule, "dU")
                L.add(f"s7.{s}.severe.{rule}.n100.dU", r.est, r.lo, r.hi, "under-graded image share, rule minus shipped, audit from the other camera", "sensitivity", fam, src)
            L.add(f"s7.{s}.b01.rule_n.n100.fallback_share", h["fallback_share_01"][lab], unit="share of draws that kept the source cut at 0|1", status="sensitivity", family=fam, src=src)
    else:
        raise ValueError(item)


def add_sens_s8_s9(L, confirm):
    """S8 (rule_n dL at 0|1 for n = 25, 50, 200) and S9 (rule_t1 dL at 0|1, n = 100), read from the confirmatory results.csv: no new run."""
    res, _h, _g, _m = load_run(confirm)
    src = Path(confirm).name
    for st in ("BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"):
        s = SLUG[st]
        for n in (25, 50, 200):
            r = _row(res, st, "rule_n", "dL1", n)
            u = "balanced error, rule minus shipped, budget curve (intervals only)"
            if st == "DeepDRiD" and n == 200:
                u += "; few held-out clusters at n = 200 (PREREG s.7), read with caution"
            L.add(f"s8.{s}.b01.rule_n.n{n}.dL", r.est, r.lo, r.hi, u, "sensitivity", "S8", src)
        r = _row(res, st, "rule_t1", "dL1", 100)
        L.add(f"s9.{s}.b01.rule_t1.n100.dL", r.est, r.lo, r.hi, "balanced error, rule_t1 minus shipped at 0|1 (equal to rule_n at 0|1 by construction, PREREG 3.2)", "sensitivity", "S9", src)


def add_x_mech(L, root):
    """EXPLORATORY X-MECH (FR-B-S07, D0020): headroom summary of analysis/exploratory/x_headroom.py, descriptive, no test, no p."""
    d = Path(root) / "runs" / "x-headroom-2026-11-25"
    if not (d / "summary.json").exists():
        return
    src = d.name
    sm = json.loads((d / "summary.json").read_text())
    L.add("x.mech.all.pearson_gain_on_L_ship", sm["pearson_gain_on_L_ship_all_cells"],
          unit=f"Pearson r of 0|1 gain (rule_n, n = 100) on shipped 0|1 L over {sm['n_cells']} grader x stratum cells; descriptive, cells not independent, no interval",
          status="exploratory", family="X-MECH", src=src)
    for st, v in sm["per_stratum"].items():
        s = SLUG[st]
        for k in ("median_L_ship", "median_gain", "median_L_after_point", "min_L_after_point", "max_L_after_point", "median_gain_over_L_ship"):
            L.add(f"x.mech.{s}.b01.{k}", v[k], unit="over 8 graders at n = 100 (point values; L_after = L_ship minus gain); descriptive", status="exploratory", family="X-MECH", src=src)
        L.add(f"x.mech.{s}.b01.graders_gain_ci_excludes_0", f"{v['graders_gain_ci_excludes_0']} of 8", unit="graders of 8 whose nested 95 % interval of the 0|1 gain excludes 0 (not a count of patients)", status="exploratory", family="X-MECH", src=src)


def add_x_disc(L, root):
    """EXPLORATORY X-DISC (FR-B-S09, D0024; PUBLISHABILITY R2-2): auc_k1 (score-bank validity file, image-level over the whole target set) beside
    the post-relocation 0|1 error of analysis/exploratory/x_disc.py. Descriptive: Spearman over non-independent cells, no p, no interval on them."""
    d = Path(root) / "runs" / "x-disc-2026-11-26"
    if not (d / "summary.json").exists():
        return
    src = d.name
    sm = json.loads((d / "summary.json").read_text())
    fam = dict(status="exploratory", family="X-DISC", src=src)
    for tag, v in sm["associations"].items():
        for y in ("L_after_01", "L_ship_01", "gain_01"):
            L.add(f"x.disc.assoc.{tag}.spearman_auc_k1_vs_{y}", v[f"spearman_auc_k1_vs_{y}"],
                  unit=f"Spearman rho over {v['n_cells']} cells ({v['grain']}); descriptive, cells share datasets, images and backbones, not independent; no p, no interval", **fam)
    a32 = sm["associations"]["all_32_cells"]
    with open(d / "disc.csv", newline="") as f:
        auc_vals = [r["auc_k1"] for r in csv.DictReader(f)]
    assert len(auc_vals) == a32["n_cells"], "disc.csv rows differ from summary n_cells"
    L.add("x.disc.assoc.all_32_cells.n_cells", str(a32["n_cells"]), unit="count: grader x stratum cells of the 32-cell Spearman (x_disc summary.json)", **fam)
    L.add("x.disc.assoc.all_32_cells.n_distinct_auc", str(len(set(auc_vals))), unit="count: distinct auc_k1 values among the 32 cells (disc.csv; auc_k1 is per grader and dataset, shared by the two BRSET cameras and averaged over seeds of a backbone, so one value per backbone and dataset)", **fam)
    for st, v in sm["per_dataset_median"].items():
        sl = SLUG[st]
        for k in ("median_auc_k1", "median_L_ship_01", "median_L_after_01"):
            L.add(f"x.disc.{sl}.{k}", v[k], unit="over 8 graders (point values; auc_k1 image-level over the whole target set, not the held-out pool, not per camera)", **fam)
    with open(d / "disc_backbone_dataset.csv", newline="") as f:
        for r in csv.DictReader(f):
            base = f"x.disc.{r['backbone']}.{r['dataset']}"
            L.add(f"{base}.auc_k1", r["auc_k1"], r["auc_k1_lo"], r["auc_k1_hi"], "AUC, ICDR >= 1 vs 0, image-level over the whole target set (score-bank validity file; not the held-out pool; not per camera)", **fam)
            for k, u in (("L_ship_01", "shipped 0|1 balanced error"), ("gain_01", "0|1 balanced-error gain of rule_n"), ("L_after_01", "0|1 balanced error after relocation (shipped minus gain)")):
                L.add(f"{base}.{k}", r[k], unit=f"{u}, n = 100, point mean over {r['n_cells_averaged']} grader x stratum cells", **fam)


def add_sesp(L, root):
    """DISPLAY SESP01 (FR-B-S09, D0024; PUBLISHABILITY R2-3): sensitivity and specificity at 0|1, shipped and relocated, per stratum (n = 100)."""
    d = Path(root) / "runs" / "sesp01-2026-11-26"
    if not (d / "sesp01.csv").exists():
        return
    src = d.name
    with open(d / "sesp01.csv", newline="") as f:
        for r in csv.DictReader(f):
            base = f"sesp.{SLUG[r['stratum']]}.b01.{r['rule']}.n100"
            for q, u in (("dSe1", "sensitivity for any DR (ICDR >= 1), rule minus shipped"), ("dSp1", "specificity (ICDR 0 kept as 0), rule minus shipped")):
                L.add(f"{base}.{q}", r[q], r[q + "_lo"], r[q + "_hi"], u, "display", "SESP01", src)
            for q, u in (("Se1_shipped", "sensitivity at the shipped 0|1 cut, mean over audit draws of the held-out pool"), ("Sp1_shipped", "specificity at the shipped 0|1 cut, mean over audit draws of the held-out pool"),
                         ("Se1_rule", "sensitivity at the relocated 0|1 cut (shipped level plus delta)"), ("Sp1_rule", "specificity at the relocated 0|1 cut (shipped level plus delta)")):
                if r.get(q, "") != "":
                    L.add(f"{base}.{q}", r[q], unit=u + "; point value, no interval on the level", status="display", family="SESP01", src=src)


def add_patient0(L, root):
    """POST-2 (FR-B-S13 Track L; research/DEVIATIONS_POST.md): post-hoc descriptive patient-level movement across the 0|1 boundary,
    runs/patient0-shift-2026-11-26/summary.json (analysis/exploratory/patient0_shift.py). Rates per 1,000 held-out patients and shares of draws.
    A cell the script wrote as S stays S (implied count 1 to 10, OI-017, OI-022); no count is read or written."""
    d = Path(root) / "runs" / "patient0-shift-2026-11-26"
    if not (d / "summary.json").exists():
        return
    sm = json.loads((d / "summary.json").read_text())
    for st, rules in sm["per_stratum"].items():
        for rule, cells in rules.items():
            base = f"patient0.{SLUG[st]}.b01.{rule}.n100"
            for q, v in cells.items():
                if q.startswith("ship_ge1_to0"):
                    u = "patients per 1,000 held-out patients whose patient grade (maximum image grade) is 1 or more at the shipped cuts and 0 at the relocated cuts"
                elif q.startswith("ship0_to_ge1"):
                    u = "patients per 1,000 held-out patients whose patient grade is 0 at the shipped cuts and 1 or more at the relocated cuts"
                elif q == "t1_ge_ship_t2":
                    u = "share of audit draws in which the relocated t1 is at or above the shipped t2"
                else:
                    u = "share of audit draws in which the relocated t2 is above the shipped t2"
                if q.endswith(".y0"):
                    u += "; true patient grade 0"
                elif q.endswith(".y1"):
                    u += "; true patient grade 1"
                elif q.endswith(".yge2"):
                    u += "; true patient grade 2 or more"
                elif q.endswith(".all"):
                    u += "; all true grades"
                u += "; post-hoc descriptive, n = 100, mean over the confirmatory audit draws" + ("; interval: nested patient-cluster bootstrap" if v["lo"] is not None else "")
                if v["suppressed"]:
                    L.add(f"{base}.{q}", "S", unit=u + "; suppressed (small cell)", status="suppressed", family="POST", src=d.name)
                else:
                    L.add(f"{base}.{q}", v["value"], v["lo"], v["hi"], u, "exploratory", "POST", d.name)


def add_consts(L, root):
    """DESIGN CONSTANTS (FR-B-S11): the frozen constants quoted in Methods, read from the confirmatory run's meta.json (constants block; the same
    values are in research/PREREG.md s.3.4 to 3.5 and src/run/design_constants.json). The 0.05 margin is PREREG.md line 122 (v0.6.1), not a run
    constant. Integers are written as strings so that the small-cell rule of fmt() (1 to 10 -> S) does not apply to a design constant."""
    cd = Path(root) / "runs" / "confirm-2026-11-25"
    m = json.loads((cd / "meta.json").read_text())
    c = m["constants"]
    src = cd.name
    fam = dict(status="design", family="CONST", src=src)
    L.add("const.audit_n", str(c["primary_n"]), unit="count: primary audit size, patients (meta.json constants.primary_n)", **fam)
    L.add("const.audit_draws", str(c["R_point"]), unit="count: audit draws per point estimate, R_point (meta.json constants.R_point)", **fam)
    L.add("const.audit_sizes_s8", ", ".join(str(b) for b in c["budgets"][:-1]) + " and " + str(c["budgets"][-1]),
          unit="text: audit sizes (budgets) of the audit-size analysis; S8 itself reads 25, 50 and 200 beside the primary 100 (meta.json constants.budgets)", **fam)
    L.add("const.boot_B", str(c["B"]), unit="count: nested bootstrap resamples B (meta.json constants.B)", **fam)
    L.add("const.boot_inner", str(c["R_in"]), unit="count: inner audit draws per resample R_in (meta.json constants.R_in)", **fam)
    L.add("const.holm_alpha", str(c["alpha"]), unit="family-wise level of the Holm family (meta.json constants.alpha)", **fam)
    L.add("const.margin", "0.05", unit="practical margin in balanced-error points (PREREG.md v0.6.1 line 122; statistician's judgement, O4)", status="design", family="CONST", src="research/PREREG.md:122 (v0.6.1)")
    s6 = json.loads((Path(root) / "runs" / "sens-s6-2026-11-25" / "h1_h2.json").read_text())
    L.add("const.s6_draws", str(s6["R_point"]), unit="count: audit draws in S6 (sens-s6 h1_h2.json R_point; meta.json carries the default constant, the S6 point run used 3,000, analysis/sensitivity/run_sens_s3s9.py:133)",
          status="design", family="CONST", src="sens-s6-2026-11-25")
    L.add("const.n_strata", str(len(c["strata"])), unit="count: strata (meta.json constants.strata)", **fam)
    with open(Path(root) / "runs" / "x-disc-2026-11-26" / "disc.csv", newline="") as f:
        graders = {r["grader"] for r in csv.DictReader(f)}
    L.add("const.n_graders", str(len(graders)), unit="count: distinct graders (backbone x seed) in the x-disc run disc.csv; the same eight graders enter S1 and S2",
          status="design", family="CONST", src="x-disc-2026-11-26")


def add_per1000(L, root):
    """DISPLAY per-1,000 translation of the 0|1 Se and Sp change (FR-B-S11): runs/per1000-sesp01-2026-11-26/summary.json
    (analysis/exploratory/per1000_sesp01.py). Point estimates, no interval. Rounded integer 1 to 10 is S (derived count, OI-017, OI-022)."""
    d = Path(root) / "runs" / "per1000-sesp01-2026-11-26"
    if not (d / "summary.json").exists():
        return
    sm = json.loads((d / "summary.json").read_text())
    for st, v in sm["per_stratum"].items():
        base = f"sesp.{SLUG[st]}.b01.rule_n.n100"
        for k, u in (("per1000_anydr_to0", "patients per 1,000 held-out patients with mild or worse DR newly graded no DR at 0|1 (1000 x prevalence x (Se1_shipped - Se1_rule)); point estimate"),
                     ("per1000_nodr_to0", "patients per 1,000 held-out patients without DR newly graded no DR at 0|1 (1000 x (1 - prevalence) x (Sp1_rule - Sp1_shipped)); point estimate")):
            val = v[k]
            L.add(f"{base}.{k}", int(val), unit=u, status="suppressed" if 0 < val < SMALL_THR else "display", family="SESP01", src=d.name)


def add_src_cuts(L, root):
    """DISPLAY SRC (FR-B-S10, F4): the shipped (source) cut-points and source grade shares of the primary grader, read from the frozen
    results/frozen/source_cuts.csv (md5 in research/FREEZE_MANIFEST.json). Points only; no interval."""
    p = Path(root) / "results" / "frozen" / "source_cuts.csv"
    if not p.exists():
        return
    src = "results/frozen/source_cuts.csv"
    with open(p, newline="") as f:
        for r in csv.DictReader(f):
            nm = r["name"]
            if nm.startswith("t"):
                L.add(f"src.cut.{nm}", r["value"], unit=f"shipped cut-point {nm} of the primary grader's continuous score, score units", status="display", family="SRC", src=src)
            else:
                L.add(f"src.share.{nm}", r["value"], unit="source-domain share of ICDR grade " + nm[-1] + " (primary grader's training source)", status="display", family="SRC", src=src)


def add_t1(L, root):
    """DISPLAY T1 (FR-B-S10): image counts of the three open grader-source datasets from the score-bank data index (aggregate, open data), and the
    four-stratum pool counts of results/frozen/pool_counts.csv. Any BRSET or mBRSET count 1 to 10 is written S and the complement cells of the
    same row are written suppressed (OI-017, OI-022); none occurs today."""
    sb = Path(root).parent / "shared" / "scorebank" / "data_index_summary.json"
    if sb.exists():
        d = json.loads(sb.read_text())
        src = f"shared/scorebank/data_index_summary.json (md5 {md5_file(sb)})"
        for ds, tag in (("ddr", "ddr"), ("aptos2019", "aptos"), ("idrid", "idrid")):
            v = d[ds]
            u = f"{ds} images, score-bank data index (open source-domain dataset)"
            L.add(f"t1.{tag}.images", v["images"], unit=u, status="display", family="T1", src=src)
            L.add(f"t1.{tag}.gradable", v["gradable"], unit=f"{ds} gradable images (ICDR grade present)", status="display", family="T1", src=src)
            L.add(f"t1.{tag}.referable_ge2", v["referable_ge2"], unit=f"{ds} images with ICDR grade 2 or more (descriptive count)", status="display", family="T1", src=src)
            for g, n in v["icdr_counts"].items():
                gk = "ungradable" if g == "<NA>" else f"g{g}"
                L.add(f"t1.{tag}.n_{gk}", n, unit=f"{ds} images with ICDR grade {g}" if g != "<NA>" else f"{ds} images without an ICDR grade (ungradable)", status="display", family="T1", src=src)
    pc = Path(root) / "results" / "frozen" / "pool_counts.csv"
    if pc.exists():
        src = "results/frozen/pool_counts.csv"
        with open(pc, newline="") as f:
            for r in csv.DictReader(f):
                sl = SLUG[r["stratum"]]
                cols = ("clusters", "images", "scored_clusters", "unscored_clusters", "clusters_ge3", "clusters_ge4", "clusters_ge3_not4")
                vals = {c: int(r[c]) for c in cols}
                cred = sl != "deepdrid"
                hit = cred and any(0 < vals[c] < SMALL_THR for c in ("clusters_ge3", "clusters_ge4", "clusters_ge3_not4", "unscored_clusters"))
                for c in cols:
                    v = vals[c]
                    if hit and c in ("clusters_ge3", "clusters_ge4", "clusters_ge3_not4", "unscored_clusters", "scored_clusters"):  # FR-B-S10: scored_clusters joins the complement (clusters - scored = unscored)
                        L.add(f"t1.pool.{sl}.{c}", "S", unit=f"{c} (patient clusters or images of the target pool); suppressed, small cell in the row", status="suppressed", family="T1", src=src)
                    else:
                        L.add(f"t1.pool.{sl}.{c}", v, unit=f"{c}: patient clusters or images of the target pool (clusters = patients)", status="display", family="T1", src=src)


def add_s12(L, root):
    """DISPLAY S12 (FR-B-S10, F6): spread of the 0|1 gain at n = 100 over the eight graders (primary, S1 four seeds, S2 three backbones) per stratum,
    from runs/sens-summary-2026-11-25/S1S2.csv; min and max over the graders, and booleans (no counts of graders)."""
    p = Path(root) / "runs" / "sens-summary-2026-11-25" / "S1S2.csv"
    if not p.exists():
        return
    df = pd.read_csv(p)
    src = "sens-summary-2026-11-25/S1S2.csv"
    for st, g in df.groupby("stratum"):
        sl = SLUG[st]
        base = f"s12.{sl}.b01.rule_n.n100"
        L.add(f"{base}.dL.min", g.dL_n100.min(), unit="smallest 0|1 gain (dL, rule minus shipped) over the eight graders", status="display", family="S12", src=src)
        L.add(f"{base}.dL.max", g.dL_n100.max(), unit="largest 0|1 gain (dL, rule minus shipped) over the eight graders", status="display", family="S12", src=src)
        L.add(f"{base}.ci_hi.max", g.ci_hi.max(), unit="largest upper 95 percent limit of dL over the eight graders", status="display", family="S12", src=src)
        L.add(f"{base}.all_ci_below0", bool((g.ci_hi < 0).all()), unit="every grader's 95 percent interval of dL lies below 0", status="display", family="S12", src=src)
        L.add(f"s12.{sl}.all_gate_ok", bool(g.gate_ok.astype(str).str.lower().eq("true").all()), unit="every grader passes its stated gates", status="display", family="S12", src=src)


def build(root, confirm, sens_dirs, out):
    L = Ledger(md5_file(Path(root) / "research" / "FREEZE_MANIFEST.json"))
    add_confirmatory(L, confirm)
    for d in sens_dirs:
        if json.loads((Path(d) / "meta.json").read_text()).get("item"):
            add_sens_s3_s7(L, d)
        else:
            add_sensitivity(L, d)
    add_sens_s8_s9(L, confirm)
    add_x_mech(L, root)
    add_x_disc(L, root)
    add_sesp(L, root)
    add_per1000(L, root)
    add_patient0(L, root)
    add_consts(L, root)
    add_src_cuts(L, root)
    add_t1(L, root)
    add_s12(L, root)
    L.write(out)
    return L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--confirm", default=None)
    ap.add_argument("--sens", nargs="*", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    root = Path(a.root)
    confirm = Path(a.confirm) if a.confirm else root / "runs" / "confirm-2026-11-25"
    sens = a.sens if a.sens is not None else sorted(d for d in glob.glob(str(root / "runs" / "sens-*-2026-11-25")) if (Path(d) / "h1_h2.json").exists())
    out = a.out or str(root / "tables" / "summary.csv")
    for need in ("results.csv", "h1_h2.json", "gates.json", "meta.json"):
        if not (confirm / need).exists():
            raise SystemExit(f"STOP: {confirm / need} missing")
    L = build(root, confirm, sens, out)
    print(f"wrote {out}: {len(L.rows)} rows; sensitivity runs: {len(sens)}")


if __name__ == "__main__":
    main()

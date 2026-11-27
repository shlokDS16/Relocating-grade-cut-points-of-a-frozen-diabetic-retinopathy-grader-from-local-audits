"""POST-2 (post-hoc, descriptive; FR-B-S13 Track L; red-team P7 M1 and M5). Patient-level movement across the 0|1 boundary under the remedy.

Why: the image-share per-1,000 translation (per1000_sesp01.py) is prevalence x image-share Se/Sp change, not a count of patients. Here the patient
grade (maximum image grade, metrics.Pool.patient_grade, C7.10) is compared between the shipped cuts and the relocated cuts on the held-out
patients of the SAME 1,000 audit draws as run_confirm (rng_for("draw", stratum, 100); one rng.choice(ids, n, replace=False) per draw, as
design.run_draws). Rules: rule_n (the remedy) and rule_t1 (the lowest-cut-only variant: t1 relocated, t2 to t4 shipped, clipped monotone).
Per stratum, rule, per 1,000 held-out patients (mean over draws): (a) shipped patient grade >= 1 and rule patient grade 0, split by the patient's
true grade ymax (0, 1, >= 2); (b) shipped 0 and rule >= 1, same split; (c) share of draws with the relocated t1 at or above the shipped t2;
(d) share of draws with the relocated t2 above the shipped t2.
Self-check (stops the run if violated): chg01 of rule_n and rule_t1 recomputed with the same draws equals runs/confirm-2026-11-25/results.csv
(1e-9) and the ledger value of tables/summary.csv (x.<stratum>.b01.rule_n.n100.chg01, 6 significant digits).
Interval: nested patient-cluster bootstrap as design.nested_bootstrap (B resamples, R_in inner draws, redraw rule n + 20 distinct clusters), on
its own seed key; percentile 95 % interval of the per-resample means. Point estimates are the confirmatory-draw means. Rates only: no patient or
image count is written. A BRSET or mBRSET cell whose implied mean held-out count (rate x held-out size / 1,000) is positive and below 10.5 is
written S (OI-017, OI-022). (a), (b) and chg01 form one linked table; further cells are hidden until no sum of hidden cells can be recovered by
differencing from visible cells (and the identities total = sum of classes, chg01 = a + b) with a nonzero implied count below 10.5. chg01 stays visible.
Usage (from paperB): python analysis/exploratory/patient0_shift.py --out runs/patient0-shift-2026-11-26 [--B 1000] [--no-boot]"""
import argparse
import csv
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "run"))
STRATA = ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"]
RULES = ["rule_n", "rule_t1"]
CLASSES = ("y0", "y1", "yge2")
CONFIRM = ROOT / "runs" / "confirm-2026-11-25" / "results.csv"
LEDGER = ROOT / "tables" / "summary.csv"
SLUG = {"BRSET-Canon": "brset_canon", "BRSET-Nikon": "brset_nikon", "mBRSET": "mbrset", "DeepDRiD": "deepdrid"}
SMALL_THR = 11


def true_class(ymax):
    """0 for true patient grade 0, 1 for grade 1, 2 for grade >= 2."""
    return np.minimum(np.asarray(ymax, int), 2)


def flows(pg_ship, pg_rule, ymax, w):
    """Per-1,000 weighted rates of patients leaving (a) or entering (b) grade 0, split by true class. w = held-out weights (0 for the audit)."""
    w = np.asarray(w, float)
    sw = w.sum()
    cls = true_class(ymax)
    pg_ship = np.asarray(pg_ship)
    pg_rule = np.asarray(pg_rule)
    a = (pg_ship >= 1) & (pg_rule == 0)
    b = (pg_ship == 0) & (pg_rule >= 1)
    out = {}
    for nm, ind in (("ship_ge1_to0", a), ("ship0_to_ge1", b)):
        out[nm + ".all"] = 1000.0 * (w * ind).sum() / sw
        for k, c in zip(CLASSES, (0, 1, 2)):
            out[nm + "." + k] = 1000.0 * (w * (ind & (cls == c))).sum() / sw
    out["chg01"] = 1000.0 * (w * ((pg_rule >= 1) != (pg_ship >= 1))).sum() / sw
    return out


def implied_small(rate, n_held, thr=SMALL_THR):
    """True when the implied mean held-out count rate x n_held / 1000 is positive and below thr - 0.5 (rounds to 1..thr-1, or to 0 from a
    positive fraction: a nonzero cell that small is hidden too, as it can stand for one to ten patients that flip in some draws)."""
    c = rate * n_held / 1000.0
    return 0.0 < c < thr - 0.5


CELLS = ["ship_ge1_to0.all", "ship_ge1_to0.y0", "ship_ge1_to0.y1", "ship_ge1_to0.yge2",
         "ship0_to_ge1.all", "ship0_to_ge1.y0", "ship0_to_ge1.y1", "ship0_to_ge1.yge2", "chg01"]
_E = np.array([[1, -1, -1, -1, 0, 0, 0, 0, 0],      # a total = sum of a classes
               [0, 0, 0, 0, 1, -1, -1, -1, 0],      # b total = sum of b classes
               [-1, 0, 0, 0, -1, 0, 0, 0, 1]], float)  # chg01 = a total + b total


def _derivable(c, visible):
    """True when sum(c * x) follows from the visible cells and the three identities."""
    B = np.vstack([_E] + [np.eye(9)[i] for i in visible])
    return np.linalg.matrix_rank(np.vstack([B, c])) == np.linalg.matrix_rank(B)


def differencing_violations(vals, sup, n_held):
    """vals: dict over CELLS (rates per 1,000, chg01 included, never hidden); sup: dict cell -> hidden. Returns the hidden-cell combinations
    (coefficients in -1, 0, 1 on hidden cells) that can be recovered from visible cells and whose implied count is nonzero and below 10.5."""
    hid = [i for i, q in enumerate(CELLS) if sup.get(q, False)]
    vis = [i for i in range(9) if i not in hid]
    x = np.array([vals[q] for q in CELLS], float)
    bad = []
    for co in __import__("itertools").product((-1, 0, 1), repeat=len(hid)):
        if not any(co):
            continue
        c = np.zeros(9)
        for i, k in zip(hid, co):
            c[i] = k
        if _derivable(c, vis):
            cnt = abs(float(c @ x)) * n_held / 1000.0
            if 1e-9 < cnt < 10.5:
                bad.append(dict(coef={CELLS[i]: k for i, k in zip(hid, co) if k}, implied_count=cnt))
    return bad


def suppress_linked(vals, n_held, restricted):
    """Linked table of one stratum and rule: (a), (b) and chg01 (= a + b, Table 7, always visible). Start from the cells whose implied count is
    positive and below 10.5; then hide further visible class cells (smallest first, totals last) until no combination of hidden cells is recoverable
    from visible cells with a nonzero implied count below 10.5 (checked by differencing_violations). Returns dict cell -> hidden for the 8 cells."""
    cells = CELLS[:-1]
    if not restricted:
        return {q: False for q in cells}
    sup = {q: implied_small(vals[q], n_held) for q in cells}
    while differencing_violations(vals, sup, n_held):
        cand = [q for q in cells if not sup[q] and vals[q] > 0]
        cand.sort(key=lambda q: (q.endswith(".all"), vals[q]))
        if not cand:
            raise RuntimeError("cannot satisfy the differencing check")
        sup[cand[0]] = True
    return sup


def pct_ci(x, level=0.95):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    a = (1.0 - level) / 2.0
    return float(np.quantile(x, a)), float(np.quantile(x, 1.0 - a))


def one_draw(pool, src, audit, w, pg_s, rules):
    """Flow rates and cut flags of the requested rules for one audit draw."""
    from rules import all_rules
    from metrics import grade
    cuts = all_rules(pool, audit, src, {}, ["shipped"] + list(rules))
    res = {}
    for r in rules:
        c = cuts[r]
        pg = pool.patient_grade(grade(pool.s, c))
        f = flows(pg_s, pg, pool.ymax, w)
        f["t1_ge_ship_t2"] = float(c[0] >= src[1])
        f["t2_above_ship_t2"] = float(c[1] > src[1])
        res[r] = f
    return res


def collect(res_list, rules):
    """list of per-draw dicts -> dict rule -> dict quantity -> array over draws."""
    return {r: {q: np.array([d[r][q] for d in res_list]) for q in res_list[0][r]} for r in rules}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--B", type=int, default=None)
    ap.add_argument("--no-boot", action="store_true")
    a = ap.parse_args()
    from freeze import check_manifest, MANIFEST, write_meta
    check_manifest(ROOT, MANIFEST, ())  # listed frozen md5s checked; unlisted-glob check skipped as in per1000_sesp01.py (POST-1)
    import data as D
    from consts import C, rng_for
    from metrics import grade
    c = C()
    n1, R, B, R_in = c["primary_n"], c["R_point"], (a.B or c["B"]), c["R_in"]
    assert n1 == 100
    with open(CONFIRM, newline="") as f:
        frozen = list(csv.DictReader(f))
    with open(LEDGER, newline="", encoding="utf-8") as f:
        ledger = {r["key"]: float(r["value"]) for r in csv.DictReader(f) if r["key"].endswith("b01.rule_n.n100.chg01")}
    src, _pi = D.source_info()
    src = np.asarray(src, float)
    d, _cl = D.assign_strata(D.load_d2())
    conf, _dev, _sp = D.split_dev(d)
    D.assert_pool_counts(conf)
    pools = D.pools_from(conf)
    t0 = time.time()
    out, selfcheck = {}, {}
    for st in STRATA:
        pool = pools[st]
        N = pool.N
        ids = np.arange(N)
        pg_s = pool.patient_grade(grade(pool.s, src))
        rng = rng_for("draw", st, n1)
        draws = []
        for _ in range(R):
            audit = rng.choice(ids, n1, replace=False)      # m = ones: ids = all clusters, as design.run_draws
            w = np.ones(N)
            w[audit] = 0.0
            draws.append(one_draw(pool, src, audit, w, pg_s, RULES))
        pt = collect(draws, RULES)
        sc = {}
        for r in RULES:
            fz = [x for x in frozen if x["stratum"] == st and x["n"] == "100" and x["rule"] == r and x["quantity"] == "chg01"]
            assert len(fz) == 1
            mine = float(np.mean(pt[r]["chg01"]))
            assert abs(mine - float(fz[0]["est"])) < 1e-9, f"{st} {r}: chg01 {mine} != results.csv {fz[0]['est']}"
            sc[r] = dict(chg01_here=mine, chg01_results_csv=float(fz[0]["est"]))
        lk = f"x.{SLUG[st]}.b01.rule_n.n100.chg01"
        assert abs(sc["rule_n"]["chg01_here"] - ledger[lk]) < 5e-4, f"{st}: ledger {ledger[lk]} vs {sc['rule_n']['chg01_here']}"
        sc["rule_n"]["ledger_value"] = ledger[lk]
        selfcheck[st] = sc
        print(st, "point done; self-check OK (rule_n chg01 here", round(sc["rule_n"]["chg01_here"], 3), "ledger", ledger[lk], ")", round(time.time() - t0), "s", flush=True)
        ci = {r: {} for r in RULES}
        if not a.no_boot:
            rb = rng_for("boot", st + "|patient0", n1)
            p = np.full(N, 1.0 / N)
            per = []
            for _b in range(B):
                for _t in range(1000):
                    m = rb.multinomial(N, p).astype(float)
                    if (m > 0).sum() >= n1 + 20:
                        break
                else:
                    raise ValueError("resample support too small")
                sup = np.flatnonzero(m > 0)
                dr = []
                for _i in range(R_in):
                    audit = rb.choice(sup, n1, replace=False)
                    w = m.copy()
                    w[audit] = 0.0
                    dr.append(one_draw(pool, src, audit, w, pg_s, RULES))
                cc = collect(dr, RULES)
                per.append({r: {q: float(np.nanmean(v)) for q, v in cc[r].items()} for r in RULES})
            for r in RULES:
                for q in pt[r]:
                    ci[r][q] = pct_ci([x[r][q] for x in per])
            print(st, "bootstrap done", round(time.time() - t0), "s", flush=True)
        n_held = N - n1
        restricted = st != "DeepDRiD"
        res = {}
        for r in RULES:
            allv = {q: float(np.mean(v)) for q, v in pt[r].items()}
            sup = suppress_linked({q: allv[q] for q in CELLS}, n_held, restricted)
            vals = {q: v for q, v in allv.items() if q != "chg01"}
            cell = {}
            for q, v in vals.items():
                if sup.get(q, False):
                    cell[q] = dict(value="S", lo="S", hi="S", suppressed=True)
                else:
                    lo, hi = ci[r].get(q, (None, None))
                    cell[q] = dict(value=v, lo=lo, hi=hi, suppressed=False)
            res[r] = cell
        out[st] = res
        del draws, pt
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "summary.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(dict(label="POST-2 post-hoc descriptive patient-level 0|1 movement (rule_n, rule_t1; n = 100); rates per 1,000 held-out patients, share of draws; no counts",
                       interval="nested patient-cluster bootstrap 95 percent percentile interval" if not a.no_boot else "none (point only)",
                       n_boot=None if a.no_boot else B, per_stratum=out), f, indent=1, sort_keys=True)
    with open(os.path.join(a.out, "selfcheck.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(dict(label="chg01 recomputed with the confirmatory draws vs results.csv (1e-9) and ledger", per_stratum=selfcheck), f, indent=1, sort_keys=True)
    write_meta(a.out, c["seed_draw"], [D.SB / "scores" / f"{D.PARQUET}.parquet", D.SB / "data_restricted" / "scores" / f"{D.PARQUET}.parquet", D.FROZEN_CUTS, CONFIRM, LEDGER],
               dict(label="POST-2 patient0_shift; same draws as run_confirm; rates only", seconds=time.time() - t0, constants=c, B_used=B))
    print("patient0 OK", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()

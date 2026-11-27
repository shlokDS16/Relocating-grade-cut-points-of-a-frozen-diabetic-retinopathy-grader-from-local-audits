"""EXPLORATORY (not pre-registered; WEAKNESS_REGISTER W01; FR-B-S07, 2026-11-25).

Question: does the 0|1 gain of rule_n track how far the shipped 0|1 cut-point is from working (location error), and is the error
left after relocation (discrimination error the cut cannot fix) highest on handheld mBRSET?

Reads only aggregate run files already written: runs/confirm-2026-11-25/results.csv (primary grader) and the seven S1/S2 sensitivity
runs runs/sens-<grader>-2026-11-25/results.csv. No row-level data, no counts, no bootstrap, no test, no p-value.
For each grader x stratum at n = 100: L_ship = L_shipped_1 (est), gain = -dL1(rule_n) (est, nested 95 % interval from the run),
L_after = L_ship - gain (point value only; no interval is formed for it).
Summary: Pearson correlation of gain on L_ship over the 32 cells (descriptive; cells share strata and images, so they are not
independent and no interval or p is given), per-stratum medians over the 8 graders, and gain / L_ship.

Usage (from paperB): python analysis/exploratory/x_headroom.py --out runs/x-headroom-2026-11-25
"""
import argparse
import csv
import json
import os
import statistics as st

STRATA = ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"]
RUNS = [
    ("convnext_tiny__pooled_public__s0 (primary)", "runs/confirm-2026-11-25"),
    ("convnext_tiny__pooled_public__s1", "runs/sens-convnext_tiny__pooled_public__s1-2026-11-25"),
    ("convnext_tiny__pooled_public__s2", "runs/sens-convnext_tiny__pooled_public__s2-2026-11-25"),
    ("convnext_tiny__pooled_public__s3", "runs/sens-convnext_tiny__pooled_public__s3-2026-11-25"),
    ("convnext_tiny__pooled_public__s4", "runs/sens-convnext_tiny__pooled_public__s4-2026-11-25"),
    ("dinov2_vitb14__pooled_public__s0", "runs/sens-dinov2_vitb14__pooled_public__s0-2026-11-25"),
    ("effv2s__pooled_public__s0", "runs/sens-effv2s__pooled_public__s0-2026-11-25"),
    ("retfound__pooled_public__s0", "runs/sens-retfound__pooled_public__s0-2026-11-25"),
]


def one(rows, stratum, rule, quantity):
    hit = [r for r in rows if r["stratum"] == stratum and r["n"] == "100" and r["rule"] == rule and r["quantity"] == quantity]
    if len(hit) != 1:
        raise SystemExit(f"expected one row for {stratum} {rule} {quantity}, found {len(hit)}")
    return hit[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cells = []
    for grader, run in RUNS:
        with open(os.path.join(run, "results.csv"), newline="") as f:
            rows = list(csv.DictReader(f))
        for s in STRATA:
            ls = float(one(rows, s, "shipped", "L_shipped_1")["est"])
            d = one(rows, s, "rule_n", "dL1")
            gain, lo, hi = -float(d["est"]), -float(d["hi"]), -float(d["lo"])
            cells.append({"grader": grader, "stratum": s, "source_run": run.replace("/", "\\"), "L_ship": round(ls, 6),
                          "gain": round(gain, 6), "gain_lo": round(lo, 6), "gain_hi": round(hi, 6),
                          "gain_ci_excludes_0": lo > 0, "L_after_point": round(ls - gain, 6),
                          "gain_over_L_ship": round(gain / ls, 6)})
    with open(os.path.join(a.out, "headroom.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cells[0]))
        w.writeheader()
        w.writerows(cells)
    summ = {"label": "exploratory (X-MECH); not pre-registered; descriptive only; no test, no p, no interval on summaries",
            "n_cells": len(cells),
            "pearson_gain_on_L_ship_all_cells": round(st.correlation([c["L_ship"] for c in cells], [c["gain"] for c in cells]), 4),
            "per_stratum": {}}
    for s in STRATA:
        cs = [c for c in cells if c["stratum"] == s]
        summ["per_stratum"][s] = {
            "median_L_ship": round(st.median(c["L_ship"] for c in cs), 4),
            "median_gain": round(st.median(c["gain"] for c in cs), 4),
            "median_L_after_point": round(st.median(c["L_after_point"] for c in cs), 4),
            "min_L_after_point": round(min(c["L_after_point"] for c in cs), 4),
            "max_L_after_point": round(max(c["L_after_point"] for c in cs), 4),
            "median_gain_over_L_ship": round(st.median(c["gain_over_L_ship"] for c in cs), 4),
            "graders_gain_ci_excludes_0": sum(c["gain_ci_excludes_0"] for c in cs),
        }
    with open(os.path.join(a.out, "summary.json"), "w") as f:
        json.dump(summ, f, indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()

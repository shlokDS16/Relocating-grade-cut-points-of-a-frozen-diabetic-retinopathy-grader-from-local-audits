"""EXPLORATORY X-DISC (not pre-registered; PUBLISHABILITY s.5 row R2-2; WEAKNESS_REGISTER W01, W02; D0024; FR-B-S09).

Question: is the 0|1 error left after relocation (L_after) consistent with threshold-free 0|1 discrimination of the grader on the
target data (auc_k1: ICDR >= 1 vs 0 on the continuous score)?

Inputs (aggregates only; no score or row-level data):
  A  shared/scorebank/validity/validity_metrics.csv : auc_k1 with 95 % interval, per backbone x design x dataset x split_role.
  B  runs/x-headroom-2026-11-25/headroom.csv        : per grader x stratum L_ship, gain (rule_n, n = 100), L_after (point).

JOIN RULE (exact). Grader id "<backbone>__pooled_public__s<seed>" -> A row with backbone = <backbone>, design = pooled_public,
split_role = external, and dataset by stratum: BRSET-Canon and BRSET-Nikon -> brset; mBRSET -> mbrset; DeepDRiD -> deepdrid.
Exactly one A row per cell is required (asserted). Consequences, stated not hidden:
  - A has no camera split: both BRSET strata receive the same brset AUC.
  - A averages over seeds (VALIDITY.md); the five convnext_tiny graders (s0 to s4) all receive the same convnext_tiny row.
  - A is image-level over the whole target set (BRSET 16,266 images; mBRSET 4,884; DeepDRiD 2,000), not over the held-out pool
    of an audit draw, and the interval is a cluster bootstrap on the whole set.
Associations (descriptive, Spearman rank correlation, no p, no interval): cells share datasets, images, backbones and seeds and
are not independent. Two grains: all 32 grader x stratum cells, and 12 backbone x dataset cells (mean of L over the graders of
the backbone and over the BRSET camera strata) which removes the duplicated AUC values.

Usage (from paperB): python analysis/exploratory/x_disc.py --out runs/x-disc-2026-11-26
"""
import argparse
import csv
import hashlib
import json
import os
import sys

import numpy as np

STRATA = ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"]
DATASET = {"BRSET-Canon": "brset", "BRSET-Nikon": "brset", "mBRSET": "mbrset", "DeepDRiD": "deepdrid"}
VALIDITY = os.path.join("..", "shared", "scorebank", "validity", "validity_metrics.csv")
HEADROOM = os.path.join("runs", "x-headroom-2026-11-25", "headroom.csv")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def rank(x):
    x = np.asarray(x, float)
    order = np.argsort(x, kind="stable")
    r = np.empty(len(x))
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]:
            j += 1
        r[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r


def spearman(a, b):
    ra, rb = rank(a), rank(b)
    return float(np.corrcoef(ra, rb)[0, 1])


def parse_grader(g):
    run_id = g.split(" ")[0]
    backbone, design, seed = run_id.split("__")
    return run_id, backbone, design, seed


def build(validity_csv, headroom_csv):
    with open(validity_csv, newline="") as f:
        vrows = list(csv.DictReader(f))
    with open(headroom_csv, newline="") as f:
        hrows = list(csv.DictReader(f))
    cells = []
    for h in hrows:
        run_id, backbone, design, seed = parse_grader(h["grader"])
        ds = DATASET[h["stratum"]]
        hit = [v for v in vrows if v["backbone"] == backbone and v["design"] == design and v["dataset"] == ds and v["split_role"] == "external"]
        assert len(hit) == 1, f"join: expected one validity row for {backbone} {design} {ds} external, found {len(hit)}"
        v = hit[0]
        L_ship, gain = float(h["L_ship"]), float(h["gain"])
        cells.append({
            "grader": run_id, "backbone": backbone, "seed": seed, "stratum": h["stratum"], "dataset": ds,
            "n_images_validity": int(v["n_images"]), "n_seeds_validity": int(v["n_seeds"]),
            "auc_k1": float(v["auc_k1"]), "auc_k1_lo": float(v["auc_k1_lo"]), "auc_k1_hi": float(v["auc_k1_hi"]),
            "L_ship_01": L_ship, "gain_01": gain, "gain_01_lo": float(h["gain_lo"]), "gain_01_hi": float(h["gain_hi"]),
            "L_after_01": float(h["L_after_point"]),
        })
        assert abs(L_ship - gain - cells[-1]["L_after_01"]) < 1e-5, "L_after != L_ship - gain"
    return cells


def assoc(cells, tag):
    out = {}
    for y in ("L_after_01", "L_ship_01", "gain_01"):
        out[f"spearman_auc_k1_vs_{y}"] = round(spearman([c["auc_k1"] for c in cells], [c[y] for c in cells]), 4)
    out["n_cells"] = len(cells)
    out["grain"] = tag
    return out


def collapse(cells):
    """12 backbone x dataset cells: mean over the graders of the backbone and over the strata of the dataset."""
    keys = sorted({(c["backbone"], c["dataset"]) for c in cells})
    res = []
    for b, d in keys:
        cs = [c for c in cells if c["backbone"] == b and c["dataset"] == d]
        assert len({c["auc_k1"] for c in cs}) == 1, "AUC not unique within backbone x dataset"
        res.append({"backbone": b, "dataset": d, "auc_k1": cs[0]["auc_k1"], "auc_k1_lo": cs[0]["auc_k1_lo"], "auc_k1_hi": cs[0]["auc_k1_hi"],
                    "n_cells_averaged": len(cs),
                    "L_ship_01": float(np.mean([c["L_ship_01"] for c in cs])), "gain_01": float(np.mean([c["gain_01"] for c in cs])),
                    "L_after_01": float(np.mean([c["L_after_01"] for c in cs]))})
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--validity", default=VALIDITY)
    ap.add_argument("--headroom", default=HEADROOM)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cells = build(a.validity, a.headroom)
    r6 = lambda x: round(x, 6)
    with open(os.path.join(a.out, "disc.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cells[0]), lineterminator="\n")
        w.writeheader()
        for c in cells:
            w.writerow({k: (r6(v) if isinstance(v, float) else v) for k, v in c.items()})
    col = collapse(cells)
    with open(os.path.join(a.out, "disc_backbone_dataset.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(col[0]), lineterminator="\n")
        w.writeheader()
        for c in col:
            w.writerow({k: (r6(v) if isinstance(v, float) else v) for k, v in c.items()})
    summ = {"label": "exploratory (X-DISC); not pre-registered; descriptive only; Spearman over non-independent cells; no p, no interval",
            "join_rule": "grader <backbone>__pooled_public__s<seed> -> validity row (backbone, design = pooled_public, split_role = external, dataset by stratum: "
                         "BRSET-Canon and BRSET-Nikon -> brset, mBRSET -> mbrset, DeepDRiD -> deepdrid); auc_k1 is image-level over the whole target set, "
                         "averaged over seeds by the score bank; no camera split",
            "associations": {"all_32_cells": assoc(cells, "grader x stratum"), "12_backbone_x_dataset": assoc(col, "backbone x dataset (means)"),
                             "28_cells_without_retfound": assoc([c for c in cells if c["backbone"] != "retfound"], "grader x stratum, RETFound removed (its AUC is low on two sets)"),
                             "9_backbone_x_dataset_without_retfound": assoc([c for c in col if c["backbone"] != "retfound"], "backbone x dataset (means), RETFound removed")},
            "per_dataset_median": {}, "inputs_md5": {"validity_metrics.csv": md5(a.validity), "headroom.csv": md5(a.headroom)}}
    for s in STRATA:
        cs = [c for c in cells if c["stratum"] == s]
        summ["per_dataset_median"][s] = {"median_auc_k1": round(float(np.median([c["auc_k1"] for c in cs])), 4),
                                         "median_L_ship_01": round(float(np.median([c["L_ship_01"] for c in cs])), 4),
                                         "median_L_after_01": round(float(np.median([c["L_after_01"] for c in cs])), 4)}
    with open(os.path.join(a.out, "summary.json"), "w") as f:
        json.dump(summ, f, indent=1)
    with open(os.path.join(a.out, "inputs.md5"), "w") as f:
        for k, v in summ["inputs_md5"].items():
            f.write(f"{v}  {k}\n")
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()

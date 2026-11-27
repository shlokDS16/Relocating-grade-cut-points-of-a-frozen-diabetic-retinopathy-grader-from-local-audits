"""DISPLAY per-1,000 translation of the 0|1 sensitivity and specificity change (FR-B-S11; Results 3.2 sentence on patients newly graded no DR).

Per stratum s, rule_n, n = 100: per1000_anydr_to0 = 1000 x prev_s x (Se1_shipped - Se1_rule) and
per1000_nodr_to0 = 1000 x (1 - prev_s) x (Sp1_rule - Sp1_shipped), where prev_s is the any-DR share of the stratum's patients (patient = cluster;
any DR = maximum ICDR over the patient's images >= 1) in the held-out pool, taken as the confirmatory pool of the stratum: for an audit of n
patients drawn without replacement the expected held-out share equals the pool share, so no per-draw prevalence is needed.
Se1 and Sp1 are read from runs/sesp01-2026-11-26/sesp01.csv (shipped and relocated levels, mean over the 1,000 audit draws); no new audit is drawn.
Caveat (stated in the report): in the frozen metric Se and Sp are patient-level image-share averages, so a patient with images of both classes
contributes to both; the translation is a rate times a share, a point estimate with no interval (sesp01.csv carries no interval on levels).
Only rates are written: no patient or image count is printed or written (OI-017, OI-022). Rounded integers 1 to 10 are routed to S by the ledger writer.
Usage (from paperB): python analysis/exploratory/per1000_sesp01.py --out runs/per1000-sesp01-2026-11-26"""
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
SESP = ROOT / "runs" / "sesp01-2026-11-26" / "sesp01.csv"


def per1000(prev, se_ship, se_rule, sp_ship, sp_rule):
    return 1000.0 * prev * (se_ship - se_rule), 1000.0 * (1.0 - prev) * (sp_rule - sp_ship)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    from freeze import check_manifest, MANIFEST, write_meta
    check_manifest(ROOT, MANIFEST, ())  # every listed frozen file still has its md5; the unlisted-file glob check is skipped because
    # tests/test_make_numbers_tex.py (FR-B-S10, after the freeze) is not in the manifest; this script draws nothing and only reads the pools
    import data as D
    from consts import C
    t0 = time.time()
    c = C()
    d, _cl = D.assign_strata(D.load_d2())
    conf, _dev, _sp = D.split_dev(d)
    D.assert_pool_counts(conf)
    pools = D.pools_from(conf)
    with open(SESP, newline="") as f:
        sesp = {r["stratum"]: r for r in csv.DictReader(f) if r["rule"] == "rule_n"}
    out = {}
    for st in STRATA:
        p = pools[st]
        prev = float((p.ymax >= 1).mean())
        r = sesp[st]
        any0, no0 = per1000(prev, float(r["Se1_shipped"]), float(r["Se1_rule"]), float(r["Sp1_shipped"]), float(r["Sp1_rule"]))
        out[st] = dict(prevalence_any_dr=round(prev, 6), per1000_anydr_to0_exact=any0, per1000_nodr_to0_exact=no0,
                       per1000_anydr_to0=int(round(any0)), per1000_nodr_to0=int(round(no0)))
        print(st, "prevalence rate", round(prev, 3), "per 1,000 any-DR to 0:", out[st]["per1000_anydr_to0"], "no-DR to 0:", out[st]["per1000_nodr_to0"], flush=True)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "summary.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(dict(label="display per-1,000 translation of sesp01 (rule_n, n = 100); rates only", prevalence_definition="share of patients (clusters) with maximum ICDR >= 1 in the confirmatory pool; expected held-out share equals pool share",
                       formula="per1000_anydr_to0 = 1000 x prev x (Se1_shipped - Se1_rule); per1000_nodr_to0 = 1000 x (1 - prev) x (Sp1_rule - Sp1_shipped)", per_stratum=out), f, indent=1, sort_keys=True)
    write_meta(a.out, c["seed_draw"], [D.SB / "scores" / f"{D.PARQUET}.parquet", D.SB / "data_restricted" / "scores" / f"{D.PARQUET}.parquet", D.FROZEN_CUTS, SESP],
               dict(label="display per-1,000 translation; no draws; prevalence from the confirmatory pool", seconds=time.time() - t0, constants=c))
    print("per1000 OK", round(time.time() - t0, 1), "s")


if __name__ == "__main__":
    main()

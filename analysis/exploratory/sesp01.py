"""DISPLAY SESP01 (not a new test; PUBLISHABILITY s.5 row R2-3; PG6 note N9; PREREG s.3.4 pre-states Se_k, Sp_k per rule as reported outputs).

Sensitivity (any DR, ICDR >= 1) and specificity (ICDR 0) at the 0|1 boundary, shipped cut and relocated cut, per stratum at n = 100.
results.csv carries only the deltas (dSe1, dSp1) and L_shipped_1. The shipped LEVELS are recovered by running the frozen point-estimate
code path UNCHANGED (src/run/*.py imported, not edited): same data loader, same pools, same rng_for("draw", stratum, 100), same
R_point = 1,000 draws, same rule code. Per draw the held-out Se1 and Sp1 of every rule are the raw outputs of design.run_draws
(raw[:, rule, 4] and raw[:, rule, 8]); the level is their mean over draws. Checks that stop the run if violated:
  (1) the reproduced dL1, dSe1, dSp1 of every rule equal the frozen results.csv to 1e-9 (so the draws are the confirmatory draws);
  (2) the reproduced L_shipped_1 equals results.csv; (3) relocated level = shipped level + delta.
The frozen manifest is checked before the run (freeze.check_manifest), as run_confirm.py does. No bootstrap is run: the intervals on the
deltas are the nested 95 % intervals already in results.csv; the shipped and relocated LEVELS are point values (mean over audit draws of the
held-out pool) with no interval. No count of patients or images is printed or written (rates only; OI-017, OI-022).
Usage (from paperB): python analysis/exploratory/sesp01.py --out runs/sesp01-2026-11-26
"""
import argparse
import csv
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "run"))
RULES_OUT = ["rule_n", "rule_t1", "refit_free", "offset1", "affine", "em_offset", "qmatch"]
STRATA = ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"]
CONFIRM = ROOT / "runs" / "confirm-2026-11-25" / "results.csv"


def frozen_value(rows, stratum, rule, quantity):
    hit = [r for r in rows if r["stratum"] == stratum and r["n"] == "100" and r["rule"] == rule and r["quantity"] == quantity]
    assert len(hit) == 1, (stratum, rule, quantity, len(hit))
    return hit[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    from freeze import check_manifest, MANIFEST, REQUIRED_GLOBS, write_meta
    check_manifest(ROOT, MANIFEST, REQUIRED_GLOBS)
    import data as D
    import design as G
    import metrics as M
    from consts import C, rng_for
    from rules import static_rules
    c = C()
    n1 = c["primary_n"]
    assert n1 == 100
    with open(CONFIRM, newline="") as f:
        frozen = list(csv.DictReader(f))
    src, pi_src = D.source_info()
    d, _cl = D.assign_strata(D.load_d2())
    conf, _dev, _sp = D.split_dev(d)
    D.assert_pool_counts(conf)
    pools = D.pools_from(conf)
    jse, jsp, jl = G.STAT.index("dSe1"), G.STAT.index("dSp1"), G.STAT.index("dL1")
    rows = []
    t0 = time.time()
    for st in STRATA:
        pool = pools[st]
        static = static_rules(pool.s, src, pi_src)
        pt = G.point_estimate(pool, src, n1, c["R_point"], rng_for("draw", st, n1), static)
        raw = pt["raw"]["raw"]
        rl = pt["rules"]
        i0 = rl.index("shipped")
        se_s = float(np.nanmean(raw[:, i0, 4]))
        sp_s = float(np.nanmean(raw[:, i0, 8]))
        assert abs(float(pt["L_ship"][0]) - float(frozen_value(frozen, st, "shipped", "L_shipped_1")["est"])) < 1e-9, f"{st}: L_shipped_1 differs from results.csv"
        se_full, sp_full, _L = M.boundary_metrics(pool, M.grade(pool.s, np.asarray(src, float)))
        for rule in RULES_OUT:
            i = rl.index(rule)
            for j, q in ((jl, "dL1"), (jse, "dSe1"), (jsp, "dSp1")):
                fz = float(frozen_value(frozen, st, rule, q)["est"])
                assert abs(float(pt["est"][i, j]) - fz) < 1e-9, f"{st} {rule} {q}: reproduced {pt['est'][i, j]} differs from results.csv {fz}"
            se_r = float(np.nanmean(raw[:, i, 4]))
            sp_r = float(np.nanmean(raw[:, i, 8]))
            fse, fsp = frozen_value(frozen, st, rule, "dSe1"), frozen_value(frozen, st, rule, "dSp1")
            assert abs(se_r - (se_s + float(fse["est"]))) < 1e-9 and abs(sp_r - (sp_s + float(fsp["est"]))) < 1e-9, "relocated != shipped + delta"
            rows.append(dict(stratum=st, rule=rule, Se1_shipped=se_s, Sp1_shipped=sp_s, Se1_rule=se_r, Sp1_rule=sp_r,
                             dSe1=float(fse["est"]), dSe1_lo=float(fse["lo"]), dSe1_hi=float(fse["hi"]),
                             dSp1=float(fsp["est"]), dSp1_lo=float(fsp["lo"]), dSp1_hi=float(fsp["hi"]),
                             L_shipped_1=float(frozen_value(frozen, st, "shipped", "L_shipped_1")["est"]),
                             Se1_shipped_fullpool=float(se_full[0]), Sp1_shipped_fullpool=float(sp_full[0])))
        print(st, "done", round(time.time() - t0), "s", flush=True)
    os.makedirs(a.out, exist_ok=True)
    fields = list(rows[0])
    with open(os.path.join(a.out, "sesp01.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})
    write_meta(a.out, c["seed_draw"], [D.SB / "scores" / f"{D.PARQUET}.parquet", D.SB / "data_restricted" / "scores" / f"{D.PARQUET}.parquet", D.FROZEN_CUTS, CONFIRM],
               dict(label="display SESP01; frozen code path reproduced (dL1, dSe1, dSp1 of 7 rules x 4 strata equal results.csv to 1e-9)", seconds=time.time() - t0,
                    constants=c))
    print("sesp01 OK", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()

"""Verification items C5-1 and C5-2 (constructed data only): recoverability of Delta_kj(n), coverage of the 95 % cluster
percentile interval, ranking of boundaries, H1 type I error and power. One world = (stratum-sized pool, grade-0 score shift).
    python analysis/verify/v_h1.py --stratum Nikon --delta 1.0 --reps 300 --R 150 --B 1000 --out runs/verify-h1-Nikon-d1.0
Outputs (runs/<out>/): truth.csv (population Delta by rule and boundary, with MC SE), reps.csv (one row per replicate x rule x
boundary: estimate, interval, bootstrap p), meta.json. Single process, CPU."""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src", "run"))
import sim  # noqa: E402
import design as G  # noqa: E402
from freeze import write_meta  # noqa: E402
from rules import Audit, all_rules, em_offset, qmatch  # noqa: E402

STRATA_SIM = {"Canon": (4128, sim.PREV_BRSET), "Nikon": (2214, sim.PREV_BRSET), "mBRSET": (951, sim.PREV_MBRSET), "DeepDRiD": (363, sim.PREV_DEEP)}
RULE_SET = ["rule_n", "refit_free", "offset1", "affine", "em_offset", "qmatch", "majority"]


def off_of(delta):
    return np.array([delta, 0, 0, 0, 0.0])


def statics(scores, src, prior5):
    cuts, pit = em_offset(scores, src, prior5)
    return dict(em_offset=cuts, qmatch=qmatch(scores, pit))


def truth(prev, delta, src, prior5, n, T, seed):
    rng = np.random.default_rng(seed)
    test = sim.make_pool(rng, 30000, prev, off_of(delta))
    at = Audit(test, np.arange(test.N))
    st = statics(test.s, src, prior5)
    Lship = at.L_at(src)
    acc = {r: np.zeros((T, 4)) for r in RULE_SET}
    for t in range(T):
        pa = sim.make_pool(rng, n, prev, off_of(delta))
        cuts = all_rules(pa, np.arange(pa.N), src, st, with_accept=False)
        for r in RULE_SET:
            acc[r][t] = at.L_at(cuts[r]) - Lship
    rows = []
    for r in RULE_SET:
        for k in range(4):
            x = acc[r][:, k]
            rows.append(dict(rule=r, boundary=k + 1, truth=np.nanmean(x), truth_mc_se=np.nanstd(x, ddof=1) / np.sqrt(np.isfinite(x).sum()), L_ship=Lship[k]))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stratum", required=True, choices=list(STRATA_SIM))
    ap.add_argument("--delta", type=float, required=True)
    ap.add_argument("--reps", type=int, default=300)
    ap.add_argument("--R", type=int, default=150)
    ap.add_argument("--B", type=int, default=1000)
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--T", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    N, prev = STRATA_SIM[a.stratum]
    out = os.path.join(ROOT, a.out) if not os.path.isabs(a.out) else a.out
    os.makedirs(out, exist_ok=True)
    src = sim.population_cuts(prev, None)                      # cuts optimal in the no-shift world of this stratum
    big = sim.make_pool(np.random.default_rng(99), 60000, prev, None)
    prior5 = np.bincount(big.y, minlength=5) / big.m
    t0 = time.time()
    tr = truth(prev, a.delta, src, prior5, a.n, a.T, a.seed + 1000)
    tr.to_csv(os.path.join(out, "truth.csv"), index=False)
    t_truth = time.time() - t0
    rng = np.random.default_rng(a.seed)
    rows = []
    t1 = time.time()
    for rep in range(a.reps):
        pool = sim.make_pool(rng, N, prev, off_of(a.delta))
        st = statics(pool.s, src, prior5)
        cell = G.run_cell(pool, src, a.n, a.R, rng, st, with_accept=False)
        res = G.summarize(cell, pool, a.B, rng)
        sh = res["shipped"]
        for r in RULE_SET:
            for k in range(4):
                d = res[r]["L"][:, k] - sh["L"][:, k]
                lo, hi = G.percentile_ci(d[:, None])
                rows.append((rep, r, k + 1, d[0], lo[0], hi[0], G.p_reduce(d[:, None])[0]))
        if rep % 50 == 49:
            pd.DataFrame(rows, columns=["rep", "rule", "boundary", "est", "lo", "hi", "p"]).to_csv(os.path.join(out, "reps.csv"), index=False)
    pd.DataFrame(rows, columns=["rep", "rule", "boundary", "est", "lo", "hi", "p"]).to_csv(os.path.join(out, "reps.csv"), index=False)
    write_meta(out, a.seed, [], dict(args=vars(a), seconds_truth=t_truth, seconds_reps=time.time() - t1, synthetic=True, src_cuts=list(map(float, src))))
    print("done", a.stratum, a.delta, round(time.time() - t0), "s")


if __name__ == "__main__":
    main()

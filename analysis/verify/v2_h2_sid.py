# Verification script, run at commits up to bf8a479 / 8906626 (before CF-H2, 2f4664d). It reads the H2 p-value that CF-H2 removed (D0015: H2 descriptive);
# to rerun it, check out bf8a479 (git worktree). The saved outputs in runs/verify-h2-v4*/ and runs/verify-v2-*/ come from that code.
"""H2 power near the smallest important difference (constructed data only), same harness and settings as v2_h2.py (R5):
per-camera audits n = 100, Canon 4,128 and Nikon 2,214 clusters, B = 1,000, R_in = 10, 200 point draws, seed 7.
 truth  --truth S1 S2 ...   population mean D for upper-grade shifts S (offsets [2, 0, 0, S, S]): fresh audits of 100 patients per camera,
                            rules rule_n and refit_free fitted on each, evaluated on 30,000 test patients per camera; D_r = pooled over the
                            two cameras (ratio of sums over severe patients), mean over T draws; with its MC SE.
 run    --shift S           100 replicates of the production H2 estimator (point_estimate, nested_bootstrap, h2_estimate) in that world.
    python analysis/verify/v2_h2_sid.py truth 0.3 0.5 0.7     |    python analysis/verify/v2_h2_sid.py run 0.5 --out runs/verify-h2-v4-sid/shift0.5"""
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
from rules import Audit, refit_free, rule_n  # noqa: E402
from v2_h2 import CAM  # noqa: E402


def off_of(s):
    return np.array([2.0, 0, 0, s, s])


def truth_D(shift, T, seed, n=100):
    rng = np.random.default_rng(seed)
    src = sim.population_cuts(sim.PREV_BRSET, None)
    off = off_of(shift)
    tests = {c: sim.make_pool(rng, 30000, sim.PREV_BRSET, off) for c in CAM}
    sev = {c: tests[c].severe.astype(float) for c in CAM}
    den = sum(s.sum() for s in sev.values())
    Ds = np.zeros(T)
    for t in range(T):
        num = 0.0
        for c, tp in tests.items():
            pa = sim.make_pool(rng, n, sim.PREV_BRSET, off)
            aud = Audit(pa, np.arange(pa.N))
            for sign, rule in ((1.0, refit_free), (-1.0, rule_n)):
                pred = np.searchsorted(rule(aud, src), tp.s, side="right")
                num += sign * float((sev[c] * tp.under_share(pred)).sum())
        Ds[t] = num / den
    return float(Ds.mean()), float(Ds.std(ddof=1) / np.sqrt(T)), float(Ds.std(ddof=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["truth", "run"])
    ap.add_argument("shifts", nargs="+", type=float)
    ap.add_argument("--T", type=int, default=400)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--B", type=int, default=1000)
    ap.add_argument("--R_in", type=int, default=10)
    ap.add_argument("--R", type=int, default=200)
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", default="runs/verify-h2-v4-sid")
    a = ap.parse_args()
    out = os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    if a.mode == "truth":
        rows = []
        for s in a.shifts:
            m, se, sd = truth_D(s, a.T, a.seed + 1000)
            rows.append(dict(shift=s, true_D=m, mc_se=se, sd_per_draw=sd, T=a.T))
            print(rows[-1], flush=True)
            pd.DataFrame(rows).to_csv(os.path.join(out, "truth.csv"), index=False)
        return
    s = a.shifts[0]
    src = sim.population_cuts(sim.PREV_BRSET, None)
    rng = np.random.default_rng(a.seed)
    rl = ["shipped", "rule_n", "refit_free"]
    rows, t0 = [], time.time()
    for rep in range(a.reps):
        pools = {c: sim.make_pool(rng, N, sim.PREV_BRSET, off_of(s)) for c, N in CAM.items()}
        pt = {c: G.point_estimate(p, src, a.n, a.R, rng, {}, rl) for c, p in pools.items()}
        nb = {c: G.nested_bootstrap(p, src, a.n, a.B, a.R_in, rng, {}, rl) for c, p in pools.items()}
        r = G.h2_estimate(pt, nb, "refit_free", "rule_n")
        rows.append(dict(shift=s, rep=rep, severe_clusters=int(sum(p.severe.sum() for p in pools.values())), **r))
        if rep % 10 == 9:
            pd.DataFrame(rows).to_csv(os.path.join(out, "h2.csv"), index=False)
            print("rep", rep + 1, round(time.time() - t0), "s", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "h2.csv"), index=False)
    write_meta(out, a.seed, [], dict(args=vars(a), synthetic=True, seconds=time.time() - t0))


if __name__ == "__main__":
    main()

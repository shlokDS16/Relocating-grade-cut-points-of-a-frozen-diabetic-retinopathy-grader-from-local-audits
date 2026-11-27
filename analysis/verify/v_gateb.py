"""Verification item C5-4 (constructed data only): gate (b), a boundary-stratum cell with fewer than 50 severe patients
(maximum ICDR grade >= 3) is 'not powered' and descriptive.
Cases: (1) pure noise (scores independent of grade), (2) BRSET-like replicas of growing size, (3) known harm: the source cuts are
population-optimal, so any audit-estimated cut at 2|3 or 3|4 (refit_free) is truly harmful; detection = percentile interval of
delta L above 0. Reports the gate decision, the interval width and the detection rate by severe-patient count.
    python analysis/verify/v_gateb.py --reps 100 --out runs/verify-gateb"""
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
from v_h1 import statics  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--R", type=int, default=60)
    ap.add_argument("--B", type=int, default=500)
    ap.add_argument("--seed", type=int, default=5)
    ap.add_argument("--out", default="runs/verify-gateb")
    a = ap.parse_args()
    out = os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    src = sim.population_cuts(sim.PREV_BRSET, None)
    big = sim.make_pool(np.random.default_rng(99), 60000, sim.PREV_BRSET, None)
    prior5 = np.bincount(big.y, minlength=5) / big.m
    rows = []
    t0 = time.time()
    for case, N_list in (("noise", [600]), ("replica", [300, 600, 1000, 1500, 2400, 4800]), ("known_harm", [300, 600, 1000, 1500, 2400, 4800])):
        for N in N_list:
            for rep in range(a.reps):
                if case == "noise":
                    pool = sim.make_pool(rng, N, sim.PREV_BRSET, None, mu=np.zeros(5), pat_sd=0.0)  # scores carry no grade information
                else:
                    pool = sim.make_pool(rng, N, sim.PREV_BRSET, None)
                cell = G.run_cell(pool, src, 100 if N > 400 else 100, a.R, rng, statics(pool.s, src, prior5), with_accept=False)
                res = G.summarize(cell, pool, a.B, rng)
                sh = res["shipped"]
                nsev = int(pool.severe.sum())
                for r in ("refit_free", "rule_n"):
                    for k in (1, 3, 4):
                        d = res[r]["L"][:, k - 1] - sh["L"][:, k - 1]
                        lo, hi = G.percentile_ci(d[:, None])
                        rows.append(dict(case=case, N=N, rep=rep, n_severe=nsev, gate_b=G.gate_b(nsev), rule=r, boundary=k, est=d[0], lo=lo[0], hi=hi[0],
                                         width=hi[0] - lo[0], detects_harm=bool(lo[0] > 0), detects_gain=bool(hi[0] < 0)))
            print(case, N, round(time.time() - t0), "s", flush=True)
            pd.DataFrame(rows).to_csv(os.path.join(out, "gateb.csv"), index=False)
    write_meta(out, a.seed, [], dict(args=vars(a), synthetic=True, seconds=time.time() - t0))


if __name__ == "__main__":
    main()

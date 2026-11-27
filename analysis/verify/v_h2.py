"""Verification item C5-3 (constructed data only): H2 sign test on patient-level under-grading of held-out patients with
maximum grade >= 3, BRSET-sized (Canon + Nikon pooled: per-camera audits of n patients, patient differences concatenated).
Scenarios:
  null_exch  refit_free against an independent replicate of refit_free (exchangeable by construction, exact null)
  alt_*      refit_free against rule_n in constructed worlds with moved upper-grade scores
Reports rejection rates at two-sided 0.05 and one-sided 0.025 (greater: refit_free under-grades more), with MC SE and the
severe-patient counts of the constructed pool.
    python analysis/verify/v_h2.py --reps 300 --R 150 --out runs/verify-h2"""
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
from rules import em_offset, qmatch  # noqa: E402
from v_h1 import statics  # noqa: E402

CAM = {"Canon": 4128, "Nikon": 2214}
WORLDS = {  # name -> grade-wise score offsets of the target world relative to the source world
    "null_exch": np.array([2.0, 0, 0, 0, 0]),
    "alt_lowshift": np.array([2.0, 0, 0, 0, 0]),
    "alt_upper_down": np.array([2.0, 0, 0, -1.5, -1.5]),
    "alt_upper_up": np.array([2.0, 0, 0, 1.5, 1.5]),
}


def one_cell(rng, N, off, src, prior5, n, R, with_pool=True):
    pool = sim.make_pool(rng, N, sim.PREV_BRSET, off)
    cell = G.run_cell(pool, src, n, R, rng, statics(pool.s, src, prior5), with_accept=False)
    return cell, pool


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=300)
    ap.add_argument("--R", type=int, default=150)
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", default="runs/verify-h2")
    a = ap.parse_args()
    out = os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    src = sim.population_cuts(sim.PREV_BRSET, None)
    big = sim.make_pool(np.random.default_rng(99), 60000, sim.PREV_BRSET, None)
    prior5 = np.bincount(big.y, minlength=5) / big.m
    rng = np.random.default_rng(a.seed)
    rows = []
    t0 = time.time()
    for name, off in WORLDS.items():
        for rep in range(a.reps):
            pairs_a, pairs_b, nsev = [], [], 0
            for cam, N in CAM.items():
                c1, p1 = one_cell(rng, N, off, src, prior5, a.n, a.R)
                nsev += int(p1.severe.sum())
                if name == "null_exch":
                    # same pool, two independent sets of audit draws: refit_free vs refit_free
                    c2 = G.run_cell(p1, src, a.n, a.R, rng, statics(p1.s, src, prior5), with_accept=False)
                    c1 = dict(c1, avg=dict(c1["avg"], A=c1["avg"]["refit_free"], B=c2["avg"]["refit_free"]))
                    pairs_a.append((c1, p1))
                else:
                    pairs_a.append((c1, p1))
            if name == "null_exch":
                r2 = G.h2_paired(pairs_a, "A", "B", "two-sided")
                r1 = G.h2_paired(pairs_a, "A", "B", "greater")
            else:
                r2 = G.h2_paired(pairs_a, "refit_free", "rule_n", "two-sided")
                r1 = G.h2_paired(pairs_a, "refit_free", "rule_n", "greater")
            rows.append(dict(world=name, rep=rep, severe_patients=nsev, p_two=r2["p"], p_greater=r1["p"], mean_diff=r2["mean_diff"],
                             n_nonzero=r2["n_nonzero"], n_a_worse=r2["n_a_worse"]))
        pd.DataFrame(rows).to_csv(os.path.join(out, "reps.csv"), index=False)
        print(name, round(time.time() - t0), "s", flush=True)
    write_meta(out, a.seed, [], dict(args=vars(a), synthetic=True, seconds=time.time() - t0))


if __name__ == "__main__":
    main()

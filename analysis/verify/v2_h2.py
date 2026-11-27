# Verification script, run at commits up to bf8a479 / 8906626 (before CF-H2, 2f4664d). It reads the H2 p-value that CF-H2 removed (D0015: H2 descriptive);
# to rerun it, check out bf8a479 (git worktree). The saved outputs in runs/verify-h2-v4*/ and runs/verify-v2-*/ come from that code.
"""C7.13 verification, round 2 (constructed data only): H2 as a paired mean difference of image-share severe under-grading with the
nested cluster-bootstrap interval, per-camera audits (n = 100 each), held-out severe clusters of both cameras pooled per draw.
 null   exact null by exchangeability: two independent refit_free audits per draw, evaluated on the same held-out weights
        (aggregation, interval and p-value are the production design.h2_estimate)
 power  refit_free against rule_n through the production point_estimate and nested_bootstrap in a world with moved upper grades
    python analysis/verify/v2_h2.py --reps 200 --reps_power 100 --B 300 --R_in 10 --R 200 --out runs/verify-h2-v2"""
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
from rules import Audit, refit_free  # noqa: E402

CAM = {"Canon": 4128, "Nikon": 2214}


def exch_draws(pool, src, n, m, R, rng):
    """R draws: two independent refit_free audits (disjoint), common held-out weights. Returns unum (R, 2), uden (R,)."""
    ids = np.flatnonzero(m > 0)
    sev = pool.severe.astype(float)
    unum, uden = np.zeros((R, 2)), np.zeros(R)
    for r in range(R):
        pick = rng.choice(ids, 2 * n, replace=False)
        w = m.astype(float).copy()
        w[pick] = 0.0
        for j, aud_ids in enumerate((pick[:n], pick[n:])):
            cuts = refit_free(Audit(pool, aud_ids), src)
            unum[r, j] = (w * sev * pool.under_share(np.searchsorted(cuts, pool.s, side="right"))).sum()
        uden[r] = (w * sev).sum()
    return unum, uden


def null_rep(pools, src, n, B, R_in, R, rng):
    pt, nb = {}, {}
    for cam, pool in pools.items():
        u, d = exch_draws(pool, src, n, np.ones(pool.N), R, rng)
        pt[cam] = dict(rules=["a", "b"], raw=dict(unum=u, uden=d))
        un, ud = np.zeros((B, R_in, 2)), np.zeros((B, R_in))
        for b in range(B):
            while True:
                m = rng.multinomial(pool.N, np.full(pool.N, 1.0 / pool.N)).astype(float)
                if (m > 0).sum() >= 2 * n + 20:
                    break
            un[b], ud[b] = exch_draws(pool, src, n, m, R_in, rng)
        nb[cam] = dict(unum=un, uden=ud)
    return G.h2_estimate(pt, nb, "a", "b")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--reps_power", type=int, default=100)
    ap.add_argument("--B", type=int, default=300)
    ap.add_argument("--R_in", type=int, default=10)
    ap.add_argument("--R", type=int, default=200)
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", default="runs/verify-h2-v2")
    a = ap.parse_args()
    out = os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    src = sim.population_cuts(sim.PREV_BRSET, None)
    rng = np.random.default_rng(a.seed)
    rows, t0 = [], time.time()
    off = np.array([2.0, 0, 0, 0, 0])
    for rep in range(a.reps):
        pools = {c: sim.make_pool(rng, N, sim.PREV_BRSET, off) for c, N in CAM.items()}
        r = null_rep(pools, src, a.n, a.B, a.R_in, a.R, rng)
        rows.append(dict(world="null_exchangeable", rep=rep, severe_clusters=int(sum(p.severe.sum() for p in pools.values())), **r))
        if rep % 20 == 19:
            pd.DataFrame(rows).to_csv(os.path.join(out, "h2.csv"), index=False)
            print("null", rep + 1, round(time.time() - t0), "s", flush=True)
    rl = ["shipped", "rule_n", "refit_free"]
    off_p = np.array([2.0, 0, 0, 1.5, 1.5])
    for rep in range(a.reps_power):
        pools = {c: sim.make_pool(rng, N, sim.PREV_BRSET, off_p) for c, N in CAM.items()}
        pt = {c: G.point_estimate(p, src, a.n, a.R, rng, {}, rl) for c, p in pools.items()}
        nb = {c: G.nested_bootstrap(p, src, a.n, a.B, a.R_in, rng, {}, rl) for c, p in pools.items()}
        r = G.h2_estimate(pt, nb, "refit_free", "rule_n")
        rows.append(dict(world="power_upper_up", rep=rep, severe_clusters=int(sum(p.severe.sum() for p in pools.values())), **r))
        if rep % 20 == 19:
            pd.DataFrame(rows).to_csv(os.path.join(out, "h2.csv"), index=False)
            print("power", rep + 1, round(time.time() - t0), "s", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "h2.csv"), index=False)
    write_meta(out, a.seed, [], dict(args=vars(a), synthetic=True, seconds=time.time() - t0))


if __name__ == "__main__":
    main()

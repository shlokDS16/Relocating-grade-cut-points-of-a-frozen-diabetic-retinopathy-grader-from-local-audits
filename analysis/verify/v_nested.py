"""Coverage of the NESTED patient-cluster bootstrap (design.nested_bootstrap) against the draw-averaged interval of
design.summarize, on constructed data (stratum-sized pools). Same worlds and truths as v_h1.py.
    python analysis/verify/v_nested.py --stratum DeepDRiD --delta 0.49 --reps 150 --B 150 --Rin 8 --out runs/verify-nested/DeepDRiD_d0.49"""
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
from v_h1 import STRATA_SIM, off_of, statics, truth  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stratum", required=True)
    ap.add_argument("--delta", type=float, required=True)
    ap.add_argument("--reps", type=int, default=150)
    ap.add_argument("--R", type=int, default=100)
    ap.add_argument("--B", type=int, default=150)
    ap.add_argument("--Rin", type=int, default=8)
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--T", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    N, prev = STRATA_SIM[a.stratum]
    out = os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    src = sim.population_cuts(prev, None)
    big = sim.make_pool(np.random.default_rng(99), 60000, prev, None)
    prior5 = np.bincount(big.y, minlength=5) / big.m
    tr = truth(prev, a.delta, src, prior5, a.n, a.T, a.seed + 1000)
    tr.to_csv(os.path.join(out, "truth.csv"), index=False)
    rng = np.random.default_rng(a.seed)
    rows = []
    t0 = time.time()
    for rep in range(a.reps):
        pool = sim.make_pool(rng, N, prev, off_of(a.delta))
        st = statics(pool.s, src, prior5)
        cell = G.run_cell(pool, src, a.n, a.R, rng, st, with_accept=False)
        res = G.summarize(cell, pool, a.B, rng)
        nb = G.nested_bootstrap(pool, src, a.n, a.B, a.Rin, rng, st)
        for r in ("rule_n", "refit_free"):
            for k in range(4):
                d = res[r]["L"][:, k] - res["shipped"]["L"][:, k]
                lo0, hi0 = G.percentile_ci(d[:, None])
                x = nb[r][:, k]
                lo1, hi1 = np.quantile(x, 0.025), np.quantile(x, 0.975)
                # shifted: nested replicates re-centred on the pool point estimate (removes the duplicate-copy optimism)
                sh = d[0] - x.mean()
                rows.append((rep, r, k + 1, d[0], lo0[0], hi0[0], lo1, hi1, lo1 + sh, hi1 + sh, (1 + (x >= 0).sum()) / (len(x) + 1),
                             (1 + ((x + sh) >= 0).sum()) / (len(x) + 1)))
    cols = ["rep", "rule", "boundary", "est", "lo_draw", "hi_draw", "lo_nest", "hi_nest", "lo_nest_c", "hi_nest_c", "p_nest", "p_nest_c"]
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv(os.path.join(out, "reps.csv"), index=False)
    cov = []
    for (r, k), g in df.groupby(["rule", "boundary"]):
        t = tr[(tr.rule == r) & (tr.boundary == k)].iloc[0].truth
        cov.append(dict(rule=r, boundary=k, truth=t, mean_est=g.est.mean(), cov_draw=((g.lo_draw <= t) & (g.hi_draw >= t)).mean(),
                        cov_nested=((g.lo_nest <= t) & (g.hi_nest >= t)).mean(), cov_nested_centred=((g.lo_nest_c <= t) & (g.hi_nest_c >= t)).mean(),
                        w_draw=(g.hi_draw - g.lo_draw).mean(), w_nest=(g.hi_nest - g.lo_nest).mean(),
                        rej_draw=(g.p_nest_c * 0 + (g.hi_draw < 0)).mean(), rej_nest=(g.p_nest <= 0.025).mean(), rej_nest_c=(g.p_nest_c <= 0.025).mean()))
    pd.DataFrame(cov).to_csv(os.path.join(out, "coverage.csv"), index=False)
    write_meta(out, a.seed, [], dict(args=vars(a), synthetic=True, seconds=time.time() - t0))
    print(pd.DataFrame(cov).round(3).to_string(index=False))


if __name__ == "__main__":
    main()

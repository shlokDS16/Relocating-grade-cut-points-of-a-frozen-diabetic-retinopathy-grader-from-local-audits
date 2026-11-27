"""Verification item C5-5 / gate (d) (constructed data only): the accept test of rules.accept_flags.
Audit samples are fresh draws from a constructed population; the truth of each proposal is the balanced-error change of the
proposed cut against the shipped cut on a large constructed test population (true delta L < 0 means the proposal helps).
Reported per world, boundary and audit size n (2,000 reps each):
  accept_rate            P(accept)
  false_accept_given_null  P(accept | proposal does not help: true delta L >= 0)  <- gate (d): <= 0.05 + 2 MC SE
  false_accept_near      same, restricted to proposals with 0 <= true delta L < 0.01 (closest to the boundary)
  power                  P(accept | proposal helps by at least 0.02 in balanced error)  <- gate (d): >= 0.8 on the plausible world
    python analysis/verify/v_accept.py --reps 2000 --out runs/verify-accept"""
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
from freeze import write_meta  # noqa: E402
from rules import Audit, accept_flags  # noqa: E402

PREVS = {"BRSET": sim.PREV_BRSET, "mBRSET": sim.PREV_MBRSET}
DELTAS = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0]


def rate(x):
    n = len(x)
    p = float(np.mean(x)) if n else np.nan
    return p, (np.sqrt(p * (1 - p) / n) if n else np.nan), n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--out", default="runs/verify-accept")
    a = ap.parse_args()
    out = os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    rows = []
    t0 = time.time()
    for pname, prev in PREVS.items():
        src = sim.population_cuts(prev, None)
        for d in DELTAS:
            off = np.array([d, 0, 0, 0, 0.0])
            test = sim.make_pool(rng, 30000, prev, off)
            at = Audit(test, np.arange(test.N))
            Ls = at.L_at(src)
            for n in (50, 100, 200):
                acc = {1: [], 2: []}
                dl = {1: [], 2: []}
                for _ in range(a.reps):
                    pa = sim.make_pool(rng, n, prev, off)
                    flags, _, tn = accept_flags(pa, np.arange(pa.N), src, a.alpha)
                    for j, k in enumerate((1, 2)):
                        thr = src.copy()
                        thr[k - 1] = tn[j]
                        acc[k].append(flags[j])
                        dl[k].append(at.L_at(thr)[k - 1] - Ls[k - 1])
                for k in (1, 2):
                    A, DL = np.array(acc[k], bool), np.array(dl[k])
                    ok = np.isfinite(DL)
                    A, DL = A[ok], DL[ok]
                    r_all, se_all, _ = rate(A)
                    r_fa, se_fa, n_fa = rate(A[DL >= 0])
                    r_nr, se_nr, n_nr = rate(A[(DL >= 0) & (DL < 0.01)])
                    r_pw, se_pw, n_pw = rate(A[DL <= -0.02])
                    rows.append(dict(prev=pname, delta=d, n=n, boundary=k, accept_rate=r_all, accept_se=se_all,
                                     n_null=n_fa, false_accept_given_null=r_fa, fa_se=se_fa,
                                     n_near=n_nr, false_accept_near=r_nr, fa_near_se=se_nr,
                                     n_help=n_pw, power=r_pw, power_se=se_pw, mean_dL=float(np.mean(DL))))
            pd.DataFrame(rows).to_csv(os.path.join(out, "accept.csv"), index=False)
            print(pname, d, round(time.time() - t0), "s", flush=True)
    write_meta(out, a.seed, [], dict(args=vars(a), synthetic=True, seconds=time.time() - t0))


if __name__ == "__main__":
    main()

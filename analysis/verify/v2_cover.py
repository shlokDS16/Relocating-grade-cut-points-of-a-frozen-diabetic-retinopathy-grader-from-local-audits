"""C7.13 verification, round 2 (constructed data only): coverage of the ID-disjoint nested cluster-bootstrap interval, and H1 type I
error and power of the nested two-sided p-value, per stratum-sized world (production design: design.point_estimate +
design.nested_bootstrap). A world = (pool size, prevalence, grade-0 score shift delta). Truth = population Delta from fresh audits
of n distinct patients on a 30,000-patient test sample. Outputs runs/verify-v2-cover/<name>/: truth.csv, reps.csv, meta.json.
    python analysis/verify/v2_cover.py --stratum mBRSET --delta 0.61 --reps 200 --B 300 --R_in 10 --R 200 --out runs/verify-v2-cover/x"""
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

# pool sizes: confirmatory pools are about 3x the dev counts of DEV_SLICE.md; Canon is also run down-scaled (size-matched to mBRSET)
STRATA_SIM = {"Canon": (4128, sim.PREV_BRSET), "CanonScaled": (1032, sim.PREV_BRSET), "Nikon": (2214, sim.PREV_BRSET),
              "mBRSET": (951, sim.PREV_MBRSET), "DeepDRiD": (363, sim.PREV_DEEP)}
RULES_V = ["shipped", "rule_n", "rule_t1", "refit_free"]


def off_of(delta):
    return np.array([delta, 0, 0, 0, 0.0])


def truth(prev, delta, src, n, T, seed, rules=RULES_V):
    """Population Delta by rule and boundary: T fresh audits of n patients, evaluated on 30,000 test patients (exact L_k)."""
    rng = np.random.default_rng(seed)
    test = sim.make_pool(rng, 30000, prev, off_of(delta))
    at = Audit(test, np.arange(test.N))
    Lship = at.L_at(src)
    acc = {r: np.zeros((T, 4)) for r in rules if r != "shipped"}
    for t in range(T):
        pa = sim.make_pool(rng, n, prev, off_of(delta))
        cuts = all_rules(pa, np.arange(pa.N), src, {}, rules)
        for r in acc:
            acc[r][t] = at.L_at(cuts[r]) - Lship
    rows = []
    for r, x in acc.items():
        for k in range(4):
            rows.append(dict(rule=r, boundary=k + 1, truth=float(np.nanmean(x[:, k])), truth_mc_se=float(np.nanstd(x[:, k], ddof=1) / np.sqrt(T)), L_ship=float(Lship[k])))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stratum", required=True, choices=list(STRATA_SIM))
    ap.add_argument("--delta", type=float, required=True)
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--B", type=int, default=300)
    ap.add_argument("--R_in", type=int, default=10)
    ap.add_argument("--R", type=int, default=200)
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--T", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    N, prev = STRATA_SIM[a.stratum]
    out = os.path.join(ROOT, a.out) if not os.path.isabs(a.out) else a.out
    os.makedirs(out, exist_ok=True)
    src = sim.population_cuts(prev, None)
    t0 = time.time()
    tr = truth(prev, a.delta, src, a.n, a.T, a.seed + 1000)
    tr.to_csv(os.path.join(out, "truth.csv"), index=False)
    rng = np.random.default_rng(a.seed)
    rows, fbs = [], []
    t1 = time.time()
    jidx = {q: G.STAT.index(q) for q in ("dL1", "dL3", "dL4")}
    for rep in range(a.reps):
        pool = sim.make_pool(rng, N, prev, off_of(a.delta))
        pt = G.point_estimate(pool, src, a.n, a.R, rng, {}, RULES_V)
        nb = G.nested_bootstrap(pool, src, a.n, a.B, a.R_in, rng, {}, RULES_V)
        lo, hi = G.ci(nb["stats"], 0.95)
        fbs.append(G.gate_e(pt["raw"]["fb"])[1])
        for i, r in enumerate(RULES_V):
            if r == "shipped":
                continue
            for q, j in jidx.items():
                rows.append((rep, r, int(q[-1]), pt["est"][i, j], lo[i, j], hi[i, j], G.p_two_sided(nb["stats"][:, i, j])))
        if rep % 25 == 24:
            pd.DataFrame(rows, columns=["rep", "rule", "boundary", "est", "lo", "hi", "p"]).to_csv(os.path.join(out, "reps.csv"), index=False)
    pd.DataFrame(rows, columns=["rep", "rule", "boundary", "est", "lo", "hi", "p"]).to_csv(os.path.join(out, "reps.csv"), index=False)
    write_meta(out, a.seed, [], dict(args=vars(a), synthetic=True, seconds_truth=t1 - t0, seconds_reps=time.time() - t1,
                                     src_cuts=list(map(float, src)), mean_fallback_share=float(np.mean(fbs))))
    print("done", a.stratum, a.delta, round(time.time() - t0), "s")


if __name__ == "__main__":
    main()

"""C7.13 verification, round 2: one full pass at the PRODUCTION constants (R_point = 1,000; B = 1,000 x R_in = 10; all rules; four
budgets) on constructed stratum-sized pools, for cost and memory. Same code path as run_confirm (point_estimate, nested_bootstrap,
result_rows). Output runs/verify-v2-prod/: cost.csv, results.csv (synthetic), meta.json."""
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
from consts import C, rng_for  # noqa: E402
from freeze import write_meta  # noqa: E402
from rules import static_rules  # noqa: E402

SIZES = {"BRSET-Canon": (4128, sim.PREV_BRSET), "BRSET-Nikon": (2214, sim.PREV_BRSET), "mBRSET": (951, sim.PREV_MBRSET), "DeepDRiD": (363, sim.PREV_DEEP)}


def peak_mb():
    try:
        import psutil
        mi = psutil.Process().memory_info()
        return getattr(mi, "peak_wset", mi.rss) / 2**20
    except Exception:
        return float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="runs/verify-v2-prod")
    ap.add_argument("--delta", type=float, default=1.5)
    a = ap.parse_args()
    out = os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    c = C()
    src = sim.population_cuts(sim.PREV_BRSET, None)
    pi_src = np.array([0.49, 0.066, 0.33, 0.036, 0.077])
    rng0 = np.random.default_rng(1)
    rows, cost = [], []
    t0 = time.time()
    for st, (N, prev) in SIZES.items():
        pool = sim.make_pool(rng0, N, prev, np.array([a.delta, 0, 0, 0, 0.0]))
        static = static_rules(pool.s, src, pi_src)
        for n in c["budgets"]:
            if n + 1 >= pool.N:
                continue
            t1 = time.time()
            pt = G.point_estimate(pool, src, n, c["R_point"], rng_for("draw", st, n), static)
            t2 = time.time()
            nb = G.nested_bootstrap(pool, src, n, c["B"], c["R_in"], rng_for("boot", st, n), static)
            t3 = time.time()
            rows += G.result_rows(st, n, pt, nb, {k: G.gate_b(pool, k)[0] for k in (3, 4)})
            cost.append(dict(stratum=st, n=n, clusters=pool.N, seconds_point=t2 - t1, seconds_nested=t3 - t2, seconds_cell=t3 - t1, peak_mb=peak_mb(),
                             fallback_share_01=G.gate_e(pt["raw"]["fb"])[1], resample_redraws=nb["redraws"]))
            pd.DataFrame(cost).to_csv(os.path.join(out, "cost.csv"), index=False)
            print(st, n, round(t3 - t1, 1), "s", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "results.csv"), index=False)
    write_meta(out, c["seed_draw"], [], dict(synthetic=True, constants=c, seconds_total=time.time() - t0))


if __name__ == "__main__":
    main()

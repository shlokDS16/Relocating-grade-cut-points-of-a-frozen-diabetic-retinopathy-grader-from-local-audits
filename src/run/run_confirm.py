from freeze import check_manifest, ROOT, MANIFEST, REQUIRED_GLOBS
check_manifest(ROOT, MANIFEST, REQUIRED_GLOBS)
"""Confirmatory entry point (P3_CONTRACT C3, C7). Line 2 refuses to run unless the freeze manifest is recorded and every
frozen file still has its md5. Constants (R, B, R_in, seeds, grids, gates) come from design_constants.json: no CLI value can
change them. Not run on real data by the lab-engineer. Usage after the freeze:
    python src/run/run_confirm.py --out runs/<id>"""
import argparse
import json
import os
import time

import numpy as np
import pandas as pd

import data as D
import design as G
import metrics as M
from consts import C, rng_for
from freeze import write_meta
from rules import static_rules


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    c = C()
    src, pi_src = D.source_info()                                  # A6: frozen CSV asserted equal to RUN_TABLE
    d, cl_counts = D.assign_strata(D.load_d2())                    # A5 allow-list inside load_d2
    conf, _dev, split_counts = D.split_dev(d)                      # A1 inside
    D.assert_pool_counts(conf)                                     # A9
    ga = D.gate_a_by_stratum(conf)
    pools = D.pools_from(conf)
    rows, pts, nbs, gates = [], {}, {}, {}
    t0 = time.time()
    for st in c["strata"]:
        pool = pools[st]
        static = static_rules(pool.s, src, pi_src)
        gb = {k: G.gate_b(pool, k) for k in c["gate_b_boundaries"]}
        # m6: totals, parts and their differences through the small-cell function (strings pass route_counts untouched)
        restricted = st != "DeepDRiD"
        tot, scored = ga[st][1], ga[st][0]
        routed = M.route_pairs(tot, dict(n_scored=scored, n_unscored=tot - scored)) if restricted else dict(n_scored=str(scored), n_unscored=str(tot - scored))
        g3, g4 = int((pool.ymax >= 3).sum()), int((pool.ymax >= 4).sum())
        routed34 = M.route_pairs(g3, dict(n_ge4=g4, n_ge3_not4=g3 - g4)) if restricted else dict(n_ge4=str(g4), n_ge3_not4=str(g3 - g4))
        assert pool.N == scored, "pool holds the scored clusters only"   # E9 code audit 2026-11-25: n_clusters equals n_scored
        gates[st] = dict(gate_a=G.gate_a(scored, tot), n_clusters=(routed["n_scored"] if restricted else str(pool.N)), n_severe_ge3=(M.small_cell(g3) if restricted else str(g3)),
                         gate_b={str(k): v[0] for k, v in gb.items()}, **routed, **routed34)
        for n in c["budgets"]:
            if n + 1 >= pool.N:
                continue
            pt = G.point_estimate(pool, src, n, c["R_point"], rng_for("draw", st, n), static)
            nb = G.nested_bootstrap(pool, src, n, c["B"], c["R_in"], rng_for("boot", st, n), static)
            rows += G.result_rows(st, n, pt, nb, {k: v[0] for k, v in gb.items()})
            pts[(st, n)], nbs[(st, n)] = pt, nb
            gates[st].setdefault("by_n", {})[str(n)] = dict(
                n_dropped_empty_class_point=[int(x) for x in pt["n_dropped_empty_class"]], n_empty_S_point=pt["n_empty_S"],
                n_dropped_empty_class_nested=[int(x) for x in nb["n_dropped_empty_class"]], n_empty_S_nested=nb["n_empty_S"],
                n_resample_redraws=nb["redraws"], fallback_share_by_boundary=[float(x) for x in pt["raw"]["fb"].mean(0)])
            if n == c["primary_n"]:
                ok_e, share = G.gate_e(pt["raw"]["fb"])
                gates[st].update(gate_e=ok_e, fallback_share_n100_01=share, fallback_share_n100_by_boundary=[float(x) for x in pt['raw']['fb'].mean(0)], n_resample_redraws_n100=nb['redraws'])
            print(st, n, round(time.time() - t0), "s", flush=True)
    out = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    M.safe_to_csv(out, os.path.join(a.out, "results.csv"))
    n1 = c["primary_n"]
    p_by, d_by, ok = {}, {}, {}
    for st in c["strata"]:
        if (st, n1) not in pts:
            p_by[st], d_by[st], ok[st] = 1.0, 0.0, False
            continue
        i = pts[(st, n1)]["rules"].index("rule_n")
        j = G.STAT.index("dL1")
        p_by[st] = G.p_two_sided(nbs[(st, n1)]["stats"][:, i, j])
        d_by[st] = float(pts[(st, n1)]["est"][i, j])
        ok[st] = bool(gates[st]["gate_a"] and gates[st].get("gate_e", False))   # gates applied BEFORE Holm
    dec, passed = G.h1_decide(p_by, d_by, ok)
    res = dict(h1_p_two_sided=p_by, h1_delta_L01=d_by, h1_gate_ok=ok, h1_decision=dec, h1_paper_pass=passed, h2="not estimated (a BRSET stratum has no n = 100 cell)")
    cams = ("BRSET-Canon", "BRSET-Nikon")
    if all((s, n1) in pts for s in cams):                         # PREREG v0.6: H2 is always reported, whatever H1 does; estimate and interval, no p-value
        res["h2"] = G.h2_estimate({s: pts[(s, n1)] for s in cams}, {s: nbs[(s, n1)] for s in cams})
    res.update(G.branch_row(dec, passed))                         # m3: branch id B1, B2, B5a, B5b, B6, B7, N_b, N_h, by code (PREREG 13b, v0.6)
    with open(os.path.join(a.out, "h1_h2.json"), "w") as f:
        json.dump(M.route_counts(res), f, indent=1)
    with open(os.path.join(a.out, "gates.json"), "w") as f:
        json.dump(M.route_counts(dict(gates=gates, clusters=cl_counts, split=split_counts)), f, indent=1)
    record = M.route_counts(dict(per_stratum={s: g.get("by_n", {}) for s, g in gates.items()}, h2=res["h2"] if isinstance(res["h2"], dict) else str(res["h2"])))
    write_meta(a.out, c["seed_draw"], [D.SB / "scores" / f"{D.PARQUET}.parquet", D.SB / "data_restricted" / "scores" / f"{D.PARQUET}.parquet", D.FROZEN_CUTS],
               dict(constants=c, seconds=time.time() - t0, a12_counts=record))     # CF1: dropped-draw counts in the A12 meta.json (1-4 shown as S)


if __name__ == "__main__":
    main()

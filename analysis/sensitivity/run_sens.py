"""Sensitivity S1 / S2 (PREREG s.7, s.12c): the pipeline of src/run/run_confirm.py for ONE other grader run id, imported read-only.
Output: runs/sens-<run_id>-2026-11-25/ (results.csv, h1_h2.json with label "sensitivity" and no adjusted p-value, gates.json,
meta.json with input sha256, source_cuts.csv computed as data.write_frozen_cuts does but written into the run directory).
Constants come from design_constants.json; no value can be changed from the command line in a production run.
Replacements of confirmatory assertions that cannot hold for another grader (each is listed in meta.json "replacements"):
  R1 data.assert_pool_counts (frozen counts of the primary grader, incl. scored clusters) -> structural counts (clusters, images,
     clusters_ge3, clusters_ge4, clusters_ge3_not4: functions of labels, strata and the frozen duplicate files only) must equal
     results/frozen/pool_counts.csv; the score-dependent columns (scored_clusters, unscored_clusters) are compared too and any
     difference is recorded (the gate (a) share is then computed from this grader's own scores, as always).
  R2 results/frozen/source_cuts.csv (A6, primary grader) -> this grader's cuts from its scored.json, asserted equal to
     RUN_TABLE.csv, written to the run directory.
  R3 results/frozen/inputs_sha256.csv covers the primary parquet only (it is still asserted inside data.load_d2) -> sha256 of this
     grader's two score parquets compared with shared/scorebank/BANK_MANIFEST.json, and of scored.json and RUN_TABLE.csv recorded.
Smoke mode (--smoke, output only under runs/sens-smoke/) may shrink R, B, R_in, the strata and the budgets; production never does.
Usage: python analysis/sensitivity/run_sens.py --run-id convnext_tiny__pooled_public__s1 [--out DIR]"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "run"))
from freeze import check_manifest, MANIFEST, REQUIRED_GLOBS, write_meta, sha256_of, md5_of  # noqa: E402

check_manifest(ROOT, MANIFEST, REQUIRED_GLOBS)   # same guard as run_confirm.py: nothing runs unless the freeze is intact

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import data as D  # noqa: E402
import design as G  # noqa: E402
import metrics as M  # noqa: E402
from consts import C, rng_for  # noqa: E402
from rules import static_rules  # noqa: E402

DATE = "2026-11-25"
ALLOWED = ["convnext_tiny__pooled_public__s1", "convnext_tiny__pooled_public__s2", "convnext_tiny__pooled_public__s3",
           "convnext_tiny__pooled_public__s4", "dinov2_vitb14__pooled_public__s0", "effv2s__pooled_public__s0", "retfound__pooled_public__s0"]
STRUCTURAL = ["clusters", "images", "clusters_ge3", "clusters_ge4", "clusters_ge3_not4"]


def assert_pool_counts_structural(conf, path=D.POOL_COUNTS):
    """R1. Returns the list of score-dependent cells that differ from the primary grader's frozen file (recorded, not fatal)."""
    if not Path(path).exists():
        raise SystemExit("A9 STOP: results/frozen/pool_counts.csv is missing")
    now = D.pool_counts_frame(conf).set_index("stratum")
    ref = pd.read_csv(path, dtype=str).set_index("stratum")
    diff = []
    for s in ref.index:
        for c in ref.columns:
            if ref.loc[s, c] == "S":
                continue
            if str(now.loc[s, c]) != ref.loc[s, c]:
                if c in STRUCTURAL:
                    raise SystemExit(f"A9 STOP: {s} {c} differs from the frozen pool_counts.csv (structural column)")
                diff.append(f"{s}:{c}")
    return diff


def assert_grader_hashes(run_id, parquet, sb):
    """R3. Hash both score parquets of this grader against BANK_MANIFEST.json; returns {relpath: sha256}."""
    man = json.loads((Path(sb) / "BANK_MANIFEST.json").read_text())
    if run_id not in man["runs"]:
        raise SystemExit(f"R3 STOP: {run_id} is not in BANK_MANIFEST.json (a run id absent at freeze step 1 is dropped, never added)")
    out = {}
    for rel in (f"scores/{parquet}.parquet", f"data_restricted/scores/{parquet}.parquet"):
        h = sha256_of(Path(sb) / rel)
        if man["files"].get(rel) != h:
            raise SystemExit(f"R3 STOP: {rel} differs from BANK_MANIFEST.json")
        out[rel] = h
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--strata", nargs="*", default=None)
    ap.add_argument("--R-point", type=int, default=None)
    ap.add_argument("--B", type=int, default=None)
    ap.add_argument("--R-in", type=int, default=None)
    a = ap.parse_args()
    run_id = a.run_id
    if run_id not in ALLOWED:
        raise SystemExit(f"STOP: {run_id} is not an S1 / S2 run id of PREREG s.7")
    out = Path(a.out) if a.out else ROOT / "runs" / f"sens-{run_id}-{DATE}"
    c = dict(C())
    if a.smoke:
        if "sens-smoke" not in out.as_posix():
            raise SystemExit("STOP: smoke output must be under runs/sens-smoke/")
        c["R_point"], c["B"], c["R_in"] = a.R_point or 20, a.B or 30, a.R_in or 3
        c["strata"] = a.strata or ["BRSET-Canon"]
        c["budgets"] = [100]
    elif any(x is not None for x in (a.strata, a.R_point, a.B, a.R_in)):
        raise SystemExit("STOP: production runs take the frozen constants only")
    sb = D.SB
    parquet = run_id.rsplit("__s", 1)[0]
    out.mkdir(parents=True, exist_ok=True)
    grader_hashes = assert_grader_hashes(run_id, parquet, sb)                                   # R3
    cuts_path = out / "source_cuts.csv"
    D.write_frozen_cuts(run_id, sb, cuts_path)                                                  # R2 (A6 against RUN_TABLE inside)
    src, pi_src = D.source_info(run_id, sb, cuts_path)
    d, cl_counts = D.assign_strata(D.load_d2(run_id, sb, parquet))                              # A5 and frozen-input hashes inside load_d2
    conf, _dev, split_counts = D.split_dev(d)                                                   # A1
    pc_diff = assert_pool_counts_structural(conf)                                               # R1
    ga = D.gate_a_by_stratum(conf)
    pools = D.pools_from(conf)
    rows, pts, nbs, gates = [], {}, {}, {}
    t0 = time.time()
    for st in c["strata"]:
        pool = pools[st]
        static = static_rules(pool.s, src, pi_src)
        gb = {k: G.gate_b(pool, k) for k in c["gate_b_boundaries"]}
        restricted = st != "DeepDRiD"
        tot, scored = ga[st][1], ga[st][0]
        routed = M.route_pairs(tot, dict(n_scored=scored, n_unscored=tot - scored)) if restricted else dict(n_scored=str(scored), n_unscored=str(tot - scored))
        g3, g4 = int((pool.ymax >= 3).sum()), int((pool.ymax >= 4).sum())
        routed34 = M.route_pairs(g3, dict(n_ge4=g4, n_ge3_not4=g3 - g4)) if restricted else dict(n_ge4=str(g4), n_ge3_not4=str(g3 - g4))
        assert pool.N == scored, "pool holds the scored clusters only"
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
    res_df = pd.DataFrame(rows)
    M.safe_to_csv(res_df, str(out / "results.csv"))
    n1 = c["primary_n"]
    d_by, ok = {}, {}
    for st in c["strata"]:
        if (st, n1) not in pts:
            d_by[st], ok[st] = float("nan"), False
            continue
        i = pts[(st, n1)]["rules"].index("rule_n")
        d_by[st] = float(pts[(st, n1)]["est"][i, G.STAT.index("dL1")])
        ok[st] = bool(gates[st]["gate_a"] and gates[st].get("gate_e", False))
    summ = dict(label="sensitivity", run_id=run_id, note="no adjusted p-values (PREREG s.7); unadjusted p_two of the primary contrast is in results.csv only",
                h1_delta_L01=d_by, h1_gate_ok=ok, h2="not estimated (a BRSET stratum has no n = 100 cell)")
    cams = ("BRSET-Canon", "BRSET-Nikon")
    if all((s, n1) in pts for s in cams):
        summ["h2"] = G.h2_estimate({s: pts[(s, n1)] for s in cams}, {s: nbs[(s, n1)] for s in cams})
    (out / "h1_h2.json").write_text(json.dumps(M.route_counts(summ), indent=1))
    (out / "gates.json").write_text(json.dumps(M.route_counts(dict(gates=gates, clusters=cl_counts, split=split_counts)), indent=1))
    record = M.route_counts(dict(per_stratum={s: g.get("by_n", {}) for s, g in gates.items()}, h2=summ["h2"] if isinstance(summ["h2"], dict) else str(summ["h2"])))
    inputs = [Path(sb) / rel for rel in grader_hashes] + [Path(sb) / "runs" / "RUN_TABLE.csv", Path(sb) / "runs" / run_id / "scored.json", cuts_path]
    replacements = ["R1 assert_pool_counts -> structural columns must equal results/frozen/pool_counts.csv; score-dependent cells compared and recorded",
                    "R2 results/frozen/source_cuts.csv -> this grader's cuts from scored.json asserted equal to RUN_TABLE.csv, written to the run directory",
                    "R3 results/frozen/inputs_sha256.csv (primary parquet; still asserted in load_d2) -> this grader's parquets compared with BANK_MANIFEST.json"]
    write_meta(out, c["seed_draw"], inputs, dict(label="sensitivity", sens_run_id=run_id, smoke=bool(a.smoke), freeze_manifest_md5=md5_of(MANIFEST), constants=c,
                                                 seconds=time.time() - t0, replacements=replacements, pool_counts_score_dependent_differences=pc_diff,
                                                 a12_counts=record))


if __name__ == "__main__":
    main()

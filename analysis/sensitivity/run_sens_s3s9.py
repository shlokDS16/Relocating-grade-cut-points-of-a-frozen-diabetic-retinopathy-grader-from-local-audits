"""Sensitivity items S3a, S4, S5, S6, S7 of PREREG s.7 (D0019), primary grader convnext_tiny s0, n = 100 only, frozen constants
(R_point 1,000 except S6, B 1,000, R_in 10), frozen seeds and common random numbers with runs/confirm-2026-11-25. check_manifest runs first.
Every item runs the confirmatory path ONCE with the variant OFF and compares its rows with runs/confirm-2026-11-25/results.csv
(max abs diff must be 0; parity.json), then runs the variant. Output: runs/sens-<item>-2026-11-25/ (results.csv, h1_h2.json label
"sensitivity", gates.json, parity.json, meta.json). No p-value is used or adjusted; unadjusted p_two columns of the primary contrast stay
in results.csv only, as in the S1/S2 runs. Credentialed rows stay in memory; counts 1-10 are routed to S.
Usage: python analysis/sensitivity/run_sens_s3s9.py --item s6|s7|s5|s4|s3a"""
import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "run"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from freeze import check_manifest, MANIFEST, REQUIRED_GLOBS, write_meta, md5_of  # noqa: E402

check_manifest(ROOT, MANIFEST, REQUIRED_GLOBS)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import data as D  # noqa: E402
import design as G  # noqa: E402
import metrics as M  # noqa: E402
import sens_variants as V  # noqa: E402
from consts import C, rng_for  # noqa: E402
from rules import RULES, static_rules  # noqa: E402

DATE = "2026-11-25"
CONFIRM = ROOT / "runs" / "confirm-2026-11-25"
CAMS = ("BRSET-Canon", "BRSET-Nikon")
VALCOLS = ["est", "mc_se", "lo", "hi", "lo90", "hi90", "p_two"]
RULES3 = ["shipped", "rule_n", "refit_free"]
RULES2 = ["shipped", "rule_n"]


def load_pools():
    src, pi_src = D.source_info()
    d, cl_counts = D.assign_strata(D.load_d2())
    conf, _dev, split_counts = D.split_dev(d)
    D.assert_pool_counts(conf)
    ga = D.gate_a_by_stratum(conf)
    return src, pi_src, D.pools_from(conf), ga, cl_counts, split_counts


def cell(pool, src, st, n, rules, rng_p, rng_b, Rp, patch=None, nb=None, static=None):
    """Point estimate (+ nested bootstrap unless given) of one (stratum, n) cell."""
    with V.patched(patch):
        pt = G.point_estimate(pool, src, n, Rp, rng_p, static if static is not None else {}, rules)
        if nb is None:
            nb = G.nested_bootstrap(pool, src, n, C()["B"], C()["R_in"], rng_b, static if static is not None else {}, rules)
    return pt, nb


def rows_of(st, n, pt, nb, pool):
    gb = {k: G.gate_b(pool, k)[0] for k in C()["gate_b_boundaries"]}
    return G.result_rows(st, n, pt, nb, gb)


def parity(rows, label):
    """Compare result rows with runs/confirm-2026-11-25/results.csv on (stratum, n, rule, quantity). Returns dict with max abs diff."""
    cf = pd.read_csv(CONFIRM / "results.csv", float_precision="round_trip")
    cur = pd.DataFrame(rows)
    key = ["stratum", "n", "rule", "quantity"]
    mg = cur.merge(cf, on=key, how="left", suffixes=("", "_c"))
    mx, miss, worst = 0.0, 0, None
    for c in VALCOLS:
        if c not in cur:
            continue
        a, b = mg[c].astype(float).values, mg[c + "_c"].astype(float).values
        both_nan = np.isnan(a) & np.isnan(b)
        if (np.isnan(a) != np.isnan(b)).any():
            miss += int((np.isnan(a) != np.isnan(b)).sum())
        diff = np.abs(a - b)[~(np.isnan(a) | np.isnan(b)) & ~both_nan]
        if len(diff):
            if float(diff.max()) > mx:
                ok_ = ~(np.isnan(a) | np.isnan(b)) & ~both_nan
                j = np.flatnonzero(ok_)[int(np.argmax(np.abs(a - b)[ok_]))]
                worst = dict(column=c, **{k: str(mg.iloc[j][k]) for k in key}, value=float(a[j]), confirm=float(b[j]))
            mx = max(mx, float(diff.max()))
    return dict(label=label, rows_compared=int(len(cur)), rows_not_in_confirm=int(mg["est_c"].isna().sum() - cur["est"].isna().sum()),
                nan_mismatches=miss, max_abs_diff=mx, worst_row=worst, parity_ok=bool(mx == 0.0 and miss == 0))


def h2_equal_confirm(h2):
    ref = json.loads((CONFIRM / "h1_h2.json").read_text())["h2"]
    return {k: abs(float(h2[k]) - float(ref[k])) for k in ("est", "mc_se", "lo", "hi")}


def gate_record(pt, nb):
    return dict(fallback_share_by_boundary=[float(x) for x in pt["raw"]["fb"].mean(0)], n_dropped_empty_class_point=[int(x) for x in pt["n_dropped_empty_class"]],
                n_empty_S_point=pt["n_empty_S"], n_dropped_empty_class_nested=[int(x) for x in nb["n_dropped_empty_class"]], n_empty_S_nested=nb["n_empty_S"],
                n_resample_redraws=nb["redraws"])


def dl1(pt, rule="rule_n"):
    return float(pt["est"][pt["rules"].index(rule), G.STAT.index("dL1")])


def write_out(out, item, rows, h1h2, gates, par, extra, t0, inputs):
    out.mkdir(parents=True, exist_ok=True)
    M.safe_to_csv(pd.DataFrame(rows), str(out / "results.csv"))
    (out / "h1_h2.json").write_text(json.dumps(M.route_counts(h1h2), indent=1))
    (out / "gates.json").write_text(json.dumps(M.route_counts(gates), indent=1))
    (out / "parity.json").write_text(json.dumps(par, indent=1))
    write_meta(out, C()["seed_draw"], inputs, dict(label="sensitivity", item=item, freeze_manifest_md5=md5_of(MANIFEST), constants=dict(C()), seconds=time.time() - t0,
                                                 **extra))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--item", required=True, choices=["s6", "s7", "s5", "s4", "s3a"])
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    c = C()
    n = c["primary_n"]
    out = Path(a.out) if a.out else ROOT / "runs" / f"sens-{a.item}-{DATE}"
    t0 = time.time()
    src, pi_src, pools, ga, cl_counts, split_counts = load_pools()
    stat = {st: static_rules(pools[st].s, src, pi_src) for st in c['strata']}   # label-free comparators, needed only by the full-rule parity run
    inputs = [D.SB / "scores" / f"{D.PARQUET}.parquet", D.SB / "data_restricted" / "scores" / f"{D.PARQUET}.parquet", D.FROZEN_CUTS]
    rows, par, gates, h1h2 = [], {}, {}, dict(label="sensitivity", note="no adjusted p-values (PREREG s.7)")
    item = a.item

    if item == "s6":
        # R_point = 3,000; the nested bootstrap does not use R_point, so it is run once (same seeds) and shared by the R = 1,000 parity run
        pts1, pts3, nbs = {}, {}, {}
        for st in CAMS:
            pool = pools[st]
            pt1, nb = cell(pool, src, st, n, RULES, rng_for("draw", st, n), rng_for("boot", st, n), 1000, static=stat[st])
            pt3, _ = cell(pool, src, st, n, RULES, rng_for("draw", st, n), None, 3000, nb=nb, static=stat[st])
            pts1[st], pts3[st], nbs[st] = pt1, pt3, nb
            rows += rows_of(st, n, pt3, nb, pool)
            par[f"R1000_off_{st}"] = parity(rows_of(st, n, pt1, nb, pool), f"S6 off R=1000 {st}")
            # the first 1,000 draws of the 3,000 equal the 1,000-draw run (same generator stream)
            S3 = G.to_stats(pt3["raw"])[:1000]
            par[f"first1000_{st}"] = dict(max_abs_diff=float(np.nanmax(np.abs(np.nanmean(S3, axis=0) - pt1["est"]))), identical_raw=bool(
                np.array_equal(pt3["raw"]["raw"][:1000], pt1["raw"]["raw"], equal_nan=True)))
            gates[st] = gate_record(pt3, nb)
            print("s6", st, round(time.time() - t0), "s", flush=True)
        h2_1 = G.h2_estimate(pts1, nbs)
        par["h2_R1000_vs_confirm_absdiff"] = h2_equal_confirm(h2_1)
        est3, mc3 = V.h2_point(pts3)
        h2_3 = dict(est=est3, mc_se=mc3, lo=h2_1["lo"], hi=h2_1["hi"], B=h2_1["B"], note="point from R_point = 3,000; interval is the unchanged nested interval of the confirmatory run (the nested bootstrap does not use R_point)")
        h1h2.update(R_point=3000, h1_delta_L01={st: dl1(pts3[st]) for st in CAMS}, h1_delta_L01_R1000={st: dl1(pts1[st]) for st in CAMS},
                    h1_mc_se_R3000={st: float(pts3[st]["mc_se"][pts3[st]["rules"].index("rule_n"), 0]) for st in CAMS},
                    h2=h2_3, h2_R1000=h2_1)
        par["ok"] = all(v.get("parity_ok", True) for k, v in par.items() if k.startswith("R1000_off")) and all(v["identical_raw"] for k, v in par.items() if k.startswith("first1000"))

    elif item in ("s4", "s3a"):
        strata = c["strata"]
        pts_off, pts_v = {}, {}
        for st in strata:
            pool = pools[st]
            pt0, nb0 = cell(pool, src, st, n, RULES, rng_for("draw", st, n), rng_for("boot", st, n), c["R_point"], static=stat[st])
            par[f"off_{st}"] = parity(rows_of(st, n, pt0, nb0, pool), f"{item} off {st}")
            if item == "s4":
                pt1, nb1 = cell(pool, src, st, n, RULES2, rng_for("draw", st, n), rng_for("boot", st, n), c["R_point"], patch="s4")
                pool_v = pool
            else:
                pool_v = V.image_weight_pool(pool)
                pt1, nb1 = cell(pool_v, src, st, n, RULES2, rng_for("draw", st, n), rng_for("boot", st, n), c["R_point"])
            rows += rows_of(st, n, pt1, nb1, pool_v)
            gates[st] = dict(variant=gate_record(pt1, nb1), primary=gate_record(pt0, nb0))
            pts_off[st], pts_v[st] = pt0, pt1
            print(item, st, round(time.time() - t0), "s", flush=True)
        h1h2.update(h1_delta_L01={st: dl1(pts_v[st]) for st in strata}, h1_delta_L01_primary={st: dl1(pts_off[st]) for st in strata},
                    fallback_share_01={st: float(pts_v[st]["raw"]["fb"][:, 0].mean()) for st in strata},
                    fallback_share_01_primary={st: float(pts_off[st]["raw"]["fb"][:, 0].mean()) for st in strata})
        par["ok"] = all(v["parity_ok"] for v in par.values() if isinstance(v, dict))

    elif item == "s5":
        pts0, nbs0, pts1, nbs1 = {}, {}, {}, {}
        for st in CAMS:
            pool = pools[st]
            pt0, nb0 = cell(pool, src, st, n, RULES, rng_for("draw", st, n), rng_for("boot", st, n), c["R_point"], static=stat[st])
            par[f"off_{st}"] = parity(rows_of(st, n, pt0, nb0, pool), f"S5 off {st}")
            pt1, nb1 = cell(pool, src, st, n, RULES3, rng_for("draw", st, n), rng_for("boot", st, n), c["R_point"], patch="s5")
            rows += rows_of(st, n, pt1, nb1, pool)
            pts0[st], nbs0[st], pts1[st], nbs1[st] = pt0, nb0, pt1, nb1
            gates[st] = dict(variant=gate_record(pt1, nb1))
            print("s5", st, round(time.time() - t0), "s", flush=True)
        h2_0 = G.h2_estimate(pts0, nbs0)
        par["h2_off_vs_confirm_absdiff"] = h2_equal_confirm(h2_0)
        h2_1 = G.h2_estimate(pts1, nbs1)
        h1h2.update(h2=h2_1, h2_primary_definition=h2_0, h1_delta_L01={st: dl1(pts1[st]) for st in CAMS})
        par["ok"] = all(v["parity_ok"] for k, v in par.items() if k.startswith("off_")) and max(par["h2_off_vs_confirm_absdiff"].values()) == 0.0
        # a stricter definition counts a subset of the images of the primary one: report the held-out under-grading share beside it
        par["dL1_unchanged_by_s5"] = float(max(abs(dl1(pts1[s]) - dl1(pts0[s])) for s in CAMS))

    elif item == "s7":
        rules = RULES3
        cases = {"BRSET-Canon": "BRSET-Nikon", "BRSET-Nikon": "BRSET-Canon"}      # evaluation camera -> audit camera
        # parity of the generalised code: same pool, audit excluded, point estimate equals the confirmatory rows (Canon)
        st0 = "BRSET-Canon"
        ptp = V.point_estimate_x(pools[st0], pools[st0], src, n, c["R_point"], rng_for("draw", st0, n), {}, rules, exclude_audit=True)
        cf = pd.read_csv(CONFIRM / "results.csv", float_precision="round_trip")
        ref = cf[(cf.stratum == st0) & (cf.n == n) & (cf.rule == "rule_n") & (cf.quantity == "dL1")].est.iloc[0]
        par["same_pool_point_dL1_absdiff_vs_confirm"] = float(abs(ptp["est"][1, 0] - ref))
        par["ok"] = par["same_pool_point_dL1_absdiff_vs_confirm"] == 0.0
        pts, nbs = {}, {}
        for ev, au in cases.items():
            lab = f"{ev}<-{au}"
            pE, pA = pools[ev], pools[au]
            rp, rb = rng_for("draw", "S7:" + lab, n), rng_for("boot", "S7:" + lab, n)
            pt = V.point_estimate_x(pE, pA, src, n, c["R_point"], rp, {}, rules)
            nb = V.nested_bootstrap_x(pE, pA, src, n, c["B"], c["R_in"], rb, {}, rules)
            gb = {k: G.gate_b(pE, k)[0] for k in c["gate_b_boundaries"]}
            rows += G.result_rows(lab, n, pt, nb, gb)
            pts[lab], nbs[lab] = pt, nb
            gates[lab] = gate_record(pt, nb)
            print("s7", lab, round(time.time() - t0), "s", flush=True)
        h1h2.update(h1_delta_L01={k: dl1(v) for k, v in pts.items()}, audit_camera_of="evaluation <- audit",
                    fallback_share_01={k: float(v["raw"]["fb"][:, 0].mean()) for k, v in pts.items()})

    write_out(out, item, rows, h1h2, gates, par, dict(a12_note="counts 1-10 routed to S"), t0, inputs)
    print(item, "done", round(time.time() - t0), "s; parity ok:", par.get("ok"), flush=True)


if __name__ == "__main__":
    main()

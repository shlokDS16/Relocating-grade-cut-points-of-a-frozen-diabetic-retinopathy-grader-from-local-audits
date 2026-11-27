"""validate_dev: the production pipeline (C7 version) on the 25 % DEV SLICE ONLY of cnx_t D2 seed 0 (P3_CONTRACT C5 item 6).
The only run of this pipeline on real data before the freeze. Aggregates only; counts of 1-10 are written 'S' (OI-017); nothing
row-level is printed or written. Every array is asserted to contain dev patients only (no confirmatory patient enters any metric).
    python tests/validate_dev.py --R 300 --B 200 --R_in 5 --out runs/verify-dev-v2
Outputs runs/verify-dev-v2/: dev_reference.csv, dev_match.csv, dev_counts.csv, cluster_counts.json, meta.json."""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src", "run"))
import data as D  # noqa: E402
import design as G  # noqa: E402
import metrics as M  # noqa: E402
from consts import rng_for  # noqa: E402
from freeze import write_meta  # noqa: E402
from rules import static_rules  # noqa: E402

# Pilot values the production pipeline can reproduce (research/pilots/P01_B1.md section 1, table column (i)) and DEV_SLICE.md counts.
PILOT_SRC = {"deepdrid": (0.756, 0.566), "brset": (0.122, 0.145), "mbrset": (0.624, 0.692)}
def _dev_counts(path=os.path.join(ROOT, "runs", "pilot_P2", "dev_slice_counts_v0.csv")):
    """DEV_SLICE.md reference counts, read at run time from the local pilot CSV (not deposited, OI-017 PRE-5e), so that no exact
    BRSET or mBRSET dev count is kept in code. Same values as the literals this file held before PRE-5e."""
    import csv
    out = {}
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["slice"] == "dev" and r["set"] in ("deepdrid", "brset", "mbrset"):
                out[r["set"]] = (int(r["n_patients"]), int(r["n_images"]), [r[f"img_g{k}"] for k in range(5)])
    return out


DEV_COUNTS = _dev_counts()


def pilot_youden(s, pos, w):
    """Pilot arithmetic (src/pilots/p03_youden.py): image-level weight 1/(images of the patient), argmax J, no tie rule."""
    o = np.argsort(s)
    s, pos, w = s[o], pos[o], w[o]
    P, N = (w * pos).sum(), (w * ~pos).sum()
    if P == 0 or N == 0:
        return np.nan
    cp, cn = np.cumsum(w * pos), np.cumsum(w * ~pos)
    J = (P - cp) / P + cn / N - 1
    i = int(np.argmax(J[:-1]))
    return (s[i] + s[i + 1]) / 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=300)
    ap.add_argument("--B", type=int, default=200)
    ap.add_argument("--R_in", type=int, default=5)
    ap.add_argument("--out", default="runs/verify-dev-v3")
    a = ap.parse_args()
    out = os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    src, pi_src = D.source_info()
    d, cl_counts = D.assign_strata(D.load_d2())
    conf, dev, split_counts = D.split_dev(d)
    dev_pat = d[d.dev]                       # patient-level dev slice (what DEV_SLICE.md counts)
    pools = D.pools_from(dev, kind="dev")
    # leakage assertions: every dev-pool cluster is all-dev; no confirmatory cluster is in a dev pool
    assert dev.cluster_all_dev.all() and not conf.cluster.isin(dev.cluster).any()
    for st, p in pools.items():
        members = d[d.cluster.isin(p.pid)]
        assert members.dev.all(), f"non-dev patient in dev pool {st}"
    json.dump(M.route_counts(dict(clusters=cl_counts, split=split_counts)), open(os.path.join(out, "cluster_counts.json"), "w"), indent=1)
    print("cluster counts (small-cell routed):", M.route_counts(dict(clusters=cl_counts, split=split_counts)))

    cnt_rows, match = [], []
    for ds, (np_, ni_, gr_) in DEV_COUNTS.items():
        g = dev_pat[dev_pat.dataset == ds]
        npat = g.groupby("patient_id").ngroups
        gc = [int((g.icdr_grade == k).sum()) for k in range(5)]
        sup = M.suppress_cells({str(k): v for k, v in enumerate(gc)}, total=len(g))
        cnt_rows.append(dict(dataset=ds, patients=M.small_cell(npat), images=len(g), **{f"g{k}": sup[str(k)] for k in range(5)}))
        ok = (npat == np_ and len(g) == ni_ and [str(v) for v in gc] == gr_)
        match.append(dict(item=f"dev counts {ds} (DEV_SLICE.md)", mine=f"{npat}/{len(g)}/" + "/".join(sup[str(k)] for k in range(5)),
                          pilot=f"{np_}/{ni_}/" + "/".join(gr_), match="yes" if ok else "NO"))
    n_cross = cl_counts["n_brset_patients_both_cameras"]
    match.append(dict(item="BRSET patients under both cameras, full external set (data audit F-D1)", mine=M.small_cell(n_cross), pilot="S (data-steward audit; 1-10 written S, OI-017)", match="yes" if 1 <= n_cross < M.SMALL_CELL_THR else "NO"))   # in-band check: the audited value is a small cell (OI-017), so no literal is kept in code
    for ds, (q0, e0) in PILOT_SRC.items():
        g = dev_pat[(dev_pat.dataset == ds) & dev_pat.score.notna()]
        pr = M.grade(g.score.values, src)
        q, e = M.qwk(g.icdr_grade.values, pr), float((pr == g.icdr_grade.values).mean())
        match.append(dict(item=f"source-cut QWK / exact agreement {ds} (P01_B1.md s.1 col i)", mine=f"{q:.3f} / {e:.3f}", pilot=f"{q0:.3f} / {e0:.3f}",
                          match="yes" if abs(q - q0) < 0.0015 and abs(e - e0) < 0.0015 else "NO"))
    pil = pd.read_csv(os.path.join(ROOT, "runs", "pilot_P2", "p03_youden_v0.csv"))
    pil = pil[pil.kind == "youden_cut"].set_index(["site", "boundary"])
    for site in ("brset_canon", "brset_nikon", "mbrset"):
        if site.startswith("brset"):
            cam = "Canon" if site.endswith("canon") else "NIKON"
            g = dev_pat[(dev_pat.dataset == "brset") & dev_pat.camera.astype(str).str.contains(cam, case=False)]
        else:
            g = dev_pat[dev_pat.dataset == "mbrset"]
        g = g[g.score.notna()]
        codes, _ = pd.factorize(g.patient_id)
        w = 1.0 / np.bincount(codes)[codes]
        for k in range(1, 5):
            mine = pilot_youden(g.score.values, (g.icdr_grade.values >= k), w)
            p0 = float(pil.loc[(site, f"{k-1}|{k}"), "cut"])
            match.append(dict(item=f"pilot-arithmetic Youden cut {site} {k-1}|{k} (p03_youden_v0.csv)", mine=f"{mine:.3f}", pilot=f"{p0:.3f}", match="yes" if abs(mine - p0) < 0.002 else "NO"))

    ref_rows, dev_counts, cam_pt, cam_nb = [], [], {}, {}
    t0 = time.time()
    for st, pool in pools.items():
        static = static_rules(pool.s, src, pi_src)
        for n in (100, 50, 25):
            if n > 0.5 * pool.N or (n < 100 and st != "DeepDRiD"):   # nested resamples keep about 63 % distinct clusters
                continue
            pt = G.point_estimate(pool, src, n, a.R, rng_for("draw", st, n), static)
            nb = G.nested_bootstrap(pool, src, n, a.B, a.R_in, rng_for("boot", st, n), static)
            ok_e, share = G.gate_e(pt["raw"]["fb"])
            dev_counts.append(M.route_counts(dict(
                stratum=st, n_budget=n, n_dropped_empty_class_point=[int(x) for x in pt["n_dropped_empty_class"]], n_empty_S_point=pt["n_empty_S"],
                n_dropped_empty_class_nested=[int(x) for x in nb["n_dropped_empty_class"]], n_empty_S_nested=nb["n_empty_S"], n_resample_redraws=nb["redraws"],
                fallback_share_by_boundary=[round(float(x), 4) for x in pt["raw"]["fb"].mean(0)])))
            if n == 100 and st.startswith("BRSET"):
                cam_pt[st], cam_nb[st] = pt, nb
            rows = G.result_rows(st, n, pt, nb, {k: G.gate_b(pool, k)[0] for k in (3, 4)})
            for r in rows:
                r.update(clusters=M.small_cell(pool.N), severe_clusters=M.small_cell(int((pool.ymax >= 3).sum())), gate_e=ok_e, fallback_share=share)
            ref_rows += rows
            print(st, n, round(time.time() - t0), "s", flush=True)
    if len(cam_pt) == 2:                      # H2 empty-S_r counts on the dev BRSET pools (counts only; D itself is not written)
        h = G.h2_estimate(cam_pt, cam_nb)
        dev_counts.append(M.route_counts(dict(stratum="BRSET (both cameras, H2)", n_budget=100, n_empty_S_point=h["n_empty_S_point"], n_empty_S_nested=h["n_empty_S_nested"])))
    json.dump(dev_counts, open(os.path.join(out, "dropped_draw_counts.json"), "w"), indent=1)
    print("dropped-draw counts (S = 1-10):", json.dumps(dev_counts)[:1500])
    ref = pd.DataFrame(ref_rows)
    M.safe_to_csv(ref, os.path.join(out, "dev_reference.csv"))
    pd.DataFrame(match).to_csv(os.path.join(out, "dev_match.csv"), index=False)
    pd.DataFrame(cnt_rows).to_csv(os.path.join(out, "dev_counts.csv"), index=False)
    write_meta(out, 0, [D.SB / "scores" / f"{D.PARQUET}.parquet", D.SB / "data_restricted" / "scores" / f"{D.PARQUET}.parquet", D.FROZEN_CUTS],
               dict(args=vars(a), slice="dev only", seconds=time.time() - t0, aggregates_only=True, a12_counts=dev_counts))
    with pd.option_context("display.width", 250, "display.max_colwidth", 70):
        print(pd.DataFrame(match).to_string(index=False))
        sel = ref[(ref.rule.isin(["rule_n", "refit_free"])) & (ref.quantity.isin(["dL1", "dL3", "dL4"]))]
        print(sel[["stratum", "n", "rule", "quantity", "est", "lo", "hi", "gate_b"]].round(4).to_string(index=False))
        print(ref[(ref.quantity.isin(["chg01", "chg_any"])) & (ref.rule == "rule_n")][["stratum", "n", "quantity", "est", "lo", "hi"]].round(1).to_string(index=False))


if __name__ == "__main__":
    main()

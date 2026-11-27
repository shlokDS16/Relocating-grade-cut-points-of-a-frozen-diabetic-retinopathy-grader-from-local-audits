"""D2 rows, strata, duplicate clusters and the dev-slice exclusion for the P3 confirmatory pipeline (P3_CONTRACT C1, C7.9, C7.10).
Restricted rows (BRSET, mBRSET) stay in memory; nothing row-level is printed or written; counts are routed through
metrics.small_cell by the callers."""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from consts import C

HERE = Path(__file__).resolve()
ROOT = HERE.parents[2]
SB = HERE.parents[3] / "shared" / "scorebank"
RUN_ID = C()["run_id"]
PARQUET = "convnext_tiny__pooled_public"
STRATA = C()["strata"]
FROZEN_CUTS = ROOT / "results" / "frozen" / "source_cuts.csv"
TARGETS = ("deepdrid", "brset", "mbrset")


def dev_flag(dataset, pid):
    """Dev slice rule (research/pilots/DEV_SLICE.md:2), identical to src/pilots/common.py:dev_flag."""
    return int(hashlib.sha256(f"{dataset}|{pid}".encode()).hexdigest()[:8], 16) % 4 == 0


class DevSliceError(SystemExit):
    """Raised (and stops the run) when a dev patient is found in a confirmatory array."""


def assert_no_dev(df, label="confirmatory"):
    bad = [dev_flag(d, p) for d, p in zip(df["dataset"], df["patient_id"])]
    if any(bad):
        raise DevSliceError(f"STOP: {int(sum(bad))} dev-slice image rows in the {label} array (dev patients must be excluded)")
    return True


def assert_columns(cols):
    """A5: only allow-listed columns are read; no SDRG or other scheme column; nothing outside the three D2 targets."""
    allowed = set(C()["allowed_columns"])
    extra = [c for c in cols if c not in allowed]
    if extra:
        raise SystemExit(f"A5 STOP: column(s) outside the allow-list requested: {extra}")
    if any("sdrg" in c.lower() or "native" in c.lower() or "scheme" in c.lower() for c in cols):
        raise SystemExit("A5 STOP: scheme column requested")
    return True


# ---------------- source cuts (A6) ----------------

def _run_table_row(run=RUN_ID, sb=SB):
    rt = pd.read_csv(Path(sb) / "runs" / "RUN_TABLE.csv")
    return rt[rt.run_id == run].iloc[0]


def write_frozen_cuts(run=RUN_ID, sb=SB, path=FROZEN_CUTS):
    """results/frozen/source_cuts.csv from scored.json, asserted against RUN_TABLE.csv (A6). Run once, before the freeze."""
    import json
    sj = json.loads((Path(sb) / "runs" / run / "scored.json").read_text())
    r = _run_table_row(run, sb)
    t = np.array(sj["cutpoints_t"], float)
    rt_t = np.array([r.t1, r.t2, r.t3, r.t4], float)
    if not np.allclose(t, rt_t, rtol=0, atol=1e-12):
        raise SystemExit("A6 STOP: scored.json cutpoints_t differ from RUN_TABLE.csv")
    rows = [(f"t{k+1}", float(t[k])) for k in range(4)] + [(f"pi_src_k{k}", float(r[f"pi_src_k{k}"])) for k in (1, 2, 3, 4)]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=["name", "value"]).to_csv(path, index=False)
    return dict(rows)


def source_info(run=RUN_ID, sb=SB, path=FROZEN_CUTS):
    """Source cuts t1..t4 and the source grade prior pi_src(0..4), from the frozen CSV; asserted equal to RUN_TABLE (A6)."""
    f = pd.read_csv(path).set_index("name").value
    cuts = np.array([f["t1"], f["t2"], f["t3"], f["t4"]], float)
    if not (np.all(np.diff(cuts) >= 0) and len(cuts) == 4):
        raise SystemExit("A6 STOP: frozen cuts not four non-decreasing values")
    r = _run_table_row(run, sb)
    if not np.allclose(cuts, [r.t1, r.t2, r.t3, r.t4], rtol=0, atol=1e-12):
        raise SystemExit("A6 STOP: results/frozen/source_cuts.csv differs from RUN_TABLE.csv")
    ge = np.array([1.0, f["pi_src_k1"], f["pi_src_k2"], f["pi_src_k3"], f["pi_src_k4"], 0.0])
    return cuts, np.maximum(ge[:-1] - ge[1:], 1e-9)


# ---------------- rows, clusters, strata ----------------

INPUTS_CSV = ROOT / "results" / "frozen" / "inputs_sha256.csv"
INPUT_FILES = [  # relative to the score-bank root; hashed by file bytes only (m7)
    "scores/convnext_tiny__pooled_public.parquet", "data_restricted/scores/convnext_tiny__pooled_public.parquet", "runs/RUN_TABLE.csv",
    "runs/convnext_tiny__pooled_public__s0/scored.json", "data_restricted/train_exclusions.csv", "dup/dup_pairs_open.csv",
    "data_restricted/dup_pairs_restricted.csv"]


def _sha256_bytes(p):
    import hashlib as _h
    h = _h.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 22), b""):
            h.update(ch)
    return h.hexdigest()


def write_inputs_hashes(path=INPUTS_CSV, sb=SB, files=INPUT_FILES):
    """results/frozen/inputs_sha256.csv: sha256 of each input file, computed from file bytes only (no table is parsed)."""
    rows = [(rel, _sha256_bytes(Path(sb) / rel)) for rel in files]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=["relpath", "sha256"]).to_csv(path, index=False)
    return dict(rows)


def assert_inputs_hashes(path=INPUTS_CSV, sb=SB):
    """m7: every input file equals the hash frozen in results/frozen/inputs_sha256.csv; stops otherwise (also if the file is missing)."""
    if not Path(path).exists():
        raise SystemExit("INPUTS STOP: results/frozen/inputs_sha256.csv is missing")
    ref = pd.read_csv(path, dtype=str)
    if not ref.relpath.tolist():
        raise SystemExit("INPUTS STOP: empty inputs_sha256.csv")
    for rel, sha in zip(ref.relpath, ref.sha256):
        p = Path(sb) / rel
        if not p.exists():
            raise SystemExit(f"INPUTS STOP: {rel} is missing")
        if _sha256_bytes(p) != sha:
            raise SystemExit(f"INPUTS STOP: {rel} differs from the frozen sha256")
    return True


def load_d2(run=RUN_ID, sb=SB, parquet=PARQUET):
    """External D2 rows of the run with an ICDR grade and a patient id (rows with a missing score kept and counted)."""
    assert_inputs_hashes(sb=sb)
    cols = list(C()["allowed_columns"])
    assert_columns(cols)
    sb = Path(sb)
    a = pd.read_parquet(sb / "scores" / f"{parquet}.parquet", columns=cols)
    b = pd.read_parquet(sb / "data_restricted" / "scores" / f"{parquet}.parquet", columns=cols)
    d = pd.concat([a[a.dataset == "deepdrid"], b], ignore_index=True)
    d = d[(d.run_id == run) & (d.split_role == "external") & d.icdr_grade.notna() & d.patient_id.notna()].copy()
    if not set(d.dataset.unique()) <= set(TARGETS):
        raise SystemExit("A5 STOP: a dataset outside DeepDRiD, BRSET, mBRSET is present (SUSTech-SYSU is never a stratum)")
    d["icdr_grade"] = d.icdr_grade.astype(int)
    d["patient_id"] = d.patient_id.astype(str)
    return d.drop(columns=["run_id", "split_role"]).reset_index(drop=True)


def _find(parent, x):
    while parent.setdefault(x, x) != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


def dup_pairs(sb=SB):
    """Confirmed duplicate pairs (SSIM-confirmed) under different (dataset, patient) keys, from the score-bank pair files."""
    pairs = []
    for f in (Path(sb) / "dup" / "dup_pairs_open.csv", Path(sb) / "data_restricted" / "dup_pairs_restricted.csv"):
        if not f.exists():
            continue
        x = pd.read_csv(f, usecols=["ds_a", "pid_a", "ds_b", "pid_b", "confirmed"], dtype=str)
        x = x[x.confirmed.astype(str).str.lower() == "true"]
        for da, pa, db, pb in zip(x.ds_a, x.pid_a, x.ds_b, x.pid_b):
            if da in TARGETS and db in TARGETS and isinstance(pa, str) and isinstance(pb, str):
                ka, kb = f"{da}|{pa}", f"{db}|{pb}"
                if ka != kb:
                    pairs.append((ka, kb))
    return pairs


def attach_clusters(d, pairs):
    """Column 'cluster': patients linked by a confirmed duplicate pair share one id. Returns (frame, counts)."""
    d = d.copy()
    key = d.dataset + "|" + d.patient_id
    universe = set(key)
    parent = {}
    used = 0
    for a, b in pairs:
        if a in universe and b in universe:
            ra, rb = _find(parent, a), _find(parent, b)
            used += 1
            if ra != rb:
                parent[rb] = ra
    root = {k: _find(parent, k) for k in universe}
    d["cluster"] = key.map(root)
    multi = d.groupby("cluster")["patient_id"].nunique()
    counts = dict(n_pairs_applied=used, n_multi_patient_clusters=int((multi > 1).sum()), n_patients_in_multi_clusters=int(multi[multi > 1].sum()))
    return d, counts


def assign_strata(d, pairs=None):
    """Adds 'stratum', 'dev' (patient-level hash), 'cluster' and 'cluster_all_dev'/'cluster_any_dev'.
    Stratum: DeepDRiD, mBRSET by dataset; BRSET by the camera of the majority of the patient's images (ties Canon); a cluster
    takes the majority camera over all its images (ties Canon). Returns (frame, counts)."""
    d, counts = attach_clusters(d, pairs if pairs is not None else dup_pairs())
    d["dev"] = [dev_flag(ds, p) for ds, p in zip(d.dataset, d.patient_id)]
    g = d.groupby("cluster").dev.agg(["all", "any"])
    d["cluster_all_dev"] = d.cluster.map(g["all"])
    d["cluster_any_dev"] = d.cluster.map(g["any"])
    cam = d.camera.astype(str)
    is_c, is_n = cam.str.contains("Canon", case=False).values, cam.str.contains("NIKON", case=False).values
    br = (d.dataset == "brset").values
    p = pd.DataFrame({"pid": d.patient_id.values[br], "c": is_c[br], "n": is_n[br]}).groupby("pid").agg(c=("c", "sum"), n=("n", "sum"))
    counts["n_brset_patients_both_cameras"] = int(((p.c > 0) & (p.n > 0)).sum())
    counts["n_brset_images_camera_unrecognised"] = int((br & ~is_c & ~is_n).sum())   # E9 audit: such images fall to the Canon tie; counted, routed by A11
    cl = pd.DataFrame({"cl": d.cluster.values[br], "c": is_c[br], "n": is_n[br]}).groupby("cl").agg(c=("c", "sum"), n=("n", "sum"))
    mp = dict(zip(cl.index, np.where(cl.c >= cl.n, "BRSET-Canon", "BRSET-Nikon")))
    st = np.full(len(d), "", dtype=object)
    st[(d.dataset == "deepdrid").values] = "DeepDRiD"
    st[(d.dataset == "mbrset").values] = "mBRSET"
    st[br] = [mp[c] for c in d.cluster.values[br]]
    d["stratum"] = st
    assert_one_stratum(d)
    return d, counts


def assert_one_stratum(d):
    """A4: every cluster and every patient belongs to exactly one stratum, and every row has one."""
    if (d.stratum == "").any():
        raise SystemExit("A4 STOP: a row without a stratum")
    if (d.groupby("cluster").stratum.nunique() != 1).any() or (d.groupby(["dataset", "patient_id"]).stratum.nunique() != 1).any():
        raise SystemExit("A4 STOP: a cluster or patient belongs to more than one stratum")
    return True


def split_dev(d):
    """(confirmatory rows, dev rows, counts). Confirmatory: every member of the cluster is non-dev (asserted free of dev).
    Dev: every member is dev. A cluster with both is dropped from both and counted (C7.9)."""
    conf = d[~d.cluster_any_dev].copy()
    dev = d[d.cluster_all_dev].copy()
    mixed = d[d.cluster_any_dev & ~d.cluster_all_dev]
    counts = dict(n_mixed_clusters_dropped=int(mixed.cluster.nunique()), n_nondev_patients_dropped=int(mixed[~mixed.dev].patient_id.nunique()))
    assert_no_dev(conf)
    return conf, dev, counts


def pools_from(d, strata=STRATA, kind="confirmatory"):
    """Pool objects per stratum, one 'patient' per cluster. kind='confirmatory' asserts zero dev; kind='dev' asserts all dev."""
    from metrics import Pool
    if kind == "confirmatory":
        assert_no_dev(d)
    elif kind == "dev":
        if not d.dev.all():
            raise DevSliceError("STOP: a non-dev (confirmatory) patient entered a dev-slice array")
    out = {}
    for s in strata:
        g = d[(d.stratum == s) & d.score.notna()]
        out[s] = Pool(g.score.values, g.icdr_grade.values, g.cluster.values.astype(str))
    return out


def gate_a_by_stratum(d):
    """(scored clusters, all clusters) per stratum; scored = at least one finite score."""
    out = {}
    for s in STRATA:
        g = d[d.stratum == s]
        t = g.groupby("cluster").score.apply(lambda x: x.notna().any())
        out[s] = (int(t.sum()), int(len(t)))
    return out


# ---------------- A9: pool counts (clusters per stratum), written once before the freeze by the controller's go ----------------
POOL_COUNTS = ROOT / "results" / "frozen" / "pool_counts.csv"


def pool_counts_frame(conf):
    """Per stratum: clusters, images, clusters with a finite score, clusters with max ICDR >= 3 and >= 4. Counts only."""
    rows = []
    for s in STRATA:
        g = conf[conf.stratum == s]
        cl = g.groupby("cluster").agg(mx=("icdr_grade", "max"), sc=("score", lambda x: bool(x.notna().any())))
        n, sc, g3, g4 = len(cl), int(cl.sc.sum()), int((cl.mx >= 3).sum()), int((cl.mx >= 4).sum())
        rows.append(dict(stratum=s, clusters=n, images=len(g), scored_clusters=sc, unscored_clusters=n - sc, clusters_ge3=g3, clusters_ge4=g4, clusters_ge3_not4=g3 - g4))
    return pd.DataFrame(rows)


def _pair_values(T, va, vb, thr):
    """(x, T - x) consistent with the shown cells of one total = a + b pair; a hidden cell is >= 1, and when both are
    hidden at least one is below thr (the rule hides the small one and then its complement)."""
    sols = []
    for x in range(T + 1):
        y = T - x
        if (va != "S" and int(va) != x) or (vb != "S" and int(vb) != y):
            continue
        if (va == "S" and x < 1) or (vb == "S" and y < 1):
            continue
        if va == "S" and vb == "S" and min(x, y) >= thr:
            continue
        sols.append((x, y))
    return sols


def recoverable_cells(row, thr):
    """Reader-side check (OI-017; FR-A-S07 relay 2026-11-25): for each hidden cell of one pool_counts row, collect every value
    consistent with the shown cells, scored + unscored = clusters, ge4 + not4 = ge3, ge3 <= clusters and the rule that a
    hidden total is 1..thr-1. Returns the hidden cells whose value is pinned to one number (empty list = safe)."""
    keys = ("clusters", "scored_clusters", "unscored_clusters", "clusters_ge3", "clusters_ge4", "clusters_ge3_not4")
    seen = {k: set() for k in keys}
    dom = lambda v: [int(v)] if v != "S" else list(range(1, thr))
    for Cv in dom(row["clusters"]):
        for Gv in dom(row["clusters_ge3"]):
            if Gv > Cv:
                continue
            pa = _pair_values(Cv, row["scored_clusters"], row["unscored_clusters"], thr)
            pb = _pair_values(Gv, row["clusters_ge4"], row["clusters_ge3_not4"], thr)
            if not (pa and pb):
                continue
            seen["clusters"].add(Cv)
            seen["clusters_ge3"].add(Gv)
            for x, y in pa:
                seen["scored_clusters"].add(x); seen["unscored_clusters"].add(y)
            for x, y in pb:
                seen["clusters_ge4"].add(x); seen["clusters_ge3_not4"].add(y)
    return [k for k in keys if row[k] == "S" and len(seen[k]) <= 1]


def route_pool_row(r):
    """One pool_counts row (dict of ints) -> printable dict. Credentialed strata (BRSET, mBRSET): cells 1-10 are 'S', a
    complement is hidden where a total is shown (m6), and the row is refused if any hidden cell is still recoverable."""
    from metrics import route_pairs, SMALL_CELL_THR
    out = {c: (v if c == "stratum" else str(int(v))) for c, v in r.items()}
    if r["stratum"] != "DeepDRiD":
        out.update(route_pairs(int(r["clusters"]), dict(scored_clusters=int(r["scored_clusters"]), unscored_clusters=int(r["unscored_clusters"]))))
        out.update(route_pairs(int(r["clusters_ge3"]), dict(clusters_ge4=int(r["clusters_ge4"]), clusters_ge3_not4=int(r["clusters_ge3_not4"]))))
        for c in ("clusters", "images", "clusters_ge3"):
            out[c] = str(int(r[c])) if (int(r[c]) >= SMALL_CELL_THR or int(r[c]) == 0) else "S"
        pinned = recoverable_cells(out, SMALL_CELL_THR)
        if pinned:                                                      # names only, never values
            raise SystemExit(f"A11 STOP: hidden cell(s) {pinned} of stratum {r['stratum']} are recoverable from the shown cells; nothing written")
    return out


def write_pool_counts(conf, path=POOL_COUNTS):
    """Write results/frozen/pool_counts.csv with BRSET and mBRSET cells 1-10 as 'S' (OI-017). Not run by the lab-engineer (needs the controller's go)."""
    df = pool_counts_frame(conf)
    out = pd.DataFrame([route_pool_row(r.to_dict()) for _, r in df.iterrows()], columns=df.columns)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(path, index=False)
    return df


def assert_pool_counts(conf, path=POOL_COUNTS):
    """A9: the stratum counts of this run equal the frozen file (cells written 'S' are not compared). Stops if the file is missing."""
    if not Path(path).exists():
        raise SystemExit("A9 STOP: results/frozen/pool_counts.csv is missing")
    now = pool_counts_frame(conf).set_index("stratum")
    ref = pd.read_csv(path, dtype=str).set_index("stratum")
    for s in ref.index:
        for c in ref.columns:
            if ref.loc[s, c] != "S" and str(now.loc[s, c]) != ref.loc[s, c]:
                raise SystemExit(f"A9 STOP: {s} {c} = {now.loc[s, c]} differs from the frozen pool_counts.csv ({ref.loc[s, c]})")
    return True

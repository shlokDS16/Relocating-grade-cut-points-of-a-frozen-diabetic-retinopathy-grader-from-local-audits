"""Patient-level metrics for the P3 confirmatory pipeline (FR-B). numpy only, CPU, one process.

Conventions (P3_CONTRACT C1, C2):
- grade(s, cuts) = number of k with s >= t_k  (CORAL rule); cuts must be non-decreasing.
- Boundary k (1..4): positive = ICDR >= k.
- Patient weight 1 per class: an image of patient p in the positive (negative) class of boundary k gets weight
  1 / (number of p's images in that class). Se_k = mean over patients with >= 1 positive image of the weighted share of
  their positive images predicted positive; Sp_k analogous on negatives. L_k = 1 - (Se_k + Sp_k) / 2.
- Images are stored sorted by patient so that per-patient sums are np.add.reduceat over segments.
"""
import numpy as np

KS = np.array([1, 2, 3, 4])
BIG = 1e18


def grade(s, cuts):
    """Number of cuts <= s (cuts sorted). Equals #{k : s >= t_k}."""
    return np.searchsorted(np.asarray(cuts, float), s, side="right")


def const_cuts(g):
    """Cut vector that assigns every image the constant grade g (0..4)."""
    c = np.full(4, BIG)
    c[:g] = -BIG
    return c


class Pool:
    """Image rows of one stratum, sorted by patient, with per-boundary class weights."""

    def __init__(self, s, y, pid):
        s = np.asarray(s, float)
        y = np.asarray(y, int)
        u, inv = np.unique(np.asarray(pid).astype(str), return_inverse=True)
        order = np.argsort(inv, kind="stable")
        self.s = s[order]
        self.y = y[order]
        self.pc = inv[order]
        self.pid = u
        self.N = len(u)
        self.m = len(self.s)
        self.cnt = np.bincount(self.pc, minlength=self.N)
        self.ptr = np.concatenate([[0], np.cumsum(self.cnt)]).astype(np.int64)
        self.starts = self.ptr[:-1]
        self.iw = 1.0 / self.cnt[self.pc]
        self.ymax = np.maximum.reduceat(self.y, self.starts)
        self.severe = self.ymax >= 3
        W = np.zeros((self.m, 8))
        has = np.zeros((self.N, 8))
        for k in KS:
            pos = self.y >= k
            cp = np.bincount(self.pc, weights=pos.astype(float), minlength=self.N)
            cn = self.cnt - cp
            W[:, k - 1] = np.where(pos, 1.0 / np.maximum(cp[self.pc], 1), 0.0)
            W[:, 3 + k] = np.where(~pos, 1.0 / np.maximum(cn[self.pc], 1), 0.0)
            has[:, k - 1] = cp > 0
            has[:, 3 + k] = cn > 0
        self.W = W
        self.has = has
        self.sev_img = self.y >= 3
        self.sev_cnt = np.add.reduceat(self.sev_img.astype(float), self.starts)  # severe images per patient

    def patient_grade(self, pred):
        """Patient grade = maximum image grade (C7.10)."""
        return np.maximum.reduceat(pred, self.starts)

    def under_share(self, pred):
        """(N,) share of the patient's images with ICDR >= 3 whose predicted grade is below their ICDR grade (0 if none)."""
        u = np.add.reduceat(((pred < self.y) & self.sev_img).astype(float), self.starts)
        return np.where(self.sev_cnt > 0, u / np.maximum(self.sev_cnt, 1), 0.0)

    def gather(self, patients):
        """Image indices of the given patients (in the given order) and the segment starts within that block."""
        patients = np.asarray(patients)
        ln = self.cnt[patients]
        seg = np.concatenate([[0], np.cumsum(ln)[:-1]]).astype(np.int64)
        idx = np.repeat(self.ptr[patients] - seg, ln) + np.arange(ln.sum())
        return idx, seg

    def patient_F(self, pred):
        """(N, 8) per-patient weighted share predicted positive: columns 0-3 positives (Se parts), 4-7 negatives (1 - Sp)."""
        ind = pred[:, None] >= KS[None, :]
        ind8 = np.concatenate([ind, ind], axis=1)
        return np.add.reduceat(self.W * ind8, self.starts, axis=0)

    def patient_conf(self, pred):
        """(N, 25) per-patient confusion counts, flattened y*5 + pred."""
        return np.bincount(self.pc * 25 + self.y * 5 + pred, minlength=self.N * 25).reshape(self.N, 25).astype(float)

    def patient_under(self, pred):
        """(N,) 1 if the patient's maximum predicted grade is below the patient's maximum ICDR grade."""
        return (np.maximum.reduceat(pred, self.starts) < self.ymax).astype(float)

    def patient_changed(self, pred, ref):
        return (np.maximum.reduceat((pred != ref).astype(np.int8), self.starts) > 0).astype(float)


def L_from_F(F, has, mask=None):
    """Se (4), Sp (4), L (4) from per-patient F and class-membership matrices, optionally over a patient mask."""
    if mask is not None:
        F = F[mask]
        has = has[mask]
    with np.errstate(invalid="ignore", divide="ignore"):
        se = F[:, :4].sum(0) / has[:, :4].sum(0)
        sp = 1.0 - F[:, 4:].sum(0) / has[:, 4:].sum(0)
    return se, sp, 1.0 - (se + sp) / 2.0


def boundary_metrics(pool, pred, mask=None):
    return L_from_F(pool.patient_F(pred), pool.has, mask)


def qwk_from_conf(O):
    """Quadratic weighted kappa from a flattened or 5x5 confusion matrix (last axis 25 or (5,5))."""
    O = np.asarray(O, float).reshape(-1, 5, 5)
    W = (np.arange(5)[:, None] - np.arange(5)[None, :]) ** 2 / 16.0
    tot = O.sum((1, 2))
    E = np.einsum("bi,bj->bij", O.sum(2), O.sum(1)) / tot[:, None, None]
    den = (W * E).sum((1, 2))
    with np.errstate(invalid="ignore", divide="ignore"):
        q = 1.0 - (W * O).sum((1, 2)) / den
    return q


def qwk(y, p):
    O = np.zeros((5, 5))
    np.add.at(O, (np.asarray(y, int), np.asarray(p, int)), 1)
    return float(qwk_from_conf(O)[0])


def changed_per_1000(pool, pred, ref, mask=None):
    c = pool.patient_changed(pred, ref)
    return 1000.0 * (c[mask].mean() if mask is not None else c.mean())


def undergrade_severe(pool, pred, mask=None):
    """Share of patients with maximum ICDR grade >= 3 whose maximum predicted grade is lower."""
    u = pool.patient_under(pred)
    sel = pool.severe if mask is None else (pool.severe & mask)
    return float(u[sel].mean()) if sel.any() else float("nan")


SMALL_CELL_THR = 11  # OI-017 (owner, 2026-11-25): counts 1 to 10 are written S (was 5, i.e. 1-4)


def small_cell(count, thr=SMALL_CELL_THR):
    """Small-cell rule for credentialed data: counts 1 to 10 are written as 'S' (OI-017, 2026-11-25; was 1-4 under P3_CONTRACT C3)."""
    c = int(count)
    return "S" if 0 < c < thr else str(c)


def suppress_cells(counts, total=None, thr=SMALL_CELL_THR):
    """Dict label -> printable count. Cells 1-10 become 'S'. If a total is also published and exactly one cell is
    suppressed, the smallest other positive cell is suppressed as well, so the hidden cell is not derivable by difference."""
    out = {k: small_cell(v, thr) for k, v in counts.items()}
    if total is not None and sum(v == "S" for v in out.values()) == 1:
        rest = sorted((v, k) for k, v in counts.items() if out[k] != "S" and v > 0)
        if rest:
            out[rest[0][1]] = "S"
    return out


# ---------------- small-cell routing (A11): every count written from restricted data goes through here ----------------

COUNT_KEYS = ("n_", "patients", "severe", "count", "fallback_n", "clusters", "dropped", "images")


def _is_int(v):
    return isinstance(v, (int, np.integer)) and not isinstance(v, bool)


def route_counts(obj, thr=SMALL_CELL_THR, inherit=False):
    """Recursively replace integer values 1..thr-1 under count-like keys (or inside a count-like parent) by 'S'.
    Floats (rates, estimates) are untouched."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            countish = inherit or any(str(k).startswith(c) or c in str(k) for c in COUNT_KEYS)
            out[k] = small_cell(v, thr) if (_is_int(v) and countish) else route_counts(v, thr, countish)
        return out
    if isinstance(obj, (list, tuple)):
        return [small_cell(v, thr) if (_is_int(v) and inherit) else route_counts(v, thr, inherit) for v in obj]
    return obj


def safe_to_csv(df, path, count_cols=(), thr=SMALL_CELL_THR):
    """Write a table; count columns pass through small_cell (1-10 -> 'S'). Refuses a frame that has an identifier-like column."""
    bad = [c for c in df.columns if str(c).lower() in ("patient_id", "pid", "image_id", "cluster", "cluster_id")]
    if bad:
        raise SystemExit(f"A11 STOP: row-level identifier column(s) {bad} in an output table")
    out = df.copy()
    for c in count_cols:
        out[c] = [small_cell(v, thr) if v == v and float(v) == int(v) else v for v in out[c]]
    out.to_csv(path, index=False)
    return out


def route_pairs(total, parts, thr=SMALL_CELL_THR):
    """m6: a published total plus parts that sum to it. Parts 1-10 become S; if exactly one part is S, the smallest other
    positive part is hidden as well, so no hidden cell is derivable by difference from the total."""
    return suppress_cells(dict(parts), total=total, thr=thr)

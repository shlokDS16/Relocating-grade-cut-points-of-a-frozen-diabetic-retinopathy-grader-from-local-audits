"""Sensitivity variants S3a, S4, S5, S6, S7 (PREREG s.7; D0019). Library only: no I/O of real data here.
Imports src/run read-only. Each variant changes ONE piece and is switched on by a context manager (S3a, S4, S5) or is a new function
(S7); with the variant off the confirmatory functions run untouched, so the parity check (variant off == results.csv of
runs/confirm-2026-11-25, max abs diff 0) tests the whole path. Nothing here edits src/run; the patches live for the duration of a
`with` block only. Label of every output: sensitivity."""
import contextlib
import copy
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "run"))

import design as G  # noqa: E402
import metrics as M  # noqa: E402
import rules as R  # noqa: E402
from consts import C  # noqa: E402


# ---------------- S3a: equal image weight in L_k (fit and evaluation) ----------------

def image_weight_pool(pool):
    """Copy of `pool` in which every image has weight 1 in L_k: Se_k = positive images predicted positive / positive images,
    Sp_k analogous. Clusters stay the resampling and audit unit. W columns become class indicators, `has` the per-cluster image counts
    of the class (so the held-out denominator w @ has counts images)."""
    q = copy.copy(pool)
    W = np.zeros_like(pool.W)
    has = np.zeros_like(pool.has)
    for k in M.KS:
        pos = pool.y >= k
        cp = np.bincount(pool.pc, weights=pos.astype(float), minlength=pool.N)
        W[:, k - 1] = pos
        W[:, 3 + k] = ~pos
        has[:, k - 1] = cp
        has[:, 3 + k] = pool.cnt - cp
    q.W, q.has = W, has
    return q


# ---------------- S4: candidate set without the two end candidates ----------------

class AuditS4(R.Audit):
    """Candidates = midpoints of consecutive DISTINCT sorted audit scores only (no s_min - 1, no s_max + 1). A boundary whose audit has
    no such midpoint (all scores equal) is a fallback like an empty class (valid() is False; the caller counts it)."""

    def valid(self, k):
        return bool(super().valid(k) and np.any(self.s[:-1] < self.s[1:]))

    def best_cut(self, k, tsrc):
        if not self.valid(k):
            return float(tsrc)
        P, Nn, s, m = self.P[k - 1], self.Nn[k - 1], self.s, len(self.s)
        J = (P - self.cum[:, k - 1]) / P + self.cum[:, 3 + k] / Nn - 1.0
        c = np.empty(m + 1)
        c[0], c[m] = s[0] - 1.0, s[-1] + 1.0
        c[1:m] = (s[:-1] + s[1:]) / 2.0
        valid = np.ones(m + 1, bool)
        valid[1:m] = s[:-1] < s[1:]
        valid[0] = valid[m] = False                      # the two end candidates are removed
        J = np.where(valid, J, -np.inf)
        cand = np.flatnonzero(J >= J.max() - 1e-12)
        return float(c[cand[np.argmin(np.abs(c[cand] - tsrc))]])


# ---------------- S5: under-grading as g_i < 3 for y_i >= 3 (H2) ----------------

def under_share_lt3(self, pred):
    """(N,) share of the patient's images with ICDR >= severe_grade whose predicted grade is below severe_grade (0 if none)."""
    g = C()["severe_grade"]
    u = np.add.reduceat(((pred < g) & self.sev_img).astype(float), self.starts)
    return np.where(self.sev_cnt > 0, u / np.maximum(self.sev_cnt, 1), 0.0)


@contextlib.contextmanager
def patched(variant):
    """variant in {None, 's4', 's5'}; (S3a changes the pool, not a function). Restores the originals on exit."""
    if variant is None:
        yield
    elif variant == "s4":
        old = R.Audit
        R.Audit = AuditS4
        try:
            yield
        finally:
            R.Audit = old
    elif variant == "s5":
        old = M.Pool.under_share
        M.Pool.under_share = under_share_lt3
        try:
            yield
        finally:
            M.Pool.under_share = old
    else:
        raise ValueError(variant)


# ---------------- S6 helper: H2 point estimate only (the nested interval does not depend on R_point) ----------------

def h2_point(point_by_cam, rule_a="refit_free", rule_b="rule_n"):
    cams = list(point_by_cam)
    rules = point_by_cam[cams[0]]["rules"]
    ia, ib = rules.index(rule_a), rules.index(rule_b)
    num = sum(point_by_cam[c]["raw"]["unum"][:, ia] - point_by_cam[c]["raw"]["unum"][:, ib] for c in cams)
    den = sum(point_by_cam[c]["raw"]["uden"] for c in cams)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = num / den
        return float(np.nanmean(r)), float(np.nanstd(r, ddof=1) / np.sqrt(len(r)))


# ---------------- S7: leave-one-camera-out ----------------

def run_draws_x(poolE, poolA, src, n, mE, mA, Rn, rng, static, rules, exclude_audit=False):
    """Generalisation of design.run_draws. Audit: n distinct clusters of poolA among mA > 0. Held-out weights: mE on every cluster of poolE
    (exclude_audit=True: poolE is poolA and the audit clusters get weight 0, which reproduces design.run_draws exactly).
    Returns the same dict as design.run_draws, so design.to_stats applies."""
    ids = np.flatnonzero(mA > 0)
    if len(ids) <= n:
        raise ValueError(f"budget n={n} needs more than n clusters in the resample ({len(ids)})")
    if not exclude_audit and set(poolA.pid.tolist()) & set(poolE.pid.tolist()):
        raise SystemExit("A3 STOP: audit pool and evaluation pool share a cluster id")
    nr = len(rules)
    src = np.asarray(src, float)
    sev = poolE.severe.astype(float)
    raw = np.zeros((Rn, nr, 13))
    chg = np.zeros((Rn, nr, 2))
    unum = np.zeros((Rn, nr))
    uden = np.zeros(Rn)
    fb = np.zeros((Rn, 4), bool)
    cuts_rec = np.zeros((Rn, nr, 4))
    pred_s = M.grade(poolE.s, src)
    pg_s = poolE.patient_grade(pred_s)
    cache = {}

    def eval_rule(cuts):
        pred = M.grade(poolE.s, cuts)
        return pred, poolE.patient_F(pred), poolE.patient_grade(pred), poolE.under_share(pred)

    for r in range(Rn):
        audit = rng.choice(ids, n, replace=False)
        w = np.asarray(mE, float).copy()
        if exclude_audit:
            w[audit] = 0.0
            if len(np.unique(audit)) != n or not np.all(mA[audit] > 0) or w[audit].any():
                raise SystemExit("A3 STOP: audit and held-out sets are not disjoint")
        sw = w.sum()
        Hs = w @ poolE.has
        cuts = R.all_rules(poolA, audit, src, static, rules)
        fb[r] = cuts["_fb"]
        uden[r] = (w * sev).sum()
        for i, nm in enumerate(rules):
            c = cuts[nm]
            cuts_rec[r, i] = c
            if nm in ("shipped", "em_offset", "qmatch"):
                if nm not in cache:
                    cache[nm] = eval_rule(c)
                pred, F, pg, us = cache[nm]
            else:
                pred, F, pg, us = eval_rule(c)
            sF = w @ F
            with np.errstate(invalid="ignore", divide="ignore"):
                se = sF[:4] / Hs[:4]
                sp = 1.0 - sF[4:] / Hs[4:]
            raw[r, i, 0:4] = 1.0 - (se + sp) / 2.0
            raw[r, i, 4:8] = se
            raw[r, i, 8:12] = sp
            conf = np.bincount(poolE.ymax * 5 + pg, weights=w, minlength=25)
            raw[r, i, 12] = M.qwk_from_conf(conf)[0]
            chg[r, i, 0] = 1000.0 * (w * (pg != pg_s)).sum() / sw
            chg[r, i, 1] = 1000.0 * (w * ((pg >= 1) != (pg_s >= 1))).sum() / sw
            unum[r, i] = (w * sev * us).sum()
    return dict(raw=raw, chg=chg, unum=unum, uden=uden, fb=fb, cuts=cuts_rec, rules=list(rules))


def point_estimate_x(poolE, poolA, src, n, Rn, rng, static, rules, exclude_audit=False):
    d = run_draws_x(poolE, poolA, src, n, np.ones(poolE.N), np.ones(poolA.N), Rn, rng, static, rules, exclude_audit)
    S = G.to_stats(d)
    return dict(est=np.nanmean(S, axis=0), mc_se=np.nanstd(S, axis=0, ddof=1) / np.sqrt(Rn), raw=d, rules=list(rules),
                fb_rate=d["fb"].mean(0), cut_mean=d["cuts"].mean(0), L_ship=np.nanmean(d["raw"][:, 0, 0:4], axis=0), R=Rn, n=n,
                n_dropped_empty_class=np.isnan(d["raw"][:, 0, 0:4]).sum(0).astype(int), n_empty_S=int((d["uden"] <= 0).sum()))


def nested_bootstrap_x(poolE, poolA, src, n, B, R_in, rng, static, rules):
    """LOCO nested bootstrap: both pools are resampled (clusters with replacement, separately); the audit draws n distinct audit-pool
    clusters of the resample; the held-out weights are the evaluation-pool multiplicities. A resample of the audit pool with fewer than
    n + 20 distinct clusters is redrawn (counted), as PREREG 3.5."""
    NA, NE = poolA.N, poolE.N
    nr = len(rules)
    stats = np.zeros((B, nr, G.NSTAT))
    unum = np.zeros((B, R_in, nr))
    uden = np.zeros((B, R_in))
    redraws = 0
    dropped = np.zeros(4, int)
    empty_s = 0
    for b in range(B):
        for _try in range(1000):
            mA = rng.multinomial(NA, np.full(NA, 1.0 / NA)).astype(float)
            if (mA > 0).sum() >= n + 20:
                break
            redraws += 1
        else:
            raise ValueError(f"budget n={n} too large for {NA} clusters")
        mE = rng.multinomial(NE, np.full(NE, 1.0 / NE)).astype(float)
        d = run_draws_x(poolE, poolA, src, n, mE, mA, R_in, rng, static, rules)
        stats[b] = np.nanmean(G.to_stats(d), axis=0)
        unum[b], uden[b] = d["unum"], d["uden"]
        dropped += np.isnan(d["raw"][:, 0, 0:4]).sum(0).astype(int)
        empty_s += int((d["uden"] <= 0).sum())
    return dict(stats=stats, unum=unum, uden=uden, rules=list(rules), redraws=redraws, n_dropped_empty_class=dropped, n_empty_S=empty_s)

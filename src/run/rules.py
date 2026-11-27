"""Cut-point rules of P3_CONTRACT C2 as amended by C7, vectorised on an audit sample (sorted scores, cumulative class weights).

Every rule returns a length-4 non-decreasing cut vector. Monotonicity (C7.10): t1 is never moved by it; t2 = max(t2, t1), then
t3 = max(t3, t2), t4 = max(t4, t3). The per-boundary criterion is the prevalence-invariant balanced error L_k = 1 - (Se_k + Sp_k)/2.
accept_gated was removed (C7.5). Grids come from design_constants.json.
"""
import numpy as np

from consts import C

RULES = ["shipped", "rule_n", "rule_t1", "refit_free", "em_offset", "offset1", "affine", "qmatch", "majority"]
LABEL_FREE = ("shipped", "em_offset", "qmatch")


def _grids():
    c = C()
    og = np.linspace(c["offset_grid"]["lo"], c["offset_grid"]["hi"], c["offset_grid"]["n"])
    aa = np.linspace(c["affine_a"]["lo"], c["affine_a"]["hi"], c["affine_a"]["n"])
    bb = np.arange(c["affine_b"]["lo"], c["affine_b"]["hi"] + 1e-9, c["affine_b"]["step"])
    return og, aa, bb


def clip_monotone(t):
    """t1 never moved; later cuts raised to the previous one when they fall below it."""
    return np.maximum.accumulate(np.asarray(t, float))


def pava(t):
    """Equal-weight pool-adjacent-violators (kept for tests and diagnostics; no rule uses it since C7.10)."""
    vals, wts = [], []
    for v in np.asarray(t, float):
        vals.append(v)
        wts.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            v2, w2 = vals.pop(), wts.pop()
            v1, w1 = vals.pop(), wts.pop()
            vals.append((v1 * w1 + v2 * w2) / (w1 + w2))
            wts.append(w1 + w2)
    return np.repeat(vals, wts)


class Audit:
    """Audit sample: sorted scores and cumulative class weights (row j = totals over the j lowest scores)."""

    def __init__(self, pool, drawn):
        idx, _ = pool.gather(drawn)
        s = pool.s[idx]
        o = np.argsort(s, kind="stable")
        self.s = s[o]
        self.cum = np.vstack([np.zeros(8), np.cumsum(pool.W[idx][o], axis=0)])
        self.P = self.cum[-1, :4]
        self.Nn = self.cum[-1, 4:]
        self.y = pool.y[idx]
        self.iw = pool.iw[idx]

    def valid(self, k):
        return bool(self.P[k - 1] > 0 and self.Nn[k - 1] > 0 and len(self.s) > 0)

    def L_at(self, thr):
        """Balanced error at thresholds thr (..., 4) on the audit; NaN where a class is empty."""
        thr = np.asarray(thr, float)
        j = np.searchsorted(self.s, thr, side="left")  # number of scores < thr; prediction positive iff s >= thr
        cols = np.arange(4)
        with np.errstate(invalid="ignore", divide="ignore"):
            se = (self.P - self.cum[j, cols]) / self.P
            sp = self.cum[j, cols + 4] / self.Nn
        return 1.0 - (se + sp) / 2.0

    def best_cut(self, k, tsrc):
        """Threshold minimising L_k on the audit; candidates = midpoints of sorted scores plus one beyond each end;
        ties go to the candidate closest to the source cut. The source cut is kept (a 'fallback', counted by the caller
        through valid(k)) when a class is empty."""
        if not self.valid(k):
            return float(tsrc)
        P, Nn, s, m = self.P[k - 1], self.Nn[k - 1], self.s, len(self.s)
        J = (P - self.cum[:, k - 1]) / P + self.cum[:, 3 + k] / Nn - 1.0
        c = np.empty(m + 1)
        c[0], c[m] = s[0] - 1.0, s[-1] + 1.0
        c[1:m] = (s[:-1] + s[1:]) / 2.0
        valid = np.ones(m + 1, bool)
        valid[1:m] = s[:-1] < s[1:]
        J = np.where(valid, J, -np.inf)
        cand = np.flatnonzero(J >= J.max() - 1e-12)
        return float(c[cand[np.argmin(np.abs(c[cand] - tsrc))]])


def rule_n(aud, src):
    """V2 remedy: relocate t1 and t2 from the audit, carry t3 and t4 by the source gaps, clip monotone (t1 never moved)."""
    t1 = aud.best_cut(1, src[0])
    t2 = max(aud.best_cut(2, src[1]), t1)
    t3 = t2 + (src[2] - src[1])
    t4 = t3 + (src[3] - src[2])
    return np.array([t1, t2, t3, t4])


def rule_t1(aud, src):
    """Pre-stated variant (C7.6): relocate t1 only; t2..t4 stay at the source, raised if t1 passes them."""
    return clip_monotone([aud.best_cut(1, src[0]), src[1], src[2], src[3]])


def refit_free(aud, src):
    return clip_monotone([aud.best_cut(k, src[k - 1]) for k in (1, 2, 3, 4)])


def _pick_min(loss, penalty):
    ok = np.isfinite(loss)
    if not ok.any():
        return None
    lo = loss[ok].min()
    cand = np.flatnonzero(ok & (loss <= lo + 1e-12))
    return cand[np.argmin(penalty[cand])]


def _mean_valid(L):
    ok = ~np.isnan(L)
    return np.where(ok.any(1), np.nansum(L, axis=1) / np.maximum(ok.sum(1), 1), np.nan)


def offset1(aud, src):
    """One shift d added to all four source cuts, chosen to minimise the mean of L_1..L_4 on the audit."""
    og, _, _ = _grids()
    loss = _mean_valid(aud.L_at(np.asarray(src, float)[None, :] + og[:, None]))
    i = _pick_min(loss, np.abs(og))
    return np.asarray(src, float) + (0.0 if i is None else og[i])


def affine(aud, src):
    """Score map a*s + b fitted on the audit (same criterion), source cuts kept: equivalent cuts (t - b)/a."""
    _, aa, bb = _grids()
    A, B = np.meshgrid(aa, bb, indexing="ij")
    thr = (np.asarray(src, float)[None, None, :] - B[..., None]) / A[..., None]
    loss = _mean_valid(aud.L_at(thr.reshape(-1, 4)))
    i = _pick_min(loss, (A.ravel() - 1.0) ** 2 + (B.ravel() / 4.0) ** 2)
    return clip_monotone(np.asarray(src, float) if i is None else thr.reshape(-1, 4)[i])


def majority(aud, src=None):
    from metrics import const_cuts
    w = np.bincount(aud.y, minlength=5)          # most frequent image grade in the audit; ties to the lower grade (PREREG 3.2)
    return const_cuts(int(np.argmax(w)))


# ---------------- label-free rules: no label array in any signature (A7); computed once per stratum ----------------

def coral_probs(s, t):
    F = 1.0 / (1.0 + np.exp(-(np.asarray(s, float)[:, None] - np.asarray(t, float)[None, :])))
    cum = np.concatenate([np.ones((len(F), 1)), F, np.zeros((len(F), 1))], axis=1)
    return np.clip(cum[:, :5] - cum[:, 1:], 0.0, None)


def em_prior(s, t, pi_src):
    """Saerens, Latinne and Decaestecker (2002) EM label-shift prior estimate from source posteriors on unlabelled scores."""
    e = C()["em"]
    pi_src = np.maximum(np.asarray(pi_src, float), 1e-6)
    pi_src = pi_src / pi_src.sum()
    P = coral_probs(s, t)
    pi = pi_src.copy()
    for _ in range(e["iters"]):
        post = P * (pi / pi_src)[None, :]
        post /= post.sum(1, keepdims=True)
        new = post.mean(0)
        done = np.abs(new - pi).max() < e["tol"]
        pi = new
        if done:
            break
    return pi


def em_offset(s, t, pi_src):
    """Label-free: cuts moved to where the prior-adjusted P(y >= k | s) crosses 1/2. Returns (cuts, pi_target)."""
    e = C()["em"]
    pi_src = np.maximum(np.asarray(pi_src, float), 1e-6)
    pi_src = pi_src / pi_src.sum()
    pi_t = em_prior(s, t, pi_src)
    g = np.linspace(np.min(s) - e["grid_pad"], np.max(s) + e["grid_pad"], e["grid_n"])
    post = coral_probs(g, t) * (pi_t / pi_src)[None, :]
    post /= post.sum(1, keepdims=True)
    cumk = post[:, ::-1].cumsum(1)[:, ::-1]
    cuts = []
    for k in (1, 2, 3, 4):
        ge = cumk[:, k] >= 0.5
        if not ge.any():
            cuts.append(g[-1])
        elif ge[0]:
            cuts.append(g[0])
        else:
            cuts.append(g[int(np.argmax(ge))])         # smallest grid point with P_adj(y >= k | s) >= 1/2 (PREREG 3.2)
    return clip_monotone(cuts), pi_t


def qmatch(s, pi_t):
    """Label-free quantile matching to the TARGET-estimated grade prevalence (from em_offset), not the source prevalence."""
    pge = np.array([np.sum(pi_t[k:]) for k in (1, 2, 3, 4)])
    return np.sort(np.quantile(np.asarray(s, float), np.clip(1.0 - pge, 0.0, 1.0)))


def static_rules(s, t, pi_src):
    """Label-free comparators for a stratum from its unlabelled scores. Takes no label array (A7)."""
    cuts, pi_t = em_offset(s, t, pi_src)
    return dict(em_offset=cuts, qmatch=qmatch(s, pi_t))


def all_rules(pool, drawn, src, static, rules=None):
    """Cuts of the requested rules (default all) for one audit draw plus fallback flags (_fb: boundary k had an empty class in
    the audit). static: dict with the label-free cuts 'em_offset' and 'qmatch' (needed only when those rules are requested)."""
    src = np.asarray(src, float)
    rules = list(RULES if rules is None else rules)
    aud = Audit(pool, drawn)
    fns = {"rule_n": rule_n, "rule_t1": rule_t1, "refit_free": refit_free, "offset1": offset1, "affine": affine, "majority": majority}
    out = {}
    for r in rules:
        if r == "shipped":
            out[r] = src
        elif r in ("em_offset", "qmatch"):
            out[r] = static[r]
        else:
            out[r] = fns[r](aud, src)
    out["_fb"] = np.array([not aud.valid(k) for k in (1, 2, 3, 4)])
    return out

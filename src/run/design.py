"""Confirmatory design of P3_CONTRACT C3 as amended by C7: audit draws, ID-disjoint nested cluster bootstrap, two-sided
bootstrap p-values, Holm, gates, H1 decision rule, H2 paired mean difference.

Estimand. Stratum j, rule r, budget n: an audit of n DISTINCT clusters is drawn; the held-out set is every other cluster. Per draw
the held-out quantity is a ratio over held-out clusters (weights = bootstrap multiplicity, 1 on the original pool); the reported
estimate is the mean over draws of the per-draw difference to the shipped cuts (C7.3).
Nested cluster bootstrap (C7.3): resample clusters with replacement (multiplicities m_c); in each inner draw the audit takes n
distinct clusters among those with m_c > 0, the held-out weights are m_c for every non-audit cluster and 0 for audit clusters.
So no cluster, and no copy of one, is in the audit and in the held-out set of one draw (assertion A3 in every draw).
"""
import numpy as np

from consts import C, rng_for
from metrics import Pool, grade, qwk_from_conf
from rules import RULES, all_rules

STAT = ["dL1", "dL2", "dL3", "dL4", "dSe1", "dSe2", "dSe3", "dSe4", "dSp1", "dSp2", "dSp3", "dSp4", "dQWK", "chg_any", "chg01", "dU"]
NSTAT = len(STAT)


def run_draws(pool, src, n, m, R, rng, static, rules=RULES):
    """R audit draws on the cluster multiplicity vector m (ones = original pool). Returns dict with
    X (R, rules, 16 raw stats incl. shipped), unum (R, rules), uden (R,), fb (R, 4) fallback flags, cuts (R, rules, 4)."""
    N = pool.N
    ids = np.flatnonzero(m > 0)
    if len(ids) <= n:
        raise ValueError(f"budget n={n} needs more than n clusters in the resample ({len(ids)})")
    nr = len(rules)
    src = np.asarray(src, float)
    sev = pool.severe.astype(float)
    raw = np.zeros((R, nr, 13))  # L1-4, se1-4, sp1-4, qwk  -> shipped-relative stats built below
    chg = np.zeros((R, nr, 2))
    unum = np.zeros((R, nr))
    uden = np.zeros(R)
    fb = np.zeros((R, 4), bool)
    cuts_rec = np.zeros((R, nr, 4))
    pred_s = grade(pool.s, src)
    pg_s = pool.patient_grade(pred_s)
    cache = {}  # label-free rules have fixed cuts: predictions, F, patient grade and under-share computed once

    def eval_rule(nm, cuts):
        pred = grade(pool.s, cuts)
        return pred, pool.patient_F(pred), pool.patient_grade(pred), pool.under_share(pred)

    for r in range(R):
        audit = rng.choice(ids, n, replace=False)
        w = m.astype(float).copy()
        w[audit] = 0.0
        # A3: audit clusters distinct, drawn from the resample support, and carry zero held-out weight in this draw
        if len(np.unique(audit)) != n or not np.all(m[audit] > 0) or w[audit].any():
            raise SystemExit("A3 STOP: audit and held-out sets are not disjoint")
        sw = w.sum()
        Hs = w @ pool.has
        cuts = all_rules(pool, audit, src, static, rules)
        fb[r] = cuts["_fb"]
        uden[r] = (w * sev).sum()
        for i, nm in enumerate(rules):
            c = cuts[nm]
            cuts_rec[r, i] = c
            if nm in ("shipped", "em_offset", "qmatch"):
                if nm not in cache:
                    cache[nm] = eval_rule(nm, c)
                pred, F, pg, us = cache[nm]
            else:
                pred, F, pg, us = eval_rule(nm, c)
            sF = w @ F
            with np.errstate(invalid="ignore", divide="ignore"):
                se = sF[:4] / Hs[:4]
                sp = 1.0 - sF[4:] / Hs[4:]
            raw[r, i, 0:4] = 1.0 - (se + sp) / 2.0
            raw[r, i, 4:8] = se
            raw[r, i, 8:12] = sp
            conf = np.bincount(pool.ymax * 5 + pg, weights=w, minlength=25)
            raw[r, i, 12] = qwk_from_conf(conf)[0]
            chg[r, i, 0] = 1000.0 * (w * (pg != pg_s)).sum() / sw
            chg[r, i, 1] = 1000.0 * (w * ((pg >= 1) != (pg_s >= 1))).sum() / sw
            unum[r, i] = (w * sev * us).sum()
    return dict(raw=raw, chg=chg, unum=unum, uden=uden, fb=fb, cuts=cuts_rec, rules=list(rules))


def to_stats(d):
    """(R, rules, 16) per-draw statistics relative to the shipped cuts (rule 0): dL, dSe, dSp, dQWK, chg_any, chg01, dU."""
    raw, chg, unum, uden = d["raw"], d["chg"], d["unum"], d["uden"]
    S = np.zeros((raw.shape[0], raw.shape[1], NSTAT))
    S[:, :, 0:12] = raw[:, :, 0:12] - raw[:, :1, 0:12]
    S[:, :, 12] = raw[:, :, 12] - raw[:, :1, 12]
    S[:, :, 13:15] = chg
    with np.errstate(invalid="ignore", divide="ignore"):
        S[:, :, 15] = (unum - unum[:, :1]) / uden[:, None]
    return S


def point_estimate(pool, src, n, R, rng, static, rules=RULES):
    """Mean over R draws on the original pool, with the Monte Carlo SE of the mean and fallback / cut summaries."""
    d = run_draws(pool, src, n, np.ones(pool.N), R, rng, static, rules)
    S = to_stats(d)
    return dict(est=np.nanmean(S, axis=0), mc_se=np.nanstd(S, axis=0, ddof=1) / np.sqrt(R), raw=d, rules=list(rules),
                fb_rate=d["fb"].mean(0), cut_mean=d["cuts"].mean(0), L_ship=np.nanmean(d["raw"][:, 0, 0:4], axis=0), R=R, n=n,
                n_dropped_empty_class=np.isnan(d["raw"][:, 0, 0:4]).sum(0).astype(int), n_empty_S=int((d["uden"] <= 0).sum()))


def nested_bootstrap(pool, src, n, B, R_in, rng, static, rules=RULES):
    """B cluster resamples x R_in inner draws. Returns dict(stats (B, rules, 16) per-resample means of the per-draw
    differences, unum (B, R_in, rules), uden (B, R_in))."""
    N = pool.N
    p = np.full(N, 1.0 / N)
    nr = len(rules)
    stats = np.zeros((B, nr, NSTAT))
    unum = np.zeros((B, R_in, nr))
    uden = np.zeros((B, R_in))
    redraws = 0
    dropped = np.zeros(4, int)
    empty_s = 0
    for b in range(B):
        for _try in range(1000):                      # PREREG 3.5: a resample with fewer than n + 20 distinct clusters is redrawn (counted)
            m = rng.multinomial(N, p).astype(float)
            if (m > 0).sum() >= n + 20:
                break
            redraws += 1
        else:
            raise ValueError(f"budget n={n} too large for {N} clusters")
        d = run_draws(pool, src, n, m, R_in, rng, static, rules)
        stats[b] = np.nanmean(to_stats(d), axis=0)
        unum[b], uden[b] = d["unum"], d["uden"]
        dropped += np.isnan(d["raw"][:, 0, 0:4]).sum(0).astype(int)      # draws whose held-out set lacks a class at boundary k (PREREG 3.1)
        empty_s += int((d["uden"] <= 0).sum())                             # draws with no held-out severe patient (PREREG 3.6)
    return dict(stats=stats, unum=unum, uden=uden, rules=list(rules), redraws=redraws, n_dropped_empty_class=dropped, n_empty_S=empty_s)


def ci(x, level):
    a = (1.0 - level) / 2.0
    return np.nanquantile(x, a, axis=0), np.nanquantile(x, 1.0 - a, axis=0)


def p_two_sided(x):
    """Two-sided bootstrap p-value for H0: effect = 0 from nested replicates x (percentile inversion, add-one)."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return np.nan
    lo = (1.0 + np.sum(x <= 0)) / (len(x) + 1.0)
    hi = (1.0 + np.sum(x >= 0)) / (len(x) + 1.0)
    return float(min(1.0, 2.0 * min(lo, hi)))


def holm(pvals, alpha=0.05):
    """Holm step-down on a family; returns boolean rejection flags in input order (NaN p-values are never rejected)."""
    p = np.asarray(pvals, float)
    p = np.where(np.isfinite(p), p, 1.0)
    order = np.argsort(p, kind="stable")
    rej = np.zeros(len(p), bool)
    for rank, i in enumerate(order):
        if p[i] <= alpha / (len(p) - rank):
            rej[i] = True
        else:
            break
    return rej


def h1_decide(p_by, delta_by, gate_ok, alpha=None):
    """C7.1 and C7.2. p_by, delta_by (rule_n - shipped at 0|1, n = 100; G = -delta) and gate_ok are dicts keyed by stratum.
    A stratum failing gate (a) or (e) keeps its place in the Holm family with p = 1 (never rejected). Returns per-stratum
    decision ('beneficial' | 'harm' | 'not rejected') and the paper-level pass."""
    alpha = C()["alpha"] if alpha is None else alpha
    strata = list(p_by)
    p_eff = np.array([p_by[s] if gate_ok[s] else 1.0 for s in strata], float)
    rej = holm(p_eff, alpha)
    dec = {}
    for s, r in zip(strata, rej):
        dec[s] = ("beneficial" if delta_by[s] < 0 else "harm") if r else "not rejected"
    n_ben = sum(v == "beneficial" for v in dec.values())
    need = C()["paper_pass_requires_one_of"]
    passed = bool(n_ben >= C()["paper_pass_min_rejected"] and any(dec.get(s) == "beneficial" for s in need))
    return dec, passed


def h2_estimate(point_by_cam, nested_by_cam, rule_a="refit_free", rule_b="rule_n"):
    """C7.4: paired mean difference of severe-patient image-share under-grading (rule_a minus rule_b), per-camera audits,
    held-out severe patients of both cameras pooled per draw. point_by_cam / nested_by_cam: dict camera -> output of
    point_estimate / nested_bootstrap (same rules, same R / B, R_in)."""
    cams = list(point_by_cam)
    rules = point_by_cam[cams[0]]["rules"]
    ia, ib = rules.index(rule_a), rules.index(rule_b)
    num = sum(point_by_cam[c]["raw"]["unum"][:, ia] - point_by_cam[c]["raw"]["unum"][:, ib] for c in cams)
    den = sum(point_by_cam[c]["raw"]["uden"] for c in cams)
    with np.errstate(invalid="ignore", divide="ignore"):
        est = float(np.nanmean(num / den))
        mc = float(np.nanstd(num / den, ddof=1) / np.sqrt(len(num)))
    nb = sum(nested_by_cam[c]["unum"][:, :, ia] - nested_by_cam[c]["unum"][:, :, ib] for c in cams)
    nd = sum(nested_by_cam[c]["uden"] for c in cams)
    with np.errstate(invalid="ignore", divide="ignore"):
        xb = np.nanmean(nb / nd, axis=1)
    lo, hi = ci(xb, C()["ci_level"])
    # PREREG v0.6 (CF-H2): H2 is descriptive. D-hat and the nested interval only: no p-value, no test state, no gate.
    return dict(est=est, mc_se=mc, lo=float(lo), hi=float(hi), B=int(len(xb)),
                n_empty_S_point=int((den <= 0).sum()), n_empty_S_nested=int((nd <= 0).sum()),
                mean_severe_heldout_per_draw=float(np.nanmean(den)))


def branch_row(dec, passed):
    """PREREG 13b (v0.6), computed by code: dict(branch, N_b, N_h). B1: PASS and N_h = 0; B2: PASS and N_h = 1; B5a, B5b, B6, B7 as
    before; B3 and B4 are retired (H2 has no outcome states). dec: per-stratum decision from h1_decide."""
    n_b = sum(v == "beneficial" for v in dec.values())
    n_h = sum(v == "harm" for v in dec.values())
    if passed:
        b = "B1" if n_h == 0 else "B2"
    elif n_h == 0:
        rej = {s for s, v in dec.items() if v == "beneficial"}
        b = "B5a" if rej == {"BRSET-Canon", "BRSET-Nikon"} else "B5b"
    else:
        b = "B6" if n_b >= 1 else "B7"
    return dict(branch=b, N_b=n_b, N_h=n_h)


# ---------------- validity gates (C7.8) ----------------

def gate_a(n_scored, n_total):
    return bool(n_total > 0 and n_scored / n_total >= C()["gate_a_min_share"])


def gate_b(pool, k):
    """Boundary k in {3, 4}: 'not powered' when fewer than 50 pool clusters have maximum ICDR >= k."""
    n = int((pool.ymax >= k).sum())
    return ("powered" if n >= C()["gate_b_min_patients"] else "not powered"), n


def gate_e(fb):
    """D0014: gate (e) concerns boundary 0|1 only: best_cut(1, A) returned the source cut (no positive- or no negative-class
    patient in the audit) in < 5 % of the n = 100 draws. fb: (R, 4) boolean flags from run_draws; the other boundaries are
    counted and written (fb.mean(0)) but never gated. Returns (pass, share at 0|1)."""
    share = float(np.asarray(fb)[:, 0].mean())
    return bool(share < C()["gate_e_max_fallback_share"]), share


def result_rows(stratum, n, pt, nb, gate_b_state=None):
    """Long table of one (stratum, n) cell. Output rules of C7: the 1|2 boundary appears only as the cut value (no dL2, dSe2,
    dSp2); clinical reading = chg01 (0|1 crossings) and chg_any (aggregate), per 1,000 patients; p_two only for the H1 contrast
    (rule_n, dL1); the 3|4 and 2|3 harm panel carries intervals and no test."""
    rules = pt["rules"]
    lo95, hi95 = ci(nb["stats"], C()["ci_level"])
    lo90, hi90 = ci(nb["stats"], C()["equiv_level"])
    rows = []
    for k in (1, 3, 4):
        rows.append(dict(stratum=stratum, n=n, rule="shipped", quantity=f"L_shipped_{k}", est=float(pt["L_ship"][k - 1])))
    for i, rule in enumerate(rules):
        if rule == "shipped":
            continue
        for j, name in enumerate(STAT):
            if name in ("dL2", "dSe2", "dSp2"):
                continue
            row = dict(stratum=stratum, n=n, rule=rule, quantity=name, est=float(pt["est"][i, j]), mc_se=float(pt["mc_se"][i, j]),
                       lo=float(lo95[i, j]), hi=float(hi95[i, j]), lo90=float(lo90[i, j]), hi90=float(hi90[i, j]))
            if rule == "rule_n" and name == "dL1":
                row["p_two"] = p_two_sided(nb["stats"][:, i, j])
            if gate_b_state and name[-1] in "34" and name.startswith("d") and name != "dQWK":
                row["gate_b"] = gate_b_state[int(name[-1])]
            rows.append(row)
        for k in (1, 2, 3, 4):
            rows.append(dict(stratum=stratum, n=n, rule=rule, quantity=f"cut_t{k}", est=float(pt["cut_mean"][i, k - 1])))
    # contrasts between two rules (PREREG 3.6 secondary and 3.7): same per-draw / per-resample scheme, no test
    for a_, b_, label in (("refit_free", "rule_n", "refit_free_minus_rule_n"), ("rule_t1", "rule_n", "rule_t1_minus_rule_n")):
        if a_ in rules and b_ in rules:
            ia, ib = rules.index(a_), rules.index(b_)
            for j, name in enumerate(STAT):
                if name in ("dL2", "dSe2", "dSp2", "chg_any", "chg01") or (label.startswith("refit") and name not in ("dSe3", "dSe4", "dL1", "dL3", "dL4")):
                    continue
                x = nb["stats"][:, ia, j] - nb["stats"][:, ib, j]
                l_, h_ = ci(x, C()["ci_level"])
                rows.append(dict(stratum=stratum, n=n, rule=label, quantity=name, est=float(pt["est"][ia, j] - pt["est"][ib, j]), lo=float(l_), hi=float(h_)))
    return rows

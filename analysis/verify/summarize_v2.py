# Verification script, run at commits up to bf8a479 / 8906626 (before CF-H2, 2f4664d). It reads the H2 p-value that CF-H2 removed (D0015: H2 descriptive);
# to rerun it, check out bf8a479 (git worktree). The saved outputs in runs/verify-h2-v4*/ and runs/verify-v2-*/ come from that code.
"""Summaries of the round-2 constructed-data verification (reads runs/verify-v2-* and runs/verify-h2-v2; writes runs/verify-v2-summary/).
    python analysis/verify/summarize_v2.py"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src", "run"))
import design as G  # noqa: E402
from freeze import write_meta  # noqa: E402

OUT = os.path.join(ROOT, "runs", "verify-v4-summary" if os.environ.get("V4") else "verify-v2-summary")   # V4=1: production decision rule (B = 1,000, R_in = 10)
os.makedirs(OUT, exist_ok=True)
ALPHA = 0.05
STAR = {"DeepDRiD": 0.49, "mBRSET": 0.61, "Nikon": 0.96, "Canon": 0.96}
ALT = {"DeepDRiD": 1.5, "mBRSET": 1.5, "Nikon": 2.0, "Canon": 2.0}
NAME = {"DeepDRiD": "DeepDRiD", "mBRSET": "mBRSET", "Nikon": "BRSET-Nikon", "Canon": "BRSET-Canon"}


def se(p, n):
    return float(np.sqrt(max(p * (1 - p), 1e-12) / n))


def load(stratum, delta):
    base, suf = (("verify-v4-cover", "_B1000_Rin10") if os.environ.get("V4") else ("verify-v2-cover", ""))
    d = os.path.join(ROOT, "runs", base, f"{stratum}_d{delta:g}{suf}")
    if not os.path.exists(os.path.join(d, "meta.json")):
        d = os.path.join(ROOT, "runs", base, f"{stratum}_d{delta:.1f}{suf}")
    if not os.path.exists(os.path.join(d, "meta.json")):
        return None, None, None
    return pd.read_csv(os.path.join(d, "truth.csv")), pd.read_csv(os.path.join(d, "reps.csv")), json.load(open(os.path.join(d, "meta.json")))


def coverage():
    rows = []
    for s in STAR:
        for tag, dl in (("null_boundary", STAR[s]), ("plausible", ALT[s])):
            t, r, m = load(s, dl)
            if t is None:
                continue
            reps = r.rep.nunique()
            for (rule, k), g in r.groupby(["rule", "boundary"]):
                tr = t[(t.rule == rule) & (t.boundary == k)].iloc[0]
                cov = float(((g.lo <= tr.truth) & (g.hi >= tr.truth)).mean())
                rows.append(dict(stratum=NAME[s], world=tag, delta=dl, reps=reps, rule=rule, boundary=k, truth=tr.truth, truth_mc_se=tr.truth_mc_se, mean_est=g.est.mean(),
                                 bias=g.est.mean() - tr.truth, coverage=cov, coverage_mc_se=se(cov, len(g)), in_target=bool(0.93 <= cov <= 0.97),
                                 within_2se=bool(cov + 2 * se(cov, len(g)) >= 0.93 and cov - 2 * se(cov, len(g)) <= 0.97), mean_width=float((g.hi - g.lo).mean())))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "coverage.csv"), index=False)
    return df


def h1():
    out = []
    P = {}
    for tag, fam in (("null_boundary", STAR), ("plausible", ALT)):
        for s, dl in fam.items():
            t, r, m = load(s, dl)
            if r is None:
                continue
            x = r[(r.rule == "rule_n") & (r.boundary == 1)].sort_values("rep")
            P[(tag, s)] = (x.p.values, x.est.values)
            rej = x.p.values <= ALPHA
            ben, harm = float((rej & (x.est.values < 0)).mean()), float((rej & (x.est.values > 0)).mean())
            out.append(dict(world=tag, what="per-stratum two-sided rejection at 0.05 (unadjusted)", stratum=NAME[s], value=float(rej.mean()), mc_se=se(float(rej.mean()), len(x)),
                            reps=len(x), beneficial=ben, harm=harm,
                            truth_delta=float(t[(t.rule == "rule_n") & (t.boundary == 1)].truth.iloc[0]),
                            mean_fallback_share=m.get("mean_fallback_share")))

    def fam_rates(label, assign):
        if not all(k in P for k in assign):
            return
        m = min(len(P[k][0]) for k in assign)
        strata = [s for _, s in assign]
        pm = np.column_stack([P[k][0][:m] for k in assign])
        em = np.column_stack([P[k][1][:m] for k in assign])
        rej = np.array([G.holm(row, ALPHA) for row in pm])
        ben = rej & (em < 0)
        idx_other = [i for i, s in enumerate(strata) if s in ("mBRSET", "DeepDRiD")]
        passed = (ben.sum(1) >= 3) & ben[:, idx_other].any(1)
        any_rej = rej.any(1)
        out.append(dict(world=label, what="Holm over 4: P(at least one rejection)", stratum="all", value=float(any_rej.mean()), mc_se=se(float(any_rej.mean()), m), reps=m))
        out.append(dict(world=label, what="paper-level pass (>= 3 beneficial incl. mBRSET or DeepDRiD)", stratum="all", value=float(passed.mean()), mc_se=se(float(passed.mean()), m), reps=m))
        for i, s in enumerate(strata):
            out.append(dict(world=label, what="Holm-adjusted beneficial rejection", stratum=NAME[s], value=float(ben[:, i].mean()), mc_se=se(float(ben[:, i].mean()), m), reps=m))
    sts = list(STAR)
    fam_rates("W_null (all four at their boundary null)", [("null_boundary", s) for s in sts])
    fam_rates("W_alt (all four at the plausible shift)", [("plausible", s) for s in sts])
    fam_rates("W_shared_BRSET (both BRSET strata share the plausible shift 2.0; mBRSET and DeepDRiD at their boundary null)",
              [("plausible", s) if s in ("Canon", "Nikon") else ("null_boundary", s) for s in sts])
    df = pd.DataFrame(out)
    df.to_csv(os.path.join(OUT, "h1_holm.csv"), index=False)
    return df


def h2():
    p = os.path.join(ROOT, "runs", "verify-h2-v2", "h2.csv")
    if not os.path.exists(p):
        return None
    r = pd.read_csv(p)
    rows = []
    for w, g in r.groupby("world"):
        v = float((g.p <= ALPHA).mean())
        rows.append(dict(world=w, reps=len(g), reject_rate_two_sided_0_05=v, mc_se=se(v, len(g)), mean_D=float(g.est.mean()), sd_D=float(g.est.std(ddof=1)),
                         ci_coverage_of_zero=float(((g.lo <= 0) & (g.hi >= 0)).mean()), mean_severe_clusters=float(g.severe_clusters.mean())))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "h2.csv"), index=False)
    return df


def cost():
    p = os.path.join(ROOT, "runs", "verify-v2-prod", "cost.csv")
    if not os.path.exists(p):
        return None
    c = pd.read_csv(p)
    c.to_csv(os.path.join(OUT, "cost.csv"), index=False)
    return c


if __name__ == "__main__":
    pd.set_option("display.width", 250, "display.max_colwidth", 100)
    cv = coverage()
    print(cv[(cv.rule == "rule_n") & (cv.boundary == 1)].round(4).to_string(index=False))
    print(cv[cv.boundary != 1].groupby(["stratum", "world"]).coverage.agg(["min", "mean", "max"]).round(3))
    print(h1().round(4).to_string(index=False))
    for f in (h2, cost):
        x = f()
        if x is not None:
            print(x.round(3).to_string(index=False))
    write_meta(OUT, 0, [], dict(synthetic=True))

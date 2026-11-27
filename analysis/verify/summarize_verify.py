"""Summaries of the constructed-data verification runs (reads runs/verify-*/ only; writes runs/verify-summary/).
    python analysis/verify/summarize_verify.py"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src", "run"))
import design as G  # noqa: E402
from freeze import write_meta  # noqa: E402

OUT = os.path.join(ROOT, "runs", "verify-summary")
os.makedirs(OUT, exist_ok=True)
ALPHA = 0.025


def mcse(p, n):
    return float(np.sqrt(max(p * (1 - p), 1e-12) / n))


def h1_dirs():
    for d in sorted(glob.glob(os.path.join(ROOT, "runs", "verify-h1", "*_d*_R*"))):
        if os.path.exists(os.path.join(d, "meta.json")):
            name = os.path.basename(d)
            s, dl, R = name.split("_")
            yield d, s, float(dl[1:]), int(R[1:])


def recoverability():
    rows, rej, rank = [], [], []
    for d, s, delta, R in h1_dirs():
        t = pd.read_csv(os.path.join(d, "truth.csv"))
        r = pd.read_csv(os.path.join(d, "reps.csv"))
        reps = r.rep.nunique()
        for (rule, k), g in r.groupby(["rule", "boundary"]):
            tr = t[(t.rule == rule) & (t.boundary == k)].iloc[0]
            cov = float(((g.lo <= tr.truth) & (g.hi >= tr.truth)).mean())
            rows.append(dict(stratum=s, delta=delta, R=R, reps=reps, rule=rule, boundary=k, truth=tr.truth, truth_mc_se=tr.truth_mc_se, mean_est=g.est.mean(),
                             bias=g.est.mean() - tr.truth, bias_mc_se=g.est.std(ddof=1) / np.sqrt(len(g)), sd_est=g.est.std(ddof=1), coverage=cov,
                             coverage_mc_se=mcse(cov, len(g)), mean_width=float((g.hi - g.lo).mean()), reject_rate_p_le_025=float((g.p <= ALPHA).mean())))
        for rule in ("rule_n", "refit_free"):
            tt = t[t.rule == rule].sort_values("boundary").truth.values
            es = r[r.rule == rule].pivot(index="rep", columns="boundary", values="est").values
            rk = [spearmanr(e, tt)[0] for e in es if np.isfinite(e).all() and np.ptp(e) > 0]
            rank.append(dict(stratum=s, delta=delta, R=R, rule=rule, truth_order=" < ".join(f"{k}" for k in np.argsort(tt) + 1),
                             share_best_boundary_correct=float((np.argmin(es, 1) == np.argmin(tt)).mean()), mean_spearman=float(np.nanmean(rk))))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "recoverability.csv"), index=False)
    pd.DataFrame(rank).to_csv(os.path.join(OUT, "ranking.csv"), index=False)
    return pd.DataFrame(rows), pd.DataFrame(rank)


def h1_and_holm(rec):
    """Type I / power of the per-stratum H1 test and the Holm family and paper-level rule across the four strata."""
    star = {"DeepDRiD": 0.49, "mBRSET": 0.61, "Nikon": 0.96, "Canon": 0.96}
    alt = {"DeepDRiD": 1.5, "mBRSET": 1.5, "Nikon": 2.0, "Canon": 2.0}
    null0 = {s: 0.0 for s in star}

    def pv(s, delta, R=150):
        p = os.path.join(ROOT, "runs", "verify-h1", f"{s}_d{delta:g}_R{R}", "reps.csv")
        if not os.path.exists(p):
            return None
        r = pd.read_csv(p)
        r = r[(r.rule == "rule_n") & (r.boundary == 1)].sort_values("rep")
        return r.p.values
    out = []
    for fam_name, fam in (("null_boundary(delta*)", star), ("null_zero_shift(delta=0)", null0), ("plausible_shift", alt)):
        P = {s: pv(s, d) for s, d in fam.items()}
        for s, p in P.items():
            if p is not None:
                out.append(dict(family=fam_name, what=f"per-stratum rejection at one-sided {ALPHA} (unadjusted)", stratum=s, value=float((p <= ALPHA).mean()), mc_se=mcse(float((p <= ALPHA).mean()), len(p)), reps=len(p)))
        if all(v is not None for v in P.values()):
            m = min(len(v) for v in P.values())
            M = np.column_stack([P[s][:m] for s in fam])
            rej = np.array([G.holm(row, ALPHA) for row in M])
            fw = float((rej.sum(1) >= 1).mean())
            ps = float((rej.sum(1) >= 3).mean())
            out.append(dict(family=fam_name, what="Holm over 4 strata: P(at least one rejection)", stratum="all", value=fw, mc_se=mcse(fw, m), reps=m))
            out.append(dict(family=fam_name, what="paper-level pass (>= 3 of 4 rejected)", stratum="all", value=ps, mc_se=mcse(ps, m), reps=m))
            for j, s in enumerate(fam):
                v = float(rej[:, j].mean())
                out.append(dict(family=fam_name, what="Holm-adjusted rejection per stratum", stratum=s, value=v, mc_se=mcse(v, m), reps=m))
    # mixed family: one real shift (Canon at its plausible shift), three strata at their boundary null
    mixed = {"DeepDRiD": 0.49, "mBRSET": 0.61, "Nikon": 0.96, "Canon": 2.0}
    P = {s: pv(s, d) for s, d in mixed.items()}
    if all(v is not None for v in P.values()):
        m = min(len(v) for v in P.values())
        M = np.column_stack([P[s][:m] for s in mixed])
        rej = np.array([G.holm(row, ALPHA) for row in M])
        for what, val in (("mixed (Canon real, three at delta*): P(at least one of the three nulls rejected)", float((rej[:, :3].sum(1) >= 1).mean())),
                          ("mixed: paper-level false pass (>= 3 of 4)", float((rej.sum(1) >= 3).mean()))):
            out.append(dict(family="mixed", what=what, stratum="all", value=val, mc_se=mcse(val, m), reps=m))
    df = pd.DataFrame(out)
    df.to_csv(os.path.join(OUT, "h1_holm.csv"), index=False)
    return df


def h2():
    p = os.path.join(ROOT, "runs", "verify-h2", "reps.csv")
    if not os.path.exists(p):
        return None
    r = pd.read_csv(p)
    rows = []
    for w, g in r.groupby("world"):
        for col, lab in (("p_two", "two-sided 0.05"), ("p_greater", "one-sided 0.025 (refit_free under-grades more)")):
            a = 0.05 if col == "p_two" else 0.025
            v = float((g[col] <= a).mean())
            rows.append(dict(world=w, test=lab, reject_rate=v, mc_se=mcse(v, len(g)), reps=len(g), mean_severe_patients=float(g.severe_patients.mean()),
                             min_severe=int(g.severe_patients.min()), mean_diff=float(g.mean_diff.mean())))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "h2.csv"), index=False)
    return df


def accept():
    p = os.path.join(ROOT, "runs", "verify-accept", "accept.csv")
    if not os.path.exists(p):
        return None
    a = pd.read_csv(p)
    a["fa_upper_2se"] = a.false_accept_given_null + 2 * a.fa_se
    return a


def gateb():
    p = os.path.join(ROOT, "runs", "verify-gateb", "gateb.csv")
    if not os.path.exists(p):
        return None
    g = pd.read_csv(p)
    s = g.groupby(["case", "N", "rule", "boundary"]).agg(reps=("rep", "nunique"), mean_severe=("n_severe", "mean"), min_severe=("n_severe", "min"), max_severe=("n_severe", "max"),
                                                       share_powered=("gate_b", lambda x: float((x == "powered").mean())), width=("width", "mean"),
                                                       detects_harm=("detects_harm", "mean"), detects_gain=("detects_gain", "mean")).reset_index()
    s.to_csv(os.path.join(OUT, "gateb_summary.csv"), index=False)
    return s


if __name__ == "__main__":
    rec, rank = recoverability()
    pd.set_option("display.width", 250)
    print(rec[(rec.rule.isin(["rule_n"])) & (rec.boundary == 1)].round(4).to_string(index=False))
    print(rank.round(3).to_string(index=False))
    print(h1_and_holm(rec).round(4).to_string(index=False))
    for f in (h2, gateb):
        x = f()
        if x is not None:
            print(x.round(4).to_string(index=False))
    write_meta(OUT, 0, [], dict(synthetic=True))

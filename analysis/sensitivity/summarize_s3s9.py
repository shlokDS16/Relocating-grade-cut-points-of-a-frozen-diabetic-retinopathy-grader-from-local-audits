"""Summary table of S3a-S9 beside the primary: runs/sens-summary-2026-11-25/S3S9.csv. Columns: item, stratum, rule, quantity, primary_est,
primary_lo, primary_hi (runs/confirm-2026-11-25), sens_est, sens_lo, sens_hi (nested 95 %), sens_mc_se, note. Aggregates only (results.csv,
h1_h2.json, gates.json of aggregate run outputs); no p-values. Usage: python analysis/sensitivity/summarize_s3s9.py"""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "runs" / "sens-summary-2026-11-25"
CF = pd.read_csv(ROOT / "runs" / "confirm-2026-11-25" / "results.csv", float_precision="round_trip")
CONF_H = json.loads((ROOT / "runs" / "confirm-2026-11-25" / "h1_h2.json").read_text())
ALL = ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"]


def cf(stratum, rule, q, n=100):
    x = CF[(CF.stratum == stratum) & (CF.rule == rule) & (CF.quantity == q) & (CF.n == n)]
    return (float(x.est.iloc[0]), float(x.lo.iloc[0]), float(x.hi.iloc[0]), float(x.mc_se.iloc[0])) if len(x) else (None,) * 4


def load(item):
    d = ROOT / "runs" / f"sens-{item}-2026-11-25"
    return pd.read_csv(d / "results.csv", float_precision="round_trip"), json.loads((d / "h1_h2.json").read_text()), json.loads((d / "gates.json").read_text())


def add(rows, item, stratum, rule, q, prim, sens, note=""):
    rows.append(dict(item=item, stratum=stratum, rule=rule, quantity=q, primary_est=prim[0], primary_lo=prim[1], primary_hi=prim[2],
                     sens_est=sens[0], sens_lo=sens[1], sens_hi=sens[2], sens_mc_se=sens[3], note=note))


def main():
    rows = []
    for item in ("s3a", "s4"):
        res, h, g = load(item)
        for st in ALL:
            for rule, q in (("rule_n", "dL1"), ("rule_n", "dL3"), ("rule_n", "dL4")):
                add(rows, item, st, rule, q, cf(st, rule, q), cf_row(res, st, rule, q))
            if item == "s4":
                add(rows, item, st, "rule_n", "fallback_share_b01", (g[st]["primary"]["fallback_share_by_boundary"][0], None, None, None),
                    (g[st]["variant"]["fallback_share_by_boundary"][0], None, None, None), "share of the 1,000 n = 100 draws that kept the source cut")
    res, h, g = load("s5")
    p, s = CONF_H["h2"], h["h2"]
    add(rows, "s5", "BRSET", "refit_free_minus_rule_n", "D_hat", (p["est"], p["lo"], p["hi"], p["mc_se"]), (s["est"], s["lo"], s["hi"], s["mc_se"]), "under-grading defined as g < 3 for y >= 3")
    res, h, g = load("s6")
    for st in ("BRSET-Canon", "BRSET-Nikon"):
        for rule, q in (("rule_n", "dL1"), ("refit_free", "dL3"), ("refit_free", "dL4"), ("rule_n", "dL3"), ("rule_n", "dL4")):
            add(rows, "s6", st, rule, q, cf(st, rule, q), cf_row(res, st, rule, q), "R_point 3,000; primary R_point 1,000")
    s = h["h2"]
    p = CONF_H["h2"]
    add(rows, "s6", "BRSET", "refit_free_minus_rule_n", "D_hat", (p["est"], p["lo"], p["hi"], p["mc_se"]), (s["est"], s["lo"], s["hi"], s["mc_se"]), "R_point 3,000")
    res, h, g = load("s7")
    for lab in sorted(set(res.stratum)):
        ev = lab.split("<-")[0]
        for rule in ("rule_n", "refit_free"):
            for q in ("dL1", "dL3", "dL4", "dU"):
                add(rows, "s7", lab, rule, q, cf(ev, rule, q), cf_row(res, lab, rule, q), "audit from the other camera (evaluation <- audit)")
    for st in ALL:
        for n in (25, 50, 200):
            add(rows, "s8", st, "rule_n", f"dL1_n{n}", cf(st, "rule_n", "dL1", n), cf(st, "rule_n", "dL1", n),
                "from the confirmatory results.csv; primary column repeats the same row" + ("; few held-out clusters at n = 200" if st == "DeepDRiD" and n == 200 else ""))
        add(rows, "s9", st, "rule_t1", "dL1", cf(st, "rule_n", "dL1"), cf(st, "rule_t1", "dL1"), "rule_t1 versus rule_n at 0|1: same t1 by construction")
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "S3S9.csv", index=False, float_format="%.6g")
    print(f"wrote {OUT / 'S3S9.csv'}: {len(df)} rows")


def cf_row(res, stratum, rule, q, n=100):
    x = res[(res.stratum == stratum) & (res.rule == rule) & (res.quantity == q) & (res.n == n)]
    return (float(x.est.iloc[0]), float(x.lo.iloc[0]), float(x.hi.iloc[0]), float(x.mc_se.iloc[0]))


if __name__ == "__main__":
    main()

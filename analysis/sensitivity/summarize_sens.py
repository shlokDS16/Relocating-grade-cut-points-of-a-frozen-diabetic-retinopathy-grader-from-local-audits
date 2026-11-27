"""Summary table of S1 / S2 beside the primary: runs/sens-summary-2026-11-25/S1S2.csv. Columns: family, grader, stratum, dL_n100, ci_lo,
ci_hi (nested 95 %), gate_a, gate_e, gate_ok. Reads aggregate run outputs only (results.csv, gates.json, meta.json). No p-values.
Usage: python analysis/sensitivity/summarize_sens.py"""
import glob
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "runs" / "sens-summary-2026-11-25"


def rows_of(d, grader, family):
    res = pd.read_csv(d / "results.csv")
    gates = json.loads((d / "gates.json").read_text())["gates"]
    sub = res[(res.rule == "rule_n") & (res.quantity == "dL1") & (res.n == 100)]
    out = []
    for r in sub.itertuples(index=False):
        g = gates[r.stratum]
        out.append(dict(family=family, grader=grader, stratum=r.stratum, dL_n100=r.est, ci_lo=r.lo, ci_hi=r.hi, gate_a=g["gate_a"], gate_e=g.get("gate_e"),
                        gate_ok=bool(g["gate_a"] and g.get("gate_e", False))))
    return out


def main():
    rows = rows_of(ROOT / "runs" / "confirm-2026-11-25", "convnext_tiny__pooled_public__s0 (primary)", "primary")
    for d in sorted(glob.glob(str(ROOT / "runs" / "sens-*-2026-11-25"))):
        d = Path(d)
        if not (d / "meta.json").exists() or not (d / "h1_h2.json").exists():
            continue
        meta = json.loads((d / "meta.json").read_text())
        if meta.get("item"):          # S3a-S7 runs (run_sens_s3s9.py) belong to S3S9.csv
            continue
        run_id = meta["sens_run_id"]
        rows += rows_of(d, run_id, "S1" if run_id.startswith("convnext_tiny__") else "S2")
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "S1S2.csv", index=False, float_format="%.6g")
    print(f"wrote {OUT / 'S1S2.csv'}: {len(df)} rows, {df.grader.nunique() - 1} sensitivity graders")


if __name__ == "__main__":
    main()

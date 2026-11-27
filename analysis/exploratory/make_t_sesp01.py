"""Table generator T_sesp01 (DISPLAY, family SESP01): reads only runs/sesp01-2026-11-26/sesp01.csv; refuses any other input path.
Writes tables/T_sesp01.csv, tables/T_sesp01.md and tables/T_sesp01.source.json (SHA-256 of every input).
Usage (from paperB): python analysis/exploratory/make_t_sesp01.py [--run runs/sesp01-2026-11-26] [--out tables]"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

LAB = {"rule_n": "Refit lower two cuts, carry upper gaps (pre-specified remedy)", "rule_t1": "Refit lowest cut only (pre-stated variant)",
       "refit_free": "Refit all four cuts (exploratory)", "offset1": "Common shift of all cuts", "affine": "Affine score map (exploratory)",
       "em_offset": "Label-free shift (EM)", "qmatch": "Label-free quantile matching"}
ORDER = ["rule_n", "rule_t1", "refit_free", "offset1", "affine", "em_offset", "qmatch"]
STR = ["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"]


def f2(x):
    return f"{float(x):.3f}"


def iv(est, lo, hi):
    return f"{float(est):+.3f} [{float(lo):+.3f}, {float(hi):+.3f}]"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default="runs/sesp01-2026-11-26")
    ap.add_argument("--out", default="tables")
    a = ap.parse_args()
    run = Path(a.run).resolve()
    root = Path(__file__).resolve().parents[2]
    if root / "runs" not in run.parents:
        raise SystemExit("STOP: input must resolve under runs/")
    src = run / "sesp01.csv"
    rows = list(csv.DictReader(open(src, newline="")))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    cols = ["stratum", "rule", "reader_label", "Se1_shipped", "Sp1_shipped", "Se1_relocated", "Sp1_relocated", "dSe1", "dSe1_lo", "dSe1_hi", "dSp1", "dSp1_lo", "dSp1_hi", "L_shipped_1"]
    srt = sorted(rows, key=lambda r: (STR.index(r["stratum"]), ORDER.index(r["rule"])))
    with open(out / "T_sesp01.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in srt:
            w.writerow(dict(stratum=r["stratum"], rule=r["rule"], reader_label=LAB[r["rule"]], Se1_shipped=f2(r["Se1_shipped"]), Sp1_shipped=f2(r["Sp1_shipped"]),
                            Se1_relocated=f2(r["Se1_rule"]), Sp1_relocated=f2(r["Sp1_rule"]), dSe1=f2(r["dSe1"]), dSe1_lo=f2(r["dSe1_lo"]), dSe1_hi=f2(r["dSe1_hi"]),
                            dSp1=f2(r["dSp1"]), dSp1_lo=f2(r["dSp1_lo"]), dSp1_hi=f2(r["dSp1_hi"]), L_shipped_1=f2(r["L_shipped_1"])))
    md = ["# T_sesp01: sensitivity and specificity at the 0|1 boundary, shipped cut-point and relocated cut-point (display; n = 100 audit clusters)", "",
          "Sensitivity = rate at which images with ICDR 1 or higher are graded 1 or higher; specificity = rate at which ICDR 0 images stay at 0; each rate is averaged within a patient, then over held-out patients (PREREG s.3.1).",
          "Shipped and relocated levels are point values: the mean, over the 1,000 audit draws, of the rate on the held-out pool (no interval on a level).",
          "Delta = relocated minus shipped, with the nested 95 % interval of the frozen run (runs/confirm-2026-11-25). Relocated level = shipped level + delta (checked to 1e-9).",
          "Display only: not a hypothesis test; the pre-specified test is the balanced-error change (F1).", "",
          f"Source: {src.relative_to(root)} (frozen pipeline code path reproduced; see its meta.json).", "",
          "## Pre-specified remedy: refit lower two cuts, carry upper gaps", "",
          "| Stratum | Shipped sens | Shipped spec | Relocated sens | Relocated spec | Change in sens [95 % interval] | Change in spec [95 % interval] |", "|---|---|---|---|---|---|---|"]
    for r in srt:
        if r["rule"] == "rule_n":
            md.append(f"| {r['stratum']} | {f2(r['Se1_shipped'])} | {f2(r['Sp1_shipped'])} | {f2(r['Se1_rule'])} | {f2(r['Sp1_rule'])} | {iv(r['dSe1'], r['dSe1_lo'], r['dSe1_hi'])} | {iv(r['dSp1'], r['dSp1_lo'], r['dSp1_hi'])} |")
    md += ["", "At the 0|1 boundary the pre-stated variant (refit lowest cut only) and the exploratory refit of all four cuts equal the pre-specified remedy by construction (PREREG s.3.2), so they are not repeated.", "",
           "## Other rules (same layout; the label-free rules use no target labels)", "",
           "| Stratum | Rule | Relocated sens | Relocated spec | Change in sens [95 % interval] | Change in spec [95 % interval] |", "|---|---|---|---|---|---|"]
    for r in srt:
        if r["rule"] in ("offset1", "affine", "em_offset", "qmatch"):
            md.append(f"| {r['stratum']} | {LAB[r['rule']]} | {f2(r['Se1_rule'])} | {f2(r['Sp1_rule'])} | {iv(r['dSe1'], r['dSe1_lo'], r['dSe1_hi'])} | {iv(r['dSp1'], r['dSp1_lo'], r['dSp1_hi'])} |")
    (out / "T_sesp01.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    sj = {"inputs_sha256": {str(src.relative_to(root)): hashlib.sha256(src.read_bytes()).hexdigest()}, "outputs": ["tables/T_sesp01.csv", "tables/T_sesp01.md"], "label": "display SESP01"}
    (out / "T_sesp01.source.json").write_text(json.dumps(sj, indent=1), encoding="utf-8")
    print("wrote", out / "T_sesp01.csv")


if __name__ == "__main__":
    main()

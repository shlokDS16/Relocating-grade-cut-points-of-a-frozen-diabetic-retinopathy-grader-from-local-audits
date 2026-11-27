"""Tables T1-T7 (CSV + Markdown) in tables/. Every number comes from tables/summary.csv (ledger key in the source column), runs/ files named in the
source column, or results/frozen/pool_counts.csv. Counts of 1 to 10 are written S. Run: PYTHONIOENCODING=utf-8 python src/tables/make_tables.py"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "figures"))
from style import Ledger, read_run_csv, register_frozen, STRATA, sup, ENTITY, RULE_ORDER8, MARGIN  # noqa: E402

L = Ledger()
TAB = ROOT / "tables"
LAB = {k: v["label"] for k, v in ENTITY.items()}
ST = list(STRATA)


def out(name, header, rows, note, md_title):
    with open(TAB / (name + ".csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    md = ["# %s" % md_title, "", "| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        md.append("| " + " | ".join(str(x).replace("|", "\\|") for x in r) + " |")
    md += ["", note, ""]
    (TAB / (name + ".md")).write_text("\n".join(md), encoding="utf-8")
    print("wrote", name, len(rows), "rows")


def f3(x):
    return "%.3f" % x


def ci0(k):
    return "{:,}".format(int(round(L.v(k))))


def ci(k, neg=False):
    lo, hi, v = L.v(k, "ci_lo"), L.v(k, "ci_hi"), L.v(k)
    if neg:
        v, lo, hi = -v, -hi, -lo
    return "%.3f [%.3f, %.3f]" % (v, lo, hi)


# ---------------- T1 datasets and strata
dev = {"BRSET-Canon": ("Canon camera", "BRSET 1.0.2"), "BRSET-Nikon": ("Nikon camera", "BRSET 1.0.2"),
       "mBRSET": ("handheld device", "mBRSET 1.0"), "DeepDRiD": ("regular fundus camera", "DeepDRiD")}
rows = []
for tok, nm, lab in ST:
    rows.append([nm, dev[nm][1], "target stratum (confirmatory)", dev[nm][0], "ICDR 0 to 4 (one labelling)", sup(L.v("t1.pool.%s.scored_clusters" % tok)), sup(L.v("t1.pool.%s.images" % tok)),
                 "ledger t1.pool.<stratum>.scored_clusters, .images; camera and scheme: research/DATA_INVENTORY.md"])
rows += [["DDR", "DDR", "grader training, selection, internal test", "retinal fundus", "ICDR 0 to 4", "not a target", ci0("t1.ddr.images") + " images (" + ci0("t1.ddr.n_ungradable") + " ungradable)", "ledger t1.ddr.images, t1.ddr.n_ungradable"],
         ["APTOS 2019", "APTOS 2019", "grader training and selection", "retinal fundus", "ICDR 0 to 4", "not a target", ci0("t1.aptos.images") + " images", "ledger t1.aptos.images"],
         ["IDRiD", "IDRiD", "grader training, selection, internal test", "retinal fundus", "ICDR 0 to 4", "not a target", ci0("t1.idrid.images") + " images", "ledger t1.idrid.images"]]
out("T_T1_datasets", ["Stratum or dataset", "Dataset", "Role", "Camera or device", "Grading scheme", "Patients in pool", "Images in pool", "Source"], rows,
    "Patients are patient clusters in the scored confirmatory pool; images are their images. S marks a count of 1 to 10. BRSET 1.0.2 and mBRSET 1.0 are credentialed; only aggregates are shown. Source datasets supplied the shipped grader and are not target strata.",
    "T1 Datasets and strata")

# ---------------- T2 analytic hierarchy
H = [["Confirmatory", "H1: pre-specified remedy, change in 0|1 balanced error against shipped", "patient cluster", "F1, 4 tests (one per stratum), Holm at 0.05",
      "The remedy lowers 0|1 balanced error beyond zero in a stratum; size read against the 0.05 margin without a test", "PREREG s.6; ledger family F1 (confirmatory)"],
     ["Pre-stated descriptive", "Pre-specified remedy at 2|3 and 3|4 (harm panel); H2 severe under-grading, refit all four cuts minus remedy", "patient cluster",
      "D-HARM, D-H2; no test, no adjusted p", "Direction and size with nested intervals; 2|3 and 3|4 only where the class count is adequate (DeepDRiD 3|4 has a low class count)", "PREREG s.3.7, s.6; ledger D-HARM, D-H2 (status exploratory)"],
     ["Sensitivity", "S1 and S2 eight graders; S3a equal image weight; S4 no end candidates; S5 alternative under-grading definition; S6 3,000 audit draws; S7 audit from the other camera; S8 audit size 25, 50, 200; S9 lowest cut only at 0|1",
      "patient cluster", "S1 to S9; no adjusted p", "Whether the primary reading holds when one analysis choice changes; S3b not run", "PREREG s.7; ledger families S1 to S9 (sensitivity)"],
     ["Exploratory comparators", "Refit all four cuts, affine score map, common shift, label-free shift, label-free quantile matching, constant majority grade at 0|1, 2|3, 3|4",
      "patient cluster", "X-COMP, D-SEC; no p", "Hypotheses for a later confirmatory study; never a remedy claim", "PREREG s.3.2, s.8; ledger X-COMP, D-SEC"],
     ["Exploratory associations", "X-MECH (gain against shipped error), X-DISC (discrimination against error left), X-CLIN (grade changes, severe under-grading, quadratic weighted kappa)",
      "grader by stratum cell; patient cluster for X-CLIN", "X-MECH, X-DISC, X-CLIN; no p, cells not independent", "Descriptive association only; no mechanism is identified",
      "ledger X-MECH, X-DISC, X-CLIN; runs/x-headroom-2026-11-25, runs/x-disc-2026-11-26"]]
out("T_T2_hierarchy", ["Tier", "Analysis", "Unit", "Family and correction", "Permitted claim", "Source"], H,
    "Tier names follow the pre-specified plan and the ledger status column. The 0.05 practical margin is a pre-specified reading, not a test.", "T2 Analytic hierarchy")

# ---------------- T3 H1 confirmatory
res = read_run_csv("confirm-2026-11-25/results.csv")
DEC = {"beneficial": "lower balanced error", "harm": "higher balanced error", "not rejected": "no rejection"}


def pfmt(tok, p):
    """mBRSET p values are Monte Carlo values (OUTCOME_P4 F5: four re-runs gave 0.012 to 0.026); print 'about 0.01', never three digits."""
    return "about 0.01" if tok == "mbrset" else "%.3f" % p


rows = []
for tok, nm, lab in ST:
    k = "h1.%s.b01.rule_n.n100.dL" % tok
    r90 = [x for x in res if x["stratum"] == nm and x["n"] == "100" and x["rule"] == "rule_n" and x["quantity"] == "dL1"][0]
    lo, hi = L.v(k, "ci_lo"), L.v(k, "ci_hi")
    reading = "whole interval above 0.05" if hi < -MARGIN else ("interval includes 0.05" if lo < -MARGIN else "whole interval below 0.05")
    rows.append([lab, f3(L.v("d.%s.b01.shipped.n100.L_shipped" % tok)), ci(k, neg=True), "[%.3f, %.3f]" % (-float(r90["hi90"]), -float(r90["lo90"])),
                 pfmt(tok, L.v(k + ".p_two")), pfmt(tok, L.v(k + ".p_holm")), DEC.get(L.s("h1.%s.b01.rule_n.n100.decision" % tok), L.s("h1.%s.b01.rule_n.n100.decision" % tok)), reading,
                 "ledger h1.%s.b01.rule_n.n100.{dL,dL.p_two,dL.p_holm,decision}, d.%s.b01.shipped.n100.L_shipped; 90 %% interval: runs/confirm-2026-11-25/results.csv (lo90, hi90)" % (tok, tok)])
out("T_T3_h1", ["Stratum", "Shipped 0|1 balanced error", "Gain (95 % interval)", "90 % interval", "p (two-sided)", "p (Holm)", "Balanced-error reading", "Against the 0.05 margin", "Source"], rows,
    "Gain = fall in 0|1 balanced error for the pre-specified remedy (refit lower two cuts, carry upper gaps) after an audit of 100 patients; intervals from the nested patient-cluster bootstrap (B = 1,000). Holm over four strata. The two BRSET strata share one site and one labeller.",
    "T3 H1, confirmatory")

# ---------------- T4 harm panel
rows = []
for tok, nm, lab in ST:
    for b, bl in (("b23", "2|3"), ("b34", "3|4")):
        kn = "d.%s.%s.rule_n.n100.dL" % (tok, b)
        kf = "x.%s.%s.refit_free.n100.dL" % (tok, b)
        gate = L.s(kn + ".gate_b") if kn + ".gate_b" in L.rows else ""
        rows.append([lab, bl, f3(L.v("d.%s.%s.shipped.n100.L_shipped" % (tok, b))), ci(kn), ci(kf), {"powered": "adequate class count", "not powered": "low class count"}.get(gate or "powered", gate),
                     "ledger %s, %s, d.%s.%s.shipped.n100.L_shipped" % (kn, kf, tok, b)])
for tok, nm, lab in ST:
    rows.append([lab, "severe images under-graded", "-", ci("x.%s.severe.rule_n.n100.dU" % tok), ci("x.%s.severe.refit_free.n100.dU" % tok), "",
                 "ledger x.%s.severe.{rule_n,refit_free}.n100.dU" % tok])
out("T_T4_harm", ["Stratum", "Boundary or outcome", "Shipped balanced error", "Pre-specified remedy: change (95 % interval)", "Refit all four cuts (exploratory): change (95 % interval)", "Class count", "Source"], rows,
    "Change = rule minus shipped; negative = lower error. The pre-specified remedy is pre-stated descriptive at 2|3 and 3|4; Refit all four cuts is exploratory. Severe rows: change in the share of severe images graded below their true grade.",
    "T4 Harm panel")

# ---------------- T5 all rules x boundaries
rows = []
for tok, nm, lab in ST:
    cells = [f3(L.v("d.%s.%s.shipped.n100.L_shipped" % (tok, b))) for b in ("b01", "b23", "b34")]
    rows.append([lab, LAB["shipped"]] + cells + ["ledger d.%s.{b01,b23,b34}.shipped.n100.L_shipped (level, not change)" % tok])
    for r in RULE_ORDER8:
        ks = []
        for b in ("b01", "b23", "b34"):
            if r == "rule_n":
                ks.append(("h1.%s.b01.rule_n.n100.dL" if b == "b01" else "d.%s." + b + ".rule_n.n100.dL") % tok)
            else:
                ks.append("x.%s.%s.%s.n100.dL" % (tok, b, r))
        rows.append([lab, LAB[r]] + [(ci(k) if L.has_ci(k) else f3(L.v(k)) + " [no interval]") for k in ks] + ["ledger " + "; ".join(ks)])
out("T_T5_rules_boundaries", ["Stratum", "Rule", "0|1", "2|3", "3|4", "Source"], rows,
    "Shipped row: balanced error level. Other rows: change in balanced error (rule minus shipped; negative = lower) with nested 95 % interval, n = 100 audited patients. DeepDRiD 3|4 has a low class count. Refit lowest cut only keeps the upper cut-points at shipped values (no interval).",
    "T5 All rules by boundary")

# ---------------- T6 sensitivity summary
s12 = read_run_csv("sens-summary-2026-11-25/S1S2.csv")
s39 = read_run_csv("sens-summary-2026-11-25/S3S9.csv")
rows = []
for tok, nm, lab in ST:
    g = [x for x in s12 if x["stratum"] == nm]
    exc = sum(1 for x in g if float(x["ci_hi"]) < 0)
    gains = [-float(x["dL_n100"]) for x in g]
    rows.append(["S1 and S2", lab, "eight graders (five ConvNeXt-T seeds, three other backbones)",
                 "0|1 gain %.3f to %.3f; interval excludes 0 for %d of %d graders" % (min(gains), max(gains), exc, len(g)), "runs/sens-summary-2026-11-25/S1S2.csv"])
for it, desc in (("s3a", "equal image weight"), ("s4", "no end candidates")):
    for tok, nm, lab in ST:
        m = [x for x in s39 if x["item"] == it and x["stratum"] == nm and x["quantity"] == "dL1"][0]
        rows.append([it[:2].upper() + it[2:], lab, desc, "0|1 change %.3f [%.3f, %.3f] against primary %.3f" % (float(m["sens_est"]), float(m["sens_lo"]), float(m["sens_hi"]), float(m["primary_est"])),
                     "runs/sens-summary-2026-11-25/S3S9.csv"])
m = [x for x in s39 if x["item"] == "s5"][0]
rows.append(["S5", "BRSET", "under-graded = predicted below 3 for true grade 3 or more",
             "difference %.3f [%.3f, %.3f] against primary %.3f" % (float(m["sens_est"]), float(m["sens_lo"]), float(m["sens_hi"]), float(m["primary_est"])),
             "ledger s5.brset.severe.refit_free_minus_rule_n.n100.mean_D; S3S9.csv"])
for nm in ("BRSET-Canon", "BRSET-Nikon"):
    m = [x for x in s39 if x["item"] == "s6" and x["stratum"] == nm and x["rule"] == "rule_n" and x["quantity"] == "dL1"][0]
    rows.append(["S6", nm, "3,000 audit draws", "0|1 change %.3f against primary %.3f (interval unchanged)" % (float(m["sens_est"]), float(m["primary_est"])), "S3S9.csv; ledger s6.*"])
    m = [x for x in s39 if x["item"] == "s7" and x["stratum"].startswith(nm) and x["rule"] == "rule_n" and x["quantity"] == "dL1"][0]
    rows.append(["S7", nm, "audit from the other camera",
                 "0|1 change %.3f [%.3f, %.3f] against primary %.3f" % (float(m["sens_est"]), float(m["sens_lo"]), float(m["sens_hi"]), float(m["primary_est"])), "S3S9.csv; ledger s7.*"])
for tok, nm, lab in ST:
    vals = [-L.v("s8.%s.b01.rule_n.n%d.dL" % (tok, n)) for n in (25, 50, 200)]
    incl0 = [n for n in (25, 50, 200) if L.v("s8.%s.b01.rule_n.n%d.dL" % (tok, n), "ci_hi") >= 0]
    rows.append(["S8", lab, "audit size 25, 50, 200", "0|1 gain %.3f, %.3f, %.3f; %s" % (vals[0], vals[1], vals[2], ("interval includes 0 at n = " + ", ".join(map(str, incl0))) if incl0 else "interval excludes 0 at every audit size"),
                 "ledger s8.%s.b01.rule_n.n{25,50,200}.dL" % tok])
    m = [x for x in s39 if x["item"] == "s9" and x["stratum"] == nm][0]
    rows.append(["S9", lab, "lowest cut only in place of the remedy at 0|1", "0|1 change %.3f, equal to the primary by construction" % float(m["sens_est"]),
                 "ledger s9.%s.b01.rule_t1.n100.dL" % tok])
rows.append(["S3b", "all", "patient-level classification by maximum image score", "not run", "research/DECISIONS.md"])
out("T_T6_sensitivity", ["Item", "Stratum", "Change made", "Result", "Source"], rows,
    "All items concern the pre-specified remedy unless stated; no adjusted p. Change = rule minus shipped (negative = lower error); gain = its negative.", "T6 Sensitivity analyses S1 to S9")

# ---------------- T7 clinical reading per 1,000
rows = []


def fmt(k, d):
    if L.has_ci(k):
        return "%.*f [%.*f, %.*f]" % (d, L.v(k), d, L.v(k, "ci_lo"), d, L.v(k, "ci_hi"))
    return "%.*f [no interval]" % (d, L.v(k))


for tok, nm, lab in ST:
    for r in RULE_ORDER8:
        ka, kb, kc = "x.%s.all.%s.n100.chg_any" % (tok, r), "x.%s.b01.%s.n100.chg01" % (tok, r), "x.%s.severe.%s.n100.dU" % (tok, r)
        rows.append([lab, LAB[r], fmt(ka, 0), fmt(kb, 0), fmt(kc, 3), "ledger %s; %s; %s" % (ka, kb, kc)])
out("T_T7_clinical", ["Stratum", "Rule", "Patients per 1,000 whose grade changes (any boundary)", "Patients per 1,000 whose 0|1 grade changes", "Change in share of severe images under-graded", "Source"], rows,
    "n = 100 audited patients; nested 95 % intervals; exploratory (X-CLIN). A patient's grade is the maximum predicted image grade. A grade change is not an error removed. No clinical-practice recommendation follows.",
    "T7 Clinical reading")

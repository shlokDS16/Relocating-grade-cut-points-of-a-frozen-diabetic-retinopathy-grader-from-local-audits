"""F1: design flow. Counts: ledger t1.pool.* (patient clusters and images per stratum pool; S for 1 to 10), constants from runs/confirm-2026-11-25/meta.json. Width 180 mm."""
import csv, json
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from style import apply_style, Ledger, finish, W2, INK, INK2, SZ, register_frozen, _register, RUNS, sup, STRATA, ST_COL

apply_style()
L = Ledger()
meta = json.load(open(_register(RUNS / "confirm-2026-11-25/meta.json"), encoding="utf-8"))["constants"]
fig = plt.figure(figsize=(W2, 4.6))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
NL = chr(10)


def box(x, y, w, h, text, fc="#F3F3F3", ec=INK2, bold_first=True, fs=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.0", fc=fc, ec=ec, lw=0.9))
    lines = text.split(NL)
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs or SZ["note"], color=INK, linespacing=1.25)


def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=10, lw=1.0, color=INK2, shrinkA=0, shrinkB=0))


box(22, 88, 56, 10, "Frozen grader (score bank): ICDR 0 to 4 score per image;" + NL + "shipped cut-points t1 to t4 (main grader; 7 more in sensitivity)")
bw = 22.5
for i, (tok, nm, lab) in enumerate(STRATA):
    x = 1.5 + i * 24.6
    arrow(50, 87.5, x + bw / 2, 77.5)
    ax.add_patch(FancyBboxPatch((x, 58), bw, 19, boxstyle="round,pad=0.25,rounding_size=1.0", fc="white", ec=ST_COL[nm], lw=1.8))
    ax.text(x + bw / 2, 72.5, lab, ha="center", va="center", fontsize=SZ["label"], fontweight="bold", color=INK)
    ax.text(x + bw / 2, 64.5, sup(L.v("t1.pool.%s.scored_clusters" % tok)) + " patients" + NL + sup(L.v("t1.pool.%s.images" % tok)) + " images", ha="center", va="center", fontsize=SZ["note"], color=INK, linespacing=1.3)
    ax.plot([x + bw / 2, x + bw / 2], [57.5, 55], color=INK2, lw=1.0)
ax.plot([13.0, 87.0], [55, 55], color=INK2, lw=1.0)
arrow(16.5, 55, 16.5, 51.5)
ax.text(50, 56.3, "", ha="center")
box(1.5, 36, 30, 15, "Audit draw" + NL + "n patients per stratum" + NL + "(25, 50, 100 = primary, 200)" + NL + "%s draws" % "{:,}".format(meta["R_point"]))
box(35, 36, 30, 15, "Nine rules relocate" + NL + "the cut-points from the audit" + NL + "(Methods table of rules;" + NL + "two use no labels)")
box(68.5, 36, 30, 15, "Held-out evaluation" + NL + "patients not in the audit" + NL + "balanced error at 0|1, 2|3, 3|4;" + NL + "grade changes; agreement")
arrow(31.8, 43.5, 34.7, 43.5); arrow(65.3, 43.5, 68.2, 43.5)
arrow(50, 35.5, 50, 29.5)
box(10, 12, 80, 17, "Inference" + NL + "nested patient-cluster bootstrap (B = %s, 95 %% intervals)" % "{:,}".format(meta["B"]) + NL + "confirmatory: 0|1 change, pre-specified remedy, Holm over four strata" + NL + "all other rules, boundaries and sensitivity analyses: descriptive or exploratory")
ax.text(50, 4, "Patients are the unit; image scores are aggregated per patient. S marks a count of 1 to 10.", ha="center", va="center", fontsize=SZ["note"], color=INK2)
finish(fig, "fig01_design", L, 177.1)

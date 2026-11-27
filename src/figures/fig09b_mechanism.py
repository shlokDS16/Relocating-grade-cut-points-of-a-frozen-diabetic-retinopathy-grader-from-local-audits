"""F9b (EXPLORATORY, X-MECH and X-DISC; descriptive, cells not independent, no test): (a) 0|1 gain of the pre-specified remedy against the shipped 0|1 error,
8 graders x 4 strata; (b) 0|1 error left after relocation per stratum; (c) threshold-free 0|1 discrimination (AUC for grade >= 1, whole target set of the dataset,
no camera split) against the 0|1 error left. Inputs: runs/x-headroom-2026-11-25/headroom.csv, runs/x-disc-2026-11-26/disc.csv + summary.json;
ledger x.mech.all.pearson_gain_on_L_ship. Width 180 mm."""
import json
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from style import (apply_style, Ledger, finish, W2, STRATA, ST_COL, BB_MK, INK, INK2, GRID, SZ, read_run_csv, panel_letter, _register, RUNS)

apply_style()
L = Ledger()
hr = read_run_csv("x-headroom-2026-11-25/headroom.csv")
disc = read_run_csv("x-disc-2026-11-26/disc.csv")
summ = json.load(open(_register(RUNS / "x-disc-2026-11-26/summary.json"), encoding="utf-8"))
rho = summ["associations"]["all_32_cells"]["spearman_auc_k1_vs_L_after_01"]
rho_n = summ["associations"]["all_32_cells"]["n_cells"]
pear = L.v("x.mech.all.pearson_gain_on_L_ship")
bb = lambda g: g.split("__")[0]
fig = plt.figure(figsize=(W2, 3.9))
axa = fig.add_axes([0.075, 0.27, 0.26, 0.60])
axb = fig.add_axes([0.435, 0.27, 0.205, 0.60])
axc = fig.add_axes([0.745, 0.27, 0.235, 0.60])
for r in hr:
    st, mk = r["stratum"], BB_MK[bb(r["grader"])][0]
    kw = dict(ls="none", marker=mk, ms=5.0, mfc=ST_COL[st], mec="black", mew=0.4, zorder=3)
    axa.plot([float(r["L_ship"])], [float(r["gain"])], **kw)
axa.plot([0, 0.55], [0, 0.55], color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1)
axa.text(0.515, 0.07, "dashed: gain equals" + chr(10) + "shipped error", fontsize=SZ["note"], color=INK2, ha="right", va="center")
axa.set_xlim(0.15, 0.52); axa.set_ylim(-0.02, 0.38)
axa.set_xlabel("Shipped 0|1 balanced error"); axa.set_ylabel("0|1 gain of the pre-specified remedy")
axa.text(0.03, 0.97, "Pearson r = %.2f" % pear, transform=axa.transAxes, fontsize=SZ["note"], va="top", color=INK)
panel_letter(axa, "a", dx=-0.20, dy=1.04)
# panel b strip
for i, (tok, nm, lab) in enumerate(STRATA):
    rs = [r for r in hr if r["stratum"] == nm]
    for k, r in enumerate(rs):
        mk = BB_MK[bb(r["grader"])][0]
        axb.plot([float(r["L_after_point"])], [-i + (k - 3.5) * 0.045], ls="none", marker=mk, ms=4.6, mfc=ST_COL[nm], mec="black", mew=0.4, zorder=3)
axb.set_yticks([-i for i in range(4)]); axb.set_yticklabels(["BRSET-\nCanon".replace("\n", chr(10)), "BRSET-" + chr(10) + "Nikon", "mBRSET", "DeepDRiD"])
axb.set_ylim(-3.5, 0.5); axb.set_xlim(0.10, 0.36)
axb.spines["left"].set_visible(False); axb.tick_params(axis="y", length=0)
axb.set_xlabel("0|1 error after relocation")
panel_letter(axb, "b", dx=-0.38, dy=1.04)
# panel c X-DISC
for r in disc:
    st, mk = r["stratum"], BB_MK[r["backbone"]][0]
    axc.plot([float(r["auc_k1"])], [float(r["L_after_01"])], ls="none", marker=mk, ms=5.0, mfc=ST_COL[st], mec="black", mew=0.4, zorder=3)
axc.set_xlabel("AUC, grade ≥ 1 vs 0"); axc.set_ylabel("0|1 error after relocation")
axc.text(0.97, 0.97, "Spearman %.2f\n(%d cells, not independent)" % (rho, rho_n), transform=axc.transAxes, fontsize=SZ["note"], va="top", ha="right", color=INK)
panel_letter(axc, "c", dx=-0.28, dy=1.04)
hs = [Line2D([], [], ls="none", marker="o", ms=5, mfc=ST_COL[nm], mec="black", mew=0.4, label=lab) for _, nm, lab in STRATA]
hb = [Line2D([], [], ls="none", marker=m, ms=5, mfc="white", mec="black", mew=0.8, label=t) for m, t in BB_MK.values()]
fig.legend(handles=hs + hb, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.0), handletextpad=0.3, columnspacing=1.0)
fig.text(0.5, 0.975, "Exploratory (X-MECH, X-DISC): descriptive summaries over 32 grader-by-stratum cells; no test", ha="center", fontsize=SZ["note"], color=INK2)
finish(fig, "fig09b_mechanism", L, 177.1)

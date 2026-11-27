"""F4: where the cuts move. Shipped cut-points (ledger src.cut.t1 to t4) against cut-points after an audit of 100 patients, per stratum.
Ledger: d.<s>.<b>.rule_n.n100.cut, x.<s>.<b>.<rule>.n100.cut (b01 = t1 ... b34 = t4). Width 180 mm."""
import csv
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from style import apply_style, Ledger, finish, W2, STRATA, ENTITY, INK, INK2, GRID, SZ, marker_kw, register_frozen, panel_letter

apply_style()
L = Ledger()
SHIP = [L.v("src.cut.t%d" % k) for k in (1, 2, 3, 4)]   # ledger rows src.cut.t1 to t4 (display; from results/frozen/source_cuts.csv)
B = ["b01", "b12", "b23", "b34"]
RULES = [("rule_n", 0.24), ("rule_t1", 0.0), ("refit_free", -0.24)]
fig, axs = plt.subplots(1, 4, figsize=(W2, 3.7), sharex=True, sharey=True,
                        gridspec_kw=dict(left=0.10, right=0.985, top=0.90, bottom=0.29, wspace=0.10))
for ax, (tok, _, lab), let in zip(axs, STRATA, "abcd"):
    for k, b in enumerate(B):
        y0 = -k
        for r, dy in RULES:
            key = ("d.%s.%s.rule_n.n100.cut" if r == "rule_n" else "x.%s.%s." + r + ".n100.cut")
            key = (key % (tok, b)) if r == "rule_n" else (key % (tok, b))
            v = L.v(key)
            ax.plot([SHIP[k], v], [y0 + dy, y0 + dy], color=ENTITY[r]["color"], lw=1.2, zorder=2)
            ax.plot([SHIP[k]], [y0 + dy], ls="none", marker="D", ms=3.6, mfc="black", mec="black", zorder=3)
            ax.plot([v], [y0 + dy], ls="none", **marker_kw(r, 5.0))
        if k < 3:
            ax.axhline(y0 - 0.5, color=GRID, lw=0.7, zorder=0)
    ax.set_title(lab, fontsize=SZ["label"], loc="left", x=0.20, pad=6)  # FR-B-S15: room for (A)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    panel_letter(ax, let, dx=-0.02, dy=1.03)
axs[0].set_yticks([0, -1, -2, -3]); axs[0].set_yticklabels(["Cut 1 (0|1)", "Cut 2 (1|2)", "Cut 3 (2|3)", "Cut 4 (3|4)"])
axs[0].set_ylim(-3.55, 0.55)
axs[0].set_xlim(-1.0, 9.0)
fig.supxlabel("Cut-point on the grader score axis (score units; higher = more severe)", fontsize=SZ["label"], y=0.19)
hs = [Line2D([], [], ls="none", marker="D", ms=3.6, color="black", label=ENTITY["shipped"]["label"])] + [
    Line2D([], [], ls="-", lw=1.2, **{**marker_kw(r, 5.0)}, label=ENTITY[r]["label"]) for r, _ in RULES]
fig.legend(handles=hs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4, columnspacing=1.6)
finish(fig, "fig04_cuts", L, 177.1)

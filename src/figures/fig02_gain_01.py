"""F2: 0|1 change in balanced error (rule minus shipped) at n = 100 audited patients per stratum, six shipped-relative rules.
Ledger: h1.<s>.b01.rule_n.n100.dL (+p_holm), x.<s>.b01.<rule>.n100.dL. Width 180 mm."""
import matplotlib.pyplot as plt
from style import (apply_style, Ledger, finish, W2, STRATA, ENTITY, MARGIN, INK2, GRID, SZ, rule_handle, draw_pt, panel_letter)
from matplotlib.lines import Line2D

apply_style()
L = Ledger()
RULES = ["rule_n", "offset1", "affine", "em_offset", "qmatch", "majority"]
fig = plt.figure(figsize=(W2, 3.9))
ax = fig.add_axes([0.195, 0.235, 0.60, 0.715])
step, gap = 0.125, 1.0
yt, yl = [], []
for i, (tok, _, lab) in enumerate(STRATA):
    y0 = -i * gap
    for j, r in enumerate(RULES):
        y = y0 + (2.5 - j) * step
        k = ("h1.%s.b01.rule_n.n100.dL" if r == "rule_n" else "x.%s.b01." + r + ".n100.dL") % tok
        draw_pt(ax, L.v(k), y, r, L.v(k, "ci_lo"), L.v(k, "ci_hi"), size=5.6 if r == "rule_n" else 4.6)
    yt.append(y0); yl.append(lab)
    p = L.v("h1.%s.b01.rule_n.n100.dL.p_holm" % tok)
    # OUTCOME_P4 F5: the mBRSET p is a Monte Carlo value (re-runs 0.012 to 0.026); print "about 0.01", never three digits.
    ptxt = "Holm p about 0.01" if tok == "mbrset" else "Holm p = %.3f" % p
    ax.annotate(ptxt, xy=(1.012, y0 + 2.5 * step), xycoords=("axes fraction", "data"), ha="left", va="center",
                fontsize=SZ["note"], color=ENTITY["rule_n"]["color"], annotation_clip=False)
    if i < 3:
        ax.axhline(y0 - gap / 2, color=GRID, lw=0.7, zorder=0)
ax.axvline(0, color=INK2, lw=0.8, zorder=1)
ax.axvline(-MARGIN, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1)
ax.set_xlim(-0.40, 0.32)
ax.set_ylim(-3 - 0.55, 0.55)
ax.set_yticks(yt); ax.set_yticklabels(yl)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("Change in 0|1 balanced error, rule minus shipped (negative = lower error)", labelpad=1)
ax.spines["left"].set_visible(False)
ax.text(-MARGIN - 0.008, 0.60, "0.05 margin", ha="right", va="bottom", fontsize=SZ["note"], color=INK2, clip_on=False)
ax.text(0.008, 0.60, "no change", ha="left", va="bottom", fontsize=SZ["note"], color=INK2, clip_on=False)
hs = [rule_handle(r) for r in RULES]
fig.legend(handles=hs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4, columnspacing=1.6,
           title=None)
finish(fig, "fig02_gain_01", L, 177.1)

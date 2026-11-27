"""F7: sensitivity battery S3a, S4, S6, S7 against the primary estimate: change in balanced error at 0|1, 2|3, 3|4 for the pre-specified remedy.
Input: runs/sens-summary-2026-11-25/S3S9.csv (aggregate). S5 and the H2 items are in F10, S8 in F5, S1/S2 in F6, S9 equals the primary at 0|1 by construction.
S3b was not run (D0019). Width 180 mm."""
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from style import apply_style, Ledger, finish, W2, STRATA, ENTITY, MARGIN, INK, INK2, GRID, SZ, read_run_csv, panel_letter

apply_style()
L = Ledger()
rows = read_run_csv("sens-summary-2026-11-25/S3S9.csv")
col = ENTITY["rule_n"]["color"]
ITEMS = [("primary", "Primary"), ("s3a", "S3a equal image weight"), ("s4", "S4 no end candidates"), ("s6", "S6 3,000 audit draws"),
         ("s7", "S7 other-camera audit")]
QS = [("dL1", "0|1"), ("dL3", "2|3"), ("dL4", "3|4")]
BR_ST = {"BRSET-Canon": "BRSET-Canon<-BRSET-Nikon", "BRSET-Nikon": "BRSET-Nikon<-BRSET-Canon"}


def get(item, stratum, q):
    if item == "primary":
        m = [r for r in rows if r["item"] == "s3a" and r["stratum"] == stratum and r["quantity"] == q]
        return float(m[0]["primary_est"]), float(m[0]["primary_lo"]), float(m[0]["primary_hi"])
    st = BR_ST.get(stratum) if item == "s7" else stratum
    m = [r for r in rows if r["item"] == item and r["stratum"] == st and r["rule"] == "rule_n" and r["quantity"] == q]
    if not m:
        return None
    r = m[0]
    return float(r["sens_est"]), float(r["sens_lo"]), float(r["sens_hi"])


# primary row cross-check against the ledger
for tok, nm, _ in STRATA:
    assert abs(get("primary", nm, "dL1")[0] - L.v("h1.%s.b01.rule_n.n100.dL" % tok)) < 5e-6
fig, axs = plt.subplots(1, 3, figsize=(W2, 5.0), sharey=True, gridspec_kw=dict(left=0.215, right=0.985, top=0.93, bottom=0.17, wspace=0.12))
ypos, ylab, y = [], [], 0
rowmap = []
for si, (tok, nm, lab) in enumerate(STRATA):
    for it, itl in ITEMS:
        if get(it, nm, "dL1") is None:
            continue
        rowmap.append((nm, it, y)); ypos.append(y); ylab.append(itl); y -= 1
    y -= 0.7
for ax, (q, ql), let in zip(axs, QS, "abc"):
    for nm, it, yy in rowmap:
        v = get(it, nm, q)
        prim = it == "primary"
        ax.plot([v[1], v[2]], [yy, yy], color=col, lw=1.8 if prim else 1.2, solid_capstyle="butt", zorder=3)
        ax.plot([v[0]], [yy], ls="none", marker="o", ms=6.0 if prim else 4.4, mfc=col if prim else "white", mec=col, mew=1.2, zorder=4)
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    if q == "dL1":
        ax.axvline(-MARGIN, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1)
    else:
        ax.axvline(MARGIN, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1)
    ax.set_title(ql, fontsize=SZ["label"], pad=6)
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    panel_letter(ax, let, dx=-0.02, dy=1.04)
    for si, (tok, nm, lab) in enumerate(STRATA):
        if si:
            first = [yy for n2, _, yy in rowmap if n2 == nm][0]
            ax.axhline(first + 0.85, color=GRID, lw=0.7, zorder=0)
axs[0].set_yticks(ypos); axs[0].set_yticklabels(ylab)
# stratum headings in the left margin
for tok, nm, lab in STRATA:
    ys = [yy for n2, _, yy in rowmap if n2 == nm]
    axs[0].text(-0.62, ys[0] + 0.55, lab, transform=axs[0].get_yaxis_transform(), ha="left", va="bottom", fontsize=SZ["label"], fontweight="bold", clip_on=False)
axs[0].set_ylim(y + 0.2, 0.9)
fig.supxlabel("Change in balanced error, remedy minus shipped (negative = lower error)", fontsize=SZ["label"], y=0.085)
fig.legend(handles=[Line2D([], [], ls="none", marker="o", ms=6.0, color=col, label="primary"), Line2D([], [], ls="none", marker="o", ms=4.4, mfc="white", mec=col, mew=1.2, label="sensitivity analysis"), Line2D([], [], ls=(0, (4, 3)), color=INK2, lw=0.9, label="0.05 margin")],
           loc="lower center", ncol=3, bbox_to_anchor=(0.6, 0.0), title="Rule: " + ENTITY["rule_n"]["label"], alignment="left")
finish(fig, "fig07_sensitivity", L, 177.1)

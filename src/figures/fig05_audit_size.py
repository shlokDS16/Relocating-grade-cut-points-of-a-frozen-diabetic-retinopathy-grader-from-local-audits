"""F5: 0|1 gain (decrease in balanced error, = minus the rule_n change) against audit size n = 25, 50, 100, 200 per stratum.
Ledger: s8.<s>.b01.rule_n.n{25,50,200}.dL (sensitivity S8), h1.<s>.b01.rule_n.n100.dL (n = 100); gates.deepdrid.by_n.200.n_dropped_empty_class_nested.3.
Width 180 mm."""
import matplotlib.pyplot as plt
from style import apply_style, Ledger, finish, W2, STRATA, ENTITY, MARGIN, INK2, SZ, panel_letter

apply_style()
L = Ledger()
NS = [25, 50, 100, 200]
col = ENTITY["rule_n"]["color"]
fig, axs = plt.subplots(2, 2, figsize=(W2, 4.5), gridspec_kw=dict(left=0.095, right=0.985, top=0.93, bottom=0.20, wspace=0.26, hspace=0.42))
for ax, (tok, _, lab), let in zip(axs.flat, STRATA, "abcd"):
    g, lo, hi = [], [], []
    for n in NS:
        k = ("h1.%s.b01.rule_n.n100.dL" % tok) if n == 100 else ("s8.%s.b01.rule_n.n%d.dL" % (tok, n))
        g.append(-L.v(k)); lo.append(-L.v(k, "ci_hi")); hi.append(-L.v(k, "ci_lo"))
    ax.fill_between(NS, lo, hi, color=col, alpha=0.20, lw=0, zorder=2)
    ax.plot(NS, g, color=col, lw=1.4, marker="o", ms=5, zorder=4)
    ax.axhline(MARGIN, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1)
    ax.axhline(0, color=INK2, lw=0.8, zorder=1)
    ax.set_xscale("log", base=2)
    ax.set_xticks(NS); ax.set_xticklabels([str(n) for n in NS]); ax.minorticks_off()
    ax.set_xlim(21, 240)
    top = max(max(hi), MARGIN) * 1.22
    ax.set_ylim(min(0, min(lo)) - 0.02 * top, top)
    ax.set_title(lab, fontsize=SZ["label"], loc="left", pad=4)
    ax.text(22, MARGIN + 0.012 * top, "0.05 margin", ha="left", va="bottom", fontsize=SZ["note"], color=INK2)
    if tok == "deepdrid":
        kd = "gates.deepdrid.by_n.200.n_dropped_empty_class_nested.3"
        if L.v(kd) > 0:
            ax.annotate("dropped nested draws at 3|4", (200, g[-1]), xytext=(-8, -30), textcoords="offset points", ha="right",
                        fontsize=SZ["note"], color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
            ax.plot([200], [g[-1]], marker="o", ms=8, mfc="none", mec=INK2, mew=1.0, zorder=5)
    if let in "cd":
        ax.set_xlabel("Audited patients per stratum (n)")
    if let in "ac":
        ax.set_ylabel("0|1 gain (error removed)")
    panel_letter(ax, let, dx=-0.20 if let in "ac" else -0.20, dy=1.10)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
fig.legend(handles=[Line2D([], [], color=col, lw=1.4, marker="o", ms=5, label=ENTITY["rule_n"]["label"]),
                    Patch(color=col, alpha=0.20, lw=0, label="nested 95 % interval"),
                    Line2D([], [], color=INK2, lw=0.9, ls=(0, (4, 3)), label="0.05 margin")],
           loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4, columnspacing=1.6)
finish(fig, "fig05_audit_size", L, 177.1)

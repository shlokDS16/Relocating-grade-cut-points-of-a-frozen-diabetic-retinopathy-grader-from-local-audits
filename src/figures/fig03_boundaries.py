"""F3: (a) shipped balanced error L at 0|1, 2|3, 3|4 per stratum (n = 100 audit rows); (b) change in balanced error at each boundary
for rule_t1, rule_n, affine, refit_free. Ledger: d.<s>.<b>.shipped.n100.L_shipped; h1.<s>.b01.rule_n.n100.dL; d.<s>.b23/b34.rule_n.n100.dL;
x.<s>.<b>.<rule>.n100.dL (+ .gate_b). Width 180 mm."""
import matplotlib.pyplot as plt
from style import (apply_style, Ledger, finish, W2, STRATA, ENTITY, MARGIN, INK, INK2, GRID, SZ, rule_handle, draw_pt, panel_letter)
from matplotlib.lines import Line2D

apply_style()
L = Ledger()
BND = [("b01", "0|1"), ("b23", "2|3"), ("b34", "3|4")]
RULES = ["rule_t1", "rule_n", "affine", "refit_free"]
fig = plt.figure(figsize=(W2, 4.5))
bot, hgt = 0.31, 0.57
axa = fig.add_axes([0.195, bot, 0.19, hgt])
axb = [fig.add_axes([0.435 + i * 0.1905, bot, 0.1575, hgt], sharey=axa) for i in range(3)]
gap, step = 1.0, 0.16
yt = [-i * gap for i in range(4)]
# panel a: grouped dot plot, strata as rows, boundaries dodged; value printed once beside each dot
amk = {"b01": "o", "b23": "s", "b34": "^"}
for i, (tok, _, lab) in enumerate(STRATA):
    for j, (b, bl) in enumerate(BND):
        y = -i * gap + (1 - j) * 0.28
        v = L.v("d.%s.%s.shipped.n100.L_shipped" % (tok, b))
        axa.plot([v], [y], ls="none", marker=amk[b], ms=5.2, mfc=INK, mec=INK, zorder=3)
        if v > 0.33:
            axa.annotate("%.2f" % v, (v, y), xytext=(-6, 0), textcoords="offset points", ha="right", va="center", fontsize=SZ["note"], color=INK)
        else:
            axa.annotate("%.2f" % v, (v, y), xytext=(6, 0), textcoords="offset points", ha="left", va="center", fontsize=SZ["note"], color=INK)
axa.set_xlim(0, 0.5)
axa.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
axa.set_xticklabels(["0", "0.1", "0.2", "0.3", "0.4", "0.5"])
axa.set_xlabel("Shipped balanced error")
axa.set_title("Shipped cut-points", fontsize=SZ["label"], loc="left", pad=24)
axa.legend(handles=[Line2D([], [], ls="none", marker=amk[b], ms=5.2, color=INK, label=bl) for b, bl in BND], ncol=3, loc="lower left", bbox_to_anchor=(-0.02, 1.0), handletextpad=0.1, columnspacing=0.7, borderaxespad=0.2)
axa.set_yticks(yt); axa.set_yticklabels([s[2] for s in STRATA])
axa.tick_params(axis="y", length=0)
axa.spines["left"].set_visible(False)
axa.set_ylim(-3 - 0.55, 0.55)
for i in range(3):
    axa.axhline(-i * gap - gap / 2, color=GRID, lw=0.7, zorder=0)
panel_letter(axa, "a", dx=-0.80, dy=1.12)
# panel b
notpow = []
for k, (ax, (b, bl)) in enumerate(zip(axb, BND)):
    for i, (tok, _, lab) in enumerate(STRATA):
        y0 = -i * gap
        for j, r in enumerate(RULES):
            y = y0 + (1.5 - j) * step
            if r == "rule_n":
                key = ("h1.%s.b01.rule_n.n100.dL" if b == "b01" else "d.%s." + b + ".rule_n.n100.dL") % tok
            else:
                key = "x.%s.%s.%s.n100.dL" % (tok, b, r)
            v = L.v(key)
            lo = L.v(key, "ci_lo") if L.has_ci(key) else None
            hi = L.v(key, "ci_hi") if L.has_ci(key) else None
            draw_pt(ax, v, y, r, lo, hi, size=4.6)
        gk = "d.%s.%s.rule_n.n100.dL.gate_b" % (tok, b)
        if gk in L.rows and L.s(gk) == "not powered":
            notpow.append((b, tok))
            ax.text(0.02, y0 + 1.5 * step, "low class" + chr(10) + "count", transform=ax.get_yaxis_transform(), ha="left", va="center",
                    fontsize=SZ["note"], color=INK2, style="italic")
        if i < 3:
            ax.axhline(y0 - gap / 2, color=GRID, lw=0.7, zorder=0)
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    ax.axvline(-MARGIN, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1)
    ax.set_xlim(-0.37, 0.16)
    ax.set_xticks([-0.3, -0.1, 0.1])
    ax.set_title(bl, fontsize=SZ["label"], pad=6)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Change in error" if k == 1 else "")
panel_letter(axb[0], "b", dx=-0.10, dy=1.12)
axb[1].set_xlabel("Change in balanced error, rule minus shipped (negative = lower)", labelpad=3)
axb[1].xaxis.set_label_coords(0.5 + 0.0, -0.13)
print("not powered cells:", notpow)
hs = [rule_handle("rule_n"), rule_handle("rule_t1"), rule_handle("affine"), rule_handle("refit_free"),
      Line2D([], [], ls=(0, (4, 3)), color=INK2, lw=0.9, label="0.05 margin")]
fig.legend(handles=hs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4, columnspacing=1.6)
fig.text(0.10, 0.183, "Refit lowest cut only: upper cuts kept at shipped values (points without bars at 2|3 and 3|4).", fontsize=SZ["note"], color=INK2, ha="left", va="center")
finish(fig, "fig03_boundaries", L, 177.1)

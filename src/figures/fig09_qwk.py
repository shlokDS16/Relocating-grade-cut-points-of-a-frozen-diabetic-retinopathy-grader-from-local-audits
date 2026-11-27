"""F9: change in quadratic weighted kappa (QWK; rule minus shipped; positive = better ordinal agreement) at n = 100, eight rules, four strata.
Ledger: x.<s>.all.<rule>.n100.dQWK (family X-CLIN, exploratory). Width 85 mm."""
import matplotlib.pyplot as plt
from style import apply_style, Ledger, finish, W1, STRATA, ENTITY, INK2, GRID, SZ, rule_handle, draw_pt, RULE_ORDER8

apply_style()
L = Ledger()
fig = plt.figure(figsize=(W1, 5.9))
ax = fig.add_axes([0.235, 0.375, 0.735, 0.595])
step, gap = 0.105, 1.0
for i, (tok, _, lab) in enumerate(STRATA):
    y0 = -i * gap
    for j, r in enumerate(RULE_ORDER8):
        k = "x.%s.all.%s.n100.dQWK" % (tok, r)
        draw_pt(ax, L.v(k), y0 + (3.5 - j) * step, r, L.v(k, "ci_lo"), L.v(k, "ci_hi"), size=4.8 if r == "rule_n" else 3.9, lw=1.0)
    if i < 3:
        ax.axhline(y0 - gap / 2, color=GRID, lw=0.7, zorder=0)
ax.axvline(0, color=INK2, lw=0.8, zorder=1)
ax.set_yticks([-i for i in range(4)]); ax.set_yticklabels(["BRSET-\nCanon", "BRSET-\nNikon", "mBRSET\n(handheld)", "DeepDRiD"])
ax.set_ylim(-3.55, 0.55)
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
ax.set_xlabel("Change in quadratic weighted kappa,\nrule minus shipped (positive = better)", fontsize=SZ["label"])
labs = {r: ENTITY[r]["label"] for r in RULE_ORDER8}
labs["rule_n"] = "Refit lower two cuts, carry upper\ngaps (pre-specified remedy)"
hs = [rule_handle(r, labs[r], size=4.4) for r in RULE_ORDER8]
fig.legend(handles=hs, loc="lower center", ncol=1, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4, labelspacing=0.3)
finish(fig, "fig09_qwk", L, 85)

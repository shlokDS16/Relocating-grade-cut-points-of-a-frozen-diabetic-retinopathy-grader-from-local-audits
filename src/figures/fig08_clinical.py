"""F8: clinical reading at n = 100 audited patients: (a) held-out patients per 1,000 whose grade changes (any boundary), (b) whose 0|1 grade changes,
(c) change in the share of severe held-out images under-graded (dU; exploratory). Eight non-shipped rules; nested 95 % intervals.
Ledger: x.<s>.all.<rule>.n100.chg_any, x.<s>.b01.<rule>.n100.chg01, x.<s>.severe.<rule>.n100.dU (family X-CLIN, exploratory). Width 180 mm."""
import matplotlib.pyplot as plt
from style import apply_style, Ledger, finish, W2, STRATA, ENTITY, INK2, GRID, SZ, rule_handle, draw_pt, panel_letter, RULE_ORDER8

apply_style()
L = Ledger()
NL = chr(10)
PAN = [("x.%s.all.%s.n100.chg_any", NL.join(["Held-out patients per 1,000", "whose grade changes", "(any boundary)"])),
       ("x.%s.b01.%s.n100.chg01", NL.join(["Held-out patients per 1,000", "whose 0|1 grade changes"])),
       ("x.%s.severe.%s.n100.dU", NL.join(["Change in share of severe", "images under-graded", "(exploratory)"]))]
fig, axs = plt.subplots(1, 3, figsize=(W2, 6.0), sharey=True, gridspec_kw=dict(left=0.115, right=0.985, top=0.90, bottom=0.285, wspace=0.12))
step, gap = 0.105, 1.0
for ax, (pat, xl), let in zip(axs, PAN, "abc"):
    for i, (tok, _, lab) in enumerate(STRATA):
        y0 = -i * gap
        for j, r in enumerate(RULE_ORDER8):
            y = y0 + (3.5 - j) * step
            k = pat % (tok, r)
            has = L.has_ci(k)
            draw_pt(ax, L.v(k), y, r, L.v(k, "ci_lo") if has else None, L.v(k, "ci_hi") if has else None, size=5.2 if r == "rule_n" else 4.2, lw=1.0)
        if i < 3:
            ax.axhline(y0 - gap / 2, color=GRID, lw=0.7, zorder=0)
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    ax.set_xlabel(xl, fontsize=SZ["label"])
    panel_letter(ax, let, dx=-0.02, dy=1.02)
axs[0].set_yticks([-i for i in range(4)]); axs[0].set_yticklabels(["BRSET-" + chr(10) + "Canon", "BRSET-" + chr(10) + "Nikon", "mBRSET" + chr(10) + "(handheld)", "DeepDRiD"])
axs[0].set_ylim(-3.55, 0.55)
axs[2].text(0.0, 1.02, "", transform=axs[2].transAxes)
fig.legend(handles=[rule_handle(r, size=4.6) for r in RULE_ORDER8], loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handletextpad=0.4, columnspacing=1.6)
finish(fig, "fig08_clinical", L, 177.1)

"""F10: H2 (descriptive, not a test): severe under-grading, refit-all-four-cuts minus pre-specified remedy, BRSET (both cameras pooled), n = 100 per camera.
Ledger: h2.brset.severe.refit_free_minus_rule_n.n100.mean_D (primary), s5.* (alternative under-grading definition), s6.* (3,000 draws). Width 85 mm."""
import matplotlib.pyplot as plt
from style import apply_style, Ledger, finish, W1, ENTITY, INK, INK2, GRID, SZ
apply_style()
L = Ledger()
rows = [("Main estimate", "h2.brset.severe.refit_free_minus_rule_n.n100.mean_D", True),
        ("S5 grade < 3", "s5.brset.severe.refit_free_minus_rule_n.n100.mean_D", False),
        ("S6 3,000 draws", "s6.brset.severe.refit_free_minus_rule_n.n100.mean_D", False)]
fig = plt.figure(figsize=(W1, 2.7))
ax = fig.add_axes([0.30, 0.27, 0.67, 0.56])
col = ENTITY["refit_free"]["color"]
for i, (lab, k, prim) in enumerate(rows):
    y = -i
    ax.plot([L.v(k, "ci_lo"), L.v(k, "ci_hi")], [y, y], color=col, lw=1.8 if prim else 1.2, zorder=3, solid_capstyle="butt")
    ax.plot([L.v(k)], [y], ls="none", marker="D", ms=6.0 if prim else 4.6, mfc="white", mec=col, mew=1.3, zorder=4)
    ax.text(0.04, y + 0.30, "%.2f" % L.v(k), ha="left", va="center", fontsize=SZ["note"], color=INK, transform=ax.get_yaxis_transform()) if False else None
ax.axvline(0, color=INK2, lw=0.8, zorder=1)
# FR-B-S11: the dashed +-0.05 lines are removed; the 0.05 margin is defined for balanced error, not on this axis (controller wave-3 inspection, wave-4 item).
ax.set_yticks([0, -1, -2]); ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-2.6, 0.7); ax.set_xlim(-0.72, 0.12)
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
nl = chr(10)
ax.set_xlabel("Change in share of severe images" + chr(10) + "under-graded (negative = fewer)", fontsize=SZ["label"])
ax.set_title("Refit all four cuts (exploratory)" + chr(10) + "minus pre-specified remedy", fontsize=SZ["note"], color=INK2, loc="left")
finish(fig, "fig10_h2", L, 85)

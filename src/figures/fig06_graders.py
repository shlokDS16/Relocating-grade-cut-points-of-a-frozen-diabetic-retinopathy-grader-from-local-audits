"""F6: 0|1 gain (decrease in balanced error under rule_n) at n = 100 for 8 graders per stratum; graders grouped by backbone.
Input: runs/sens-summary-2026-11-25/S1S2.csv (sensitivity S1/S2; aggregate); primary row checked against ledger h1.<s>.b01.rule_n.n100.dL.
Width 180 mm."""
import matplotlib.pyplot as plt
from style import apply_style, Ledger, finish, W2, STRATA, ENTITY, MARGIN, INK, INK2, GRID, SZ, read_run_csv, panel_letter

apply_style()
L = Ledger()
rows = read_run_csv("sens-summary-2026-11-25/S1S2.csv")
col = ENTITY["rule_n"]["color"]
# row order: grouped by backbone; (substring, group, display)
ORDER = [("convnext_tiny__pooled_public__s0", "ConvNeXt-T", "ConvNeXt-T seed 0 (primary)"), ("convnext_tiny__pooled_public__s1", "ConvNeXt-T", "ConvNeXt-T seed 1"),
         ("convnext_tiny__pooled_public__s2", "ConvNeXt-T", "ConvNeXt-T seed 2"), ("convnext_tiny__pooled_public__s3", "ConvNeXt-T", "ConvNeXt-T seed 3"),
         ("convnext_tiny__pooled_public__s4", "ConvNeXt-T", "ConvNeXt-T seed 4"), ("effv2s__", "EfficientNetV2-S", "EfficientNetV2-S"),
         ("dinov2_vitb14__", "DINOv2 ViT-B", "DINOv2 ViT-B"), ("retfound__", "RETFound", "RETFound")]
fig, axs = plt.subplots(1, 4, figsize=(W2, 4.2), sharey=True,
                        gridspec_kw=dict(left=0.245, right=0.985, top=0.885, bottom=0.30, wspace=0.20))
n_excl = {}
ys = {}
ypos, yl, grp_of = [], [], []
y = 0
for i, (sub, grp, disp) in enumerate(ORDER):
    if i and grp != ORDER[i - 1][1]:
        y -= 0.55
    ypos.append(y); yl.append(disp); grp_of.append(grp); y -= 1
for ax, (tok, nm, lab), let in zip(axs, STRATA, "abcd"):
    cnt = 0
    for (sub, grp, disp), yy in zip(ORDER, ypos):
        m = [r for r in rows if r["stratum"] == nm and sub in r["grader"]]
        assert len(m) == 1, (sub, nm, len(m))
        r = m[0]
        g, lo, hi = -float(r["dL_n100"]), -float(r["ci_hi"]), -float(r["ci_lo"])
        prim = "primary" in r["grader"]
        if prim:
            k = "h1.%s.b01.rule_n.n100.dL" % tok
            assert abs(-L.v(k) - g) < 5e-6, "primary row disagrees with ledger"
        if lo > 0:
            cnt += 1
        ax.plot([lo, hi], [yy, yy], color=col, lw=1.8 if prim else 1.2, zorder=3, solid_capstyle="butt")
        ax.plot([g], [yy], ls="none", marker="o", ms=6.2 if prim else 4.6, mfc=col if prim else "white", mec=col, mew=1.2, zorder=4)
    n_excl[nm] = cnt
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    ax.axvline(MARGIN, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1)
    ax.set_title(nm, fontsize=SZ["label"], loc="left", pad=6, x=0.22)  # FR-B-S15: room for (A)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    if tok in ("brset_canon", "brset_nikon"):
        ax.set_xlim(0.0, 0.40); ax.set_xticks([0, 0.2]); ax.set_xticklabels(["0", "0.2"])
    elif tok == "mbrset":
        ax.set_xlim(-0.04, 0.08); ax.set_xticks([-0.04, 0, 0.04]); ax.set_xticklabels(["−0.04", "0", "0.04"])
    else:
        ax.set_xlim(-0.02, 0.22); ax.set_xticks([0, 0.1, 0.2]); ax.set_xticklabels(["0", "0.1", "0.2"])
    ax.set_xlabel("")
    panel_letter(ax, let, dx=-0.02, dy=1.02)
axs[0].set_yticks(ypos); axs[0].set_yticklabels(yl)
axs[0].set_ylim(ypos[-1] - 0.7, 0.7)
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([], [], ls=(0, (4, 3)), color=INK2, lw=0.9, label="0.05 margin"), Line2D([], [], ls="none", marker="o", ms=6.2, color=col, label="primary grader"), Line2D([], [], ls="none", marker="o", ms=4.6, mfc="white", mec=col, mew=1.2, label="other graders")], loc="lower center", ncol=3, bbox_to_anchor=(0.6, 0.0), title="Rule: " + ENTITY["rule_n"]["label"], alignment="left")
fig.supxlabel("0|1 gain at n = 100 (decrease in balanced error; interval = nested 95 %)", fontsize=SZ["label"], y=0.17)
print("grader intervals above 0 per stratum:", n_excl)
finish(fig, "fig06_graders", L, 177.1)

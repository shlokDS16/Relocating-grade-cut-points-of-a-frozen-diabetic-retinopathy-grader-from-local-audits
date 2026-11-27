"""style.py (Paper B, Frontiers in Medicine): shared style, palette, ledger reader and save helper for every figure script.
Adapted from the q1-research-forge style_template. Numbers come only from tables/summary.csv (Ledger) or named run files
(read_run_csv). A missing key is a KeyError (never invented). Every ledger key and every input hash is printed and written to
figures/<name>.source.json. Credentialed BRSET/mBRSET: only aggregate files are read (summary.csv, runs/*/results.csv ...).
Windows: run with PYTHONIOENCODING=utf-8; do not use python -I (matplotlib is in the user site-packages).
"""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "figures"
TAB = ROOT / "tables"
RUNS = ROOT / "runs"
FIG.mkdir(exist_ok=True)

# Frontiers: 85 mm (one column) and 180 mm (two columns); minimum text 8 pt at print size; 300 dpi.
# W2 = the text width of the Frontiers class (42 pc = 504 TeX pt = 177.1 mm), so main-text figures are placed at 100 % and 8 pt stays 8 pt (GC-16)
W1, W2 = 85 / 25.4, 504 / 72.27
MIN_PT = 8.0
OI = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73", "yellow": "#F0E442",
      "blue": "#0072B2", "vermillion": "#D55E00", "purple": "#CC79A7", "grey": "#999999"}
# FIGURE_PLAN_v0 lines 7-8: one colour and marker per rule across all figures. hollow = exploratory comparator.
ENTITY = {
    "shipped":    dict(label="Shipped cut-points",    color=OI["black"],      marker="D", hollow=False, z=2),
    "rule_t1":    dict(label="Refit lowest cut only (pre-stated variant)",    color=OI["blue"],       marker="s", hollow=False, z=4),
    "rule_n":     dict(label="Refit lower two cuts, carry upper gaps (pre-specified remedy)",     color=OI["vermillion"], marker="o", hollow=False, z=6),
    "refit_free": dict(label="Refit all four cuts (exploratory)", color=OI["green"],      marker="D", hollow=True,  z=4),
    "offset1":    dict(label="Common shift of all cuts",    color=OI["sky"],        marker="^", hollow=False, z=3),
    "affine":     dict(label="Affine score map (exploratory)",     color=OI["purple"],     marker="v", hollow=True,  z=4),
    "em_offset":  dict(label="Label-free shift (EM)",  color=OI["orange"],     marker="P", hollow=False, z=3),
    "qmatch":     dict(label="Label-free quantile matching",     color=OI["yellow"],     marker="*", hollow=False, z=3, edge="#555555"),
    "majority":   dict(label="Constant majority grade",   color=OI["grey"],       marker="X", hollow=False, z=3),
}
# fixed stratum order: (ledger token, results.csv / S1S2.csv name, display label)
STRATA = [("brset_canon", "BRSET-Canon", "BRSET-Canon"), ("brset_nikon", "BRSET-Nikon", "BRSET-Nikon"),
          ("mbrset", "mBRSET", "mBRSET (handheld)"), ("deepdrid", "DeepDRiD", "DeepDRiD")]
INK, INK2, GRID = "#222222", "#555555", "#DDDDDD"
# Reader labels fixed once (DECISIONS D0024); code names never appear in a figure or caption.
CODE = {k: v["label"] for k, v in ENTITY.items()}
SZ = dict(label=9, tick=8, legend=8, panel=10, note=8, floor=8)
MARGIN = 0.05   # practical margin (O4, owner-confirmed; D0017)


def apply_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": SZ["tick"], "axes.labelsize": SZ["label"], "axes.titlesize": SZ["label"],
        "xtick.labelsize": SZ["tick"], "ytick.labelsize": SZ["tick"], "legend.fontsize": SZ["legend"],
        "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.major.size": 3, "ytick.major.size": 3,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "lines.linewidth": 1.2,
        "savefig.dpi": 300, "figure.dpi": 100, "pdf.fonttype": 42, "ps.fonttype": 42,
        "legend.frameon": False, "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white"})


def panel_letter(ax, letter, dx=-0.02, dy=1.03):
    ax.text(dx, dy, "(%s)" % letter.upper(), transform=ax.transAxes, fontsize=SZ["panel"], fontweight="bold", va="bottom", ha="left")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


INPUTS = {}


def _register(path):
    p = Path(path).resolve()
    FROZEN = (ROOT / "results" / "frozen").resolve()   # pre-outcome frozen inputs (hashed in runs/confirm-2026-11-25/meta.json)
    if not (str(p).startswith(str(RUNS.resolve())) or p == (TAB / "summary.csv").resolve() or p.parent == FROZEN):
        raise ValueError("input outside runs/ or tables/summary.csv: " + str(p))
    INPUTS[str(p.relative_to(ROOT.resolve()))] = sha256(p)
    return p


class Ledger:
    """tables/summary.csv reader. v(key[,field]) float, s(key) string, row(key). Missing key = KeyError; SYNTHETIC refused."""

    def __init__(self):
        self.rows, self.used = {}, []
        f = _register(TAB / "summary.csv")
        with open(f, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                self.rows[r["key"].strip()] = r

    def row(self, k):
        if k not in self.rows:
            raise KeyError("ledger key missing: " + k + " (list in FIGURE_TRACKER; do not compute from row data)")
        r = self.rows[k]
        if "SYNTHETIC" in (r.get("status", "") + r.get("value", "")).upper():
            raise ValueError("synthetic ledger row: " + k)
        self.used.append(k)
        return r

    def v(self, k, field="value"):
        x = self.row(k)[field]
        if x == "":
            raise KeyError("ledger field empty: %s.%s" % (k, field))
        return float(x)

    def has_ci(self, k):
        r = self.row(k)
        return r["ci_lo"] != "" and r["ci_hi"] != ""

    def s(self, k):
        return self.row(k)["value"]


def read_run_csv(rel):
    """Read an aggregate CSV under runs/; registers its SHA-256."""
    p = _register(RUNS / rel)
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def marker_kw(ent, size=5.0):
    e = ENTITY[ent]
    ec = e.get("edge", e["color"])
    return dict(marker=e["marker"], ms=size, mfc=("white" if e["hollow"] else e["color"]), mec=ec,
                mew=1.3 if e["hollow"] else 0.7, color=e["color"], zorder=e["z"])


def rule_handle(ent, text=None, size=5.0, ls="-"):
    kw = marker_kw(ent, size)
    kw["color"] = ENTITY[ent].get("edge", kw["color"])
    return Line2D([], [], ls=ls, lw=1.2, label=text or ENTITY[ent]["label"], **kw)


def save_fig(fig, name, ledger=None, outdir=None, target_mm=None):
    outdir = Path(outdir or FIG)
    outdir.mkdir(exist_ok=True)
    w_mm = fig.get_size_inches()[0] * 25.4
    if target_mm is not None:
        assert abs(w_mm - target_mm) < 0.2, "width %.1f mm != target %s mm" % (w_mm, target_mm)
    fig.savefig(outdir / (name + ".png"), dpi=300)
    fig.savefig(outdir / (name + ".pdf"))
    keys = sorted(set(ledger.used)) if ledger else []
    (outdir / (name + ".source.json")).write_text(json.dumps(
        {"figure": name, "width_mm": round(w_mm, 1), "inputs_sha256": INPUTS, "n_ledger_keys": len(keys),
         "ledger_keys": keys}, indent=1), encoding="utf-8")
    print("saved %s: width %.1f mm (%d px at 300 dpi); %d ledger keys; inputs %s" % (
        name, w_mm, round(w_mm / 25.4 * 300), len(keys), list(INPUTS)))
    plt.close(fig)


def min_text_pt(fig):
    """Smallest font size (pt) among visible Text artists (figure drawn at final width, so this is print size)."""
    fig.canvas.draw()
    sizes = [t.get_fontsize() for t in fig.findobj(match=lambda a: hasattr(a, "get_fontsize") and hasattr(a, "get_text"))
             if t.get_visible() and str(t.get_text()).strip()]
    return min(sizes) if sizes else None


def finish(fig, name, led, target_mm):
    """Check ritual step 1: overlap check, minimum text, then save. Raises on problems."""
    import sys
    sys.path.insert(0, str(Path.home() / ".claude" / "skills" / "q1-research-forge" / "scripts" / "figures"))
    from fig_overlap import check_overlaps
    probs = check_overlaps(fig)
    mt = min_text_pt(fig)
    print("overlap check:", probs if probs else "none", "| min text %.1f pt" % mt)
    assert mt >= MIN_PT - 1e-9, "text below %.0f pt" % MIN_PT
    save_fig(fig, name, led, target_mm=target_mm)
    return probs


def draw_pt(ax, x, y, ent, lo=None, hi=None, horizontal=True, size=5.0, lw=1.2):
    """Point with optional interval. horizontal=True: value on x, position on y."""
    kw = marker_kw(ent, size)
    c = ENTITY[ent]["color"]
    z = ENTITY[ent]["z"]
    if lo is not None and hi is not None:
        if horizontal:
            ax.plot([lo, hi], [y, y], color=(ENTITY[ent].get("edge") or c), lw=lw, solid_capstyle="butt", zorder=z - 0.5)
        else:
            ax.plot([x, x], [lo, hi], color=(ENTITY[ent].get("edge") or c), lw=lw, solid_capstyle="butt", zorder=z - 0.5)
    if horizontal:
        ax.plot([x], [y], ls="none", **kw)
    else:
        ax.plot([x], [y], ls="none", **kw)


def sup(n):
    """Small-cell suppression (OI-017/OI-022): a count of 1 to 10 is written S; larger counts as integers with a thousands comma."""
    n = int(round(float(n)))
    return "S" if 1 <= n <= 10 else "{:,}".format(n)


# Stratum colours for descriptive scatter figures (viridis picks; distinct from the Okabe-Ito rule colours) and backbone markers.
import matplotlib.cm as _cm
ST_COL = {nm: _cm.viridis(v) for nm, v in zip(["BRSET-Canon", "BRSET-Nikon", "mBRSET", "DeepDRiD"], [0.0, 0.33, 0.62, 0.88])}
BB_MK = {"convnext_tiny": ("o", "ConvNeXt-T (5 seeds)"), "effv2s": ("s", "EfficientNetV2-S"), "dinov2_vitb14": ("^", "DINOv2 ViT-B"),
         "retfound": ("D", "RETFound")}
RULE_ORDER8 = ["rule_n", "rule_t1", "refit_free", "offset1", "affine", "em_offset", "qmatch", "majority"]


def register_frozen(rel):
    return _register(ROOT / rel)

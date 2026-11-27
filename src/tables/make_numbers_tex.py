r"""make_numbers_tex.py (FR-B-S10 lab-engineer): writes paper/common/numbers.tex from tables/summary.csv per paper/NUM_CONTRACT.md.
One line per value: \NUMdef{<key>}{<formatted value>}; rows with ci_lo/ci_hi also get <key>.lo and <key>.hi. Sorted by key; byte-identical on rerun.
Formats: balanced error, changes, Se/Sp, AUC, cut-points, shares: 3 decimals; rho (Spearman/Pearson keys): 2 decimals; p: 3 decimals, the bootstrap floor
(ledger unit says "(floor)") written "< 0.002" (and any p below 0.001 as "< 0.001"); patients per 1,000: integer; counts: integer with thousands comma;
negative sign written \ensuremath{-} (ASCII hyphen-minus in math mode; no unicode minus). Design constants (key const.*): integers with a thousands comma, decimals as written. Strings (decision, gate state) pass, with LaTeX specials escaped.
Small cells (OI-017, OI-022): a ledger value S or status "suppressed" is emitted as S; any BRSET or mBRSET count of 1 to 10 is emitted as S; if one of the
cells of a stratum count group is small, the complementary cells of the group are emitted as S too.
Usage: python src/tables/make_numbers_tex.py [--ledger CSV] [--out TEX]"""
import argparse
import csv
import hashlib
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BAD_KEY = re.compile(r"[%#&~{}\^$\s]")
SMALL_MAX = 10
CRED = ("brset", "mbrset", "gates.clusters", "gates.split")  # key fragments of credentialed (BRSET / mBRSET) rows
GROUP_SUFFIX = ("n_ge3_not4", "n_ge4", "n_severe_ge3", "clusters_ge3_not4", "clusters_ge4", "clusters_ge3", "unscored_clusters", "n_unscored", "scored_clusters")
MINUS = r"\ensuremath{-}"
INT_RE = re.compile(r"^-?\d+$")
NUM_RE = re.compile(r"^-?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")


def is_cred(key):
    return any(f in key for f in CRED) and "deepdrid" not in key


def is_count(key, unit):
    last = key.rsplit(".", 1)[-1]
    if key.startswith("t1.pool.") or key.startswith("t1."):
        return not last.endswith("share")
    if key.startswith("gates.") and (last.startswith("n_") or last == "n"):
        return True
    if last in ("B", "images", "clusters", "n_clusters"):
        return True
    return unit.startswith("count") or "patients per 1,000" in unit and False


def esc(s):
    return re.sub(r"([%#&_{}$])", r"\\1", s).replace("~", r"\textasciitilde{}").replace("^", r"\^{}")


def with_sign(txt, neg):
    return (MINUS + txt) if neg else txt


def fmt_float(x, dec):
    neg = x < 0 and round(abs(x), dec) != 0
    return with_sign(f"{abs(x):.{dec}f}", neg)


def format_value(key, raw, unit):
    """Return (text, kind); kind in count, float, string, S, NA."""
    raw = raw.strip()
    if raw == "S":
        return "S", "S"
    if raw in ("", "NA"):
        return "NA", "NA"
    if not NUM_RE.match(raw):
        return esc(raw), "string"
    if key.startswith("const."):  # design constants: integers with a thousands comma, decimals exactly as the constant is written (0.05, not 0.050)
        return (f"{int(raw):,}", "count") if INT_RE.match(raw) else (raw, "float")
    x = float(raw)
    last = key.rsplit(".", 1)[-1]
    if last in ("p_two", "p_holm") or ".p_" in key[-12:]:
        if "(floor)" in unit and x <= 2 / 1001 + 1e-9:
            return r"\ensuremath{<}\,0.002", "float"
        if x < 0.001:
            return r"\ensuremath{<}\,0.001", "float"
        return f"{x:.3f}", "float"
    if "spearman" in key or "pearson" in key:
        return fmt_float(x, 2), "float"
    if "patients per 1,000" in unit:
        return with_sign(f"{abs(round(x)):,}", round(x) < 0), "count"
    if is_count(key, unit) and abs(x - round(x)) < 1e-9:
        return with_sign(f"{abs(int(round(x))):,}", x < 0), "count"
    return fmt_float(x, 3), "float"


def read_ledger(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def group_of(key):
    """Complement group of a stratum count row: (prefix up to the stratum, 'cnt') or None."""
    last = key.rsplit(".", 1)[-1]
    if key.startswith(("gates.clusters.", "gates.split.")) and last.startswith("n_"):
        return ".".join(key.split(".")[:2])  # whole cluster/split record: one group
    if last in GROUP_SUFFIX and is_cred(key):
        return key.rsplit(".", 1)[0]
    return None


def build_lines(rows):
    keys = [r["key"] for r in rows]
    assert len(keys) == len(set(keys)), "duplicate ledger keys"
    bad = [k for k in keys if BAD_KEY.search(k)]
    if bad:
        raise SystemExit("STOP: ledger keys with characters a csname cannot take: " + ", ".join(bad[:10]))
    # complement suppression: a small value in a credentialed count group suppresses the group
    out = {}
    small_groups = set()
    for r in rows:
        txt, kind = format_value(r["key"], r["value"], r["unit"])
        g = group_of(r["key"])
        if kind == "S" or r["status"] == "suppressed":
            if g:
                small_groups.add(g)
        elif kind == "count" and is_cred(r["key"]) and INT_RE.match(r["value"].strip()) and 0 < int(r["value"]) <= SMALL_MAX:
            if g:
                small_groups.add(g)
    for r in rows:
        key, unit = r["key"], r["unit"]
        txt, kind = format_value(key, r["value"], unit)
        g = group_of(key)
        force = r["status"] == "suppressed" or (g in small_groups if g else False)
        if is_cred(key) and kind == "count" and INT_RE.match(r["value"].strip()) and 0 < int(r["value"]) <= SMALL_MAX:
            force = True
        if force:
            txt, kind = "S", "S"
        out[key] = txt
        for suf, col in ((".lo", "ci_lo"), (".hi", "ci_hi")):
            if r.get(col, "") != "":
                t2, k2 = format_value(key, r[col], unit)
                out[key + suf] = "S" if force else t2
    return [r"\NUMdef{" + k + "}{" + out[k] + "}" for k in sorted(out)]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--ledger", default=str(ROOT / "tables" / "summary.csv"))
    ap.add_argument("--out", default=str(ROOT / "paper" / "common" / "numbers.tex"))
    a = ap.parse_args(argv)
    led = Path(a.ledger)
    lines = build_lines(read_ledger(led))
    md5 = hashlib.md5(led.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    head = [f"% numbers.tex: generated by src/tables/make_numbers_tex.py from {led.name} (md5 of LF-normalised ledger {md5}); do not edit by hand.",
            "% One line per ledger key; <key>.lo and <key>.hi for rows with an interval. S = suppressed small cell (OI-017, OI-022)."]
    outp = Path(a.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text("\n".join(head + lines) + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {outp}: {len(lines)} NUMdef lines")


if __name__ == "__main__":
    sys.exit(main())

"""csv_to_tex.py (FR-B-S10 latex-typesetter).

Converts the generated tables (tables\\*.csv, tables\\T_rule_labels.md) to booktabs LaTeX in paper\\common\\tables\\
and the figure captions (figures\\CAPTIONS.md) to paper\\common\\captions.tex. Cell text is copied verbatim; only LaTeX
special characters are escaped. Dropped columns (layout only, listed in DROP): source/provenance and code-name columns.
Never edit the outputs by hand; rerun this script. Usage: python src\\tables\\csv_to_tex.py
"""
import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "paper" / "common" / "tables"

# name -> (source file, caption, label, columns dropped)
TABLES = {
    "T1": ("tables/T_T1_datasets.csv", "Datasets and target strata.", "tab:T1", {"Source"}),
    "T2": ("tables/T_T2_hierarchy.csv", "Analysis hierarchy: tier, family, correction and permitted claim.", "tab:T2", {"Source"}),
    "labels": ("tables/T_rule_labels.md", "Rule labels used in all figures, tables and text.", "tab:labels", {"Code name"}),
    "T3": ("tables/T_T3_h1.csv", "Confirmatory test of the 0|1 balanced-error change for the pre-specified remedy, per stratum.", "tab:T3", {"Source"}),
    "T4": ("tables/T_T4_harm.csv", "Change in balanced error at the upper boundaries (audit of 100 patients).", "tab:T4", {"Source"}),
    "T_sesp01": ("tables/T_sesp01.csv", "Sensitivity and specificity for any DR (grade 1 or higher against 0) at the 0|1 boundary, shipped and relocated.", "tab:sesp01", {"rule"}),
    "T7": ("tables/T_T7_clinical.csv", "Clinical reading at an audit of 100 patients.", "tab:T7", {"Source"}),
    "T5": ("tables/T_T5_rules_boundaries.csv", "Balanced error by rule and boundary.", "tab:T5", {"Source"}),
    "T6": ("tables/T_T6_sensitivity.csv", "Sensitivity analyses.", "tab:T6", {"Source"}),
}
# CAPTION TEXT above is a layout placeholder only: [CAPTION: need] for the manuscript-writer; the table title in
# CAPTIONS.md does not exist for tables (checked 2026-11-26), so captions are marked below.

ESC = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_",
       "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
       "|": r"\textbar{}", "<": r"\textless{}", ">": r"\textgreater{}"}


def esc(s: str) -> str:
    return "".join(ESC.get(c, c) for c in s)


# Production layout (FR-B-S14): no scaling (resizebox removed) so type stays legible. Main-text tables sit in a
# landscape block in main.tex (footnotesize); supplement tables stay portrait (scriptsize, shrunk only if too wide).
# SPEC: p-columns that wrap long text. HEADS: display names for header cells (same names, broken over two lines).
SIZE = {n: r"\footnotesize" for n in ("T1", "T2", "labels", "T3", "T4", "T_sesp01", "T7")}
SPEC = {
    "T2": r"p{0.12\linewidth}p{0.24\linewidth}p{0.09\linewidth}p{0.19\linewidth}p{0.25\linewidth}",
    "labels": r"p{0.27\linewidth}p{0.42\linewidth}p{0.09\linewidth}p{0.14\linewidth}",
}
# LONG: supplement tables that may exceed a page; typeset as longtable (header repeated on every page, rows never lost).
LONG = {"T5", "T6"}
SPEC["T5"] = r">{\raggedright\arraybackslash}p{0.12\linewidth}>{\raggedright\arraybackslash}p{0.27\linewidth}>{\raggedright\arraybackslash}p{0.17\linewidth}>{\raggedright\arraybackslash}p{0.17\linewidth}>{\raggedright\arraybackslash}p{0.17\linewidth}"
SPEC["T6"] = r">{\raggedright\arraybackslash}p{0.09\linewidth}>{\raggedright\arraybackslash}p{0.13\linewidth}>{\raggedright\arraybackslash}p{0.33\linewidth}>{\raggedright\arraybackslash}p{0.34\linewidth}"
HEADS = {"T_sesp01": {"stratum": "Stratum", "reader_label": "Rule", "Se1_shipped": "Se1\\\\shipped",
                      "Sp1_shipped": "Sp1\\\\shipped", "Se1_relocated": "Se1\\\\relocated",
                      "Sp1_relocated": "Sp1\\\\relocated", "dSe1_lo": "dSe1\\\\lo", "dSe1_hi": "dSe1\\\\hi",
                      "dSp1_lo": "dSp1\\\\lo", "dSp1_hi": "dSp1\\\\hi", "L_shipped_1": "L\\\\shipped 1"}}


def cell(c: str) -> str:
    """Escape a body cell; a hyphen-minus in front of a digit becomes a true minus sign."""
    return re.sub(r"(^|(?<=[\s\[(]))-(?=\d)", "$-$", esc(c))


def head_cell(name: str, h: str) -> str:
    m = HEADS.get(name, {}).get(h)
    if m is None:
        return esc(h)
    return r"\makecell[l]{" + m + "}" if "\\\\" in m else m


def read_rows(path: Path):
    if path.suffix == ".csv":
        with path.open(newline="", encoding="utf-8") as fh:
            return list(csv.reader(fh))
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("|"):
            continue
        cells = [c.strip().replace("\\|", "\x00") for c in re.split(r"(?<!\\)\|", line.strip())[1:-1]]
        cells = [c.replace("\x00", "|") for c in cells]
        if all(re.fullmatch(r":?-+:?", c) for c in cells):
            continue
        rows.append(cells)
    return rows


def render(name, src, caption, label, drop):
    rows = read_rows(ROOT / src)
    head = rows[0]
    keep = [i for i, h in enumerate(head) if h not in drop]
    ncol = len(keep)
    colspec = SPEC.get(name, "l" * ncol)
    cap = TCAPS.get(name)
    capt = esc_caption(cap) if cap else esc(caption) + r" \textbf{[CAPTION: wording by manuscript-writer]}"
    wrap = name in SPEC
    if name in LONG:
        hrow = " & ".join(head_cell(name, head[i]) for i in keep) + r" \\"
        lines = [r"\scriptsize", r"\setlength{\tabcolsep}{4pt}", r"\begin{longtable}{" + colspec + "}",
                 r"\caption{" + capt + r"}\label{" + label + r"}\\",
                 r"\toprule", hrow, r"\midrule", r"\endfirsthead", r"\toprule", hrow, r"\midrule", r"\endhead",
                 r"\bottomrule", r"\endlastfoot"]
        for r in rows[1:]:
            r = r + [""] * (len(head) - len(r))
            lines.append(" & ".join(cell(r[i]) for i in keep) + r" \\")
        lines += [r"\end{longtable}", ""]
        return "\n".join(lines)
    lines = [r"\begin{table}[H]", r"\centering", r"\caption{" + capt + r"}\label{" + label + "}",
             SIZE.get(name, r"\scriptsize"), r"\setlength{\tabcolsep}{4pt}"]
    if wrap:
        lines.append(r"\begin{tabular}{" + colspec + "}")
    else:
        lines.append(r"\begin{adjustbox}{max width=\linewidth}\begin{tabular}{" + colspec + "}")
    lines += [r"\toprule", " & ".join(head_cell(name, head[i]) for i in keep) + r" \\", r"\midrule"]
    for r in rows[1:]:
        r = r + [""] * (len(head) - len(r))
        lines.append(" & ".join(cell(r[i]) for i in keep) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}" if wrap else r"\end{tabular}\end{adjustbox}", r"\end{table}", ""]
    return "\n".join(lines)


def esc_caption(s: str) -> str:
    """Escape LaTeX specials but keep NUM-macro tokens (ledger keys) verbatim."""
    out, pos = [], 0
    for m in re.finditer(r"\\NUM\{[A-Za-z0-9_.]+\}", s):
        out.append(esc(s[pos:m.start()])); out.append(m.group(0)); pos = m.end()
    out.append(esc(s[pos:]))
    return "".join(out)


def table_captions():
    """tables/TABLE_CAPTIONS.md: lines '**ID**. text' (NUM macros kept)."""
    out = {}
    path = ROOT / "tables" / "TABLE_CAPTIONS.md"
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            m = re.match(r"\*\*(\w+)\*\*\.\s*(.*)$", line)
            if m:
                out[m.group(1)] = m.group(2)
    return out


def captions():
    text = (ROOT / "figures" / "CAPTIONS.md").read_text(encoding="utf-8")
    out = ["% Generated by src\\tables\\csv_to_tex.py from figures\\CAPTIONS.md. Do not edit by hand."]
    for line in text.splitlines():
        m = re.match(r"\*\*(F\d+b?) \[([^\]]*)\]\*\*\.\s*(.*)$", line)
        if m:
            fid, tag, body = m.groups()
            body_tex = re.sub(r"\(([A-D])\)", r"\\textbf{(\1)}", esc_caption(body))  # FR-B-S15 GC-17: bold panel letters
            out.append("\\expandafter\\def\\csname cap@%s\\endcsname{%s}" % (fid, body_tex))
    return "\n".join(out) + "\n"


def main():
    global TCAPS
    TCAPS = table_captions()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, (src, cap, lab, drop) in TABLES.items():
        (OUT / (name + ".tex")).write_text(render(name, src, cap, lab, drop), encoding="utf-8", newline="\n")
        print("wrote", name)
    (ROOT / "paper" / "common" / "captions.tex").write_text(captions(), encoding="utf-8", newline="\n")
    print("wrote captions.tex")


if __name__ == "__main__":
    sys.exit(main())

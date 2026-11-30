"""Generate an insertable LaTeX table and matching one-page PDF and PNG."""
import csv
import math
import sys
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

data_root, root = map(Path, sys.argv[1:])
data = data_root / "full_followup"
out = root / "full_followup"
out.mkdir(parents=True, exist_ok=True)
horizons = ["36", "48", "60"]
methods = ["SPT-GAM", "T-GAM", "Direct-GAM", "Pooled-GAM", "Stratified-GAM",
           "Target Cox", "Cox-RCS", "CoxKL", "Trans-Cox"]
comparators = ["T-GAM", "Pooled-GAM", "Stratified-GAM", "Cox-RCS"]


def load(name, key):
    with (data / name).open() as f:
        rows = [r for r in csv.DictReader(f) if r["size"] == "250"]
    result = {(r["h"], r[key]): r for r in rows}
    assert len(result) == len(rows)
    return result


means = load("mean_se.csv", "method")
pairs = load("paired_differences.csv", "comparator")
best_mean = {(h, k): select(float(means[h, m][k]) for m in methods)
             for h in horizons for k, select in [("brier", min), ("auc", max)]}


def formatted(value, digits):
    # Preserve the sign of intervals ending very close to zero.
    while value and round(value, digits) == 0:
        digits += 1
    return f"{value:.{digits}f}"


def contrast(h, comparator, metric):
    row = pairs[h, comparator]
    assert row["count"] == row["attempted"] == "300"
    diff, low, high = [100 * float(row[metric + k]) for k in ("", "_lo", "_hi")]
    expected = 100 * (float(means[h, "SPT-GAM"][metric]) - float(means[h, comparator][metric]))
    assert math.isclose(diff, expected, abs_tol=1e-10) and low <= diff <= high
    if metric == "brier":
        diff, low, high = -diff, -high, -low
    a, b, c = [formatted(v, 2) for v in (diff, low, high)]
    return rf"${a}\;[{b},\,{c}]$"


lines = [r"\begingroup", r"\small", r"\setlength{\tabcolsep}{2pt}",
         r"\renewcommand{\arraystretch}{1.12}",
         r"\noindent\textbf{A}\quad Mean performance (SE)\par",
         r"\noindent\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrr@{}}",
         r"\toprule",
         r" & \multicolumn{2}{c}{3 years} & \multicolumn{2}{c}{4 years} & \multicolumn{2}{c}{5 years} \\",
         r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-7}",
         "Method & " + " & ".join([r"Brier ($\times 10^{-2}$) & AUC (\%)"] * 3) + r" \\", r"\midrule"]
for m in methods:
    cells = []
    for h in horizons:
        row = means[h, m]
        assert row["count"] == row["attempted"] == "300"
        for k in ("brier", "auc"):
            value = float(row[k])
            estimate = f"{100*value:.2f}"
            if value == best_mean[h, k]:
                estimate = rf"\textbf{{{estimate}}}"
            cells.append(f"{estimate} ({100*float(row[k+'_se']):.2f})")
    if m == "Target Cox":
        lines.append(r"\addlinespace[3pt]")
    label = r"\textbf{SPT-GAM}" if m == "SPT-GAM" else m
    if m == "Direct-GAM":
        label = "Source-GAM"
    lines.append(" & ".join([label, *cells]) + r" \\")
lines += [r"\bottomrule\end{tabular*}\par", r"\vspace{8pt}",
          r"\noindent\textbf{B}\quad Paired improvement with SPT-GAM (95\% interval)\par",
          r"\noindent\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrr@{}}",
          r"\toprule Comparator & 3 years & 4 years & 5 years \\ \midrule"]
for metric, label in [("brier", r"Brier reduction (comparator minus SPT-GAM)"),
                      ("auc", r"AUC gain (SPT-GAM minus comparator)")]:
    lines.append(r"\multicolumn{4}{@{}l}{\itshape " + label + r"} \\")
    for m in comparators:
        lines.append(" & ".join([m, *(contrast(h, m, metric) for h in horizons)]) + r" \\")
    if metric == "brier":
        lines.append(r"\addlinespace[3pt]")
lines += [r"\bottomrule\end{tabular*}\par", r"\vspace{4pt}", r"\small",
          r"\noindent Bold denotes the lowest mean Brier score or highest mean AUC among the displayed methods, using unrounded estimates. Brier scores, SEs and reductions are in units of $10^{-2}$. AUC is expressed as a percentage and AUC gains in percentage points. Positive paired improvements favor SPT-GAM.\par",
          r"\noindent Both cohorts use three nodal groups (0, 1--3, and 4 or more). Cox models use full training follow-up. Stratified-GAM adds a cohort intercept to the shared effects. SPT-GAM falls back to T-GAM and then to the target Kaplan--Meier estimate. All entries include 300/300 draws or matched pairs after fallback (100 per outer fold). Supplementary Table~S10 gives native fit counts. Fold means are weighted equally. SEs and pointwise percentile intervals use 2,000 within-fold test-patient bootstrap resamples, with predictions fixed and censoring weights re-estimated.\par",
          r"\endgroup"]
fragment = "\n".join(lines) + "\n"
(out / "clinical_table.tex").write_text(fragment)
wrapper = r"""\documentclass[10pt]{article}
\usepackage{booktabs}
\usepackage{mathptmx}
\pagestyle{empty}
\begin{document}
\newsavebox{\tablebox}
\sbox{\tablebox}{\begin{minipage}{7.10in}\input{clinical_table.tex}\end{minipage}}
\pdfpageheight=\dimexpr\ht\tablebox+\dp\tablebox+24pt\relax
\pdfpagewidth=\dimexpr\wd\tablebox+24pt\relax
\pdfhorigin=12pt
\pdfvorigin=12pt
\shipout\vbox{\hbox{\usebox{\tablebox}}}
\end{document}
"""
with TemporaryDirectory() as folder:
    tmp = Path(folder)
    (tmp / "clinical_table.tex").write_text(fragment)
    (tmp / "preview.tex").write_text(wrapper)
    subprocess.run(["pdflatex", "-interaction=batchmode", "-halt-on-error", "preview.tex"],
                   cwd=tmp, check=True)
    log = (tmp / "preview.log").read_text()
    assert "Overfull" not in log and "(1 page," in log
    (out / "clinical_table.pdf").write_bytes((tmp / "preview.pdf").read_bytes())
subprocess.run(["gs", "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=png16m",
                "-r400", "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4",
                f"-sOutputFile={out / 'clinical_table.png'}", str(out / "clinical_table.pdf")], check=True)

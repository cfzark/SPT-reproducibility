"""Render the nodal gradient table used in the main article."""
import csv
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

data, out = map(Path, sys.argv[1:])
out.mkdir(exist_ok=True, parents=True)
with (data / "node_gradient.csv").open() as f:
    grad = {(r["contrast"], int(r["h"]), r["method"]): r for r in csv.DictReader(f)}
hs = (36, 48, 60)
methods = ["T-GAM", "Pooled-GAM", "Stratified-GAM", "SPT-GAM"]

def pp(row, key):
    return 100 * float(row[key])


WRAPPER = r"""\documentclass[10pt]{article}
\usepackage{booktabs,mathptmx,xcolor}\pagestyle{empty}
\begin{document}\newsavebox{\tbl}
\sbox{\tbl}{\begin{minipage}{7.15in}\input{fragment.tex}\end{minipage}}
\pdfpageheight=\dimexpr\ht\tbl+\dp\tbl+24pt\relax
\pdfpagewidth=\dimexpr\wd\tbl+24pt\relax
\pdfhorigin=12pt\pdfvorigin=12pt\shipout\vbox{\hbox{\usebox{\tbl}}}
\end{document}"""


def build_table(name, lines):
    fragment = "\n".join(lines) + "\n"
    (out / f"{name}.tex").write_text(fragment)
    with TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        (tmp / "fragment.tex").write_text(fragment)
        (tmp / "main.tex").write_text(WRAPPER)
        subprocess.run(["pdflatex", "-halt-on-error", "-interaction=batchmode", "main.tex"], cwd=tmp, check=True)
        log = (tmp / "main.log").read_text()
        assert "Overfull" not in log and "(1 page," in log
        (out / f"{name}.pdf").write_bytes((tmp / "main.pdf").read_bytes())
    subprocess.run(["gs", "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=png16m", "-r300", "-dTextAlphaBits=4",
                    f"-sOutputFile={out / (name + '.png')}", str(out / f"{name}.pdf")], check=True)


header = r"""\begingroup\small\setlength{\tabcolsep}{2pt}\renewcommand{\arraystretch}{1.13}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llrrrrrrrrr@{}}\toprule
& & Observed & \multicolumn{2}{c}{T-GAM} & \multicolumn{2}{c}{Pooled-GAM} & \multicolumn{2}{c}{Stratified-GAM} & \multicolumn{2}{c}{SPT-GAM}\\
\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(l){10-11}
Time & Nodes & RD [95\% CI] & RD & RMSE & RD & RMSE & RD & RMSE & RD & RMSE\\\midrule"""
footer = r"""\bottomrule\end{tabular*}\par\smallskip
\begin{minipage}{\linewidth}\footnotesize RD, risk difference in percentage points relative to patients with no positive nodes. Observed RDs use test-group Kaplan--Meier estimates with pointwise 95\% bootstrap CIs. Predicted RDs are averaged across draws and folds. RMSE summarizes each draw's error against its test-fold RD, in percentage points. Bold marks the lowest unrounded RMSE per row.\end{minipage}
\endgroup"""

lines = header.splitlines()
for h in hs:
    for contrast, label in (("1-3 vs 0", "1--3 vs 0"), ("4+ vs 0", r"$\geq$4 vs 0")):
        r = grad[contrast, h, "T-GAM"]
        observed = f"{pp(r,'obs'):.1f} [{pp(r,'obs_lo'):.1f}, {pp(r,'obs_hi'):.1f}]"
        cells = [f"{h//12} y" if contrast == "1-3 vs 0" else "", label, observed]
        best = min(pp(grad[contrast, h, m], "rmse") for m in methods)
        for m in methods:
            r = grad[contrast, h, m]
            rmse = pp(r, "rmse")
            value = f"{rmse:.1f}"
            cells += [f"{pp(r,'pr'):.1f}", r"\textbf{" + value + "}" if rmse == best else value]
        lines.append(" & ".join(cells) + r" \\")
    lines.append(r"\addlinespace[2pt]")
build_table("nodal_gradient", lines + footer.splitlines())

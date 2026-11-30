"""Generate the three supplementary clinical table fragments."""
import csv
import sys
from pathlib import Path

data, out = map(Path, sys.argv[1:])
cohort_counts = Path(__file__).resolve().parents[1] / "reference/clinical/cohort_counts.csv"
out.mkdir(parents=True, exist_ok=True)

def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))

def save(name, head, rows, foot):
    lines = [head, *rows, foot]
    (out / (name + ".tex")).write_text("\n".join(lines) + "\n")

def line(cells):
    return " & ".join(cells) + r" \\"

hs = (36, 48, 60)

rows = [line([record["characteristic"].replace(">=", r"$\geq$").replace("1-3", "1--3"),
              f"{int(record['SCAN-B']):,}", f"{int(record['METABRIC']):,}"])
        for record in read(cohort_counts)]

save("cohorts", r"""\begin{table}[htbp]\centering\caption{Analytic cohorts and cumulative outcome counts.}\label{tab:cohorts}
\begingroup\small\setlength{\tabcolsep}{2pt}\renewcommand{\arraystretch}{1.13}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrr@{}}\toprule
Characteristic & SCAN-B (source) & METABRIC (target)\\\midrule""", rows, r"""\bottomrule\end{tabular*}\par\smallskip
\begin{minipage}{\linewidth}\footnotesize Counts in the last six rows are cumulative through the indicated horizon.\end{minipage}
\endgroup
\end{table}""")

native = {(r["method"], r["size"], int(r["h"])): r["native_ok"]
          for r in read(data / "full_followup/fallback_counts.csv")}
rows = []
for m in ("SPT-GAM","T-GAM","Direct-GAM","Pooled-GAM","Stratified-GAM","Target Cox","Cox-RCS","CoxKL","Trans-Cox"):
    counts = ["/".join(native[m, size, h] for h in hs) for size in ("100","250","500","1000","all")]
    rows.append(line(["Source-GAM" if m=="Direct-GAM" else m] + counts))

save("native_fits", r"""\begin{table}[htbp]\centering\caption{Native fits by target training size, for the full-follow-up analysis.}\label{tab:native}
\begingroup\small\setlength{\tabcolsep}{2pt}\renewcommand{\arraystretch}{1.13}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrr@{}}\toprule
Method & 100 & 250 & 500 & 1,000 & Full pool\\\midrule""", rows, r"""\bottomrule\end{tabular*}\par\smallskip
\begin{minipage}{\linewidth}\footnotesize Entries give counts at 3/4/5 years. Each denominator is 300 for the four subsampled sizes and three for the full training pool. The difference from the denominator counts draws that used fallback predictions.\end{minipage}
\endgroup
\end{table}""")

methods = ("T-GAM", "SPT-GAM", "SPT-Cox", "SPT-NN")
scores = {(r["method"], r["size"], int(r["h"])): r for r in read(data / "full_followup/mean_se.csv")}
rows = []
for size in ("100","250"):
    if rows:
        rows.append(r"\addlinespace")
    rows.append(r"\multicolumn{7}{@{}l}{" + size + r" target training patients} \\")
    for m in methods:
        cells = [m]
        for h in hs:
            for metric, select in (("brier",min), ("auc",max)):
                best = select(float(scores[k,size,h][metric]) for k in methods)
                val = float(scores[m,size,h][metric])
                se = float(scores[m,size,h][metric+"_se"])
                show = f"{100*val:.2f}"
                if best==val:
                    show = r"\textbf{" + show + "}"
                cells.append(f"{show} ({100*se:.2f})")
        rows.append(line(cells))

save("clinical_source_learners", r"""\begin{table}[htbp]\centering
\caption{Prediction of METABRIC mortality with three SCAN-B source learners.}\label{tab:clinical_sources}
\begingroup\small\setlength{\tabcolsep}{3pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrr@{}}\toprule
& \multicolumn{2}{c}{3 years} & \multicolumn{2}{c}{4 years} & \multicolumn{2}{c}{5 years} \\
\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-7}
Method & Brier & AUC & Brier & AUC & Brier & AUC \\\midrule""", rows, r"""\bottomrule\end{tabular*}\par\smallskip
\begin{minipage}{\linewidth}\footnotesize Entries are means (SE) across three equally weighted test folds, each with 100 target training draws. Brier scores are in units of $10^{-2}$ and time-dependent AUCs are percentages. Standard errors use 2,000 within-fold bootstrap samples of test patients with fitted predictions held fixed. Bold identifies the lowest mean Brier score or highest mean AUC within each size and horizon.\end{minipage}
\endgroup\end{table}""")

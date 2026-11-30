"""Plot the target training size comparison."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np

import sys
data_root, out = map(Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=True)
horizons = (36, 48, 60)
sizes = ("100", "250", "500", "1000", "all")
styles = {
    "SPT-GAM": ("#95264a", "o", "-"),
    "T-GAM": ("#282828", "s", "--"),
    "Cox-RCS": ("#b16724", "v", "-."),
    "CoxKL": ("#237ca3", "^", ":"),
    "Source-GAM": ("#397461", None, (0, (5, 2, 1, 2))),
}

def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))

def read_scores():
    rows = read_csv(data_root / "full_followup" / "mean_se.csv")
    scores = {}
    for r in rows:
        method, size, horizon = r["method"], r["size"], int(r["h"])
        if method == "Direct-GAM":
            method = "Source-GAM"
        if method in styles:
            key = method, size, horizon
            assert key not in scores
            assert int(r["count"]) == int(r["attempted"]) == (3 if size == "all" else 300)
            scores[key] = [100 * float(r[name]) for name in ("auc", "brier")]
            assert np.isfinite(scores[key]).all()
    assert len(scores) == len(styles) * len(horizons) * len(sizes)
    return scores

scores = read_scores()
folds = read_csv(data_root / "full_followup" / "folds.csv")
pool = [int(r["train"]) for r in folds if int(r["h"]) == horizons[0]]
x = [int(s) for s in sizes[:-1]] + [np.mean(pool)]
plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#a2a6aa"})

fig, axes = plt.subplots(2, 3, figsize=(10, 5.35), sharex=True)
fig.subplots_adjust(left=.09, right=.985, top=.847, bottom=.121, wspace=.24, hspace=.2)
for column, horizon in enumerate(horizons):
    axes[0, column].set_title(f"{horizon // 12}-year mortality", fontsize=11, pad=8)
    for metric, ax in enumerate(axes[:, column]):
        for method, (color, marker, line) in styles.items():
            if method == "Source-GAM":
                levels = [scores[method, size, horizon][metric] for size in sizes]
                np.testing.assert_allclose(levels, levels[0], rtol=0, atol=1e-10)
                ax.axhline(levels[0], color=color, linestyle=line, linewidth=1.4,
                           label=method, zorder=1.8)
                continue
            primary = method == "SPT-GAM"
            ax.plot(x, [scores[method, size, horizon][metric] for size in sizes],
                    color=color, marker=marker, linestyle=line, label=method,
                    linewidth=2.2 if primary else 1.45, markersize=4.8 if primary else 4.1,
                    markerfacecolor=color if primary else "white", markeredgewidth=1,
                    zorder=4 if primary else 2)
        ax.grid(axis="y", color="#dfe1e3", linewidth=.65)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, width=.7, color="#999999")
        ax.set_xticks(x, ["100", "250", "500", "1,000", "Full"])
        ax.set_xlim(43, x[-1] + 53)
        if metric == 0:
            ax.set_ylim(64, 78)
            ax.set_yticks([65, 68, 71, 74, 77])
        else:
            # Identical 3-unit spans across horizons.
            lower = {36: 9, 48: 12, 60: 14.5}[horizon]
            ax.set_ylim(lower, lower + 3)
            ax.set_yticks(np.arange(lower, lower + 3.01, .5))
            ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
        assert all(ax.get_ylim()[0] <= p <= ax.get_ylim()[1]
                   for line in ax.lines for p in line.get_ydata())
axes[0, 0].set_ylabel("Time-dependent AUC (%)")
axes[1, 0].set_ylabel("IPCW Brier score (×10⁻²)")
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=len(styles), frameon=False,
           bbox_to_anchor=(.52, .992), columnspacing=1.6)
fig.text(.537, .024, "Number of METABRIC patients used for training", ha="center", fontsize=10)
for extension in ("pdf", "png"):
    fig.savefig(out / f"budget_full_followup.{extension}", dpi=300)
plt.close(fig)

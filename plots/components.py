"""Render the manuscript's matched comparisons from replication-level contrasts."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("output", type=Path)
output = parser.parse_args().output
project = Path(__file__).resolve().parents[1]
data = pd.read_csv(project / "reference/ablation_contrasts.csv")
methods = {
    "NoRes-cal__OneSE-half": "SPT", "Teacher-cal__OneSE-half": "PR-GAM",
    "Rho1-cal__OneSE-half": r"Fixed $\rho=1$", "NoRes-raw__OneSE-half": "Uncalibrated",
    "NoRes-cal__fixed0": "No soft labels", "SingleWeight-TauCV-half": "DST",
}
scenarios = {"level": "Level shift", "shape": "Shape change",
             "reverse": "Direction reversal", "D": "Structural mismatch (D)"}
metrics = {"brier_relative": "Relative Brier change (%)", "auc_pp": "AUC change (percentage points)"}
plt.rcParams.update({"font.size": 10.5, "pdf.fonttype": 42})
fig = plt.figure(figsize=(10.5, 5.65))
grid = fig.add_gridspec(5, 4, height_ratios=[1, .43, 1, .43, .18],
                        left=.135, right=.985, top=.91, bottom=.03, wspace=.22, hspace=.13)
labels = []
for row, (metric, xlabel) in enumerate(metrics.items()):
    panels = []
    for col, (scenario, title) in enumerate(scenarios.items()):
        ax = fig.add_subplot(grid[2*row, col])
        panels.append(ax)
        selected = data[(data.metric == metric) & (data.scenario == scenario)]
        values = selected.pivot(index="rep", columns="method", values="contrast")[list(methods)]
        assert values.shape == (100, 6) and np.isfinite(values).all().all()
        if row == 1 and scenario != "D":
            assert abs((values.iloc[:, 0] - values.iloc[:, -1]).mean()) < .003
        pos = np.arange(1, len(methods) + 1)
        boxes = ax.boxplot(values.to_numpy(), vert=False, positions=pos, widths=.56,
                           patch_artist=True, medianprops={"color": "#25313b"},
                           flierprops={"marker": ".", "ms": 2.5, "mec": "#889298"})
        for i, box in enumerate(boxes["boxes"]):
            box.set(facecolor="#78c4bb" if i == 0 else "#e0e5e8", edgecolor="#53616c")
        ax.scatter(values.mean(), pos, s=12, marker="D", color=["#095d53"]+["#35434d"]*5, zorder=3)
        ax.axvline(0, ls="--", lw=.8, color="#53616c")
        ax.set_ylim(6.6, .4)
        ax.set_yticks(pos, list(methods.values()))
        ax.tick_params(axis="y", length=0, labelleft=col == 0)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="x", lw=.45, color="#e3e6e8")
        if row == 0:
            ax.set_title(title, fontsize=11)
    area = fig.add_subplot(grid[2*row+1, :])
    area.set_axis_off()
    label = area.text(.5, .36, xlabel, ha="center", va="center", fontsize=11, transform=area.transAxes)
    labels.append((panels, label))
legend = fig.add_subplot(grid[4, :])
legend.set_axis_off()
legend.legend(handles=[Line2D([], [], ls="", marker="D", color="#35434d", ms=4, label="Mean"),
                      Line2D([], [], color="#25313b", label="Median"),
                      Line2D([], [], ls="--", color="#53616c", label="No change from T-GAM")],
              loc="center", ncol=3, frameon=False)
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
for panels, label in labels:
    bottom = min(t.get_window_extent(renderer).y0 for ax in panels for t in ax.get_xticklabels())
    gap = (bottom - label.get_window_extent(renderer).y1) * 72 / fig.dpi
    assert gap > 8, gap
    print(f"Tick-to-label clearance: {gap:.1f} points")
fig.savefig(output)

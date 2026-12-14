"""EF at the top 5% for both targets on ONE axes: two clusters of three bars.

One axis is the honest way to show these together — the two EF ceilings are
20.0 (ESR1_ant) and 19.3 (PKM2), close enough that a single scale is fair and
the note can be made once rather than per panel.

    python3 talk/chart_ef5_single.py <esr1_ef_table.csv> <pkm2_ef_table.csv> <outdir>
"""

import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE = "#12284B", "#FF542E"
INK, SUB, GRID, BASE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 16,
    "axes.edgecolor": BASE, "axes.labelcolor": SUB, "text.color": INK,
    "xtick.color": SUB, "ytick.color": SUB, "axes.titlecolor": INK,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False,
})

METHODS = ["pharm_matchcount", "vina", "cnn_vs"]
PRETTY = {"pharm_matchcount": "pharmit", "vina": "Vina", "cnn_vs": "CNN_VS"}
COLOR = {"pharm_matchcount": ORANGE, "vina": BLUE, "cnn_vs": "#7d93b1"}

rows = {}
for path, target in ((sys.argv[1], "ESR1"), (sys.argv[2], "PKM2")):
    for r in csv.DictReader(open(path)):
        rows[(target, r["method"])] = r
OUT = sys.argv[3].rstrip("/") + "/"

TARGETS = ["ESR1", "PKM2"]
w, gap = 0.13, 0.006
fig, ax = plt.subplots(figsize=(8.6, 6.0))
x = np.arange(len(TARGETS)) * 0.72
for i, m in enumerate(METHODS):
    off = (i - (len(METHODS) - 1) / 2) * (w + gap)
    vals = [float(rows[(t, m)]["ef5"]) for t in TARGETS]
    lo = [v - float(rows[(t, m)]["ef5_lo"]) for v, t in zip(vals, TARGETS)]
    hi = [float(rows[(t, m)]["ef5_hi"]) - v for v, t in zip(vals, TARGETS)]
    ax.bar(x + off, vals, w, color=COLOR[m], label=PRETTY[m], zorder=3)
    ax.errorbar(x + off, vals, yerr=[lo, hi], fmt="none", ecolor=SUB,
                elinewidth=1.5, capsize=4, zorder=4)
ax.axhline(1.0, color=BASE, lw=2, zorder=2)
ax.set_xticks(x)
ax.set_xticklabels(TARGETS)
ax.set_xlim(x[0] - 0.36, x[-1] + 0.36)
ax.set_ylabel("Enrichment factor at the top 5%")
ax.set_ylim(0, 7.6)
ax.yaxis.grid(True, color=GRID, lw=1)
ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=15, ncol=3, loc="upper center",
          bbox_to_anchor=(0.5, 1.10), columnspacing=1.6, handlelength=1.2)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(OUT + "chart_ef5_single.png", dpi=200)
plt.close(fig)
print("wrote", OUT + "chart_ef5_single.png")

"""AUC for Vina and CNN_VS, one panel per target, in the style of the EF chart.

The y axis starts at 0.5, which is chance for AUC, so a bar's length is the
margin over random rather than an arbitrary distance from zero. On a 0-based
axis 0.54 and 0.78 look nearly the same height, which would be the misleading
picture here. Bars carry stratified bootstrap CIs; no titles, no on-chart
numbers.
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
    "font.family": "DejaVu Sans", "font.size": 15,
    "axes.edgecolor": BASE, "axes.labelcolor": SUB, "text.color": INK,
    "xtick.color": SUB, "ytick.color": SUB, "axes.titlecolor": INK,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False,
})

METHODS = ["vina", "cnn_vs"]
PRETTY = {"vina": "Vina", "cnn_vs": "CNN_VS"}
COLOR = {"vina": BLUE, "cnn_vs": ORANGE}
CHANCE = 0.5

rows = list(csv.DictReader(open(sys.argv[1])))
OUT = sys.argv[2].rstrip("/") + "/"
targets = []
for r in rows:
    if r["target"] not in targets:
        targets.append(r["target"])
by = {(r["target"], r["method"]): r for r in rows}

top = max(float(r["auc_hi"]) for r in rows)
fig, axes = plt.subplots(1, len(targets), figsize=(4.4 * len(targets), 5.8),
                         sharey=True)
for ax, t in zip(np.atleast_1d(axes), targets):
    xs = np.arange(len(METHODS)) * 0.55
    for x, m in zip(xs, METHODS):
        r = by[(t, m)]
        v, lo, hi = (float(r["auc"]), float(r["auc_lo"]), float(r["auc_hi"]))
        ax.bar(x, v - CHANCE, 0.36, bottom=CHANCE, color=COLOR[m], zorder=3)
        ax.errorbar(x, v, yerr=[[v - lo], [hi - v]], fmt="none", ecolor=SUB,
                    elinewidth=1.5, capsize=4, zorder=4)
    ax.axhline(CHANCE, color=BASE, lw=2, zorder=2)
    ax.set_xticks(xs)
    ax.set_xticklabels([PRETTY[m] for m in METHODS])
    ax.set_xlim(xs[0] - 0.42, xs[-1] + 0.42)
    ax.set_ylim(CHANCE, top + 0.03)
    ax.yaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    ax.set_title(t, fontsize=15, color=SUB, pad=10, loc="left")
np.atleast_1d(axes)[0].set_ylabel("AUC   (0.5 = random ranking)")

fig.tight_layout()
fig.savefig(OUT + "chart_auc_compare.png", dpi=200)
plt.close(fig)
print("wrote", OUT + "chart_auc_compare.png")

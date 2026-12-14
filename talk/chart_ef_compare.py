"""EF at 0.5 / 1 / 5% for the pharmacophore match count beside the four GNINA
scores, one panel per target, unlabelled (no title, no on-chart numbers).

Absolute EF with a separate y-axis per panel, because the two targets have
very different ceilings (49.0 for ESR1_ant, 19.3 for PKM2) and dividing by the
ceiling would hide that Vina's 2.55 on PKM2 is a much larger share of what is
achievable there than the same number would be on ESR1_ant.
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

METHODS = ["pharm_matchcount", "vina", "cnn_vs"]
PRETTY = {"pharm_matchcount": "pharmit", "vina": "Vina",
          "cnnscore": "CNNscore", "cnnaffinity": "CNNaffinity",
          "cnn_vs": "CNN_VS"}
COLOR = {"pharm_matchcount": ORANGE, "vina": BLUE, "cnn_vs": "#7d93b1"}
DEPTHS = [("ef5", "top 5%")]

TABLES = [(sys.argv[1], "ESR1_ant   (EF ceiling 20.0 at the top 5%)"),
          (sys.argv[2], "PKM2   (EF ceiling 19.3 at the top 5%)")]
OUT = sys.argv[3].rstrip("/") + "/"

fig, axes = plt.subplots(1, 2, figsize=(11, 6.2))
for ax, (path, name) in zip(axes, TABLES):
    rows = {r["method"]: r for r in csv.DictReader(open(path))}
    x = np.arange(len(DEPTHS))
    # narrower bars on the single-depth version, with the spacing pulled in
    # to match so the group still reads as one block rather than three
    # bars adrift
    w = 0.38 / len(METHODS) if len(DEPTHS) == 1 else 0.19
    step = w + (0.022 if len(DEPTHS) == 1 else 0.012)
    for i, m in enumerate(METHODS):
        off = (i - (len(METHODS) - 1) / 2) * step
        vals = [float(rows[m][k]) for k, _ in DEPTHS]
        lo = [max(0.0, v - float(rows[m][k + "_lo"])) for v, (k, _) in zip(vals, DEPTHS)]
        hi = [max(0.0, float(rows[m][k + "_hi"]) - v) for v, (k, _) in zip(vals, DEPTHS)]
        ax.bar(x + off, vals, w, color=COLOR[m], label=PRETTY[m], zorder=3)
        ax.errorbar(x + off, vals, yerr=[lo, hi], fmt="none", ecolor=SUB,
                    elinewidth=1.4, capsize=3, zorder=4)
        # a zero bar must still read as a measured zero, not a missing bar
        for xi, v in zip(x + off, vals):
            if v == 0:
                ax.plot([xi - w / 2, xi + w / 2], [0, 0], color=COLOR[m],
                        lw=4, solid_capstyle="butt", zorder=5)
    ax.axhline(1.0, color=BASE, lw=2, zorder=2)
    if len(DEPTHS) == 1:
        ax.set_xticks([(i - (len(METHODS) - 1) / 2) * step
                       for i in range(len(METHODS))])
        # the bars sit adjacent, so the labels no longer fit upright
        # the shared legend names the methods, so the bars carry no labels
        ax.set_xticklabels([])
        ax.tick_params(axis="x", length=0)
    else:
        ax.set_xticks(x)
        ax.set_xticklabels([d[1] for d in DEPTHS])
    if len(DEPTHS) == 1:
        # fixed, so narrowing the bars narrows them on the page instead of
        # letting the axes shrink around them
        ax.set_xlim(-0.64, 0.64)
    ax.set_xlabel("Method" if len(DEPTHS) == 1 else "")
    ax.set_ylabel("Enrichment factor")
    ax.yaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    ax.set_ylim(bottom=0)
    ax.set_title(name, fontsize=15, color=SUB, pad=12, loc="left")

handles, labels_ = np.atleast_1d(axes)[0].get_legend_handles_labels()
fig.legend(handles, labels_, frameon=False, fontsize=14, ncol=3,
           loc="upper center", bbox_to_anchor=(0.5, 1.0),
           columnspacing=1.6, handlelength=1.2)
fig.tight_layout(rect=(0, 0, 1, 0.89))
# the two panels keep their own y scales, so they sit close but never share
# an axis: both keep their tick numbers and their own "Enrichment factor"
fig.subplots_adjust(wspace=0.22)
fig.savefig(OUT + "chart_ef5_compare.png", dpi=200)
plt.close(fig)
print("wrote", OUT + "chart_ef5_compare.png")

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

METHODS = ["pharm_matchcount", "vina", "cnnscore", "cnnaffinity", "cnn_vs"]
PRETTY = {"pharm_matchcount": "Pharmacophore\nmatch count", "vina": "Vina",
          "cnnscore": "CNNscore", "cnnaffinity": "CNNaffinity",
          "cnn_vs": "CNN_VS"}
COLOR = {"pharm_matchcount": ORANGE, "vina": BLUE, "cnnscore": "#3d5a85",
         "cnnaffinity": "#6b84ab", "cnn_vs": "#9fb0c6"}
DEPTHS = [("ef0.5", "top 0.5%"), ("ef1", "top 1%"), ("ef5", "top 5%")]

TABLES = [(sys.argv[1], "ESR1_ant   (EF ceiling 49.0 / 49.0 / 20.0)"),
          (sys.argv[2], "PKM2   (EF ceiling 19.3)")]
OUT = sys.argv[3].rstrip("/") + "/"

fig, axes = plt.subplots(1, 2, figsize=(15, 6.4))
for ax, (path, name) in zip(axes, TABLES):
    rows = {r["method"]: r for r in csv.DictReader(open(path))}
    x = np.arange(len(DEPTHS))
    w = 0.165
    for i, m in enumerate(METHODS):
        off = (i - (len(METHODS) - 1) / 2) * (w + 0.012)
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
    ax.set_xticks(x)
    ax.set_xticklabels([d[1] for d in DEPTHS])
    ax.set_xlabel("Depth in the ranked library")
    ax.set_ylabel("Enrichment factor")
    ax.yaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    ax.set_ylim(bottom=0)
    ax.set_title(name, fontsize=15, color=SUB, pad=12, loc="left")

handles, labels_ = axes[0].get_legend_handles_labels()
fig.legend(handles, labels_, frameon=False, fontsize=14, ncol=5,
           loc="upper center", bbox_to_anchor=(0.5, 1.0),
           columnspacing=1.6, handlelength=1.2)
fig.tight_layout(rect=(0, 0, 1, 0.89))
fig.savefig(OUT + "chart_ef_compare.png", dpi=200)
plt.close(fig)
print("wrote", OUT + "chart_ef_compare.png")

"""The EF5% and AUC charts as a matched pair, from one layout.

Same three targets, same two methods, same figure size, panel widths, bar
widths, fonts, colours, error-bar style and panel titles. The only difference
is the y axis and where its chance line sits: EF = 1.0, AUC = 0.5. Drawing
both from this one function is what guarantees they sit identically on
consecutive slides.

    python3 talk/chart_pair.py <ef5_table.csv> <auc_table.csv> <outdir>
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


def draw(path, col, chance, ylabel, outfile):
    rows = list(csv.DictReader(open(path)))
    targets = []
    for r in rows:
        if r["target"] not in targets:
            targets.append(r["target"])
    by = {(r["target"], r["method"]): r for r in rows}
    top = max(float(r[col + "_hi"]) for r in rows)

    fig, axes = plt.subplots(1, len(targets), figsize=(4.4 * len(targets), 5.8),
                             sharey=True)
    for ax, t in zip(np.atleast_1d(axes), targets):
        xs = np.arange(len(METHODS)) * 0.55
        for x, m in zip(xs, METHODS):
            r = by[(t, m)]
            v = float(r[col])
            lo, hi = float(r[col + "_lo"]), float(r[col + "_hi"])
            ax.bar(x, v - chance, 0.36, bottom=chance, color=COLOR[m], zorder=3)
            ax.errorbar(x, v, yerr=[[max(0.0, v - lo)], [max(0.0, hi - v)]],
                        fmt="none", ecolor=SUB, elinewidth=1.5, capsize=4,
                        zorder=4)
        ax.axhline(chance, color=BASE, lw=2, zorder=2)
        ax.set_xticks(xs)
        ax.set_xticklabels([PRETTY[m] for m in METHODS])
        ax.set_xlim(xs[0] - 0.42, xs[-1] + 0.42)
        ax.set_ylim(chance, top + 0.05 * (top - chance))
        ax.yaxis.grid(True, color=GRID, lw=1)
        ax.set_axisbelow(True)
        ax.set_title(t, fontsize=15, color=SUB, pad=10, loc="left")
    np.atleast_1d(axes)[0].set_ylabel(ylabel)
    fig.tight_layout()
    fig.savefig(outfile, dpi=200)
    plt.close(fig)
    print("wrote", outfile)


if __name__ == "__main__":
    ef5, auc, out = sys.argv[1], sys.argv[2], sys.argv[3].rstrip("/") + "/"
    draw(ef5, "ef5", 1.0,
         "Enrichment factor at the top 5%   (1.0 = random)",
         out + "chart_ef5_docking.png")
    draw(auc, "auc", 0.5,
         "AUC   (0.5 = random ranking)",
         out + "chart_auc_docking.png")

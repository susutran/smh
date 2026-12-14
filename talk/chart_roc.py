"""ROC curves for the four GNINA scores, one panel per target.

A bar chart of AUC would hide the thing that matters for a non-expert
audience: how close these curves sit to the random diagonal. The diagonal is
drawn in every panel and AUC goes in the legend, which is the one place a
number on the chart earns its space. No titles, no other annotations.

Ties are handled by stepping diagonally through each tie block, so a block of
identical scores contributes its expected ROC segment rather than whatever the
sort order happened to be; the area under the curve drawn here is therefore
the same number enrich.auc reports.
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
    "font.family": "DejaVu Sans", "font.size": 14,
    "axes.edgecolor": BASE, "axes.labelcolor": SUB, "text.color": INK,
    "xtick.color": SUB, "ytick.color": SUB, "axes.titlecolor": INK,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False,
})

DIRECTIONS = {"vina": "lower", "cnnscore": "higher",
              "cnnaffinity": "higher", "cnn_vs": "higher"}
PRETTY = {"vina": "Vina", "cnnscore": "CNNscore",
          "cnnaffinity": "CNNaffinity", "cnn_vs": "CNN_VS"}
COLOR = {"vina": BLUE, "cnn_vs": ORANGE,
         "cnnscore": "#9fb0c6", "cnnaffinity": "#6b84ab"}
ORDER = ["vina", "cnn_vs", "cnnaffinity", "cnnscore"]


def roc(scores, labels):
    """Tie-aware ROC. Returns (fpr, tpr, auc)."""
    s = np.asarray(scores, dtype=float)
    y = np.asarray(labels).astype(bool)
    order = np.argsort(-s, kind="stable")
    s, y = s[order], y[order]
    # one step per distinct score, so tie blocks become one diagonal segment
    edges = np.flatnonzero(np.diff(s)) + 1
    idx = np.concatenate([[0], edges, [s.size]])
    tp = np.concatenate([[0], np.cumsum(y)[idx[1:] - 1]])
    fp = np.concatenate([[0], np.cumsum(~y)[idx[1:] - 1]])
    tpr, fpr = tp / tp[-1], fp / fp[-1]
    return fpr, tpr, float(np.trapezoid(tpr, fpr))


TARGETS = [(sys.argv[i], sys.argv[i + 1]) for i in range(1, len(sys.argv) - 1, 2)]
OUT = sys.argv[-1].rstrip("/") + "/"

fig, axes = plt.subplots(1, len(TARGETS), figsize=(5.3 * len(TARGETS), 5.6))
for ax, (path, name) in zip(np.atleast_1d(axes), TARGETS):
    rows = list(csv.DictReader(open(path)))
    labels = np.array([int(r["label"]) for r in rows])
    ax.plot([0, 1], [0, 1], color=BASE, lw=2, zorder=2)
    for m in ORDER:
        if m not in rows[0]:
            continue
        raw = np.array([float(r[m]) if r[m] not in ("", "NA") else np.nan
                        for r in rows])
        s = raw if DIRECTIONS[m] == "higher" else -raw
        ok = np.isfinite(s)
        s = np.where(ok, s, np.nanmin(s[ok]) - 1.0)
        fpr, tpr, a = roc(s, labels)
        ax.plot(fpr, tpr, color=COLOR[m], lw=3 if m in ("vina", "cnn_vs") else 2,
                label=f"{PRETTY[m]}   {a:.2f}", zorder=3)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("Fraction of inactives ranked above")
    ax.set_ylabel("Fraction of actives found")
    ax.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    ax.set_title(name, fontsize=15, color=SUB, pad=10, loc="left")
    ax.legend(frameon=False, fontsize=13, loc="lower right",
              handlelength=1.4, borderpad=0.2, labelspacing=0.35)

fig.tight_layout()
fig.savefig(OUT + "chart_roc.png", dpi=200)
plt.close(fig)
print("wrote", OUT + "chart_roc.png")

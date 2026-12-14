"""Two PKM2 pharmacophore figures for the deck, unlabelled (no titles, no
value annotations) so the caption can live on the slide.

  1. chart_pkm2_kcurve.png  -- enrichment vs triangle-match-count cutoff
  2. chart_pkm2_grid.png    -- hit rate, vina decile x match-count band
"""

import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

BLUE, ORANGE = "#12284B", "#FF542E"
INK, SUB, GRID, BASE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 17,
    "axes.edgecolor": BASE, "axes.labelcolor": SUB, "text.color": INK,
    "xtick.color": SUB, "ytick.color": SUB, "axes.titlecolor": INK,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False,
})

KCURVE = sys.argv[1]
GRID_CSV = sys.argv[2]
OUT = sys.argv[3].rstrip("/") + "/"

# ---- Chart 1: cumulative enrichment vs match-count cutoff -------------------
rows = list(csv.DictReader(open(KCURVE)))
k = np.array([int(r["k_at_least"]) for r in rows])
enr = np.array([float(r["enrichment"]) for r in rows])
n = np.array([int(r["n_molecules"]) for r in rows])
keep = n >= 200          # past this the tail is a few dozen molecules

fig, ax = plt.subplots(figsize=(11, 6.0))
ax.axhline(1.0, color=BASE, lw=2)
ax.plot(k[keep], enr[keep], color=BLUE, lw=3)
peak = int(np.argmax(enr[keep]))
ax.plot(k[keep][peak], enr[keep][peak], "o", ms=13, color=ORANGE, zorder=5)
ax.set_xlabel("Molecule matches at least this many of the 139 triangles")
ax.set_ylabel("Enrichment over the 5.18% base hit rate")
ax.set_ylim(0.9, 1.8)
ax.set_xlim(0, k[keep].max())
ax.yaxis.grid(True, color=GRID, lw=1)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(OUT + "chart_pkm2_kcurve.png", dpi=200)
plt.close(fig)

# ---- Chart 2: vina decile x match-count band, hit rate ---------------------
grid = list(csv.DictReader(open(GRID_CSV)))
bands = [c[:-2] for c in grid[0] if c.endswith("_n")]
labels = {"k0_0": "0", "k1_9": "1-9", "k10_24": "10-24",
          "k25_34": "25-34", "k35_134": "35+"}
deciles = [r["decile"] for r in grid]

mat = np.full((len(grid), len(bands)), np.nan)
for i, r in enumerate(grid):
    for j, b in enumerate(bands):
        nn = int(r[f"{b}_n"])
        if nn:
            mat[i, j] = 100.0 * int(r[f"{b}_act"]) / nn

cmap = LinearSegmentedColormap.from_list("ill", ["#ffffff", "#9fb0c6", BLUE])
cmap.set_bad("#f2f2f2")
fig, ax = plt.subplots(figsize=(11, 7.0))
im = ax.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=0, vmax=12, aspect="auto")
ax.set_xticks(range(len(bands)))
ax.set_xticklabels([labels.get(b, b) for b in bands])
ax.set_yticks(range(len(deciles)))
ax.set_yticklabels(deciles)
ax.set_xlabel("Triangles matched")
ax.set_ylabel("Vina score percentile band")
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
cb.set_label("Actives in the cell (%)", color=SUB)
cb.outline.set_visible(False)
cb.ax.tick_params(color=SUB, labelcolor=SUB, length=0)
fig.tight_layout()
fig.savefig(OUT + "chart_pkm2_grid.png", dpi=200)
plt.close(fig)
print("wrote", OUT + "chart_pkm2_kcurve.png", "and", OUT + "chart_pkm2_grid.png")

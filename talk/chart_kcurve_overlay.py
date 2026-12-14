"""ESR1_ant and PKM2 match-count enrichment curves on one axes.

THE X AXIS PROBLEM. The two templates do not have the same number of
triangles: the ESR1_ant crystal ligand yields 56, the PKM2 one 139. "Matched
at least 20 triangles" therefore means something quite different on each
target, so raw k is not comparable and the default here is k as a FRACTION of
that template's triangles. The raw-k version is written too, for the case
where the absolute count is the point.

Each curve stops where its cutoff keeps fewer than 200 molecules, past which
the tail is a few dozen molecules of noise.

    python3 talk/chart_kcurve_overlay.py <esr1_kcurve.csv> <pkm2_kcurve.csv> <outdir>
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
    "font.family": "DejaVu Sans", "font.size": 17,
    "axes.edgecolor": BASE, "axes.labelcolor": SUB, "text.color": INK,
    "xtick.color": SUB, "ytick.color": SUB, "axes.titlecolor": INK,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False,
})

MIN_MOLS = 200


def load(path):
    rows = list(csv.DictReader(open(path)))
    k = np.array([int(r["k_at_least"]) for r in rows])
    enr = np.array([float(r["enrichment"]) for r in rows])
    n = np.array([int(r["n_molecules"]) for r in rows])
    keep = n >= MIN_MOLS
    return k[keep], enr[keep]


def draw(series, outfile, xlabel, as_fraction, width=6.4):
    fig, ax = plt.subplots(figsize=(width, 6.0))
    ax.axhline(1.0, color=BASE, lw=2, zorder=2)
    for (name, k, enr, n_tri, color) in series:
        x = 100.0 * k / n_tri if as_fraction else k
        ax.plot(x, enr, color=color, lw=3, label=name, zorder=3)
        pk = int(np.argmax(enr))
        ax.plot(x[pk], enr[pk], "o", ms=11, color=color,
                markeredgecolor="white", markeredgewidth=2, zorder=5)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Enrichment over the base hit rate")
    ax.set_ylim(0.9, 2.05)
    ax.set_xlim(left=0)
    ax.legend(frameon=False, fontsize=14, loc="lower right",
              handlelength=1.4, borderpad=0.2)
    ax.yaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    fig.tight_layout(pad=0.4)
    fig.savefig(outfile, dpi=200)
    plt.close(fig)
    print("wrote", outfile)


if __name__ == "__main__":
    esr_k, esr_e = load(sys.argv[1])
    pkm_k, pkm_e = load(sys.argv[2])
    out = sys.argv[3].rstrip("/") + "/"
    series = [("ESR1_ant   56 triangles", esr_k, esr_e, 56, BLUE),
              ("PKM2   139 triangles", pkm_k, pkm_e, 139, ORANGE)]
    draw(series, out + "chart_kcurve_overlay.png",
         "Triangles matched (% of template)", True)
    draw(series, out + "chart_kcurve_overlay_rawk.png",
         "Triangles matched (raw count)", False)

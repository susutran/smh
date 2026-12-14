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


def load(path, truncate=True):
    rows = list(csv.DictReader(open(path)))
    k = np.array([int(r["k_at_least"]) for r in rows])
    enr = np.array([float(r["enrichment"]) for r in rows])
    n = np.array([int(r["n_molecules"]) for r in rows])
    act = np.array([int(r["n_actives"]) for r in rows])
    exp = np.array([float(r["exp_actives"]) for r in rows])
    keep = n >= MIN_MOLS if truncate else np.ones(n.size, bool)
    return k[keep], enr[keep], n[keep], act[keep], exp[keep]


def wilson(act, n, z=1.96):
    """Wilson score interval on the hit rate. No scipy, exact at small n."""
    n = np.asarray(n, dtype=float)
    p = np.asarray(act, dtype=float) / n
    d = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return centre - half, centre + half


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


def draw_full(series, outfile, width=6.4, xmax=None, survival=False,
              ylabel="Enrichment multiplier", xlabel="% total matches",
              ymax=3.2, band=True, legend_loc="upper left", peaks=True):
    """Enrichment with a 95% interval band.

    survival=True adds the log panel of how many molecules each cutoff keeps,
    which is what shows where the band stops being worth reading.
    """
    if survival:
        fig, (ax, bx) = plt.subplots(
            2, 1, figsize=(width, 7.2), sharex=True,
            gridspec_kw=dict(height_ratios=[2.6, 1.0], hspace=0.12))
    else:
        fig, ax = plt.subplots(figsize=(width, 6.0))
        bx = None
    ax.axhline(1.0, color=BASE, lw=2, zorder=2)
    for name, (k, enr, n, act, exp), n_tri, color in series:
        x = 100.0 * k / n_tri
        base = exp / n                      # the target's own active rate
        lo, hi = wilson(act, n)
        if band:
            ax.fill_between(x, lo / base, hi / base, color=color, alpha=0.16,
                            linewidth=0, zorder=2)
        ax.plot(x, enr, color=color, lw=2.6, label=name, zorder=3)
        if peaks:
            pk = int(np.argmax(np.where(n >= MIN_MOLS, enr, -1)))
            ax.plot(x[pk], enr[pk], "o", ms=11, color=color,
                    markeredgecolor="white", markeredgewidth=2, zorder=5)
        if bx is not None:
            bx.plot(x, n, color=color, lw=2.2)
    if bx is not None:
        bx.axhline(MIN_MOLS, color=BASE, lw=1.6, ls=(0, (4, 3)))
        bx.set_yscale("log")
        bx.set_ylabel("Molecules kept")
        bx.set_xlabel(xlabel)
        bx.yaxis.grid(True, color=GRID, lw=1)
        bx.set_axisbelow(True)
    ax.set_ylabel(ylabel)
    if bx is None:
        ax.set_xlabel(xlabel)
    ax.set_ylim(0, ymax)
    ax.set_xlim(0, xmax) if xmax else ax.set_xlim(left=0)
    ax.legend(frameon=False, fontsize=14, loc=legend_loc,
              handlelength=1.4, borderpad=0.2)
    ax.yaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    fig.tight_layout(pad=0.4)
    fig.savefig(outfile, dpi=200)
    plt.close(fig)
    print("wrote", outfile)


if __name__ == "__main__":
    out = sys.argv[3].rstrip("/") + "/"
    esr = load(sys.argv[1])
    pkm = load(sys.argv[2])
    series = [("ESR1_ant   56 triangles", esr[0], esr[1], 56, BLUE),
              ("PKM2   139 triangles", pkm[0], pkm[1], 139, ORANGE)]
    draw(series, out + "chart_kcurve_overlay.png",
         "Triangles matched (% of template)", True)
    draw(series, out + "chart_kcurve_overlay_rawk.png",
         "Triangles matched (raw count)", False)

    # untruncated, with the interval shaded and the surviving count below
    esr_f = load(sys.argv[1], truncate=False)
    pkm_f = load(sys.argv[2], truncate=False)
    draw_full([("ESR1_ant   56 triangles", esr_f, 56, BLUE),
               ("PKM2   139 triangles", pkm_f, 139, ORANGE)],
              out + "chart_kcurve_overlay_full.png", survival=True,
              ylabel="Enrichment over the base hit rate",
              xlabel="Triangles matched (% of template)", ymax=4.2)
    draw_full([("ESR1_ant", esr_f, 56, BLUE), ("PKM2", pkm_f, 139, ORANGE)],
              out + "chart_kcurve_overlay_band.png", xmax=50.0)
    draw_full([("ESR1_ant", esr_f, 56, BLUE), ("PKM2", pkm_f, 139, ORANGE)],
              out + "chart_kcurve_overlay_lines.png", xmax=50.0, band=False,
              ymax=2.1, legend_loc="lower left")
    draw_full([("ESR1_ant", esr_f, 56, BLUE), ("PKM2", pkm_f, 139, ORANGE)],
              out + "chart_kcurve_overlay_lines40.png", xmax=40.0, band=False,
              ymax=2.1, legend_loc="lower left", peaks=False)

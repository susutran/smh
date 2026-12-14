"""chart_ceiling.png, horizontally compressed.

Same data, normalisation, labels and palette as talk/charts_illinois/
charts_illinois.py Chart A: EF at the top 5% as a percentage of that target's
own ceiling, which is what makes the three targets comparable at all
(ESR1_ant and MAPK1 cap at 20.0, PKM2 at 19.3).

Compression comes from three places, not just a narrower canvas: the bar pair
is widened so the two bars nearly touch, the gap between target groups is cut
by placing groups on a tighter x spacing, and the y tick labels lose the
percent sign on all but the top tick so the left margin shrinks.

    python3 talk/chart_ceiling_narrow.py <outdir>
"""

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

PROT = ["ESR1_ant", "MAPK1", "PKM2"]
VINA = [15, 6, 10]
CNNVS = [27, 9, 9]

# AUC, same targets and methods. 0.5 is random, 1.0 is a perfect ranking, so
# the axis runs 0.5 to 1.0 and the grey line marks perfect -- the same role
# the ceiling line plays on the EF chart.
AUC_VINA = [0.679, 0.606, 0.636]
AUC_CNNVS = [0.695, 0.570, 0.585]


def draw(width, outfile, group_gap=0.74, bar_w=0.33, fontsize=17,
         vina=VINA, cnnvs=CNNVS, lo=0.0, top=100.0, pad=12.0,
         ticks=(0, 25, 50, 75, 100),
         ticklabels=("0", "25", "50", "75", "100%"),
         fmt="{:.0f}%", topnote="ceiling = 100%",
         ylabel="% of the best possible top-5% enrichment"):
    plt.rcParams.update({"font.size": fontsize})
    fig, ax = plt.subplots(figsize=(width, 6.0))
    x = np.arange(3) * group_gap
    b1 = ax.bar(x - bar_w / 2 - 0.004, [v - lo for v in vina], bar_w,
                bottom=lo, color=BLUE, label="Vina")
    b2 = ax.bar(x + bar_w / 2 + 0.004, [v - lo for v in cnnvs], bar_w,
                bottom=lo, color=ORANGE, label="CNN_VS")
    for bars in (b1, b2):
        for r in bars:
            v = r.get_height() + lo
            ax.text(r.get_x() + r.get_width() / 2, v + 0.015 * (top - lo),
                    fmt.format(v), ha="center", fontsize=fontsize - 2,
                    color=INK)
    ax.axhline(top, color=BASE, lw=2)
    if topnote:
        ax.text(x[-1] + bar_w, top - 0.045 * (top - lo), topnote, ha="right",
                va="top", fontsize=fontsize - 3, color=SUB)
    ax.set_ylim(lo, top + pad / 100.0 * (top - lo))
    ax.set_yticks(list(ticks))
    ax.set_yticklabels(list(ticklabels))
    ax.tick_params(axis="y", pad=2)
    ax.set_xticks(x)
    ax.set_xticklabels(PROT)
    ax.set_xlim(x[0] - bar_w - 0.09, x[-1] + bar_w + 0.09)
    ax.set_ylabel(ylabel)
    ax.legend(frameon=False, loc="upper center", ncol=2, fontsize=fontsize - 2,
              bbox_to_anchor=(0.5, 1.03),
              columnspacing=1.0, handlelength=1.1, borderpad=0.1)
    ax.yaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    fig.tight_layout(pad=0.4)
    fig.savefig(outfile, dpi=200)
    plt.close(fig)
    print("wrote", outfile)


# ---------------------------------------------------------------------------
# AUC-PR backup slide. Same geometry as the AUC chart; the grey line can't be
# shared here because the chance baseline is each target's own active rate,
# so one grey dash per group marks that target's baseline instead.

PR_VINA = [0.0484, 0.0388, 0.0812]
PR_CNNVS = [0.1321, 0.0388, 0.0688]
PR_BASE = [0.0204, 0.0293, 0.0518]


def draw_pr(width, outfile, group_gap=0.74, bar_w=0.33, fontsize=17):
    plt.rcParams.update({"font.size": fontsize})
    fig, ax = plt.subplots(figsize=(width, 6.0))
    x = np.arange(3) * group_gap
    b1 = ax.bar(x - bar_w / 2 - 0.004, PR_VINA, bar_w, color=BLUE, label="Vina")
    b2 = ax.bar(x + bar_w / 2 + 0.004, PR_CNNVS, bar_w, color=ORANGE,
                label="CNN_VS")
    top = 0.16
    for bars in (b1, b2):
        for r in bars:
            ax.text(r.get_x() + r.get_width() / 2, r.get_height() + 0.0025,
                    f"{r.get_height():.3f}", ha="center", fontsize=fontsize - 3,
                    color=INK)
    for xi, b in zip(x, PR_BASE):
        ax.plot([xi - bar_w - 0.01, xi + bar_w + 0.01], [b, b], color=BASE,
                lw=2.5, solid_capstyle="butt", zorder=5)
    ax.set_ylim(0, top)
    ax.set_yticks([0, 0.05, 0.10, 0.15])
    ax.set_yticklabels(["0", "0.05", "0.10", "0.15"])
    ax.tick_params(axis="y", pad=2)
    ax.set_xticks(x)
    ax.set_xticklabels(PROT)
    ax.set_xlim(x[0] - bar_w - 0.09, x[-1] + bar_w + 0.09)
    ax.set_ylabel("AUC-PR")
    ax.legend(frameon=False, loc="upper center", ncol=2, fontsize=fontsize - 2,
              bbox_to_anchor=(0.5, 1.03), columnspacing=1.0, handlelength=1.1,
              borderpad=0.1)
    ax.yaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    fig.tight_layout(pad=0.4)
    fig.savefig(outfile, dpi=200)
    plt.close(fig)
    print("wrote", outfile)


if __name__ == "__main__":
    out = sys.argv[1].rstrip("/") + "/"
    draw(6.4, out + "chart_ceiling_narrow.png")
    draw(4.8, out + "chart_ceiling_narrowest.png", group_gap=0.70, bar_w=0.32,
         fontsize=15)
    draw(6.4, out + "chart_auc_narrow.png",
         vina=AUC_VINA, cnnvs=AUC_CNNVS, lo=0.5, top=1.0,
         ticks=(0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
         ticklabels=("0.5", "0.6", "0.7", "0.8", "0.9", "1.0"),
         fmt="{:.2f}", topnote="",
         ylabel="AUC")
    draw_pr(6.4, out + "chart_aucpr_narrow.png")


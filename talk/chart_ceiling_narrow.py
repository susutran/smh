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


def draw(width, outfile, group_gap=0.74, bar_w=0.33, fontsize=17):
    plt.rcParams.update({"font.size": fontsize})
    fig, ax = plt.subplots(figsize=(width, 6.0))
    x = np.arange(3) * group_gap
    b1 = ax.bar(x - bar_w / 2 - 0.004, VINA, bar_w, color=BLUE, label="Vina")
    b2 = ax.bar(x + bar_w / 2 + 0.004, CNNVS, bar_w, color=ORANGE,
                label="CNN_VS")
    for bars in (b1, b2):
        for r in bars:
            ax.text(r.get_x() + r.get_width() / 2, r.get_height() + 1.5,
                    f"{r.get_height():.0f}%", ha="center", fontsize=fontsize - 2,
                    color=INK)
    ax.axhline(100, color=BASE, lw=2)
    ax.text(x[-1] + bar_w, 95.5, "ceiling = 100%", ha="right", va="top",
            fontsize=fontsize - 3, color=SUB)
    ax.set_ylim(0, 124)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_yticklabels(["0", "25", "50", "75", "100%"])
    ax.tick_params(axis="y", pad=2)
    ax.set_xticks(x)
    ax.set_xticklabels(PROT)
    ax.set_xlim(x[0] - bar_w - 0.09, x[-1] + bar_w + 0.09)
    ax.set_ylabel("% of the best possible top-5% enrichment")
    ax.legend(frameon=False, loc="upper center", ncol=2, fontsize=fontsize - 2,
              bbox_to_anchor=(0.5, 1.03),
              columnspacing=1.0, handlelength=1.1, borderpad=0.1)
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

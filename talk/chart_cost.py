"""Compute cost: pharmacophore CPU vs GNINA GPU, in dollars.

Chart choice: HORIZONTAL BARS ON A LOG X AXIS, every bar labelled with its
dollar value and each target's ratio printed between its pair.

Why log and not linear: the four values span $0.08 to $104.75, so on a linear
axis the two CPU bars are sub-pixel slivers and the chart says nothing. Why
not a broken axis: a break invites the reader to compare bar lengths across
the break, which is exactly the comparison a break makes invalid.

WHAT A READER COULD MISREAD, and why the ratio annotation is on the chart:
a log axis COMPRESSES the gap. The PKM2 docking bar is about twice the length
of its pharmacophore bar but costs 255x as much. Bar length here reads orders
of magnitude, not multiples. Never quote this chart by eye.

GPU and CPU are kept visually distinct: GPU bars are solid orange (needs an
accelerator), CPU bars are navy with a hatch (runs on any node).

    python3 talk/chart_cost.py <outdir>
"""

import csv
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE = "#12284B", "#FF542E"
INK, SUB, GRID, BASE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 16,
    "axes.edgecolor": BASE, "axes.labelcolor": SUB, "text.color": INK,
    "xtick.color": SUB, "ytick.color": SUB, "axes.titlecolor": INK,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False,
})

# Prices, both fetched 14 Dec 2026:
#   GPU  $4.59  per H100-hour      Lambda on-demand, 1x HGX H100 (lambda.com/pricing)
#   CPU  $0.0446 per core-hour     AWS EC2 c7i.large us-east-1, $0.0892/h / 2 vCPU
GPU_RATE, CPU_RATE = 4.59, 0.0892 / 2

# target, ligands, dock s/ligand, conformer task-minutes, conformer molecules,
# conformers/molecule, matching wall s, matching cores
ROWS = [
    ("ESR1_ant", 3916, 5.73, 107.1, 3919, 13.1, 18.6, 16),
    ("PKM2", 10546, 7.79, 413.3, 10545, 17.2, 519.6, 16),
]


def table():
    out = []
    for t, n, rate, cmin, cmol, cper, ms, cores in ROWS:
        gpu_h = n * rate / 3600
        conf_h = cmin / 60
        match_h = ms * cores / 3600
        pharm_h = conf_h + match_h
        gpu_d, pharm_d = gpu_h * GPU_RATE, pharm_h * CPU_RATE
        out.append({
            "target": t,
            "ligands": n,
            "dock_s_per_ligand": rate,
            "dock_GPU_hours": round(gpu_h, 2),
            "dock_usd": round(gpu_d, 2),
            "conformer_s_per_molecule": round(cmin * 60 / cmol, 2),
            "conformers_per_molecule": cper,
            "conformer_core_hours": round(conf_h, 2),
            "conformer_usd": round(conf_h * CPU_RATE, 3),
            "matching_core_hours": round(match_h, 2),
            "matching_usd": round(match_h * CPU_RATE, 3),
            "pharmacophore_core_hours": round(pharm_h, 2),
            "pharmacophore_usd": round(pharm_d, 3),
            "ratio_dock_over_pharmacophore": round(gpu_d / pharm_d),
        })
    return out


PROV = ("Prices fetched 14 Dec 2026: GPU $4.59 per H100-hour (Lambda on-demand, "
        "1x HGX H100); CPU $0.0446 per core-hour (AWS EC2 c7i.large, us-east-1, "
        "$0.0892/h / 2 vCPU). Docking and matching times measured; conformer "
        "times from logs/pharmconf-*.out.")


def write_csv(rows, path):
    with open(path, "w", newline="") as fh:
        fh.write("# " + PROV + "\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def draw(rows, path):
    """Shared legend names the two methods; the y axis names the targets."""
    import matplotlib.patches as mpatches

    fig, ax = plt.subplots(figsize=(9.0, 4.3))
    centres = []
    for i, r in enumerate(rows):
        base = i * 2.4
        centres.append(base + 0.43)
        for y, v, c, h in ((base, r["dock_usd"], ORANGE, ""),
                           (base + 0.86, r["pharmacophore_usd"], BLUE, "////")):
            ax.barh(y, v, height=0.72, color=c, hatch=h,
                    edgecolor="white", linewidth=0)
            ax.text(v * 1.2, y, f"${v:,.2f}", va="center", ha="left",
                    fontsize=15, color=INK)

    ax.set_xscale("log")
    ax.set_xlim(0.03, 1400)
    ax.set_xticks([0.1, 1, 10, 100])
    ax.set_xticklabels(["$0.10", "$1", "$10", "$100"])
    ax.set_yticks(centres)
    ax.set_yticklabels([r["target"] for r in rows], fontsize=17, color=INK)
    ax.set_ylim(len(rows) * 2.4 - 1.05, -1.15)
    ax.xaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    ax.set_xlabel("Cost at cloud list prices  (log scale)")

    for i, r in enumerate(rows):
        ax.text(1.0, i * 2.4 - 0.62,
                f"docking costs {r['ratio_dock_over_pharmacophore']}x more",
                transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontsize=14.5, color=ORANGE, weight="bold")

    handles = [mpatches.Patch(facecolor=ORANGE, label="docking (GPU)"),
               mpatches.Patch(facecolor=BLUE, hatch="////", edgecolor="white",
                              label="pharmacophore (CPU)")]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0),
              ncol=2, frameon=False, fontsize=15, handlelength=1.5,
              columnspacing=2.0, borderpad=0.0)

    fig.tight_layout()
    fig.subplots_adjust(left=0.165)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def draw_table(rows, path):
    hdr = ["", "ESR1_ant", "PKM2"]
    body = [
        ("Ligands docked", "{ligands:,}"),
        ("Docking rate (s/ligand)", "{dock_s_per_ligand}"),
        ("Docking (GPU-hours)", "{dock_GPU_hours}"),
        ("Docking cost", "${dock_usd:,.2f}"),
        ("Conformer rate (s/molecule)", "{conformer_s_per_molecule}"),
        ("Conformers per molecule", "{conformers_per_molecule}"),
        ("Conformers (core-hours)", "{conformer_core_hours:.2f}"),
        ("Matching (core-hours)", "{matching_core_hours:.2f}"),
        ("Pharmacophore (core-hours)", "{pharmacophore_core_hours:.2f}"),
        ("Pharmacophore cost", "${pharmacophore_usd:.2f}"),
        ("Docking / pharmacophore", "{ratio_dock_over_pharmacophore}x"),
    ]
    cells = [[lab] + [f.format(**r) for r in rows] for lab, f in body]

    fig, ax = plt.subplots(figsize=(8.6, 4.1))
    ax.axis("off")
    tb = ax.table(cellText=cells, colLabels=hdr, cellLoc="right", loc="upper center",
                  colWidths=[0.48, 0.26, 0.26])
    tb.auto_set_font_size(False)
    tb.set_fontsize(13.5)
    tb.scale(1, 1.55)
    for (r, c), cell in tb.get_celld().items():
        cell.set_linewidth(0)
        cell.get_text().set_color(INK)
        if c == 0:
            cell.set_text_props(ha="left", color=SUB)
        if r == 0:
            cell.set_text_props(weight="bold", color=BLUE)
            cell.visible_edges = "B"
            cell.set_linewidth(1.2)
            cell.set_edgecolor(BLUE)
        elif r % 2 == 0:
            cell.set_facecolor("#f6f7f9")
        if r in (4, 10, 11):          # the three rows a reader should land on
            cell.set_text_props(weight="bold")
    wrapped = textwrap.wrap(PROV.replace("$", r"\$"), 104)
    fig.text(0.02, -0.02, "\n".join(wrapped), fontsize=9.5, color=SUB, va="top")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    outdir = sys.argv[1] if len(sys.argv) > 1 else "."
    rows = table()
    write_csv(rows, f"{outdir}/compute_cost_table.csv")
    draw(rows, f"{outdir}/chart_cost.png")
    draw_table(rows, f"{outdir}/table_cost.png")
    for r in rows:
        print(r)

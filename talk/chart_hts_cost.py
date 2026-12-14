"""Cost per compound screened: pharmacophore vs docking vs experimental HTS.

Log x axis again, for the same reason as talk/chart_cost.py: the values span
five orders of magnitude. HTS is drawn as a RANGE BAR, not a point, because
the published figure is a range and a single bar would overstate its precision.

THE HONEST LIMIT, which belongs in the caption and in the spoken line: HTS
produces an experimental measurement; a virtual screen produces a ranking that
still has to be assayed. These are triage costs ahead of an assay, not a
replacement for one.

    python3 talk/chart_hts_cost.py <outdir>
"""

import csv
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

BLUE, ORANGE = "#12284B", "#FF542E"
INK, SUB, GRID, BASE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
GREY = "#8a8f98"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 16,
    "axes.edgecolor": BASE, "axes.labelcolor": SUB, "text.color": INK,
    "xtick.color": SUB, "ytick.color": SUB, "axes.titlecolor": INK,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False,
})

# Our measured costs (talk/chart_cost.py): dollars, and compounds screened.
OURS = [("ESR1_ant", 3916, 28.61, 0.083),
        ("PKM2", 10546, 104.75, 0.410)]

# Experimental HTS, per well. A single-concentration primary screen is one well
# per compound.
HTS_LO, HTS_HI = 0.10, 1.00
# Quantitative HTS (what LIT-PCBA's actives came from) tests each compound at a
# concentration series, so multiply by the number of points. 7 is conservative;
# the NCATS PKM2 series used more.
QHTS_POINTS = 7

PROV = ("HTS $0.10-$1.00 per well including reagents and staff time (University of "
        "Wisconsin Carbone Cancer Center Small Molecule Screening Facility, service "
        "page, accessed 14 Dec 2026); consistent with ICCB-Longwood academic fees, "
        "~$0.27/well at 100,000 wells excluding reagents. qHTS = that range x7 "
        "concentration points; Roy et al., Curr Pharm Biotechnol 2010;11:764-778 put "
        "qHTS at >=1 order of magnitude above n=1 HTS. Compute at Lambda H100 "
        "$4.59/GPU-h and AWS c7i.large $0.0446/core-h, fetched 14 Dec 2026.")


def rows():
    out = []
    for t, n, dock, pharm in OURS:
        out.append({"target": t, "compounds": n,
                    "docking_usd_per_compound": round(dock / n, 5),
                    "pharmacophore_usd_per_compound": round(pharm / n, 7),
                    "hts_n1_usd_per_compound_low": HTS_LO,
                    "hts_n1_usd_per_compound_high": HTS_HI,
                    "qhts_usd_per_compound_low": round(HTS_LO * QHTS_POINTS, 2),
                    "qhts_usd_per_compound_high": round(HTS_HI * QHTS_POINTS, 2),
                    "hts_over_docking_low": round(HTS_LO / (dock / n)),
                    "hts_over_docking_high": round(HTS_HI / (dock / n)),
                    "hts_over_pharmacophore_low": round(HTS_LO / (pharm / n)),
                    "hts_over_pharmacophore_high": round(HTS_HI / (pharm / n))})
    return out


def write_csv(rs, path):
    with open(path, "w", newline="") as fh:
        fh.write("# " + PROV + "\n")
        w = csv.DictWriter(fh, fieldnames=list(rs[0]))
        w.writeheader()
        w.writerows(rs)


def draw(rs, path):
    fig, ax = plt.subplots(figsize=(9.6, 4.6))

    pharm = [r["pharmacophore_usd_per_compound"] for r in rs]
    dock = [r["docking_usd_per_compound"] for r in rs]
    bands = [(HTS_LO * QHTS_POINTS, HTS_HI * QHTS_POINTS, "experimental qHTS\n(7 concentrations)"),
             (HTS_LO, HTS_HI, "experimental HTS\n(1 concentration)")]

    ys, labels = [], []
    y = 0.0
    for lo, hi, lab in bands:
        ax.barh(y, hi - lo, left=lo, height=0.6, color=GREY, edgecolor="white")
        ax.text(hi * 1.25, y, f"\\${lo:,.2f} to \\${hi:,.2f}", va="center", ha="left",
                fontsize=14, color=INK)
        ys.append(y); labels.append(lab)
        y += 1.0

    y += 0.45
    for i, r in enumerate(rs):
        ax.barh(y, r["docking_usd_per_compound"], height=0.6, color=ORANGE,
                edgecolor="white")
        ax.text(r["docking_usd_per_compound"] * 1.25, y,
                f"${r['docking_usd_per_compound']:.4f}", va="center", ha="left",
                fontsize=14, color=INK)
        ys.append(y); labels.append(f"docking, {r['target']}")
        y += 1.0

    y += 0.45
    for i, r in enumerate(rs):
        v = r["pharmacophore_usd_per_compound"]
        ax.barh(y, v, height=0.6, color=BLUE, hatch="////", edgecolor="white")
        ax.text(v * 1.25, y, f"${v:.6f}", va="center", ha="left",
                fontsize=14, color=INK)
        ys.append(y); labels.append(f"pharmacophore, {r['target']}")
        y += 1.0

    ax.set_xscale("log")
    ax.set_xlim(4e-6, 6e3)
    ax.set_xticks([1e-4, 1e-3, 1e-2, 1e-1, 1, 10])
    ax.set_xticklabels(["$0.0001", "$0.001", "$0.01", "$0.10",
                        "$1", "$10"], fontsize=12.5)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, fontsize=13.5, color=INK)
    ax.set_ylim(y - 0.5, -0.75)
    ax.xaxis.grid(True, color=GRID, lw=1)
    ax.set_axisbelow(True)
    ax.set_xlabel("Cost per compound screened  (log scale)")

    handles = [mpatches.Patch(facecolor=GREY, label="wet-lab assay"),
               mpatches.Patch(facecolor=ORANGE, label="docking (GPU)"),
               mpatches.Patch(facecolor=BLUE, hatch="////", edgecolor="white",
                              label="pharmacophore (CPU)")]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0),
              ncol=3, frameon=False, fontsize=14, handlelength=1.4,
              columnspacing=1.8, borderpad=0.0)

    fig.tight_layout()
    fig.subplots_adjust(left=0.30)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def draw_table(rs, path):
    hdr = ["Cost per compound screened", "ESR1_ant", "PKM2"]
    body = [("Pharmacophore (CPU)", "${pharmacophore_usd_per_compound:.6f}"),
            ("Docking (GPU)", "${docking_usd_per_compound:.4f}"),
            ("Experimental HTS, 1 concentration", r"\$0.10 to \$1.00"),
            ("Experimental qHTS, 7 points", r"\$0.70 to \$7.00"),
            ("HTS (n=1) / docking", "{hts_over_docking_low:,}x - {hts_over_docking_high:,}x"),
            ("HTS (n=1) / pharmacophore",
             "{hts_over_pharmacophore_low:,}x - {hts_over_pharmacophore_high:,}x")]
    cells = [[lab] + [f.format(**r) for r in rs] for lab, f in body]

    fig, ax = plt.subplots(figsize=(9.6, 2.9))
    ax.axis("off")
    tb = ax.table(cellText=cells, colLabels=hdr, cellLoc="right", loc="upper center",
                  colWidths=[0.44, 0.28, 0.28])
    tb.auto_set_font_size(False)
    tb.set_fontsize(13.5)
    tb.scale(1, 1.6)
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
        if r in (5, 6):
            cell.set_text_props(weight="bold")
    note = ("A virtual screen produces a ranking that still has to be assayed; HTS "
            "produces a measurement. These are triage costs ahead of an assay, not a "
            "replacement for one.  " + PROV)
    fig.text(0.015, -0.03, "\n".join(textwrap.wrap(note.replace("$", r"\$"), 118)),
             fontsize=9, color=SUB, va="top")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    outdir = sys.argv[1] if len(sys.argv) > 1 else "."
    rs = rows()
    write_csv(rs, f"{outdir}/hts_cost_table.csv")
    draw(rs, f"{outdir}/chart_hts_cost.png")
    draw_table(rs, f"{outdir}/table_hts_cost.png")
    for r in rs:
        print(r)

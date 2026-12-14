#!/usr/bin/env python3
"""Does binning pharmacophore matches by GNINA score enrich actives?

Takes the crystal-ligand triangle union (`*_union_molecules.csv`, written by
pharm_triangle_union.py) and the docking scores for the same target, and asks
three questions that the k-curve cannot answer:

  A. Within each decile of the GNINA score, is the hit rate of
     pharmacophore-matched molecules higher than that of unmatched ones?
     This is the only form of "does the pharmacophore add information the
     docking score does not already have" that is not confounded by the
     docking score itself.

  B. Does ranking ONLY the matched molecules by GNINA beat ranking the whole
     library by GNINA? Both as a prefilter (enrich.prefilter_rank, metrics on
     the full library, comparable to docking everything) and restricted to the
     matched subset.

  C. The 2-D grid: match-count bin x GNINA decile, hit rate in each cell.
     If the pharmacophore adds anything, the hit rate should rise along both
     axes rather than only along the score axis.

Read-only on its inputs. No docking is re-run; this is pure bookkeeping on
tables that already exist.
"""

import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import enrich  # noqa: E402

DIRECTIONS = {"vina": "lower", "cnnscore": "higher",
              "cnnaffinity": "higher", "cnn_vs": "higher"}


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--scores", required=True, help="out/scores_<TARGET>.csv")
    p.add_argument("--molecules", required=True,
                   help="out/crystaltri_<TARGET>_union_molecules.csv")
    p.add_argument("--prefix", required=True, help="output path prefix")
    p.add_argument("--score", default=None,
                   help="score column to bin by (default: all four)")
    p.add_argument("--bins", type=int, default=10, help="score quantile bins")
    p.add_argument("--kmin", type=int, default=1,
                   help="n_triangles_matched >= kmin counts as matched")
    p.add_argument("--kbins", default="1,10,25,35",
                   help="lower edges of the match-count bins for the grid")
    args = p.parse_args()

    scores = read_csv(args.scores)
    mols = read_csv(args.molecules)

    kmap = {r["ligand_id"]: int(r["n_triangles_matched"]) for r in mols}
    ids = [r["ligand_id"] for r in scores]
    labels = np.array([int(r["label"]) for r in scores])
    k = np.array([kmap.get(i, 0) for i in ids])
    matched = k >= args.kmin

    n = labels.size
    base = labels.mean()
    cols = [args.score] if args.score else [c for c in DIRECTIONS if c in scores[0]]

    out = []
    out.append(f"library {n} molecules, {int(labels.sum())} actives, "
               f"base hit rate {base:.4%}")
    out.append(f"matched (k >= {args.kmin}): {int(matched.sum())} molecules, "
               f"{int(labels[matched].sum())} actives, "
               f"hit rate {labels[matched].mean():.4%}, "
               f"enrichment {labels[matched].mean()/base:.3f}")
    out.append(f"unmatched: {int((~matched).sum())} molecules, "
               f"{int(labels[~matched].sum())} actives, "
               f"hit rate {labels[~matched].mean():.4%}" if (~matched).sum() else "")
    out.append("")

    kedges = [int(x) for x in args.kbins.split(",")]

    for col in cols:
        raw = np.array([float(r[col]) if r[col] not in ("", "NA") else np.nan
                        for r in scores])
        s = enrich.to_higher_is_better(raw, DIRECTIONS[col])
        finite = np.isfinite(s)
        s = np.where(finite, s, np.nanmin(s[finite]) - 1.0)

        out.append(f"=== {col} ({DIRECTIONS[col]} is better) ===")

        # ---- A: decile table, matched vs unmatched -------------------------
        qs = np.quantile(s, np.linspace(0, 1, args.bins + 1))
        qs[-1] = np.inf
        binidx = np.clip(np.searchsorted(qs, s, side="right") - 1, 0, args.bins - 1)
        rowsA = []
        out.append(f"{'band':>8} {'n_match':>8} {'act':>5} {'hit%':>7} "
                   f"{'n_unmatch':>10} {'act':>5} {'hit%':>7} {'ratio':>6}")
        for b in range(args.bins - 1, -1, -1):   # best decile first
            sel = binidx == b
            m = sel & matched
            u = sel & ~matched
            hm = labels[m].mean() if m.sum() else float("nan")
            hu = labels[u].mean() if u.sum() else float("nan")
            ratio = hm / hu if (u.sum() and hu > 0) else float("nan")
            hi_pct = (args.bins - 1 - b) * 100 // args.bins
            label = f"{hi_pct}-{hi_pct + 100 // args.bins}%"
            out.append(f"{label:>8} {int(m.sum()):>8} {int(labels[m].sum()):>5} "
                       f"{100*hm:>6.2f}% {int(u.sum()):>10} "
                       f"{int(labels[u].sum()):>5} {100*hu:>6.2f}% {ratio:>6.2f}")
            rowsA.append(dict(score=col, decile=label, n_matched=int(m.sum()),
                              act_matched=int(labels[m].sum()), hit_matched=hm,
                              n_unmatched=int(u.sum()),
                              act_unmatched=int(labels[u].sum()),
                              hit_unmatched=hu, ratio=ratio))
        with open(f"{args.prefix}_{col}_deciles.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rowsA[0]))
            w.writeheader()
            w.writerows(rowsA)

        # ---- B: ranking comparison -----------------------------------------
        full = enrich.all_metrics(s, labels)
        pre = enrich.all_metrics(enrich.prefilter_rank(matched, s), labels)
        out.append("")
        out.append(f"{'metric':>10} {'dock all':>10} {'pharm+dock':>11} {'delta':>9}"
                   f"  (delta CI)")
        pre_s = enrich.prefilter_rank(matched, s)
        for key in ("auc", "bedroc", "ef1"):
            fn = {"auc": enrich.auc,
                  "bedroc": enrich.bedroc,
                  "ef1": lambda sc, lb: enrich.ef(sc, lb, 0.01)}[key]
            _pt, lo, hi, _nb = enrich.bootstrap_delta_ci(
                fn, pre_s, s, labels)
            out.append(f"{key:>10} {full[key]:>10.4f} {pre[key]:>11.4f} "
                       f"{pre[key]-full[key]:>+9.4f}  [{lo:+.4f},{hi:+.4f}]")

        # subset-only early enrichment: among matched molecules alone
        if matched.sum():
            sub_ef = enrich.ef(s[matched], labels[matched], 0.01)
            out.append(f"EF1% within the matched subset alone: {sub_ef:.3f} "
                       f"(ceiling {enrich.ef_max(labels[matched], 0.01):.1f})")

        # ---- C: match-count x score-decile grid ----------------------------
        out.append("")
        kb = [(kedges[i], (kedges[i+1]-1) if i+1 < len(kedges) else k.max())
              for i in range(len(kedges))]
        hdr = "  ".join(f"k{a}-{b}".rjust(12) for a, b in kb)
        out.append(f"{'band':>8} {'k=0':>12}  {hdr}")
        rowsC = []
        for b in range(args.bins - 1, -1, -1):
            sel = binidx == b
            cells = []
            z = sel & (k == 0)
            cells.append((int(z.sum()), int(labels[z].sum())))
            for a, bb in kb:
                c = sel & (k >= a) & (k <= bb)
                cells.append((int(c.sum()), int(labels[c].sum())))
            hi_pct = (args.bins - 1 - b) * 100 // args.bins
            label = f"{hi_pct}-{hi_pct + 100 // args.bins}%"
            txt = "  ".join(
                (f"{nn:>4}/{aa:<3}{100*aa/nn:>4.1f}%" if nn else f"{'-':>12}")
                for nn, aa in cells)
            out.append(f"{label:>8} {txt}")
            rowsC.append(dict(score=col, decile=label,
                              **{f"k{a}_{bb}_n": c[0] for (a, bb), c in zip(
                                  [(0, 0)] + kb, cells)},
                              **{f"k{a}_{bb}_act": c[1] for (a, bb), c in zip(
                                  [(0, 0)] + kb, cells)}))
        with open(f"{args.prefix}_{col}_grid.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rowsC[0]))
            w.writeheader()
            w.writerows(rowsC)
        out.append("")

    text = "\n".join(x for x in out if x is not None)
    print(text)
    with open(f"{args.prefix}_summary.txt", "w") as fh:
        fh.write(text + "\n")


if __name__ == "__main__":
    main()

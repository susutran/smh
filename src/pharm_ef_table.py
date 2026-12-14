#!/usr/bin/env python3
"""Report the pharmacophore screen on the same scale as the docking scores.

The triangle match count is used as a RANKING over the whole scored library,
so EF at 0.5/1/5% and AUC are defined exactly as they are for Vina and the
CNN scores. Match count has huge tie blocks, so every EF here is the
tie-averaged expectation over orderings (enrich.ef), and the size of the tie
block sitting on each cut is printed beside it: where that block is large, the
pharmacophore EF at that depth is not a meaningful number.

Molecules with no match sit at k = 0 and tie with each other, which is the
honest encoding of "the screen says nothing about these".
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
FRACTIONS = (0.005, 0.01, 0.05)


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scores", required=True)
    p.add_argument("--molecules", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--n-boot", type=int, default=2000)
    args = p.parse_args()

    scores = read_csv(args.scores)
    kmap = {r["ligand_id"]: int(r["n_triangles_matched"])
            for r in read_csv(args.molecules)}
    labels = np.array([int(r["label"]) for r in scores])
    n = labels.size

    methods = {"pharm_matchcount":
               np.array([float(kmap.get(r["ligand_id"], 0)) for r in scores])}
    for c, d in DIRECTIONS.items():
        if c not in scores[0]:
            continue
        raw = np.array([float(r[c]) if r[c] not in ("", "NA") else np.nan
                        for r in scores])
        s = enrich.to_higher_is_better(raw, d)
        ok = np.isfinite(s)
        methods[c] = np.where(ok, s, np.nanmin(s[ok]) - 1.0)

    print(f"{n} molecules, {int(labels.sum())} actives "
          f"({labels.mean():.3%} base rate)")
    ceil = {f: enrich.ef_max(labels, f) for f in FRACTIONS}
    print("EF ceilings: " + "  ".join(
        f"EF{f*100:g}% {ceil[f]:.1f}" for f in FRACTIONS))
    print()
    head = f"{'method':>18} {'AUC':>22}"
    for f in FRACTIONS:
        head += f" {'EF%g%%' % (f*100):>22} {'ties':>6}"
    print(head)

    rows = []
    for name, s in methods.items():
        pt, lo, hi, _ = enrich.bootstrap_ci(enrich.auc, s, labels,
                                            n_boot=args.n_boot)
        line = f"{name:>18} {'%.3f [%.3f,%.3f]' % (pt, lo, hi):>22}"
        row = dict(method=name, n=n, auc=pt, auc_lo=lo, auc_hi=hi)
        for f in FRACTIONS:
            fn = (lambda frac: lambda sc, lb: enrich.ef(sc, lb, frac))(f)
            e, elo, ehi, _ = enrich.bootstrap_ci(fn, s, labels,
                                                 n_boot=args.n_boot)
            k = int(np.ceil(f * n))
            ties = enrich.count_boundary_ties(s, k)
            line += f" {'%.2f [%.2f,%.2f]' % (e, elo, ehi):>22} {ties:>6}"
            tag = f"ef{f*100:g}"
            row.update({tag: e, f"{tag}_lo": elo, f"{tag}_hi": ehi,
                        f"{tag}_ties": ties, f"{tag}_ceiling": ceil[f]})
        print(line)
        rows.append(row)

    with open(f"{args.prefix}_ef_table.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()

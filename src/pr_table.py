#!/usr/bin/env python3
"""AUC-PR (average precision) for the docking scores and the pharmacophore.

Why this exists: ROC AUC is insensitive to how rare the actives are. A score
can reach AUC 0.65 while the top of its list is still almost entirely
inactives, because ROC trades off two rates and the inactive rate barely
moves when the library is 95% inactive. Precision-recall does not hide that:
its chance baseline is the active rate itself, so a method has to beat 5.18%
precision on PKM2 and 2.04% on ESR1_ant to be worth anything.

TIES. Match count takes integer values, so it has large tie blocks, and a
ranking metric has to say what it does with them. The curve here is evaluated
at TIE-BLOCK BOUNDARIES and integrated trapezoidally, so a block contributes
the average of its endpoints rather than whatever the sort order happened to
be. With no ties the block boundaries are the individual ligands and this is
the ordinary average precision. The number of ligands in the block sitting on
each reported recall cut is printed, the same disclosure the EF table makes.

Bootstrap CIs come from enrich.bootstrap_ci, so they use the project's metric
seed (61453) and resample actives and inactives separately.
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


def average_precision(scores, labels):
    """Tie-aware average precision (area under the precision-recall curve)."""
    s = np.asarray(scores, dtype=float)
    y = np.asarray(labels).astype(bool)
    n_act = int(y.sum())
    if n_act == 0:
        return np.nan
    order = np.argsort(-s, kind="stable")
    s, y = s[order], y[order]
    ends = np.append(np.flatnonzero(np.diff(s)), s.size - 1)   # block ends
    tp = np.cumsum(y)[ends]
    seen = ends + 1
    prec = tp / seen
    rec = tp / n_act
    # trapezoid, starting from recall 0 at the precision of the first block
    rec = np.concatenate([[0.0], rec])
    prec = np.concatenate([[prec[0]], prec])
    return float(np.sum(np.diff(rec) * (prec[1:] + prec[:-1]) / 2.0))


def block_at_recall(scores, labels, recall):
    """Size of the tie block containing the ligand at this recall level."""
    s = np.asarray(scores, dtype=float)
    y = np.asarray(labels).astype(bool)
    order = np.argsort(-s, kind="stable")
    s, y = s[order], y[order]
    need = int(np.ceil(recall * y.sum()))
    hit = np.flatnonzero(np.cumsum(y) >= need)
    if hit.size == 0:
        return 0
    return int((s == s[hit[0]]).sum())


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--target", action="append", nargs="+", required=True,
                   metavar=("NAME SCORES", "MOLECULES"),
                   help="NAME scores.csv [union_molecules.csv]")
    p.add_argument("--out", required=True)
    p.add_argument("--n-boot", type=int, default=2000)
    args = p.parse_args()

    rows = []
    for spec in args.target:
        name, scores_path = spec[0], spec[1]
        mols_path = spec[2] if len(spec) > 2 else None
        scores = read_csv(scores_path)
        labels = np.array([int(r["label"]) for r in scores])
        base = labels.mean()
        print(f"\n=== {name}: {labels.size} molecules, {int(labels.sum())} "
              f"actives, baseline AUC-PR = active rate = {base:.4f} ===")
        print(f"{'method':>18} {'AUC-PR':>22} {'xbaseline':>10} {'tieblock@50%rec':>16}")

        methods = {}
        for c in DIRECTIONS:
            if c in scores[0]:
                raw = np.array([float(r[c]) if r[c] not in ("", "NA") else np.nan
                                for r in scores])
                s = enrich.to_higher_is_better(raw, DIRECTIONS[c])
                ok = np.isfinite(s)
                methods[c] = np.where(ok, s, np.nanmin(s[ok]) - 1.0)
        if mols_path:
            kmap = {r["ligand_id"]: int(r["n_triangles_matched"])
                    for r in read_csv(mols_path)}
            methods["pharm_matchcount"] = np.array(
                [float(kmap.get(r["ligand_id"], 0)) for r in scores])

        for m, s in methods.items():
            pt, lo, hi, _ = enrich.bootstrap_ci(average_precision, s, labels,
                                                n_boot=args.n_boot)
            blk = block_at_recall(s, labels, 0.5)
            print(f"{m:>18} {'%.4f [%.4f,%.4f]' % (pt, lo, hi):>22} "
                  f"{pt/base:>10.2f} {blk:>16}")
            rows.append(dict(target=name, method=m, n=labels.size,
                             baseline=base, aucpr=pt, aucpr_lo=lo, aucpr_hi=hi,
                             lift=pt / base, tieblock_at_50pct_recall=blk))

    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("\nwrote", args.out)


if __name__ == "__main__":
    main()

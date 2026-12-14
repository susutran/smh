#!/usr/bin/env python3
"""Cascade sweep: keep molecules matching >= kmin crystal-ligand triangles,
then rank the survivors by a GNINA score.

Scored with enrich.prefilter_rank so the metrics stay defined on the full
library and are directly comparable to docking everything (rejected molecules
tie below every survivor). Answers "does binning the pharmacophore matches by
GNINA score beat GNINA alone" for every match-count cutoff at once.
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
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scores", required=True)
    p.add_argument("--molecules", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--score", default="vina")
    p.add_argument("--kmins", default="1,5,10,15,20,25,30,35,40,50")
    p.add_argument("--n-boot", type=int, default=500)
    args = p.parse_args()

    scores = read_csv(args.scores)
    mols = read_csv(args.molecules)
    kmap = {r["ligand_id"]: int(r["n_triangles_matched"]) for r in mols}
    labels = np.array([int(r["label"]) for r in scores])
    k = np.array([kmap.get(r["ligand_id"], 0) for r in scores])
    raw = np.array([float(r[args.score]) if r[args.score] not in ("", "NA")
                    else np.nan for r in scores])
    s = enrich.to_higher_is_better(raw, DIRECTIONS[args.score])
    ok = np.isfinite(s)
    s = np.where(ok, s, np.nanmin(s[ok]) - 1.0)   # 3 undocked inactives

    base = enrich.all_metrics(s, labels)
    ef1 = lambda sc, lb: enrich.ef(sc, lb, 0.01)  # noqa: E731
    rows = [dict(kmin=0, n_kept=labels.size, act_kept=int(labels.sum()),
                 auc=base["auc"], bedroc=base["bedroc"], ef1=base["ef1"],
                 d_bedroc=0.0, d_bedroc_lo=0.0, d_bedroc_hi=0.0,
                 d_ef1=0.0, d_ef1_lo=0.0, d_ef1_hi=0.0)]

    print(f"score {args.score}; dock-all AUC {base['auc']:.4f} "
          f"BEDROC {base['bedroc']:.4f} EF1% {base['ef1']:.3f} "
          f"(ceiling {base['ef1_max']:.1f})")
    print(f"{'kmin':>5} {'kept':>7} {'act':>5} {'AUC':>7} {'BEDROC':>7} "
          f"{'dBEDROC':>9} {'ci':>20} {'EF1%':>6} {'dEF1%':>7} {'ci':>18}")
    for kmin in [int(x) for x in args.kmins.split(",")]:
        keep = k >= kmin
        pre = enrich.prefilter_rank(keep, s)
        m = enrich.all_metrics(pre, labels)
        _, blo, bhi, _ = enrich.bootstrap_delta_ci(
            enrich.bedroc, pre, s, labels, n_boot=args.n_boot)
        _, elo, ehi, _ = enrich.bootstrap_delta_ci(
            ef1, pre, s, labels, n_boot=args.n_boot)
        print(f"{kmin:>5} {int(keep.sum()):>7} {int(labels[keep].sum()):>5} "
              f"{m['auc']:>7.4f} {m['bedroc']:>7.4f} "
              f"{m['bedroc']-base['bedroc']:>+9.4f} "
              f"{'[%+.4f,%+.4f]' % (blo, bhi):>20} {m['ef1']:>6.3f} "
              f"{m['ef1']-base['ef1']:>+7.3f} "
              f"{'[%+.3f,%+.3f]' % (elo, ehi):>18}")
        rows.append(dict(kmin=kmin, n_kept=int(keep.sum()),
                         act_kept=int(labels[keep].sum()), auc=m["auc"],
                         bedroc=m["bedroc"], ef1=m["ef1"],
                         d_bedroc=m["bedroc"]-base["bedroc"],
                         d_bedroc_lo=blo, d_bedroc_hi=bhi,
                         d_ef1=m["ef1"]-base["ef1"],
                         d_ef1_lo=elo, d_ef1_hi=ehi))

    with open(f"{args.prefix}_{args.score}_kminsweep.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()

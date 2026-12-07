#!/usr/bin/env python3
"""
UNPLANNED, EXPLORATORY. Not pre-registered. Reads the frozen metrics, changes
nothing.

    src/8e_matchedauc.py out/scores_ESR1_ant.csv --target ESR1_ant \
        --on heavy_atoms -o out/matched_ESR1_ant

The question
------------
Stage 8b showed two separate things on ESR1_ant: the actives are larger, more
aromatic and greasier than the inactives (standardised mean differences +0.69,
+0.87, +0.65), and vina and cnnaffinity reward those same properties on ALL
molecules, inactives included. Put together that SUGGESTS part of their
enrichment follows from the property difference rather than from recognition.

Suggests is not shows. A mean difference plus a within-class correlation are
both distributional; neither demonstrates that holding the property constant
removes the enrichment. This script does the conditional version, which is the
claim people will actually read into the sentence.

Method
------
Cut the library into strata of the chosen property, by quantiles of the
INACTIVE distribution so the strata do not move when a method changes. Inside
each stratum compute AUC of that stratum's actives against that stratum's
inactives -- the pre-registered stratum rule from PREREG.md, applied to a
property instead of a scaffold. Pool the strata by a weighted mean, weighting
each stratum by its number of actives.

The pooled number is an AUC computed with the property held (approximately)
constant. Read the DIFFERENCE from the raw AUC:

  matched ~ raw          the enrichment does not depend on the property
  matched well below raw the property difference carried part of the raw AUC
  matched ~ 0.5          the enrichment was the property difference

CIs are a stratified bootstrap (actives and inactives resampled separately
within each stratum), and the raw-minus-matched difference is PAIRED on the
same replicate, so its interval is the test.

Limits, which must be stated beside any number:
  - 80 actives over 4 strata is ~20 actives each. The matched estimate is
    much noisier than the raw one, and a wide interval here means "cannot
    tell", not "no effect".
  - Stratifying on one property does not control the other two; size,
    aromatic rings and cLogP move together. --on takes several properties but
    the strata then thin out fast. Report each singly.
  - Residual confounding within a stratum remains. This is a coarsened
    control, not a matched-pairs design.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enrich  # noqa: E402
import features  # noqa: E402

METHODS = ["vina", "cnnscore", "cnnaffinity", "cnn_vs"]
DIRECTION = {"vina": "lower", "cnnscore": "higher",
             "cnnaffinity": "higher", "cnn_vs": "higher"}
MIN_ACT = 5


def strata_from(values, labels, n_strata):
    """Quantile edges from the INACTIVE distribution; -> integer stratum ids."""
    inact = values[~labels]
    inact = inact[np.isfinite(inact)]
    qs = np.linspace(0, 1, n_strata + 1)[1:-1]
    edges = np.unique(np.quantile(inact, qs))
    return np.digitize(values, edges), edges


def pooled_auc(scores, labels, sid, keep):
    """Active-weighted mean of per-stratum AUC. NaN if nothing usable."""
    num = den = 0.0
    for s in keep:
        m = sid == s
        la = labels[m]
        if la.sum() < 1 or (~la).sum() < 1:
            continue
        a = enrich.auc(scores[m], la)
        if not np.isfinite(a):
            continue
        w = float(la.sum())
        num += w * a
        den += w
    return num / den if den else np.nan


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("scores", type=Path)
    p.add_argument("--target", required=True)
    p.add_argument("--smiles", type=Path)
    p.add_argument("--on", default="heavy_atoms",
                   help="comma-separated properties to stratify on, one run "
                        "each (default heavy_atoms)")
    p.add_argument("--n-strata", type=int, default=4)
    p.add_argument("--n-boot", type=int, default=2000)
    p.add_argument("--seed", type=int, default=enrich.SEED)
    p.add_argument("-o", "--out", type=Path)
    return p.parse_args()


def main():
    args = parse_args()
    df = pd.read_csv(args.scores)
    df["ligand_id"] = df["ligand_id"].astype(str)
    if "smiles" not in df.columns:
        if args.smiles:
            mapping, src, report = features.read_id_smiles(args.smiles), str(args.smiles), []
        else:
            mapping, src, report = features.find_smiles_mapping(
                args.target, args.scores.parent.parent)
        if not mapping:
            for line in report:
                print(f"  tried {line}", file=sys.stderr)
            sys.exit("Error: no id/SMILES mapping; pass --smiles.")
        df["smiles"] = [mapping.get(i) for i in df["ligand_id"]]
        print(f"smiles from {src}")

    labels = df["label"].to_numpy().astype(int).astype(bool)
    scalars, bad = features.compute_scalars(df["smiles"].tolist())
    methods = [m for m in METHODS if m in df.columns]
    props = [p.strip() for p in args.on.split(",") if p.strip()]
    for p in props:
        if p not in scalars:
            sys.exit(f"Error: unknown property {p!r}; "
                     f"choose from {', '.join(features.SCALARS)}")

    print(f"\nUNPLANNED, EXPLORATORY -- not pre-registered.")
    print(f"actives {int(labels.sum())}, inactives {int((~labels).sum())}, "
          f"{args.n_strata} strata, {args.n_boot} bootstrap "
          f"(seed {args.seed})")
    if bad:
        print(f"  {len(bad)} ligands gave no RDKit molecule")

    rows = []
    for prop in props:
        v = scalars[prop]
        sid, edges = strata_from(v, labels, args.n_strata)
        counts = [(s, int((labels & (sid == s)).sum()),
                   int(((~labels) & (sid == s)).sum()))
                  for s in np.unique(sid)]
        keep = [s for s, na, ni in counts if na >= MIN_ACT and ni >= 1]
        dropped = [(s, na) for s, na, ni in counts
                   if not (na >= MIN_ACT and ni >= 1)]

        print(f"\n=== stratified on {prop} ===")
        print(f"edges (quantiles of the inactives): "
              f"{', '.join(f'{e:g}' for e in edges)}")
        for s, na, ni in counts:
            mark = "" if s in keep else f"   DROPPED (<{MIN_ACT} actives)"
            print(f"  stratum {s}: {na:>3} actives, {ni:>5} inactives{mark}")
        if dropped:
            lost = sum(na for _, na in dropped)
            print(f"  {lost} of {int(labels.sum())} actives fall in dropped "
                  f"strata and are excluded from the matched estimate")
        if len(keep) < 2:
            print("  fewer than 2 usable strata -- no matched estimate "
                  "possible on this property")
            continue

        n_top = int((labels & (sid == max(np.unique(sid)))).sum())
        print(f"  {n_top} of {int(labels.sum())} actives "
              f"({100 * n_top / max(int(labels.sum()), 1):.0f}%) are in the "
              f"top stratum. The matched estimate is\n  computed where the "
              f"two classes OVERLAP in {prop}; the less they overlap, the\n"
              f"  narrower the subset it describes.")
        print(f"\n{'method':<14}{'raw AUC':>10}  {'matched AUC':>22}"
              f"  {'raw - matched':>22}")
        for m in methods:
            s = df[m].to_numpy(dtype=float)
            s = enrich.to_higher_is_better(s, DIRECTION[m])
            s = np.where(np.isfinite(s), s,
                         np.nanmin(s) - 1.0 if np.isfinite(s).any() else 0.0)
            raw = enrich.auc(s, labels)
            mat = pooled_auc(s, labels, sid, keep)

            rng = np.random.default_rng(args.seed)
            idx_by = {}
            for st in keep:
                idx_by[st] = (np.flatnonzero(labels & (sid == st)),
                              np.flatnonzero((~labels) & (sid == st)))
            act_all = np.flatnonzero(labels)
            ina_all = np.flatnonzero(~labels)
            dr, dm, dd = [], [], []
            for _ in range(args.n_boot):
                # raw replicate: whole-set stratified resample
                ia = rng.integers(0, act_all.size, act_all.size)
                ii = rng.integers(0, ina_all.size, ina_all.size)
                sel = np.concatenate([act_all[ia], ina_all[ii]])
                lr = np.concatenate([np.ones(ia.size, bool),
                                     np.zeros(ii.size, bool)])
                r = enrich.auc(s[sel], lr)
                # matched replicate: resample WITHIN each stratum
                num = den = 0.0
                for st in keep:
                    ja, ji = idx_by[st]
                    ba = ja[rng.integers(0, ja.size, ja.size)]
                    bi = ji[rng.integers(0, ji.size, ji.size)]
                    ls = np.concatenate([np.ones(ba.size, bool),
                                         np.zeros(bi.size, bool)])
                    a = enrich.auc(s[np.concatenate([ba, bi])], ls)
                    if np.isfinite(a):
                        num += ja.size * a
                        den += ja.size
                mm = num / den if den else np.nan
                if np.isfinite(r) and np.isfinite(mm):
                    dr.append(r); dm.append(mm); dd.append(r - mm)
            def ci(x):
                x = np.asarray(x)
                return (np.percentile(x, 2.5), np.percentile(x, 97.5)) \
                    if x.size > 50 else (np.nan, np.nan)
            mlo, mhi = ci(dm)
            dlo, dhi = ci(dd)
            print(f"{m:<14}{raw:>10.3f}  "
                  f"{f'{mat:.3f} [{mlo:.3f},{mhi:.3f}]':>22s}  "
                  f"{f'{raw - mat:+.3f} [{dlo:+.3f},{dhi:+.3f}]':>22s}")
            rows.append(dict(property=prop, method=m, raw_auc=raw,
                             matched_auc=mat, matched_lo=mlo, matched_hi=mhi,
                             diff=raw - mat, diff_lo=dlo, diff_hi=dhi,
                             strata_used=len(keep),
                             actives_used=int(sum(
                                 idx_by[st][0].size for st in keep))))
        print("\n  'raw - matched' with an interval excluding 0 means holding "
              f"{prop}\n  constant REDUCED that method's AUC: part of the raw "
              "number came from the\n  property difference, not from "
              "recognition. An interval containing 0 at\n  this sample size "
              "means cannot tell, NOT no effect.")

    if args.out and rows:
        pd.DataFrame(rows).to_csv(f"{args.out}.csv", index=False)
        print(f"\n-> {args.out}.csv")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Stage 8b: is a stage-8 property coefficient a statement about the SCORE or
about the DATASET? Reporting only -- it adds no metric and changes nothing
frozen.

    src/8b_sizebias.py out/scores_ESR1_ant.csv --target ESR1_ant \
        -o out/sizebias_ESR1_ant

Why this exists
---------------
Stage 8 fits ACTIVES ONLY: u_i is active i's percentile in the inactive score
distribution. So a positive `heavy_atoms` coefficient says "bigger actives sit
higher in the inactive distribution". That has two candidate explanations and
stage 8 cannot separate them:

  (a) the score is size-dependent on EVERY molecule (the classic Vina /
      affinity-regression size bias). Then the same trend must appear INSIDE
      the inactive pool, where no binding is involved at all.
  (b) the score is size-dependent only among actives, i.e. it ranks larger
      actives better relative to comparable inactives.

This prints the same feature/score association computed separately in the
actives and in the inactives (Spearman rho, bootstrap CI within each class).
Matching signs in both classes => (a). Active-only => (b).

PREREG.md calls the bulk properties a "falsification check" for LIT-PCBA's
active/inactive property matching. That check is an ACTIVE-vs-INACTIVE
comparison of the features themselves, which the stage-8 regression never
performs. It is performed here, at the bottom: standardised mean difference
per feature between the two classes. That -- not a stage-8 coefficient -- is
what can show a matching leak.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import features  # noqa: E402

SEED = 61453
N_BOOT = 2000
METHODS = ["vina", "cnnscore", "cnnaffinity", "cnn_vs"]
DIRECTION = {"vina": "lower", "cnnscore": "higher",
             "cnnaffinity": "higher", "cnn_vs": "higher"}


def _rank(x):
    """Average ranks, NaN last."""
    x = np.asarray(x, dtype=float)
    fill = np.nanmax(x) + 1.0 if np.isfinite(x).any() else 0.0
    x = np.where(np.isfinite(x), x, fill)
    order = np.argsort(x, kind="mergesort")
    r = np.empty(x.size, dtype=float)
    s = x[order]
    i = 0
    while i < x.size:
        j = i
        while j + 1 < x.size and s[j + 1] == s[i]:
            j += 1
        r[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return r


def spearman(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 5:
        return np.nan
    ra, rb = _rank(a[ok]), _rank(b[ok])
    ra -= ra.mean()
    rb -= rb.mean()
    d = np.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / d) if d > 0 else np.nan


def boot_ci(a, b, rng, n_boot=N_BOOT):
    n = a.size
    out = np.empty(n_boot)
    for k in range(n_boot):
        idx = rng.integers(0, n, n)
        out[k] = spearman(a[idx], b[idx])
    out = out[np.isfinite(out)]
    if out.size < 50:
        return (np.nan, np.nan)
    return (float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5)))


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("scores", type=Path)
    p.add_argument("--target", required=True)
    p.add_argument("--smiles", type=Path)
    p.add_argument("-o", "--out", type=Path)
    p.add_argument("--n-boot", type=int, default=N_BOOT)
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
            sys.exit("Error: no id/SMILES mapping found; pass --smiles.")
        for line in report:
            print(f"  skipped {line}")
        df["smiles"] = [mapping.get(i) for i in df["ligand_id"]]
        print(f"smiles:  {src} ({len(mapping)} pairs)")

    labels = df["label"].to_numpy().astype(int).astype(bool)
    scalars, bad = features.compute_scalars(df["smiles"].tolist())
    if bad:
        print(f"  {len(bad)} ligands gave no RDKit molecule and are dropped "
              f"from this diagnostic")
    feats = list(features.SCALARS)
    methods = [m for m in METHODS if m in df.columns]
    rng_master = np.random.default_rng(SEED)

    print(f"\nactives:   {int(labels.sum())}")
    print(f"inactives: {int((~labels).sum())}")
    print(f"bootstrap: {args.n_boot} within each class (seed {SEED})\n")
    print("Spearman rho between the score (oriented so higher = better) and "
          "the feature,\ncomputed SEPARATELY in the actives and in the "
          "inactives.\n"
          "Same sign in both classes  -> the score is size/property dependent "
          "on all molecules.\n"
          "Actives only               -> the dependence is specific to the "
          "actives.\n")

    rows = []
    for m in methods:
        s = df[m].to_numpy(dtype=float)
        if DIRECTION[m] == "lower":
            s = -s
        print(f"--- {m} ---")
        print(f"{'feature':<18}{'actives':>26}{'inactives':>26}")
        for f in feats:
            v = scalars[f]
            out = {}
            for cls, mask in (("act", labels), ("inact", ~labels)):
                a, b = s[mask], v[mask]
                ok = np.isfinite(a) & np.isfinite(b)
                rho = spearman(a[ok], b[ok])
                lo, hi = boot_ci(a[ok], b[ok],
                                 np.random.default_rng(rng_master.integers(2**32)),
                                 args.n_boot)
                out[cls] = (rho, lo, hi)
            ra, la, ha = out["act"]
            ri, li, hi_ = out["inact"]
            if not (np.isfinite(ra) or np.isfinite(ri)):
                print(f"{f:<18}{'constant across ligands -- dropped':>52}")
                continue
            agree = (np.isfinite(ra) and np.isfinite(ri)
                     and la * ha > 0 and li * hi_ > 0
                     and np.sign(ra) == np.sign(ri))
            print(f"{f:<18}"
                  f"{ra:+.3f} [{la:+.3f},{ha:+.3f}]".rjust(26)
                  + f"{ri:+.3f} [{li:+.3f},{hi_:+.3f}]".rjust(26)
                  + ("   both" if agree else ""))
            rows.append(dict(method=m, feature=f, rho_actives=ra,
                             lo_actives=la, hi_actives=ha, rho_inactives=ri,
                             lo_inactives=li, hi_inactives=hi_,
                             same_sign_both_classes=bool(agree)))
        print()

    print("'both' marks a feature whose association with the score is "
          "non-zero in BOTH\nclasses with the same sign. For those, the "
          "stage-8 coefficient is a property of\nthe scoring function, not "
          "of the actives.\n")

    print("--- property matching (the actual leak check) ---")
    print("Standardised mean difference, actives minus inactives, pooled SD.")
    print("LIT-PCBA property-matches, so these should be near 0.\n")
    pm = []
    for f in feats:
        v = scalars[f]
        a, b = v[labels], v[~labels]
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        if a.size < 2 or b.size < 2:
            continue
        if a.std() == 0 and b.std() == 0 and a.mean() == b.mean():
            print(f"{f:<18}{a.mean():>10.2f}{b.mean():>12.2f}"
                  f"{'constant':>10}")
            continue
        sd = np.sqrt(((a.size - 1) * a.var(ddof=1)
                      + (b.size - 1) * b.var(ddof=1))
                     / max(a.size + b.size - 2, 1))
        smd = (a.mean() - b.mean()) / sd if sd > 0 else np.nan
        flag = "  <-- large" if np.isfinite(smd) and abs(smd) >= 0.5 else ""
        print(f"{f:<18}{a.mean():>10.2f}{b.mean():>12.2f}{smd:>+10.2f}{flag}")
        pm.append(dict(feature=f, mean_actives=a.mean(),
                       mean_inactives=b.mean(), smd=smd))
    print("\n|SMD| >= 0.5 is a conventional 'medium' difference and would be "
          "evidence that\nthe matching does not hold for that feature on this "
          "target.")

    if args.out:
        pd.DataFrame(rows).to_csv(f"{args.out}_rho.csv", index=False)
        pd.DataFrame(pm).to_csv(f"{args.out}_matching.csv", index=False)
        print(f"\n-> {args.out}_rho.csv, {args.out}_matching.csv")


if __name__ == "__main__":
    main()

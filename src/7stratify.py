#!/usr/bin/env python3
"""
Stage 7: does enrichment depend on the ligand's chemical features?

    src/7stratify.py out/scores_ESR1_ant.csv -o out/strat_ESR1_ant
    src/7stratify.py --dump-prereg          # print the pre-registration, run nothing

Only the features in features.py are used, with the bin rules fixed there.
Run --dump-prereg, commit the output, and do not touch features.py afterwards;
that commit is the pre-registration.

For each feature bin, the stratum is "the actives in this bin + the inactives
in this bin", and the ranking is recomputed within the stratum. That keeps
LIT-PCBA's property matching intact: comparing a bin's actives against the
whole inactive pool would let a property shared by the bin's actives and its
inactives show up as enrichment. Scaffold clusters are the stated exception
(see features.scaffold_clusters) -- inactives are not clustered, so each
cluster is compared against the full inactive pool.

This analysis is exploratory. It reports point estimates with bootstrap CIs
and no p-values: there are ~9 features and ~3 bins each, and any hypothesis
test over that would need a multiplicity correction that the active counts
here cannot support. Read a bin as interesting only when its CI does not
overlap the all-ligand CI from 6evaluate.py.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enrich     # noqa: E402
import features   # noqa: E402

DIRECTIONS = {"vina": "lower", "cnnscore": "higher",
              "cnnaffinity": "higher", "cnn_vs": "higher"}


def parse_args():
    p = argparse.ArgumentParser(description="Feature-stratified enrichment.")
    p.add_argument("scores", type=Path, nargs="?",
                   help="scores CSV from 5collect.py (needs a smiles column)")
    p.add_argument("-o", "--output", type=Path, default=None, help="Output stem")
    p.add_argument("--smiles", type=Path, default=None,
                   help="ligand_id,smiles CSV, if the scores table has no smiles")
    p.add_argument("--methods", default=None,
                   help="Comma-separated subset of methods (default: all present)")
    p.add_argument("--metrics", default="auc,ef1",
                   help="Comma-separated: auc,ef0.5,ef1,ef5,bedroc")
    p.add_argument("--n-boot", type=int, default=500,
                   help="Fewer than 6evaluate.py by default: many more strata")
    p.add_argument("--seed", type=int, default=enrich.SEED)
    p.add_argument("--dump-prereg", action="store_true",
                   help="Print the pre-registration as JSON and exit")
    return p.parse_args()


METRIC_FNS = {
    "auc": enrich.auc,
    "bedroc": enrich.bedroc,
    "ef0.5": lambda s, l: enrich.ef(s, l, 0.005),
    "ef1": lambda s, l: enrich.ef(s, l, 0.01),
    "ef5": lambda s, l: enrich.ef(s, l, 0.05),
}


def main():
    args = parse_args()

    if args.dump_prereg:
        print(json.dumps(features.describe(), indent=2))
        return 0
    if args.scores is None or args.output is None:
        sys.exit("Error: scores and -o are required (or use --dump-prereg)")
    if not args.scores.is_file():
        sys.exit(f"Error: not found: {args.scores}")

    metric_names = [m.strip() for m in args.metrics.split(",") if m.strip()]
    unknown = set(metric_names) - set(METRIC_FNS)
    if unknown:
        sys.exit(f"Error: unknown metrics {sorted(unknown)}")

    df = pd.read_csv(args.scores)
    df["ligand_id"] = df["ligand_id"].astype(str)
    if "smiles" not in df.columns:
        if not args.smiles:
            sys.exit("Error: no smiles column; pass --smiles ligand_id,smiles CSV")
        smi = pd.read_csv(args.smiles)
        smi["ligand_id"] = smi["ligand_id"].astype(str)
        df = df.merge(smi[["ligand_id", "smiles"]], on="ligand_id", how="left")

    labels = df["label"].to_numpy().astype(int)
    methods = ([m.strip() for m in args.methods.split(",")] if args.methods
               else [c for c in DIRECTIONS if c in df.columns])
    missing = [m for m in methods if m not in df.columns]
    if missing:
        sys.exit(f"Error: methods not in table: {missing}")

    ranked = {}
    for m in methods:
        s = enrich.to_higher_is_better(df[m].to_numpy(dtype=float), DIRECTIONS[m])
        finite = s[np.isfinite(s)]
        floor = (finite.min() - 1.0) if finite.size else 0.0
        ranked[m] = np.where(np.isfinite(s), s, floor)

    print(f"ligands: {len(df)} ({int(labels.sum())} actives)")
    print(f"methods: {', '.join(methods)}")
    print(f"metrics: {', '.join(metric_names)}")
    print("computing features...", flush=True)

    scalars, bad = features.compute_scalars(df["smiles"].tolist())
    if bad:
        print(f"WARNING: {len(bad)} SMILES unparseable; those ligands fall out "
              f"of every bin.", file=sys.stderr)

    # --- resolve bins -------------------------------------------------------
    bins = {}
    notes = []
    for name in features.SCALARS:
        values = scalars[name]
        edges = features.bin_edges_for(name, values, labels)
        tags = features.assign_bins(values, edges, name)
        order = [t for t in pd.unique(tags) if t is not None]
        # keep bins in numeric order, not first-appearance order
        order = sorted(order, key=lambda t: np.nanmin(values[tags == t]))
        tags, order, ok = features.merge_small_bins(tags, labels, order)
        bins[name] = (tags, order, ok, edges)
        if not ok:
            notes.append(f"{name}: underpowered even after merging; skipped")

    scaf = features.scaffold_clusters(df["smiles"].tolist(), labels)
    scaf_order = sorted({t for t in scaf if t is not None})
    bins["scaffold_cluster"] = (scaf, scaf_order, bool(scaf_order), None)
    print(f"scaffold clusters with >= {features.MIN_ACTIVES} actives: "
          f"{len([t for t in scaf_order if t != 'scaffold_other'])}", flush=True)

    # --- per-stratum metrics ------------------------------------------------
    rows = []
    for fname in features.FEATURE_ORDER:
        tags, order, ok, edges = bins[fname]
        if not ok:
            continue
        for tag in order:
            in_bin = np.array([t == tag for t in tags])
            if fname == "scaffold_cluster":
                sel = in_bin | (labels == 0)        # cluster actives vs all inactives
                pool = "all_inactives"
            else:
                sel = in_bin
                pool = "bin_inactives"
            sub_labels = labels[sel]
            n_act = int(sub_labels.sum())
            n_inact = int((sub_labels == 0).sum())
            if n_act < features.MIN_ACTIVES or n_inact < features.MIN_ACTIVES:
                rows.append({"feature": fname, "bin": tag, "inactive_pool": pool,
                             "n_actives": n_act, "n_inactives": n_inact,
                             "skipped": "too few"})
                continue
            for m in methods:
                row = {"feature": fname, "bin": tag, "inactive_pool": pool,
                       "method": m, "n_actives": n_act, "n_inactives": n_inact,
                       "skipped": ""}
                for mn in metric_names:
                    pt, lo, hi, _ = enrich.bootstrap_ci(
                        METRIC_FNS[mn], ranked[m][sel], sub_labels,
                        n_boot=args.n_boot, seed=args.seed)
                    row[mn] = pt
                    row[f"{mn}_lo"], row[f"{mn}_hi"] = lo, hi
                rows.append(row)
            print(f"  {fname} / {tag}: {n_act} act, {n_inact} inact", flush=True)

    out = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out_csv = args.output.with_name(args.output.name + "_strata.csv")
    out.to_csv(out_csv, index=False)

    # bin definitions, so the table can be read a year later
    defs = {"min_actives_per_bin": features.MIN_ACTIVES,
            "features": {n: {"edges": bins[n][3], "bins": bins[n][1],
                             "analysed": bins[n][2]}
                         for n in features.SCALARS},
            "scaffold_cluster": {"bins": scaf_order}}
    args.output.with_name(args.output.name + "_bins.json").write_text(
        json.dumps(defs, indent=2) + "\n")

    lines = [f"scores: {args.scores}", f"bootstrap: {args.n_boot} (seed {args.seed})",
             "exploratory: CIs only, no p-values", ""]
    for _, r in out.iterrows():
        if r.get("skipped"):
            lines.append(f"{r['feature']:<17}{str(r['bin'])[:32]:<34}SKIPPED "
                         f"({r['n_actives']} act, {r['n_inactives']} inact)")
            continue
        cells = "".join(
            f"  {mn}={r[mn]:.3f} [{r[f'{mn}_lo']:.3f},{r[f'{mn}_hi']:.3f}]"
            for mn in metric_names)
        lines.append(f"{r['feature']:<17}{str(r['bin'])[:32]:<34}{r['method']:<12}"
                     f"n_act={r['n_actives']:<5}{cells}")
    lines += [""] + notes
    summary = "\n".join(lines)
    args.output.with_name(args.output.name + "_summary.txt").write_text(summary + "\n")
    print()
    print(summary)
    print(f"\nstrata -> {out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

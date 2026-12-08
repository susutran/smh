#!/usr/bin/env python3
"""
Stage 7: do the methods find chemically relevant motifs?

This is the project's PRIMARY result (susu, 2026-12-06). The all-ligand
comparison in 6evaluate.py is secondary.

    src/7stratify.py out/scores_ESR1_ant.csv --target ESR1_ant \
        --pharm out/pharm_hits_ESR1_ant.csv \
        -o out/strat_ESR1_ant

    src/7stratify.py --dump-prereg      # print the pre-registration, run nothing

Two things are reported, and the first is the headline:

1. **Scaffold coverage.** How many distinct active scaffold series each method
   pulls into its top 1%. EF cannot tell the difference between finding forty
   actives from one series and twenty from six, and for "does it find motifs"
   the second is the better answer. The fixture has two methods with identical
   EF 1% and coverage 0.2 vs 1.0.
2. **Per-cluster enrichment**, one stratum per scaffold cluster.

The chemical-property features are NOT here. They moved to 8rankmodel.py as a
regression on the per-active AUC contribution (susu, 2026-12-06): binning
split ~102 actives three ways, dropped any bin under 20, and could only see a
step where the question is a trend. Clusters stay binned because for "how
many distinct series does a method find" the grouping *is* the question.

Only the features in features.py are used, with the bin rules fixed there.
Run --dump-prereg, commit the output, and do not touch features.py afterwards.

Stratum definition: a bin's actives against THAT bin's inactives, ranking
recomputed inside the stratum, which keeps LIT-PCBA's property matching
intact. Scaffold clusters are the stated exception -- inactives are not
clustered, so each cluster is compared against the full inactive pool.

Exploratory in the statistical sense: point estimates with bootstrap CIs and
no p-values. A bin is interesting when its interval does not overlap the
all-ligand interval for the same method from 6evaluate.py.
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
    p = argparse.ArgumentParser(description="Motif-stratified enrichment.")
    p.add_argument("scores", type=Path, nargs="?",
                   help="scores CSV from 5collect.py (needs a smiles column)")
    p.add_argument("-o", "--output", type=Path, default=None, help="Output stem")
    p.add_argument("--target", default=None,
                   help="Target name, recorded in the output for provenance")
    p.add_argument("--smiles", type=Path, default=None,
                   help="Any id/SMILES table, if the scores table has no "
                        "smiles column: labels.csv, screen.smi, a .smi file or "
                        "an id,smiles CSV. Delimiter and column names are "
                        "sniffed. Auto-discovered from "
                        "data/litpcba/prepared/<TARGET>/ when --target is given.")
    p.add_argument("--pharm", type=Path, default=None,
                   help="Pharmacophore hits CSV (ligand_id[,score]); adds the "
                        "pharmacophore and prefilter+dock rankings as methods")
    p.add_argument("--pharm-score-col", default=None)
    p.add_argument("--pharm-score-direction", default="lower",
                   choices=["higher", "lower"])
    p.add_argument("--methods", default=None,
                   help="Comma-separated subset (default: all present)")
    p.add_argument("--metrics", default="bedroc,ef1",
                   help="Comma-separated: auc,ef0.5,ef1,ef5,bedroc")
    p.add_argument("--coverage-fraction", type=float, default=0.01)
    p.add_argument("--template-smiles", default=None,
                   help="SMILES of the co-crystal template ligand. Clusters "
                        "holding an active with Tc >= 0.85 to it are excluded "
                        "from the corrected coverage.")
    p.add_argument("--template-sdf", type=Path, default=None,
                   help="Template ligand as SDF/MOL, instead of --template-smiles")
    p.add_argument("--tc", type=float, default=features.ANALOG_TC,
                   help="Analog clustering Tanimoto (headline)")
    p.add_argument("--tc-sensitivity", type=float,
                   default=features.ANALOG_TC_SENSITIVITY,
                   help="Second clustering threshold, reported as a sensitivity "
                        "line. Pass a negative value to skip it.")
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


def build_rankings(df, labels, args):
    """-> dict method -> oriented score array (higher is better)."""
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

    if args.pharm:
        ph = pd.read_csv(args.pharm)
        if "ligand_id" not in ph.columns:
            sys.exit(f"Error: {args.pharm} has no ligand_id column")
        hits = set(ph["ligand_id"].astype(str))
        ids = df["ligand_id"].tolist()
        is_hit = np.array([i in hits for i in ids])
        print(f"pharmacophore: {int(is_hit.sum())} of {len(ids)} ligands are hits")
        if args.pharm_score_col:
            if args.pharm_score_col not in ph.columns:
                sys.exit(f"Error: {args.pharm} has no column "
                         f"{args.pharm_score_col!r}")
            by_id = dict(zip(ph["ligand_id"].astype(str),
                             ph[args.pharm_score_col].astype(float)))
            raw = np.array([by_id.get(i, np.nan) for i in ids])
            s = enrich.to_higher_is_better(raw, args.pharm_score_direction)
            finite = s[np.isfinite(s)]
            floor = (finite.min() - 1.0) if finite.size else 0.0
            ranked["pharm"] = np.where(np.isfinite(s), s, floor)
        else:
            # No per-hit score: hits all tie above all misses. The tie-aware
            # metrics read that as "no information inside either block", which
            # is the truth, rather than as whatever order the file was in.
            ranked["pharm"] = is_hit.astype(float)
        for m in methods:
            ranked[f"pharm+{m}"] = enrich.prefilter_rank(is_hit, ranked[m])
    return ranked


def read_template(args):
    """-> (smiles, source) for the template ligand, or (None, None)."""
    if args.template_smiles:
        return args.template_smiles, "--template-smiles"
    if args.template_sdf:
        if not args.template_sdf.is_file():
            sys.exit(f"Error: not found: {args.template_sdf}")
        from rdkit import Chem as _C
        for mol in _C.SDMolSupplier(str(args.template_sdf), sanitize=True):
            if mol is not None:
                return _C.MolToSmiles(mol), str(args.template_sdf)
        sys.exit(f"Error: no readable molecule in {args.template_sdf}")
    return None, None


def cluster_sets(df, labels, args):
    """Analog clusters at the headline Tc and, if asked, at the sensitivity Tc.

    -> (list of (label, tags, excluded, notes_for_this_threshold), notes)
    """
    smiles = df["smiles"].tolist()
    template, source = read_template(args)
    notes = []
    if template is None:
        notes.append("no template ligand given (--template-smiles/--template-sdf): "
                     "template-analog exclusion NOT applied, so the coverage "
                     "numbers still carry the template's shared advantage")
    else:
        notes.append(f"template from {source}: {template}")

    out = []
    thresholds = [("tc%.2f" % args.tc, args.tc)]
    if args.tc_sensitivity >= 0:
        thresholds.append(("tc%.2f" % args.tc_sensitivity, args.tc_sensitivity))

    for tag, tc in thresholds:
        sub, status = [], []
        tags, fps, keep = features.analog_clusters(smiles, labels, tc)
        n_clusters = len({t for t in tags if t is not None})

        # Cluster size distribution. Without it, a coverage table where every
        # cluster is a singleton looks like a result instead of a degenerate
        # metric: if no active has an analog, coverage can only count actives
        # and it is EF under another name. Print it next to the number.
        from collections import Counter as _C
        sizes = _C(_C(t for t in tags if t is not None).values())
        n_act_clustered = sum(k * v for k, v in sizes.items())
        n_singletons = sizes.get(1, 0)
        status.append(
            f"cluster sizes at Tc >= {tc:.2f}: " +
            ", ".join(f"{v} cluster(s) of {k}" for k, v in sorted(sizes.items()))
            + f"  ({n_clusters} series from {n_act_clustered} actives)")
        if n_act_clustered and n_singletons >= 0.9 * n_clusters:
            status.append(
                f"  WARNING: {n_singletons} of {n_clusters} series are "
                f"singletons, so almost every active is its own series. "
                f"Coverage then counts actives and nothing more -- it is EF "
                f"under another name on this set, and a coverage difference "
                f"between methods is an active-count difference. Treat the "
                f"near-absence of analog series as the finding here, and do "
                f"not present coverage as independent evidence.")
        excluded, near_tag, near_tc, near_smi = features.template_analog_clusters(
            template, smiles, tags, fps, keep, tc) if template else (
            set(), None, float("nan"), None)
        if template is None:
            status.append("template-analog exclusion: NOT APPLIED -- no "
                          "template ligand was given, so these numbers still "
                          "carry whatever advantage the template confers.")
        else:
            sub.append(f"nearest active to the template: Tc {near_tc:.3f} "
                       f"in {near_tag} ({near_smi})")
            if excluded:
                status.append(
                    f"template-analog exclusion: APPLIED at Tc >= {tc:.2f}. "
                    f"{len(excluded)} cluster(s) removed from every method's "
                    f"coverage: {', '.join(sorted(excluded))}. Nearest active "
                    f"to the template is Tc {near_tc:.3f}.")
                sub.append(f"template-analog clusters excluded: "
                           f"{', '.join(sorted(excluded))}")
            else:
                status.append(
                    f"template-analog exclusion: NOT APPLIED at Tc >= {tc:.2f} "
                    f"-- NO active reaches that similarity to the template "
                    f"(nearest {near_tc:.3f}). The template is not a member of "
                    f"the active series, so there is no analog confound to "
                    f"correct and corrected coverage would equal the raw "
                    f"number. The corr=yes rows are omitted rather than "
                    f"printed twice. This is a result: it makes the "
                    f"pharmacophore arm HARDER, since the query comes from a "
                    f"chemotype that is absent from the actives.")
                status.append(
                    "  Caveat: this is a 2D fingerprint null. Low ECFP2 "
                    "similarity does not establish that no active resembles "
                    "the template in SHAPE or pharmacophoric arrangement, and "
                    "the docking receptor is still the pocket conformation "
                    "that template induced. The 2D confound is ruled out; a "
                    "shape-level one is not.")
                sub.append(f"no cluster holds an active with Tc >= {tc:.2f} to "
                           f"the template, so corrected coverage equals the raw "
                           f"number -- that is a result, not a missing value")
        remaining = n_clusters - len(excluded)
        if remaining < 2:
            sub.append(f"only {remaining} cluster(s) left after exclusion: the "
                       f"method comparison CANNOT be made at this threshold on "
                       f"this target. Do not read the coverage column as a tie.")
        print(f"[{tag}] {n_clusters} analog clusters, {len(excluded)} excluded",
              flush=True)
        out.append((tag, tc, tags, excluded, sub, status))
    return out, notes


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
        report = []
        if args.smiles:
            mapping = features.read_id_smiles(args.smiles)
            src = str(args.smiles)
            if not mapping:
                sys.exit(f"Error: no id/SMILES pairs in {args.smiles} "
                         f"({features.sniffed_columns(args.smiles)}). It needs "
                         f"an id column and a SMILES column; names and "
                         f"delimiter are sniffed, and a headerless "
                         f"'<id> <smiles>' or '<smiles> <id>' file works too.")
        else:
            mapping, src, report = features.find_smiles_mapping(
                args.target, args.scores.parent.parent)
            if not mapping:
                for line in report:
                    print(f"  tried {line}", file=sys.stderr)
                sys.exit("Error: the scores table has no smiles column and no "
                         "prepared file under data/litpcba/prepared/"
                         f"{args.target}/ yielded id/SMILES pairs (see above). "
                         "Pass --smiles with any id/SMILES table.")
        for line in report:
            print(f"  skipped {line}")
        df["smiles"] = [mapping.get(i) for i in df["ligand_id"]]
        n_missing = int(df["smiles"].isna().sum())
        print(f"smiles:  {src} ({len(mapping)} pairs"
              + (f", {n_missing} ligands unmatched)" if n_missing else ")")
              + ("" if args.smiles else "  [auto-discovered]"))
        if n_missing:
            print(f"WARNING: {n_missing} of {len(df)} ligands got no SMILES "
                  f"from {src}. They fall out of every cluster and every "
                  f"feature. Check that the id columns match.", file=sys.stderr)

    labels = df["label"].to_numpy().astype(int)
    print(f"ligands: {len(df)} ({int(labels.sum())} actives)")
    ranked = build_rankings(df, labels, args)
    print(f"methods: {', '.join(ranked)}")
    print(f"metrics: {', '.join(metric_names)}")
    print("clustering actives...", flush=True)
    sets, notes = cluster_sets(df, labels, args)

    # --- headline: analog-cluster coverage ---------------------------------
    cov_rows = []
    for tag, tc, tags, excluded, sub, _status in sets:
        notes.extend(f"[{tag}] {x}" for x in sub)
        for name, sc in ranked.items():
            for corrected in (False, True):
                if corrected and not excluded:
                    continue      # identical to the raw row; do not duplicate
                cov = enrich.cluster_coverage(
                    sc, labels, tags, args.coverage_fraction,
                    exclude=excluded if corrected else ())
                cov_rows.append({"threshold": tag, "tc": tc, "method": name,
                                 "template_corrected": corrected,
                                 "cut_fraction": args.coverage_fraction, **cov})
    coverage = pd.DataFrame(cov_rows)

    # per-cluster strata use the headline clustering, and only clusters with
    # enough actives to support a metric
    head_tags = sets[0][2]
    counts = {}
    for t, lab in zip(head_tags, labels):
        if t is not None and lab == 1:
            counts[t] = counts.get(t, 0) + 1
    big = sorted(t for t, c in counts.items() if c >= features.MIN_ACTIVES)
    if not big:
        notes.append(f"no analog cluster has {features.MIN_ACTIVES}+ actives, so "
                     f"there are no per-cluster strata. Coverage above is "
                     f"unaffected: it counts series, it does not need a sample "
                     f"per series.")
    bins = {"scaffold_cluster": (head_tags, big, bool(big), None,
                                 "all_inactives")}

    # --- per-stratum metrics ------------------------------------------------
    rows = []
    for fname in features.BINNED:
        if fname not in bins:
            continue
        tags, order, ok, _, pool = bins[fname]
        if not ok:
            continue
        tier = "binned"
        for tag in order:
            in_bin = np.array([t == tag for t in tags])
            sel = (in_bin | (labels == 0)) if pool == "all_inactives" else in_bin
            sub_labels = labels[sel]
            n_act = int(sub_labels.sum())
            n_inact = int((sub_labels == 0).sum())
            if n_act < features.MIN_ACTIVES or n_inact < features.MIN_ACTIVES:
                rows.append({"tier": tier, "feature": fname, "bin": tag,
                             "inactive_pool": pool, "n_actives": n_act,
                             "n_inactives": n_inact, "skipped": "too few"})
                continue
            for m, s in ranked.items():
                row = {"tier": tier, "feature": fname, "bin": tag,
                       "inactive_pool": pool, "method": m, "n_actives": n_act,
                       "n_inactives": n_inact, "skipped": ""}
                for mn in metric_names:
                    pt, lo, hi, _ = enrich.bootstrap_ci(
                        METRIC_FNS[mn], s[sel], sub_labels,
                        n_boot=args.n_boot, seed=args.seed)
                    row[mn] = pt
                    row[f"{mn}_lo"], row[f"{mn}_hi"] = lo, hi
                rows.append(row)
            print(f"  [{tier}] {fname} / {tag}: {n_act} act, {n_inact} inact",
                  flush=True)

    out = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out_csv = args.output.with_name(args.output.name + "_strata.csv")
    out.to_csv(out_csv, index=False)
    cov_csv = args.output.with_name(args.output.name + "_coverage.csv")
    coverage.to_csv(cov_csv, index=False)

    defs = {"min_actives_per_bin": features.MIN_ACTIVES,
            "binned_in_stage7": features.BINNED,
            "thresholds": [{"label": t, "tc": tc,
                            "n_clusters": len({x for x in tags if x}),
                            "excluded": sorted(exc)}
                           for t, tc, tags, exc, _, _s in sets],
            "target": args.target,
            "features": {n: {"edges": bins[n][3], "bins": bins[n][1],
                             "analysed": bins[n][2],
                             "inactive_pool": bins[n][4]}
                         for n in bins}}
    args.output.with_name(args.output.name + "_bins.json").write_text(
        json.dumps(defs, indent=2, default=str) + "\n")

    # --- readable summary ---------------------------------------------------
    cut = f"{args.coverage_fraction * 100:g}%"
    lines = [f"scores: {args.scores}",
             f"target: {args.target or '(none given)'}",
             f"bootstrap: {args.n_boot} (seed {args.seed})",
             "exploratory: CIs only, no p-values",
             "",
             f"=== HEADLINE: analog-cluster coverage of the top {cut} ===",
             "clusters_found / clusters_total, against the best a perfect",
             "ranking could do at this cut, and as EF_cluster (one hit counted",
             "per series). Two methods can tie on EF and differ here; that",
             "difference is the motif result. corr=yes excludes clusters that",
             "are analogs of the template, whose advantage both the query and",
             "the receptor share.",
             ""]
    for tag, _tc, _tags, _exc, _sub, status in sets:
        for line in status:
            lines.append(f"[{tag}] {line}" if not line.startswith("  ")
                         else line)
    lines.append("")
    if "boundary_ties" in coverage.columns and \
            (coverage["boundary_ties"].fillna(0) > 0).any():
        amb = sorted(set(coverage.loc[coverage["boundary_ties"].fillna(0) > 0,
                                      "method"]))
        lines += [
            "WARNING: the top-1% cut is NOT DETERMINED for "
            + ", ".join(amb) + ".",
            "  Those methods return ties across the cut boundary -- an "
            "unranked hit set is one",
            "  single tie block -- so which ligands occupy the cut is "
            "arbitrary. 'found' below is",
            "  the lower bound (ligands strictly above the boundary only); "
            "the upper bound is",
            "  printed beside the row. Do not quote the coverage of such a "
            "method as a result:",
            "  read its recall and precision from stage 6 instead.",
            ""]
    hdr = (f"{'threshold':<10}{'corr':<6}{'method':<20}{'found':>7}"
           f"{'total':>7}{'coverage':>10}{'vs_best':>9}{'EF_cluster':>12}"
           f"{'act_in_cut':>12}")
    lines += [hdr, "-" * len(hdr)]
    for _, r in coverage.iterrows():
        lines.append(f"{r['threshold']:<10}"
                     f"{'yes' if r['template_corrected'] else 'raw':<6}"
                     f"{r['method']:<20}{int(r['clusters_found']):>7}"
                     f"{int(r['clusters_total']):>7}"
                     f"{r['coverage']:>10.3f}{r['coverage_vs_best']:>9.3f}"
                     f"{r['ef_cluster']:>12.2f}"
                     f"{int(r['actives_in_cut']):>12}"
                     + (f"   AMBIGUOUS: {int(r['boundary_ties'])} ligands tie "
                        f"at the cut; only {int(r['cut_strict'])} of "
                        f"{int(r['cut_requested'])} slots are determined, so "
                        f"found is a LOWER bound (upper bound "
                        f"{int(r['clusters_found_max'])})"
                        if r.get('boundary_ties', 0) else ""))

    sub = out if not out.empty else out
    if not sub.empty:
        lines += ["", "=== per-cluster enrichment ==="]
        for _, r in sub.iterrows():
            if r.get("skipped"):
                lines.append(f"{str(r['bin'])[:32]:<34}"
                             f"SKIPPED ({r['n_actives']} act, "
                             f"{r['n_inactives']} inact)")
                continue
            cells = "".join(
                f"  {mn}={r[mn]:.3f} [{r[f'{mn}_lo']:.3f},{r[f'{mn}_hi']:.3f}]"
                for mn in metric_names)
            lines.append(f"{str(r['bin'])[:32]:<34}{r['method']:<18}"
                         f"n_act={r['n_actives']:<5}{cells}")
    lines += ["", "chemical-property features are in 8rankmodel.py, as a "
                  "regression rather than bins."]

    if notes:
        lines += ["", "notes:"] + [f"  - {n}" for n in notes]
    summary = "\n".join(lines)
    args.output.with_name(args.output.name + "_summary.txt").write_text(
        summary + "\n")
    print()
    print(summary)
    print(f"\ncoverage -> {cov_csv}")
    print(f"strata   -> {out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

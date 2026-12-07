#!/usr/bin/env python3
"""
Stage 6: enrichment metrics for every scoring method, and paired comparisons.

    src/6evaluate.py out/scores_ESR1_ant.csv \
        --pharm out/pharm_hits_ESR1_ant.csv \
        -o out/eval_ESR1_ant

Writes
    <out>_metrics.csv   one row per method: AUC, EF0.5/1/5%, BEDROC, 95% CIs
    <out>_deltas.csv    paired bootstrap CIs for every method vs the baseline
    <out>_summary.txt   the same thing, readable

Methods evaluated
    vina, cnnscore, cnnaffinity, cnn_vs   (whichever columns exist)
    pharm                                 pharmacophore screen alone
    pharm+<dock>                          prefilter, then rank survivors by dock

The pharmacophore screen is handled two ways on purpose. If the hits file has
a score column it is ranked like any other method. If it does not, it is a
set, not a ranking, and only set metrics (recall, precision, EF_screen) are
defined -- see enrich.binary_screen_metrics. Both are reported; the AUC of an
unranked screen is omitted rather than faked.

Ligands that produced no pose are ranked last by default (--failed worst),
which is what a real prospective screen would do with them. --failed drop
removes them and prints how many; use it only as a sensitivity check.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enrich  # noqa: E402

DIRECTIONS = {"vina": "lower", "cnnscore": "higher",
              "cnnaffinity": "higher", "cnn_vs": "higher"}


def parse_args():
    p = argparse.ArgumentParser(description="Enrichment metrics and comparisons.")
    p.add_argument("scores", type=Path, help="scores CSV from 5collect.py")
    p.add_argument("-o", "--output", type=Path, required=True, help="Output stem")
    p.add_argument("--pharm", type=Path, default=None,
                   help="Pharmacophore hits CSV: ligand_id[,score]. "
                        "Ligands absent from the file are treated as misses.")
    p.add_argument("--pharm-score-col", default=None,
                   help="Column in --pharm to rank hits by (e.g. rmsd)")
    p.add_argument("--pharm-score-direction", default="lower",
                   choices=["higher", "lower"])
    p.add_argument("--baseline", default="vina",
                   help="Method the paired deltas are measured against")
    p.add_argument("--failed", default="worst", choices=["worst", "drop"],
                   help="What to do with ligands that have no score")
    p.add_argument("--n-boot", type=int, default=enrich.N_BOOT)
    p.add_argument("--seed", type=int, default=enrich.SEED)
    p.add_argument("--no-ci", action="store_true",
                   help="Point estimates only (fast, for a first look at wiring)")
    return p.parse_args()


def load_pharm(path, score_col, direction, ligand_ids):
    df = pd.read_csv(path)
    if "ligand_id" not in df.columns:
        sys.exit(f"Error: {path} has no ligand_id column (has {list(df.columns)})")
    hits = set(df["ligand_id"].astype(str))
    unknown = hits - set(ligand_ids)
    is_hit = np.array([lid in hits for lid in ligand_ids])
    rank_score = None
    if score_col:
        if score_col not in df.columns:
            sys.exit(f"Error: {path} has no column {score_col!r}")
        by_id = dict(zip(df["ligand_id"].astype(str), df[score_col].astype(float)))
        raw = np.array([by_id.get(lid, np.nan) for lid in ligand_ids])
        oriented = enrich.to_higher_is_better(raw, direction)
        finite = oriented[np.isfinite(oriented)]
        floor = (finite.min() - 1.0) if finite.size else 0.0
        oriented[~np.isfinite(oriented)] = floor
        rank_score = oriented
    return is_hit, rank_score, unknown


def main():
    args = parse_args()
    if not args.scores.is_file():
        sys.exit(f"Error: not found: {args.scores}")

    df = pd.read_csv(args.scores)
    for col in ("ligand_id", "label"):
        if col not in df.columns:
            sys.exit(f"Error: {args.scores} has no {col} column")
    df["ligand_id"] = df["ligand_id"].astype(str)

    methods = [c for c in DIRECTIONS if c in df.columns]
    if not methods:
        sys.exit(f"Error: none of {list(DIRECTIONS)} in {args.scores}")

    if args.failed == "drop":
        before = len(df)
        df = df[df[methods].notna().all(axis=1)].reset_index(drop=True)
        print(f"--failed drop: removed {before - len(df)} ligands with a "
              f"missing score ({len(df)} left)")

    labels = df["label"].to_numpy().astype(int)
    n, n_act = len(df), int(labels.sum())
    if n_act < 10:
        print(f"WARNING: only {n_act} actives. Every CI below will be very wide.",
              file=sys.stderr)

    print(f"scores:  {args.scores}")
    print(f"ligands: {n}  ({n_act} actives, {n - n_act} inactives, "
          f"baseline hit rate {100 * n_act / n:.3f}%)")
    print(f"methods: {', '.join(methods)}")
    print(f"CIs:     {'off' if args.no_ci else f'{args.n_boot} bootstrap replicates, seed {args.seed}'}",
          flush=True)

    # --- build the oriented score vector for each method -------------------
    ranked = {}
    for m in methods:
        raw = df[m].to_numpy(dtype=float)
        s = enrich.to_higher_is_better(raw, DIRECTIONS[m])
        n_missing = int((~np.isfinite(s)).sum())
        if n_missing:
            finite = s[np.isfinite(s)]
            floor = (finite.min() - 1.0) if finite.size else 0.0
            s = np.where(np.isfinite(s), s, floor)
            print(f"  {m}: {n_missing} missing -> ranked last")
        ranked[m] = s

    binary_rows = []
    if args.pharm:
        is_hit, pharm_rank, unknown = load_pharm(
            args.pharm, args.pharm_score_col, args.pharm_score_direction,
            df["ligand_id"].tolist())
        if unknown:
            print(f"WARNING: {len(unknown)} ids in {args.pharm.name} are not in the "
                  f"scores table, e.g. {sorted(unknown)[:3]}", file=sys.stderr)
        binary_rows.append(("pharm", enrich.binary_screen_metrics(is_hit, labels)))
        if pharm_rank is not None:
            ranked["pharm"] = pharm_rank
        for m in methods:
            ranked[f"pharm+{m}"] = enrich.prefilter_rank(is_hit, ranked[m])

    # --- metrics ------------------------------------------------------------
    metric_fns = {"auc": enrich.auc, "bedroc": enrich.bedroc}
    for frac in enrich.EF_FRACTIONS:
        metric_fns[f"ef{frac * 100:g}"] = (
            lambda s, l, f=frac: enrich.ef(s, l, f))

    rows = []
    for name, s in ranked.items():
        row = {"method": name, "n": n, "n_actives": n_act}
        for mname, fn in metric_fns.items():
            if args.no_ci:
                row[mname] = fn(s, labels)
                row[f"{mname}_lo"] = row[f"{mname}_hi"] = np.nan
            else:
                pt, lo, hi, _ = enrich.bootstrap_ci(
                    fn, s, labels, n_boot=args.n_boot, seed=args.seed)
                row[mname], row[f"{mname}_lo"], row[f"{mname}_hi"] = pt, lo, hi
        for frac in enrich.EF_FRACTIONS:
            row[f"ef{frac * 100:g}_max"] = enrich.ef_max(labels, frac)
            row[f"ties_at_{frac * 100:g}pct_cut"] = enrich.count_boundary_ties(
                s, int(np.ceil(frac * n)))
        rows.append(row)
        print(f"  done: {name}", flush=True)

    metrics = pd.DataFrame(rows)
    out_metrics = args.output.with_name(args.output.name + "_metrics.csv")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(out_metrics, index=False)

    # --- paired deltas vs the baseline -------------------------------------
    deltas = pd.DataFrame()
    if args.baseline in ranked and not args.no_ci:
        drows = []
        base = ranked[args.baseline]
        for name, s in ranked.items():
            if name == args.baseline:
                continue
            drow = {"method": name, "vs": args.baseline}
            for mname, fn in metric_fns.items():
                pt, lo, hi, _ = enrich.bootstrap_delta_ci(
                    fn, s, base, labels, n_boot=args.n_boot, seed=args.seed)
                drow[f"d_{mname}"] = pt
                drow[f"d_{mname}_lo"], drow[f"d_{mname}_hi"] = lo, hi
            drows.append(drow)
            print(f"  delta done: {name} vs {args.baseline}", flush=True)
        deltas = pd.DataFrame(drows)
        deltas.to_csv(args.output.with_name(args.output.name + "_deltas.csv"),
                      index=False)
    elif args.baseline not in ranked:
        print(f"WARNING: baseline {args.baseline!r} not among methods; "
              f"skipping paired deltas.", file=sys.stderr)

    # --- readable summary ---------------------------------------------------
    lines = [f"scores:  {args.scores}",
             f"ligands: {n} ({n_act} actives, {n - n_act} inactives)",
             f"failed-score policy: {args.failed}",
             f"bootstrap: {'none' if args.no_ci else args.n_boot} "
             f"(seed {args.seed}), 95% percentile intervals",
             ""]
    hdr = f"{'method':<20}" + "".join(
        f"{m:>26}" for m in ["auc", "ef1", "ef5", "bedroc"])
    lines += [hdr, "-" * len(hdr)]
    for _, r in metrics.iterrows():
        cells = ""
        for m in ["auc", "ef1", "ef5", "bedroc"]:
            if np.isnan(r[m]):
                cells += f"{'-':>26}"
            elif np.isnan(r[f'{m}_lo']):
                cells += f"{r[m]:.3f}".rjust(26)
            else:
                cells += f"{r[m]:.3f} [{r[f'{m}_lo']:.3f},{r[f'{m}_hi']:.3f}]".rjust(26)
        lines.append(f"{r['method']:<20}{cells}")
    lines.append("")
    lines.append(f"EF ceilings at this active ratio: " + ", ".join(
        f"EF{f * 100:g}%_max={enrich.ef_max(labels, f):.1f}"
        for f in enrich.EF_FRACTIONS))

    for name, bm in binary_rows:
        lines += ["", f"{name} as an unranked set:"]
        for k, v in bm.items():
            lines.append(f"  {k:<20} {v if isinstance(v, int) else f'{v:.4f}'}")

    if not deltas.empty:
        lines += ["", f"paired differences vs {args.baseline} "
                      f"(CI excluding 0 = a real difference on these ligands):"]
        lines.append(f"  BEDROC alpha={enrich.BEDROC_ALPHA:g} is the "
                     f"pre-registered headline, so it is printed first.")
        for _, r in deltas.iterrows():
            lines.append(f"  {r['method']:<18} "
                         f"dBEDROC {r['d_bedroc']:+.3f} "
                         f"[{r['d_bedroc_lo']:+.3f},{r['d_bedroc_hi']:+.3f}]   "
                         f"dAUC {r['d_auc']:+.3f} "
                         f"[{r['d_auc_lo']:+.3f},{r['d_auc_hi']:+.3f}]")
            lines.append(f"  {'':<18} "
                         f"dEF1%   {r['d_ef1']:+.2f} "
                         f"[{r['d_ef1_lo']:+.2f},{r['d_ef1_hi']:+.2f}]   "
                         f"dEF5%   {r['d_ef5']:+.2f} "
                         f"[{r['d_ef5_lo']:+.2f},{r['d_ef5_hi']:+.2f}]")

    summary = "\n".join(lines)
    args.output.with_name(args.output.name + "_summary.txt").write_text(summary + "\n")
    print()
    print(summary)
    print(f"\nmetrics -> {out_metrics}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

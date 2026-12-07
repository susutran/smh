#!/usr/bin/env python3
"""
Stage 8: which actives does each method rank badly, and what do they have in
common? A regression, not bins.

    src/8rankmodel.py out/scores_ESR1_ant.csv --target ESR1_ant \
        --pharm out/pharm_hits_ESR1_ant.csv \
        -o out/rank_ESR1_ant

Replaces the property-feature bins that used to be in stage 7 (susu,
2026-12-06). Binning split ~102 actives three ways, dropped any bin under 20,
and could only see a step where the real question is a trend. This uses every
active at once.

How it works
------------
For each method, every active gets u_i, the fraction of inactives it
outranks, ties at 0.5. By the Mann-Whitney identity mean(u) is exactly the
AUC, so u is a decomposition of the metric the project already reports --
"this active contributed this much of the AUC". We then regress u on the
ligand's chemical features across all actives.

A coefficient is therefore read in AUC units: "+1 SD of cLogP moves this
active's AUC contribution by -0.04" means the method systematically ranks
greasier actives below less greasy ones. Zero means the method's success does
not depend on that feature, which for a property-matched benchmark is the
expected and boring answer.

Two fits per method, both reported:
  univariate  one feature at a time. Easy to read, and confounded -- heavy
              atom count, cLogP and TPSA move together.
  joint       all features at once. Deconfounded, and harder to read when the
              features are collinear; the condition number is printed so you
              know when to distrust it.

CIs are bootstrap over the actives (the regression's unit of observation).
No p-values: same reasoning as stage 7, and a coefficient whose interval
excludes zero is the claim.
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
DEFAULT_QUERY = "Donor,Acceptor,Aromatic,Hydrophobe"


def parse_args():
    p = argparse.ArgumentParser(
        description="Regress per-active AUC contribution on ligand features.")
    p.add_argument("scores", type=Path, help="scores CSV from 5collect.py")
    p.add_argument("-o", "--output", type=Path, required=True, help="Output stem")
    p.add_argument("--target", default=None,
                   help="Target key for the pre-registered recognition motifs")
    p.add_argument("--smiles", type=Path, default=None,
                   help="Any id/SMILES table, if the scores table has no "
                        "smiles column. Delimiter and column names are sniffed. "
                        "Auto-discovered from data/litpcba/prepared/<TARGET>/ "
                        "when --target is given.")
    p.add_argument("--pharm", type=Path, default=None,
                   help="Pharmacophore hits CSV; adds pharm and prefilter+dock")
    p.add_argument("--pharm-score-col", default=None)
    p.add_argument("--pharm-score-direction", default="lower",
                   choices=["higher", "lower"])
    p.add_argument("--pharm-query", default=DEFAULT_QUERY)
    p.add_argument("--methods", default=None)
    p.add_argument("--n-boot", type=int, default=2000)
    p.add_argument("--seed", type=int, default=enrich.SEED)
    return p.parse_args()


# ------------------------------------------------------------------ design

def design_matrix(smiles, labels, target, query):
    """-> (X, names, notes) for the ACTIVES only, standardised, no intercept.

    Columns: the pre-registered scalar features, the count of query
    pharmacophore families a ligand can present, and one dummy per target
    motif bin (the largest bin is the reference level and is dropped).
    """
    notes = []
    idx_a = np.flatnonzero(np.asarray(labels) == 1)
    scalars, bad = features.compute_scalars(smiles)
    if bad:
        notes.append(f"{len(bad)} SMILES unparseable")

    cols, names = [], []
    for name in features.SCALARS:
        cols.append(scalars[name][idx_a])
        names.append(name)

    sat = features.pharm_satisfaction(smiles, query)
    cols.append(sat[idx_a])
    names.append(f"pharm_features_of_{len(query)}")

    if target:
        tags, known = features.motif_bins(smiles, target)
        if not known:
            notes.append(f"no pre-registered motifs for {target!r}; "
                         f"target_motif left out of the model")
        else:
            tags_a = tags[idx_a]
            present = pd.Series([t for t in tags_a]).value_counts()
            present = present[present >= 5]
            if len(present) < 2:
                notes.append("fewer than 2 motif bins with >= 5 actives; "
                             "target_motif left out of the model")
            else:
                ref = present.index[0]
                notes.append(f"target_motif reference level: {ref} "
                             f"({int(present.iloc[0])} actives)")
                for tag in present.index[1:]:
                    cols.append(np.array([1.0 if t == tag else 0.0
                                          for t in tags_a]))
                    names.append(f"motif[{tag}]")
    else:
        notes.append("--target not given; target_motif left out of the model")

    X = np.column_stack(cols).astype(float)

    # Standardise so coefficients are per 1 SD and comparable. A constant
    # column (every active identical) carries no information and is dropped
    # rather than producing a division by zero and a meaningless coefficient.
    keep, dropped = [], []
    for j, nm in enumerate(names):
        col = X[:, j]
        sd = np.nanstd(col)
        if not np.isfinite(sd) or sd == 0:
            dropped.append(nm)
            continue
        keep.append(j)
    if dropped:
        notes.append(f"constant across actives, dropped: {', '.join(dropped)}")
    X, names = X[:, keep], [names[j] for j in keep]

    # Mean-impute the few unparseable rows so one bad SMILES does not delete
    # an active from every fit.
    for j in range(X.shape[1]):
        col = X[:, j]
        if np.isnan(col).any():
            col[np.isnan(col)] = np.nanmean(col)
    X = (X - X.mean(axis=0)) / X.std(axis=0)
    return X, names, notes, idx_a


def ols(X, y):
    """Least squares with an intercept. Returns (coefs_without_intercept, r2)."""
    A = np.column_stack([np.ones(X.shape[0]), X])
    beta, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ beta
    ss_tot = ((y - y.mean()) ** 2).sum()
    r2 = 1 - (resid ** 2).sum() / ss_tot if ss_tot > 0 else np.nan
    return beta[1:], r2


def boot_ci(fit, X, y, n_boot, seed, alpha=0.05):
    """Bootstrap over actives. fit(X, y) -> vector. Returns (point, lo, hi)."""
    point = fit(X, y)
    rng = np.random.default_rng(seed)
    n = y.size
    vals = np.empty((n_boot, point.size))
    for b in range(n_boot):
        pick = rng.integers(0, n, n)
        try:
            vals[b] = fit(X[pick], y[pick])
        except np.linalg.LinAlgError:
            vals[b] = np.nan
    lo = np.nanpercentile(vals, 100 * alpha / 2, axis=0)
    hi = np.nanpercentile(vals, 100 * (1 - alpha / 2), axis=0)
    return point, lo, hi


def build_rankings(df, args):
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
        if args.pharm_score_col:
            by_id = dict(zip(ph["ligand_id"].astype(str),
                             ph[args.pharm_score_col].astype(float)))
            raw = np.array([by_id.get(i, np.nan) for i in ids])
            s = enrich.to_higher_is_better(raw, args.pharm_score_direction)
            finite = s[np.isfinite(s)]
            floor = (finite.min() - 1.0) if finite.size else 0.0
            ranked["pharm"] = np.where(np.isfinite(s), s, floor)
        else:
            ranked["pharm"] = is_hit.astype(float)
        for m in methods:
            ranked[f"pharm+{m}"] = enrich.prefilter_rank(is_hit, ranked[m])
    return ranked


def main():
    args = parse_args()
    if not args.scores.is_file():
        sys.exit(f"Error: not found: {args.scores}")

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
    n_act = int(labels.sum())
    query = [f.strip() for f in args.pharm_query.split(",") if f.strip()]
    ranked = build_rankings(df, args)

    print(f"scores:  {args.scores}")
    print(f"actives: {n_act} (the regression's sample size)")
    print(f"methods: {', '.join(ranked)}")
    print("building design matrix...", flush=True)
    try:
        X, names, notes, idx_a = design_matrix(df["smiles"].tolist(), labels,
                                               args.target, query)
    except ValueError as exc:
        sys.exit(f"Error: {exc}")

    A = np.column_stack([np.ones(X.shape[0]), X])
    rank = int(np.linalg.matrix_rank(A))
    joint_ok = rank == A.shape[1]
    cond = float(np.linalg.cond(A)) if joint_ok else float("inf")
    print(f"features: {len(names)}  ({', '.join(names)})")
    print(f"design rank: {rank} of {A.shape[1]} columns")
    if joint_ok:
        print(f"condition number: {cond:.1f}", flush=True)
    else:
        # Rank-deficient means some feature is an exact linear combination of
        # the others, so the joint coefficients are not identified at all.
        # Reporting numbers for them would be reporting an arbitrary choice
        # the solver made, so the joint column is left empty instead.
        notes.append(f"design matrix is rank-deficient ({rank} of "
                     f"{A.shape[1]} columns): some features are exact linear "
                     f"combinations of others, so the joint fit is not "
                     f"identified and is not reported. Univariate only.")
        print("WARNING: rank-deficient design; joint fit not identified.",
              file=sys.stderr)
    if joint_ok and n_act < 10 * len(names):
        notes.append(f"{n_act} actives for {len(names)} features: the joint fit "
                     f"is thin, prefer the univariate column")
    if joint_ok and cond > 30:
        notes.append(f"condition number {cond:.0f}: the features are collinear, "
                     f"so joint coefficients trade off against each other")

    rows = []
    for method, s in ranked.items():
        u, idx = enrich.active_auc_contributions(s, labels)
        assert np.array_equal(idx, idx_a)
        auc_check = float(np.mean(u))

        if joint_ok:
            b_joint, lo_j, hi_j = boot_ci(lambda M, y: ols(M, y)[0], X, u,
                                          args.n_boot, args.seed)
            _, r2_joint = ols(X, u)
        else:
            nan = np.full(len(names), np.nan)
            b_joint, lo_j, hi_j, r2_joint = nan, nan, nan, np.nan

        for j, nm in enumerate(names):
            Xi = X[:, [j]]
            b_uni, lo_u, hi_u = boot_ci(lambda M, y: ols(M, y)[0], Xi, u,
                                        args.n_boot, args.seed)
            _, r2_uni = ols(Xi, u)
            rows.append({
                "method": method, "feature": nm, "n_actives": u.size,
                "auc": auc_check, "mean_u": auc_check,
                "uni_coef": float(b_uni[0]), "uni_lo": float(lo_u[0]),
                "uni_hi": float(hi_u[0]), "uni_r2": r2_uni,
                "joint_coef": float(b_joint[j]), "joint_lo": float(lo_j[j]),
                "joint_hi": float(hi_j[j]), "joint_r2": r2_joint,
            })
        print(f"  done: {method}  (AUC {auc_check:.3f}, joint R2 "
              f"{r2_joint:.3f})" if joint_ok else
              f"  done: {method}  (AUC {auc_check:.3f})", flush=True)

    out = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out_csv = args.output.with_name(args.output.name + "_coefs.csv")
    out.to_csv(out_csv, index=False)
    args.output.with_name(args.output.name + "_model.json").write_text(
        json.dumps({"features": names, "condition_number": cond,
                    "design_rank": rank, "joint_identified": joint_ok,
                    "n_actives": n_act, "pharm_query": query,
                    "target": args.target, "n_boot": args.n_boot,
                    "seed": args.seed, "notes": notes}, indent=2) + "\n")

    lines = [f"scores:  {args.scores}",
             f"target:  {args.target or '(none given)'}",
             f"actives: {n_act}",
             f"bootstrap: {args.n_boot} over actives (seed {args.seed})",
             "",
             "Coefficients are in AUC units per 1 SD of the feature, because",
             "mean(u) == AUC exactly. An interval excluding 0 is the claim.",
             "A property-matched benchmark should mostly give ~0 here.",
             ""]
    for method in out["method"].unique():
        sub = out[out["method"] == method]
        r2 = sub["joint_r2"].iloc[0]
        head = (f"--- {method}  (AUC {sub['auc'].iloc[0]:.3f}, joint R2 "
                f"{r2:.3f}) ---" if np.isfinite(r2) else
                f"--- {method}  (AUC {sub['auc'].iloc[0]:.3f}) ---")
        lines += [head,
                  f"{'feature':<32}{'univariate':>26}{'joint':>26}"]
        for _, r in sub.iterrows():
            star = "*" if (r["uni_lo"] > 0) or (r["uni_hi"] < 0) else " "
            lines.append(
                f"{r['feature'][:31]:<32}"
                + f"{r['uni_coef']:+.3f} [{r['uni_lo']:+.3f},{r['uni_hi']:+.3f}]{star}".rjust(26)
                + ("not identified".rjust(26) if np.isnan(r["joint_coef"]) else
                   f"{r['joint_coef']:+.3f} [{r['joint_lo']:+.3f},{r['joint_hi']:+.3f}]".rjust(26)))
        lines.append("")
    lines.append("* univariate interval excludes zero")
    if notes:
        lines += ["", "notes:"] + [f"  - {n}" for n in notes]

    summary = "\n".join(lines)
    args.output.with_name(args.output.name + "_summary.txt").write_text(
        summary + "\n")
    print()
    print(summary)
    print(f"\ncoefs -> {out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

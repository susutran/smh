#!/usr/bin/env python3
"""
Stage 5: collect GNINA output into one tidy scores table.

GNINA writes one SDF record per pose, with the scores as SD properties. This
reduces that to one row per ligand per score, attaches activity labels, and
writes the single CSV that every downstream evaluation step reads.

    src/5collect.py out/dock_ESR1_ant_*.sdf \
        --labels data/litpcba/prepared/ESR1_ant/labels.csv \
        --target ESR1_ant \
        -o out/scores_ESR1_ant.csv

`--labels` is the normal path: litpcba.py prepare already writes a tab-
delimited labels table (`sid SMILES label`) with the subsampling recorded in
manifest.json beside it, so the labels come from one file whose provenance is
pinned. `--actives`/`--inactives` take two plain id/SMILES files instead, for
anything not produced by that step.

Output columns:
    ligand_id, target, label, n_poses, vina, cnnscore, cnnaffinity, cnn_vs
    (plus `smiles` when the label files carry it)

The property names below are confirmed against a real gnina v1.3.1 run on the
cluster (2026-12-06): minimizedAffinity, CNNscore, CNNaffinity, CNN_VS, all
four present on every pose. --list-props and --prop-map remain for a different
gnina build.

minimizedAffinity is a Vina-style energy after local minimization and is
UNBOUNDED IN BOTH DIRECTIONS: a clashing or badly placed pose nets out
repulsive and scores positive (+11 to +33 was seen in the ESR1_ant redock, on
the poses at 3.6-11.1 A RMSD). Lower is better, and nothing in the evaluation
code may assume a negative-only range -- orientation is a plain negation in
enrich.to_higher_is_better, never a flip within an assumed interval.

Per-ligand aggregation is the best pose PER SCORE, taken independently. Do not
"simplify" this to pose 1: gnina orders poses by CNNscore, so the first pose is
routinely not the best Vina pose.

Ligands that appear in the label files but in no SDF are kept with NaN scores
and counted. They are NOT dropped: a ligand that failed to dock is a failure
of the method, and silently removing it inflates every enrichment metric.
How they are treated at evaluation time is 6evaluate.py's --failed policy.
"""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

# score property -> (output column, better direction)
DEFAULT_PROPS = {
    "minimizedAffinity": ("vina", "lower"),
    "CNNscore": ("cnnscore", "higher"),
    "CNNaffinity": ("cnnaffinity", "higher"),
    "CNN_VS": ("cnn_vs", "higher"),
}


def parse_args():
    p = argparse.ArgumentParser(description="GNINA SDF -> tidy scores CSV.")
    p.add_argument("sdf", type=Path, nargs="+", help="Docked SDF chunk(s)")
    p.add_argument("--labels", type=Path, default=None,
                   help="Labels table with id/SMILES/label columns, e.g. "
                        "data/litpcba/prepared/<TARGET>/labels.csv")
    p.add_argument("--actives", type=Path, default=None,
                   help="Active ligand ids (SMILES file or one id per line)")
    p.add_argument("--inactives", type=Path, default=None,
                   help="Inactive ligand ids, same format")
    p.add_argument("--label-id-col", default=None,
                   help="Override the id column name in --labels")
    p.add_argument("--label-smiles-col", default=None)
    p.add_argument("--label-col", default=None)
    p.add_argument("--target", required=True, help="Target label, e.g. ESR1_ant")
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--prop-map", type=Path, default=None,
                   help='JSON: {"SDProp": ["column", "higher|lower"], ...}')
    p.add_argument("--list-props", action="store_true",
                   help="Print the SD properties on the first record and exit")
    p.add_argument("--both-class", default="drop",
                   choices=["drop", "active", "inactive", "keep"],
                   help="What to do with a structure that appears in BOTH "
                        "classes (default: drop). See PREREG.md.")
    p.add_argument("--id-prop", default="_Name",
                   help="SD property holding the ligand id (default: _Name)")
    return p.parse_args()


ID_ALIASES = ("sid", "ligand_id", "zincid", "id", "name", "cid")
SMILES_ALIASES = ("smiles", "canonical_smiles")
LABEL_ALIASES = ("label", "active", "is_active", "y")


def read_labels(path, id_col=None, smiles_col=None, label_col=None):
    """Read a labels table -> ({id: 0/1}, {id: smiles}).

    Delimiter and column names are sniffed; pass the --label-*-col overrides
    if the sniff guesses wrong. Labels are coerced to 0/1 and anything else
    is an error, not a silent 0 -- a stray "NA" turning into "inactive" would
    quietly change every metric.
    """
    with open(path) as fh:
        first = fh.readline()
    delim = "\t" if "\t" in first else ("," if "," in first else None)
    header = [h.strip() for h in (first.split(delim) if delim else first.split())]
    low = [h.lower() for h in header]

    def pick(override, aliases, what):
        if override:
            if override not in header:
                sys.exit(f"Error: {path} has no column {override!r} (has {header})")
            return header.index(override)
        for a in aliases:
            if a in low:
                return low.index(a)
        sys.exit(f"Error: cannot find the {what} column in {path}: {header}")

    i_id = pick(id_col, ID_ALIASES, "id")
    i_lab = pick(label_col, LABEL_ALIASES, "label")
    i_smi = None
    if smiles_col or any(a in low for a in SMILES_ALIASES):
        i_smi = pick(smiles_col, SMILES_ALIASES, "smiles")

    labels, smiles = {}, {}
    with open(path) as fh:
        fh.readline()
        for lineno, line in enumerate(fh, start=2):
            line = line.rstrip("\n")
            if not line.strip():
                continue
            parts = [p.strip() for p in (line.split(delim) if delim else line.split())]
            if len(parts) <= max(i_id, i_lab):
                continue
            raw = parts[i_lab].lower()
            if raw in ("1", "1.0", "true", "active", "yes"):
                lab = 1
            elif raw in ("0", "0.0", "false", "inactive", "no"):
                lab = 0
            else:
                sys.exit(f"Error: {path}:{lineno}: unreadable label {parts[i_lab]!r}")
            labels[parts[i_id]] = lab
            if i_smi is not None and len(parts) > i_smi:
                smiles[parts[i_id]] = parts[i_smi]
    return labels, smiles


def read_ids(path):
    """Read ligand ids (+ smiles when present) from a .smi/.txt/.csv file."""
    ids, smiles = [], {}
    with open(path) as fh:
        first = fh.readline()
        fh.seek(0)
        delim = "," if path.suffix == ".csv" else ("\t" if "\t" in first else None)
        header_skipped = False
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split(delim) if delim else line.split()
            if not header_skipped:
                header_skipped = True
                low = [p.lower() for p in parts]
                if any(a in low for a in ID_ALIASES + SMILES_ALIASES):
                    continue            # it was a header
            if len(parts) == 1:
                ids.append(parts[0])
            else:
                # LIT-PCBA ships "<smiles> <id>"; a .smi can also be "<id> <smiles>".
                a, b = parts[0], parts[1]
                if Chem.MolFromSmiles(a) is not None and Chem.MolFromSmiles(b) is None:
                    ids.append(b)
                    smiles[b] = a
                else:
                    ids.append(a)
                    smiles[a] = b
    return ids, smiles


def main():
    args = parse_args()
    props = dict(DEFAULT_PROPS)
    if args.prop_map:
        props = {k: tuple(v) for k, v in json.loads(args.prop_map.read_text()).items()}

    if not args.labels and not (args.actives and args.inactives):
        sys.exit("Error: give either --labels, or both --actives and --inactives")
    if args.labels and (args.actives or args.inactives):
        sys.exit("Error: --labels and --actives/--inactives are alternatives")

    missing = [f for f in args.sdf if not f.is_file()]
    if missing:
        sys.exit(f"Error: not found: {missing}")
    for f in (args.labels, args.actives, args.inactives):
        if f is not None and not f.is_file():
            sys.exit(f"Error: not found: {f}")

    if args.list_props:
        for mol in Chem.SDMolSupplier(str(args.sdf[0]), sanitize=False):
            if mol is None:
                continue
            print(f"_Name = {mol.GetProp('_Name') if mol.HasProp('_Name') else ''}")
            for k in mol.GetPropNames():
                print(f"{k} = {mol.GetProp(k)}")
            return 0
        sys.exit("Error: no readable records.")

    if args.labels:
        labels, smiles = read_labels(args.labels, args.label_id_col,
                                     args.label_smiles_col, args.label_col)
        n_a = sum(labels.values())
        print(f"labels: {args.labels} -> {n_a} actives, {len(labels) - n_a} "
              f"inactives", flush=True)
    else:
        act_ids, act_smi = read_ids(args.actives)
        inact_ids, inact_smi = read_ids(args.inactives)
        labels = {i: 1 for i in act_ids}
        overlap = set(act_ids) & set(inact_ids)
        if overlap:
            print(f"WARNING: {len(overlap)} ids are in BOTH label files; "
                  f"treating them as active. Example: {sorted(overlap)[:3]}",
                  file=sys.stderr)
        for i in inact_ids:
            labels.setdefault(i, 0)
        smiles = {**inact_smi, **act_smi}
        print(f"labels: {len(act_ids)} actives, {len(inact_ids)} inactives "
              f"({len(labels)} unique ids)", flush=True)
    if not labels:
        sys.exit("Error: no labels read.")

    best = {}       # id -> {col: best value}
    n_poses = {}
    unlabeled, unparsed = set(), 0

    for path in args.sdf:
        for mol in Chem.SDMolSupplier(str(path), sanitize=False):
            if mol is None:
                unparsed += 1
                continue
            if args.id_prop == "_Name":
                lid = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
            else:
                lid = mol.GetProp(args.id_prop) if mol.HasProp(args.id_prop) else ""
            lid = lid.strip()
            if not lid:
                unparsed += 1
                continue
            if lid not in labels:
                unlabeled.add(lid)
                continue
            n_poses[lid] = n_poses.get(lid, 0) + 1
            row = best.setdefault(lid, {})
            for prop, (col, direction) in props.items():
                if not mol.HasProp(prop):
                    continue
                try:
                    val = float(mol.GetProp(prop))
                except ValueError:
                    continue
                cur = row.get(col)
                if cur is None:
                    row[col] = val
                elif direction == "lower":
                    row[col] = min(cur, val)
                else:
                    row[col] = max(cur, val)
        print(f"  read {path.name}: {len(best)} ligands so far", flush=True)

    cols = [c for c, _ in props.values()]
    records = []
    for lid, lab in labels.items():
        row = {"ligand_id": lid, "target": args.target, "label": lab,
               "n_poses": n_poses.get(lid, 0)}
        row.update({c: best.get(lid, {}).get(c, float("nan")) for c in cols})
        if lid in smiles:
            row["smiles"] = smiles[lid]
        records.append(row)

    df = pd.DataFrame(records)

    # Structures carrying both labels. In LIT-PCBA the same compound can come
    # out of different assay records with opposite outcomes; the label is
    # contradictory, not informative. Keeping it as active rewards a method for
    # ranking it high and keeping it as inactive punishes the same behaviour,
    # so either choice injects an arbitrary direction into every metric. With
    # ~88 unique ESR1_ant actives, 8 such structures are ~9% of the actives,
    # which is more than enough to move EF at a 1% cut. Dropping them is the
    # only option that does not pick a direction. The rule is pre-registered
    # and applied before any score is read.
    if "smiles" in df.columns and args.both_class != "keep":
        canon_all = []
        for smi in df["smiles"]:
            mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
            canon_all.append(Chem.MolToSmiles(mol) if mol is not None else None)
        df["_c"] = canon_all
        act_c = set(df.loc[df["label"] == 1, "_c"].dropna())
        ina_c = set(df.loc[df["label"] == 0, "_c"].dropna())
        both = act_c & ina_c
        if both:
            hit = df["_c"].isin(both)
            ids = sorted(df.loc[hit, "ligand_id"])
            print(f"\n{len(both)} structures carry BOTH labels "
                  f"({int(hit.sum())} rows). Policy: --both-class "
                  f"{args.both_class}", file=sys.stderr)
            dropped_path = args.output.with_name(
                args.output.stem + ".both_class.txt")
            dropped_path.parent.mkdir(parents=True, exist_ok=True)
            dropped_path.write_text("\n".join(ids) + "\n")
            print(f"  ids written to {dropped_path}", file=sys.stderr)
            if args.both_class == "drop":
                df = df[~hit]
            elif args.both_class == "active":
                df.loc[hit, "label"] = 1
                df = df.drop_duplicates(subset=["_c", "label"])
            elif args.both_class == "inactive":
                df.loc[hit, "label"] = 0
                df = df.drop_duplicates(subset=["_c", "label"])
            print(f"  {len(df)} ligands remain "
                  f"({int((df['label'] == 1).sum())} actives)", file=sys.stderr)
        df = df.drop(columns=["_c"])

    # Duplicate structures should have been collapsed upstream by
    # litpcba.py prepare. If any survived, say so loudly: duplicate actives are
    # perfectly correlated and inflate EF at small cuts, which is exactly the
    # redundancy arXiv 2507.21404 is about.
    if "smiles" in df.columns:
        canon = []
        for smi in df["smiles"]:
            mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
            canon.append(Chem.MolToSmiles(mol) if mol is not None else None)
        df["_canon"] = canon
        for cls, name in ((1, "actives"), (0, "inactives")):
            sub = df[(df["label"] == cls) & df["_canon"].notna()]
            dup = sub["_canon"].duplicated(keep=False)
            n_dup_rows = int(dup.sum())
            if n_dup_rows:
                n_groups = sub.loc[dup, "_canon"].nunique()
                print(f"\nWARNING: {n_dup_rows} {name} share {n_groups} distinct "
                      f"structures (duplicate canonical SMILES). These should "
                      f"have been collapsed by litpcba.py prepare; duplicates "
                      f"are perfectly correlated and distort enrichment at "
                      f"small cuts. Example: "
                      f"{sub.loc[dup, 'ligand_id'].head(3).tolist()}",
                      file=sys.stderr)
        df = df.drop(columns=["_canon"])

    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)

    # Ligands that are in the label table but in no SDF. Always reported, and
    # always written out: a screen that covered only part of the library
    # otherwise produces a clean-looking scores.csv, and an active that never
    # docked has to appear in the write-up as a stated exclusion rather than
    # being absorbed into the denominator.
    missing = df[df["n_poses"] == 0]
    if len(missing):
        miss_path = args.output.with_name(args.output.stem + ".no_pose.tsv")
        miss_path.parent.mkdir(parents=True, exist_ok=True)
        miss_path.write_text(
            "ligand_id\tlabel\n" + "".join(
                f"{r.ligand_id}\t{r.label}\n"
                for r in missing.itertuples()))
        n_act_missing = int((missing["label"] == 1).sum())
        print(f"\nWARNING: {len(missing)} of {len(df)} labelled ligands have no "
              f"pose in any input SDF ({n_act_missing} of them active). "
              f"Ids written to {miss_path}. With --failed worst they stay in "
              f"the denominator and rank last; list them as exclusions in the "
              f"write-up.", file=sys.stderr)
        if n_act_missing:
            n_act_total = int((df["label"] == 1).sum())
            print(f"         each undocked active is 1 of {n_act_total}, so it "
                  f"also removes one scaffold cluster from every method's "
                  f"reach.", file=sys.stderr)

    n_docked = int((df["n_poses"] > 0).sum())
    print(f"\nwrote {args.output}  ({len(df)} ligands)")
    print(f"  docked:     {n_docked}")
    print(f"  not docked: {len(df) - n_docked}")
    for cls, name in ((1, "actives"), (0, "inactives")):
        sub = df[df["label"] == cls]
        print(f"    {name:<10} {len(sub):>7}  docked {int((sub['n_poses'] > 0).sum()):>7}")
    if unparsed:
        print(f"  unreadable/unnamed records: {unparsed}")
    if unlabeled:
        print(f"\nWARNING: {len(unlabeled)} docked ids are in no label file, "
              f"e.g. {sorted(unlabeled)[:3]}. Id mismatch between the ligand "
              f"prep and the label files?", file=sys.stderr)
    if n_docked < 0.95 * len(df):
        print(f"\nWARNING: only {n_docked} of {len(df)} ligands ({100 * n_docked / len(df):.1f}%) "
              f"have a pose. This is the shape of a screen that covered part of "
              f"the library, or of an SDF that was still being written when it "
              f"was read. Do not read any enrichment number until it is "
              f"explained.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())

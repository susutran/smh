#!/usr/bin/env python3
"""
Pharmacophore stage, step P3: screen output -> the hits CSV 6evaluate.py reads.

6evaluate.py's `--pharm` expects a CSV with a `ligand_id` column and
optionally one score column to rank hits by. This writes exactly that, from
whichever screen was run:

    # pharmit: the SDF downloaded from the results sidebar
    src/pharm_hits.py --from pharmit out/pharm/ESR1_ant_hits.sdf \
        --target ESR1_ant --labels data/litpcba/prepared/ESR1_ant/labels.csv \
        -o out/pharm_hits_ESR1_ant.csv

    # align-it: the --scores file
    src/pharm_hits.py --from align-it out/pharm/ESR1_ant_scores.tab \
        --target ESR1_ant --labels data/litpcba/prepared/ESR1_ant/labels.csv \
        -o out/pharm_hits_ESR1_ant.csv

    # a bare list of ids, one per line (unranked set)
    src/pharm_hits.py --from ids out/pharm/hits.txt --target X -o hits.csv

Then:
    src/6evaluate.py out/scores_ESR1_ant.csv \
        --pharm out/pharm_hits_ESR1_ant.csv \
        --pharm-score-col rmsd --pharm-score-direction lower

One row per LIGAND, not per pose or conformer: a screen returns many
orientations of the same molecule and the molecule's score is its best one.
Dropping that to one row here keeps `6evaluate.py` from counting a ligand
several times.

What this will NOT do is invent a score. If the input has no usable score
column, the output has none, 6evaluate.py treats the screen as an unranked
set, and only recall / precision / EF_screen get reported. That is the honest
reading of a set, and PREREG.md item 4 is resolved by whichever of the two
happens here, not by a choice made afterwards.

The SD property carrying match quality is `rmsd`, or `sim` for a shape query
where higher is better. No longer a guess: it is read off the source bundled
in dkoes/pharmit:latest (PharmerQuery.cpp, outputMols). Both are detected
automatically; --rmsd-prop overrides, and --list-props prints what is
actually on the first record.

--rank-from-order is a last resort and is almost certainly wrong for a local
run: dbsearch writes its bulk SDF in database order, not sorted. It is valid
only for an SDF saved from the web UI with the sidebar sorted by RMSD.
"""

import argparse
import csv
import hashlib
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = "smh/pharm_hits/1"

# The SD property pharmit writes match quality into, and which way is better.
# Verified against the source bundled in dkoes/pharmit:latest
# (PharmerQuery.cpp outputMols: `const char* dataname = "rmsd"; if
# (params.isshape) dataname = "sim";`). A shape query scores by similarity,
# so `sim` is higher-is-better and `rmsd` is lower-is-better; getting that
# backwards would inverse the whole screen, which is why it is a table and
# not a flag.
PHARMIT_PROPS = {"rmsd": "lower", "sim": "higher"}

# align-it --scores is 11 tab-separated columns with no header.
ALIGNIT_COLS = [
    "ref_id", "ref_volume", "db_id", "db_volume", "overlap",
    "ref_exclusion_overlap", "corrected_overlap", "n_points",
    "TANIMOTO", "TVERSKY_REF", "TVERSKY_DB",
]
ALIGNIT_DEFAULT_SCORE = "TANIMOTO"


def parse_args():
    p = argparse.ArgumentParser(
        description="Pharmacophore screen output -> hits CSV for 6evaluate.py.")
    p.add_argument("hits", type=Path, help="Screen output file")
    p.add_argument("--from", dest="source", required=True,
                   choices=("pharmit", "align-it", "ids"),
                   help="Which screen produced it")
    p.add_argument("--target", required=True)
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--labels", type=Path, default=None,
                   help="labels.csv for the screening set. Strongly "
                        "recommended: it is the only check that ids round "
                        "tripped through the screen.")
    p.add_argument("--rmsd-prop", default=None,
                   help="pharmit: SD property holding the match quality. "
                        "Left off, `rmsd` and `sim` are detected on the "
                        "first record, which covers every pharmit output.")
    p.add_argument("--list-props", action="store_true",
                   help="pharmit: print the SD properties on the first "
                        "record and exit")
    p.add_argument("--rank-from-order", action="store_true",
                   help="pharmit: no RMSD property; use file order as the "
                        "ranking (only valid if the results were sorted "
                        "by RMSD before saving)")
    p.add_argument("--score-col", default=None,
                   help="align-it: score column (default: TANIMOTO)")
    p.add_argument("--id-regex", default=None,
                   help="Extract the ligand id from the record name, e.g. "
                        r"'^(\d+)' to strip a conformer suffix. The first "
                        "capture group is the id.")
    p.add_argument("--max-hits", type=int, default=None,
                   help="The hit cap used in the screen, recorded in the "
                        "manifest so a truncated list is never read as a "
                        "complete one")
    return p.parse_args()


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def read_label_ids(path):
    with open(path, newline="") as fh:
        sample = fh.readline()
    delim = "\t" if "\t" in sample else ("," if "," in sample else None)
    ids, n_act = set(), 0
    with open(path, newline="") as fh:
        reader = (csv.DictReader(fh, delimiter=delim) if delim
                  else csv.DictReader(fh, delimiter=" ", skipinitialspace=True))
        header = reader.fieldnames or []
        low = {h.lower(): h for h in header}
        id_col = next((low[a] for a in ("sid", "ligand_id", "id", "name", "cid")
                       if a in low), None)
        lab_col = next((low[a] for a in ("label", "active", "is_active", "y")
                        if a in low), None)
        if id_col is None:
            sys.exit(f"Error: no id column in {path} (has {header})")
        for row in reader:
            sid = (row.get(id_col) or "").strip()
            if not sid:
                continue
            ids.add(sid)
            if lab_col and (row.get(lab_col) or "").strip() in ("1", "1.0"):
                n_act += 1
    return ids, n_act


def apply_regex(name, pattern):
    if not pattern:
        return name
    m = re.search(pattern, name)
    if not m:
        return None
    return m.group(1) if m.groups() else m.group(0)


def read_pharmit(path, args):
    """pharmit hits SDF -> (rows, score_col, direction, n_records).

    rows is a list of (ligand_id, score_or_None) in file order.
    """
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")

    supplier = Chem.ForwardSDMolSupplier(str(path), sanitize=False,
                                         removeHs=False)
    rows, n_records, bad_name, no_prop = [], 0, 0, 0
    first_props = None
    prop = args.rmsd_prop
    direction = PHARMIT_PROPS.get(prop, "lower") if prop else None
    for mol in supplier:
        n_records += 1
        if mol is None:
            # A record RDKit cannot parse still carries a title we could read,
            # but not through this API. Count it so the total is honest.
            bad_name += 1
            continue
        if first_props is None:
            first_props = list(mol.GetPropNames())
            if args.list_props:
                print(f"{path.name}: SD properties on the first record:")
                for p in first_props:
                    print(f"  {p} = {mol.GetProp(p)!r}")
                sys.exit(0)
            if prop is None:
                for cand, cand_dir in PHARMIT_PROPS.items():
                    if cand in first_props:
                        prop, direction = cand, cand_dir
                        print(f"  detected score property {cand!r} "
                              f"({cand_dir} is better)")
                        break
        name = (mol.GetProp("_Name") if mol.HasProp("_Name") else "").strip()
        lid = apply_regex(name, args.id_regex) if name else None
        if not lid:
            bad_name += 1
            continue
        score = None
        if prop:
            if mol.HasProp(prop):
                try:
                    score = float(mol.GetProp(prop))
                except ValueError:
                    no_prop += 1
            else:
                no_prop += 1
        rows.append((lid, score))

    if args.list_props:
        sys.exit(f"Error: no parsable record in {path}")
    if bad_name:
        print(f"WARNING: {bad_name} record(s) had no usable name and were "
              "dropped")
    if prop and no_prop:
        sys.exit(f"Error: {no_prop} record(s) lack a numeric {prop!r}. "
                 f"Properties on the first record: {first_props}. "
                 "Re-run with --list-props.")

    if prop:
        return rows, prop, direction, n_records
    if args.rank_from_order:
        print("WARNING: ranking by file order. `pharmitserver -cmd dbsearch`"
              " writes its bulk SDF in DATABASE order, not sorted "
              "(PharmerQuery.cpp outputMols), so this is valid only for an "
              "SDF saved from the web UI with the sidebar sorted by RMSD. "
              "If the file came from dbsearch, stop and use the score "
              "property instead.")
        ranked = [(lid, float(i + 1)) for i, (lid, _) in enumerate(rows)]
        return ranked, "order_rank", "lower", n_records
    print(f"NOTE: no score property found (first record has: {first_props}).")
    return [(lid, None) for lid, _ in rows], None, None, n_records


def read_alignit(path, args):
    score_col = args.score_col or ALIGNIT_DEFAULT_SCORE
    if score_col not in ALIGNIT_COLS:
        sys.exit(f"Error: --score-col {score_col!r} is not one of "
                 f"{ALIGNIT_COLS}")
    i_id = ALIGNIT_COLS.index("db_id")
    i_sc = ALIGNIT_COLS.index(score_col)
    rows, n_records = [], 0
    with open(path) as fh:
        for lineno, line in enumerate(fh, start=1):
            line = line.rstrip("\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) == 1:
                parts = line.split()
            if len(parts) < len(ALIGNIT_COLS):
                # A header line, if the version in use writes one.
                if lineno == 1:
                    continue
                sys.exit(f"Error: {path}:{lineno}: expected "
                         f"{len(ALIGNIT_COLS)} columns, got {len(parts)}")
            n_records += 1
            lid = apply_regex(parts[i_id].strip(), args.id_regex)
            if not lid:
                continue
            try:
                rows.append((lid, float(parts[i_sc])))
            except ValueError:
                sys.exit(f"Error: {path}:{lineno}: {score_col} is not a "
                         f"number: {parts[i_sc]!r}")
    return rows, score_col.lower(), "higher", n_records


def read_ids(path, args):
    rows, n = [], 0
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            n += 1
            lid = apply_regex(s.split()[0], args.id_regex)
            if lid:
                rows.append((lid, None))
    return rows, None, None, n


def main():
    args = parse_args()
    if not args.hits.is_file():
        sys.exit(f"Error: not found: {args.hits}")

    if args.source == "pharmit":
        rows, score_col, direction, n_records = read_pharmit(args.hits, args)
    elif args.source == "align-it":
        rows, score_col, direction, n_records = read_alignit(args.hits, args)
    else:
        rows, score_col, direction, n_records = read_ids(args.hits, args)

    if not rows:
        sys.exit(f"Error: no hits parsed from {args.hits}")

    # Collapse to one row per ligand, keeping its best score.
    best = {}
    for lid, score in rows:
        if lid not in best:
            best[lid] = score
        elif score is not None and best[lid] is not None:
            better = min if direction == "lower" else max
            best[lid] = better(best[lid], score)
        elif score is not None:
            best[lid] = score

    # Order the output best-first when ranked, else by id, so the file is
    # readable. 6evaluate.py does not depend on the order.
    if score_col:
        ordered = sorted(best.items(),
                         key=lambda kv: (kv[1] is None,
                                         kv[1] if direction == "lower"
                                         else -kv[1]))
    else:
        ordered = sorted(best.items())

    unknown, n_act_hit, n_labels, n_act_total = [], None, None, None
    if args.labels:
        if not args.labels.is_file():
            sys.exit(f"Error: not found: {args.labels}")
        label_ids, n_act_total = read_label_ids(args.labels)
        n_labels = len(label_ids)
        unknown = sorted(set(best) - label_ids)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ligand_id"] + ([score_col] if score_col else []))
        for lid, score in ordered:
            w.writerow([lid] + ([("" if score is None else score)]
                                if score_col else []))

    n_hits = len(best)
    truncated = bool(args.max_hits) and n_hits >= args.max_hits
    manifest = {
        "schema": SCHEMA,
        "target": args.target,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "source": args.source,
        "input": str(args.hits),
        "input_sha256": sha256(args.hits),
        "n_input_records": n_records,
        "n_hit_ligands": n_hits,
        "score_column": score_col,
        "score_direction": direction,
        "ranked": bool(score_col),
        "id_regex": args.id_regex,
        "rmsd_prop": args.rmsd_prop,
        "max_hits": args.max_hits,
        "hit_list_possibly_truncated": truncated,
        "n_screening_set": n_labels,
        "n_ids_not_in_screening_set": len(unknown),
        "ids_not_in_screening_set_sample": unknown[:20],
        "output": str(args.output),
    }
    mpath = args.output.with_suffix(args.output.suffix + ".manifest.json")
    with open(mpath, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")

    print(f"{args.target}: {n_records} record(s) -> {n_hits} hit ligand(s) "
          f"-> {args.output}")
    if score_col:
        print(f"  ranked by {score_col} ({direction} is better). "
              f"Pass to 6evaluate.py as: --pharm-score-col {score_col} "
              f"--pharm-score-direction {direction}")
    else:
        print("  NO score column: the screen will be evaluated as an "
              "unranked set (recall / precision / EF_screen only).")
    if n_labels:
        # Count only hits that are in the screening set: an id that did not
        # round trip is not coverage.
        n_known = n_hits - len(unknown)
        print(f"  screening set: {n_labels} ligands "
              f"({n_known / n_labels:.1%} of it was returned)")
    if unknown:
        print(f"  WARNING: {len(unknown)} hit id(s) are not in the screening "
              f"set, e.g. {unknown[:5]}. Ids did not round trip; fix "
              "--id-regex before using this file.")
    if truncated:
        print(f"  WARNING: {n_hits} hits at a cap of {args.max_hits}: the "
              "list is truncated, so recall is bounded by the cap and "
              "'the screen missed it' and 'the cap cut it' are not "
              "distinguishable.")
    print(f"  manifest: {mpath}")


if __name__ == "__main__":
    main()

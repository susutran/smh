#!/usr/bin/env python3
"""
Pharmacophore stage, step P1: build the library file to upload to pharmit.

Takes the screening set written by `litpcba.py prepare`
(`data/litpcba/prepared/<TARGET>/screen.smi`, columns `sid SMILES label`) and
writes the SMILES file that pharmit's "create library" page wants:

    <SMILES><TAB><name>

one molecule per line, no header. Pharmit generates conformers itself for a
SMILES library, which is why this stage exists at all instead of a conformer
generation job -- see docs/PHARMACOPHORE.md.

    src/pharm_library.py data/litpcba/prepared/ESR1_ant/screen.smi \
        --target ESR1_ant -o data/pharm/ESR1_ant

Writes into the output directory:
    library.smi          the upload file
    library.smi.gz       gzipped (pharmit caps uploads at 200 MB)
    manifest.json        sha256 of input and outputs, counts, any skips
    skipped.txt          rows dropped, with the reason

Labels are deliberately NOT written to the upload file. The library goes to a
third-party server, and a file that says which compounds are actives is one
accidental click away from being a public database that gives the answer key
away. Labels stay local and are rejoined by ligand id in `pharm_hits.py`.

Ids are checked for the characters that break a round trip through an SDF
title line (whitespace, control characters). LIT-PCBA ids are PubChem SIDs,
so this should never fire; if it does, the run stops rather than silently
screening ligands it cannot map back.
"""

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = "smh/pharm_library/1"


def parse_args():
    p = argparse.ArgumentParser(
        description="Screening set -> pharmit library upload file.")
    p.add_argument("screen", type=Path,
                   help="screen.smi from litpcba.py prepare")
    p.add_argument("--target", required=True, help="Target label, e.g. ESR1_ant")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--id-col", default=None, help="Override the id column name")
    p.add_argument("--smiles-col", default=None,
                   help="Override the SMILES column name")
    p.add_argument("--max-mb", type=float, default=200.0,
                   help="Warn if the gzipped upload exceeds this (pharmit's "
                        "limit is 200 MB; default: 200)")
    return p.parse_args()


ID_ALIASES = ("sid", "ligand_id", "zincid", "id", "name", "cid")
SMILES_ALIASES = ("smiles", "canonical_smiles")

BAD_ID_CHARS = set(" \t\r\n\x00")


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def pick_col(header, override, aliases, what, path):
    if override:
        if override not in header:
            sys.exit(f"Error: {path} has no column {override!r} (has {header})")
        return override
    low = {h.lower(): h for h in header}
    for a in aliases:
        if a in low:
            return low[a]
    sys.exit(f"Error: cannot find the {what} column in {path}: {header}")


def main():
    args = parse_args()
    if not args.screen.is_file():
        sys.exit(f"Error: not found: {args.screen}")

    with open(args.screen, newline="") as fh:
        sample = fh.readline()
    delim = "\t" if "\t" in sample else ("," if "," in sample else None)

    with open(args.screen, newline="") as fh:
        reader = (csv.DictReader(fh, delimiter=delim) if delim
                  else csv.DictReader(fh, delimiter=" ", skipinitialspace=True))
        header = reader.fieldnames or []
        id_col = pick_col(header, args.id_col, ID_ALIASES, "id", args.screen)
        smi_col = pick_col(header, args.smiles_col, SMILES_ALIASES, "SMILES",
                           args.screen)

        rows, skipped, seen = [], [], set()
        for lineno, row in enumerate(reader, start=2):
            sid = (row.get(id_col) or "").strip()
            smi = (row.get(smi_col) or "").strip()
            if not sid or not smi:
                skipped.append((lineno, sid, smi, "empty id or SMILES"))
                continue
            if set(sid) & BAD_ID_CHARS:
                sys.exit(f"Error: {args.screen}:{lineno}: id {sid!r} contains "
                         "whitespace, which will not survive an SDF title "
                         "line. Fix the ids before screening.")
            if sid in seen:
                skipped.append((lineno, sid, smi, "duplicate id"))
                continue
            seen.add(sid)
            rows.append((smi, sid))

    if not rows:
        sys.exit(f"Error: no usable rows in {args.screen}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    lib = args.outdir / "library.smi"
    with open(lib, "w", newline="\n") as fh:
        for smi, sid in rows:
            fh.write(f"{smi}\t{sid}\n")

    gz = args.outdir / "library.smi.gz"
    with open(lib, "rb") as src, gzip.open(gz, "wb") as dst:
        shutil.copyfileobj(src, dst)

    skip_path = args.outdir / "skipped.txt"
    with open(skip_path, "w") as fh:
        fh.write("line\tid\tsmiles\treason\n")
        for lineno, sid, smi, why in skipped:
            fh.write(f"{lineno}\t{sid}\t{smi}\t{why}\n")

    gz_mb = gz.stat().st_size / 1e6
    manifest = {
        "schema": SCHEMA,
        "target": args.target,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "input": str(args.screen),
        "input_sha256": sha256(args.screen),
        "id_column": id_col,
        "smiles_column": smi_col,
        "n_molecules": len(rows),
        "n_skipped": len(skipped),
        "upload_format": "pharmit SMILES library: '<SMILES>\\t<name>' per line",
        "labels_included": False,
        "outputs_sha256": {p.name: sha256(p) for p in (lib, gz)},
        "gzipped_mb": round(gz_mb, 3),
    }
    with open(args.outdir / "manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")

    print(f"{args.target}: {len(rows)} molecules -> {lib}")
    print(f"  gzipped: {gz} ({gz_mb:.1f} MB)")
    if skipped:
        print(f"  skipped {len(skipped)} rows -> {skip_path}")
    if gz_mb > args.max_mb:
        print(f"  WARNING: {gz_mb:.1f} MB exceeds the {args.max_mb:.0f} MB "
              "upload cap; split the library.")
    print("\nNext: upload library.smi.gz as a PRIVATE pharmit library "
          "(see docs/PHARMACOPHORE.md). A SMILES library has pharmit generate "
          "the conformers; budget roughly 10-50 conformers per molecule "
          "against the 1,000,000 conformer private-database cap.")


if __name__ == "__main__":
    main()

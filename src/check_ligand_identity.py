#!/usr/bin/env python3
"""
Is this co-crystal ligand the molecule the audit says belongs to that PDB entry?

The audit behind arXiv 2507.21404 (sievestack/lit-pcba-audit) found incorrect
ligand data in LIT-PCBA's .mol2 files. Our docking box and our redocking
reference both come from that file, so a wrong ligand there invalidates every
number downstream while every intermediate file still looks healthy. This
compares the ligand we actually prepared against the audit's corrected
pdb_id -> ligand_id -> SMILES table.

Exit codes, so a caller can gate on it:
  0  graphs match (stereochemistry may differ -- reported as a WARNING)
  1  graphs differ, or the PDB id is absent from the table
  2  bad usage / unreadable input

A graph mismatch is a hard failure. A stereo-only mismatch is a warning on
purpose: obabel's mol2 -> sdf conversion can drop stereochemistry by itself,
so failing on it would stop work over an artefact of our own pipeline. It is
still worth seeing, because the same symptom is what a genuinely wrong
stereoisomer in the source file would produce.

Usage:
  python3 src/check_ligand_identity.py data/litpcba/prepared/ESR1_ant/ligand.sdf \
      --pdb-id 2OUZ --map pdb_to_ligand_mapping_with_smiles.csv
"""

import argparse
import csv
import sys
from pathlib import Path


def canonical(mol, stereo=True):
    from rdkit import Chem
    m = Chem.Mol(mol)
    if not stereo:
        Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(Chem.RemoveHs(m))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("ligand", type=Path, help="prepared ligand (SDF)")
    p.add_argument("--pdb-id", required=True, help="PDB id of the template, e.g. 2OUZ")
    p.add_argument("--map", required=True, type=Path,
                   help="the audit's pdb_to_ligand_mapping_with_smiles.csv")
    args = p.parse_args()

    try:
        from rdkit import Chem, RDLogger
    except ImportError:
        print("Error: RDKit needed; run inside prep.sif", file=sys.stderr)
        return 2
    RDLogger.DisableLog("rdApp.*")

    if not args.ligand.is_file():
        print(f"Error: no such file: {args.ligand}", file=sys.stderr)
        return 2
    if not args.map.is_file():
        print(f"Error: no such file: {args.map}", file=sys.stderr)
        return 2

    ours = next(iter(Chem.SDMolSupplier(str(args.ligand))), None)
    if ours is None:
        ours = next(iter(Chem.SDMolSupplier(str(args.ligand), sanitize=False)), None)
        if ours is not None:
            print("WARNING: the prepared ligand needed sanitize=False to read; "
                  "its chemistry is suspect regardless of what follows")
    if ours is None:
        print(f"Error: could not read a molecule from {args.ligand}", file=sys.stderr)
        return 2

    pdb_id = args.pdb_id.strip().upper()
    rows = {}
    with open(args.map, newline="") as fh:
        for row in csv.DictReader(fh):
            if "pdb_id" not in row or "smiles" not in row:
                print(f"Error: {args.map} has no pdb_id/smiles columns "
                      f"(got {list(row)})", file=sys.stderr)
                return 2
            rows[row["pdb_id"].strip().upper()] = row

    row = rows.get(pdb_id)
    if row is None:
        print(f"FAIL: {pdb_id} is not in {args.map.name} ({len(rows)} entries). "
              "Either the template is not a LIT-PCBA query structure, or the "
              "table has moved on. Check before docking against it.")
        return 1

    theirs = Chem.MolFromSmiles(row["smiles"])
    if theirs is None:
        print(f"Error: unparsable SMILES for {pdb_id} in {args.map.name}: "
              f"{row['smiles']}", file=sys.stderr)
        return 2

    ours_full, theirs_full = canonical(ours), canonical(theirs)
    print(f"pdb id:        {pdb_id}")
    print(f"audit ligand:  {row.get('ligand_id', '?')}")
    print(f"ours:          {ours_full}")
    print(f"audit:         {theirs_full}")

    if ours_full == theirs_full:
        print("PASS: identical canonical SMILES, stereochemistry included.")
        return 0

    if canonical(ours, stereo=False) == canonical(theirs, stereo=False):
        print("WARNING: same molecular graph, DIFFERENT stereochemistry. "
              "obabel's mol2 -> sdf conversion can drop stereo, so this may be "
              "ours and not theirs -- but a wrong stereoisomer in the source "
              "file looks exactly like this. Compare the mol2 directly before "
              "trusting the pose.")
        return 0

    print("FAIL: different molecule. The .mol2 for this entry is not the ligand "
          "the audit lists, so a box built on it is a box on the wrong "
          "chemistry. Take the ligand from the PDB entry instead.")
    return 1


if __name__ == "__main__":
    sys.exit(main())

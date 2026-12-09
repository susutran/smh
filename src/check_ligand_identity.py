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

Verdicts, in order:
  PASS                      identical canonical SMILES.
  PASS (protonation)        identical once formal charges are neutralized.
                            LIT-PCBA's mol2 files are docking-ready, so a
                            basic amine is protonated; that is the correct
                            physiological form, not a different molecule, and
                            failing on it would block the work over one
                            hydrogen.
  WARNING (stereo dropped)  same skeleton, and ours defines FEWER centres.
                            Only reachable for a file without 3D coordinates.
  FAIL (stereo differs)     same count, different assignments. For a 3D
                            ligand this is real: stereochemistry is read off
                            the coordinates, and converting a file does not
                            move atoms.
  WARNING (bond orders)     the audit's bond orders assign cleanly onto our
                            heavy-atom graph and give back the audit molecule,
                            so the connectivity is right and the mol2's bond
                            orders are wrong. Added 2026-12-09 after PKM2/4G1N
                            failed here: obabel had read one sulfonamide S=O
                            as S-[O], a radical, which no neutralizing tier
                            can see. A box is built from coordinates, so this
                            proceeds -- but nothing downstream may take bond
                            orders, aromaticity, protonation or stereochemistry
                            from such a ligand without repairing them first.
  FAIL                      connectivity differs: the audit's bond orders will
                            not assign onto our graph at all.

Usage:
  python3 src/check_ligand_identity.py data/litpcba/prepared/ESR1_ant/ligand.sdf \
      --pdb-id 2OUZ --map pdb_to_ligand_mapping_with_smiles.csv
"""

import argparse
import csv
import sys
from pathlib import Path


def canonical(mol, stereo=True, neutral=False):
    """Canonical SMILES, optionally stereo-blind and/or charge-neutralized."""
    from rdkit import Chem
    m = Chem.Mol(mol)
    if neutral:
        try:
            from rdkit.Chem.MolStandardize import rdMolStandardize
            m = rdMolStandardize.Uncharger().uncharge(rdMolStandardize.Normalize(m))
        except Exception:
            # Enough for the case that matters, a protonated amine: clear the
            # formal charge and let RDKit recount implicit hydrogens.
            for a in m.GetAtoms():
                if a.GetFormalCharge():
                    a.SetFormalCharge(0)
                    a.SetNoImplicit(False)
                    a.SetNumExplicitHs(0)
            try:
                Chem.SanitizeMol(m)
            except Exception:
                pass
    if not stereo:
        Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(Chem.RemoveHs(m))


def n_stereocentres(mol):
    """Count assigned tetrahedral stereocentres."""
    from rdkit import Chem
    return sum(1 for _, tag in Chem.FindMolChiralCenters(
        mol, includeUnassigned=False, useLegacyImplementation=False))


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

    # A protonation difference is not a different molecule. LIT-PCBA's mol2
    # files are docking-ready structures, so a basic amine is protonated --
    # which is the chemically correct form at physiological pH, and arguably
    # better than the audit's neutral depiction. Failing on it would have
    # blocked the project on a difference of one hydrogen.
    if canonical(ours, neutral=True) == canonical(theirs, neutral=True):
        print("PASS (protonation differs): same skeleton and same "
              "stereochemistry once formal charges are neutralized. The mol2 "
              "is the physiological form; the audit table writes the neutral "
              "one. Worth a line in the write-up where the charged group is "
              "part of the binding motif.")
        return 0

    if (canonical(ours, stereo=False, neutral=True)
            == canonical(theirs, stereo=False, neutral=True)):
        ours_n, theirs_n = n_stereocentres(ours), n_stereocentres(theirs)
        if ours_n < theirs_n:
            print(f"WARNING: same skeleton, but ours defines {ours_n} "
                  f"stereocentre(s) against the audit's {theirs_n}. Fewer, not "
                  "different, so this is most likely obabel's mol2 -> sdf "
                  "conversion dropping stereochemistry rather than bad source "
                  "data. The pose is still the right skeleton in the right "
                  "pocket; take the query ligand from the PDB entry if "
                  "stereochemistry matters downstream.")
            return 0
        print(f"FAIL: same skeleton, DIFFERENT stereochemistry "
              f"({ours_n} centre(s) defined on both sides, assignments "
              "disagree). For a 3D ligand this is real: stereochemistry is "
              "read off the coordinates, and converting a file does not move "
              "atoms. So the mol2 genuinely disagrees with the audit table. "
              "Take the ligand from the PDB entry instead.")
        return 1

    # A BOND-ORDER misread is not a different molecule either, and until
    # 2026-12-09 this script called it one. PKM2/4G1N: obabel read one S=O of
    # the sulfonamide as S-[O], a single bond to a radical oxygen, which also
    # made the sulfur look like a stereocentre and produced a spurious [S@].
    # Formal charges are zero on both sides, so the neutralizing tiers above
    # cannot see it. The tell is in the log immediately above: "Failed to
    # kekulize aromatic bonds in MOL2 file".
    #
    # The test is not "do the skeletons look alike" but "do the AUDIT's bond
    # orders fit our heavy-atom graph, and give back the audit's molecule" --
    # the same AssignBondOrdersFromTemplate repair pharm_query.py uses, with
    # the audit SMILES as the template and our coordinates untouched.
    repaired = None
    try:
        from rdkit.Chem import AllChem
        repaired = AllChem.AssignBondOrdersFromTemplate(theirs, ours)
    except Exception:
        repaired = None

    if repaired is not None and (canonical(repaired, stereo=False, neutral=True)
                                 == canonical(theirs, stereo=False,
                                              neutral=True)):
        print("WARNING (bond orders differ): same molecule. The audit's bond "
              "orders assign cleanly onto our heavy-atom graph and reproduce "
              "the audit molecule exactly, so the connectivity is right and "
              "the .mol2's BOND ORDERS are wrong -- the obabel kekulization "
              "failure, not bad source data.")
        print("  Proceeding: a docking box is built from COORDINATES, and "
              "converting a file does not move atoms.")
        print("  But do NOT take bond orders, aromaticity, protonation or "
              "stereochemistry from this ligand downstream. Anything that "
              "needs them -- a pharmacophore query above all -- must repair "
              "them against a reference first (pharm_query.py refuses without "
              "one) or take the ligand from the PDB entry.")
        print(f"  repaired:      {canonical(repaired)}")
        return 0

    print("FAIL: different molecule. The .mol2 for this entry is not the ligand "
          "the audit lists, so a box built on it is a box on the wrong "
          "chemistry. Take the ligand from the PDB entry instead.")
    if repaired is None:
        print("  (The audit's bond orders would not assign onto our graph at "
              "all, so this is a connectivity difference, not a bond-order "
              "misread.)")
    return 1


if __name__ == "__main__":
    sys.exit(main())

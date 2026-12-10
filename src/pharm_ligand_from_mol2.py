#!/usr/bin/env python3
"""
Build a bond-order-correct SDF of a co-crystal ligand from a LIT-PCBA mol2.

    src/pharm_ligand_from_mol2.py \
        data/litpcba/prepared/PKM2/4g1n_ligand.mol2 \
        --smiles 'O=C(c1ccc(NS(=O)(=O)c2cccc3cccnc23)cc1)N1CCN(CC1)c1cnccn1' \
        -o data/pharm/PKM2/NZT_native.sdf

WHY THIS EXISTS
---------------
LIT-PCBA's `4g1n_ligand.mol2` holds the crystal coordinates of NZT, the PKM2
co-crystal activator (C24H22N6O3S, 34 heavy atoms), but RDKit/openbabel read
one sulfonamide S=O as a single bond to a radical oxygen -- the documented
mol2 kekulization failure ("Failed to kekulize aromatic bonds in MOL2 file").
Anything that reads chemistry off that file, a pharmacophore query above all,
would see the wrong feature set. See src/check_ligand_identity.py, tier 5.

The repair is the standard one: keep the COORDINATES, which no file
conversion moves, and take the BOND ORDERS from a reference SMILES with
RDKit's AssignBondOrdersFromTemplate. The script refuses unless the heavy-atom
skeletons agree, so it cannot silently write a different molecule.

NZT is NOT TEPP-46 (C16H16N4O3S2); do not conflate them.
"""

import argparse
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mol2", help="LIT-PCBA <pdbid>_ligand.mol2 (coordinates)")
    p.add_argument("--smiles", required=True, help="reference SMILES (bond orders)")
    p.add_argument("-o", "--out", required=True, help="output SDF")
    p.add_argument("--name", default=None, help="molecule title in the SDF")
    a = p.parse_args()

    ref = Chem.MolFromSmiles(a.smiles)
    if ref is None:
        print(f"ERROR: unparseable --smiles: {a.smiles}", file=sys.stderr)
        return 1

    raw = Chem.MolFromMol2File(a.mol2, sanitize=False, removeHs=True)
    if raw is None:
        print(f"ERROR: RDKit could not read {a.mol2} at all", file=sys.stderr)
        return 1
    raw = Chem.RWMol(raw)
    # Drop the misread radicals/charges the kekulization failure leaves behind;
    # the template supplies the correct bond orders next.
    for at in raw.GetAtoms():
        at.SetNumRadicalElectrons(0)
        at.SetNoImplicit(False)
        at.SetFormalCharge(0)
    raw = raw.GetMol()

    nh_raw = raw.GetNumHeavyAtoms() if raw.GetNumAtoms() else 0
    nh_ref = ref.GetNumHeavyAtoms()
    print(f"{a.mol2}: {nh_raw} heavy atoms read")
    print(f"reference:  {Chem.MolToSmiles(ref)}  ({nh_ref} heavy atoms, "
          f"{Chem.rdMolDescriptors.CalcMolFormula(Chem.AddHs(ref))})")
    if nh_raw != nh_ref:
        print(f"ERROR: heavy-atom count differs ({nh_raw} vs {nh_ref}); "
              "wrong ligand or wrong SMILES. Refusing.", file=sys.stderr)
        return 1

    try:
        fixed = AllChem.AssignBondOrdersFromTemplate(ref, raw)
    except Exception as exc:                                  # noqa: BLE001
        print(f"ERROR: AssignBondOrdersFromTemplate failed: {exc}\n"
              "The SMILES does not fit this file's heavy-atom skeleton.",
              file=sys.stderr)
        return 1

    Chem.SanitizeMol(fixed)
    got = Chem.MolToSmiles(Chem.RemoveHs(fixed))
    want = Chem.MolToSmiles(ref)
    if got != want:
        print(f"ERROR: repaired molecule is not the reference:\n  got  {got}\n"
              f"  want {want}", file=sys.stderr)
        return 1
    print(f"repaired:   {got}  == reference  OK")

    conf = fixed.GetConformer()
    xyz = [tuple(round(c, 3) for c in conf.GetAtomPosition(i))
           for i in range(min(3, fixed.GetNumAtoms()))]
    print(f"coordinates kept (first atoms): {xyz}")

    fixed.SetProp("_Name", a.name or "ligand_from_mol2")
    w = Chem.SDWriter(a.out)
    w.write(fixed)
    w.close()
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

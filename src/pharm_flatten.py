#!/usr/bin/env python3
"""
Flatten a multi-conformer SDF so the real pharmit can index it.

    src/pharm_flatten.py 'out/pharm/ESR1_ant_confs*.sdf' \
        -o out/pharm/ESR1_ant_flat.sdf

WHY THIS EXISTS

`pharmitserver -cmd dbcreate` aborts (SIGABRT, exit 134, no message) on any
input with more than one conformer per record. That is not a mystery and not
this cluster: it is a deliberate guard in pharmit's own code, at
`pharmerdb.cpp:439`, which calls `abort()` when `mol.AddHydrogens()` changes
the conformer count. The image ships OpenBabel 2.3.2 from Ubuntu 14.04, which
has exactly the bug the guard was written for. See docs/PHARMACOPHORE.md 9.4.

So pharmit gets one conformer per record. To keep a genuine multi-conformer
screen rather than a rigid one, every conformer becomes its own record under a
unique name, `<sid>|c07`, and the hits are grouped back on the part before the
separator -- `pharm_hits.py`-side, or with `--group` below as a check.

The molecules are NOT modified: coordinates, hydrogens and properties are
passed through. Only `_Name` changes, and the original is kept in
`smh_ligand_id` so nothing depends on parsing the name back.
"""

import argparse
import glob
import sys
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

SEP = "|c"


def parse_args():
    p = argparse.ArgumentParser(
        description="One conformer per record, uniquely named, for pharmit.")
    p.add_argument("inputs", nargs="+",
                   help="Multi-conformer SDF(s), or a glob in quotes")
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--id-prop", default="_Name",
                   help="SD property holding the ligand id (default: _Name)")
    p.add_argument("--group", type=Path, default=None,
                   help="A pharmit dbsearch output SDF to group instead: "
                        "writes the ligand_id,rmsd CSV to --output and does "
                        "no flattening.")
    return p.parse_args()


def expand(patterns):
    out = []
    for pat in patterns:
        hits = sorted(glob.glob(pat))
        if hits:
            out.extend(hits)
        elif Path(pat).is_file():
            out.append(pat)
        else:
            sys.exit(f"Error: no file matches {pat!r}")
    return out


def ligand_id(mol, prop):
    if prop == "_Name":
        return mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
    return mol.GetProp(prop).strip() if mol.HasProp(prop) else ""


def flatten(paths, output, prop):
    output.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(output))
    counts = {}
    n_rec = 0
    for path in paths:
        # sanitize=False: nothing here needs perception, and a molecule this
        # script cannot sanitize is still one pharmit may be able to read.
        supplier = Chem.ForwardSDMolSupplier(path, sanitize=False,
                                             removeHs=False)
        for mol in supplier:
            if mol is None:
                continue
            lid = ligand_id(mol, prop)
            if not lid:
                continue
            if SEP in lid:
                sys.exit(f"Error: ligand id {lid!r} already contains {SEP!r}, "
                         "which this script uses as its separator. Rename the "
                         "ids or change SEP, but do not let the two collide.")
            k = counts.get(lid, 0)
            counts[lid] = k + 1
            mol.SetProp("smh_ligand_id", lid)
            mol.SetProp("_Name", f"{lid}{SEP}{k:02d}")
            writer.write(mol)
            n_rec += 1
    writer.close()

    if not n_rec:
        sys.exit("Error: no records written. Check --id-prop and the inputs.")
    singles = sum(1 for v in counts.values() if v == 1)
    print(f"{n_rec} records of {len(counts)} molecules -> {output}")
    print(f"  mean {n_rec / len(counts):.1f} conformers/molecule")
    if singles:
        print(f"  NOTE: {singles} molecule(s) have one conformer; they are "
              "screened rigidly and may be false negatives.")
    print("\nNext, from the repo root:")
    print("  rm -rf out/pharm/db        # dbcreate refuses an existing dbdir")
    print(f'  apptainer exec --bind "$PWD:$PWD" "$SMH_PHARMIT_SIF" '
          f"pharmitserver \\\n      -cmd dbcreate -dbdir out/pharm/db "
          f"-in {output}")


def group(hits_sdf, output):
    """pharmit dbsearch SDF -> ligand_id,rmsd, best orientation per ligand."""
    best = {}
    n = 0
    supplier = Chem.ForwardSDMolSupplier(str(hits_sdf), sanitize=False,
                                         removeHs=False)
    for mol in supplier:
        if mol is None:
            continue
        n += 1
        if mol.HasProp("smh_ligand_id"):
            lid = mol.GetProp("smh_ligand_id").strip()
        else:
            lid = mol.GetProp("_Name").strip().split(SEP)[0]
        if not mol.HasProp("rmsd"):
            sys.exit("Error: a hit has no 'rmsd' property. A shape query "
                     "writes 'sim' instead, where HIGHER is better, and this "
                     "script would rank it backwards. Stop and check.")
        r = float(mol.GetProp("rmsd"))
        if lid not in best or r < best[lid]:
            best[lid] = r

    if not best:
        sys.exit(f"Error: no hits read from {hits_sdf}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="") as fh:
        fh.write("ligand_id,rmsd\n")
        for lid, r in sorted(best.items(), key=lambda kv: kv[1]):
            fh.write(f"{lid},{r:.4f}\n")
    print(f"{n} orientations -> {len(best)} ligands -> {output}")
    print("\nNOTE for the write-up: these are REAL pharmit numbers. Do not "
          "pool them with pharm_match.py's, and do not pool either with the "
          "hosted server's.")


def main():
    args = parse_args()
    if args.group is not None:
        if not args.group.is_file():
            sys.exit(f"Error: not found: {args.group}")
        group(args.group, args.output)
        return
    flatten(expand(args.inputs), args.output, args.id_prop)


if __name__ == "__main__":
    main()

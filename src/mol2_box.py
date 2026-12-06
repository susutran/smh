#!/usr/bin/env python3
"""
Docking box from a MOL2 ligand.

LIT-PCBA ships each target as <PDBID>_protein.mol2 plus a SEPARATE
<PDBID>_ligand.mol2, so the co-crystal ligand is not a HET residue inside the
receptor file and stage 2's --autobox-ligand has nothing to find. This reads
the ligand MOL2 directly and prints the box, in a form stage 2 and GNINA both
take.

Stdlib only: it parses the @<TRIPOS>ATOM block, which is fixed-column enough
that pulling x/y/z needs no chemistry toolkit.

Usage:
  python3 src/mol2_box.py 2OUZ_ligand.mol2                 # human-readable
  python3 src/mol2_box.py 2OUZ_ligand.mol2 --args          # flags for 2protein.py
  python3 src/mol2_box.py 2OUZ_ligand.mol2 --json -o box.json
"""

import argparse
import json
import sys
from pathlib import Path


def read_mol2_atoms(path, heavy_only=True):
    """Return [(element, x, y, z)] from the first MOLECULE's ATOM block."""
    atoms = []
    section = None
    seen_molecule = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("@<TRIPOS>"):
                section = s[len("@<TRIPOS>"):].upper()
                if section == "MOLECULE":
                    seen_molecule += 1
                    if seen_molecule > 1:
                        break  # multi-molecule file: first record only
                continue
            if section != "ATOM" or not s:
                continue
            f = s.split()
            if len(f) < 6:
                continue
            # atom_id atom_name x y z atom_type [subst_id ...]
            try:
                x, y, z = float(f[2]), float(f[3]), float(f[4])
            except ValueError:
                continue
            element = f[5].split(".")[0]
            if heavy_only and element.upper() in ("H", "D"):
                continue
            atoms.append((element, x, y, z))
    return atoms


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mol2", type=Path)
    p.add_argument("--padding", type=float, default=4.0,
                   help="Angstroms added around the ligand extent (default: 4.0)")
    p.add_argument("--min-size", type=float, default=20.0,
                   help="floor on each box dimension (default: 20.0). A small "
                        "ligand gives a box too tight to dock larger library "
                        "members into the same site.")
    p.add_argument("--args", action="store_true",
                   help="print '--box-center x,y,z --box-size x,y,z' only")
    p.add_argument("--json", action="store_true")
    p.add_argument("-o", "--output", default=None, help="write the JSON here too")
    a = p.parse_args()

    if not a.mol2.is_file():
        sys.exit(f"Error: file not found: {a.mol2}")
    atoms = read_mol2_atoms(a.mol2)
    if not atoms:
        sys.exit(f"Error: no heavy atoms parsed from {a.mol2}. Is it a MOL2 "
                 "with an @<TRIPOS>ATOM block?")

    xs = [x for _, x, _, _ in atoms]
    ys = [y for _, _, y, _ in atoms]
    zs = [z for _, _, _, z in atoms]
    center = [(min(v) + max(v)) / 2 for v in (xs, ys, zs)]
    size = [max(max(v) - min(v) + 2 * a.padding, a.min_size) for v in (xs, ys, zs)]

    box = {
        "center_x": round(center[0], 3), "center_y": round(center[1], 3),
        "center_z": round(center[2], 3),
        "size_x": round(size[0], 3), "size_y": round(size[1], 3),
        "size_z": round(size[2], 3),
        "source": f"mol2:{a.mol2.name} pad={a.padding} min_size={a.min_size}",
        "n_heavy_atoms": len(atoms),
    }

    c = ",".join(f"{v:.3f}" for v in center)
    s = ",".join(f"{v:.3f}" for v in size)

    if a.args:
        # The "=" form is required, not cosmetic: a box center with a negative
        # x, as MAPK1/4zzn has (-15.182, ...), looks like an option to argparse
        # and fails with "expected one argument".
        print(f"--box-center={c} --box-size={s}")
    elif a.json:
        print(json.dumps(box, indent=2))
    else:
        print(f"{a.mol2.name}: {len(atoms)} heavy atoms")
        print(f"  center: {c}")
        print(f"  size:   {s}  volume {size[0]*size[1]*size[2]:.0f} A^3")
        print(f"\n  for src/2protein.py:  --box-center={c} --box-size={s}")
        if max(size) > 40:
            print("\nWARNING: box dimension >40 A. Too large for one site; it "
                  "slows docking and admits spurious poses.", file=sys.stderr)

    if a.output:
        out = Path(a.output)
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "w") as fh:
            json.dump(box, fh, indent=2)
            fh.write("\n")
        print(f"wrote {out}", file=sys.stderr)


if __name__ == "__main__":
    main()

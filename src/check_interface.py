#!/usr/bin/env python3
"""Is the docking box at a subunit interface, and is the interface complete?

Written for PKM2, whose actives are allosteric activators binding the A-A'
subunit interaction interface rather than the catalytic site. A box on that
pocket is only meaningful if BOTH protomers that form it are present in the
receptor file. LIT-PCBA ships MOL2 files converted by openbabel, which can
collapse several chains under one chain id, so counting chain ids is not
enough: two protomers merged under one id show up as repeated residue
numbers instead.

Read-only. Writes nothing.

    python3 src/check_interface.py data/litpcba/prepared/PKM2/receptor.pdb \
        --box data/litpcba/prepared/PKM2/receptor_box.json

Reports:
  1. chain ids and atom counts;
  2. how many times each residue number occurs per chain -- a second copy of
     the same numbering is a second protomer merged under one id;
  3. which protomer each residue lining the box comes from, so a box at an
     interface shows contributions from two, and a box inside one protomer
     shows contributions from one.

Protomers are inferred by walking the ATOM records in file order and starting
a new protomer whenever the residue number goes backwards by more than
--reset, which is how concatenated chains appear.
"""
import argparse
import json
import math
import sys
from collections import Counter, OrderedDict
from pathlib import Path


def parse_atoms(path):
    """Yield (chain, resnum, resname, x, y, z, protomer) in file order."""
    atoms = []
    protomer = 0
    last = None
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        if name.startswith("H"):
            continue
        chain = line[21]
        try:
            resnum = int(line[22:26])
            x, y, z = (float(line[30 + 8 * i:38 + 8 * i]) for i in range(3))
        except ValueError:
            continue
        atoms.append([chain, resnum, line[17:20].strip(), x, y, z, protomer])
        if last is not None and resnum < last - 50:
            protomer += 1
            atoms[-1][6] = protomer
        last = resnum
    return atoms


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("receptor", type=Path, help="receptor.pdb")
    p.add_argument("--box", type=Path, default=None,
                   help="receptor_box.json; without it only the chain and "
                        "protomer survey is printed")
    p.add_argument("--lining", type=float, default=5.0,
                   help="a residue lines the box if a heavy atom is within "
                        "this distance of the box (default: 5.0 A)")
    p.add_argument("--reset", type=int, default=50,
                   help="a residue number dropping by more than this starts "
                        "a new protomer (default: 50)")
    a = p.parse_args()

    if not a.receptor.is_file():
        sys.exit(f"Error: file not found: {a.receptor}")

    atoms = parse_atoms(a.receptor)
    if not atoms:
        sys.exit(f"Error: no ATOM records parsed from {a.receptor}")

    print(f"receptor: {a.receptor}")
    print(f"heavy atoms: {len(atoms)}")

    chains = Counter(at[0] for at in atoms)
    print("\n--- chain ids ---")
    for c, n in sorted(chains.items()):
        print(f"  '{c}': {n} atoms")

    # Protomers: recomputed here so --reset is honoured.
    protomer = 0
    last = None
    for at in atoms:
        if last is not None and at[1] < last - a.reset:
            protomer += 1
        at[6] = protomer
        last = at[1]

    prot = OrderedDict()
    for at in atoms:
        prot.setdefault(at[6], set()).add((at[0], at[1]))
    print(f"\n--- protomers (residue numbering restarts, --reset {a.reset}) ---")
    for k, residues in prot.items():
        nums = sorted(n for _, n in residues)
        print(f"  protomer {k}: {len(residues)} residues, "
              f"numbering {nums[0]}-{nums[-1]}")
    n_prot = len(prot)
    print(f"\n  => {n_prot} protomer(s) in this file.")
    if n_prot < 2:
        print("  WARNING: one protomer only. A subunit-interface pocket is "
              "half-formed here, and any score computed in it is not "
              "interpretable as binding at that interface.")

    if a.box is None:
        return

    box = json.loads(a.box.read_text())
    cx, cy, cz = box["center_x"], box["center_y"], box["center_z"]
    hx, hy, hz = box["size_x"] / 2, box["size_y"] / 2, box["size_z"] / 2
    print(f"\n--- box ---\n  center ({cx}, {cy}, {cz})"
          f"\n  size   ({box['size_x']}, {box['size_y']}, {box['size_z']})")

    lining = {}
    for chain, resnum, resname, x, y, z, pm in atoms:
        # Distance from the point to the box, 0 inside it.
        d = math.dist(
            (0.0, 0.0, 0.0),
            (max(0.0, abs(x - cx) - hx),
             max(0.0, abs(y - cy) - hy),
             max(0.0, abs(z - cz) - hz)))
        if d <= a.lining:
            key = (pm, chain, resnum, resname)
            lining[key] = min(lining.get(key, 1e9), d)

    by_prot = Counter(k[0] for k in lining)
    print(f"\n--- residues lining the box (within {a.lining} A) ---")
    print(f"  {len(lining)} residues from {len(by_prot)} protomer(s)")
    for pm, n in sorted(by_prot.items()):
        share = 100.0 * n / len(lining)
        print(f"    protomer {pm}: {n} residues ({share:.0f}%)")
    for (pm, chain, resnum, resname), d in sorted(lining.items(),
                                                  key=lambda kv: kv[1])[:20]:
        print(f"      protomer {pm} {resname}{resnum} chain '{chain}'  {d:.2f} A")

    print()
    if len(by_prot) >= 2 and min(by_prot.values()) >= 3:
        print("  VERDICT: the box sits at an interface -- both protomers "
              "contribute residues to it.")
    elif n_prot >= 2:
        print("  VERDICT: the file has more than one protomer, but the box is "
              "lined by only one of them, so this box is INSIDE a protomer, "
              "not at the interface. Check the template choice.")
    else:
        print("  VERDICT: cannot be an interface box -- only one protomer is "
              "present.")


if __name__ == "__main__":
    main()

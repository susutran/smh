#!/usr/bin/env python3
"""Write out only the named chains of a PDB, keeping everything else intact.

For the PKM2 receptor-repair comparison: LIT-PCBA ships a single protomer for
every PKM2 structure, while the activator site lies at a subunit interface, so
the experiment is to dock the same ligands into one chain and into the two
chains that actually form the pocket. Both receptors must come from the SAME
source file, or the comparison is confounded by the MOL2 -> PDB conversion
rather than isolating chain content.

Coordinates, residue numbering, occupancies and B-factors are copied through
byte-for-byte; only whole chains are dropped. Hydrogens, waters and
heteroatoms are left for src/2protein.py to handle, so that both receptors go
through identical cleanup afterwards.

    python3 src/pdb_chains.py 4G1N.pdb --chains A -o 4g1n_A.pdb
    python3 src/pdb_chains.py 4G1N.pdb --chains A B -o 4g1n_AB.pdb

Prints the per-chain residue and atom counts of the input so the chain ids can
be checked before they are used, and refuses a chain id the file does not hold.
"""
import argparse
import sys
from collections import OrderedDict
from pathlib import Path

KEEP_ANY = ("HEADER", "TITLE", "CRYST1", "REMARK", "SEQRES", "HELIX", "SHEET",
            "SSBOND", "LINK", "MODRES", "HET   ", "HETNAM", "FORMUL")
CHAIN_RECORDS = ("ATOM  ", "HETATM", "TER   ", "ANISOU")


def survey(lines):
    chains = OrderedDict()
    for line in lines:
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        c = line[21]
        d = chains.setdefault(c, {"atoms": 0, "residues": set(),
                                  "hetres": set()})
        d["atoms"] += 1
        res = (line[22:27], line[17:20].strip())
        d["residues"].add(res)
        if line.startswith("HETATM"):
            d["hetres"].add(line[17:20].strip())
    return chains


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pdb", type=Path)
    p.add_argument("--chains", nargs="+", required=True,
                   help="chain ids to keep, e.g. --chains A B")
    p.add_argument("-o", "--output", type=Path, default=None,
                   help="output PDB; without it, only the survey is printed")
    p.add_argument("--list", action="store_true",
                   help="survey the chains and exit")
    a = p.parse_args()

    if not a.pdb.is_file():
        sys.exit(f"Error: file not found: {a.pdb}")
    lines = a.pdb.read_text().splitlines(keepends=True)
    chains = survey(lines)

    print(f"input: {a.pdb}")
    for c, d in chains.items():
        het = ",".join(sorted(d["hetres"])) or "-"
        print(f"  chain '{c}': {len(d['residues'])} residues, "
              f"{d['atoms']} atoms, het: {het}")

    if a.list:
        return

    missing = [c for c in a.chains if c not in chains]
    if missing:
        sys.exit(f"Error: chain(s) {missing} are not in {a.pdb}. "
                 f"It holds: {list(chains)}")
    if a.output is None:
        sys.exit("Error: give -o to write, or --list to only survey.")

    keep = set(a.chains)
    out = []
    for line in lines:
        if line.startswith(CHAIN_RECORDS):
            if line[21] in keep:
                out.append(line)
        elif line.startswith(KEEP_ANY):
            out.append(line)
    out.append("END\n")

    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text("".join(out))
    kept = survey(out)
    print(f"\nwrote {a.output}")
    for c in a.chains:
        d = kept[c]
        print(f"  kept chain '{c}': {len(d['residues'])} residues, "
              f"{d['atoms']} atoms")
    print("  coordinates and numbering copied unchanged; hydrogens, waters "
          "and heteroatoms left for src/2protein.py.")


if __name__ == "__main__":
    main()

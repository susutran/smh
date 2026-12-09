#!/usr/bin/env python3
"""Is the docking box at a subunit interface, and is the interface complete?

Written for PKM2, whose actives are allosteric activators binding the A-A'
subunit interaction interface rather than the catalytic site. A box there is
only interpretable if BOTH protomers forming it are present in the receptor
file.

THE HARD PART IS COUNTING PROTOMERS, and two obvious ways both fail on the
files LIT-PCBA ships:

  * chain ids fail, because openbabel's MOL2 -> PDB conversion collapses
    every chain under one id;
  * residue-numbering restarts fail, because the same conversion renumbers
    continuously across chains -- PKM2/4g1n comes out as a single chain 'A'
    numbered 1-1020 with no gaps, which looks exactly like one long protomer;
  * CA-CA distance breaks are ambiguous on their own, because a disordered
    loop inside one chain gives the same signature as a chain break.

So the primary test here is SEQUENCE SELF-REPEAT: two copies of the same
protein make the one-letter sequence periodic. The period is found by
autocorrelation over candidate lengths and reported with its identity, which
is a number you can judge rather than a verdict you have to trust. CA-CA
breaks are reported as supporting evidence, never as the decision.

Read-only. Writes nothing.

    python3 src/check_interface.py data/litpcba/prepared/PKM2/receptor.pdb \
        --box data/litpcba/prepared/PKM2/receptor_box.json
"""
import argparse
import json
import math
import re
import sys
from collections import Counter, OrderedDict
from pathlib import Path

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
    "HSD": "H", "HSE": "H", "HSP": "H", "CYX": "C", "HID": "H", "HIE": "H",
}


def parse_mol2_residues(path):
    """Same, for a MOL2 @<TRIPOS>ATOM block.

    Reads the file LIT-PCBA actually ships, so the protomer count does not
    depend on an openbabel conversion that renumbers and merges chains.
    Columns are: id name x y z type subst_id subst_name [charge], and the
    residue is subst_name, e.g. ALA10. Chain ids do not exist in MOL2, so
    every residue is reported under '-'.
    """
    residues = OrderedDict()
    order = []
    in_atoms = False
    for line in open(path):
        if line.startswith("@<TRIPOS>"):
            in_atoms = line.strip() == "@<TRIPOS>ATOM"
            continue
        if not in_atoms:
            continue
        f = line.split()
        if len(f) < 8:
            continue
        element = f[5].split(".")[0]
        if element == "H":
            continue
        try:
            xyz = tuple(float(v) for v in f[2:5])
        except ValueError:
            continue
        m = re.match(r"([A-Za-z]+)(-?\d+)", f[7])
        if not m:
            continue
        resname, resnum = m.group(1).upper(), int(m.group(2))
        key = ("-", resnum, resname)
        if key not in residues:
            residues[key] = {"chain": "-", "resnum": resnum,
                             "resname": resname, "atoms": [], "ca": None}
            order.append(key)
        residues[key]["atoms"].append(xyz)
        if f[1].upper() == "CA":
            residues[key]["ca"] = xyz
    return [residues[k] for k in order]


def parse_residues(path):
    """Residues in file order: list of dicts. Hydrogens dropped."""
    if path.suffix.lower() == ".mol2":
        return parse_mol2_residues(path)
    residues = OrderedDict()
    order = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        element = line[76:78].strip() or name[:1]
        if element == "H" or name.startswith("H"):
            continue
        try:
            resnum = int(line[22:26])
            xyz = tuple(float(line[30 + 8 * i:38 + 8 * i]) for i in range(3))
        except ValueError:
            continue
        key = (line[21], resnum, line[26])
        if key not in residues:
            residues[key] = {"chain": line[21], "resnum": resnum,
                             "resname": line[17:20].strip(), "atoms": [],
                             "ca": None}
            order.append(key)
        residues[key]["atoms"].append(xyz)
        if name == "CA":
            residues[key]["ca"] = xyz
    return [residues[k] for k in order]


def best_period(seq, min_overlap=None):
    """Best (period, identity, overlap) by autocorrelation of the sequence."""
    n = len(seq)
    if min_overlap is None:
        # 150 on a real receptor; smaller on a short test case, or the scan
        # has nothing to report at all.
        min_overlap = max(20, min(150, n // 3))
    best = (None, 0.0, 0)
    for p in range(max(10, min_overlap // 4), n - min_overlap + 1):
        overlap = n - p
        if overlap < min_overlap:
            break
        same = sum(1 for i in range(overlap) if seq[i] == seq[i + p])
        ident = same / overlap
        if ident > best[1]:
            best = (p, ident, overlap)
    return best


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("receptor", type=Path,
                   help="receptor.pdb, or a LIT-PCBA <pdbid>_protein.mol2")
    p.add_argument("--box", type=Path, default=None,
                   help="receptor_box.json; without it only the protomer "
                        "survey is printed")
    p.add_argument("--lining", type=float, default=5.0,
                   help="a residue lines the box if a heavy atom is within "
                        "this distance of it (default: 5.0 A)")
    p.add_argument("--identity", type=float, default=0.80,
                   help="sequence identity at which a repeat counts as "
                        "another copy of the same protein (default: 0.90)")
    p.add_argument("--ca-break", type=float, default=4.5,
                   help="CA-CA distance above which consecutive residues are "
                        "reported as discontinuous (default: 4.5 A)")
    p.add_argument("--ligand", type=Path, default=None,
                   help="ligand.sdf. Checks that the co-crystal ligand "
                        "actually lies inside the box and does not clash with "
                        "the receptor -- which catches a receptor, box and "
                        "ligand that have come from DIFFERENT structures, a "
                        "failure that otherwise shows up only as nonsense "
                        "contact distances.")
    p.add_argument("--list-lining", action="store_true",
                   help="print every box-lining residue, not a summary")
    a = p.parse_args()

    if not a.receptor.is_file():
        sys.exit(f"Error: file not found: {a.receptor}")
    residues = parse_residues(a.receptor)
    if not residues:
        sys.exit(f"Error: no ATOM records parsed from {a.receptor}")

    print(f"receptor: {a.receptor}")
    print(f"residues: {len(residues)}   "
          f"heavy atoms: {sum(len(r['atoms']) for r in residues)}")

    chains = Counter(r["chain"] for r in residues)
    print("\n--- chain ids (unreliable: openbabel merges chains) ---")
    for c, n in sorted(chains.items()):
        print(f"  '{c}': {n} residues")

    nums = [r["resnum"] for r in residues]
    restarts = sum(1 for i in range(1, len(nums)) if nums[i] < nums[i - 1])
    print(f"\n--- residue numbering ---\n  range {min(nums)}-{max(nums)}, "
          f"{restarts} restart(s), "
          f"{'contiguous' if max(nums) - min(nums) + 1 == len(set(nums)) else 'has gaps'}")
    if restarts == 0:
        print("  numbering is continuous, so numbering alone CANNOT count "
              "protomers here. Using the sequence test below instead.")

    seq = "".join(THREE_TO_ONE.get(r["resname"], "X") for r in residues)
    period, ident, overlap = best_period(seq)
    print("\n--- sequence self-repeat (primary test) ---")
    if period is None:
        print("  sequence too short to test for a repeat.")
        n_copies, split = 1, None
    else:
        print(f"  best period {period} residues, identity {ident:.3f} "
              f"over {overlap} aligned positions")
        if ident >= a.identity:
            n_copies = max(1, round(len(residues) / period))
            split = period
            print(f"  => the sequence repeats: {n_copies} copies of a "
                  f"~{period}-residue chain in one merged chain id.")
        else:
            n_copies, split = 1, None
            print(f"  => no repeat at or above identity {a.identity}: "
                  f"a single copy of the protein.")

    breaks = []
    for i in range(1, len(residues)):
        c0, c1 = residues[i - 1]["ca"], residues[i]["ca"]
        if c0 and c1 and math.dist(c0, c1) > a.ca_break:
            breaks.append((i, residues[i - 1]["resnum"], residues[i]["resnum"],
                           math.dist(c0, c1)))
    print(f"\n--- CA-CA discontinuities > {a.ca_break} A "
          f"(supporting evidence only: a disordered loop looks the same as a "
          f"chain break) ---\n  {len(breaks)} found")
    for idx, r0, r1, d in breaks[:12]:
        print(f"    after residue {r0} -> {r1} (position {idx}): {d:.1f} A")
    if len(breaks) > 12:
        print(f"    ... and {len(breaks) - 12} more")

    # Grouping. Chain ids are unreliable only in openbabel-converted files,
    # where they are all one id; where a file DOES carry several, they are the
    # best evidence there is. So: chain ids first, then numbering restarts,
    # then the sequence period.
    if len(chains) > 1:
        groups = sorted(chains)
        for r in residues:
            r["protomer"] = groups.index(r["chain"])
        basis = f"chain ids ({', '.join(repr(c) for c in groups)})"
    elif restarts > 0:
        pm = 0
        last = None
        for r in residues:
            if last is not None and r["resnum"] < last:
                pm += 1
            r["protomer"] = pm
            last = r["resnum"]
        basis = f"{restarts} residue-numbering restart(s)"
    elif split:
        for i, r in enumerate(residues):
            r["protomer"] = i // split
        basis = f"a sequence period of {split} residues"
    else:
        for r in residues:
            r["protomer"] = 0
        basis = "no repeat signal of any kind"
    n_copies = len({r["protomer"] for r in residues})

    print("\n--- how many copies of the protein? evidence, then a reading ---")
    print(f"  chain ids:            {len(chains)}")
    print(f"  numbering restarts:   {restarts}")
    print(f"  CA-CA breaks:         {len(breaks)}")
    print(f"  best sequence period: "
          + (f"{period} residues at identity {ident:.3f}"
             if period else "not testable"))
    print(f"  residues:             {len(residues)}")
    print(f"\n  READING: {n_copies} copy/copies, grouped by {basis}.")
    print("  These signals are reported so you can disagree with the reading. "
          "Where they conflict, believe the evidence, not this line.")
    if n_copies < 2:
        print("  If this protein's site lies at a subunit interface, one copy "
              "means the pocket is half-formed and nothing computed in it is "
              "interpretable as binding at that interface.")

    if a.box is None:
        return

    box = json.loads(a.box.read_text())
    cx, cy, cz = box["center_x"], box["center_y"], box["center_z"]
    hx, hy, hz = box["size_x"] / 2, box["size_y"] / 2, box["size_z"] / 2
    print(f"\n--- box ---\n  center ({cx}, {cy}, {cz})"
          f"\n  size   ({box['size_x']}, {box['size_y']}, {box['size_z']})")

    if a.ligand is not None:
        lig = []
        if a.ligand.is_file():
            for line in open(a.ligand):
                f = line.split()
                if len(f) >= 4 and f[3].isalpha() and len(f[3]) <= 2:
                    try:
                        xyz = tuple(float(v) for v in f[:3])
                    except ValueError:
                        continue
                    if f[3] != "H":
                        lig.append(xyz)
        print(f"\n--- co-crystal ligand vs this box and this receptor ---")
        if not lig:
            print(f"  could not read heavy atoms from {a.ligand}")
        else:
            inside = sum(1 for x, y, z in lig
                         if abs(x - cx) <= hx and abs(y - cy) <= hy
                         and abs(z - cz) <= hz)
            gx = sum(v[0] for v in lig) / len(lig)
            gy = sum(v[1] for v in lig) / len(lig)
            gz = sum(v[2] for v in lig) / len(lig)
            closest = min(
                (math.dist(lv, rv), r["resname"], r["resnum"])
                for lv in lig for r in residues for rv in r["atoms"])
            print(f"  {len(lig)} ligand heavy atoms, "
                  f"{inside} inside the box ({100.0 * inside / len(lig):.0f}%)")
            print(f"  ligand centroid ({gx:.2f}, {gy:.2f}, {gz:.2f}); "
                  f"box center ({cx}, {cy}, {cz}); "
                  f"offset {math.dist((gx, gy, gz), (cx, cy, cz)):.2f} A")
            print(f"  closest ligand-receptor heavy-atom distance "
                  f"{closest[0]:.2f} A (to {closest[1]}{closest[2]})")
            if inside < len(lig):
                print("  FAIL: the ligand is not entirely inside the box. "
                      "The box and the ligand are not from the same "
                      "structure, or the box is too small. Nothing "
                      "downstream of this is interpretable.")
            if closest[0] < 2.0:
                print(f"  FAIL: {closest[0]:.2f} A is shorter than any real "
                      "intermolecular contact. The receptor and the ligand "
                      "are not in the same frame -- almost always because "
                      "they came from different template structures. Every "
                      "receptor-contact column computed from them is "
                      "meaningless.")

    lining = []
    for r in residues:
        d = min(math.dist((0.0, 0.0, 0.0),
                          (max(0.0, abs(x - cx) - hx),
                           max(0.0, abs(y - cy) - hy),
                           max(0.0, abs(z - cz) - hz)))
                for x, y, z in r["atoms"])
        if d <= a.lining:
            lining.append((d, r))
    if not lining:
        print(f"\n  no residue within {a.lining} A of the box. Check the box.")
        return

    WATERS = {"HOH", "WAT", "DOD", "H2O"}

    def kind(r):
        if r["resname"] in WATERS:
            return "water"
        return "protein" if r["resname"] in THREE_TO_ONE else "hetero"

    counts = Counter(kind(r) for _, r in lining)
    prot_lining = [(d, r) for d, r in lining if kind(r) == "protein"]
    print(f"\n--- residues lining the box (within {a.lining} A) ---")
    print(f"  {len(lining)} total: "
          + ", ".join(f"{n} {k}" for k, n in sorted(counts.items())))
    print(f"  COUNT TO QUOTE: {len(prot_lining)} unique protein residues "
          f"(waters and heteroatoms excluded)")
    if not prot_lining:
        return
    by_prot = Counter(r["protomer"] for _, r in prot_lining)
    for pm, n in sorted(by_prot.items()):
        rs = sorted(r["resnum"] for _, r in prot_lining if r["protomer"] == pm)
        chs = sorted({r["chain"] for _, r in prot_lining
                      if r["protomer"] == pm})
        print(f"    copy {pm} (chain {'/'.join(repr(c) for c in chs)}): "
              f"{n} residues ({100.0 * n / len(prot_lining):.0f}%), "
              f"numbers {rs[0]}-{rs[-1]}")
    het = sorted({(r["chain"], r["resnum"], r["resname"])
                  for _, r in lining if kind(r) == "hetero"})
    if het:
        print("    heteroatoms in the box: "
              + " ".join(f"{nm}{n}[{c}]" for c, n, nm in het))
    if a.list_lining:
        for pm in sorted(by_prot):
            rs = sorted((r["chain"], r["resnum"], r["resname"])
                        for _, r in prot_lining if r["protomer"] == pm)
            print(f"    copy {pm}: "
                  + " ".join(f"{nm}{n}[{c}]" for c, n, nm in rs))

    print()
    if len(by_prot) >= 2 and min(by_prot.values()) >= 3:
        print(f"  READING: the box straddles an interface -- {len(by_prot)} "
              f"copies contribute protein residues, the smallest "
              f"{min(by_prot.values())}.")
    elif n_copies >= 2:
        print("  READING: more than one copy is present, but only one lines "
              "the box, so this box is inside a single copy.")
    else:
        print("  READING: only one copy of the protein is present, so this "
              "box cannot show an interface even if the real site is one.")


if __name__ == "__main__":
    main()

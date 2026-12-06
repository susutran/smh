#!/usr/bin/env python3
"""
Verify stage-2 receptor prep. Read-only by default.

Answers, for one prepared target:
  1. Do the receptor files exist and are they non-empty?
  2. Did stripping work (no waters/buffer left, protein intact)?
  3. Is the box on a real pocket, and does the crystal ligand fit inside it?
  4. Is there exactly ONE copy of the autobox ligand? (More than one copy
     makes 2protein.py average their coordinates, putting the box center
     between two sites -- the single worst silent failure in this pipeline.)

Usage:
  python3 src/check_receptor.py data/ESR1/1XP1.cif -s data/ESR1/1XP1_receptor
  python3 src/check_receptor.py data/ESR1/1XP1.cif -s data/ESR1/1XP1_receptor --rerun

--rerun re-runs src/2protein.py into a scratch stem and diffs the box against
the committed one. It never overwrites the existing receptor files.

Exit code 0 = all checks pass, 1 = at least one FAIL, 0 with WARN lines = look.
"""

import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import gemmi

FAILS = []
WARNS = []


def ok(msg):
    print(f"  [ok]   {msg}")


def warn(msg):
    WARNS.append(msg)
    print(f"  [WARN] {msg}")


def fail(msg):
    FAILS.append(msg)
    print(f"  [FAIL] {msg}")


JUNK_WATER = {"HOH", "DOD", "WAT"}


def heavy_atoms(res):
    return [(a.pos.x, a.pos.y, a.pos.z) for a in res if a.element.name != "H"]


def read_coords(path):
    """Heavy-atom coordinates from a PDB or SDF file."""
    pts = []
    if path.suffix.lower() == ".sdf":
        for line in path.read_text().splitlines():
            parts = line.split()
            if len(parts) >= 4:
                try:
                    x, y, z = float(parts[0]), float(parts[1]), float(parts[2])
                except ValueError:
                    continue
                el = parts[3]
                if len(el) <= 2 and el[0].isalpha() and el != "H":
                    pts.append((x, y, z))
    else:
        st = gemmi.read_structure(str(path))
        for chain in st[0]:
            for res in chain:
                pts.extend(heavy_atoms(res))
    return pts


def main():
    p = argparse.ArgumentParser()
    p.add_argument("structure", type=Path, help="original mmCIF/PDB")
    p.add_argument("-s", "--stem", type=Path, required=True,
                   help="receptor output stem, e.g. data/ESR1/1XP1_receptor")
    p.add_argument("--autobox-ligand", default=None,
                   help="HET residue name used for the box (default: read from box.json)")
    p.add_argument("--rerun", action="store_true",
                   help="also re-run src/2protein.py into a temp dir and diff the box")
    p.add_argument("--prep-script", type=Path, default=Path("src/2protein.py"))
    args = p.parse_args()

    stem = args.stem
    rec_pdb = stem.with_suffix(".pdb")
    box_json = stem.with_name(stem.name + "_box.json")
    lig_pdb = stem.with_name(stem.name + "_ligand.pdb")

    print("=== 1. files exist ===")
    if not args.structure.is_file():
        fail(f"input structure missing: {args.structure}")
        return 1
    ok(f"input {args.structure} ({args.structure.stat().st_size} bytes)")

    for label, f in (("receptor", rec_pdb), ("box", box_json), ("native ligand", lig_pdb)):
        if not f.is_file():
            fail(f"{label} missing: {f}  -> stage 2 never ran, or ran with a different -o stem")
        elif f.stat().st_size == 0:
            fail(f"{label} is 0 bytes: {f}")
        else:
            ok(f"{label} {f} ({f.stat().st_size} bytes)")
    if FAILS:
        print("\nstage 2 output incomplete; re-run it before anything else:")
        print(f"  sbatch sbatch/2protein.sbatch {args.structure} -o {stem}")
        return 1

    box = json.loads(box_json.read_text())
    lig_name = args.autobox_ligand
    if lig_name is None:
        src = box.get("source", "")
        if src.startswith("autobox:"):
            lig_name = src.split(":", 1)[1].split()[0]

    print("\n=== 2. original structure ===")
    st_in = gemmi.read_structure(str(args.structure))
    st_in.setup_entities()
    prot_chains, lig_copies, waters = {}, [], 0
    for chain in st_in[0]:
        n_aa = 0
        for res in chain:
            info = gemmi.find_tabulated_residue(res.name)
            if info and info.is_amino_acid():
                n_aa += 1
            elif res.name in JUNK_WATER:
                waters += 1
            elif lig_name and res.name == lig_name:
                lig_copies.append((chain.name, str(res.seqid.num), heavy_atoms(res)))
        if n_aa:
            prot_chains[chain.name] = n_aa
    ok("protein chains: " + ", ".join(f"{c} ({n} aa)" for c, n in prot_chains.items()))
    ok(f"waters: {waters}")
    if lig_name is None:
        warn("could not work out the autobox ligand name; pass --autobox-ligand")
    elif not lig_copies:
        fail(f"autobox ligand {lig_name} not found in {args.structure.name}")
    elif len(lig_copies) > 1:
        fail(f"{len(lig_copies)} copies of {lig_name} "
             f"({', '.join(c + ':' + s for c, s, _ in lig_copies)}). "
             "2protein.py averages ALL copies, so the box center sits between "
             "sites. Re-run stage 2 with --chains for one chain, or pass an "
             "explicit --box-center for the copy you want.")
    else:
        ok(f"exactly one copy of {lig_name} "
           f"(chain {lig_copies[0][0]}, {len(lig_copies[0][2])} heavy atoms)")

    print("\n=== 3. cleaned receptor ===")
    st_rec = gemmi.read_structure(str(rec_pdb))
    st_rec.setup_entities()
    rec_pts, rec_chains, leftover_het, n_h = [], {}, {}, 0
    for chain in st_rec[0]:
        n_aa = 0
        for res in chain:
            info = gemmi.find_tabulated_residue(res.name)
            if info and info.is_amino_acid():
                n_aa += 1
            else:
                leftover_het[res.name] = leftover_het.get(res.name, 0) + 1
            for a in res:
                if a.element.name == "H":
                    n_h += 1
                else:
                    rec_pts.append((a.pos.x, a.pos.y, a.pos.z))
        if n_aa:
            rec_chains[chain.name] = n_aa
    ok("chains kept: " + ", ".join(f"{c} ({n} aa)" for c, n in rec_chains.items()))
    ok(f"heavy atoms: {len(rec_pts)}")
    if n_h:
        warn(f"{n_h} hydrogens in the receptor; 2protein.py is meant to strip them "
             "and let GNINA protonate")
    if leftover_het:
        bad = {k: v for k, v in leftover_het.items() if k in JUNK_WATER}
        if bad:
            fail(f"waters still in the receptor: {bad}")
        else:
            warn(f"non-protein residues kept: {leftover_het} "
                 "(fine if these are deliberate cofactors/metals)")
    else:
        ok("no non-protein residues left")
    total_aa = sum(prot_chains.values())
    kept_aa = sum(rec_chains.values())
    if kept_aa < 0.5 * total_aa:
        fail(f"only {kept_aa}/{total_aa} residues kept; a chain was dropped unintentionally")
    elif kept_aa < total_aa:
        warn(f"{kept_aa}/{total_aa} residues kept (deliberate --chains?)")

    print("\n=== 4. box vs ligand vs pocket ===")
    cx, cy, cz = box["center_x"], box["center_y"], box["center_z"]
    sx, sy, sz = box["size_x"], box["size_y"], box["size_z"]
    print(f"  box center ({cx:.2f}, {cy:.2f}, {cz:.2f})  "
          f"size ({sx:.2f}, {sy:.2f}, {sz:.2f})  vol {sx*sy*sz:.0f} A^3")
    print(f"  source: {box.get('source')}")

    lig_pts = read_coords(lig_pdb)
    if not lig_pts:
        fail(f"no coordinates read from {lig_pdb}")
    else:
        ok(f"native ligand file: {len(lig_pts)} heavy atoms")
        if lig_copies and len(lig_pts) != len(lig_copies[0][2]):
            warn(f"native ligand file has {len(lig_pts)} heavy atoms but the "
                 f"structure copy has {len(lig_copies[0][2])}")
        lcx = sum(a[0] for a in lig_pts) / len(lig_pts)
        lcy = sum(a[1] for a in lig_pts) / len(lig_pts)
        lcz = sum(a[2] for a in lig_pts) / len(lig_pts)
        d = math.dist((cx, cy, cz), (lcx, lcy, lcz))
        if d < 1.0:
            ok(f"box center is on the ligand centroid (offset {d:.2f} A)")
        elif d < 4.0:
            warn(f"box center is {d:.2f} A from the ligand centroid")
        else:
            fail(f"box center is {d:.2f} A from the ligand centroid; the box is "
                 "not on this ligand")
        margins = []
        for i, (lo_c, hi_c, c, s) in enumerate([
                (min(a[0] for a in lig_pts), max(a[0] for a in lig_pts), cx, sx),
                (min(a[1] for a in lig_pts), max(a[1] for a in lig_pts), cy, sy),
                (min(a[2] for a in lig_pts), max(a[2] for a in lig_pts), cz, sz)]):
            margins.append(min(lo_c - (c - s / 2), (c + s / 2) - hi_c))
        if min(margins) < 0:
            fail(f"crystal ligand sticks out of the box (worst margin "
                 f"{min(margins):.2f} A on {'xyz'[margins.index(min(margins))]})")
        elif min(margins) < 2.0:
            warn(f"only {min(margins):.2f} A of clearance between the crystal "
                 "ligand and the box wall; increase --box-padding")
        else:
            ok(f"crystal ligand inside the box, min clearance {min(margins):.2f} A")

        near = sum(1 for q in rec_pts if math.dist(q, (cx, cy, cz)) <= 8.0)
        if near < 50:
            fail(f"only {near} receptor heavy atoms within 8 A of the box center; "
                 "the box is in bulk solvent, not a pocket")
        else:
            ok(f"{near} receptor heavy atoms within 8 A of the box center")

        dmin = min(math.dist(l, q) for l in lig_pts for q in rec_pts)
        if dmin < 1.0:
            fail(f"closest receptor atom is {dmin:.2f} A from a crystal-ligand "
                 "atom; the ligand was NOT stripped from the receptor. Every "
                 "docked pose will fail PoseBusters on protein-ligand distance.")
        elif dmin < 2.0:
            warn(f"closest receptor--ligand heavy-atom distance {dmin:.2f} A "
                 "(tight but possible for a 1.8 A structure)")
        else:
            ok(f"closest receptor--ligand heavy-atom distance {dmin:.2f} A")

    if max(sx, sy, sz) > 40:
        warn("box dimension > 40 A: slow, and admits poses outside the site")

    if args.rerun:
        print("\n=== 5. re-run stage 2 and diff the box ===")
        if not args.prep_script.is_file():
            warn(f"{args.prep_script} not found; skipping re-run")
        else:
            with tempfile.TemporaryDirectory() as td:
                new_stem = Path(td) / stem.name
                cmd = [sys.executable, str(args.prep_script), str(args.structure),
                       "-o", str(new_stem)]
                if lig_name:
                    cmd += ["--autobox-ligand", lig_name]
                r = subprocess.run(cmd, capture_output=True, text=True)
                if r.returncode != 0:
                    fail("2protein.py re-run failed:\n" + r.stdout[-2000:] + r.stderr[-2000:])
                else:
                    nb_path = new_stem.with_name(new_stem.name + "_box.json")
                    nb = json.loads(nb_path.read_text())
                    diffs = {k: (box.get(k), nb.get(k)) for k in
                             ("center_x", "center_y", "center_z",
                              "size_x", "size_y", "size_z")
                             if abs(float(box.get(k, 0)) - float(nb.get(k, 0))) > 1e-3}
                    if diffs:
                        fail(f"re-run produced a different box: {diffs} -- the "
                             "committed receptor files are stale or were made with "
                             "different flags")
                    else:
                        ok("re-run reproduces the committed box exactly")
                    nr = new_stem.with_suffix(".pdb")
                    old_n, new_n = rec_pdb.stat().st_size, nr.stat().st_size
                    if old_n != new_n:
                        warn(f"re-run receptor PDB is {new_n} bytes vs committed "
                             f"{old_n}; check the gemmi version")
                    else:
                        ok("re-run receptor PDB is byte-identical in size")

    print("\n=== verdict ===")
    if FAILS:
        print(f"FAIL ({len(FAILS)} problem(s), {len(WARNS)} warning(s))")
        for m in FAILS:
            print("  - " + m.splitlines()[0])
        return 1
    if WARNS:
        print(f"PASS with {len(WARNS)} warning(s) -- read them before trusting the box")
        return 0
    print("PASS -- receptor and box are sane. The box being sane does not mean "
          "docking reproduces the pose; run src/redock_rmsd.py for that.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

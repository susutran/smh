#!/usr/bin/env python3
"""
Redocking RMSD: does GNINA put the native ligand back where the crystal has it?

This is the one number that says whether the box, the receptor and the scoring
are good enough to trust an enrichment benchmark. PoseBusters' own redock mode
also reports an RMSD, but only for poses that survive every other check -- if
nothing survives you get no RMSD at all, which is exactly the hole this fills.

RMSD is heavy-atom, symmetry-corrected (rdMolAlign.CalcRMS), and computed
WITHOUT re-alignment: poses and crystal pose are already in the same frame, so
aligning them would hide a displaced pose.

The crystal ligand usually comes from a PDB file and so has no bond orders.
By default its bond orders are taken from the docked molecule itself
(AssignBondOrdersFromTemplate), which needs no external SMILES and guarantees
the two graphs match. --ref-smiles overrides that if the match fails.

Pass / fail, fixed before looking at the numbers:

  PASS      top-ranked pose <= 2.0 A.  The usual literature criterion.
  MARGINAL  top-ranked pose 2.0-3.0 A, OR some pose <= 2.0 A but not the
            top-ranked one. The box is right; the scoring function is
            mis-ranking. Enrichment work can proceed, but say so in the
            write-up -- it bounds how well the scores can possibly do.
  FAIL      no pose <= 3.0 A. The pose is wrong, not just mis-ranked.
            Treat the setup as broken and do not run production docking.

Usage:
  python3 src/redock_rmsd.py out/redock_AIH.sdf -r data/ESR1/1XP1_receptor_ligand.pdb
  python3 src/redock_rmsd.py out/redock_AIH.sdf -r data/ESR1/AIH_native.sdf --csv out/redock_rmsd.csv
"""

import argparse
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

RDLogger.DisableLog("rdApp.*")

SCORE_PROPS = ["CNNscore", "CNNaffinity", "CNN_VS", "minimizedAffinity",
               "minimizedRMSD", "Affinity"]


def load_ref(path, template):
    """Crystal ligand as an RDKit mol with usable bond orders."""
    suf = path.suffix.lower()
    if suf == ".sdf":
        mol = next(iter(Chem.SDMolSupplier(str(path), removeHs=True, sanitize=True)), None)
        if mol is None:
            mol = next(iter(Chem.SDMolSupplier(str(path), removeHs=True, sanitize=False)), None)
    elif suf in (".pdb", ".ent"):
        mol = Chem.MolFromPDBFile(str(path), removeHs=True, sanitize=False)
    elif suf == ".mol2":
        mol = Chem.MolFromMol2File(str(path), removeHs=True, sanitize=False)
    else:
        sys.exit(f"Error: unsupported reference format: {path}")
    if mol is None:
        sys.exit(f"Error: could not read reference ligand {path}")

    if template is not None:
        try:
            mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
        except Exception as e:
            print(f"NOTE: could not transfer bond orders from the docked molecule "
                  f"to the reference ({e}). Falling back to the reference as read; "
                  f"if RMSD then fails, pass --ref-smiles.", file=sys.stderr)
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        pass
    return Chem.RemoveHs(mol, sanitize=False)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("poses", type=Path, help="docked poses SDF (all modes, in rank order)")
    p.add_argument("-r", "--reference", type=Path, required=True,
                   help="crystal ligand (PDB/SDF/MOL2)")
    p.add_argument("--ref-smiles", default=None,
                   help="SMILES of the crystal ligand; used to set its bond orders "
                        "instead of taking them from the docked molecule")
    p.add_argument("--threshold", type=float, default=2.0, help="PASS cutoff (A)")
    p.add_argument("--marginal", type=float, default=3.0, help="FAIL cutoff (A)")
    p.add_argument("--csv", type=Path, default=None, help="write the per-pose table here")
    p.add_argument("--max-poses", type=int, default=0, help="only the first N poses (0 = all)")
    args = p.parse_args()

    for f in (args.poses, args.reference):
        if not f.is_file():
            sys.exit(f"Error: file not found: {f}")
    if args.poses.stat().st_size == 0:
        sys.exit(f"Error: {args.poses} is 0 bytes -- GNINA wrote nothing. Check "
                 f"logs/3gnina-*.err before anything else.")

    sup = Chem.SDMolSupplier(str(args.poses), removeHs=True, sanitize=True)
    poses, unreadable = [], 0
    for m in sup:
        if m is None:
            unreadable += 1
            continue
        poses.append(m)
        if args.max_poses and len(poses) >= args.max_poses:
            break
    if not poses:
        sys.exit(f"Error: no readable poses in {args.poses} ({unreadable} unparseable)")

    names = {m.GetProp("_Name") if m.HasProp("_Name") else "" for m in poses}
    print(f"poses:      {args.poses} ({len(poses)} readable, {unreadable} unreadable)")
    print(f"reference:  {args.reference}")
    print(f"molecules:  {len(names)} distinct name(s): {sorted(names)}")
    if len(names) > 1:
        print("NOTE: more than one molecule in this file. A redock sanity check "
              "should contain the native ligand only; RMSD is reported per pose "
              "against the single reference regardless.", file=sys.stderr)

    template = None
    if args.ref_smiles:
        template = Chem.MolFromSmiles(args.ref_smiles)
        if template is None:
            sys.exit("Error: --ref-smiles did not parse")
    else:
        template = poses[0]
    ref = load_ref(args.reference, template)

    n_ref = ref.GetNumHeavyAtoms()
    n_pose = poses[0].GetNumHeavyAtoms()
    print(f"heavy atoms: reference {n_ref}, pose {n_pose}")
    if n_ref != n_pose:
        print(f"\nFAIL: the docked molecule ({n_pose} heavy atoms) is not the same "
              f"molecule as the crystal ligand ({n_ref}). RMSD is meaningless.\n"
              "Most likely the redock input SDF was built from a SMILES that is "
              "not the crystal ligand, or the crystal ligand file was truncated.",
              file=sys.stderr)
        return 1
    print(f"ref SMILES:  {Chem.MolToSmiles(ref)}")
    print(f"pose SMILES: {Chem.MolToSmiles(Chem.RemoveHs(poses[0]))}")

    rows, errors = [], 0
    for i, m in enumerate(poses, start=1):
        try:
            rmsd = rdMolAlign.CalcRMS(Chem.RemoveHs(m), ref)
        except Exception as e:
            errors += 1
            rows.append((i, None, {}, str(e)[:60]))
            continue
        props = {k: m.GetProp(k) for k in SCORE_PROPS if m.HasProp(k)}
        rows.append((i, rmsd, props, ""))

    good = [(i, r) for i, r, _, _ in rows if r is not None]
    if not good:
        print("\nFAIL: RMSD could not be computed for any pose "
              f"({errors} errors). First error: {rows[0][3]}\n"
              "Usually a graph mismatch between the reference and the poses. "
              "Pass --ref-smiles with the crystal ligand's SMILES.", file=sys.stderr)
        return 1

    prop_keys = [k for k in SCORE_PROPS if any(k in r[2] for r in rows)]
    hdr = f"{'rank':>5} {'RMSD(A)':>9}" + "".join(f" {k:>16}" for k in prop_keys)
    print("\n" + hdr)
    print("-" * len(hdr))
    for i, r, props, err in rows:
        rs = f"{r:9.3f}" if r is not None else "      err"
        print(f"{i:>5} {rs}" + "".join(f" {props.get(k, '-'):>16}" for k in prop_keys))

    top_rank, top_rmsd = good[0]
    best_rank, best_rmsd = min(good, key=lambda t: t[1])

    print(f"\ntop-ranked pose (rank 1): RMSD {top_rmsd:.3f} A")
    print(f"best pose:                RMSD {best_rmsd:.3f} A at rank {best_rank}")
    print(f"poses <= {args.threshold} A:           "
          f"{sum(1 for _, r in good if r <= args.threshold)}/{len(good)}")

    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with open(args.csv, "w") as fh:
            fh.write("rank,rmsd," + ",".join(prop_keys) + "\n")
            for i, r, props, _ in rows:
                fh.write(f"{i},{'' if r is None else f'{r:.4f}'}," +
                         ",".join(props.get(k, "") for k in prop_keys) + "\n")
        print(f"table -> {args.csv}")

    print("\n=== verdict ===")
    if top_rmsd <= args.threshold:
        print(f"PASS: top-ranked pose is {top_rmsd:.2f} A (<= {args.threshold} A). "
              "Box, receptor and scoring are good enough to proceed.")
        return 0
    if best_rmsd <= args.threshold:
        print(f"MARGINAL: the right pose is there (rank {best_rank}, "
              f"{best_rmsd:.2f} A) but rank 1 is {top_rmsd:.2f} A. The box is "
              "right; GNINA is mis-ranking.\n"
              "  -> This is a scoring limitation, not a setup bug. Proceed with "
              "the enrichment benchmark, report the redock top-1 RMSD in the "
              "methods, and consider reporting best-of-N as well.")
        return 0
    if top_rmsd <= args.marginal:
        print(f"MARGINAL: top-ranked pose {top_rmsd:.2f} A, best {best_rmsd:.2f} A. "
              "Borderline. Try the fixes below before production docking.")
    else:
        print(f"FAIL: best pose is {best_rmsd:.2f} A (> {args.marginal} A). "
              "The setup is wrong, not just mis-ranked.")
    print("""
Work through these in order; stop when the RMSD moves:

 1. Box. Confirm `python3 src/check_receptor.py <cif> -s <stem>` is clean.
    Then confirm what GNINA actually used: smh.sh passes
    --autobox_ligand <stem>_ligand.pdb, so <stem>_box.json is NOT what docked.
    A stale or wrong _ligand.pdb silently moves the box. Re-run the redock with
    --center_x/--center_y/--center_z and --size_* from box.json and compare.
 2. Search effort. The default --exhaustiveness 8 is low for a flexible
    ligand. Re-run with --exhaustiveness 32 --num_modes 20. If RMSD drops,
    it was sampling, and production runs need the higher setting (and a
    time/ligand re-measurement).
 3. Receptor. A side chain in the wrong rotamer blocks the native pose. Check
    whether the pocket residues are intact and whether any were stripped as
    HET (check_receptor.py reports kept vs total residues). GNINA docks rigid,
    so a clashing side chain cannot move out of the way.
 4. Ligand identity and chirality. Compare the two SMILES printed above. If
    the docked molecule came from a SMILES rather than from the crystal
    coordinates, a flipped stereocenter makes the native pose unreachable.
    For a redock control, dock the crystal ligand's own SDF.
 5. Protonation. GNINA protonates internally, but a ligand prepped at the
    wrong pH (1ligands.py) can lose the charge that anchors the pose.
 6. Only if 1-5 are clean: the pocket may genuinely need flexible side chains
    (--flexdist_ligand), or this template is a poor choice. Pick another
    co-crystal structure of the same target and redock there.
""")
    return 0


if __name__ == "__main__":
    sys.exit(main())

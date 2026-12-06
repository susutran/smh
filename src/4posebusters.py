#!/usr/bin/env python3
"""
Stage 4: PoseBusters physical-plausibility filtering.

Docking scores do not check whether a pose is physically possible. GNINA will
happily return a high-CNN-score pose with a distorted ring, an impossible bond
angle, or atoms overlapping the protein. PoseBusters catches those.

Reads the docked SDF, runs PoseBusters in redock mode when a reference ligand
is supplied (adds an RMSD check against the crystal pose) or dock mode
otherwise, and writes:

  <out>_passed.sdf   poses that pass every GATING check
  <out>_report.csv   per-pose, per-check results (every column, nothing dropped)
  <out>_summary.txt  failure counts, and which checks were excluded and why

Not every boolean column PoseBusters returns is a statement about whether a
pose is physically possible, so pb_valid does not simply AND all of them:

  - rmsd_<=_2A is agreement with a crystal reference. A production screen has
    no reference, and a 3 A pose can be perfectly valid physically.
  - most_extreme_clash_protein and the other most_extreme_/number_ columns are
    measurements that full_report=True adds. Some are boolean-typed. The 1XP1
    crystal pose has zero clashes and still comes back False on that one.
  - not_too_far_away_waters and the cofactor equivalents come back False, not
    null, when the receptor contains no waters or cofactors -- which is exactly
    what 2protein.py produces. Left in, they fail every pose of every run.

Both are still in the report and the summary; they just do not gate. --strict
restores the old AND-everything behaviour, which passes nothing on a stripped
receptor. This was found on the ESR1/1XP1 redock: 0/9 poses passed while the
top-ranked pose was 0.73 A from the crystal pose.

Exit code is 0 as long as the run completed, even if nothing passed -- a 0%
pass rate is a real and informative result, usually about the receptor or box
rather than the ligands.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

try:
    from posebusters import PoseBusters
except ImportError:
    sys.exit("Error: posebusters not installed in this container.\n"
             "Rebuild prep.sif with posebusters in containers/prep.def.")


# Checks that compare the pose against a receptor component. If the receptor
# has no such component, PoseBusters returns False rather than null, so leaving
# these in pb_valid fails every pose. Maps check name -> what it needs.
VACUOUS_WITHOUT = {
    "not_too_far_away_organic_cofactors": "organic cofactors",
    "not_too_far_away_inorganic_cofactors": "inorganic cofactors",
    "not_too_far_away_waters": "waters",
    "minimum_distance_to_organic_cofactors": "organic cofactors",
    "minimum_distance_to_inorganic_cofactors": "inorganic cofactors",
    "minimum_distance_to_waters": "waters",
    "volume_overlap_with_organic_cofactors": "organic cofactors",
    "volume_overlap_with_inorganic_cofactors": "inorganic cofactors",
    "volume_overlap_with_waters": "waters",
}

# full_report=True adds per-pose MEASUREMENTS alongside the checks. Some are
# boolean-typed, so a dtype test alone cannot tell them from a verdict, and
# ANDing them is wrong. Verified on the 1XP1 crystal pose, 2026-12-06:
# number_clashes = 0 and minimum_distance_to_protein = True, yet
# most_extreme_clash_protein = False. The crystal pose fails its own filter.
MEASUREMENT_PREFIXES = (
    "most_extreme_", "number_", "num_", "shortest_", "longest_",
    "molecule", "position",
)

WATER_NAMES = {"HOH", "DOD", "WAT"}
# Monatomic ions and the like; anything else non-protein counts as organic.
INORGANIC_NAMES = {
    "NA", "K", "MG", "CA", "ZN", "MN", "CD", "NI", "CO", "CU", "FE", "HG",
    "CL", "BR", "IOD", "F", "SO4", "PO4", "NO3", "ACT", "CO3",
}
AA3 = set(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR "
    "TRP TYR VAL MSE SEC PYL ASX GLX UNK".split()
)


def receptor_components(path):
    """Which component classes a receptor PDB actually contains."""
    if path is None:
        return set()
    present = set()
    for line in path.read_text(errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[17:20].strip().upper()
        if name in AA3:
            continue
        if name in WATER_NAMES:
            present.add("waters")
        elif name in INORGANIC_NAMES:
            present.add("inorganic cofactors")
        else:
            present.add("organic cofactors")
    return present


def parse_args():
    p = argparse.ArgumentParser(description="Filter docked poses by physical validity.")
    p.add_argument("poses", type=Path, help="Docked poses (SDF)")
    p.add_argument("-p", "--protein", type=Path, default=None,
                   help="Receptor PDB. Required for protein-ligand checks; "
                        "without it only intramolecular checks run.")
    p.add_argument("-r", "--reference", type=Path, default=None,
                   help="Crystal ligand (SDF/PDB). Enables redock mode + RMSD.")
    p.add_argument("-o", "--output", type=Path, default=None,
                   help="Output stem (default: <poses stem>_pb)")
    p.add_argument("--rmsd-threshold", type=float, default=2.0,
                   help="RMSD cutoff in redock mode (default: 2.0 A)")
    p.add_argument("--top-n", type=int, default=0,
                   help="Only check the first N poses per molecule (0 = all)")
    p.add_argument("--keep-failed", action="store_true",
                   help="Also write the failing poses to <out>_failed.sdf")
    p.add_argument("--strict", action="store_true",
                   help="Put every boolean column into pb_valid, including the "
                        "RMSD criterion and checks against absent receptor "
                        "components. Almost always passes nothing; for debugging.")
    p.add_argument("--ignore-check", action="append", default=[], metavar="NAME",
                   help="Exclude this check from pb_valid (repeatable)")
    return p.parse_args()


def main():
    args = parse_args()

    if not args.poses.is_file():
        sys.exit(f"Error: file not found: {args.poses}")
    for f in (args.protein, args.reference):
        if f is not None and not f.is_file():
            sys.exit(f"Error: file not found: {f}")

    # Mode selection drives which checks run. Be explicit about it -- "dock"
    # silently skips the RMSD check, which is the one people assume they got.
    if args.reference:
        mode = "redock"
    elif args.protein:
        mode = "dock"
    else:
        mode = "mol"
        print("WARNING: no --protein given. Running intramolecular checks only; "
              "clashes with the receptor will NOT be detected.", file=sys.stderr)

    out_stem = args.output or args.poses.with_name(args.poses.stem + "_pb")
    out_stem = Path(out_stem)
    out_stem.parent.mkdir(parents=True, exist_ok=True)

    supplier = Chem.SDMolSupplier(str(args.poses), removeHs=False, sanitize=True)
    mols, skipped = [], 0
    per_mol = {}
    for mol in supplier:
        if mol is None:
            skipped += 1
            continue
        if args.top_n:
            name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
            per_mol[name] = per_mol.get(name, 0) + 1
            if per_mol[name] > args.top_n:
                continue
        mols.append(mol)

    if not mols:
        sys.exit(f"Error: no readable poses in {args.poses} ({skipped} unparseable)")

    print(f"poses:     {args.poses} ({len(mols)} loaded, {skipped} unreadable)")
    print(f"mode:      {mode}")
    print(f"protein:   {args.protein or 'none'}")
    print(f"reference: {args.reference or 'none'}", flush=True)

    buster = PoseBusters(config=mode)
    df = buster.bust(mols,
                     mol_true=str(args.reference) if args.reference else None,
                     mol_cond=str(args.protein) if args.protein else None,
                     full_report=True)

    # Boolean check columns only; the rest are metadata/measurements.
    all_bool = [c for c in df.columns if df[c].dtype == bool]
    if not all_bool:
        sys.exit("Error: PoseBusters returned no boolean checks. Version mismatch?")

    # Not every boolean column is a statement about whether a pose is
    # physically possible, and ANDing all of them gates out valid poses.
    # Verified on the ESR1/1XP1 redock, 2026-12-06: 0/9 poses passed, and
    # every one of the nine failures came from this list, not from the poses.
    present = receptor_components(args.protein)
    print(f"receptor contains: {', '.join(sorted(present)) or 'protein only'}")

    check_cols, excluded = [], []
    for c in all_bool:
        why = None
        if c == "pb_valid":
            # We write this column ourselves and it survives a CSV round-trip,
            # so a re-read would AND it with itself.
            why = "our own verdict column"
        elif "rmsd" in c.lower():
            # Redock criterion: agreement with a crystal reference, which a
            # production screen does not have. A 3 A pose can be perfectly
            # valid physically; this would fail it.
            why = "redock criterion, not a validity check"
        elif c == "mol_true_loaded" and mode != "redock":
            # No reference molecule was given, so "did the reference load" is
            # False for every pose. In dock mode -- the production path -- this
            # alone made pb_valid False and passed.sdf empty for every screen.
            why = "no reference given in this mode"
        elif c == "mol_cond_loaded" and args.protein is None:
            why = "no receptor given in this mode"
        elif c.startswith(MEASUREMENT_PREFIXES):
            why = "a measurement, not a verdict"
        elif c in VACUOUS_WITHOUT.keys() and VACUOUS_WITHOUT[c] not in present:
            # PoseBusters returns False, not null, when asked to compare the
            # pose against something the receptor does not contain. A receptor
            # stripped of waters and cofactors -- what 2protein.py produces --
            # therefore fails these on every pose of every run.
            why = f"receptor has no {VACUOUS_WITHOUT[c]}"
        if why:
            excluded.append((c, why))
        else:
            check_cols.append(c)

    if args.strict:
        check_cols, excluded = all_bool, []
    if not check_cols:
        sys.exit("Error: every boolean column was excluded. Use --strict to see why.")

    for c in args.ignore_check:
        if c in check_cols:
            check_cols.remove(c)
            excluded.append((c, "--ignore-check"))

    df["pb_valid"] = df[check_cols].all(axis=1)

    report_path = out_stem.with_name(out_stem.name + "_report.csv")
    df.to_csv(report_path)

    passed_idx = [i for i, ok in enumerate(df["pb_valid"].tolist()) if ok]
    passed_path = out_stem.with_name(out_stem.name + "_passed.sdf")
    with Chem.SDWriter(str(passed_path)) as w:
        for i in passed_idx:
            m = mols[i]
            m.SetProp("pb_valid", "True")
            w.write(m)

    if args.keep_failed:
        failed_path = out_stem.with_name(out_stem.name + "_failed.sdf")
        with Chem.SDWriter(str(failed_path)) as w:
            for i, ok in enumerate(df["pb_valid"].tolist()):
                if not ok:
                    fails = [c for c in check_cols if not df.iloc[i][c]]
                    mols[i].SetProp("pb_failed_checks", ";".join(fails))
                    w.write(mols[i])
        print(f"failed poses  -> {failed_path}")

    n_pass = len(passed_idx)
    summary_lines = [
        f"input:  {args.poses}",
        f"mode:   {mode}",
        f"poses:  {len(mols)}",
        f"passed: {n_pass} ({100 * n_pass / len(mols):.1f}%)",
        f"failed: {len(mols) - n_pass}",
        f"checks in pb_valid: {len(check_cols)} of {len(all_bool)} boolean columns",
        "",
        "failures by check:",
    ]
    for col in check_cols:
        n_fail = int((~df[col]).sum())
        if n_fail:
            summary_lines.append(f"  {col:<42} {n_fail:>6}")

    if excluded:
        summary_lines += ["", "excluded from pb_valid (reported, not gating):"]
        for col, why in excluded:
            n_fail = int((~df[col]).sum()) if col in df.columns else 0
            summary_lines.append(f"  {col:<42} {n_fail:>6}  {why}")

    # Report the redock RMSD even though it does not gate validity.
    for col in (c for c in df.columns if "rmsd" in c.lower()):
        s = pd.to_numeric(df[col], errors="coerce").dropna()
        if len(s):
            summary_lines.append(
                f"\n{col}: rank-1 {s.iloc[0]:.3f}, best {s.min():.3f}")

    summary = "\n".join(summary_lines)
    summary_path = out_stem.with_name(out_stem.name + "_summary.txt")
    summary_path.write_text(summary + "\n")

    print()
    print(summary)
    print(f"\nreport  -> {report_path}")
    print(f"passed  -> {passed_path}")

    if n_pass == 0:
        print("\nWARNING: nothing passed. Run the crystal ligand through this "
              "same command before blaming the poses:\n"
              f"  python3 {sys.argv[0]} <native>.sdf -p {args.protein} "
              "-o out/crystal_control\n"
              "If the crystal pose does not pass either, the filter is "
              "miscalibrated for this receptor and says nothing about the poses. "
              "If it does pass, check the receptor file and the docking box -- a "
              "misplaced box fails every pose on protein-ligand distance checks.",
              file=sys.stderr)

    return 0


if __name__ == "__main__":
    sys.exit(main())

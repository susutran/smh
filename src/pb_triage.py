#!/usr/bin/env python3
"""
Explain a PoseBusters run that passed nothing.

out/redock_AIH_pb_passed.sdf is 0 bytes. The report CSV from the same run
already says why, per pose and per check -- this just reads it. No re-run, no
GPU, seconds.

Usage:
  python3 src/pb_triage.py out/redock_AIH_pb_report.csv
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

# Any check whose name starts with one of these compares the pose against the
# receptor, so a failure points at the receptor or the box, not at the ligand.
# Match on prefixes: PoseBusters suffixes most of them per component
# (not_too_far_away_waters, minimum_distance_to_organic_cofactors, ...), and an
# exact-name set silently misclassifies every suffixed variant.
SETUP_PREFIXES = (
    "minimum_distance_to",
    "volume_overlap_with",
    "not_too_far_away",
)

# full_report=True adds measurements next to the checks, and some are
# boolean-typed, so dtype alone cannot tell them apart. They are not verdicts:
# the 1XP1 crystal pose has number_clashes = 0 and minimum_distance_to_protein
# True, yet most_extreme_clash_protein False.
MEASUREMENT_PREFIXES = (
    "most_extreme_", "number_", "num_", "shortest_", "longest_",
    "molecule", "position",
)

# Columns that say nothing about whether a pose is physically possible.
# Keep them out of the verdict so they do not look like real failures.
#   pb_valid        4posebusters.py's own verdict, round-tripped through the CSV
#   *rmsd*          agreement with a crystal reference, a redock criterion only
#
# Checks against a receptor component the receptor does not contain come back
# False rather than null, so they fail every pose. We cannot see the receptor
# from the CSV alone, so they are flagged rather than dropped.
VACUOUS_WITHOUT_COMPONENT = (
    "not_too_far_away_organic_cofactors",
    "not_too_far_away_inorganic_cofactors",
    "not_too_far_away_waters",
)


def is_setup(col):
    return col.startswith(SETUP_PREFIXES)


# "did the reference load" is False for every pose of a dock-mode run, because
# no reference was given. It is an input-status flag, not a pose verdict.
INPUT_FLAGS = ("mol_true_loaded", "mol_cond_loaded")


def is_gating(col):
    return (col != "pb_valid"
            and col not in INPUT_FLAGS
            and "rmsd" not in col.lower()
            and not col.startswith(MEASUREMENT_PREFIXES))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("report", type=Path, help="<stem>_pb_report.csv")
    args = p.parse_args()

    if not args.report.is_file():
        sys.exit(f"Error: not found: {args.report}")
    if args.report.stat().st_size == 0:
        sys.exit(f"Error: {args.report} is 0 bytes -- the PoseBusters job died "
                 "before writing anything. Read logs/4pb-*.err instead.")

    df = pd.read_csv(args.report, index_col=0)
    print(f"report: {args.report}  ({len(df)} rows, {len(df.columns)} columns)")

    bool_cols = [c for c in df.columns if df[c].dtype == bool]
    if not bool_cols:
        # Booleans sometimes survive a CSV round-trip as object/True-False text.
        for c in df.columns:
            vals = set(str(v) for v in df[c].dropna().unique())
            if vals and vals <= {"True", "False"}:
                df[c] = df[c].astype(str) == "True"
                bool_cols.append(c)
    if not bool_cols:
        sys.exit("Error: no boolean check columns in this CSV. Wrong file?")

    gating = [c for c in bool_cols if is_gating(c)]
    non_gating = [c for c in bool_cols if not is_gating(c)]
    print(f"boolean columns: {len(bool_cols)}  "
          f"({len(gating)} real checks, {len(non_gating)} not validity checks)")
    if non_gating:
        print("  not validity checks, ignored in the verdict below: "
              + ", ".join(non_gating))

    valid = df[gating].all(axis=1)
    print(f"passed every real check: {int(valid.sum())}/{len(df)}")

    rmsd_cols = [c for c in df.columns if "rmsd" in c.lower()
                 and c not in bool_cols]
    if rmsd_cols:
        print("\nRMSD columns present (this WAS a redock-mode run):")
        for c in rmsd_cols:
            s_ = pd.to_numeric(df[c], errors="coerce").dropna()
            if len(s_):
                print(f"  {c}: rank-1 {s_.iloc[0]:.3f}  best {s_.min():.3f}  n={len(s_)}")
            else:
                print(f"  {c}: no numeric values")
    elif any("rmsd" in c.lower() for c in bool_cols):
        print("\nOnly a boolean RMSD criterion is present, no numeric RMSD. "
              "Use src/redock_rmsd.py for the number.")
    else:
        print("\nNo RMSD column: this was a dock-mode run (no -r reference), so no "
              "RMSD was ever computed. Use src/redock_rmsd.py.")

    print("\nfailures by check (worst first):")
    fails = sorted(((c, int((~df[c]).sum())) for c in gating), key=lambda t: -t[1])
    any_fail = False
    for c, n in fails:
        if not n:
            continue
        any_fail = True
        tag = "  <-- receptor/box, not the ligand" if is_setup(c) else ""
        if c in VACUOUS_WITHOUT_COMPONENT and n == len(df):
            tag = ("  <-- VACUOUS if the receptor has no waters/cofactors; "
                   "PoseBusters returns False, not null")
        print(f"  {c:<46} {n:>5}/{len(df)}{tag}")
    if not any_fail:
        print("  none -- every real check passed on every pose")
    for c in non_gating:
        n = int((~df[c]).sum())
        if n:
            print(f"  {c:<46} {n:>5}/{len(df)}  (not a validity check)")

    blockers = [c for c, n in fails if n == len(df)]
    vacuous = [c for c in blockers if c in VACUOUS_WITHOUT_COMPONENT]
    real_blockers = [c for c in blockers if c not in VACUOUS_WITHOUT_COMPONENT]

    if vacuous:
        print(f"\nFailed on every pose but probably vacuous: {vacuous}")
        print("These compare the pose against receptor waters or cofactors. If the\n"
              "receptor was stripped of both -- which is what 2protein.py does --\n"
              "PoseBusters returns False rather than null and they fail every pose\n"
              "of every run. Confirm with:\n"
              "  grep -c HETATM <receptor.pdb>\n"
              "If that is 0, these are artifacts. 4posebusters.py excludes them\n"
              "from pb_valid automatically; an older report will still show them.")

    if real_blockers:
        print(f"\nChecks that failed on EVERY pose: {real_blockers}")
        if any(is_setup(c) for c in real_blockers):
            print("At least one is a receptor/box check. A ligand problem does not\n"
                  "fail every pose identically; a misplaced box or a receptor that\n"
                  "still contains the co-crystal ligand does.\n"
                  "  -> run src/check_receptor.py next")
        else:
            print("These are intramolecular checks, so the problem is the input\n"
                  "ligand geometry (stage 1), not the receptor.\n"
                  "  -> look at how the redock input SDF was built; a redock\n"
                  "     control should use the crystal ligand's own coordinates")

    if not blockers and not valid.any():
        print("\nNo single check failed every pose, yet nothing passed everything. "
              "Each pose fails a different check -- look at the per-pose rows.")

    partial = [(c, n) for c, n in fails if 0 < n < len(df) and is_setup(c)]
    if partial:
        print("\nSome poses fail a receptor-contact check and some do not: "
              + ", ".join(f"{c} ({n}/{len(df)})" for c, n in partial))
        print("That pattern is about individual poses, not the setup. But the\n"
              "cutoff may simply be tight for this structure: run PoseBusters on\n"
              "the CRYSTAL ligand against the same receptor as a control. If the\n"
              "crystal pose fails the same check, the filter is miscalibrated here\n"
              "and these failures say nothing about pose quality:\n"
              "  python3 src/4posebusters.py data/<T>/<lig>_native.sdf \\\n"
              "      -p data/<T>/<stem>.pdb -o out/crystal_control\n"
              "(an SDF, not the _ligand.pdb: this reads poses with RDKit's SDF\n"
              " reader. obabel -ipdb <lig>.pdb -osdf -O <lig>_native.sdf)")

    return 0


if __name__ == "__main__":
    sys.exit(main())

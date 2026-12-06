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

# Checks that point at the receptor or the box rather than at the ligand.
SETUP_CHECKS = {
    "minimum_distance_to_protein",
    "minimum_distance_to_organic_cofactors",
    "minimum_distance_to_inorganic_cofactors",
    "minimum_distance_to_waters",
    "volume_overlap_with_protein",
    "volume_overlap_with_organic_cofactors",
    "volume_overlap_with_inorganic_cofactors",
    "volume_overlap_with_waters",
    "not_too_far_away",
}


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

    print(f"checks: {len(bool_cols)}")
    valid = df[bool_cols].all(axis=1)
    print(f"passed every check: {int(valid.sum())}/{len(df)}")

    rmsd_cols = [c for c in df.columns if "rmsd" in c.lower()]
    if rmsd_cols:
        print("\nRMSD columns present (this WAS a redock-mode run):")
        for c in rmsd_cols:
            s = pd.to_numeric(df[c], errors="coerce").dropna()
            if len(s):
                print(f"  {c}: min {s.min():.3f}  rank-1 {s.iloc[0]:.3f}  n={len(s)}")
            else:
                print(f"  {c}: no numeric values")
    else:
        print("\nNo RMSD column: this was a dock-mode run (no -r reference), so no "
              "RMSD was ever computed. Use src/redock_rmsd.py.")

    print("\nfailures by check (worst first):")
    fails = sorted(((c, int((~df[c]).sum())) for c in bool_cols),
                   key=lambda t: -t[1])
    any_fail = False
    for c, n in fails:
        if not n:
            continue
        any_fail = True
        tag = "  <-- SETUP (receptor/box), not the ligand" if c in SETUP_CHECKS else ""
        print(f"  {c:<46} {n:>5}/{len(df)}{tag}")
    if not any_fail:
        print("  none -- every check passed on every pose")

    blockers = [c for c, n in fails if n == len(df)]
    if blockers:
        print(f"\nChecks that failed on EVERY pose: {blockers}")
        if any(c in SETUP_CHECKS for c in blockers):
            print("At least one is a receptor/box check. A ligand problem does not "
                  "fail every pose identically; a misplaced box or a receptor that "
                  "still contains the co-crystal ligand does.\n"
                  "  -> run src/check_receptor.py next")
        else:
            print("These are intramolecular checks, so the problem is the input "
                  "ligand geometry (stage 1), not the receptor.\n"
                  "  -> look at how the redock input SDF was built; a redock "
                  "control should use the crystal ligand's own coordinates")

    near = (df[bool_cols].sum(axis=1) == len(bool_cols) - 1)
    if near.any() and not valid.any():
        one_off = {}
        for i in df.index[near]:
            for c in bool_cols:
                if not df.loc[i, c]:
                    one_off[c] = one_off.get(c, 0) + 1
        print(f"\n{int(near.sum())} pose(s) failed exactly one check: {one_off}")
        print("If that check is cosmetic for your purpose, pb_valid is too strict "
              "a gate -- 4posebusters.py ANDs every boolean column, including "
              "diagnostics that full_report=True adds.")

    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/bin/bash
#SBATCH --job-name=smh_2check
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=logs/2check-%j.out
#SBATCH --error=logs/2check-%j.err
#
# Sanity check for the ESR1/1XP1 redock. CPU only, no GPU, ~1 minute.
# Runs all three checks and prints one report you can paste back.
#
# It is small enough to run on the login node instead:
#
#   cd ~/smh
#   apptainer exec --bind "$PWD:$PWD" containers/prep.sif bash -c '
#     python3 src/pb_triage.py      out/redock_AIH_pb_report.csv
#     python3 src/check_receptor.py data/ESR1/1XP1.cif -s data/ESR1/1XP1_receptor --rerun
#     python3 src/redock_rmsd.py    out/redock_AIH.sdf -r data/ESR1/1XP1_receptor_ligand.pdb --csv out/redock_AIH_rmsd.csv'
#
# As a job:
#   sbatch sbatch/2check.sbatch
#   sbatch sbatch/2check.sbatch data/MAPK1/<x>.cif data/MAPK1/<x>_receptor out/<poses>.sdf

set -uo pipefail   # deliberately not -e: every check should run even if one fails

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
PREP_SIF="${SMH_PREP_SIF:-$REPO/containers/prep.sif}"

STRUCTURE="${1:-data/ESR1/1XP1.cif}"
STEM="${2:-data/ESR1/1XP1_receptor}"
POSES="${3:-out/redock_AIH.sdf}"
PB_REPORT="${4:-out/redock_AIH_pb_report.csv}"

[[ -f "$PREP_SIF" ]] || { echo "ERROR: container not found: $PREP_SIF" >&2; exit 1; }
mkdir -p "$REPO/logs"
cd "$REPO" || exit 1

run() { apptainer exec --bind "$REPO:$REPO" "$PREP_SIF" python3 "$@"; }

echo "=== smh redock sanity check ==="
echo "node:      $(hostname)"
echo "repo:      $REPO"
echo "commit:    $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo n/a)"
echo "structure: $STRUCTURE"
echo "stem:      $STEM"
echo "poses:     $POSES"
echo "started:   $(date -Is)"

echo
echo "### 0. what is actually on disk"
ls -l "$STEM".pdb "$STEM"_box.json "$STEM"_ligand.pdb 2>&1
ls -l out/ 2>&1 | head -30
echo
echo "git status (deleted tracked files show as ' D'):"
git -C "$REPO" status --short 2>&1 | head -30

echo
echo "### 1. why PoseBusters passed nothing"
if [[ -f "$PB_REPORT" ]]; then
    run src/pb_triage.py "$PB_REPORT"
else
    echo "no report at $PB_REPORT -- skipping"
fi

echo
echo "### 2. receptor and box"
run src/check_receptor.py "$STRUCTURE" -s "$STEM" --rerun

echo
echo "### 3. redock RMSD vs the crystal ligand"
if [[ -s "$POSES" ]]; then
    run src/redock_rmsd.py "$POSES" -r "${STEM}_ligand.pdb" \
        --csv "${POSES%.sdf}_rmsd.csv"
else
    echo "$POSES is missing or 0 bytes -- GNINA produced nothing. Paste back:"
    echo "  tail -40 logs/3gnina-*.err"
fi

echo
echo "finished:  $(date -Is)"

#!/bin/bash
#SBATCH --job-name=smh_pharmconf
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/pharmconf-%A_%a.out
#SBATCH --error=logs/pharmconf-%A_%a.err
#
# Pharmacophore stage P1b: multi-conformer library for the LOCAL (align-it)
# screen. The hosted pharmit path does not need this -- pharmit generates
# conformers for an uploaded SMILES library itself.
#
# Time one chunk first:
#   sbatch sbatch/pharm_conformers.sbatch \
#       data/litpcba/prepared/ESR1_ant/screen.smi --limit 100
#
# Then the array (2000 molecules per task):
#   SMH_CHUNK_SIZE=2000 sbatch --array=0-9%4 sbatch/pharm_conformers.sbatch \
#       data/litpcba/prepared/ESR1_ant/screen.smi \
#       -o out/pharm/ESR1_ant_confs.sdf
#
# 20 conformers of 10k ligands is 200k structures; the --limit run tells you
# whether 04:00:00 and the array width are right before you commit to it.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
PREP_SIF="${SMH_PREP_SIF:-$REPO/containers/prep.sif}"

if [[ $# -lt 1 ]]; then
    echo "Usage: sbatch $0 <smiles_file> [extra args to pharm_conformers.py]" >&2
    exit 2
fi

INPUT="$1"; shift
[[ "$INPUT" = /* ]] || INPUT="$REPO/$INPUT"

if [[ ! -f "$PREP_SIF" ]]; then
    echo "ERROR: container not found: $PREP_SIF" >&2
    exit 1
fi

mkdir -p "$REPO/logs" "$REPO/out/pharm"

echo "=== smh pharmacophore P1b: conformers ==="
echo "repo:      $REPO"
echo "container: $PREP_SIF"
echo "input:     $INPUT"
echo "task:      ${SLURM_ARRAY_TASK_ID:-none} (chunk ${SMH_CHUNK_SIZE:-0})"
echo "node:      $(hostname)"
echo "started:   $(date -Is)"
echo

apptainer exec \
    --bind "$REPO:$REPO" \
    "$PREP_SIF" \
    python3 "$REPO/src/pharm_conformers.py" "$INPUT" "$@"

echo
echo "finished:  $(date -Is)"

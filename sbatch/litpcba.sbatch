#!/bin/bash
#SBATCH --job-name=smh_litpcba
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/litpcba-%j.out
#SBATCH --error=logs/litpcba-%j.err
#
# LIT-PCBA inventory + screening-set preparation, inside prep.sif so that
# RDKit is available for canonical-SMILES deduplication.
#
# The DOWNLOAD is not here: compute nodes have no outbound network. Run
#   bash src/litpcba_fetch.sh
# on a login node first.
#
# Inventory only (all 15 targets, canonical SMILES -- the slow part, a few
# minutes for ~400k molecules):
#   sbatch sbatch/litpcba.sbatch inventory
#
# Inventory + prepare the chosen targets:
#   sbatch sbatch/litpcba.sbatch prepare ESR1_ant MAPK1
#
# Override the inactive count or seed:
#   SMH_N_INACTIVES=5000 SMH_SEED=20261206 sbatch sbatch/litpcba.sbatch prepare ESR1_ant MAPK1
#
# Both steps are cheap enough to run straight on a login node instead, if
# you skip --canonical:
#   python3 src/litpcba.py inventory data/litpcba/raw

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
PREP_SIF="${SMH_PREP_SIF:-$REPO/containers/prep.sif}"
RAW="${SMH_LITPCBA_RAW:-$REPO/data/litpcba/raw}"
N_INACTIVES="${SMH_N_INACTIVES:-10000}"
SEED="${SMH_SEED:-20261206}"

MODE="${1:-inventory}"; shift || true

if [[ ! -d "$RAW" ]]; then
    echo "ERROR: $RAW not found. Run 'bash src/litpcba_fetch.sh' on a login node first." >&2
    exit 1
fi
if [[ ! -f "$PREP_SIF" ]]; then
    echo "ERROR: container not found: $PREP_SIF" >&2
    exit 1
fi

mkdir -p "$REPO/logs" "$REPO/out"

run() { apptainer exec --bind "$REPO:$REPO" "$PREP_SIF" python3 "$REPO/src/litpcba.py" "$@"; }

echo "=== smh: LIT-PCBA data setup ==="
echo "repo:   $REPO"
echo "raw:    $RAW"
echo "mode:   $MODE ${*:-}"
echo "node:   $(hostname)"
echo "started: $(date -Is)"
echo

run inventory "$RAW" --canonical -o "$REPO/out/litpcba_inventory.tsv"

if [[ "$MODE" == "prepare" ]]; then
    if [[ $# -lt 1 ]]; then
        echo "ERROR: 'prepare' needs at least one target name" >&2
        exit 2
    fi
    echo
    run prepare "$RAW" --targets "$@" \
        --n-inactives "$N_INACTIVES" --seed "$SEED" --canonical \
        --out "$REPO/data/litpcba/prepared"
fi

echo
echo "finished: $(date -Is)"

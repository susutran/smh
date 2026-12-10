#!/bin/bash
#SBATCH --job-name=smh_cascseeds
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=logs/cascseeds-%j.out
#SBATCH --error=logs/cascseeds-%j.err
#
# The pilot-and-filter cascade repeated over several PILOT-SPLIT seeds.
#
# The single-split result rests on one random 10% draw: a different draw
# picks different pilot ligands, hence different queries, hence a different
# filter. This separates a property of the approach from a property of that
# one split.
#
# The seeds here are SPLIT seeds only. The pre-registered metric seed
# (61453) and subsampling seed (20261206) are untouched, and 20261206 stays
# in the list as the first seed so the original run is reproduced inside
# the sweep.
#
#   sbatch sbatch/pharm_cascade_seeds.sbatch ESR1_ant
#   sbatch sbatch/pharm_cascade_seeds.sbatch ESR1_ant cnnaffinity 0.10 20
#
#   $1 TARGET     (required)
#   $2 SCORE      (default cnnaffinity)
#   $3 PILOTFRAC  (default 0.10)
#   $4 NQUERIES   (default 20)
#   $5 SEEDS      comma-separated (default: the ten below)
#
# One job, seeds run in sequence, library parsed once. The across-seed
# distribution is printed at the end of the log and written to
# out/cascade_<TARGET>_<SCORE>_seedsweep.csv.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$REPO"

TARGET="${1:?usage: sbatch sbatch/pharm_cascade_seeds.sbatch TARGET [SCORE] [PILOTFRAC] [NQUERIES] [SEEDS]}"
SCORE="${2:-cnnaffinity}"
PILOTFRAC="${3:-0.10}"
NQUERIES="${4:-20}"
SEEDS="${5:-20261206,11,22,33,44,55,66,77,88,99}"

SCORES="${SMH_SCORES:-out/scores_$TARGET.csv}"
POSES="${SMH_POSES:-out/dock/$TARGET/dock_${TARGET}_*.sdf}"
CONFS="${SMH_CONFS:-out/pharm/${TARGET}_confs*.sdf}"
PREFIX="out/cascade_${TARGET}_${SCORE}"
SIF="${SMH_PREP_SIF:-containers/prep.sif}"

mkdir -p logs out

if [[ ! -f "$SCORES" ]]; then
    echo "ERROR: no scores table at $SCORES" >&2
    exit 1
fi

shopt -s nullglob
POSE_FILES=( $POSES )
CONF_FILES=( $CONFS )
shopt -u nullglob
if (( ${#POSE_FILES[@]} == 0 )); then
    echo "ERROR: no docked pose SDFs matched: $POSES" >&2
    exit 1
fi
if (( ${#CONF_FILES[@]} == 0 )); then
    echo "ERROR: no conformer SDFs matched: $CONFS" >&2
    exit 1
fi

echo "=== pharm_cascade_seeds $TARGET $(date -Is) ==="
echo "seeds:      $SEEDS   (pilot-split seeds only)"
echo "pilot:      $PILOTFRAC of the library, $NQUERIES queries"
echo "cpus:       ${SLURM_CPUS_PER_TASK:-1}"
echo

if [[ -f "$SIF" ]] || [[ -d "$SIF" ]]; then
    RUN=(apptainer exec --bind "$REPO:$REPO" "$SIF" python3)
else
    echo "NOTE: $SIF not found; using the system python3." >&2
    RUN=(python3)
fi

"${RUN[@]}" src/pharm_cascade.py \
    --scores "$SCORES" \
    --poses "${POSE_FILES[@]}" \
    --library "${CONF_FILES[@]}" \
    --target "$TARGET" --score "$SCORE" \
    --pilot-frac "$PILOTFRAC" --n-queries "$NQUERIES" \
    --seeds "$SEEDS" \
    --jobs "${SLURM_CPUS_PER_TASK:-1}" \
    -o "$PREFIX"

echo
if [[ ! -s "${PREFIX}_seedsweep.csv" ]]; then
    echo "ERROR: ${PREFIX}_seedsweep.csv was not written" >&2
    exit 1
fi
echo "=== across seeds ==="
cat "${PREFIX}_seedsweep.csv"

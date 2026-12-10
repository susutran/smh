#!/bin/bash
#SBATCH --job-name=smh_cascade
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --output=logs/cascade-%j.out
#SBATCH --error=logs/cascade-%j.err
#
# Does GNINA plus a pharmacophore beat GNINA alone -- in enrichment, or at
# least in cost? A pilot-and-filter cascade: dock a random 10% of the
# library, build three-point queries from the best-scoring pilot ligands
# (no activity labels anywhere), filter the remaining 90% with that
# ensemble, and compare against GNINA alone on the held-out 90% using
# PREREG.md's metrics and src/enrich.py's paired bootstrap.
#
#   sbatch sbatch/pharm_cascade.sbatch ESR1_ant
#   sbatch sbatch/pharm_cascade.sbatch ESR1_ant cnnaffinity 0.10 20
#
#   $1 TARGET     (required)
#   $2 SCORE      GNINA score used to pick the pilot's best (default cnnaffinity)
#   $3 PILOTFRAC  fraction docked up front (default 0.10)
#   $4 NQUERIES   pilot ligands turned into queries (default 20)
#   $5 DOCKSEC    MEASURED GPU-s per ligand (default 5.73, the ESR1_ant figure)
#
# Outputs:
#   out/cascade_<TARGET>_<SCORE>_comparison.csv  enrichment vs GNINA alone
#   out/cascade_<TARGET>_<SCORE>_efficiency.csv  what the filter removes, GPU-h
#   out/cascade_<TARGET>_<SCORE>_hits.csv        ligand_id,rmsd (6evaluate contract)
#   out/cascade_<TARGET>_<SCORE>_queries.csv     the chosen triangles
#   out/cascade_<TARGET>_<SCORE>_manifest.json

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$REPO"

TARGET="${1:?usage: sbatch sbatch/pharm_cascade.sbatch TARGET [SCORE] [PILOTFRAC] [NQUERIES] [DOCKSEC]}"
SCORE="${2:-cnnaffinity}"
PILOTFRAC="${3:-0.10}"
NQUERIES="${4:-20}"
DOCKSEC="${5:-5.73}"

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
    echo "Override with SMH_POSES='<glob>' sbatch ..." >&2
    exit 1
fi
if (( ${#CONF_FILES[@]} == 0 )); then
    echo "ERROR: no conformer SDFs matched: $CONFS" >&2
    exit 1
fi

echo "=== pharm_cascade $TARGET $(date -Is) ==="
echo "scores:     $SCORES  (score: $SCORE)"
echo "poses:      ${#POSE_FILES[@]} file(s)"
echo "library:    ${#CONF_FILES[@]} file(s)"
echo "pilot:      $PILOTFRAC of the library, $NQUERIES queries"
echo "dock cost:  $DOCKSEC GPU-s per ligand (MEASURED, not estimated)"
echo "cpus:       ${SLURM_CPUS_PER_TASK:-1}"
echo "prefix:     $PREFIX"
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
    --dock-seconds "$DOCKSEC" \
    --jobs "${SLURM_CPUS_PER_TASK:-1}" \
    -o "$PREFIX"

echo
if [[ ! -s "${PREFIX}_comparison.csv" ]]; then
    echo "ERROR: ${PREFIX}_comparison.csv was not written" >&2
    exit 1
fi
echo "=== enrichment ==="
cat "${PREFIX}_comparison.csv"
echo "=== efficiency ==="
cat "${PREFIX}_efficiency.csv"

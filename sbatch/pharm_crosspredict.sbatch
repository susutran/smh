#!/bin/bash
#SBATCH --job-name=smh_crosspred
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/crosspred-%j.out
#SBATCH --error=logs/crosspred-%j.err
#
# Pharmacophore cross-prediction: do the actives predict each other, and do
# GNINA's top-ranked ligands predict actives or only each other?
#
#   sbatch sbatch/pharm_crosspredict.sbatch ESR1_ant
#   sbatch sbatch/pharm_crosspredict.sbatch ESR1_ant cnnaffinity 20
#
#   $1 TARGET   (required)
#   $2 SCORE    which GNINA score defines "top-ranked" (default cnnaffinity)
#   $3 NSOURCES sources per group, 0 = all (default 0)
#
# CPU only, no GPU, no network, prep.sif. The whole library's pharmacophore
# features are computed once and reused for every query, so a full screen
# per source molecule costs a few seconds: the single-query screen took
# 10.5 s including SDF parsing, and the parsing is now done once.
#
# Outputs (CSV + manifest), read the summary first:
#   out/crosspred_<TARGET>_<SCORE>_summary.csv
#   out/crosspred_<TARGET>_<SCORE>_sources.csv
#   out/crosspred_<TARGET>_<SCORE>_manifest.json
#
# No array job: one task, parallel over queries with --jobs.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$REPO"

TARGET="${1:?usage: sbatch sbatch/pharm_crosspredict.sbatch TARGET [SCORE] [NSOURCES]}"
SCORE="${2:-cnnaffinity}"
NSOURCES="${3:-0}"

SCORES="${SMH_SCORES:-out/scores_$TARGET.csv}"
POSES="${SMH_POSES:-out/dock/$TARGET/dock_${TARGET}_*.sdf}"
CONFS="${SMH_CONFS:-out/pharm/${TARGET}_confs*.sdf}"
PREFIX="out/crosspred_${TARGET}_${SCORE}"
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
    echo "Run sbatch/pharm_conformers.sbatch $TARGET first." >&2
    exit 1
fi

echo "=== pharm_crosspredict $TARGET $(date -Is) ==="
echo "scores:   $SCORES  (score: $SCORE)"
echo "poses:    ${#POSE_FILES[@]} file(s)"
echo "library:  ${#CONF_FILES[@]} file(s)"
echo "sources:  ${NSOURCES} per group (0 = all)"
echo "cpus:     ${SLURM_CPUS_PER_TASK:-1}"
echo "prefix:   $PREFIX"
echo

if [[ -f "$SIF" ]] || [[ -d "$SIF" ]]; then
    RUN=(apptainer exec --bind "$REPO:$REPO" "$SIF" python3)
else
    echo "NOTE: $SIF not found; using the system python3." >&2
    RUN=(python3)
fi

"${RUN[@]}" src/pharm_crosspredict.py \
    --scores "$SCORES" \
    --poses "${POSE_FILES[@]}" \
    --library "${CONF_FILES[@]}" \
    --target "$TARGET" --score "$SCORE" \
    --groups active,gnina_top,gnina_top_inactive,random \
    --n-sources "$NSOURCES" \
    --jobs "${SLURM_CPUS_PER_TASK:-1}" \
    -o "$PREFIX"

echo
if [[ ! -s "${PREFIX}_summary.csv" ]]; then
    echo "ERROR: ${PREFIX}_summary.csv was not written" >&2
    exit 1
fi
echo "=== summary ==="
cat "${PREFIX}_summary.csv"

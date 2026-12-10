#!/bin/bash
#SBATCH --job-name=smh_trisearch
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/trisearch-%j.out
#SBATCH --error=logs/trisearch-%j.err
#
# Enumerate every three-point pharmacophore of each source molecule, rank
# the triangles by the GNINA scores of what they retrieve, and ask whether
# the GNINA-selected triangle retrieves actives -- against a randomly
# chosen triangle from the same molecule as the null.
#
#   sbatch sbatch/pharm_triangle_search.sbatch ESR1_ant                  # 20 sources/group
#   sbatch sbatch/pharm_triangle_search.sbatch ESR1_ant cnnaffinity 0    # all
#
#   $1 TARGET   (required)
#   $2 SCORE    which GNINA score ranks the triangles (default cnnaffinity)
#   $3 NSOURCES sources per group, 0 = all (default 20)
#   $4 MAXTRI   triangles per molecule cap (default 60)
#
# Cost: one screen of the cached library is a few seconds, and this runs up
# to MAXTRI of them per source molecule. 20 sources x 3 groups x 60 is
# ~3,600 screens, which is well under an hour on 16 cores. Start with the
# default before asking for all 80 actives.
#
# Outputs:
#   out/trisearch_<TARGET>_<SCORE>_summary.csv    read this first
#   out/trisearch_<TARGET>_<SCORE>_picks.csv      per source molecule
#   out/trisearch_<TARGET>_<SCORE>_triangles.csv  every triangle screened
#   out/trisearch_<TARGET>_<SCORE>_manifest.json

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$REPO"

TARGET="${1:?usage: sbatch sbatch/pharm_triangle_search.sbatch TARGET [SCORE] [NSOURCES] [MAXTRI]}"
SCORE="${2:-cnnaffinity}"
NSOURCES="${3:-20}"
MAXTRI="${4:-60}"

SCORES="${SMH_SCORES:-out/scores_$TARGET.csv}"
POSES="${SMH_POSES:-out/dock/$TARGET/dock_${TARGET}_*.sdf}"
CONFS="${SMH_CONFS:-out/pharm/${TARGET}_confs*.sdf}"
PREFIX="out/trisearch_${TARGET}_${SCORE}"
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

echo "=== pharm_triangle_search $TARGET $(date -Is) ==="
echo "scores:    $SCORES  (score: $SCORE)"
echo "poses:     ${#POSE_FILES[@]} file(s)"
echo "library:   ${#CONF_FILES[@]} file(s)"
echo "sources:   $NSOURCES per group (0 = all)"
echo "max tri:   $MAXTRI per molecule"
echo "cpus:      ${SLURM_CPUS_PER_TASK:-1}"
echo "prefix:    $PREFIX"
echo

if [[ -f "$SIF" ]] || [[ -d "$SIF" ]]; then
    RUN=(apptainer exec --bind "$REPO:$REPO" "$SIF" python3)
else
    echo "NOTE: $SIF not found; using the system python3." >&2
    RUN=(python3)
fi

"${RUN[@]}" src/pharm_triangle_search.py \
    --scores "$SCORES" \
    --poses "${POSE_FILES[@]}" \
    --library "${CONF_FILES[@]}" \
    --target "$TARGET" --score "$SCORE" \
    --groups active,gnina_top,random \
    --n-sources "$NSOURCES" --max-triangles "$MAXTRI" \
    --jobs "${SLURM_CPUS_PER_TASK:-1}" \
    --save-queries \
    -o "$PREFIX"

echo
if [[ ! -s "${PREFIX}_summary.csv" ]]; then
    echo "ERROR: ${PREFIX}_summary.csv was not written" >&2
    exit 1
fi
echo "=== summary ==="
cat "${PREFIX}_summary.csv"

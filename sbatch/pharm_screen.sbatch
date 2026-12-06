#!/bin/bash
#SBATCH --job-name=smh_pharmscreen
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=logs/pharmscreen-%A_%a.out
#SBATCH --error=logs/pharmscreen-%A_%a.err
#
# Pharmacophore stage P2b: the LOCAL screen, with align-it.
#
# This is the fallback path. The primary path is the hosted pharmit server
# (no job at all -- see docs/PHARMACOPHORE.md). Use this when pharmit is not
# usable, or to have a second, scripted pharmacophore method to compare
# against.
#
#   sbatch sbatch/pharm_screen.sbatch ESR1_ant \
#       data/pharm/ESR1_ant/query.phar out/pharm/ESR1_ant_confs.sdf
#
# Array over conformer chunks (concatenate the scores files afterwards):
#   sbatch --array=0-9%4 sbatch/pharm_screen.sbatch ESR1_ant query.phar \
#       'out/pharm/ESR1_ant_confs_%04d.sdf'
#
# align-it is NOT in prep.sif. Install it once into a conda env in $HOME:
#   conda create -y -n alignit -c conda-forge -c bioconda align_it
# and point this script at it:
#   SMH_ALIGNIT=$HOME/miniforge3/envs/alignit/bin/align-it sbatch ...
#
# GUESS, flagged: the exact align-it binary name (`align-it` vs `align_it`)
# and whether the bioconda build runs on the cluster's glibc. The first run
# answers both; this script fails loudly rather than guessing.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
ALIGNIT="${SMH_ALIGNIT:-align-it}"

if [[ $# -lt 3 ]]; then
    echo "Usage: sbatch $0 <TARGET> <query.phar> <conformers.sdf> [extra args]" >&2
    exit 2
fi

TARGET="$1"; QUERY="$2"; CONFS="$3"; shift 3
[[ "$QUERY" = /* ]] || QUERY="$REPO/$QUERY"

# An array job substitutes its task id into a %04d in the conformer path.
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" && "$CONFS" == *%* ]]; then
    # shellcheck disable=SC2059
    CONFS="$(printf "$CONFS" "$SLURM_ARRAY_TASK_ID")"
    SUFFIX="_$(printf '%04d' "$SLURM_ARRAY_TASK_ID")"
else
    SUFFIX=""
fi
[[ "$CONFS" = /* ]] || CONFS="$REPO/$CONFS"

for f in "$QUERY" "$CONFS"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: not found: $f" >&2
        exit 1
    fi
done

if ! command -v "$ALIGNIT" >/dev/null 2>&1 && [[ ! -x "$ALIGNIT" ]]; then
    echo "ERROR: align-it not found as '$ALIGNIT'." >&2
    echo "Install it and set SMH_ALIGNIT (see the header of this file)." >&2
    exit 1
fi

mkdir -p "$REPO/logs" "$REPO/out/pharm"
SCORES="$REPO/out/pharm/${TARGET}_alignit_scores${SUFFIX}.tab"
POSES="$REPO/out/pharm/${TARGET}_alignit_poses${SUFFIX}.sdf"

echo "=== smh pharmacophore P2b: align-it screen ==="
echo "repo:      $REPO"
echo "align-it:  $ALIGNIT"
echo "target:    $TARGET"
echo "query:     $QUERY"
echo "library:   $CONFS"
echo "node:      $(hostname)"
echo "started:   $(date -Is)"
echo

# --reference takes the .phar query; --dbase the conformer library.
# --rankBy TANIMOTO: the symmetric score, so a small query cannot win just by
# being a subset of a large molecule. TVERSKY_REF would reward exactly that,
# and with a 3-5 point query it would rank by molecular size.
# No --cutOff and no --best: every molecule gets a score, so the screen is a
# full ranking and EF/AUC are defined over the whole library. Truncating here
# would bound recall at the cut and make a miss indistinguishable from a cut.
"$ALIGNIT" \
    --reference "$QUERY" \
    --dbase "$CONFS" \
    --scores "$SCORES" \
    --out "$POSES" \
    --rankBy TANIMOTO \
    "$@"

echo
echo "scores: $SCORES ($(wc -l < "$SCORES") rows)"
echo "poses:  $POSES"
echo
echo "Next:"
echo "  src/pharm_hits.py --from align-it $SCORES --target $TARGET \\"
echo "      --labels data/litpcba/prepared/$TARGET/labels.csv \\"
echo "      -o out/pharm_hits_$TARGET.csv"
echo
echo "finished:  $(date -Is)"

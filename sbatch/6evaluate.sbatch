#!/bin/bash
#SBATCH --job-name=smh_6eval
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/6eval-%j.out
#SBATCH --error=logs/6eval-%j.err
#
# Stages 5-7: collect GNINA output, score every method, stratify.
#
#   sbatch sbatch/6evaluate.sbatch ESR1_ant
#
# Expects, under $REPO:
#   out/dock_<TARGET>*.sdf                            GNINA output (1+ chunks)
#   data/litpcba/prepared/<TARGET>/labels.csv         from src/litpcba.py prepare
#   out/pharm_hits_<TARGET>.csv                       optional; skipped if absent
#
# Override the labels path with SMH_LABELS=... if the prepare step put it
# somewhere else.
#
# CPU only and minutes, not hours -- the bootstrap is the slow part. No GPU,
# so this goes on `secondary`, not the GPU partition.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
PREP_SIF="${SMH_PREP_SIF:-$REPO/containers/prep.sif}"

if [[ $# -lt 1 ]]; then
    echo "Usage: sbatch $0 <TARGET> [extra args for 6evaluate.py]" >&2
    exit 2
fi
TARGET="$1"; shift

DOCK=( "$REPO"/out/dock_"$TARGET"*.sdf )
LABELS="${SMH_LABELS:-$REPO/data/litpcba/prepared/$TARGET/labels.csv}"
PHARM="$REPO/out/pharm_hits_$TARGET.csv"
SCORES="$REPO/out/scores_$TARGET.csv"

[[ -f "$PREP_SIF" ]] || { echo "ERROR: $PREP_SIF not found" >&2; exit 1; }
[[ -e "${DOCK[0]}" ]] || { echo "ERROR: no out/dock_$TARGET*.sdf" >&2; exit 1; }
[[ -f "$LABELS" ]] || { echo "ERROR: $LABELS not found (run litpcba.py prepare)" >&2; exit 1; }
mkdir -p "$REPO/logs" "$REPO/out"

run() { apptainer exec --bind "$REPO:$REPO" "$PREP_SIF" python3 "$@"; }

echo "=== smh stages 5-7: evaluation ($TARGET) ==="
echo "container: $PREP_SIF"
echo "sdf:       ${DOCK[*]}"
echo "labels:    $LABELS"
echo "node:      $(hostname)"
echo

echo "--- stage 5: collect ---"
run "$REPO/src/5collect.py" "${DOCK[@]}" \
    --labels "$LABELS" --target "$TARGET" -o "$SCORES"

echo
echo "--- stage 6: metrics ---"
PHARM_ARGS=()
if [[ -f "$PHARM" ]]; then
    PHARM_ARGS=(--pharm "$PHARM")
    # src/pharm_hits.py writes `ligand_id` plus at most one score column, and
    # names it after the score it found. Read it off the header rather than
    # hardcoding one, so an unranked hit set stays unranked instead of being
    # scored by a column that is not there.
    # Field 2 only if there is one: a one-column file is an unranked hit set,
    # and `cut -f2` would hand back `ligand_id` and look like a score column.
    PHARM_SCORE="$(head -1 "$PHARM" | tr -d '\r' \
                   | awk -F, 'NF>1 {print $2}')"
    case "$PHARM_SCORE" in
        rmsd|order_rank)
            PHARM_ARGS+=(--pharm-score-col "$PHARM_SCORE"
                         --pharm-score-direction lower) ;;
        sim|tanimoto|tversky_ref|tversky_db)
            PHARM_ARGS+=(--pharm-score-col "$PHARM_SCORE"
                         --pharm-score-direction higher) ;;
        "")
            echo "(pharm hits carry no score: evaluated as an unranked set)" ;;
        *)
            echo "WARNING: unrecognised pharm score column '$PHARM_SCORE';" \
                 "evaluating the hits as an unranked set" ;;
    esac
else
    echo "(no $PHARM -- docking scores only)"
fi
run "$REPO/src/6evaluate.py" "$SCORES" "${PHARM_ARGS[@]}" \
    -o "$REPO/out/eval_$TARGET" "$@"

echo
echo "--- stage 7: stratified ---"
run "$REPO/src/7stratify.py" "$SCORES" -o "$REPO/out/strat_$TARGET"

echo
echo "finished:  $(date -Is)"

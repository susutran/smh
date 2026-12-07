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
# Stages 5-9: collect GNINA output, score every method, scaffold coverage,
# feature rank model, compute cost.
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

echo "=== smh stages 5-9: evaluation ($TARGET) ==="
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
    # add --pharm-score-col rmsd here once the pharmit output format is known
else
    echo "(no $PHARM -- docking scores only)"
fi
run "$REPO/src/6evaluate.py" "$SCORES" "${PHARM_ARGS[@]}" \
    -o "$REPO/out/eval_$TARGET" "$@"

echo
echo "--- stage 7: scaffold coverage (PRIMARY) ---"
run "$REPO/src/7stratify.py" "$SCORES" --target "$TARGET" "${PHARM_ARGS[@]}" \
    -o "$REPO/out/strat_$TARGET"

echo
echo "--- stage 8: feature rank model ---"
# SMH_PHARM_QUERY must list the feature families the pharmit query actually
# uses, e.g. "Donor,Aromatic,Hydrophobe". The default is all four common ones,
# which is too loose to separate anything.
run "$REPO/src/8rankmodel.py" "$SCORES" --target "$TARGET" "${PHARM_ARGS[@]}" \
    ${SMH_PHARM_QUERY:+--pharm-query "$SMH_PHARM_QUERY"} \
    -o "$REPO/out/rank_$TARGET"


echo
echo "--- stage 9: compute cost ---"
# Needs measured costs; see src/9cost.py's docstring for the JSON shape.
COSTS="${SMH_COSTS:-$REPO/out/costs_$TARGET.json}"
if [[ -f "$COSTS" ]]; then
    run "$REPO/src/9cost.py" "$SCORES" --costs "$COSTS" "${PHARM_ARGS[@]}" \
        -o "$REPO/out/cost_$TARGET"
else
    echo "(no $COSTS -- skipping. Write it from the real job logs; the cost"
    echo " result is the project's compute-reduction story, do not estimate it.)"
fi

echo
echo "finished:  $(date -Is)"

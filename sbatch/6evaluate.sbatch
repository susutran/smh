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

# The array run writes out/dock/<TARGET>/dock_<TARGET>_NNN.sdf. The flat
# out/dock_<TARGET>*.sdf layout came first and may still exist for older
# targets, so both are searched and anything found is used. SMH_DOCK_GLOB
# overrides for a layout neither pattern covers.
shopt -s nullglob
if [[ -n "${SMH_DOCK_GLOB:-}" ]]; then
    DOCK=( $SMH_DOCK_GLOB )
else
    DOCK=( "$REPO"/out/dock/"$TARGET"/dock_"$TARGET"*.sdf
           "$REPO"/out/dock_"$TARGET"*.sdf )
fi
shopt -u nullglob
LABELS="${SMH_LABELS:-$REPO/data/litpcba/prepared/$TARGET/labels.csv}"
PHARM="$REPO/out/pharm_hits_$TARGET.csv"
SCORES="$REPO/out/scores_$TARGET.csv"

[[ -f "$PREP_SIF" ]] || { echo "ERROR: $PREP_SIF not found" >&2; exit 1; }
# Stage 5 is skipped when a scores table already exists: collecting again
# would redo minutes of SDF parsing to produce the same file, and would
# silently overwrite a table that later stages may already have been read
# against. SMH_RECOLLECT=1 forces it.
SKIP_COLLECT=0
if [[ -f "$SCORES" && "${SMH_RECOLLECT:-0}" != "1" ]]; then
    SKIP_COLLECT=1
elif [[ ${#DOCK[@]} -eq 0 ]]; then
    echo "ERROR: no docked SDFs found for $TARGET, and no $SCORES to fall back on." >&2
    echo "  looked for: $REPO/out/dock/$TARGET/dock_$TARGET*.sdf" >&2
    echo "              $REPO/out/dock_$TARGET*.sdf" >&2
    echo "  set SMH_DOCK_GLOB to point at them if they are elsewhere." >&2
    exit 1
fi
if [[ $SKIP_COLLECT -eq 0 ]]; then
    [[ -f "$LABELS" ]] || { echo "ERROR: $LABELS not found (run litpcba.py prepare)" >&2; exit 1; }
fi
mkdir -p "$REPO/logs" "$REPO/out"

run() { apptainer exec --bind "$REPO:$REPO" "$PREP_SIF" python3 "$@"; }

echo "=== smh stages 5-9: evaluation ($TARGET) ==="
echo "container: $PREP_SIF"
echo "sdf:       ${#DOCK[@]} file(s)${DOCK:+: ${DOCK[*]}}"
echo "labels:    $LABELS"
echo "node:      $(hostname)"
echo

echo "--- stage 5: collect ---"
if [[ $SKIP_COLLECT -eq 1 ]]; then
    echo "$SCORES already exists -- skipping collect (SMH_RECOLLECT=1 to force)."
else
    run "$REPO/src/5collect.py" "${DOCK[@]}" \
        --labels "$LABELS" --target "$TARGET" -o "$SCORES"
fi

echo
echo "--- stage 6: metrics ---"
PHARM_ARGS=()
if [[ -f "$PHARM" ]]; then
    PHARM_ARGS=(--pharm "$PHARM")
    # The screen's output format is known now: src/pharm_match.py writes
    # "ligand_id,rmsd", the RMSD of the accepted superposition, lower better.
    # So the pharmacophore arm is a RANKED method and gets AUC/BEDROC/EF like
    # any score, not just hit-set precision and recall. Without the score
    # column every hit is one tie block, which is a real result for an
    # unranked screen but throws away a ranking we actually have.
    # SMH_PHARM_SCORE_COL='' forces the unranked treatment as a sensitivity
    # check; set it to another column name to rank by that instead.
    PHARM_COL="${SMH_PHARM_SCORE_COL-rmsd}"
    if [[ -n "$PHARM_COL" ]]; then
        # tr -d '\r' is load-bearing: python's csv writer uses \r\n, so the
        # header's last field is "rmsd\r" and a bare grep -qx rmsd misses it.
        # That silently demoted the whole screen to an unranked hit set, and
        # the \r also mangled the warning in the log.
        if head -1 "$PHARM" | tr -d '\r' | tr ',' '\n' | grep -qx "$PHARM_COL"; then
            PHARM_ARGS+=(--pharm-score-col "$PHARM_COL"
                         --pharm-score-direction "${SMH_PHARM_SCORE_DIR:-lower}")
        else
            echo "WARNING: $PHARM has no '$PHARM_COL' column " \
                 "($(head -1 "$PHARM")); treating the screen as an unranked" \
                 "hit set." >&2
        fi
    else
        echo "(SMH_PHARM_SCORE_COL empty -- screen treated as an unranked hit set)"
    fi
else
    echo "(no $PHARM -- docking scores only)"
fi
run "$REPO/src/6evaluate.py" "$SCORES" "${PHARM_ARGS[@]}" \
    -o "$REPO/out/eval_$TARGET" "$@"

echo
echo "--- stage 7: scaffold coverage (PRIMARY) ---"
# SMH_TEMPLATE_SMILES enables the template-analog exclusion. Without it the
# coverage numbers still carry whatever advantage the template confers, and
# stage 7 says so in its headline block.
TEMPLATE_ARGS=()
[[ -n "${SMH_TEMPLATE_SMILES:-}" ]] && \
    TEMPLATE_ARGS=(--template-smiles "$SMH_TEMPLATE_SMILES")
run "$REPO/src/7stratify.py" "$SCORES" --target "$TARGET" "${PHARM_ARGS[@]}" \
    "${TEMPLATE_ARGS[@]}" -o "$REPO/out/strat_$TARGET"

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

#!/bin/bash
#SBATCH --job-name=smh_dock
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=IllinoisComputes-GPU
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/dock-%A_%a.out
#SBATCH --error=logs/dock-%A_%a.err
#
# Production docking, one array task per chunk.
#
#   python3 src/sdf_split.py data/litpcba/prepared/ESR1_ant/screen.sdf \
#       --chunks 8 -o out/chunks/ESR1_ant
#   sbatch --array=0-7%4 sbatch/3gnina_array.sbatch ESR1_ant
#
# Fallback to the 4-hour queue (chunk sizes below fit inside it):
#   sbatch --partition=secondary --time=04:00:00 --array=0-7%4 \
#       sbatch/3gnina_array.sbatch ESR1_ant
#
# RESUMABLE: a task whose .done marker exists exits immediately, so a
# requeued, killed or walltime-expired array can simply be resubmitted. The
# marker is written only after gnina exits 0 AND the pose count matches, so a
# truncated output is never mistaken for a finished one.
#
# Scoring parameters must be identical to the timing probe and across every
# chunk and target: num_modes 9, exhaustiveness 8, seed 61453. Change them
# and the comparison between methods stops being a comparison.

set -uo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
GNINA_SIF="${SMH_GNINA_SIF:-$REPO/containers/gnina.sif}"
NUM_MODES="${SMH_NUM_MODES:-9}"
EXHAUSTIVENESS="${SMH_EXHAUSTIVENESS:-8}"
SEED="${SMH_SEED:-61453}"
# Pinned, NOT taken from SLURM_CPUS_PER_TASK: gnina partitions its search
# across threads, so with a fixed seed the thread count is part of the result.
# Reading it from the allocation would silently change the scores if a chunk
# were resubmitted on a partition with a different --cpus-per-task, and the
# whole comparison rests on every chunk of both targets being scored alike.
CPU="${SMH_CPU:-4}"

TARGET="${1:-}"
if [[ -z "$TARGET" ]]; then
    echo "Usage: sbatch --array=0-N sbatch/3gnina_array.sbatch <TARGET> [gnina args]" >&2
    exit 2
fi
shift || true

TASK="${SLURM_ARRAY_TASK_ID:-0}"
IDX=$(printf '%03d' "$TASK")
D="$REPO/data/litpcba/prepared/$TARGET"
CHUNK="${SMH_CHUNK_PREFIX:-$REPO/out/chunks/$TARGET}_$IDX.sdf"
OUT_DIR="${SMH_DOCK_DIR:-$REPO/out/dock/$TARGET}"
OUT="$OUT_DIR/dock_${TARGET}_$IDX.sdf"
DONE="$OUT.done"

mkdir -p "$OUT_DIR" "$REPO/logs"

# The array range and the chunk count are set by two separate commands, and
# nothing connects them. Submitting --array=0-7 against a 16-chunk split runs
# tasks 0-7, writes their .done markers and looks entirely successful while
# half the library is never docked -- so check them against each other.
PREFIX="${SMH_CHUNK_PREFIX:-$REPO/out/chunks/$TARGET}"
MANIFEST="${PREFIX}_manifest.json"
if [[ -f "$MANIFEST" ]]; then
    N_CHUNKS=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["n_chunks"])' \
        "$MANIFEST" 2>/dev/null || echo "")
    N_TASKS="${SLURM_ARRAY_TASK_COUNT:-}"
    [[ -z "$N_TASKS" && -n "${SLURM_ARRAY_TASK_MAX:-}" ]] \
        && N_TASKS=$(( SLURM_ARRAY_TASK_MAX + 1 ))
    if [[ -n "$N_CHUNKS" && -n "$N_TASKS" && "$N_CHUNKS" != "$N_TASKS" ]]; then
        echo "ERROR: the split made $N_CHUNKS chunks but this array has $N_TASKS tasks." >&2
        echo "Resubmit with --array=0-$(( N_CHUNKS - 1 )) so every chunk is docked." >&2
        exit 1
    fi
else
    echo "WARNING: no $MANIFEST, so the array range is unchecked against the split." >&2
fi

for f in "$CHUNK" "$D/receptor.pdb" "$D/ligand.sdf" "$GNINA_SIF"; do
    [[ -f "$f" ]] || { echo "ERROR: not found: $f" >&2; exit 1; }
done

if [[ -f "$DONE" ]]; then
    echo "task $TASK already complete ($DONE); nothing to do."
    exit 0
fi

N_IN=$(grep -c '^\$\$\$\$' "$CHUNK")

echo "=== smh docking: $TARGET chunk $IDX ==="
echo "node:      $(hostname)"
echo "partition: ${SLURM_JOB_PARTITION:-?}"
echo "chunk:     $CHUNK ($N_IN ligands)"
echo "receptor:  $D/receptor.pdb"
echo "out:       $OUT"
echo "params:    num_modes=$NUM_MODES exhaustiveness=$EXHAUSTIVENESS seed=$SEED cpu=$CPU"
echo "started:   $(date -Is)"

# --nv or GNINA silently runs on CPU, ~50x slower, with output that looks fine.
if ! apptainer exec --nv "$GNINA_SIF" nvidia-smi -L; then
    echo "ERROR: no GPU visible inside the container. Refusing to run on CPU." >&2
    exit 1
fi

START=$(date +%s)
apptainer exec --nv --bind "$REPO:$REPO" "$GNINA_SIF" \
    gnina \
        --receptor "$D/receptor.pdb" \
        --ligand "$CHUNK" \
        --autobox_ligand "$D/ligand.sdf" \
        --out "$OUT" \
        --num_modes "$NUM_MODES" \
        --exhaustiveness "$EXHAUSTIVENESS" \
        --seed "$SEED" \
        --cpu "$CPU" \
        "$@"
RC=$?
ELAPSED=$(( $(date +%s) - START ))

# grep -c prints 0 AND exits 1 on no match, so "|| echo 0" would make this
# "0\n0" and the arithmetic below a syntax error. Take the first line only.
N_POSES=$(grep -c '^\$\$\$\$' "$OUT" 2>/dev/null | head -1)
N_POSES="${N_POSES:-0}"

# Count DISTINCT ligand names, not poses/num_modes: gnina writes *up to*
# num_modes poses and routinely fewer, so dividing undercounts the ligands.
# Measured on a 100-ligand file averaging 8.0 poses each, poses/num_modes
# gives 88 and fails the 90% gate below on a chunk that docked everything.
# The title is the first line of the file and the line after every "$$$$".
if [[ "$N_POSES" -gt 0 ]]; then
    N_LIG=$(awk 'NR==1 || prev=="$$$$" {if ($0 != "") print} {prev=$0}' "$OUT" \
        2>/dev/null | sort -u | wc -l)
else
    # No complete record, so there is no title to count; 1 would be the first
    # line of a garbage file.
    N_LIG=0
fi
N_LIG="${N_LIG:-0}"

echo "exit_code:    $RC"
echo "elapsed_s:    $ELAPSED"
echo "poses_out:    $N_POSES"
echo "ligands_out:  $N_LIG of $N_IN (distinct names)"
[[ $N_IN -gt 0 ]] && echo "s_per_ligand: $(awk -v e="$ELAPSED" -v n="$N_IN" 'BEGIN{printf "%.2f", e/n}')"

if [[ $RC -ne 0 ]]; then
    echo "FAILED: gnina exited $RC. No .done marker written; resubmit the array." >&2
    exit $RC
fi

# A ligand that fails to dock produces no pose, which is a result, not a
# crash -- but losing most of a chunk means something else went wrong, so
# only a mostly-complete chunk is marked done.
if [[ $N_IN -gt 0 && $N_LIG -lt $(( N_IN * 90 / 100 )) ]]; then
    echo "FAILED: only $N_LIG of $N_IN ligands produced poses (<90%)." >&2
    echo "Not marking this chunk done. Inspect before resubmitting." >&2
    exit 1
fi

{
    echo "target=$TARGET chunk=$IDX ligands_in=$N_IN ligands_out=$N_LIG"
    echo "poses=$N_POSES elapsed_s=$ELAPSED rc=$RC"
    echo "num_modes=$NUM_MODES exhaustiveness=$EXHAUSTIVENESS seed=$SEED cpu=$CPU"
    echo "finished=$(date -Is) node=$(hostname)"
} > "$DONE"

echo "finished:     $(date -Is)"
echo
echo "When every chunk has its .done marker, collect the scores:"
echo "  apptainer exec --bind \$PWD:\$PWD containers/prep.sif python3 src/5collect.py \\"
echo "      $OUT_DIR/dock_${TARGET}_*.sdf --labels $D/labels.csv \\"
echo "      --target $TARGET -o out/scores_$TARGET.csv"

#!/bin/bash
#SBATCH --job-name=smh_gnina_timing
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=ic-express
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=logs/gnina_timing-%j.out
#SBATCH --error=logs/gnina_timing-%j.err
#
# GNINA timing probe: dock a small ligand set, report seconds/ligand, and
# confirm the scores we need are actually in the output.
#
#   sbatch sbatch/3gnina_timing.sbatch <ligands.sdf> <receptor.pdb> <autobox_ligand>
#
# ic-express gives a MIG slice of an H100 (1g.20gb), so the s/ligand here is
# an UPPER bound on a full A100/H200. It also answers the thing a spec sheet
# cannot: whether gnina.sif (CUDA build from gnina/gnina:v1.3.1) runs at all
# on Hopper, and whether a 20 GB MIG slice is enough memory for the CNN.
#
# Other partitions, if ic-express is queued or the account is wrong:
#   sbatch --partition=secondary        --time=00:30:00 ...   # mixed H100/A100/A40
#   sbatch --partition=eng-research-gpu --time=00:30:00 ...   # A10
#   sbatch --account=<other> ...
#
# Writes out/timing-<jobid>/{docked.sdf,timing.txt}.
# timing.txt is the file to paste back -- it is a dozen lines.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
GNINA_SIF="${SMH_GNINA_SIF:-$REPO/containers/gnina.sif}"
PREP_SIF="${SMH_PREP_SIF:-$REPO/containers/prep.sif}"
NUM_MODES="${SMH_NUM_MODES:-9}"
EXHAUSTIVENESS="${SMH_EXHAUSTIVENESS:-8}"
SEED="${SMH_SEED:-61453}"

if [[ $# -lt 3 ]]; then
    echo "Usage: sbatch $0 <ligands.sdf> <receptor.pdb> <autobox_ligand.pdb> [gnina args]" >&2
    exit 2
fi

LIGANDS="$1"; RECEPTOR="$2"; AUTOBOX="$3"; shift 3
for v in LIGANDS RECEPTOR AUTOBOX; do
    [[ "${!v}" = /* ]] || declare "$v=$REPO/${!v}"
    [[ -f "${!v}" ]] || { echo "ERROR: not found: ${!v}" >&2; exit 1; }
done
[[ -f "$GNINA_SIF" ]] || { echo "ERROR: $GNINA_SIF not found" >&2; exit 1; }

JOB="${SLURM_JOB_ID:-local}"
RUN="$REPO/out/timing-$JOB"
mkdir -p "$RUN" "$REPO/logs"
DOCKED="$RUN/docked.sdf"
TIMING="$RUN/timing.txt"

# Count input ligands up front: s/ligand is meaningless if gnina silently
# drops half the input, and $4$-record SDFs do happen after a failed prep.
N_IN=$(grep -c '^\$\$\$\$' "$LIGANDS" || true)

{
    echo "=== GNINA timing probe ==="
    echo "job:            $JOB"
    echo "node:           $(hostname)"
    echo "partition:      ${SLURM_JOB_PARTITION:-?}"
    echo "account:        ${SLURM_JOB_ACCOUNT:-?}"
    echo "cpus:           ${SLURM_CPUS_PER_TASK:-?}"
    echo "ligands_in:     $N_IN"
    echo "ligand_file:    $LIGANDS"
    echo "receptor:       $RECEPTOR"
    echo "autobox_ligand: $AUTOBOX"
    echo "num_modes:      $NUM_MODES"
    echo "exhaustiveness: $EXHAUSTIVENESS"
    echo "gnina_seed:     $SEED"
    echo "container:      $GNINA_SIF ($(stat -c %s "$GNINA_SIF") bytes)"
    echo "gnina_version:  $(apptainer exec "$GNINA_SIF" gnina --version 2>&1 | head -2 | tr '\n' ' ')"
    echo "started:        $(date -Is)"
} | tee "$TIMING"

# --nv is required for GPU access inside the container. Without it GNINA
# falls back to CPU, runs ~50x slower, and the output still looks fine -- so
# a timing number measured without it would be silently worthless.
echo
echo "--- GPU visible inside container ---"
if ! apptainer exec --nv "$GNINA_SIF" nvidia-smi -L | tee -a "$TIMING"; then
    echo "ERROR: no GPU visible inside container. Refusing to time a CPU run." >&2
    exit 1
fi
apptainer exec --nv "$GNINA_SIF" nvidia-smi \
    --query-gpu=name,memory.total,driver_version --format=csv,noheader \
    2>/dev/null | tee -a "$TIMING" || true

echo
echo "--- docking $N_IN ligands ---"
START=$(date +%s)
set +e
apptainer exec --nv \
    --bind "$REPO:$REPO" \
    "$GNINA_SIF" \
    gnina \
        --receptor "$RECEPTOR" \
        --ligand "$LIGANDS" \
        --autobox_ligand "$AUTOBOX" \
        --out "$DOCKED" \
        --num_modes "$NUM_MODES" \
        --exhaustiveness "$EXHAUSTIVENESS" \
        --seed "$SEED" \
        --cpu "${SLURM_CPUS_PER_TASK:-4}" \
        "$@"
RC=$?
set -e
END=$(date +%s)
ELAPSED=$((END - START))

N_OUT=$(grep -c '^\$\$\$\$' "$DOCKED" 2>/dev/null || echo 0)
N_LIG_OUT=$(( N_OUT / NUM_MODES ))

{
    echo
    echo "exit_code:      $RC"
    echo "elapsed_s:      $ELAPSED"
    echo "poses_out:      $N_OUT"
    echo "ligands_out:    ~$N_LIG_OUT (poses_out / num_modes)"
    if [[ $N_IN -gt 0 && $ELAPSED -gt 0 ]]; then
        echo "s_per_ligand:   $(awk -v e="$ELAPSED" -v n="$N_IN" 'BEGIN{printf "%.2f", e/n}')"
        echo "--- extrapolation at this rate (one GPU, serial) ---"
        for n in 5050 10308 20000; do
            awk -v e="$ELAPSED" -v i="$N_IN" -v n="$n" 'BEGIN{
                h = (e/i)*n/3600; printf "  %6d ligands: %7.1f GPU-hours\n", n, h }'
        done
    fi
    echo "finished:       $(date -Is)"
} | tee -a "$TIMING"

if [[ $RC -ne 0 ]]; then
    echo "ERROR: gnina exited $RC; the timing above is for a failed run." >&2
    exit $RC
fi
if [[ $N_IN -gt 0 && $N_LIG_OUT -lt $N_IN ]]; then
    echo "WARNING: $N_LIG_OUT of $N_IN ligands produced poses; s/ligand is optimistic." \
        | tee -a "$TIMING" >&2
fi

# List the SD tags the build actually writes, so the probe also confirms the
# property names stage 5 expects. 5collect.py is not the tool for this: it
# requires a labels argument even with --list-props, and a timing set has no
# labels of its own. Six lines of RDKit need no contract.
if [[ -f "$PREP_SIF" ]]; then
    echo
    echo "--- score properties present in the SDF ---"
    apptainer exec --bind "$REPO:$REPO" "$PREP_SIF" python3 -c '
import sys
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
mol = next(iter(Chem.ForwardSDMolSupplier(open(sys.argv[1], "rb"), sanitize=False)), None)
if mol is None:
    print("no readable pose")
    raise SystemExit(1)
props = sorted(mol.GetPropsAsDict(includePrivate=False))
print("tags: " + (", ".join(props) or "(none)"))
for want in ("minimizedAffinity", "CNNscore", "CNNaffinity", "CNN_VS"):
    print(f"  {want}: {\"present\" if want in props else \"MISSING\"}")
' "$DOCKED" 2>&1 | tee -a "$TIMING"
else
    echo "note: $PREP_SIF missing, skipping the property check" | tee -a "$TIMING"
fi

echo
echo "Paste back: $TIMING"

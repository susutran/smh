#!/bin/bash
#SBATCH --job-name=smh_pharmmatch
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/pharmmatch-%j.out
#SBATCH --error=logs/pharmmatch-%j.err
#
# Pharmacophore stage P2c: the screen, WITHOUT pharmit.
#
# This is now the primary path, because `pharmitserver -cmd dbcreate` aborts
# (SIGABRT, no message) on this cluster even on a five-molecule input, on
# NFS and on node-local disk. See docs/PHARMACOPHORE.md section 5.
#
# It runs in prep.sif, which already works. No new container, no database
# build, no network. Runtime on the ESR1_ant library (~3,900 ligands x 20
# conformers) is under a minute, so there is no array and no chunking.
#
#   sbatch sbatch/pharm_match.sbatch ESR1_ant
#
# or with explicit paths:
#   sbatch sbatch/pharm_match.sbatch ESR1_ant \
#       data/pharm/ESR1_ant/query.json 'out/pharm/ESR1_ant_confs_*.sdf'
#
# The output is the same `ligand_id,rmsd` CSV that pharmit's path produced,
# so stage 6 reads it with no change:
#   sbatch sbatch/6evaluate.sbatch ESR1_ant
#
# IMPORTANT, for the write-up: this is NOT pharmit. It is an independent
# implementation of the same method using pharmit's published SMARTS
# definitions and tolerance radii. Call it that.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$REPO"

TARGET="${1:?usage: sbatch sbatch/pharm_match.sbatch TARGET [QUERY] [CONFS_GLOB]}"
QUERY="${2:-data/pharm/$TARGET/query.json}"
CONFS="${3:-out/pharm/${TARGET}_confs*.sdf}"
OUT="${SMH_PHARM_HITS:-out/pharm_hits_$TARGET.csv}"
SIF="${SMH_PREP_SIF:-containers/prep.sif}"

mkdir -p logs out/pharm

if [[ ! -f "$QUERY" ]]; then
    echo "ERROR: no query at $QUERY" >&2
    echo "Build one with: src/pharm_query.py features ... then fix the points." >&2
    exit 1
fi

# Expand the glob here so a typo fails now rather than inside the container.
shopt -s nullglob
FILES=( $CONFS )
shopt -u nullglob
if (( ${#FILES[@]} == 0 )); then
    echo "ERROR: no conformer SDFs matched: $CONFS" >&2
    echo "Run sbatch/pharm_conformers.sbatch $TARGET first." >&2
    exit 1
fi

echo "=== pharm_match $TARGET $(date -Is) ==="
echo "query:    $QUERY"
echo "inputs:   ${#FILES[@]} file(s)"
printf '          %s\n' "${FILES[@]}"
echo "output:   $OUT"
echo "container: $SIF"
echo

if [[ -f "$SIF" ]] || [[ -d "$SIF" ]]; then
    RUN=(apptainer exec --bind "$REPO:$REPO" "$SIF" python3)
else
    echo "NOTE: $SIF not found; using the system python3." >&2
    RUN=(python3)
fi

"${RUN[@]}" src/pharm_match.py "$QUERY" "${FILES[@]}" \
    --target "$TARGET" -o "$OUT"

echo
if [[ ! -s "$OUT" ]]; then
    echo "ERROR: $OUT was not written" >&2
    exit 1
fi
N=$(( $(wc -l < "$OUT") - 1 ))
echo "$N hit(s) in $OUT"
if (( N == 0 )); then
    echo "WARNING: zero hits. That is a real possible answer for a" >&2
    echo "one-ligand query against a diverse library, but check first that" >&2
    echo "the conformer library has enough conformers per ligand (20) and" >&2
    echo "that the query's charged point is not being lost to a neutral" >&2
    echo "protonation state in the library." >&2
fi
echo "Next: sbatch sbatch/6evaluate.sbatch $TARGET"

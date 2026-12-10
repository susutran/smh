#!/bin/bash
#SBATCH --job-name=smh_crystaltri
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/crystaltri-%j.out
#SBATCH --error=logs/crystaltri-%j.err
#
# EVERY three-point pharmacophore of the CRYSTAL LIGAND, screened against
# the full library.
#
# The pre-registered pharmacophore result is one hand-picked three-point
# query from the template ligand: 21 hits of 3,914, zero actives. The
# obvious objection is "you picked the wrong three points". This answers it
# by screening every admissible triangle of that ligand and reporting what
# each one retrieves, with the chance expectation beside it.
#
# It runs TWICE: once on the ligand as the crystal structure has it
# (neutral), and once with basic nitrogens protonated. The neutral SDF does
# not match pharmit's PositiveIon SMARTS, so without the protonated pass
# there is no triangle comparable to the hand-built query's PositiveIon
# point.
#
#   sbatch sbatch/pharm_crystal_triangles.sbatch ESR1_ant
#   sbatch sbatch/pharm_crystal_triangles.sbatch ESR1_ant data/ESR1/AIH_native.sdf
#
#   $1 TARGET  (required)
#   $2 LIGAND  source molecule (default data/ESR1/AIH_native.sdf)
#   $3 MAXTRI  cap on triangles per molecule (default 200; AIH has ~56)
#
#   SMH_SKIP_PROT=1  run the neutral pass only (halves the wall time)
#
# Outputs, per pass:
#   out/crystaltri_<TARGET>[_prot]_triangles.csv   every triangle
#   out/crystaltri_<TARGET>[_prot]_hits.csv        every (triangle, ligand) hit
#   out/crystaltri_<TARGET>[_prot]_union_*.csv     union + match-count curve
#   out/crystaltri_<TARGET>[_prot]_summary.csv
#   out/crystaltri_<TARGET>[_prot]_manifest.json
# The log itself holds the full table and the headline lines, so pasting the
# log is enough.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
cd "$REPO"

TARGET="${1:?usage: sbatch sbatch/pharm_crystal_triangles.sbatch TARGET [LIGAND] [MAXTRI]}"
LIGAND="${2:-data/ESR1/AIH_native.sdf}"
MAXTRI="${3:-200}"

SCORES="${SMH_SCORES:-out/scores_$TARGET.csv}"
CONFS="${SMH_CONFS:-out/pharm/${TARGET}_confs*.sdf}"
REFQ="${SMH_REFQ:-data/pharm/$TARGET/query.json}"
SIF="${SMH_PREP_SIF:-containers/prep.sif}"

mkdir -p logs out

for f in "$SCORES" "$LIGAND"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: not found: $f" >&2
        exit 1
    fi
done

shopt -s nullglob
CONF_FILES=( $CONFS )
shopt -u nullglob
if (( ${#CONF_FILES[@]} == 0 )); then
    echo "ERROR: no conformer SDFs matched: $CONFS" >&2
    echo "Run sbatch/pharm_conformers.sbatch $TARGET first." >&2
    exit 1
fi

REF_ARGS=()
if [[ -f "$REFQ" ]]; then
    REF_ARGS=(--reference-query "$REFQ")
else
    echo "NOTE: no reference query at $REFQ; skipping the comparison." >&2
fi

echo "=== pharm_crystal_triangles $TARGET $(date -Is) ==="
echo "ligand:   $LIGAND"
echo "library:  ${#CONF_FILES[@]} file(s)"
echo "scores:   $SCORES"
echo "ref:      ${REFQ}"
echo "cpus:     ${SLURM_CPUS_PER_TASK:-1}"
echo

if [[ -f "$SIF" ]] || [[ -d "$SIF" ]]; then
    RUN=(apptainer exec --bind "$REPO:$REPO" "$SIF" python3)
else
    echo "NOTE: $SIF not found; using the system python3." >&2
    RUN=(python3)
fi

run_pass () {
    local suffix="$1"; shift
    echo
    echo "################ pass: ${suffix:-neutral} ################"
    "${RUN[@]}" src/pharm_triangle_search.py \
        --scores "$SCORES" \
        --library "${CONF_FILES[@]}" \
        --source-mol "$LIGAND" \
        --groups crystal \
        --max-triangles "$MAXTRI" \
        --jobs "${SLURM_CPUS_PER_TASK:-1}" \
        --save-hits \
        "${REF_ARGS[@]}" \
        --target "$TARGET" \
        -o "out/crystaltri_${TARGET}${suffix}" "$@"
}

# The union over triangles, and how many triangles each molecule matches.
# Both need the hit IDS, which is why --save-hits is passed above; the
# per-triangle counts cannot be unioned.
union_pass () {
    local suffix="$1"
    local hits="out/crystaltri_${TARGET}${suffix}_hits.csv"
    if [[ ! -f "$hits" ]]; then
        echo "NOTE: $hits missing; skipping the union." >&2
        return 0
    fi
    echo
    echo "################ union: ${suffix:-neutral} ################"
    "${RUN[@]}" src/pharm_triangle_union.py \
        --hits "$hits" \
        --scores "$SCORES" \
        --triangles "out/crystaltri_${TARGET}${suffix}_triangles.csv" \
        --target "$TARGET" \
        -o "out/crystaltri_${TARGET}${suffix}_union"
}

run_pass ""
union_pass ""
if [[ "${SMH_SKIP_PROT:-0}" == "1" ]]; then
    echo
    echo "SMH_SKIP_PROT=1: protonated pass skipped."
else
    run_pass "_prot" --protonate-amines
    union_pass "_prot"
fi

echo
echo "=== done $(date -Is) ==="
echo "Tables: out/crystaltri_${TARGET}_triangles.csv and"
echo "        out/crystaltri_${TARGET}_prot_triangles.csv"

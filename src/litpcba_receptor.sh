#!/bin/bash
#
# Receptor prep for a LIT-PCBA target, from the structure LIT-PCBA ships.
#
#   apptainer exec --bind $PWD:$PWD containers/prep.sif \
#       bash src/litpcba_receptor.sh ESR1_ant
#
# LIT-PCBA gives <PDBID>_protein.mol2 and <PDBID>_ligand.mol2 per target.
# gemmi (and so src/2protein.py) does not read MOL2, and the ligand is a
# separate file rather than a HET residue inside the receptor, so --autobox
# ligand has nothing to find. This script therefore:
#
#   1. converts protein.mol2 -> protein.pdb and ligand.mol2 -> ligand.sdf
#      with openbabel
#   2. computes the box from the ligand MOL2 coordinates (src/mol2_box.py)
#   3. runs src/2protein.py on the PDB with that box passed explicitly
#
# Outputs, in data/litpcba/prepared/<TARGET>/:
#   receptor.pdb          cleaned receptor for GNINA --receptor
#   receptor_box.json     the box
#   ligand.sdf            co-crystal ligand, for --autobox_ligand and redocking
#   ligand_box.json       box as computed from the MOL2, before stage 2
#   receptor_prep.log     everything stage 2 printed, including the HET survey
#
# Must run inside prep.sif: it needs obabel, gemmi and python3.

set -euo pipefail

REPO="${SMH_REPO:-$PWD}"
TARGET="${1:-}"
PREPARED="${SMH_PREPARED:-$REPO/data/litpcba/prepared}"
PADDING="${SMH_BOX_PADDING:-4.0}"
MIN_SIZE="${SMH_BOX_MIN_SIZE:-20.0}"

if [[ -z "$TARGET" ]]; then
    echo "Usage: bash src/litpcba_receptor.sh <TARGET>   (e.g. ESR1_ant)" >&2
    exit 2
fi

DIR="$PREPARED/$TARGET"
[[ -d "$DIR" ]] || { echo "ERROR: $DIR not found. Run 'litpcba.py prepare' first." >&2; exit 1; }

command -v obabel >/dev/null || {
    echo "ERROR: obabel not on PATH. Run this inside prep.sif:" >&2
    echo "  apptainer exec --bind \$PWD:\$PWD containers/prep.sif bash src/litpcba_receptor.sh $TARGET" >&2
    exit 1
}

shopt -s nullglob
PROT=("$DIR"/*_protein.mol2)
LIG=("$DIR"/*_ligand.mol2)
shopt -u nullglob

if [[ ${#PROT[@]} -eq 0 || ${#LIG[@]} -eq 0 ]]; then
    echo "ERROR: no *_protein.mol2 / *_ligand.mol2 in $DIR." >&2
    echo "Re-run: python3 src/litpcba.py prepare ... (it copies the structures)" >&2
    exit 1
fi
if [[ ${#PROT[@]} -gt 1 ]]; then
    echo "NOTE: ${#PROT[@]} protein structures in $DIR:" >&2
    printf '  %s\n' "${PROT[@]##*/}" >&2
    echo "Using ${PROT[0]##*/}. Pick deliberately -- the template choice is a" >&2
    echo "result, not a detail -- and cross-dock the others as a check." >&2
fi

PROTEIN="${PROT[0]}"
LIGAND="${LIG[0]}"
PDBID="$(basename "$PROTEIN" _protein.mol2)"
LOG="$DIR/receptor_prep.log"

{
    echo "=== LIT-PCBA receptor prep: $TARGET ==="
    echo "started:  $(date -Is)"
    echo "protein:  $PROTEIN"
    echo "ligand:   $LIGAND"
    echo "pdb id:   $PDBID"
    echo "obabel:   $(obabel -V 2>&1 | head -1)"
    echo
} | tee "$LOG"

echo "--- 1. converting MOL2 ---" | tee -a "$LOG"
# -xn: do not add hydrogens. GNINA protonates internally, and obabel's
# pH-based guess on a crystal structure is worse than leaving it alone.
obabel -imol2 "$PROTEIN" -opdb -O "$DIR/${PDBID}_protein.pdb" 2>&1 | tee -a "$LOG"
obabel -imol2 "$LIGAND"  -osdf -O "$DIR/ligand.sdf"            2>&1 | tee -a "$LOG"

for f in "$DIR/${PDBID}_protein.pdb" "$DIR/ligand.sdf"; do
    [[ -s "$f" ]] || { echo "ERROR: conversion produced an empty $f" | tee -a "$LOG" >&2; exit 1; }
done
echo "  atoms in PDB: $(grep -c '^\(ATOM\|HETATM\)' "$DIR/${PDBID}_protein.pdb")" | tee -a "$LOG"

echo | tee -a "$LOG"
echo "--- 2. box from the co-crystal ligand ---" | tee -a "$LOG"
python3 "$REPO/src/mol2_box.py" "$LIGAND" --padding "$PADDING" \
    --min-size "$MIN_SIZE" -o "$DIR/ligand_box.json" 2>&1 | tee -a "$LOG"
BOX_ARGS=$(python3 "$REPO/src/mol2_box.py" "$LIGAND" --padding "$PADDING" \
    --min-size "$MIN_SIZE" --args)

echo | tee -a "$LOG"
echo "--- 3. stage 2 receptor cleanup ---" | tee -a "$LOG"
echo "box args: $BOX_ARGS" | tee -a "$LOG"
# shellcheck disable=SC2086
python3 "$REPO/src/2protein.py" "$DIR/${PDBID}_protein.pdb" \
    -o "$DIR/receptor" $BOX_ARGS 2>&1 | tee -a "$LOG"

{
    echo
    echo "--- outputs ---"
    ls -l "$DIR"/receptor.pdb "$DIR"/receptor_box.json "$DIR"/ligand.sdf
    echo "finished: $(date -Is)"
    echo
    echo "Next, verify the prep and redock this target:"
    echo "  apptainer exec --bind \$PWD:\$PWD containers/prep.sif \\"
    echo "      python3 src/check_receptor.py $DIR/${PDBID}_protein.pdb -s $DIR/receptor"
    echo "  sbatch --partition=ic-express --time=00:20:00 sbatch/3gnina.sbatch \\"
    echo "      $DIR/ligand.sdf $DIR/receptor.pdb $DIR/redock.sdf --autobox_ligand $DIR/ligand.sdf"
    echo "  apptainer exec --bind \$PWD:\$PWD containers/prep.sif \\"
    echo "      python3 src/redock_rmsd.py $DIR/redock.sdf -r $DIR/ligand.sdf --csv $DIR/redock_rmsd.csv"
} | tee -a "$LOG"

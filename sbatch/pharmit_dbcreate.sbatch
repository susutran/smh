#!/bin/bash
#SBATCH --job-name=smh_pharmdb
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/pharmdb-%j.out
#SBATCH --error=logs/pharmdb-%j.err
#
# Pharmacophore stage P2a: build the pharmit database over the screening
# library, locally, in pharmit.sif.
#
#   sbatch sbatch/pharmit_dbcreate.sbatch ESR1_ant out/pharm/ESR1_ant_confs.sdf
#
# Several conformer chunks at once (dbcreate takes repeated -in):
#   sbatch sbatch/pharmit_dbcreate.sbatch ESR1_ant out/pharm/ESR1_ant_confs_*.sdf
#
# dbcreate does NOT generate conformers -- it reads the ones in the SDF. Run
# sbatch/pharm_conformers.sbatch first, or the database holds one rigid
# conformer per ligand and the screen measures how lucky ETKDG was.
#
# The database directory is rebuilt from scratch each time: pharmit has no
# incremental add, and a half-written database that is silently searched
# would be the worst possible failure here. Delete-and-recreate is explicit.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
PHARMIT_SIF="${SMH_PHARMIT_SIF:-$REPO/containers/pharmit.sif}"

if [[ $# -lt 2 ]]; then
    echo "Usage: sbatch $0 <TARGET> <conformers.sdf> [more.sdf ...]" >&2
    exit 2
fi

TARGET="$1"; shift

# A .sif file OR an unpacked sandbox directory: apptainer runs either, and
# the sandbox is the route that works for this image, whose 2016 schema v1
# manifest apptainer's OCI fetcher refuses. See containers/pharmit_fetch.sh.
if [[ ! -f "$PHARMIT_SIF" && ! -d "$PHARMIT_SIF" ]]; then
    echo "ERROR: container not found: $PHARMIT_SIF" >&2
    echo "Get it with: bash $REPO/containers/pharmit_fetch.sh" >&2
    echo "then: export SMH_PHARMIT_SIF=$REPO/containers/pharmit-rootfs" >&2
    exit 1
fi

IN_ARGS=()
for f in "$@"; do
    [[ "$f" = /* ]] || f="$REPO/$f"
    if [[ ! -f "$f" ]]; then
        echo "ERROR: not found: $f" >&2
        exit 1
    fi
    IN_ARGS+=(-in "$f")
done

DBDIR="$REPO/out/pharm/db_$TARGET"
mkdir -p "$REPO/logs" "$REPO/out/pharm"

echo "=== smh pharmacophore P2a: pharmit dbcreate ==="
echo "repo:      $REPO"
echo "container: $PHARMIT_SIF"
echo "target:    $TARGET"
echo "inputs:    ${#IN_ARGS[@]} / 2 file(s)"
echo "dbdir:     $DBDIR"
echo "node:      $(hostname)"
echo "started:   $(date -Is)"
echo

if [[ -e "$DBDIR" ]]; then
    echo "removing the existing database (no incremental add in pharmit)"
    rm -rf "$DBDIR"
fi
mkdir -p "$DBDIR"

apptainer exec \
    --bind "$REPO:$REPO" \
    "$PHARMIT_SIF" \
    pharmitserver -cmd dbcreate -dbdir "$DBDIR" "${IN_ARGS[@]}" \
    -nthreads "${SLURM_CPUS_PER_TASK:-4}"

echo
echo "database: $DBDIR ($(du -sh "$DBDIR" | cut -f1))"
if [[ -f "$DBDIR/dbinfo.json" ]]; then
    echo "dbinfo.json:"
    cat "$DBDIR/dbinfo.json"
    echo
    echo "Check numConfs above against the conformer count the prep job"
    echo "reported. A large shortfall means molecules were dropped."
fi
echo
echo "finished:  $(date -Is)"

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
echo "inputs:    $(( ${#IN_ARGS[@]} / 2 )) file(s)"
echo "dbdir:     $DBDIR"
echo "node:      $(hostname)"
echo "started:   $(date -Is)"
echo

# pharmitserver must CREATE the database directory itself. main.cpp does:
#
#     if (!filesystem::create_directory(Database[i])) { "Unable to create
#     database directory ..."; exit(-1); }
#
# and boost::filesystem::create_directory returns FALSE when the directory
# already exists -- it is true only when it actually made it. So an existing
# dbdir is a hard failure, which is exactly what
# `Unable to create database directory /u/susunt2/smh/out/pharm/db_ESR1_ant`
# was: this script used to mkdir it first. Never pre-create it. The PARENT
# must exist, because create_directory makes one level only.
if [[ -e "$DBDIR" ]]; then
    echo "removing the existing database: pharmit has no incremental add,"
    echo "and it refuses to run at all if the directory is already there."
    rm -rf "$DBDIR"
fi
if [[ -e "$DBDIR" ]]; then
    echo "ERROR: could not remove $DBDIR" >&2
    exit 1
fi

# stdbuf -oL: pharmit writes progress to cout, which is BLOCK-buffered when
# stdout is a SLURM file. Job 13039854 aborted and took its whole buffer with
# it, so the log showed nothing and the failure could not be diagnosed from
# it. Line-buffering costs nothing here and means an abort leaves evidence.
#
# No -nthreads: main.cpp reads NThreads only in handle_dbsearch_cmd. dbcreate
# ignores it -- its own comment is "openbabel can't handled multithreaded
# reading, so we actually have to fork off a process for each database" -- so
# passing it was noise in the command that failed.
stdbuf -oL -eL apptainer exec \
    --bind "$REPO:$REPO" \
    "$PHARMIT_SIF" \
    pharmitserver -cmd dbcreate -dbdir "$DBDIR" "${IN_ARGS[@]}"

echo
# `set -e` catches a non-zero exit, but check the product too: this binary
# prints its complaints to stderr and a silent half-built database searched
# later would be far worse than a failed job.
if [[ ! -d "$DBDIR" ]]; then
    echo "ERROR: $DBDIR was not created. The error above is the reason." >&2
    exit 1
fi
echo "database: $DBDIR ($(du -sh "$DBDIR" | cut -f1))"
if [[ -f "$DBDIR/dbinfo.json" ]]; then
    echo "dbinfo.json:"
    cat "$DBDIR/dbinfo.json"
    echo
    echo "Check numConfs above against the conformer count the prep job"
    echo "reported. A large shortfall means molecules were dropped."
else
    echo "ERROR: no dbinfo.json in $DBDIR, so the database is incomplete." >&2
    echo "Do NOT search it: a partial database silently returns fewer hits" >&2
    echo "and would read as poor enrichment." >&2
    exit 1
fi
echo
echo "finished:  $(date -Is)"

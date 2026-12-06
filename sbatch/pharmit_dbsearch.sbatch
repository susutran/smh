#!/bin/bash
#SBATCH --job-name=smh_pharmsearch
#SBATCH --account=rgmullen-chbe-eng
#SBATCH --partition=secondary
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/pharmsearch-%j.out
#SBATCH --error=logs/pharmsearch-%j.err
#
# Pharmacophore stage P2b: search the local pharmit database with the query.
#
#   sbatch sbatch/pharmit_dbsearch.sbatch ESR1_ant data/pharm/ESR1_ant/query.json
#
# The query is a pharmit session JSON -- the file the web UI's "Save session"
# button produces, which is also what this binary parses (pharmarec.cpp reads
# root["points"], each with name/x/y/z/radius/enabled). Build the query in
# the UI against the LIT-PCBA template complex, save it, commit it here.
#
# No -max-hits: every molecule that matches is returned, so the screen is a
# full hit set and recall is not bounded by a cap. Capping would make "the
# screen missed it" and "the cap cut it" indistinguishable.
#
# -sort-rmsd is passed even though we rank on the SD property, so that the
# text output and the SDF agree on order if anyone reads them by eye.

set -euo pipefail

REPO="${SMH_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}"
PHARMIT_SIF="${SMH_PHARMIT_SIF:-$REPO/containers/pharmit.sif}"

if [[ $# -lt 2 ]]; then
    echo "Usage: sbatch $0 <TARGET> <query.json> [extra pharmitserver args]" >&2
    exit 2
fi

TARGET="$1"; QUERY="$2"; shift 2
[[ "$QUERY" = /* ]] || QUERY="$REPO/$QUERY"

DBDIR="$REPO/out/pharm/db_$TARGET"
if [[ ! -f "$QUERY" ]]; then
    echo "ERROR: not found: $QUERY" >&2
    exit 1
fi
# A .sif file OR an unpacked sandbox directory: apptainer runs either, and the
# sandbox is the route that works for this image, whose 2016 schema v1
# manifest apptainer's OCI fetcher refuses. See containers/pharmit_fetch.sh.
if [[ ! -f "$PHARMIT_SIF" && ! -d "$PHARMIT_SIF" ]]; then
    echo "ERROR: container not found: $PHARMIT_SIF" >&2
    echo "Get it with: bash $REPO/containers/pharmit_fetch.sh" >&2
    echo "then: export SMH_PHARMIT_SIF=$REPO/containers/pharmit-rootfs" >&2
    exit 1
fi
if [[ ! -d "$DBDIR" ]]; then
    echo "ERROR: no database at $DBDIR" >&2
    echo "Run sbatch/pharmit_dbcreate.sbatch $TARGET <conformers.sdf> first." >&2
    exit 1
fi

mkdir -p "$REPO/logs" "$REPO/out/pharm"
HITS="$REPO/out/pharm/${TARGET}_pharmit_hits.sdf"

echo "=== smh pharmacophore P2b: pharmit dbsearch ==="
echo "repo:      $REPO"
echo "container: $PHARMIT_SIF"
echo "target:    $TARGET"
echo "query:     $QUERY"
echo "dbdir:     $DBDIR"
echo "node:      $(hostname)"
echo "started:   $(date -Is)"
echo
echo "--- query ---"
apptainer exec --bind "$REPO:$REPO" "$PHARMIT_SIF" \
    python3 "$REPO/src/pharm_query.py" describe "$QUERY" 2>/dev/null \
    || python3 "$REPO/src/pharm_query.py" describe "$QUERY" || true
echo

apptainer exec \
    --bind "$REPO:$REPO" \
    "$PHARMIT_SIF" \
    pharmitserver -cmd dbsearch -dbdir "$DBDIR" -in "$QUERY" \
    -out "$HITS" -sort-rmsd -extra-info \
    -nthreads "${SLURM_CPUS_PER_TASK:-4}" "$@"

echo
echo "hits: $HITS ($(grep -c '\$\$\$\$' "$HITS" 2>/dev/null || echo 0) records)"
echo
echo "Next:"
echo "  src/pharm_hits.py --from pharmit $HITS --target $TARGET \\"
echo "      --labels data/litpcba/prepared/$TARGET/labels.csv \\"
echo "      -o out/pharm_hits_$TARGET.csv"
echo
echo "The SD property carrying match quality is 'rmsd' (or 'sim' for a shape"
echo "query); pharm_hits.py finds it on its own. Do not rank on file order:"
echo "outputMols writes in database order, not sorted."
echo
echo "finished:  $(date -Is)"

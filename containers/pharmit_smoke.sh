#!/bin/bash
# Isolate why `pharmitserver -cmd dbcreate` aborts.
#
#   bash containers/pharmit_smoke.sh out/pharm/ESR1_ant_confs_0000.sdf
#
# Run it on a LOGIN NODE. Takes under a minute. It is read-only except for
# scratch directories it makes and removes itself.
#
# Job 13039854 died with SIGABRT after 7 seconds and printed nothing of its
# own. That rules out pharmit's own error paths, which all print and exit(-1);
# an abort with no message is an uncaught C++ exception or a failed assert().
# pharmerdb.cpp is full of asserts (`assert(info)` on every fopen), and their
# messages go to stderr unbuffered -- but cout is BLOCK-buffered when stdout
# is a file, so anything pharmit printed before aborting was lost with the
# buffer. Running it in a terminal, where stdout is line-buffered, gets the
# message back. That is the whole point of this script.
#
# It then separates the two candidate causes:
#
#   A. the DATA  -- a molecule the 2016 OpenBabel or addMolToDatabase chokes
#      on. Test 2 uses five molecules; test 3 uses the whole chunk.
#   B. the FILESYSTEM -- /u/susunt2 is NFS, and pharmerdb keeps a dozen
#      FILE* streams plus the shape index open at once. Test 4 builds the
#      same tiny database on node-local disk instead.
#
# Whichever test fails tells you which it is. Paste the whole output back.

set -uo pipefail

REPO="${SMH_REPO:-$PWD}"
PHARMIT="${SMH_PHARMIT_SIF:-$REPO/containers/pharmit-rootfs}"
PREP="${SMH_PREP_SIF:-$REPO/containers/prep.sif}"

CHUNK="${1:-}"
if [[ -z "$CHUNK" ]]; then
    echo "Usage: bash $0 <one conformer .sdf>" >&2
    exit 2
fi
[[ "$CHUNK" = /* ]] || CHUNK="$REPO/$CHUNK"

if [[ ! -e "$PHARMIT" ]]; then
    echo "ERROR: no pharmit container at $PHARMIT" >&2
    exit 1
fi
if [[ ! -f "$CHUNK" ]]; then
    echo "ERROR: no such file: $CHUNK" >&2
    exit 1
fi

SCRATCH="$REPO/out/pharm/smoke"
rm -rf "$SCRATCH"
mkdir -p "$SCRATCH"

run_pharmit() {   # run_pharmit <label> <dbdir> <input...>
    local label="$1" dbdir="$2"; shift 2
    local args=()
    for f in "$@"; do args+=(-in "$f"); done
    echo
    echo "### $label"
    echo "    dbdir: $dbdir"
    rm -rf "$dbdir"
    # stdbuf keeps pharmit's cout line-buffered so nothing is lost on abort.
    # Both streams are merged so the ordering is honest.
    stdbuf -oL -eL apptainer exec --bind "$REPO:$REPO" "$PHARMIT" \
        pharmitserver -cmd dbcreate -dbdir "$dbdir" "${args[@]}" 2>&1 \
        | sed 's/^/    | /'
    local rc=${PIPESTATUS[0]}
    echo "    exit: $rc"
    if [[ -f "$dbdir/dbinfo.json" ]]; then
        echo "    dbinfo.json: $(cat "$dbdir/dbinfo.json")"
    else
        echo "    dbinfo.json: ABSENT"
    fi
    return 0
}

echo "=== pharmit dbcreate smoke test ==="
echo "repo:      $REPO"
echo "container: $PHARMIT"
echo "chunk:     $CHUNK ($(du -h "$CHUNK" | cut -f1), \
$(grep -c '^\$\$\$\$' "$CHUNK" 2>/dev/null || echo '?') records)"
echo "node:      $(hostname)"
echo "filesystem of repo: $(df -PT "$REPO" 2>/dev/null | awk 'NR==2{print $2" on "$1}')"
echo

echo "### test 1: does the binary respond at all"
apptainer exec "$PHARMIT" pharmitserver -cmd dbcreate 2>&1 | head -3 \
    | sed 's/^/    | /'
echo "    (expected: 'Need to specify location of database directory')"

# Five molecules, every conformer kept. ReadMCMol groups consecutive records
# that share a title into one multi-conformer molecule, which is what the
# conformer stage writes, so cutting on title boundaries keeps that intact.
echo
echo "### building a 5-molecule input"
if [[ -f "$PREP" ]]; then
    apptainer exec --bind "$REPO:$REPO" "$PREP" python3 - \
        "$CHUNK" "$SCRATCH/tiny.sdf" <<'PY'
import sys
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
src, dst = sys.argv[1], sys.argv[2]
w = Chem.SDWriter(dst)
seen, kept = [], 0
for mol in Chem.ForwardSDMolSupplier(src, sanitize=False, removeHs=False):
    if mol is None:
        continue
    name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
    if name not in seen:
        if len(seen) == 5:
            break
        seen.append(name)
    w.write(mol)
    kept += 1
w.close()
print(f"    {kept} records, {len(seen)} molecules -> {dst}")
PY
else
    echo "    (no prep.sif, skipping: tests 2 and 4 will be skipped too)"
fi

if [[ -f "$SCRATCH/tiny.sdf" ]]; then
    run_pharmit "test 2: 5 molecules, database on the repo filesystem" \
        "$SCRATCH/db_tiny" "$SCRATCH/tiny.sdf"
fi

run_pharmit "test 3: the whole chunk, database on the repo filesystem" \
    "$SCRATCH/db_chunk" "$CHUNK"

if [[ -f "$SCRATCH/tiny.sdf" ]]; then
    LOCAL="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/pharmit-smoke-$$"
    mkdir -p "$LOCAL"
    cp "$SCRATCH/tiny.sdf" "$LOCAL/tiny.sdf"
    echo
    echo "### test 4: 5 molecules, database on node-local disk ($LOCAL)"
    rm -rf "$LOCAL/db_tiny"
    stdbuf -oL -eL apptainer exec --bind "$LOCAL:$LOCAL" "$PHARMIT" \
        pharmitserver -cmd dbcreate -dbdir "$LOCAL/db_tiny" \
        -in "$LOCAL/tiny.sdf" 2>&1 | sed 's/^/    | /'
    echo "    exit: ${PIPESTATUS[0]}"
    if [[ -f "$LOCAL/db_tiny/dbinfo.json" ]]; then
        echo "    dbinfo.json: $(cat "$LOCAL/db_tiny/dbinfo.json")"
    else
        echo "    dbinfo.json: ABSENT"
    fi
    rm -rf "$LOCAL"
fi

echo
echo "=== how to read this ==="
echo "test 2 fails, test 4 works -> the filesystem. Build on local disk and"
echo "                              copy the database back."
echo "test 2 works, test 3 fails -> the data. One molecule in the chunk is"
echo "                              the problem; bisect it."
echo "both 2 and 4 fail          -> the binary or its environment, and the"
echo "                              message above now says which."
echo
echo "Paste all of this back, including the '|' lines."

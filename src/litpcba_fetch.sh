#!/bin/bash
#
# Download and extract LIT-PCBA.
#
#   bash src/litpcba_fetch.sh                 # into data/litpcba/raw
#   bash src/litpcba_fetch.sh /path/to/dest
#
# Run this on a LOGIN node: compute nodes on Campus Cluster have no outbound
# network. It is a single ~GB-scale archive for all 15 targets; there are no
# per-target downloads on the LIT-PCBA site.
#
# The archive is third-party data. It is extracted into its own empty
# directory, and the member list is checked for absolute paths and ".."
# before anything is written.

set -euo pipefail

URL="${SMH_LITPCBA_URL:-http://drugdesign.unistra.fr/LIT-PCBA/Files/LIT-PCBA.tgz}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="${1:-$REPO/data/litpcba/raw}"
TGZ="$REPO/data/litpcba/LIT-PCBA.tgz"

mkdir -p "$(dirname "$TGZ")" "$DEST"

if [[ -s "$TGZ" ]]; then
    echo "archive already present: $TGZ ($(du -h "$TGZ" | cut -f1))"
else
    echo "downloading $URL"
    # -C - resumes a partial download; the site is slow and times out.
    curl -fL -C - -o "$TGZ" "$URL"
fi

echo "sha256: $(sha256sum "$TGZ" | cut -d' ' -f1)"
echo "bytes:  $(stat -c %s "$TGZ")"

echo "checking archive members for unsafe paths"
if tar -tzf "$TGZ" | grep -E '^/|(^|/)\.\.(/|$)' | head; then
    echo "ERROR: archive contains absolute or parent paths; not extracting" >&2
    exit 1
fi

echo "top-level entries:"
tar -tzf "$TGZ" | awk -F/ '{print $1}' | sort -u | head -40

echo "extracting into $DEST"
tar -xzf "$TGZ" -C "$DEST" --no-same-owner --no-same-permissions

echo
echo "target directories found:"
find "$DEST" -maxdepth 3 -name 'active*.smi' -printf '%h\n' | sort -u

echo
echo "done. Next: python3 src/litpcba.py inventory $DEST"

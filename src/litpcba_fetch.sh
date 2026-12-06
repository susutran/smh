#!/bin/bash
#
# Download and extract LIT-PCBA.
#
#   bash src/litpcba_fetch.sh                      # full set, into data/litpcba/raw
#   SMH_LITPCBA_VARIANT=ave_unbiased bash src/litpcba_fetch.sh
#   SMH_LITPCBA_URL=<url> bash src/litpcba_fetch.sh
#   bash src/litpcba_fetch.sh /path/to/dest
#
# Run this on a LOGIN node: compute nodes on Campus Cluster have no outbound
# network. It is one archive for all 15 targets; there are no per-target
# downloads.
#
# Which variant: the DEFAULT is the full set. The AVE-unbiased set exists to
# debias ML train/test splits, which this project does not do -- it is a
# retrospective docking benchmark with no training -- and it throws away
# actives. Use the full set unless you decide otherwise and say so in the
# write-up.
#
# The old http://drugdesign.unistra.fr/LIT-PCBA/Files/LIT-PCBA.tgz is dead: it
# answers with a ~270-byte redirect page, which curl -f does not treat as an
# error because the status is 200. Hence the gzip-magic and minimum-size
# checks below -- a 269-byte "archive" must fail here and not two steps later
# as a confusing tar error.
#
# The archive is third-party data. It is extracted into its own directory, and
# the member list is checked for absolute paths and ".." before anything is
# written.

set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="${1:-$REPO/data/litpcba/raw}"
VARIANT="${SMH_LITPCBA_VARIANT:-full}"
MIN_BYTES="${SMH_LITPCBA_MIN_BYTES:-10000000}"   # 10 MB; the real archive is far bigger

case "$VARIANT" in
    full)          NAME="LIT-PCBA_full.tar.gz" ;;
    ave_unbiased)  NAME="LIT-PCBA_AVE_unbiased.tar.gz" ;;
    *) echo "ERROR: SMH_LITPCBA_VARIANT must be 'full' or 'ave_unbiased'" >&2; exit 2 ;;
esac

# Tried in order, https first: the host redirects http -> https, and a plain
# http fetch of the old path returned the redirect page rather than following
# through. Verified live 2026-12-06 with a HEAD request:
#   LIT-PCBA_full.tar.gz          200  53,808,785 bytes  application/x-gzip
#   LIT-PCBA_AVE_unbiased.tar.gz  200  57,399,933 bytes  application/x-gzip
#   LIT-PCBA/Files/LIT-PCBA.tgz   404  (the old path, now dead)
# Override entirely with SMH_LITPCBA_URL.
if [[ -n "${SMH_LITPCBA_URL:-}" ]]; then
    URLS=("$SMH_LITPCBA_URL")
    NAME="$(basename "${SMH_LITPCBA_URL%%\?*}")"
else
    URLS=("https://drugdesign.unistra.fr/downloads/datasets/$NAME"
          "http://drugdesign.unistra.fr/downloads/datasets/$NAME")
fi

ARCHIVE="$REPO/data/litpcba/$NAME"
mkdir -p "$(dirname "$ARCHIVE")" "$DEST"

is_gzip() {
    [[ -s "$1" ]] && [[ "$(head -c2 "$1" | od -An -tx1 | tr -d ' \n')" == "1f8b" ]]
}

big_enough() {
    [[ -f "$1" ]] && [[ "$(stat -c %s "$1")" -ge "$MIN_BYTES" ]]
}

if is_gzip "$ARCHIVE" && big_enough "$ARCHIVE"; then
    echo "archive already present: $ARCHIVE ($(du -h "$ARCHIVE" | cut -f1))"
else
    if [[ -e "$ARCHIVE" ]]; then
        # A previous attempt left something that is not a usable archive.
        # Resuming onto it with -C - would append to junk, so move it aside.
        mv -f "$ARCHIVE" "$ARCHIVE.bad.$(date +%s)"
        echo "set aside a previous non-gzip or truncated download"
    fi
    ok=0
    for url in "${URLS[@]}"; do
        echo "downloading $url"
        if curl -fL --retry 3 --retry-delay 5 --connect-timeout 30 \
                -o "$ARCHIVE" "$url"; then
            if is_gzip "$ARCHIVE" && big_enough "$ARCHIVE"; then
                ok=1
                break
            fi
            echo "  got $(stat -c %s "$ARCHIVE") bytes, and it is not a gzip" \
                 "archive of at least $MIN_BYTES bytes:" >&2
            head -c 300 "$ARCHIVE" >&2; echo >&2
            mv -f "$ARCHIVE" "$ARCHIVE.bad.$(date +%s)"
        fi
        echo "  that URL did not work; trying the next" >&2
    done
    if [[ $ok -ne 1 ]]; then
        echo "ERROR: could not download a usable $NAME." >&2
        echo "Open https://lab.drugdesign.unistra.fr/datasets/lit-pcba/ for the" >&2
        echo "current link, then re-run with SMH_LITPCBA_URL=<that url>." >&2
        exit 1
    fi
fi

echo "variant: $VARIANT"
echo "sha256:  $(sha256sum "$ARCHIVE" | cut -d' ' -f1)"
echo "bytes:   $(stat -c %s "$ARCHIVE")"

echo "checking archive members for unsafe paths"
if tar -tzf "$ARCHIVE" | grep -E '^/|(^|/)\.\.(/|$)' | head; then
    echo "ERROR: archive contains absolute or parent paths; not extracting" >&2
    exit 1
fi

echo "top-level entries:"
tar -tzf "$ARCHIVE" | awk -F/ '{print $1}' | sort -u | head -40

echo "extracting into $DEST"
tar -xzf "$ARCHIVE" -C "$DEST" --no-same-owner --no-same-permissions

echo
echo "target directories found:"
find "$DEST" -maxdepth 4 -name 'active*.smi' -printf '%h\n' | sort -u

echo
echo "done. Next: python3 src/litpcba.py inventory $DEST"

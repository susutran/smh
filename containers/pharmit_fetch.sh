#!/bin/bash
# Fetch dkoes/pharmit into a runnable sandbox directory, using only curl,
# python3 and tar.
#
#   bash containers/pharmit_fetch.sh [destination]
#
# Default destination: containers/pharmit-rootfs
#
# WHY THIS EXISTS
#
# `apptainer build pharmit.sif containers/pharmit.def` fails with:
#
#   FATAL: conveyor failed to get: unsupported MediaType:
#   "application/vnd.docker.distribution.manifest.v1+prettyjws"
#
# dkoes/pharmit was pushed in 2016 and is stored as a Docker **schema v1**
# manifest. Apptainer's OCI fetcher (go-containerregistry) refuses schema v1
# outright -- see github.com/google/go-containerregistry/issues/377. It is
# not a network or a permissions problem and retrying will not help. The
# registry will not re-encode a schema v1 manifest as v2 on request either,
# so `apptainer pull docker://...` cannot be made to work for this image.
#
# But a container image is just tarballs. The registry serves the layer blobs
# over plain HTTPS whatever the manifest version is, and apptainer can run a
# plain directory. So this script fetches the blobs and unpacks them, and then
# pharmitserver runs out of the directory with no build and no conversion:
#
#   apptainer exec containers/pharmit-rootfs pharmitserver --help
#
# If `skopeo` happens to be installed, this one-liner is the tidier route and
# this script is unnecessary:
#
#   skopeo copy docker://dkoes/pharmit:latest oci-archive:pharmit.oci
#   apptainer build pharmit.sif oci-archive:pharmit.oci
#
# Verified 2026-12-06: 5 distinct layers, ~527 MB compressed, unpacking to a
# complete Ubuntu 14.04 rootfs with pharmitserver and every library it needs
# (boost 1.54, libopenbabel.so.4, libjsoncpp.so.0, libann.so.0, libfcgi.so.0,
# libcgicc.so.5, libtcmalloc_minimal.so.4).

set -euo pipefail

IMAGE="${PHARMIT_IMAGE:-dkoes/pharmit}"
TAG="${PHARMIT_TAG:-latest}"
BIN_IN_IMAGE="/root/pharmit-code/src/Release/pharmitserver"

DEST="${1:-}"
if [[ -z "$DEST" ]]; then
    here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    DEST="$here/pharmit-rootfs"
fi

for tool in curl python3 tar; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: $tool is required and not on PATH" >&2
        exit 1
    fi
done

WORK="$(mktemp -d "${TMPDIR:-/tmp}/pharmit-fetch-XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

echo "=== fetching $IMAGE:$TAG ==="
echo "work:        $WORK"
echo "destination: $DEST"
echo

echo "--- auth token ---"
TOKEN="$(curl -fsS --max-time 60 \
    "https://auth.docker.io/token?service=registry.docker.io&scope=repository:${IMAGE}:pull" \
    | python3 -c 'import json,sys; print(json.load(sys.stdin)["token"])')"
echo "ok"

echo "--- manifest ---"
curl -fsS --max-time 60 -H "Authorization: Bearer $TOKEN" \
    -H "Accept: application/vnd.docker.distribution.manifest.v2+json" \
    -H "Accept: application/vnd.oci.image.manifest.v1+json" \
    "https://registry-1.docker.io/v2/${IMAGE}/manifests/${TAG}" \
    -o "$WORK/manifest.json"

# Schema v1 lists `fsLayers` NEWEST FIRST; schema v2 lists `layers` OLDEST
# FIRST. Both are handled, and both are emitted here oldest-first so the
# extraction order below is always the same. Duplicate digests (schema v1
# repeats empty layers) are collapsed, keeping first appearance.
python3 - "$WORK/manifest.json" > "$WORK/layers.txt" <<'PY'
import json, sys

m = json.load(open(sys.argv[1]))
if "fsLayers" in m:
    digests = [l["blobSum"] for l in m["fsLayers"]][::-1]   # -> oldest first
elif "layers" in m:
    digests = [l["digest"] for l in m["layers"]]
else:
    sys.exit("no fsLayers or layers in manifest")

seen, out = set(), []
for d in digests:
    if d not in seen:
        seen.add(d)
        out.append(d)
print("\n".join(out))
PY

N="$(wc -l < "$WORK/layers.txt" | tr -d ' ')"
echo "$N distinct layer(s), oldest first"

echo "--- blobs ---"
i=0
while read -r digest; do
    i=$((i + 1))
    out="$WORK/layer_$(printf '%02d' "$i").tar.gz"
    echo "  [$i/$N] ${digest:0:19}..."
    # -L: blobs are served as a redirect to a CDN.
    curl -fsSL --max-time 1800 -H "Authorization: Bearer $TOKEN" \
        "https://registry-1.docker.io/v2/${IMAGE}/blobs/${digest}" -o "$out"
done < "$WORK/layers.txt"

echo "--- unpacking ---"
if [[ -e "$DEST" ]]; then
    echo "ERROR: $DEST already exists. Remove it or pass another path." >&2
    exit 1
fi
mkdir -p "$DEST"
for out in "$WORK"/layer_*.tar.gz; do
    echo "  $(basename "$out")"
    # A layer tarball may carry device nodes and setuid bits that an
    # unprivileged tar cannot create. They are irrelevant to running a
    # command-line binary, so failures on individual entries are tolerated
    # and the extraction is checked by what it produced, below.
    tar xzf "$out" -C "$DEST" --no-same-owner --no-same-permissions \
        2>/dev/null || true
done

echo "--- checking ---"
if [[ ! -f "$DEST$BIN_IN_IMAGE" ]]; then
    echo "ERROR: $BIN_IN_IMAGE is not in the unpacked image." >&2
    echo "The image layout changed; do not guess, report this." >&2
    exit 1
fi
chmod +x "$DEST$BIN_IN_IMAGE" 2>/dev/null || true
mkdir -p "$DEST/usr/local/bin"
ln -sf "$BIN_IN_IMAGE" "$DEST/usr/local/bin/pharmitserver"

missing=0
for lib in libjsoncpp.so.0 libann.so.0 libfcgi.so.0 libcgicc.so.5 \
           libtcmalloc_minimal.so.4 libopenbabel.so.4 \
           libboost_serialization.so.1.54.0; do
    if ! find "$DEST/usr/lib" "$DEST/lib" -name "$lib" 2>/dev/null \
            | grep -q .; then
        echo "  MISSING $lib"
        missing=$((missing + 1))
    fi
done
if (( missing )); then
    echo "ERROR: $missing expected library/libraries missing from the image." >&2
    exit 1
fi

echo "ok: pharmitserver and all $(( 7 )) expected libraries are present"
echo "size: $(du -sh "$DEST" | cut -f1)"
echo
echo "=== run it ==="
echo "  apptainer exec $DEST pharmitserver --help"
echo
echo "No build and no manifest conversion is needed: apptainer runs a"
echo "directory as well as a .sif. If you would rather have a single file,"
echo "this may work and is not required:"
echo "  apptainer build containers/pharmit.sif $DEST"
echo
echo "Then point the job scripts at whichever you have:"
echo "  export SMH_PHARMIT_SIF=$DEST"

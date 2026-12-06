#!/usr/bin/env python3
"""
Split an SDF into N chunks of whole records, for a SLURM array.

Chunking up front rather than slicing inside each task, because a file on
disk is what makes a run resumable: a killed or requeued task re-docks its
own chunk and nothing else, and the chunk boundaries do not move between
submissions.

Records are delimited by a line that is exactly "$$$$", which is the SDF
format, so this needs no chemistry toolkit and will not fail to parse a
molecule that docks perfectly well.

  python3 src/sdf_split.py screen.sdf --chunks 8 -o out/chunks/ESR1_ant
  python3 src/sdf_split.py screen.sdf --per-chunk 500 -o out/chunks/ESR1_ant

Writes <prefix>_000.sdf ... and <prefix>_manifest.json with the record count
of every chunk, so a later step can tell a short chunk from a truncated one.
"""

import argparse
import json
import sys
from pathlib import Path


def records(path):
    """Yield one SDF record at a time, as a list of lines."""
    buf = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            buf.append(line)
            if line.rstrip("\r\n") == "$$$$":
                yield buf
                buf = []
    if any(l.strip() for l in buf):
        print(f"warning: {path} ends with {len(buf)} line(s) after the last "
              "'$$$$'; a truncated final record is being dropped",
              file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sdf", type=Path)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--chunks", type=int, help="number of chunks")
    g.add_argument("--per-chunk", type=int, help="records per chunk")
    p.add_argument("-o", "--prefix", required=True,
                   help="output prefix, e.g. out/chunks/ESR1_ant")
    args = p.parse_args()

    if not args.sdf.is_file():
        sys.exit(f"Error: no such file: {args.sdf}")

    recs = list(records(args.sdf))
    n = len(recs)
    if n == 0:
        sys.exit(f"Error: no records in {args.sdf}")

    if args.per_chunk:
        size = args.per_chunk
        n_chunks = -(-n // size)
    else:
        n_chunks = min(args.chunks, n)
        size = -(-n // n_chunks)

    prefix = Path(args.prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)

    counts = {}
    for i in range(n_chunks):
        part = recs[i * size:(i + 1) * size]
        if not part:
            break
        path = prefix.with_name(f"{prefix.name}_{i:03d}.sdf")
        with open(path, "w") as fh:
            for r in part:
                fh.writelines(r)
        counts[path.name] = len(part)

    manifest = {
        "source": str(args.sdf),
        "n_records": n,
        "n_chunks": len(counts),
        "records_per_chunk": size,
        "chunks": counts,
    }
    mpath = prefix.with_name(f"{prefix.name}_manifest.json")
    with open(mpath, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")

    print(f"{n} records -> {len(counts)} chunk(s) of up to {size}")
    for name, c in counts.items():
        print(f"  {name}: {c}")
    print(f"wrote {mpath}")
    print(f"\nArray range: --array=0-{len(counts) - 1}")


if __name__ == "__main__":
    main()

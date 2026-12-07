#!/usr/bin/env python3
"""
LIT-PCBA data inventory and screening-set preparation.

Two subcommands:

  inventory  Walk an extracted LIT-PCBA tree and report, per target, the real
             number of actives and inactives, duplicate SMILES within each
             class, SMILES appearing in BOTH classes, and which structure
             files (protein/ligand mol2) are present. Writes a TSV.

  prepare    For the chosen targets, keep all actives, subsample the inactives
             with a FIXED seed, and write the screening set plus a manifest
             recording the seed, the counts and sha256 of every input and
             output. Nothing downstream is reproducible without that manifest.

Stdlib only, so it runs with the bare `python3` on a login node -- no
container, no RDKit. `--canonical` additionally canonicalizes SMILES with
RDKit when it happens to be importable (run inside prep.sif for that);
without it, duplicate detection is raw-string only and will UNDERCOUNT
duplicates that differ only in SMILES writing.

Usage:
  python3 src/litpcba.py inventory data/litpcba/raw
  python3 src/litpcba.py inventory data/litpcba/raw --canonical
  python3 src/litpcba.py prepare data/litpcba/raw \
      --targets ESR1_ant MAPK1 --n-inactives 10000 --seed 20261206
"""

import argparse
import hashlib
import json
import random
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = 1

# LIT-PCBA ships, per target directory:
#   active.smi / inactive.smi            full sets ("SMILES SID" per line)
#   active_T/V.smi, inactive_T/V.smi     the authors' train/validation split
#   <PDBID>_protein.mol2, <PDBID>_ligand.mol2
# We deliberately use the FULL sets, not _T/_V: this is a retrospective
# docking benchmark with no training, so the authors' ML split is irrelevant
# and using only _V would silently throw away most of the data.
# Name variants seen or plausible across LIT-PCBA releases, lower-cased. The
# archive's exact spelling is not something to hardcode on faith: the first
# run failed with "no active.smi found" on a tree that clearly had the data,
# and a hardcoded name gives no clue which part was wrong.
ACTIVE_NAMES = ("active.smi", "actives.smi", "active_full.smi")
INACTIVE_NAMES = ("inactive.smi", "inactives.smi", "inactive_full.smi")
ACTIVE_FILE = ACTIVE_NAMES[0]
INACTIVE_FILE = INACTIVE_NAMES[0]


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def read_smi(path):
    """Yield (sid, smiles) from a LIT-PCBA .smi file.

    Lines are "<SMILES> <SID>" with no header. Malformed lines are reported
    and skipped rather than fatal, but the count of them is returned so a
    quietly truncated download cannot pass as a clean file.
    """
    rows, bad = [], []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for lineno, line in enumerate(fh, start=1):
            parts = line.split()
            if not parts:
                continue
            if len(parts) < 2:
                bad.append(lineno)
                continue
            rows.append((parts[1], parts[0]))
    return rows, bad


def canonicalizer(enabled):
    """Return a SMILES -> key function. Identity unless RDKit is available."""
    if not enabled:
        return (lambda s: s), False
    try:
        from rdkit import Chem, RDLogger
    except ImportError:
        print("warning: --canonical given but RDKit not importable; "
              "falling back to raw-string comparison", file=sys.stderr)
        return (lambda s: s), False
    RDLogger.DisableLog("rdApp.*")

    def key(s):
        mol = Chem.MolFromSmiles(s)
        return Chem.MolToSmiles(mol) if mol is not None else f"UNPARSED:{s}"

    return key, True


def pick(d, names):
    """The first file in d whose lower-cased name is in names, else None."""
    by_name = {p.name.lower(): p for p in d.iterdir() if p.is_file()}
    for n in names:
        if n in by_name:
            return by_name[n]
    return None


def find_targets(root):
    """Map target name -> directory, for every dir holding an actives file.

    Searches at any depth, so a wrapper directory inside the archive (the
    full set extracts into LIT-PCBA_full/) makes no difference.
    """
    root = Path(root)
    out = {}
    for path in sorted(root.rglob("*.smi")):
        if path.name.lower() in ACTIVE_NAMES:
            out[path.parent.name] = path.parent
    return out


def layout_report(root, limit=30):
    """What IS under root, for an error message that can be acted on."""
    root = Path(root)
    if not root.exists():
        return f"  {root} does not exist."
    smis = sorted(root.rglob("*.smi"))
    lines = []
    if smis:
        lines.append(f"  {len(smis)} .smi file(s) found; first {min(limit, len(smis))}:")
        lines += [f"    {p.relative_to(root)}" for p in smis[:limit]]
        lines.append("  None of their names matched: "
                     + ", ".join(ACTIVE_NAMES))
    else:
        others = sorted(p for p in root.rglob("*") if p.is_file())[:limit]
        lines.append("  no .smi files at all. First files found:")
        lines += [f"    {p.relative_to(root)}" for p in others] or ["    (none)"]
    return "\n".join(lines)


def cmd_inventory(args):
    targets = find_targets(args.root)
    if not targets:
        sys.exit(f"Error: no actives file found under {args.root}.\n"
                 + layout_report(args.root)
                 + "\nIf the real name is something else, say so and it can be "
                   "added to ACTIVE_NAMES.")

    key, canon = canonicalizer(args.canonical)
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    header = ["target", "n_active", "n_active_unique", "n_inactive",
              "n_inactive_unique", "n_in_both", "ratio", "mol2_files",
              "malformed_lines"]
    rows = []

    for name, d in targets.items():
        act, bad_a = read_smi(pick(d, ACTIVE_NAMES))
        inact_path = pick(d, INACTIVE_NAMES)
        if inact_path is not None:
            inact, bad_i = read_smi(inact_path)
        else:
            inact, bad_i = [], []
            print(f"warning: {name}: no inactives file (looked for "
                  f"{', '.join(INACTIVE_NAMES)})", file=sys.stderr)

        ka = {key(s) for _, s in act}
        ki = {key(s) for _, s in inact}
        both = ka & ki

        mol2 = sorted(p.name for p in d.glob("*.mol2"))
        rows.append([
            name, len(act), len(ka), len(inact), len(ki), len(both),
            f"{len(inact) / len(act):.1f}" if act else "NA",
            ";".join(mol2) if mol2 else "NONE",
            len(bad_a) + len(bad_i),
        ])

    rows.sort(key=lambda r: r[0])
    with open(out_path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    widths = [max(len(str(r[i])) for r in [header] + rows) for i in range(len(header))]
    for r in [header] + rows:
        print("  ".join(str(x).ljust(w) for x, w in zip(r, widths)))
    print(f"\nSMILES comparison: {'canonical (RDKit)' if canon else 'raw string'}")
    print(f"wrote {out_path}")
    print("\nn_in_both > 0 means the same structure is labelled active for one "
          "assay and inactive for another in the SAME target set; decide "
          "explicitly how to treat those before looking at any score.")


def cmd_prepare(args):
    targets = find_targets(args.root)
    missing = [t for t in args.targets if t not in targets]
    if missing:
        sys.exit(f"Error: target(s) not found under {args.root}: "
                 f"{', '.join(missing)}\nAvailable: {', '.join(sorted(targets))}")

    key, canon = canonicalizer(args.canonical)
    out_root = Path(args.out)
    out_root.mkdir(parents=True, exist_ok=True)

    for name in args.targets:
        d = targets[name]
        act_path, inact_path = pick(d, ACTIVE_NAMES), pick(d, INACTIVE_NAMES)
        if inact_path is None:
            sys.exit(f"Error: {name}: no inactives file in {d} (looked for "
                     f"{', '.join(INACTIVE_NAMES)})")
        act, _ = read_smi(act_path)
        inact, _ = read_smi(inact_path)

        # Collapse exact duplicates within each class. Duplicate actives are
        # perfectly correlated, so they move every enrichment metric without
        # adding information (arXiv 2507.21404 reports this for LIT-PCBA).
        # Exact duplicates can carry DIFFERENT SIDs, so the survivor is fixed
        # by rule -- lowest id by string sort -- and every dropped id is
        # written out, so the label table and the docked SDF cannot disagree
        # about which id survived.
        dup_log = []

        def dedupe(rows, cls):
            seen, out = {}, []
            for sid, smi in sorted(rows):
                k = key(smi)
                if k in seen:
                    dup_log.append((sid, smi, cls, seen[k]))
                    continue
                seen[k] = sid
                out.append((sid, smi))
            return out

        if args.dedupe:
            n_act_before, n_inact_before = len(act), len(inact)
            act = dedupe(act, "active")
            inact = dedupe(inact, "inactive")
            dup_act = n_act_before - len(act)
            dup_inact = n_inact_before - len(inact)
            if not canon:
                print(f"warning: {name}: deduplicating on RAW SMILES strings. "
                      "Run with --canonical (inside prep.sif) or duplicates "
                      "written differently will survive.", file=sys.stderr)
        else:
            dup_act = dup_inact = 0

        # The same structure is labelled active and inactive within one target
        # (8 molecules in ESR1_ant, 6 in MAPK1): different PubChem assays
        # disagree. Default is to remove it from BOTH classes. An ambiguous
        # label is not evidence either way: keeping it active rewards a method
        # for finding something the data cannot confirm, keeping it inactive
        # punishes a method for finding something that may well bind.
        ka = {key(s) for _, s in act}
        ki = {key(s) for _, s in inact}
        both = ka & ki
        dropped_act = dropped = 0
        if args.overlap == "drop-both":
            before_a, before_i = len(act), len(inact)
            act = [(sid, s) for sid, s in act if key(s) not in both]
            inact = [(sid, s) for sid, s in inact if key(s) not in both]
            dropped_act, dropped = before_a - len(act), before_i - len(inact)
        elif args.overlap == "drop-inactive":
            before = len(inact)
            inact = [(sid, s) for sid, s in inact if key(s) not in both]
            dropped = before - len(inact)
        elif both:
            print(f"warning: {name}: {len(both)} structure(s) labelled both "
                  "active and inactive, kept in both (--overlap report)",
                  file=sys.stderr)

        # Sort before sampling: the draw must not depend on the order the
        # file happened to be written in, so a re-download cannot change it.
        inact = sorted(set(inact))
        n_req = args.n_inactives
        if n_req <= 0 or n_req >= len(inact):
            picked, subsampled = inact, False
        else:
            picked = sorted(random.Random(args.seed).sample(inact, n_req))
            subsampled = True

        tdir = out_root / name
        tdir.mkdir(parents=True, exist_ok=True)

        # NOTE ON FORMAT -- this bit the project once, read it.
        # The files written here are NOT in LIT-PCBA's layout. LIT-PCBA's raw
        # active.smi / inactive.smi are headerless "<SMILES> <SID>". The
        # prepared files below are "<sid>\t<SMILES>\t<label>" WITH a header,
        # so:
        #   * column 0 is the SID, not the SMILES. A positional read such as
        #     line.split()[0] silently hands an integer to RDKit, which
        #     returns None for every row without raising.
        #   * `wc -l actives.smi` is n_actives + 1. The extra line is the
        #     header, not a count disagreement with labels.csv.
        # Read these through features.read_id_smiles / find_smiles_mapping,
        # which resolve columns by header name, never by position.
        def write_smi(path, rows, label):
            with open(path, "w") as fh:
                fh.write("sid\tSMILES\tlabel\n")
                for sid, smi in rows:
                    fh.write(f"{sid}\t{smi}\t{label}\n")

        write_smi(tdir / "actives.smi", act, 1)
        write_smi(tdir / "inactives.smi", picked, 0)
        with open(tdir / "screen.smi", "w") as fh:
            fh.write("sid\tSMILES\tlabel\n")
            for sid, smi in act:
                fh.write(f"{sid}\t{smi}\t1\n")
            for sid, smi in picked:
                fh.write(f"{sid}\t{smi}\t0\n")
        with open(tdir / "labels.csv", "w") as fh:
            fh.write("sid,label\n")
            for sid, _ in act:
                fh.write(f"{sid},1\n")
            for sid, _ in picked:
                fh.write(f"{sid},0\n")

        # Copy the structures LIT-PCBA ships for this target. The production
        # docking template is the LIT-PCBA structure, not a PDB entry chosen
        # separately, so it belongs beside the ligand sets it goes with.
        copied = []
        for src in sorted(d.glob("*.mol2")):
            dst = tdir / src.name
            if not dst.exists() or dst.stat().st_size != src.stat().st_size:
                dst.write_bytes(src.read_bytes())
            copied.append(src.name)
        if not copied:
            print(f"warning: {name}: no *.mol2 in {d}; receptor prep has no "
                  "structure to work from", file=sys.stderr)

        if dup_log:
            with open(tdir / "dropped_duplicates.tsv", "w") as fh:
                fh.write("dropped_sid\tSMILES\tclass\tkept_sid\n")
                for sid, smi, cls, kept in dup_log:
                    fh.write(f"{sid}\t{smi}\t{cls}\t{kept}\n")

        written = ["actives.smi", "inactives.smi", "screen.smi", "labels.csv"]
        if dup_log:
            written.append("dropped_duplicates.tsv")
        manifest = {
            "schema": SCHEMA,
            "target": name,
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "source_dir": str(d),
            "seed": args.seed,
            "sampler": "python random.Random(seed).sample over sorted unique "
                       "(sid, smiles) pairs",
            "smiles_comparison": "canonical_rdkit" if canon else "raw_string",
            "overlap_policy": args.overlap,
            "n_labelled_both_active_and_inactive": len(both),
            "n_actives_dropped_as_ambiguous": dropped_act,
            "dedupe": bool(args.dedupe),
            "n_duplicate_actives_dropped": dup_act,
            "n_duplicate_inactives_dropped": dup_inact,
            "duplicate_survivor_rule": "lowest sid by string sort",
            "n_actives": len(act),
            "n_inactives_source": len(inact) + dropped,
            "n_inactives_dropped_as_overlap": dropped,
            "n_inactives_requested": n_req,
            "n_inactives_kept": len(picked),
            "subsampled": subsampled,
            "inputs_sha256": {
                p.name: sha256(p) for p in (act_path, inact_path)
            },
            "outputs_sha256": {
                f: sha256(tdir / f) for f in written if (tdir / f).is_file()
            },
            "structure_files": copied,
            "structures_sha256": {f: sha256(tdir / f) for f in copied},
        }
        with open(tdir / "manifest.json", "w") as fh:
            json.dump(manifest, fh, indent=2)
            fh.write("\n")

        print(f"{name}: {len(act)} actives, {len(picked)} inactives"
              f"{f' (sampled from {len(inact)}, seed {args.seed})' if subsampled else ' (all)'}"
              f"{f', {dropped_act}+{dropped} dropped as ambiguous' if (dropped or dropped_act) else ''}"
              f" -> {tdir}")
        if args.dedupe:
            print(f"  exact duplicates dropped: {dup_act} active, "
                  f"{dup_inact} inactive"
                  + (f" (ids in {tdir / 'dropped_duplicates.tsv'})" if dup_log else ""))
        print(f"  structures copied: {', '.join(copied) if copied else 'NONE'}")

    print("\nPrepared files are tab-delimited with a header, so stage 1 reads "
          "them as:\n  sbatch sbatch/1ligand.sbatch <path>/screen.smi "
          "--id-col sid --smiles-col SMILES")


def cmd_timingset(args):
    """Deterministic random subset of a prepared screen.smi, for timing runs.

    NOT `head`: screen.smi lists all actives first, so the first 100 rows are
    all actives, and actives are systematically larger and more flexible than
    the property-matched inactives. Timing on them overestimates s/ligand.
    """
    src = Path(args.screen)
    with open(src) as fh:
        header = fh.readline().rstrip("\n")
        rows = [l.rstrip("\n") for l in fh if l.strip()]

    n = min(args.n, len(rows))
    picked = sorted(random.Random(args.seed).sample(rows, n))
    out = Path(args.output) if args.output else src.with_name(f"{src.stem}_t{n}{src.suffix}")
    with open(out, "w") as fh:
        fh.write(header + "\n")
        for r in picked:
            fh.write(r + "\n")

    n_act = sum(1 for r in picked if r.split("\t")[-1] == "1")
    print(f"{out}: {n} ligands ({n_act} active, {n - n_act} inactive), "
          f"seed {args.seed}, drawn from {len(rows)} rows in {src}")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    pi = sub.add_parser("inventory", help="report real per-target counts")
    pi.add_argument("root", help="extracted LIT-PCBA directory")
    pi.add_argument("-o", "--output", default="out/litpcba_inventory.tsv")
    pi.add_argument("--canonical", action="store_true",
                    help="canonicalize SMILES with RDKit before comparing")
    pi.set_defaults(func=cmd_inventory)

    pp = sub.add_parser("prepare", help="build screening sets")
    pp.add_argument("root", help="extracted LIT-PCBA directory")
    pp.add_argument("--targets", nargs="+", required=True,
                    help="target directory names, e.g. ESR1_ant MAPK1")
    pp.add_argument("--n-inactives", type=int, default=10000,
                    help="inactives to keep per target; 0 or >= available "
                         "keeps all (default: 10000)")
    pp.add_argument("--seed", type=int, default=20261206,
                    help="subsampling seed, recorded in the manifest "
                         "(default: 20261206)")
    pp.add_argument("--no-dedupe", dest="dedupe", action="store_false",
                    help="keep exact duplicate SMILES within a class. Default "
                         "is to collapse them, keeping the lowest id.")
    pp.add_argument("--overlap", choices=("drop-both", "drop-inactive", "report"),
                    default="drop-both",
                    help="what to do with a structure labelled both active and "
                         "inactive in the same target. drop-both (default) "
                         "removes it from both classes; drop-inactive keeps it "
                         "as an active; report keeps it in both and warns.")
    pp.add_argument("--canonical", action="store_true",
                    help="use RDKit canonical SMILES for overlap/dedup")
    pp.add_argument("--out", default="data/litpcba/prepared")
    pp.set_defaults(func=cmd_prepare)

    pt = sub.add_parser("timingset",
                        help="deterministic random N-ligand subset for timing")
    pt.add_argument("screen", help="a prepared screen.smi")
    pt.add_argument("-n", type=int, default=100, help="ligands to keep (default: 100)")
    pt.add_argument("--seed", type=int, default=20261206)
    pt.add_argument("-o", "--output", default=None)
    pt.set_defaults(func=cmd_timingset)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()

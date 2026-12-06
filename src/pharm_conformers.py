#!/usr/bin/env python3
"""
Pharmacophore stage, step P1b: multi-conformer library for a LOCAL screen.

Only needed for the align-it fallback path. The hosted pharmit path does not
use this: a SMILES library uploaded to pharmit has its conformers generated
server side, which is the whole reason that path is cheaper.

Stage 1 (`1ligands.py`) writes ONE conformer per molecule, which is right for
docking -- GNINA generates its own poses -- and wrong for a ligand-based
pharmacophore screen, which can only match the conformers it is given. A
one-conformer pharmacophore screen measures how lucky ETKDG was, not whether
the molecule can satisfy the query. Hence a separate stage rather than a flag
on stage 1.

    src/pharm_conformers.py data/litpcba/prepared/ESR1_ant/screen.smi \
        --num-confs 20 -o out/pharm/ESR1_ant_confs.sdf

SLURM array: set --chunk-size (or SMH_CHUNK_SIZE) and SLURM_ARRAY_TASK_ID,
and each task writes its own slice, as stage 1 does.

Conformer count is a real cost knob: 10k ligands x 20 conformers is 200k
structures to embed and then to align. Time one chunk before launching the
array.
"""

import argparse
import csv
import os
import sys
import time
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")


def parse_args():
    p = argparse.ArgumentParser(
        description="Multi-conformer SDF for a local pharmacophore screen.")
    p.add_argument("input", type=Path, help="SMILES table, e.g. screen.smi")
    p.add_argument("-o", "--output", type=Path, default=None)
    p.add_argument("--smiles-col", default="SMILES")
    p.add_argument("--id-col", default="sid")
    p.add_argument("--num-confs", type=int, default=20,
                   help="Conformers kept per molecule after pruning "
                        "(default: 20)")
    p.add_argument("--prune-rms", type=float, default=0.5,
                   help="RMS pruning threshold in A (default: 0.5)")
    p.add_argument("--seed", type=int, default=0xF00D,
                   help="Fixed embedding seed, as in stage 1")
    p.add_argument("--no-optimize", action="store_true",
                   help="Skip MMFF optimization")
    p.add_argument("--chunk-size", type=int,
                   default=int(os.environ.get("SMH_CHUNK_SIZE", 0)),
                   help="Rows per array task. 0 = whole file.")
    p.add_argument("--task-id", type=int,
                   default=int(os.environ.get("SLURM_ARRAY_TASK_ID", -1)))
    p.add_argument("--limit", type=int, default=0,
                   help="Process at most N molecules (for timing a chunk)")
    return p.parse_args()


def read_rows(path, smiles_col, id_col):
    with open(path, newline="") as fh:
        sample = fh.readline()
    delim = "\t" if "\t" in sample else ("," if "," in sample else None)
    with open(path, newline="") as fh:
        reader = (csv.DictReader(fh, delimiter=delim) if delim
                  else csv.DictReader(fh, delimiter=" ", skipinitialspace=True))
        header = reader.fieldnames or []
        for col in (smiles_col, id_col):
            if col not in header:
                sys.exit(f"Error: {path} has no column {col!r} (has {header})")
        for row in reader:
            sid = (row.get(id_col) or "").strip()
            smi = (row.get(smiles_col) or "").strip()
            if sid and smi:
                yield sid, smi


def embed_multi(mol, n, prune_rms, seed, optimize):
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.pruneRmsThresh = prune_rms
    params.useSmallRingTorsions = True
    # Ask for more than we keep: pruning and failed embeddings both cut the
    # count, and a molecule that ends up with 1 conformer is the failure mode
    # this whole stage exists to avoid.
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=max(n * 2, n + 5),
                                           params=params))
    if not cids:
        return []
    if optimize:
        try:
            AllChem.MMFFOptimizeMoleculeConfs(mol, mmffVariant="MMFF94s",
                                              maxIters=500)
        except Exception:
            try:
                AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=500)
            except Exception:
                pass
    return cids[:n]


def main():
    args = parse_args()
    if not args.input.is_file():
        sys.exit(f"Error: not found: {args.input}")

    rows = list(read_rows(args.input, args.smiles_col, args.id_col))
    task = args.task_id
    if args.chunk_size > 0 and task >= 0:
        start = task * args.chunk_size
        rows = rows[start:start + args.chunk_size]
        suffix = f"_{task:04d}"
        if not rows:
            print(f"Task {task}: nothing to do (past the end of the input)")
            return
    else:
        suffix = ""
    if args.limit:
        rows = rows[:args.limit]

    out = args.output or args.input.with_name(
        f"{args.input.stem}_confs{suffix}.sdf")
    if args.chunk_size > 0 and task >= 0 and args.output:
        out = args.output.with_name(
            f"{args.output.stem}{suffix}{args.output.suffix}")
    out.parent.mkdir(parents=True, exist_ok=True)

    writer = Chem.SDWriter(str(out))
    fail_path = out.with_suffix(".failed.txt")
    n_ok = n_fail = n_confs = n_single = 0
    t0 = time.time()
    with open(fail_path, "w") as failed:
        failed.write("id\tsmiles\treason\n")
        for sid, smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                n_fail += 1
                failed.write(f"{sid}\t{smi}\tunparsable SMILES\n")
                continue
            mol = Chem.AddHs(mol)
            cids = embed_multi(mol, args.num_confs, args.prune_rms,
                               args.seed, not args.no_optimize)
            if not cids:
                n_fail += 1
                failed.write(f"{sid}\t{smi}\tembedding failed\n")
                continue
            mol.SetProp("_Name", sid)
            mol.SetProp("smh_ligand_id", sid)
            for k, cid in enumerate(cids):
                mol.SetProp("smh_conf", str(k))
                writer.write(mol, confId=cid)
            n_ok += 1
            n_confs += len(cids)
            if len(cids) == 1:
                n_single += 1
    writer.close()

    dt = time.time() - t0
    print(f"{n_ok} molecules, {n_confs} conformers -> {out}")
    print(f"  mean {n_confs / max(n_ok, 1):.1f} conformers/molecule, "
          f"{dt / max(n_ok, 1):.2f} s/molecule, {dt / 60:.1f} min total")
    if n_fail:
        print(f"  {n_fail} failed -> {fail_path}")
    if n_single:
        print(f"  NOTE: {n_single} molecule(s) got only one conformer; they "
              "are screened rigidly and may be false negatives.")


if __name__ == "__main__":
    main()

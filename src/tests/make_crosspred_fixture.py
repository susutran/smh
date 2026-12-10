#!/usr/bin/env python3
"""
Synthetic fixture for src/pharm_crosspredict.py -- no cluster, no real data.

    python3 src/tests/make_crosspred_fixture.py /tmp/cpfix
    src/pharm_crosspredict.py --scores /tmp/cpfix/scores.csv \
        --poses /tmp/cpfix/poses.sdf --library /tmp/cpfix/confs.sdf \
        --target FIX --n-sources 6 --jobs 2 -o /tmp/cpfix/out

Builds a library in which ONE chemical series shares a real pharmacophore
and everything else does not, so the expected answer is known: queries built
from that series must retrieve each other and nothing else.
"""

import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

# A "series" that shares a wide three-point motif, and distractors that do not.
# Wide: phenol - ring - distal amine, three features far apart.
SERIES = [
    "Oc1ccc(CCC(=O)NCCCN)cc1", "Oc1ccc(CCC(=O)NCCCNC)cc1",
    "Oc1ccc(CCCC(=O)NCCCN)cc1", "Oc1ccc(CCC(=O)NCCCCN)cc1",
    "Oc1ccc(CCC(=O)NCCCN(C)C)cc1", "Oc1ccc(CCCC(=O)NCCCNC)cc1",
]
# Compact or differently shaped: three features, but not that triangle.
DISTRACTORS = [
    "NCC(O)c1ccccc1", "OCC(N)c1ccncc1", "O=C(N)c1ccc(O)cc1",
    "NCCc1ccc(O)cc1", "OC(=O)c1ccc(N)cc1", "NC(=O)CNc1ccccc1",
    "OCC(O)CNc1ccccc1", "Oc1ccc(C(=O)N)cc1", "NCCOc1ccccc1",
    "OC(C)c1ccc(N)cc1", "NCc1ccc(O)c(O)c1", "O=C(NC)c1ccccc1N",
    "OCCNc1ccncc1", "NC(=O)c1cccc(O)c1", "OCc1ccc(CN)cc1",
    "NCCc1ccccc1O", "OC(=O)CNc1ccccc1", "Oc1ccccc1CN", "NCC(=O)Nc1ccccc1",
    "OCCCNc1ccccc1",
]


def embed(smiles, n, seed):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, numConfs=n, randomSeed=seed,
                               pruneRmsThresh=0.5)
    AllChem.MMFFOptimizeMoleculeConfs(mol)
    return mol


def main():
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "/tmp/cpfix")
    out.mkdir(parents=True, exist_ok=True)
    rows, confs, poses = [], [], []
    allsmi = [(f"S{i:03d}", s, 1) for i, s in enumerate(SERIES)] + \
             [(f"D{i:03d}", s, 0) for i, s in enumerate(DISTRACTORS)]
    for k, (sid, smi, label) in enumerate(allsmi):
        mol = embed(smi, 5, 1000 + k)
        if mol.GetNumConformers() == 0:
            continue
        mol.SetProp("_Name", sid)
        for cid in [c.GetId() for c in mol.GetConformers()]:
            confs.append((mol, cid))
        poses.append((mol, mol.GetConformer(0).GetId()))
        # The series gets the better "GNINA" score, so top-ranked == series.
        rows.append((sid, label, 9.0 - 0.01 * k if label else 1.0 + 0.01 * k))

    with Chem.SDWriter(str(out / "confs.sdf")) as w:
        for mol, cid in confs:
            w.write(mol, confId=cid)
    with Chem.SDWriter(str(out / "poses.sdf")) as w:
        for mol, cid in poses:
            w.write(mol, confId=cid)
    with open(out / "scores.csv", "w") as fh:
        fh.write("ligand_id,target,label,n_poses,vina,cnnscore,"
                 "cnnaffinity,cnn_vs\n")
        for sid, label, sc in rows:
            fh.write(f"{sid},FIX,{label},1,{-sc},{sc/10},{sc},{sc}\n")
    print(f"{len(rows)} molecules, {len(confs)} conformers -> {out}")


if __name__ == "__main__":
    main()

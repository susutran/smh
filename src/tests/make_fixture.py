#!/usr/bin/env python3
"""
Build a small synthetic fixture and run stages 5-7 on it end to end.

    python3 src/tests/make_fixture.py /tmp/fix

No cluster, no GPU, no real data: it fabricates a GNINA-shaped SDF with known
enrichment, so a run that finishes with sane numbers proves the plumbing and
the metric code work. Use it after any edit to enrich.py / features.py, and
once inside the container to confirm the imports are there.

Expected, roughly: cnnscore should come out well enriched (it is built that
way), vina near random, pharm EF_screen clearly above 1.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

SRC = Path(__file__).resolve().parent.parent

ACTIVE_SMILES = [
    "c1ccc2c(c1)oc1ccc(O)cc12", "Oc1ccc2c(c1)CCc1ccccc1-2",
    "c1ccc(-c2ccc(O)cc2)cc1", "CC(C)c1ccc(O)cc1", "Oc1ccc(CCc2ccccc2)cc1",
    "COc1ccc(-c2ccc(O)cc2)cc1", "Oc1ccc(C2CCCCC2)cc1",
    "NC(=O)c1ccc(O)cc1", "CCN(CC)CCOc1ccc(O)cc1", "Oc1ccc(S(=O)(=O)N)cc1",
]
INACTIVE_SMILES = [
    "CCOC(=O)c1ccccc1", "CN1CCN(c2ccccn2)CC1", "O=C(Nc1ccccc1)c1ccco1",
    "CC(=O)Nc1ccc(S(N)(=O)=O)cc1", "c1ccc(CNc2ncccn2)cc1",
    "CCCCn1cnc2ccccc21", "O=S(=O)(N)c1ccc(Cl)cc1", "CC(C)(C)NCC(O)c1ccccc1",
    "COc1ccccc1OCC(O)CN", "Cc1ccc(C(=O)O)cc1N",
]


def build(out_dir, n_act=60, n_inact=1200, seed=7):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    rows = []
    for i in range(n_act):
        rows.append((f"act{i:05d}", ACTIVE_SMILES[i % len(ACTIVE_SMILES)], 1))
    for i in range(n_inact):
        rows.append((f"ina{i:05d}", INACTIVE_SMILES[i % len(INACTIVE_SMILES)], 0))

    act_f = out_dir / "actives.smi"
    ina_f = out_dir / "inactives.smi"
    with open(act_f, "w") as fa, open(ina_f, "w") as fi:
        for lid, smi, lab in rows:
            (fa if lab else fi).write(f"{smi} {lid}\n")

    # Fabricated scores: cnnscore informative, vina barely, cnnaffinity middling.
    sdf = out_dir / "docked.sdf"
    pharm_hits = []
    with Chem.SDWriter(str(sdf)) as w:
        for lid, smi, lab in rows:
            mol = Chem.MolFromSmiles(smi)
            mol = Chem.AddHs(mol)
            if AllChem.EmbedMolecule(mol, randomSeed=int(rng.integers(1 << 30))) != 0:
                continue
            for pose in range(3):               # 3 poses per ligand, like GNINA
                m = Chem.Mol(mol)
                m.SetProp("_Name", lid)
                m.SetProp("minimizedAffinity",
                          f"{-6 - 0.4 * lab + rng.normal(0, 1.2) - 0.3 * pose:.3f}")
                m.SetProp("CNNscore",
                          f"{np.clip(0.3 + 0.35 * lab + rng.normal(0, 0.12), 0, 1):.4f}")
                m.SetProp("CNNaffinity",
                          f"{5 + 1.0 * lab + rng.normal(0, 1.0):.3f}")
                m.SetProp("CNN_VS",
                          f"{np.clip(1.5 + 2.0 * lab + rng.normal(0, 1.5), 0, None):.3f}")
                w.write(m)
            # pharmacophore: catches 60% of actives, 4% of inactives
            if rng.random() < (0.6 if lab else 0.04):
                pharm_hits.append((lid, round(float(rng.uniform(0.2, 1.4)), 3)))

    ph_f = out_dir / "pharm_hits.csv"
    with open(ph_f, "w") as fh:
        fh.write("ligand_id,rmsd\n")
        for lid, r in pharm_hits:
            fh.write(f"{lid},{r}\n")

    return act_f, ina_f, sdf, ph_f


def run(cmd):
    print("\n$ " + " ".join(str(c) for c in cmd), flush=True)
    r = subprocess.run([sys.executable, *[str(c) for c in cmd]])
    if r.returncode:
        sys.exit(f"FAILED (exit {r.returncode})")


def main():
    out_dir = Path(sys.argv[1] if len(sys.argv) > 1 else "/tmp/smh_fixture")
    act, ina, sdf, ph = build(out_dir)
    scores = out_dir / "scores.csv"
    run([SRC / "5collect.py", sdf, "--actives", act, "--inactives", ina,
         "--target", "FIXTURE", "-o", scores])
    run([SRC / "6evaluate.py", scores, "--pharm", ph,
         "--pharm-score-col", "rmsd", "-o", out_dir / "eval", "--n-boot", 200])
    run([SRC / "7stratify.py", scores, "-o", out_dir / "strat",
         "--target", "ESR1_ant", "--pharm", ph, "--pharm-score-col", "rmsd",
         "--template-smiles", "Oc1ccc2c(c1)CCc1ccccc1-2", "--n-boot", 100])
    run([SRC / "8rankmodel.py", scores, "-o", out_dir / "rank",
         "--target", "ESR1_ant", "--pharm", ph, "--pharm-score-col", "rmsd",
         "--pharm-query", "Donor,Aromatic,Hydrophobe", "--n-boot", 200])
    print(f"\nfixture OK -> {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

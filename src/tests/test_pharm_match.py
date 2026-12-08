#!/usr/bin/env python3
"""
Controls for src/pharm_match.py. Runs anywhere rdkit is installed:

    python3 src/tests/test_pharm_match.py

Three controls, in increasing strength:

1. TAUTOLOGY CHECK (weak, but it must pass): the template ligand the query
   was built from, in its crystal coordinates, must match its own query at
   ~0 RMSD. If this fails the matcher is broken.

2. POSITIVE CONTROL (the real one): raloxifene and 4-hydroxytamoxifen,
   generated from SMILES with no knowledge of the crystal frame, must match.
   These are known ER antagonists that carry the same cation/phenol/aryl
   triad, so a correct matcher finds them and a tautological one does not.

3. NEGATIVE CONTROL: fragments and molecules lacking the cation, or with the
   right features at the wrong separation, must NOT match.

The query spans 10.36 A between the cation and the phenol donor, which is
the discriminating measurement; the 2.76 A donor-aromatic pair is nearly
free given the radii.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

REPO = Path(__file__).resolve().parents[2]
QUERY = REPO / "data/pharm/ESR1_ant/query.json"
TEMPLATE = REPO / "data/ESR1/AIH_native.sdf"
MATCH = REPO / "src/pharm_match.py"

# SMILES, written with the amine protonated to match the query's PositiveIon
# point. See docs/PHARMACOPHORE.md section 4 on why that charge is kept.
POSITIVE = {
    "raloxifene":
        "OC1=CC2=C(C=C1)SC(=C2C(=O)C1=CC=C(OCC[NH+]2CCCCC2)C=C1)"
        "C1=CC=C(O)C=C1",
    "4oh_tamoxifen":
        "CC[NH+](C)CCOC1=CC=C(C=C1)C(=C(CC)C1=CC=C(O)C=C1)C1=CC=CC=C1",
}
NEGATIVE = {
    # A deliberately minimal molecule -- phenol, flexible ether linker,
    # pyrrolidinium -- whose chain really does reach 10.4 A. It was listed
    # here, then moved to POSITIVE on 2026-12-07 because the matcher accepted
    # it at 0.70 A, and that acceptance was used to argue that a 3-point
    # query is "a motif, not a shape". It is back, because on 2026-12-08 the
    # real pharmit binary was run on this same query and REJECTS it. The
    # 0.70 A match was an artifact of superposing by unweighted RMSD; under
    # pharmit's 1/r^2-weighted objective no placement puts all three features
    # inside their own radii. Do not move it again without pharmit's output.
    "minimal_satisfier": "Oc1ccc(cc1)CCOCC[NH+]1CCCC1",
    "benzene": "c1ccccc1",
    "no_cation": "Oc1ccc(cc1)COCc1ccccc1",
    "right_feats_too_short": "OCC[NH+](C)CCc1ccccc1",
    # Phenol and cation present but rigidly held far too close together.
    "rigid_too_short": "Oc1ccc(cc1)[NH+]1CCCC1",
}


def confs(smiles, name, writer, n=50):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        sys.exit(f"FAIL: bad test SMILES for {name}")
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = 0xF00D
    ps.pruneRmsThresh = 0.5
    cids = AllChem.EmbedMultipleConfs(mol, numConfs=n, params=ps)
    if not cids:
        sys.exit(f"FAIL: could not embed {name}")
    AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=300)
    mol.SetProp("_Name", name)
    for c in cids:
        writer.write(mol, confId=c)


def protonated_template(path):
    """The crystal ligand with its pyrrolidine N charged, as the query assumes."""
    mol = Chem.MolFromMolFile(str(TEMPLATE), removeHs=False)
    if mol is None:
        sys.exit(f"FAIL: could not read {TEMPLATE}")
    n = [a for a in mol.GetAtoms()
         if a.GetSymbol() == "N" and a.GetDegree() == 3
         and a.GetTotalNumHs() == 0 and a.GetFormalCharge() == 0]
    if len(n) != 1:
        sys.exit(f"FAIL: expected one neutral tertiary N in {TEMPLATE.name}, "
                 f"found {len(n)}")
    n[0].SetFormalCharge(1)
    n[0].SetNumExplicitHs(1)
    Chem.SanitizeMol(mol)
    mol.SetProp("_Name", "AIH_template")
    w = Chem.SDWriter(str(path))
    w.write(mol)
    w.close()


def run(sdf, out):
    r = subprocess.run(
        [sys.executable, str(MATCH), str(QUERY), str(sdf),
         "--target", "ESR1_ant", "-o", str(out), "--progress", "0"],
        capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout)
        print(r.stderr, file=sys.stderr)
        sys.exit("FAIL: pharm_match.py exited nonzero")
    hits = {}
    for line in out.read_text().splitlines()[1:]:
        lid, rmsd = line.split(",")
        hits[lid] = float(rmsd)
    return hits


def main():
    for p in (QUERY, TEMPLATE, MATCH):
        if not p.is_file():
            sys.exit(f"FAIL: missing {p}")

    failures = []
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)

        # 1. tautology check
        tpl = td / "template.sdf"
        protonated_template(tpl)
        hits = run(tpl, td / "t.csv")
        rmsd = hits.get("AIH_template")
        if rmsd is None:
            failures.append("template ligand did not match its own query")
        elif rmsd > 0.05:
            failures.append(f"template ligand matched at {rmsd:.3f} A, "
                            "expected ~0")
        else:
            print(f"PASS  tautology check: template at {rmsd:.4f} A")

        # 2. positive control
        pos = td / "positive.sdf"
        w = Chem.SDWriter(str(pos))
        for name, smi in POSITIVE.items():
            confs(smi, name, w)
        w.close()
        hits = run(pos, td / "p.csv")
        for name in POSITIVE:
            if name in hits:
                print(f"PASS  positive control: {name} at "
                      f"{hits[name]:.3f} A")
            else:
                failures.append(f"positive control {name} did not match -- "
                                "the matcher is too strict, or the query is")

        # 3. negative control
        neg = td / "negative.sdf"
        w = Chem.SDWriter(str(neg))
        for name, smi in NEGATIVE.items():
            confs(smi, name, w)
        w.close()
        hits = run(neg, td / "n.csv")
        for name in NEGATIVE:
            if name in hits:
                failures.append(f"negative control {name} matched at "
                                f"{hits[name]:.3f} A -- the screen is not "
                                "discriminating")
            else:
                print(f"PASS  negative control: {name} rejected")

    print()
    if failures:
        for f in failures:
            print(f"FAIL  {f}")
        sys.exit(1)
    print("All controls passed.")


if __name__ == "__main__":
    main()

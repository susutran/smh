#!/usr/bin/env python3
"""
Exercise the pharmacophore stage end to end on synthetic data.

    python3 src/tests/make_pharm_fixture.py /tmp/pfix

No pharmit, no align-it, no cluster: it fabricates a screening set, a
pharmit-shaped hits SDF and an align-it-shaped scores file, and runs every
script of the stage over them. It proves the plumbing and the file formats
agree -- it proves nothing about the science. Run it inside prep.sif after
any edit, to confirm the imports are there.
"""

import subprocess
import sys
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

SRC = Path(__file__).resolve().parent.parent

SMILES = [
    ("A1", "c1ccc2c(c1)oc1ccc(O)cc12"), ("A2", "Oc1ccc(CCc2ccccc2)cc1"),
    ("A3", "CC(C)c1ccc(O)cc1"), ("A4", "NC(=O)c1ccc(O)cc1"),
    ("I1", "CCOC(=O)c1ccccc1"), ("I2", "CN1CCN(c2ccccn2)CC1"),
    ("I3", "O=C(Nc1ccccc1)c1ccco1"), ("I4", "CCCCn1cnc2ccccc21"),
]
HITS = [("A1", 0.21), ("A1", 0.44), ("A3", 0.09), ("I2", 0.73)]


def run(*args, expect_fail=False):
    cmd = [sys.executable, "-I"] + [str(a) for a in args]
    print("\n$ " + " ".join(cmd[2:]))
    proc = subprocess.run(cmd, capture_output=True, text=True)
    sys.stdout.write(proc.stdout)
    sys.stderr.write(proc.stderr)
    if (proc.returncode != 0) != expect_fail:
        sys.exit(f"FAILED (exit {proc.returncode})")
    return proc


def build(out: Path):
    out.mkdir(parents=True, exist_ok=True)

    screen = out / "screen.smi"
    labels = out / "labels.csv"
    with open(screen, "w") as fh, open(labels, "w") as lb:
        fh.write("sid\tSMILES\tlabel\n")
        lb.write("sid,label\n")
        for sid, smi in SMILES:
            label = 1 if sid.startswith("A") else 0
            fh.write(f"{sid}\t{smi}\t{label}\n")
            lb.write(f"{sid},{label}\n")

    # A pharmit-shaped hits SDF: several records per ligand, an RMSD property
    # under a name we have to discover, and one id that is not in the set.
    hits_sdf = out / "pharmit_hits.sdf"
    writer = Chem.SDWriter(str(hits_sdf))
    for sid, rmsd in HITS + [("Z9", 0.95)]:
        smi = dict(SMILES).get(sid, "CCO")
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(mol, randomSeed=11)
        mol.SetProp("_Name", sid)
        mol.SetProp("rmsd", f"{rmsd}")
        writer.write(mol)
    writer.close()

    # One molecule on its own, for the feature/reference checks: `features`
    # reads a single template, not a library.
    one = out / "one.sdf"
    mol = Chem.AddHs(Chem.MolFromSmiles(SMILES[0][1]))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    mol.SetProp("_Name", SMILES[0][0])
    writer = Chem.SDWriter(str(one))
    writer.write(mol)
    writer.close()

    # The same, but a shape query: the property is `sim`, higher is better.
    shape_sdf = out / "shape_hits.sdf"
    writer = Chem.SDWriter(str(shape_sdf))
    for sid, sim in [("A2", 0.62), ("A4", 0.91)]:
        mol = Chem.AddHs(Chem.MolFromSmiles(dict(SMILES)[sid]))
        AllChem.EmbedMolecule(mol, randomSeed=11)
        mol.SetProp("_Name", sid)
        mol.SetProp("sim", f"{sim}")
        writer.write(mol)
    writer.close()

    # An align-it-shaped scores file: 11 tab-separated columns, no header.
    scores_tab = out / "alignit_scores.tab"
    with open(scores_tab, "w") as fh:
        for sid, tani in [("A1", 0.71), ("A1", 0.77), ("A2", 0.55),
                          ("I3", 0.31)]:
            fh.write("\t".join(["ref", "100", sid, "90", "80", "0", "75",
                                "4", f"{tani}", "0.80", "0.75"]) + "\n")
    return screen, labels, hits_sdf, scores_tab


def main():
    if len(sys.argv) != 2:
        sys.exit(f"Usage: {sys.argv[0]} <output_dir>")
    out = Path(sys.argv[1]).resolve()
    screen, labels, hits_sdf, scores_tab = build(out)

    run(SRC / "pharm_library.py", screen, "--target", "FIXTURE",
        "-o", out / "lib")

    run(SRC / "pharm_conformers.py", screen, "--num-confs", "3",
        "-o", out / "confs.sdf")

    # The bond-order check is mandatory: a mis-kekulized template silently
    # gives wrong aromatic features, so `features` refuses without a
    # reference.
    run(SRC / "pharm_query.py", "features", "--ligand", out / "confs.sdf",
        "--receptor", out / "confs.sdf", "-o", out / "features.csv",
        expect_fail=True)

    run(SRC / "pharm_query.py", "features", "--ligand", out / "one.sdf",
        "--receptor", out / "confs.sdf", "-o", out / "features.csv",
        "--reference-smiles", SMILES[0][1])

    # A template whose bond orders disagree with the reference must stop the
    # run rather than produce features from it.
    run(SRC / "pharm_query.py", "features", "--ligand", out / "one.sdf",
        "--reference-smiles", "c1ccccc1O", expect_fail=True)

    run(SRC / "pharm_query.py", "features", "--ligand", out / "one.sdf",
        "--no-reference")

    # Listing the properties is how the real RMSD property name gets found.
    run(SRC / "pharm_hits.py", "--from", "pharmit", hits_sdf,
        "--target", "FIXTURE", "-o", out / "unused.csv", "--list-props")

    # No --rmsd-prop: `rmsd` must be detected on its own.
    run(SRC / "pharm_hits.py", "--from", "pharmit", hits_sdf,
        "--target", "FIXTURE", "--labels", labels,
        "-o", out / "pharm_hits_pharmit.csv")

    # A shape query writes `sim` instead, and higher is better. Getting the
    # direction wrong here would invert the whole screen, so it is tested.
    run(SRC / "pharm_hits.py", "--from", "pharmit", out / "shape_hits.sdf",
        "--target", "FIXTURE", "--labels", labels,
        "-o", out / "pharm_hits_shape.csv")

    run(SRC / "pharm_hits.py", "--from", "align-it", scores_tab,
        "--target", "FIXTURE", "--labels", labels,
        "-o", out / "pharm_hits_alignit.csv")

    # A missing RMSD property must fail loudly, not silently produce a set.
    run(SRC / "pharm_hits.py", "--from", "pharmit", hits_sdf,
        "--target", "FIXTURE", "--rmsd-prop", "not_a_prop",
        "-o", out / "should_not_exist.csv", expect_fail=True)

    for name, expect in (("pharm_hits_pharmit.csv", "rmsd"),
                         ("pharm_hits_shape.csv", "sim"),
                         ("pharm_hits_alignit.csv", "tanimoto")):
        lines = (out / name).read_text().splitlines()
        if lines[0] != f"ligand_id,{expect}":
            sys.exit(f"FAILED: {name} header is {lines[0]!r}, expected "
                     f"'ligand_id,{expect}'")

    # `sim` is higher-is-better, so the best hit must come first.
    shape = (out / "pharm_hits_shape.csv").read_text().splitlines()
    if shape[1].split(",")[0] != "A4":
        sys.exit(f"FAILED: shape hits are not sorted best-first: {shape[1:]}")

    print(f"\npharmacophore fixture OK -> {out}")
    print("Both hits files are ready for:\n"
          "  src/6evaluate.py <scores.csv> --pharm <hits.csv> "
          "--pharm-score-col <col> --pharm-score-direction <dir>")


if __name__ == "__main__":
    main()

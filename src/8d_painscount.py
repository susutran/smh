#!/usr/bin/env python3
"""
UNPLANNED, EXPLORATORY. Not pre-registered. Reporting only -- it changes no
metric and no frozen definition, and nothing in the results section depends on
it.

    src/8d_painscount.py out/scores_ESR1_ant.csv --target ESR1_ant \
        -o out/pains_ESR1_ant

Why
---
Several ESR1_ant actives are chemotypes a medicinal chemist would read as
assay-interference classes rather than receptor ligands. This counts how many
of the actives carry a PAINS substructure alert, and -- the part that makes the
number mean anything -- counts the SAME alerts in the inactives.

How to read it
--------------
The actives-only rate is nearly uninterpretable on its own. PAINS alerts are
common in screening libraries generally, and the inactive pool here is drawn
from the same PubChem assay, so the inactive rate is the baseline. Only an
EXCESS in the actives would suggest that interference chemotypes are
over-represented among the compounds the assay called active.

Two limits that cap how far this can be pushed, both of which must appear
beside any number from this script:

1. LIT-PCBA already filtered for exactly this. Its construction removes
   actives with Hill slopes <0.5 or >2, actives with a cross-assay hit
   frequency >0.26, and confirmed aggregators, luciferase inhibitors and
   autofluorescent compounds -- together more than half of the candidate
   actives (Tran-Nguyen et al., LIT-PCBA). Hit frequency is more direct
   evidence of promiscuity than a substructure alert, so a PAINS hit here is
   a compound the dataset's own, better-targeted filters retained.
2. A PAINS alert is not evidence that a compound does not bind. The alerts
   were derived from one assay panel, and large retrospective analyses find
   most PAINS-flagged compounds are not frequent hitters.

So the most this supports is "N of 80 actives carry a PAINS alert, against M%
of the inactives". It cannot support "these actives are not ESR1 binders".
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import features  # noqa: E402


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("scores", type=Path)
    p.add_argument("--target", required=True)
    p.add_argument("--smiles", type=Path)
    p.add_argument("-o", "--out", type=Path)
    return p.parse_args()


def main():
    from rdkit import Chem, RDLogger
    from rdkit.Chem import FilterCatalog
    RDLogger.DisableLog("rdApp.*")

    args = parse_args()
    df = pd.read_csv(args.scores)
    df["ligand_id"] = df["ligand_id"].astype(str)
    if "smiles" not in df.columns:
        if args.smiles:
            mapping, src = features.read_id_smiles(args.smiles), str(args.smiles)
            report = []
        else:
            mapping, src, report = features.find_smiles_mapping(
                args.target, args.scores.parent.parent)
        if not mapping:
            for line in report:
                print(f"  tried {line}", file=sys.stderr)
            sys.exit("Error: no id/SMILES mapping; pass --smiles.")
        df["smiles"] = [mapping.get(i) for i in df["ligand_id"]]
        print(f"smiles from {src}")

    params = FilterCatalog.FilterCatalogParams()
    for fam in ("PAINS_A", "PAINS_B", "PAINS_C"):
        params.AddCatalog(getattr(FilterCatalog.FilterCatalogParams
                                  .FilterCatalogs, fam))
    cat = FilterCatalog.FilterCatalog(params)

    rows = []
    for _, r in df.iterrows():
        mol = Chem.MolFromSmiles(r["smiles"]) if isinstance(r["smiles"], str) else None
        if mol is None:
            rows.append(dict(ligand_id=r["ligand_id"], label=int(r["label"]),
                             parsed=False, pains=None, alerts=""))
            continue
        ms = cat.GetMatches(mol)
        names = sorted({m.GetDescription() for m in ms})
        rows.append(dict(ligand_id=r["ligand_id"], label=int(r["label"]),
                         parsed=True, pains=bool(names),
                         alerts=";".join(names)))
    out = pd.DataFrame(rows)
    ok = out[out.parsed]
    act, ina = ok[ok.label == 1], ok[ok.label == 0]

    print("\nUNPLANNED, EXPLORATORY -- not pre-registered. "
          "PAINS A+B+C substructure alerts.\n")
    for name, sub in (("actives", act), ("inactives", ina)):
        n = len(sub)
        k = int(sub.pains.sum())
        print(f"{name:<10} {k:>5} of {n:<6} flagged  ({100 * k / n:.1f}%)"
              if n else f"{name:<10} none")
    if len(act) and len(ina):
        ra, ri = act.pains.mean(), ina.pains.mean()
        print(f"\nratio actives/inactives: {ra / ri:.2f}x"
              if ri > 0 else "\ninactive rate is 0")
        print("An excess in the ACTIVES is the only reading that suggests "
              "interference\nchemotypes are over-represented among the "
              "compounds the assay called active.\nParity means PAINS alerts "
              "are a property of the library, not of the actives.")

    if int(act.pains.sum()):
        print("\nalerts among the actives:")
        c = (act[act.pains].alerts.str.split(";").explode()
             .value_counts())
        for k, v in c.items():
            print(f"  {v:>3}  {k}")

    print("\nCAVEATS, required beside any number above:")
    print("  - LIT-PCBA already removed actives by Hill slope, by cross-assay")
    print("    hit frequency >0.26, and confirmed aggregators / luciferase")
    print("    inhibitors / autofluorescent compounds -- over half the")
    print("    candidate actives. These survived better-targeted filters.")
    print("  - A PAINS alert is not evidence a compound does not bind.")
    print("  - This cannot support 'these actives are not ESR1 binders'.")

    if args.out:
        out.to_csv(f"{args.out}.csv", index=False)
        print(f"\n-> {args.out}.csv")


if __name__ == "__main__":
    main()

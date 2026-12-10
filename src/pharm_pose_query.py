#!/usr/bin/env python3
"""
Build a pharmit-format 3-point pharmacophore query from a molecule's 3D pose.

    src/pharm_pose_query.py data/ESR1/AIH_native.sdf -o /tmp/q.json
    src/pharm_pose_query.py data/ESR1/AIH_native.sdf \
        --compare data/pharm/ESR1_ant/query.json

This is the query generator for the cross-prediction experiment
(`src/pharm_crosspredict.py`): every source molecule is turned into a query
by ONE fixed rule, applied identically to actives, to GNINA's top-ranked
ligands and to the random baseline. Choosing the rule per molecule -- or
choosing it after seeing which rule retrieves more actives -- would be
outcome selection and would void the comparison, so the rule is stated here
and never varied at run time.

THE RULE, fixed in advance
--------------------------
1. Candidate features are every pharmit SMARTS match of the five implemented
   feature types (Aromatic, HydrogenDonor, HydrogenAcceptor, PositiveIon,
   NegativeIon), positioned at the centroid of the matched atoms -- the same
   definitions `src/pharm_match.py` screens with, imported from
   `pharm_query.PHARMIT_SMARTS`, so a query point always means the same
   thing on both sides.
1b. One atom set often matches several types (an -OH is both a donor and an
   acceptor). Such duplicates are collapsed to ONE candidate, keeping the
   most selective type by the fixed order PositiveIon, NegativeIon,
   HydrogenDonor, Aromatic, HydrogenAcceptor -- fewest library molecules
   carry a charged group, and pharmit's HydrogenAcceptor SMARTS is the most
   promiscuous of the five (it claimed 5 of the 10 raw features of the
   ESR1 crystal ligand). Without this collapse the widest triangle would be
   chosen among near-identical copies of the same point.
2. The query is the triple of candidates with the largest PERIMETER (sum of
   the three pairwise distances), subject to every pairwise distance being at
   least `--min-sep` angstrom (default 2.0). The widest triangle is the most
   geometrically specific choice available, and the separation floor stops a
   query being built from three features piled on one functional group,
   which determines a superposition only weakly.
3. Ties are broken deterministically on (feature type, rounded coordinates),
   so the same pose always yields the same query.
4. A molecule with fewer than three candidates that satisfy the separation
   floor is REPORTED AS UNBUILDABLE and dropped. It is never retried with a
   relaxed rule.

Each point gets pharmit's own default tolerance radius for its type
(Aromatic 1.1, donor/acceptor 0.5, ion 0.75), and `vector_on: 0`, matching
the hand-built query in `data/pharm/ESR1_ant/query.json`.
"""

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pharm_query import PHARMIT_SMARTS  # noqa: E402  (same directory)

# The five types pharm_match.py implements. Hydrophobic is deliberately out:
# pharmit merges rings and branched terminals into single points across 15
# patterns, and the matcher refuses such a point.
QUERY_TYPES = ("Aromatic", "HydrogenDonor", "HydrogenAcceptor",
               "PositiveIon", "NegativeIon")

MIN_SEP_DEFAULT = 2.0

# Most selective first. Used only to collapse one atom set that matches
# several types into a single candidate (rule 1b).
TYPE_PRIORITY = ("PositiveIon", "NegativeIon", "HydrogenDonor", "Aromatic",
                 "HydrogenAcceptor")


def compile_patterns(types=QUERY_TYPES):
    out = {}
    for t in types:
        pats = []
        for smarts in PHARMIT_SMARTS[t][1]:
            q = Chem.MolFromSmarts(smarts)
            if q is None:
                sys.exit(f"Error: bad SMARTS for {t}: {smarts}")
            pats.append(q)
        out[t] = pats
    return out


def candidate_sites(mol, patterns, conf_id=-1):
    """-> [(type, np.array([x,y,z]), radius, atom_tuple)] for one pose."""
    pos = mol.GetConformer(conf_id).GetPositions()
    sites = []
    for t, pats in patterns.items():
        found = set()
        for q in pats:
            for match in mol.GetSubstructMatches(q, uniquify=True):
                found.add(tuple(sorted(match)))
        radius = PHARMIT_SMARTS[t][0]
        for ids in sorted(found):
            sites.append((t, pos[list(ids)].mean(axis=0), radius, ids))

    # Rule 1b: one atom set -> one candidate, most selective type wins.
    best = {}
    for site in sites:
        ids = site[3]
        rank = TYPE_PRIORITY.index(site[0])
        if ids not in best or rank < best[ids][0]:
            best[ids] = (rank, site)
    return [v[1] for v in sorted(best.values(), key=lambda kv: kv[1][3])]


def choose_triple(sites, min_sep=MIN_SEP_DEFAULT):
    """The widest admissible triangle, or None. See THE RULE in the docstring."""
    n = len(sites)
    if n < 3:
        return None
    best = None
    for combo in itertools.combinations(range(n), 3):
        d = []
        ok = True
        for i, j in itertools.combinations(combo, 2):
            dij = float(np.linalg.norm(sites[i][1] - sites[j][1]))
            if dij < min_sep:
                ok = False
                break
            d.append(dij)
        if not ok:
            continue
        perim = sum(d)
        # Deterministic tie-break: type names then rounded coordinates.
        key = (-round(perim, 6),
               tuple((sites[i][0], tuple(round(float(c), 3)
                                         for c in sites[i][1]))
                     for i in combo))
        if best is None or key < best[0]:
            best = (key, combo, perim)
    if best is None:
        return None
    return [sites[i] for i in best[1]]


def query_points(mol, patterns, conf_id=-1, min_sep=MIN_SEP_DEFAULT):
    """-> [(type, pos, radius)] of length 3, or None if unbuildable."""
    triple = choose_triple(candidate_sites(mol, patterns, conf_id), min_sep)
    if triple is None:
        return None
    return [(t, p, r) for (t, p, r, _ids) in triple]


def to_pharmit_json(points):
    return {"points": [
        {"name": t, "x": round(float(p[0]), 3), "y": round(float(p[1]), 3),
         "z": round(float(p[2]), 3), "radius": r, "enabled": True,
         "vector_on": 0, "svector": None, "minsize": "", "maxsize": ""}
        for (t, p, r) in points]}


def read_query(path):
    with open(path) as fh:
        data = json.load(fh)
    return [(pt["name"], np.array([pt["x"], pt["y"], pt["z"]]),
             float(pt["radius"]))
            for pt in data["points"] if pt.get("enabled", True)]


def describe(points, label):
    print(f"{label} ({len(points)} points)")
    for t, p, r in points:
        print(f"  {t:<18} ({p[0]:8.3f},{p[1]:8.3f},{p[2]:8.3f})  r={r:.2f}")
    print("  distances: " + ", ".join(
        f"{i+1}-{j+1} {np.linalg.norm(points[i][1]-points[j][1]):.2f}"
        for i, j in itertools.combinations(range(len(points)), 2)))


def compare(built, hand):
    """Print a point-by-point comparison of two queries."""
    print("\ncomparison (generated vs hand-built)")
    used = set()
    matched = 0
    for t, p, r in built:
        best, bi = None, None
        for i, (t2, p2, r2) in enumerate(hand):
            if i in used or t2 != t:
                continue
            d = float(np.linalg.norm(p - p2))
            if best is None or d < best:
                best, bi = d, i
        if bi is None:
            print(f"  {t:<18} no same-type point in the hand-built query")
            continue
        used.add(bi)
        matched += 1
        print(f"  {t:<18} nearest same-type hand point is {best:.2f} A away")
    print("  ignoring type, each generated point's nearest hand point: " +
          ", ".join(f"{min(float(np.linalg.norm(p - p2)) for _t2, p2, _r2 in hand):.2f}"
                    for _t, p, _r in built) + " A")
    print(f"  {matched} of {len(built)} generated points have a same-type "
          f"counterpart; {len(hand)} points in the hand-built query")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("molecule", type=Path, help="SDF/MOL2/PDB with 3D coords")
    p.add_argument("-o", "--output", type=Path)
    p.add_argument("--compare", type=Path,
                   help="An existing pharmit query JSON to compare against")
    p.add_argument("--min-sep", type=float, default=MIN_SEP_DEFAULT)
    args = p.parse_args()

    path = str(args.molecule)
    if path.endswith(".mol2"):
        mol = Chem.MolFromMol2File(path, removeHs=False)
    elif path.endswith(".pdb"):
        mol = Chem.MolFromPDBFile(path, removeHs=False)
    else:
        mol = next(iter(Chem.SDMolSupplier(path, removeHs=False)), None)
    if mol is None:
        sys.exit(f"Error: could not read {path}")

    patterns = compile_patterns()
    sites = candidate_sites(mol, patterns)
    print(f"{path}: {mol.GetNumAtoms()} atoms, {len(sites)} candidate "
          "features")
    for t, pos, r, ids in sites:
        print(f"  {t:<18} ({pos[0]:8.3f},{pos[1]:8.3f},{pos[2]:8.3f})  "
              f"r={r:.2f}  atoms={list(ids)}")

    pts = query_points(mol, patterns, min_sep=args.min_sep)
    if pts is None:
        sys.exit(f"UNBUILDABLE: fewer than 3 features at least "
                 f"{args.min_sep} A apart")
    print()
    describe(pts, "generated query")

    if args.compare:
        hand = read_query(args.compare)
        describe(hand, f"\nhand-built query ({args.compare})")
        compare(pts, hand)

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with open(args.output, "w") as fh:
            json.dump(to_pharmit_json(pts), fh, indent=2)
            fh.write("\n")
        print(f"\n-> {args.output}")


if __name__ == "__main__":
    main()

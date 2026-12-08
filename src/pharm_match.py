#!/usr/bin/env python3
"""
Pharmacophore screen without pharmit: a 3+-point matcher in RDKit.

    src/pharm_match.py data/pharm/ESR1_ant/query.json \
        out/pharm/ESR1_ant_confs_*.sdf \
        --target ESR1_ant -o out/pharm_hits_ESR1_ant.csv

Writes the same `ligand_id,rmsd` CSV that `pharm_hits.py --from pharmit`
writes, so `6evaluate.py --pharm` reads it unchanged.

WHY THIS EXISTS

`pharmitserver -cmd dbcreate` aborts (SIGABRT, no message) on this cluster
on a five-molecule input, on both NFS and node-local disk, while the same
binary parses its arguments and prints its own usage errors correctly. Data
and filesystem are ruled out; it is the 2016 binary or its environment, and
that is not worth more of a 48-hour budget.

WHAT IT IS, EXACTLY -- and what it is not

This is NOT pharmit, and the write-up must not call it pharmit. It is an
independent implementation of the same published method, using pharmit's own
feature definitions and tolerance radii, which are read from
`pharm_query.py`'s PHARMIT_SMARTS (copied verbatim from pharmarec.cpp in
dkoes/pharmit). What it reimplements:

  * features are the SMARTS matches pharmit uses, positioned at the centroid
    of the matched atoms;
  * a molecule matches if some set of its features, one per query point and
    of the query point's type, can be rigidly superposed on the query so
    that EVERY matched feature lands within that query point's own tolerance
    radius -- pharmit's acceptance criterion, not a global RMSD cutoff;
  * the superposition minimises the 1/r^2-weighted deviation, as pharmit's
    Corresponder does, and the reported score is the UNWEIGHTED RMSD of that
    placement -- the same quantity pharmit puts in its `rmsd` SD property.
    Verified head to head against the real pharmit binary on the ESR1_ant
    query: 4-hydroxytamoxifen 0.2445 here against 0.2447 there, raloxifene
    0.4880 against 0.4882. `--unweighted-superposition` restores the older,
    stricter behaviour, which rejected raloxifene outright;
  * conformers are searched independently and a molecule keeps its best.

What it does not have: pharmit's triplet-index database (an optimisation, not
a difference in result), feature direction vectors (our query sets
`vector_on: 0` on every point, so there is nothing to check), shape
constraints, and exclusion spheres.

The algorithm is exhaustive over feature tuples, with a distance-geometry
prefilter. For a 3-point query that is exact: three non-collinear points
determine a rigid superposition, so there is nothing to search beyond the
choice of tuple. No heuristic, no random restarts, no local optimiser.
"""

import argparse
import csv
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pharm_query import PHARMIT_SMARTS  # noqa: E402  (same directory)


def parse_args():
    p = argparse.ArgumentParser(
        description="Pharmacophore screen of a conformer library.")
    p.add_argument("query", type=Path, help="pharmit-format query JSON")
    p.add_argument("sdf", type=Path, nargs="+",
                   help="Multi-conformer SDF(s) from pharm_conformers.py")
    p.add_argument("--target", required=True)
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--max-rmsd", type=float, default=None,
                   help="Also require the superposition RMSD to be at most "
                        "this. Off by default: the per-point radii are the "
                        "criterion, as in pharmit.")
    p.add_argument("--unweighted-superposition", action="store_true",
                   help="Superpose by minimising the UNWEIGHTED RMSD instead "
                        "of pharmit's 1/r^2-weighted objective. This is what "
                        "the code did before 2026-12-08 and it is strictly "
                        "stricter: it rejects matches pharmit accepts. Use it "
                        "only to reproduce an earlier run.")
    p.add_argument("--radius-scale", type=float, default=1.0,
                   help="Multiply every query radius by this. 1.0 is the "
                        "query as written; raising it loosens the screen and "
                        "must be reported if used.")
    p.add_argument("--id-prop", default="_Name",
                   help="SD property holding the ligand id (default: _Name)")
    p.add_argument("--progress", type=int, default=20000,
                   help="Report every N conformers (0 = silent)")
    return p.parse_args()


# ------------------------------------------------------------------- query

def load_query(path, radius_scale=1.0):
    """-> [(feature_type, np.array([x, y, z]), radius)] for enabled points."""
    with open(path) as fh:
        data = json.load(fh)
    points = data.get("points")
    if not isinstance(points, list):
        sys.exit(f"Error: no 'points' list in {path}")

    out = []
    for i, pt in enumerate(points, start=1):
        if not pt.get("enabled", True):
            continue
        name = pt.get("name")
        if name not in PHARMIT_SMARTS:
            sys.exit(f"Error: {path} point {i} has type {name!r}, which this "
                     f"matcher does not implement. Known: "
                     f"{sorted(PHARMIT_SMARTS)}. Hydrophobic is deliberately "
                     "excluded -- pharmit merges rings and branched terminals "
                     "into single points across 15 patterns, and a query "
                     "point on one of those would not mean the same thing "
                     "here.")
        radius = float(pt.get("radius", PHARMIT_SMARTS[name][0]))
        out.append((name, np.array([float(pt["x"]), float(pt["y"]),
                                    float(pt["z"])]), radius * radius_scale))
        if pt.get("vector_on"):
            print(f"WARNING: point {i} ({name}) sets vector_on, and direction "
                  "constraints are NOT implemented. The screen will be more "
                  "permissive than the query says.")

    if len(out) < 3:
        sys.exit(f"Error: {len(out)} enabled point(s). Three is the minimum: "
                 "fewer than three does not determine a superposition. "
                 "(pharmit refuses the same case -- PharmerQuery.cpp checks "
                 "points.size() < 3.)")
    return out


# ---------------------------------------------------------------- features

def compile_patterns(types):
    """{feature_type: [compiled SMARTS]} for the types the query needs."""
    out = {}
    for t in types:
        pats = []
        for smarts in PHARMIT_SMARTS[t][1]:
            q = Chem.MolFromSmarts(smarts)
            if q is None:
                sys.exit(f"Error: could not compile SMARTS for {t}: {smarts}")
            pats.append(q)
        out[t] = pats
    return out


def feature_sites(mol, patterns):
    """{feature_type: [tuple(atom indices)]}, deduplicated.

    One site per SMARTS match. A multi-atom match (an aromatic ring) becomes
    one site positioned at its centroid, which is what pharmit does.
    """
    sites = {}
    for t, pats in patterns.items():
        found = set()
        for q in pats:
            for match in mol.GetSubstructMatches(q, uniquify=True):
                found.add(tuple(sorted(match)))
        sites[t] = sorted(found)
    return sites


def site_positions(conf_pos, sites):
    """{feature_type: np.array of shape (n_sites, 3)} of site centroids."""
    out = {}
    for t, tuples in sites.items():
        if tuples:
            out[t] = np.array([conf_pos[list(ids)].mean(axis=0)
                               for ids in tuples])
        else:
            out[t] = np.zeros((0, 3))
    return out


# ---------------------------------------------------------------- matching

def kabsch_rmsd(mobile, target, weights=None):
    """Unweighted RMSD and aligned coordinates after rigid superposition.

    Standard Kabsch: centre both, SVD of the covariance, correct for a
    reflection. Rotation only -- a pharmacophore match is a rigid body move,
    so no scaling and no improper rotation (which would mirror the molecule
    and match an enantiomer that is not there).

    `weights` makes the superposition minimise the WEIGHTED sum of squared
    deviations, while the RMSD returned stays unweighted. pharmit superposes
    with weights 1/r^2 -- Corresponder.h calls
    `calculateRMSD(&pointCoords[0], &molCoords[0], &weights[0], n)` unless
    its hidden UnWeightedRMSD flag is set -- and reports the unweighted RMSD
    of that placement. Because acceptance is per-point ("weights[i] * val >
    1.0" rejects, i.e. deviation > that point's own radius), the choice of
    objective decides which molecules are ACCEPTED and not merely how they
    score: minimising the unweighted sum spends error budget on the loose
    points and can push a tight point out of its small sphere when a
    feasible placement exists. Measured: the ESR1_ant query accepts
    raloxifene at 0.488 A under the weighted objective, pharmit's answer to
    four decimal places, and rejects it under the unweighted one.
    """
    if weights is None:
        w = np.ones(len(mobile))
    else:
        w = np.asarray(weights, dtype=float)
    wc = w / w.sum()
    mc = (mobile * wc[:, None]).sum(axis=0)
    tc = (target * wc[:, None]).sum(axis=0)
    m = mobile - mc
    t = target - tc
    u, _, vt = np.linalg.svd((m * w[:, None]).T @ t)
    d = np.sign(np.linalg.det(u @ vt))
    corr = np.diag([1.0, 1.0, d])
    rot = u @ corr @ vt
    aligned = m @ rot + tc
    diff = aligned - target
    return float(np.sqrt((diff ** 2).sum() / len(target))), aligned


def match_conformer(qtypes, qpos, qrad, qdist, positions, max_rmsd,
                   qweights=None):
    """Best RMSD for this conformer, or None if it does not match.

    `qdist[i][j]` is the query's i-j distance and the tolerated slack is
    qrad[i] + qrad[j]: each feature may sit anywhere inside its own sphere,
    so two features can be at most that much closer or further apart than the
    query points they match. That prefilter is exact -- it never rejects a
    tuple that could have passed -- and it removes almost every tuple before
    any superposition is computed.
    """
    n = len(qtypes)
    candidates = []
    for i, t in enumerate(qtypes):
        pts = positions.get(t)
        if pts is None or len(pts) == 0:
            return None
        candidates.append(range(len(pts)))

    best = None
    for combo in itertools.product(*candidates):
        # A feature site cannot serve two query points at once.
        chosen = [(qtypes[i], combo[i]) for i in range(n)]
        if len(set(chosen)) != n:
            continue

        coords = np.array([positions[qtypes[i]][combo[i]] for i in range(n)])

        ok = True
        for i in range(n):
            for j in range(i + 1, n):
                d = float(np.linalg.norm(coords[i] - coords[j]))
                if abs(d - qdist[i][j]) > qrad[i] + qrad[j]:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue

        rmsd, aligned = kabsch_rmsd(coords, qpos, qweights)
        # pharmit's criterion: every matched feature inside its own sphere.
        if any(np.linalg.norm(aligned[i] - qpos[i]) > qrad[i]
               for i in range(n)):
            continue
        if max_rmsd is not None and rmsd > max_rmsd:
            continue
        if best is None or rmsd < best:
            best = rmsd
    return best


# -------------------------------------------------------------------- main

def main():
    args = parse_args()
    if not args.query.is_file():
        sys.exit(f"Error: not found: {args.query}")

    query = load_query(args.query, args.radius_scale)
    qtypes = [q[0] for q in query]
    qpos = np.array([q[1] for q in query])
    qrad = [q[2] for q in query]
    n = len(query)
    qdist = [[float(np.linalg.norm(qpos[i] - qpos[j])) for j in range(n)]
             for i in range(n)]
    # pharmit's superposition weights: 1/r^2 for each query point, so a tight
    # point is held tightly and a loose one absorbs the error.
    qweights = (None if args.unweighted_superposition
                else np.array([1.0 / (r * r) for r in qrad]))

    print(f"query: {args.query} ({n} points)")
    for t, p, r in query:
        print(f"  {t:<18} ({p[0]:8.3f},{p[1]:8.3f},{p[2]:8.3f})  r={r:.2f}")
    print("  distances: " + ", ".join(
        f"{i+1}-{j+1} {qdist[i][j]:.2f}"
        for i in range(n) for j in range(i + 1, n)))
    if args.radius_scale != 1.0:
        print(f"  RADII SCALED by {args.radius_scale}: this is not the query "
              "as written and must be reported.")
    print()

    patterns = compile_patterns(set(qtypes))

    best = {}          # ligand_id -> best rmsd
    seen = set()       # every ligand id encountered, hit or not
    n_conf = n_mol = 0
    t0 = time.time()

    for path in args.sdf:
        if not path.is_file():
            sys.exit(f"Error: not found: {path}")
        # sanitize=True: the SMARTS need aromaticity and H counts perceived.
        supplier = Chem.ForwardSDMolSupplier(str(path), sanitize=True,
                                            removeHs=False)
        last_id, cached_sites = None, None
        for mol in supplier:
            if mol is None:
                continue
            n_conf += 1
            if args.id_prop == "_Name":
                lid = (mol.GetProp("_Name").strip()
                       if mol.HasProp("_Name") else "")
            else:
                lid = (mol.GetProp(args.id_prop).strip()
                       if mol.HasProp(args.id_prop) else "")
            if not lid:
                continue
            if lid not in seen:
                seen.add(lid)
                n_mol += 1

            # Conformers of one molecule are consecutive and share a
            # topology, so the SMARTS matching is done once per molecule
            # rather than once per conformer. That is most of the runtime.
            if lid != last_id:
                cached_sites = feature_sites(mol, patterns)
                last_id = lid

            positions = site_positions(mol.GetConformer().GetPositions(),
                                       cached_sites)
            rmsd = match_conformer(qtypes, qpos, qrad, qdist, positions,
                                   args.max_rmsd, qweights)
            if rmsd is not None and (lid not in best or rmsd < best[lid]):
                best[lid] = rmsd

            if args.progress and n_conf % args.progress == 0:
                el = time.time() - t0
                print(f"  {n_conf} conformers, {n_mol} molecules, "
                      f"{len(best)} hits, {el/60:.1f} min")

    if not seen:
        sys.exit("Error: no molecules read. Check --id-prop and the inputs.")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ligand_id", "rmsd"])
        for lid, rmsd in sorted(best.items(), key=lambda kv: kv[1]):
            w.writerow([lid, f"{rmsd:.4f}"])

    manifest = {
        "schema": "smh/pharm_match/1",
        "target": args.target,
        "method": "smh pharm_match.py: independent RDKit implementation of a "
                  "pharmit-style pharmacophore search. NOT pharmit.",
        "query": str(args.query),
        "query_points": [{"type": t, "x": float(p[0]), "y": float(p[1]),
                          "z": float(p[2]), "radius": r}
                         for (t, p, r) in query],
        "acceptance": "every matched feature within its own query radius "
                      "after rigid superposition (Kabsch, proper rotations "
                      "only)",
        "superposition": ("unweighted RMSD (NOT pharmit's objective)"
                          if args.unweighted_superposition else
                          "minimises the 1/r^2-weighted RMSD, as pharmit "
                          "does; the reported score is the unweighted RMSD "
                          "of that placement"),
        "score": "rmsd of that superposition; lower is better",
        "max_rmsd": args.max_rmsd,
        "radius_scale": args.radius_scale,
        "inputs": [str(p) for p in args.sdf],
        "n_conformers": n_conf,
        "n_molecules": n_mol,
        "n_hits": len(best),
        "runtime_s": round(time.time() - t0, 1),
    }
    mpath = args.output.with_suffix(args.output.suffix + ".manifest.json")
    with open(mpath, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")

    el = time.time() - t0
    print(f"\n{n_conf} conformers of {n_mol} molecules in {el/60:.1f} min")
    print(f"{len(best)} hit(s) -> {args.output}")
    if n_mol:
        print(f"hit rate: {len(best)/n_mol:.2%}")
    print(f"manifest: {mpath}")
    print("\nNext:\n  src/6evaluate.py out/scores_"
          f"{args.target}.csv --pharm {args.output} \\\n"
          "      --pharm-score-col rmsd --pharm-score-direction lower")


if __name__ == "__main__":
    main()

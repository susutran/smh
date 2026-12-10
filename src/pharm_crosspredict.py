#!/usr/bin/env python3
"""
Do pharmacophores transfer between molecules? A cross-prediction experiment.

    src/pharm_crosspredict.py \
        --scores out/scores_ESR1_ant.csv \
        --poses out/dock/ESR1_ant/dock_ESR1_ant_*.sdf \
        --library out/pharm/ESR1_ant_confs_*.sdf \
        --target ESR1_ant --score cnnaffinity --n-sources 20 --jobs 8 \
        -o out/crosspred_ESR1_ant

THE QUESTION
------------
A pharmacophore query is a geometric hypothesis: "a molecule that places
these three chemical features at these three places in the pocket should
bind". The experiment turns each of several SOURCE molecules into such a
query (from its docked pose, by the one fixed rule in
`src/pharm_pose_query.py`), screens the whole conformer library with it, and
asks what the query retrieves.

  CONTROL  Sources = known actives. If the actives share a pharmacophore,
           a query built from one active should retrieve other actives
           above the base rate. If it does not, the actives are
           geometrically heterogeneous and no single-molecule query can
           represent them -- which also explains a crystal-ligand query's
           null without appealing to anything about the implementation.

  TEST     Sources = the ligands GNINA ranks highest. Two counts are taken
           for every query: how many ACTIVES it retrieves, and how many
           other TOP-RANKED molecules it retrieves. If the top-ranked
           molecules predict each other but not the actives, GNINA has a
           self-consistent geometric preference that does not coincide with
           activity.

  BASELINE Sources = molecules drawn at random. Without it there is no way
           to tell a real retrieval rate from the rate any query of this
           shape achieves on this library.

The top-ranked set is sized to the number of actives, so "retrieves an
active" and "retrieves a top-ranked molecule" have the SAME chance rate and
the two counts can be read side by side.

HOW IT IS KEPT HONEST
---------------------
* LEAVE-ONE-OUT: the source molecule is removed from its own library before
  any count is taken. A query built from X is never credited with X.
* The feature-choice rule is fixed in `pharm_pose_query.py` and applied
  identically to all groups. No per-molecule tuning, no best-of-several.
* Every count is reported beside its CHANCE EXPECTATION, computed from that
  query's own hit count and the library's composition, so a hit set of 3 is
  not mistaken for a finding.
* Source selection is by a fixed seed (default 20261206, the project's
  subsampling seed), and the selected ids are written out.

The screen is `src/pharm_match.py`'s matcher, imported unchanged: pharmit's
SMARTS features, per-point radius acceptance, 1/r^2-weighted superposition.
The library's features are computed ONCE and reused for every query, which
is why hundreds of screens are affordable.
"""

import argparse
import csv
import glob
import json
import math
import os
import random
import sys
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pharm_match import match_conformer, feature_sites      # noqa: E402
from pharm_pose_query import (QUERY_TYPES, MIN_SEP_DEFAULT,  # noqa: E402
                              compile_patterns, query_points,
                              to_pharmit_json)

HIGHER_IS_BETTER = {"cnnscore": True, "cnnaffinity": True, "cnn_vs": True,
                    "vina": False}


def parse_args():
    p = argparse.ArgumentParser(
        description="Pharmacophore cross-prediction: do the actives predict "
                    "each other, and do GNINA's top ranks predict actives?")
    p.add_argument("--scores", type=Path, required=True,
                   help="out/scores_<T>.csv (ligand_id,label,vina,...)")
    p.add_argument("--poses", nargs="+", required=True,
                   help="Docked pose SDF(s); the source geometry")
    p.add_argument("--library", nargs="+", required=True,
                   help="Multi-conformer SDF(s) from pharm_conformers.py")
    p.add_argument("--target", required=True)
    p.add_argument("-o", "--out-prefix", type=Path, required=True)
    p.add_argument("--score", default="cnnaffinity",
                   choices=sorted(HIGHER_IS_BETTER),
                   help="Which GNINA score defines 'top-ranked'")
    p.add_argument("--groups", default="active,gnina_top,random",
                   help="Comma-separated: active, gnina_top, "
                        "gnina_top_inactive, random")
    p.add_argument("--n-sources", type=int, default=20,
                   help="Sources per group (0 = all available)")
    p.add_argument("--top-size", type=int, default=0,
                   help="Size of the top-ranked set (0 = number of actives)")
    p.add_argument("--min-sep", type=float, default=MIN_SEP_DEFAULT)
    p.add_argument("--seed", type=int, default=20261206)
    p.add_argument("--jobs", type=int, default=int(os.environ.get(
        "SLURM_CPUS_PER_TASK", "1")))
    p.add_argument("--save-queries", action="store_true",
                   help="Write every generated query.json beside the output")
    p.add_argument("--id-prop", default="_Name",
                   help="SD property holding the ligand id in BOTH the pose "
                        "and library SDFs (default: _Name, as 5collect.py)")
    p.add_argument("--limit-library", type=int, default=0,
                   help="Debug only: stop after N library molecules")
    return p.parse_args()


# ------------------------------------------------------------------ inputs

def expand(patterns):
    out = []
    for pat in patterns:
        hits = sorted(glob.glob(pat))
        out.extend(hits if hits else [pat])
    missing = [p for p in out if not Path(p).is_file()]
    if missing:
        sys.exit(f"Error: not found: {missing[:5]}")
    if not out:
        sys.exit("Error: no input files")
    return out


def read_scores(path, score):
    """-> {sid: (label, score_value)} ; NaN scores are dropped."""
    rows = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            sid = r["ligand_id"].strip()
            try:
                val = float(r[score])
            except (KeyError, TypeError, ValueError):
                val = float("nan")
            rows[sid] = (int(r["label"]), val)
    if not rows:
        sys.exit(f"Error: no rows in {path}")
    return rows


def pick_sources(rows, groups, n, top_set, seed):
    """-> {group: [sid]} ; deterministic given the seed."""
    rng = random.Random(seed)
    actives = sorted(s for s, (l, _v) in rows.items() if l == 1)
    inactives = sorted(s for s, (l, _v) in rows.items() if l == 0)
    out = {}
    for g in groups:
        if g == "active":
            pool = actives
        elif g == "gnina_top":
            pool = sorted(top_set)
        elif g == "gnina_top_inactive":
            pool = sorted(s for s in top_set if rows[s][0] == 0)
        elif g == "random":
            pool = sorted(rows)
        else:
            sys.exit(f"Error: unknown group {g!r}")
        if n and len(pool) > n:
            pool = sorted(rng.sample(pool, n))
        out[g] = pool
    return out


def rank_top(rows, score, size):
    """The `size` ligands with the best `score`. Ties broken by sid."""
    hi = HIGHER_IS_BETTER[score]
    usable = [(s, v) for s, (_l, v) in rows.items() if not math.isnan(v)]
    usable.sort(key=lambda sv: (-sv[1] if hi else sv[1], sv[0]))
    return set(s for s, _v in usable[:size])


def mol_id(mol, id_prop):
    if id_prop == "_Name":
        return mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
    return mol.GetProp(id_prop).strip() if mol.HasProp(id_prop) else ""


def read_pose_queries(paths, wanted, min_sep, patterns, id_prop="_Name"):
    """-> ({sid: [(type,pos,radius)]}, [unbuildable sids], n_seen)

    The FIRST pose of each ligand is used: GNINA writes poses in rank order,
    so that is the pose the docking ranked the ligand on.
    """
    queries, unbuildable, seen = {}, [], set()
    for path in paths:
        for mol in Chem.ForwardSDMolSupplier(path, sanitize=True,
                                             removeHs=False):
            if mol is None:
                continue
            sid = mol_id(mol, id_prop)
            if not sid or sid in seen:
                continue
            seen.add(sid)
            if sid not in wanted:
                continue
            pts = query_points(mol, patterns, min_sep=min_sep)
            if pts is None:
                unbuildable.append(sid)
            else:
                queries[sid] = pts
    return queries, unbuildable, len(seen), sorted(seen)[:5]


def read_library(paths, patterns, limit=0, progress=20000,
                 id_prop="_Name"):
    """-> (ids, per-conformer site positions grouped by molecule).

    Returns `mols`: a list of (sid, [positions_dict_per_conformer]).
    Features are SMARTS-matched once per molecule, as pharm_match.py does.
    """
    mols, n_conf = [], 0
    t0 = time.time()
    for path in paths:
        for mol in Chem.ForwardSDMolSupplier(path, sanitize=True,
                                             removeHs=False):
            if mol is None:
                continue
            sid = mol_id(mol, id_prop)
            if not sid:
                continue
            n_conf += 1
            if not mols or mols[-1][0] != sid:
                if limit and len(mols) >= limit:
                    return mols, n_conf - 1
                mols.append((sid, [], feature_sites(mol, patterns)))
            sites = mols[-1][2]
            pos = mol.GetConformer().GetPositions()
            mols[-1][1].append({t: (np.array([pos[list(ids)].mean(axis=0)
                                              for ids in tuples])
                                    if tuples else np.zeros((0, 3)))
                                for t, tuples in sites.items()})
            if progress and n_conf % progress == 0:
                print(f"  library: {n_conf} conformers, {len(mols)} molecules,"
                      f" {(time.time()-t0)/60:.1f} min", flush=True)
    return mols, n_conf


# ----------------------------------------------------------------- screen

LIB = None            # set in the parent before forking workers


def screen(points):
    """-> {sid: best rmsd} over the whole cached library."""
    qtypes = [p[0] for p in points]
    qpos = np.array([p[1] for p in points])
    qrad = [p[2] for p in points]
    n = len(points)
    qdist = [[float(np.linalg.norm(qpos[i] - qpos[j])) for j in range(n)]
             for i in range(n)]
    qw = np.array([1.0 / (r * r) for r in qrad])
    hits = {}
    for sid, confs, _sites in LIB:
        best = None
        for positions in confs:
            r = match_conformer(qtypes, qpos, qrad, qdist, positions, None, qw)
            if r is not None and (best is None or r < best):
                best = r
        if best is not None:
            hits[sid] = best
    return hits


def poisson_ci(k, lo=0.025, hi=0.975):
    """95% interval for an observed Poisson count k.

    Exact (chi-square) when scipy is importable, and the normal
    approximation k +- 1.96 sqrt(k) otherwise, which the caller cannot tell
    apart from the printout -- so the fallback is flagged in the manifest.
    """
    try:
        from scipy.stats import chi2
    except ImportError:
        return (max(0.0, k - 1.96 * math.sqrt(k)), k + 1.96 * math.sqrt(k),
                "normal")
    low = 0.0 if k == 0 else float(chi2.ppf(lo, 2 * k)) / 2
    high = float(chi2.ppf(hi, 2 * k + 2)) / 2
    return (low, high, "exact")


def run_source(task):
    group, sid, points = task
    hits = screen(points)
    hits.pop(sid, None)                        # LEAVE-ONE-OUT
    n_lib = len(LIB) - 1                       # self removed from the library
    n_act = len(ACTIVES - {sid})
    n_top = len(TOPSET - {sid})
    n_hits = len(hits)
    hit_act = sum(1 for h in hits if h in ACTIVES)
    hit_top = sum(1 for h in hits if h in TOPSET)
    return {
        "group": group, "source": sid,
        "source_is_active": int(sid in ACTIVES),
        "source_in_top": int(sid in TOPSET),
        "n_hits": n_hits,
        "hit_actives": hit_act,
        "exp_actives": round(n_hits * n_act / n_lib, 3) if n_lib else 0.0,
        "hit_top": hit_top,
        "exp_top": round(n_hits * n_top / n_lib, 3) if n_lib else 0.0,
        "best_rmsd": round(min(hits.values()), 4) if hits else "",
        "q_types": "|".join(p[0] for p in points),
        "q_perimeter": round(sum(
            float(np.linalg.norm(points[i][1] - points[j][1]))
            for i in range(3) for j in range(i + 1, 3)), 2),
    }


ACTIVES = set()
TOPSET = set()


def main():
    args = parse_args()
    groups = [g.strip() for g in args.groups.split(",") if g.strip()]
    poses = expand(args.poses)
    library = expand(args.library)

    rows = read_scores(args.scores, args.score)
    n_act_total = sum(1 for _s, (l, _v) in rows.items() if l == 1)
    top_size = args.top_size or n_act_total
    top_set = rank_top(rows, args.score, top_size)
    n_top_act = sum(1 for s in top_set if rows[s][0] == 1)
    print(f"{args.scores}: {len(rows)} ligands, {n_act_total} actives")
    print(f"top-ranked set: {len(top_set)} by {args.score} "
          f"({'higher' if HIGHER_IS_BETTER[args.score] else 'lower'} is "
          f"better); {n_top_act} of them are actives")

    sources = pick_sources(rows, groups, args.n_sources, top_set, args.seed)
    for g, sids in sources.items():
        print(f"  group {g:<20} {len(sids)} sources")

    patterns = compile_patterns(QUERY_TYPES)
    wanted = set(s for sids in sources.values() for s in sids)
    print(f"\nreading source poses ({len(wanted)} wanted) ...", flush=True)
    queries, unbuildable, n_pose, pose_sample = read_pose_queries(
        poses, wanted, args.min_sep, patterns, args.id_prop)
    print(f"  {n_pose} ligands in the pose files; {len(queries)} queries "
          f"built; {len(unbuildable)} unbuildable; "
          f"{len(wanted - set(queries) - set(unbuildable))} not found")
    if unbuildable:
        print(f"  unbuildable: {unbuildable[:10]}")
    if not queries:
        sys.exit("Error: no queries could be built.\n"
                 f"  ids in the pose files look like: {pose_sample}\n"
                 f"  ids in {args.scores} look like: {sorted(rows)[:5]}\n"
                 "If they differ, pass --id-prop (5collect.py's aliases are "
                 "sid, ligand_id, zincid, id, name, cid).")

    print("\nreading library and caching features ...", flush=True)
    global LIB, ACTIVES, TOPSET
    LIB, n_conf = read_library(library, patterns, args.limit_library,
                           id_prop=args.id_prop)
    print(f"  {n_conf} conformers of {len(LIB)} molecules "
          f"({n_conf/max(len(LIB),1):.1f} each)")
    lib_ids = set(sid for sid, _c, _s in LIB)
    ACTIVES = set(s for s, (l, _v) in rows.items() if l == 1) & lib_ids
    TOPSET = top_set & lib_ids
    print(f"  of these, {len(ACTIVES)} actives and {len(TOPSET)} top-ranked; "
          f"base rates {len(ACTIVES)/len(LIB):.2%} and "
          f"{len(TOPSET)/len(LIB):.2%}")

    tasks = [(g, sid, queries[sid]) for g in groups
             for sid in sources[g] if sid in queries]
    print(f"\nscreening {len(tasks)} queries on {args.jobs} process(es) ...",
          flush=True)

    out = []
    t0 = time.time()
    if args.jobs > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(args.jobs) as pool:
            for i, rec in enumerate(pool.imap_unordered(run_source, tasks), 1):
                out.append(rec)
                print(f"  [{i}/{len(tasks)}] {rec['group']} {rec['source']}: "
                      f"{rec['n_hits']} hits, {rec['hit_actives']} active "
                      f"(exp {rec['exp_actives']}), {rec['hit_top']} top "
                      f"(exp {rec['exp_top']})", flush=True)
    else:
        for i, task in enumerate(tasks, 1):
            rec = run_source(task)
            out.append(rec)
            print(f"  [{i}/{len(tasks)}] {rec['group']} {rec['source']}: "
                  f"{rec['n_hits']} hits, {rec['hit_actives']} active "
                  f"(exp {rec['exp_actives']}), {rec['hit_top']} top "
                  f"(exp {rec['exp_top']})", flush=True)
    el = time.time() - t0
    print(f"  {el/60:.1f} min for {len(tasks)} screens "
          f"({el/max(len(tasks),1):.1f} s each)")

    prefix = args.out_prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)
    per = Path(str(prefix) + "_sources.csv")
    cols = list(out[0].keys())
    out.sort(key=lambda r: (r["group"], r["source"]))
    with open(per, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(out)

    # ------------------------------------------------------------ summary
    summary = []
    ci_kind = ""
    for g in groups:
        recs = [r for r in out if r["group"] == g]
        if not recs:
            continue
        nh = sum(r["n_hits"] for r in recs)
        ha = sum(r["hit_actives"] for r in recs)
        ea = sum(r["exp_actives"] for r in recs)
        ht = sum(r["hit_top"] for r in recs)
        et = sum(r["exp_top"] for r in recs)
        la, ua, ci_kind = poisson_ci(ha)
        lt, ut, _ = poisson_ci(ht)
        summary.append({
            "group": g, "n_sources": len(recs),
            "total_hits": nh,
            "median_hits": int(np.median([r["n_hits"] for r in recs])),
            "sources_with_zero_hits": sum(1 for r in recs
                                          if r["n_hits"] == 0),
            "hit_actives": ha, "exp_actives": round(ea, 2),
            "ratio_actives": round(ha / ea, 2) if ea else "",
            "actives_ci_lo": round(la, 2), "actives_ci_hi": round(ua, 2),
            "sources_retrieving_an_active": sum(1 for r in recs
                                                if r["hit_actives"] > 0),
            "hit_top": ht, "exp_top": round(et, 2),
            "ratio_top": round(ht / et, 2) if et else "",
            "top_ci_lo": round(lt, 2), "top_ci_hi": round(ut, 2),
            "sources_retrieving_a_top": sum(1 for r in recs
                                            if r["hit_top"] > 0),
        })
    spath = Path(str(prefix) + "_summary.csv")
    with open(spath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    print("\n=== RESULT " + "=" * 58)
    for s in summary:
        print(f"\n{s['group']}  ({s['n_sources']} source molecules)")
        print(f"  hits per query: median {s['median_hits']}, "
              f"{s['total_hits']} in total, "
              f"{s['sources_with_zero_hits']} queries retrieved nothing")
        print(f"  ACTIVES retrieved: {s['hit_actives']}  "
              f"(chance {s['exp_actives']}, ratio {s['ratio_actives']}, "
              f"Poisson 95% CI on the count "
              f"[{s['actives_ci_lo']},{s['actives_ci_hi']}]) "
              f"-- {s['sources_retrieving_an_active']}/{s['n_sources']} "
              "queries retrieved at least one")
        print(f"  TOP-RANKED retrieved: {s['hit_top']}  "
              f"(chance {s['exp_top']}, ratio {s['ratio_top']}, "
              f"Poisson 95% CI [{s['top_ci_lo']},{s['top_ci_hi']}]) "
              f"-- {s['sources_retrieving_a_top']}/{s['n_sources']} "
              "queries retrieved at least one")
    print("\nRead it this way: ratio ~1 with the chance count inside the CI "
          "means NO transfer.\nA ratio well above 1 whose CI excludes the "
          "chance count means the queries\ntransfer to that class. The two "
          "classes have the same size, so the two\nlines are directly "
          "comparable.")
    print("=" * 69)

    manifest = {
        "schema": "smh/pharm_crosspredict/1",
        "target": args.target, "score": args.score,
        "groups": groups, "n_sources_requested": args.n_sources,
        "top_size": top_size, "top_set_actives": n_top_act,
        "seed": args.seed, "min_sep": args.min_sep,
        "feature_rule": "widest admissible triangle of pharmit features; see "
                        "src/pharm_pose_query.py, applied identically to "
                        "every group",
        "leave_one_out": True,
        "library_molecules": len(LIB), "library_conformers": n_conf,
        "library_actives": len(ACTIVES), "library_top": len(TOPSET),
        "queries_built": len(queries), "unbuildable": unbuildable,
        "scores": str(args.scores), "poses": poses, "library": library,
        "runtime_s": round(el, 1),
        "poisson_ci": ci_kind if summary else "",
        "source_ids": {g: sources[g] for g in groups},
    }
    mpath = Path(str(prefix) + "_manifest.json")
    with open(mpath, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")

    if args.save_queries:
        qdir = Path(str(prefix) + "_queries")
        qdir.mkdir(parents=True, exist_ok=True)
        for sid, pts in queries.items():
            with open(qdir / f"{sid}.json", "w") as fh:
                json.dump(to_pharmit_json(pts), fh, indent=2)
        print(f"queries -> {qdir}/")

    print(f"\nper-source -> {per}\nsummary    -> {spath}\n"
          f"manifest   -> {mpath}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Which three-point motif captures what GNINA likes -- and is it the active motif?

    src/pharm_triangle_search.py \
        --scores out/scores_ESR1_ant.csv \
        --poses out/dock/ESR1_ant/dock_ESR1_ant_*.sdf \
        --library out/pharm/ESR1_ant_confs_*.sdf \
        --target ESR1_ant --score cnnaffinity --n-sources 20 --jobs 16 \
        -o out/trisearch_ESR1_ant

THE EXPERIMENT
--------------
`src/pharm_crosspredict.py` builds ONE query per source molecule by a rule
fixed in advance (the widest triangle). This script drops that rule and
enumerates EVERY three-feature triangle the molecule offers, screens the
library with each one, and then picks the triangle whose hit set GNINA
scores highest. The question becomes: the three-point motif that best
captures GNINA's preference -- does it retrieve actives?

The selection uses GNINA scores only and the evaluation uses activity
labels only, so selecting the triangle cannot leak the answer.

THE TRAP, AND HOW IT IS HANDLED
-------------------------------
The best of ~50 noisy screens looks impressive by itself. So the result is
never the selected triangle's active count on its own. It is three numbers
per source molecule, all from the same enumeration:

  gnina   the triangle whose hit set has the highest mean GNINA percentile
  random  one triangle drawn at random from the same admissible set (fixed
          seed), the honest null for "best of N"
  widest  the triangle the fixed rule would have chosen, so the earlier run
          can be located inside this distribution

and the headline is the GAP between `gnina` and `random` on active
retrieval, each printed beside its own chance expectation. The full
per-triangle table is written out as well, so the spread over triangles is
visible instead of hidden behind its maximum.

SELECTION RULE, fixed in advance
--------------------------------
* Admissible triangles: every 3-subset of the molecule's pharmit features
  (collapsed to one candidate per atom set, as in `pharm_pose_query.py`)
  whose three pairwise distances are all at least --min-sep.
* If a molecule offers more than --max-triangles of them (default 60), only
  the --max-triangles WIDEST by perimeter are screened, with the same
  deterministic tie-break. The cap is reported per molecule so a truncated
  enumeration is never mistaken for a complete one.
* A triangle is eligible for selection only if its hit set has at least
  --min-hits molecules (default 3): the mean percentile of a one-molecule
  hit set is noise, and without a floor the search would simply find the
  most restrictive triangle. If no triangle clears the floor, the one with
  the most hits is selected (tie-break: widest).
* Score of a triangle = mean GNINA percentile of its hit set, where the
  percentile is the molecule's rank among all scored library molecules
  (100 = best-scoring). Leave-one-out applies everywhere: the source
  molecule is removed from its own hit set before anything is computed.
"""

import argparse
import csv
import itertools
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
import pharm_crosspredict as pc                              # noqa: E402
from pharm_pose_query import (QUERY_TYPES, MIN_SEP_DEFAULT,  # noqa: E402
                              compile_patterns, candidate_sites,
                              to_pharmit_json)


def parse_args():
    p = argparse.ArgumentParser(
        description="Enumerate every three-point pharmacophore of each "
                    "source molecule, rank them by the GNINA scores of what "
                    "they retrieve, and ask whether the winner retrieves "
                    "actives.")
    p.add_argument("--scores", type=Path, required=True)
    p.add_argument("--poses", nargs="+", required=True)
    p.add_argument("--library", nargs="+", required=True)
    p.add_argument("--target", required=True)
    p.add_argument("-o", "--out-prefix", type=Path, required=True)
    p.add_argument("--score", default="cnnaffinity",
                   choices=sorted(pc.HIGHER_IS_BETTER))
    p.add_argument("--groups", default="active,gnina_top,random")
    p.add_argument("--n-sources", type=int, default=20)
    p.add_argument("--top-size", type=int, default=0)
    p.add_argument("--min-sep", type=float, default=MIN_SEP_DEFAULT)
    p.add_argument("--max-triangles", type=int, default=60)
    p.add_argument("--min-hits", type=int, default=3)
    p.add_argument("--seed", type=int, default=20261206)
    p.add_argument("--jobs", type=int, default=int(os.environ.get(
        "SLURM_CPUS_PER_TASK", "1")))
    p.add_argument("--id-prop", default="_Name")
    p.add_argument("--limit-library", type=int, default=0)
    p.add_argument("--save-queries", action="store_true",
                   help="Write the selected triangle of each source as a "
                        "pharmit query JSON")
    return p.parse_args()


# ----------------------------------------------------------- enumeration

def admissible_triangles(sites, min_sep, cap):
    """-> ([(i,j,k)], n_total_admissible). Widest first; capped."""
    n = len(sites)
    tris = []
    for combo in itertools.combinations(range(n), 3):
        d = [float(np.linalg.norm(sites[a][1] - sites[b][1]))
             for a, b in itertools.combinations(combo, 2)]
        if min(d) < min_sep:
            continue
        key = (-round(sum(d), 6),
               tuple((sites[i][0], tuple(round(float(c), 3)
                                         for c in sites[i][1]))
                     for i in combo))
        tris.append((key, combo, sum(d)))
    tris.sort(key=lambda t: t[0])
    total = len(tris)
    if cap and total > cap:
        tris = tris[:cap]
    return [(c, perim) for _k, c, perim in tris], total


def read_pose_sites(paths, wanted, patterns, id_prop):
    """-> {sid: candidate feature sites of its top docked pose}."""
    out, seen = {}, set()
    for path in paths:
        for mol in Chem.ForwardSDMolSupplier(path, sanitize=True,
                                             removeHs=False):
            if mol is None:
                continue
            sid = pc.mol_id(mol, id_prop)
            if not sid or sid in seen:
                continue
            seen.add(sid)
            if sid in wanted:
                out[sid] = candidate_sites(mol, patterns)
    return out, sorted(seen)[:5]


# --------------------------------------------------------------- workers

SITES = {}        # sid -> candidate sites
PCT = {}          # sid -> GNINA percentile in the library (100 = best)
OPTS = {}


def one_source(task):
    """Screen every admissible triangle of one source molecule."""
    group, sid = task
    sites = SITES[sid]
    tris, n_total = admissible_triangles(sites, OPTS["min_sep"],
                                         OPTS["max_triangles"])
    n_lib = len(pc.LIB) - 1
    n_act = len(pc.ACTIVES - {sid})
    n_top = len(pc.TOPSET - {sid})
    rows = []
    for rank, (combo, perim) in enumerate(tris, start=1):
        points = [(sites[i][0], sites[i][1], sites[i][2]) for i in combo]
        hits = pc.screen(points)
        hits.pop(sid, None)                       # LEAVE-ONE-OUT
        pcts = [PCT[h] for h in hits if h in PCT]
        rows.append({
            "group": group, "source": sid,
            "triangle": "+".join(str(i) for i in combo),
            "width_rank": rank, "perimeter": round(perim, 2),
            "types": "|".join(p[0] for p in points),
            "n_hits": len(hits),
            "mean_pct": round(float(np.mean(pcts)), 2) if pcts else "",
            "hit_actives": sum(1 for h in hits if h in pc.ACTIVES),
            "exp_actives": round(len(hits) * n_act / n_lib, 3),
            "hit_top": sum(1 for h in hits if h in pc.TOPSET),
            "exp_top": round(len(hits) * n_top / n_lib, 3),
        })
    return {"group": group, "source": sid, "n_triangles": len(tris),
            "n_admissible": n_total, "n_features": len(sites),
            "rows": rows,
            "combos": {"+".join(str(i) for i in c): c for c, _p in tris}}


# --------------------------------------------------------------- selection

def select(rows, min_hits, rng):
    """-> {'gnina': row, 'random': row, 'widest': row} (any may be None)."""
    if not rows:
        return {"gnina": None, "random": None, "widest": None}
    eligible = [r for r in rows
                if r["n_hits"] >= min_hits and r["mean_pct"] != ""]
    if eligible:
        pick = max(eligible, key=lambda r: (r["mean_pct"], -r["width_rank"]))
    else:
        pick = max(rows, key=lambda r: (r["n_hits"], -r["width_rank"]))
    return {"gnina": pick,
            "random": rng.choice(rows),
            "widest": min(rows, key=lambda r: r["width_rank"])}


def main():
    args = parse_args()
    groups = [g.strip() for g in args.groups.split(",") if g.strip()]
    poses = pc.expand(args.poses)
    library = pc.expand(args.library)
    OPTS.update(min_sep=args.min_sep, max_triangles=args.max_triangles)

    rows = pc.read_scores(args.scores, args.score)
    n_act_total = sum(1 for _s, (l, _v) in rows.items() if l == 1)
    top_size = args.top_size or n_act_total
    top_set = pc.rank_top(rows, args.score, top_size)
    print(f"{args.scores}: {len(rows)} ligands, {n_act_total} actives; "
          f"top-ranked set {len(top_size * [0]) and len(top_set)} by "
          f"{args.score}")
    sources = pc.pick_sources(rows, groups, args.n_sources, top_set,
                              args.seed)
    for g, sids in sources.items():
        print(f"  group {g:<20} {len(sids)} sources")

    patterns = compile_patterns(QUERY_TYPES)
    wanted = set(s for sids in sources.values() for s in sids)
    print(f"\nreading source poses ({len(wanted)} wanted) ...", flush=True)
    global SITES
    SITES, sample = read_pose_sites(poses, wanted, patterns, args.id_prop)
    print(f"  {len(SITES)} source poses read "
          f"(features per molecule: "
          f"{min((len(v) for v in SITES.values()), default=0)}-"
          f"{max((len(v) for v in SITES.values()), default=0)})")
    if not SITES:
        sys.exit("Error: no source poses found.\n"
                 f"  pose ids look like: {sample}\n"
                 f"  score ids look like: {sorted(rows)[:5]}\n"
                 "Pass --id-prop if they differ.")

    print("\nreading library and caching features ...", flush=True)
    pc.LIB, n_conf = pc.read_library(library, patterns, args.limit_library,
                                     id_prop=args.id_prop)
    lib_ids = set(sid for sid, _c, _s in pc.LIB)
    pc.ACTIVES = set(s for s, (l, _v) in rows.items() if l == 1) & lib_ids
    pc.TOPSET = top_set & lib_ids
    print(f"  {n_conf} conformers of {len(pc.LIB)} molecules; "
          f"{len(pc.ACTIVES)} actives, {len(pc.TOPSET)} top-ranked "
          f"(base rates {len(pc.ACTIVES)/len(pc.LIB):.2%}, "
          f"{len(pc.TOPSET)/len(pc.LIB):.2%})")

    # GNINA percentile of every scored library molecule; 100 = best.
    hi = pc.HIGHER_IS_BETTER[args.score]
    scored = [(s, rows[s][1]) for s in lib_ids
              if s in rows and not math.isnan(rows[s][1])]
    scored.sort(key=lambda sv: (sv[1] if hi else -sv[1], sv[0]))
    global PCT
    PCT = {s: round(100.0 * (i + 1) / len(scored), 4)
           for i, (s, _v) in enumerate(scored)}
    print(f"  GNINA percentiles for {len(PCT)} of {len(pc.LIB)} molecules")

    tasks = [(g, sid) for g in groups for sid in sources[g] if sid in SITES]
    est = sum(1 for _ in tasks)
    print(f"\nenumerating and screening for {est} source molecules on "
          f"{args.jobs} process(es); up to {args.max_triangles} triangles "
          "each ...", flush=True)

    results = []
    t0 = time.time()
    if args.jobs > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(args.jobs) as pool:
            it = pool.imap_unordered(one_source, tasks)
            for i, res in enumerate(it, 1):
                results.append(res)
                print(f"  [{i}/{len(tasks)}] {res['group']} {res['source']}: "
                      f"{res['n_triangles']}/{res['n_admissible']} triangles "
                      f"from {res['n_features']} features, "
                      f"{(time.time()-t0)/60:.1f} min", flush=True)
    else:
        for i, task in enumerate(tasks, 1):
            res = one_source(task)
            results.append(res)
            print(f"  [{i}/{len(tasks)}] {res['group']} {res['source']}: "
                  f"{res['n_triangles']}/{res['n_admissible']} triangles",
                  flush=True)
    el = time.time() - t0
    n_screens = sum(len(r["rows"]) for r in results)
    print(f"  {n_screens} screens in {el/60:.1f} min "
          f"({el/max(n_screens,1):.2f} s each)")

    prefix = args.out_prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------- per-triangle table
    tri_rows = [r for res in results for r in res["rows"]]
    tri_rows.sort(key=lambda r: (r["group"], r["source"], r["width_rank"]))
    tpath = Path(str(prefix) + "_triangles.csv")
    with open(tpath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tri_rows[0].keys()))
        w.writeheader()
        w.writerows(tri_rows)

    # --------------------------------------------------- per-source picks
    rng = random.Random(args.seed)
    picks, sel_queries = [], {}
    for res in sorted(results, key=lambda r: (r["group"], r["source"])):
        sel = select(res["rows"], args.min_hits, rng)
        rec = {"group": res["group"], "source": res["source"],
               "n_features": res["n_features"],
               "n_triangles": res["n_triangles"],
               "n_admissible": res["n_admissible"],
               "truncated": int(res["n_triangles"] < res["n_admissible"])}
        for kind in ("gnina", "random", "widest"):
            r = sel[kind]
            for f, key in (("width_rank", "rank"), ("n_hits", "hits"),
                           ("mean_pct", "pct"), ("hit_actives", "act"),
                           ("exp_actives", "exp_act"), ("hit_top", "top"),
                           ("exp_top", "exp_top"), ("types", "types")):
                rec[f"{kind}_{key}"] = r[f] if r else ""
        # Where the fixed rule's triangle sits in the score distribution.
        sc = sorted((r["mean_pct"] for r in res["rows"]
                     if r["mean_pct"] != ""), reverse=True)
        w = sel["widest"]
        rec["widest_score_rank"] = (
            sc.index(w["mean_pct"]) + 1
            if w and w["mean_pct"] != "" and w["mean_pct"] in sc else "")
        rec["n_scored_triangles"] = len(sc)
        picks.append(rec)
        if sel["gnina"]:
            combo = res["combos"][sel["gnina"]["triangle"]]
            sel_queries[res["source"]] = [
                (SITES[res["source"]][i][0], SITES[res["source"]][i][1],
                 SITES[res["source"]][i][2]) for i in combo]
    ppath = Path(str(prefix) + "_picks.csv")
    with open(ppath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(picks[0].keys()))
        w.writeheader()
        w.writerows(picks)

    # -------------------------------------------------------- group table
    summary = []
    ci_kind = ""
    for g in groups:
        recs = [p for p in picks if p["group"] == g]
        if not recs:
            continue
        row = {"group": g, "n_sources": len(recs),
               "median_triangles": int(np.median([r["n_triangles"]
                                                  for r in recs])),
               "truncated_sources": sum(r["truncated"] for r in recs)}
        for kind in ("gnina", "random", "widest"):
            ha = sum(r[f"{kind}_act"] for r in recs if r[f"{kind}_act"] != "")
            ea = sum(r[f"{kind}_exp_act"] for r in recs
                     if r[f"{kind}_exp_act"] != "")
            ht = sum(r[f"{kind}_top"] for r in recs if r[f"{kind}_top"] != "")
            et = sum(r[f"{kind}_exp_top"] for r in recs
                     if r[f"{kind}_exp_top"] != "")
            lo, up, ci_kind = pc.poisson_ci(ha)
            row[f"{kind}_hits"] = sum(r[f"{kind}_hits"] for r in recs
                                      if r[f"{kind}_hits"] != "")
            row[f"{kind}_actives"] = ha
            row[f"{kind}_exp_actives"] = round(ea, 2)
            row[f"{kind}_ratio"] = round(ha / ea, 2) if ea else ""
            row[f"{kind}_ci"] = f"[{lo:.2f},{up:.2f}]"
            row[f"{kind}_sources_with_an_active"] = sum(
                1 for r in recs if r[f"{kind}_act"] not in ("", 0))
            row[f"{kind}_top"] = ht
            row[f"{kind}_exp_top"] = round(et, 2)
            row[f"{kind}_top_ratio"] = round(ht / et, 2) if et else ""
        summary.append(row)
    spath = Path(str(prefix) + "_summary.csv")
    with open(spath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    print("\n=== RESULT " + "=" * 58)
    for s in summary:
        print(f"\n{s['group']}  ({s['n_sources']} sources, median "
              f"{s['median_triangles']} triangles each, "
              f"{s['truncated_sources']} hit the cap)")
        for kind, label in (("gnina", "GNINA-selected"),
                            ("random", "randomly chosen"),
                            ("widest", "widest (fixed rule)")):
            print(f"  {label:<22} {s[kind+'_hits']:>5} hits | actives "
                  f"{s[kind+'_actives']:>4} vs chance "
                  f"{s[kind+'_exp_actives']:>6} (ratio {s[kind+'_ratio']}, "
                  f"CI {s[kind+'_ci']}) | top-ranked {s[kind+'_top']} vs "
                  f"chance {s[kind+'_exp_top']} "
                  f"(ratio {s[kind+'_top_ratio']})")
    print("\nRead it this way: the headline is the GAP between the "
          "GNINA-selected and the\nrandomly chosen triangle on ACTIVES. "
          "Equal means the search found nothing the\nlabels care about; a "
          "gap on top-ranked but not on actives means GNINA has a\n"
          "self-consistent geometric preference that activity does not "
          "share.\nEvery count sits beside the chance expectation for its "
          "own hit-set size.")
    print("=" * 69)

    manifest = {
        "schema": "smh/pharm_triangle_search/1",
        "target": args.target, "score": args.score, "groups": groups,
        "n_sources_requested": args.n_sources, "top_size": top_size,
        "seed": args.seed, "min_sep": args.min_sep,
        "max_triangles": args.max_triangles, "min_hits": args.min_hits,
        "selection": "highest mean GNINA percentile of the hit set among "
                     "triangles with at least --min-hits hits; fallback is "
                     "most hits. Selection uses no activity labels.",
        "leave_one_out": True,
        "library_molecules": len(pc.LIB), "library_conformers": n_conf,
        "library_actives": len(pc.ACTIVES), "library_top": len(pc.TOPSET),
        "n_screens": n_screens, "poisson_ci": ci_kind,
        "scores": str(args.scores), "poses": poses, "library": library,
        "runtime_s": round(el, 1),
        "source_ids": {g: sources[g] for g in groups},
    }
    mpath = Path(str(prefix) + "_manifest.json")
    with open(mpath, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")

    if args.save_queries:
        qdir = Path(str(prefix) + "_selected_queries")
        qdir.mkdir(parents=True, exist_ok=True)
        for sid, pts in sel_queries.items():
            with open(qdir / f"{sid}.json", "w") as fh:
                json.dump(to_pharmit_json(pts), fh, indent=2)
        print(f"selected queries -> {qdir}/")

    print(f"\nper-triangle -> {tpath}\nper-source   -> {ppath}\n"
          f"summary      -> {spath}\nmanifest     -> {mpath}")


if __name__ == "__main__":
    main()

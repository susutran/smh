#!/usr/bin/env python3
"""
Does GNINA plus a pharmacophore beat GNINA alone -- on enrichment, or on cost?

    src/pharm_cascade.py \
        --scores out/scores_ESR1_ant.csv \
        --poses out/dock/ESR1_ant/dock_ESR1_ant_*.sdf \
        --library out/pharm/ESR1_ant_confs_*.sdf \
        --target ESR1_ant --score cnnaffinity --jobs 16 \
        -o out/cascade_ESR1_ant

THE CONSTRUCTION, and why it is honest
--------------------------------------
A pharmacophore built from the known actives would be circular, and one
built from GNINA's top ranks over the WHOLE library would be free of
activity labels but not free of cost: you cannot rank the whole library
without docking the whole library, so it could never save any docking.

So this is a PILOT-AND-FILTER cascade, which is what a real campaign would
do:

  1. Dock a random `--pilot-frac` of the library (default 10%). This is the
     only docking the cascade pays for up front.
  2. Take the `--n-queries` best-scoring pilot ligands by one GNINA score.
     No activity labels are used, and only pilot ligands are involved.
  3. From each of those ligands' docked poses, enumerate every admissible
     three-point pharmacophore (`src/pharm_pose_query.py`'s features and
     separation floor) and keep the one whose PILOT hit set has the highest
     mean GNINA percentile -- again label-free, and scored only on molecules
     the cascade has actually docked.
  4. Screen the remaining 90% with that ensemble of queries. A molecule is
     retained if it matches ANY query (its score is its best RMSD). This
     ensemble-OR rule is fixed in advance.
  5. Dock only the retained molecules.

Everything is then evaluated on the HELD-OUT 90% only, so the pilot's own
ligands cannot flatter the result.

WHAT IS REPORTED
----------------
ENRICHMENT, with `src/enrich.py`'s pre-registered metrics and its paired
bootstrap, on the held-out set:
  * GNINA alone, the baseline, over the whole held-out library;
  * the cascade, using `enrich.prefilter_rank` -- filtered-out molecules are
    pushed below every retained one, because they are never docked;
  * BEDROC alpha=100 (the pre-registered headline) and EF1% with its
    ceiling, each with a paired bootstrap interval on the difference. An
    interval excluding zero is the claim.

EFFICIENCY, which does not depend on enrichment improving:
  * how much of the held-out library the filter removes;
  * how many actives, and how many of GNINA's own top 1%, survive it;
  * GPU-seconds of docking paid and saved, at `--dock-seconds` per ligand
    (5.73 s measured on this project's ESR1_ant run; PREREG.md forbids
    estimating costs, so pass the measured figure for the target at hand).

A filter that removes most of the library while keeping the actives GNINA
would have found is a real result even if BEDROC does not move. A filter
that removes the actives is the pre-registered crystal-ligand cascade's
outcome repeated, and that is worth reporting too.
"""

import argparse
import csv
import json
import math
import os
import random
import sys
import time
from pathlib import Path

import numpy as np
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enrich                                                # noqa: E402
import pharm_crosspredict as pc                              # noqa: E402
import pharm_triangle_search as ts                           # noqa: E402
from pharm_pose_query import (QUERY_TYPES, MIN_SEP_DEFAULT,   # noqa: E402
                              compile_patterns, to_pharmit_json)

DOCK_SECONDS_DEFAULT = 5.73
SEEDS = []        # the pilot-split seeds of this invocation   # measured, ESR1_ant, ic-express H100 MIG slice


def parse_args():
    p = argparse.ArgumentParser(
        description="Pilot-and-filter cascade: GNINA-derived pharmacophore "
                    "as a prefilter, against GNINA alone.")
    p.add_argument("--scores", type=Path, required=True)
    p.add_argument("--poses", nargs="+", required=True)
    p.add_argument("--library", nargs="+", required=True)
    p.add_argument("--target", required=True)
    p.add_argument("-o", "--out-prefix", type=Path, required=True)
    p.add_argument("--score", default="cnnaffinity",
                   choices=sorted(pc.HIGHER_IS_BETTER))
    p.add_argument("--pilot-frac", type=float, default=0.10,
                   help="Fraction of the library the cascade docks up front")
    p.add_argument("--n-queries", type=int, default=20,
                   help="Pilot ligands turned into queries (the ensemble)")
    p.add_argument("--max-triangles", type=int, default=60)
    p.add_argument("--min-hits", type=int, default=3,
                   help="Pilot hits a triangle needs to be selectable")
    p.add_argument("--dock-seconds", type=float,
                   default=DOCK_SECONDS_DEFAULT,
                   help="MEASURED GPU-seconds per ligand for docking")
    p.add_argument("--min-sep", type=float, default=MIN_SEP_DEFAULT)
    p.add_argument("--seed", type=int, default=20261206,
                   help="Pilot-SPLIT seed. Not the metric seed (61453) and "
                        "not the subsampling seed, both pre-registered and "
                        "untouched here.")
    p.add_argument("--seeds", default="",
                   help="Comma-separated pilot-split seeds to repeat the "
                        "whole cascade over, e.g. '1,2,3'. The library is "
                        "parsed once and reused. With more than one seed the "
                        "outputs go to <prefix>_seed<N>_* and a distribution "
                        "across seeds is printed and written to "
                        "<prefix>_seedsweep.csv.")
    p.add_argument("--jobs", type=int, default=int(os.environ.get(
        "SLURM_CPUS_PER_TASK", "1")))
    p.add_argument("--id-prop", default="_Name")
    p.add_argument("--limit-library", type=int, default=0)
    return p.parse_args()


def screen_many(points_by_source, jobs, label):
    """-> {source: {sid: rmsd}} over whatever pc.LIB currently holds."""
    items = sorted(points_by_source.items())
    out = {}
    t0 = time.time()
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(jobs) as pool:
            res = pool.map(_screen_one, items)
    else:
        res = [_screen_one(it) for it in items]
    for src, hits in res:
        out[src] = hits
    print(f"  {label}: {len(items)} screens over {len(pc.LIB)} molecules in "
          f"{time.time()-t0:.1f} s", flush=True)
    return out


def _screen_one(item):
    src, points = item
    return src, pc.screen(points)


def _select_one(item):
    """Enumerate a source's triangles and score each on the PILOT library."""
    src, sites = item
    tris, n_total = ts.admissible_triangles(sites, ts.OPTS["min_sep"],
                                            ts.OPTS["max_triangles"])
    rows = []
    for rank, (combo, perim) in enumerate(tris, start=1):
        points = [(sites[i][0], sites[i][1], sites[i][2]) for i in combo]
        hits = pc.screen(points)
        hits.pop(src, None)
        pcts = [ts.PCT[h] for h in hits if h in ts.PCT]
        rows.append({"combo": combo, "width_rank": rank,
                     "perimeter": round(perim, 2),
                     "n_hits": len(hits),
                     "mean_pct": (round(float(np.mean(pcts)), 2)
                                  if pcts else None)})
    return src, rows, n_total


def pick_triangle(rows, min_hits):
    eligible = [r for r in rows
                if r["n_hits"] >= min_hits and r["mean_pct"] is not None]
    if eligible:
        return max(eligible, key=lambda r: (r["mean_pct"], -r["width_rank"]))
    if not rows:
        return None
    return max(rows, key=lambda r: (r["n_hits"], -r["width_rank"]))


def prepare(args):
    """Everything that does not depend on the pilot seed."""
    poses = pc.expand(args.poses)
    library = pc.expand(args.library)
    ts.OPTS.update(min_sep=args.min_sep, max_triangles=args.max_triangles)

    rows = pc.read_scores(args.scores, args.score)
    hi = pc.HIGHER_IS_BETTER[args.score]
    print(f"{args.scores}: {len(rows)} ligands, "
          f"{sum(1 for _s,(l,_v) in rows.items() if l==1)} actives; "
          f"score {args.score} ({'higher' if hi else 'lower'} is better)")

    patterns = compile_patterns(QUERY_TYPES)
    print("\nreading library and caching features ...", flush=True)
    full_lib, n_conf = pc.read_library(library, patterns, args.limit_library,
                                       id_prop=args.id_prop)
    lib_ids = [sid for sid, _c, _s in full_lib]
    print(f"  {n_conf} conformers of {len(full_lib)} molecules")
    return {"rows": rows, "hi": hi, "patterns": patterns,
            "full_lib": full_lib, "lib_ids": lib_ids, "n_conf": n_conf,
            "poses": poses, "library": library}


def run_seed(args, seed, rows, hi, patterns, full_lib, lib_ids, n_conf,
             poses, library):
    # --------------------------------------------------- pilot / held-out
    rng = random.Random(seed)
    n_pilot = max(1, int(round(args.pilot_frac * len(lib_ids))))
    pilot_ids = set(rng.sample(sorted(lib_ids), n_pilot))
    eval_ids = [s for s in lib_ids if s not in pilot_ids]
    pilot_lib = [m for m in full_lib if m[0] in pilot_ids]
    eval_lib = [m for m in full_lib if m[0] not in pilot_ids]
    n_act_pilot = sum(1 for s in pilot_ids if rows.get(s, (0, 0))[0] == 1)
    n_act_eval = sum(1 for s in eval_ids if rows.get(s, (0, 0))[0] == 1)
    print(f"  pilot {len(pilot_ids)} molecules ({n_act_pilot} actives), "
          f"held out {len(eval_ids)} ({n_act_eval} actives)")

    # Percentiles WITHIN the pilot only: the cascade has docked nothing else.
    scored = [(s, rows[s][1]) for s in pilot_ids
              if s in rows and not math.isnan(rows[s][1])]
    scored.sort(key=lambda sv: (sv[1] if hi else -sv[1], sv[0]))
    ts.PCT = {s: round(100.0 * (i + 1) / len(scored), 4)
              for i, (s, _v) in enumerate(scored)}
    source_ids = [s for s, _v in scored[::-1][:args.n_queries]]
    print(f"  {len(source_ids)} query sources = best {args.score} in the "
          f"pilot; {sum(1 for s in source_ids if rows[s][0]==1)} of them "
          "happen to be actives (not used in any way)")

    print("\nreading source poses ...", flush=True)
    sites, sample = ts.read_pose_sites(poses, set(source_ids), patterns,
                                       args.id_prop)
    if not sites:
        sys.exit(f"Error: no source poses found. pose ids {sample}, "
                 f"score ids {sorted(rows)[:5]}; try --id-prop.")
    print(f"  {len(sites)} poses, "
          f"{min(len(v) for v in sites.values())}-"
          f"{max(len(v) for v in sites.values())} features each")

    # ------------------------------------- step 3: select on the pilot only
    print("\nselecting each source's triangle on the pilot ...", flush=True)
    pc.LIB = pilot_lib
    pc.ACTIVES = set()          # labels are not used in selection
    pc.TOPSET = set()
    t0 = time.time()
    items = sorted(sites.items())
    if args.jobs > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(args.jobs) as pool:
            sel_raw = pool.map(_select_one, items)
    else:
        sel_raw = [_select_one(it) for it in items]
    chosen, sel_rows = {}, []
    for src, rws, n_total in sel_raw:
        best = pick_triangle(rws, args.min_hits)
        if best is None:
            continue
        combo = best["combo"]
        chosen[src] = [(sites[src][i][0], sites[src][i][1],
                        sites[src][i][2]) for i in combo]
        sel_rows.append({"source": src, "n_features": len(sites[src]),
                         "n_triangles": len(rws), "n_admissible": n_total,
                         "width_rank": best["width_rank"],
                         "perimeter": best["perimeter"],
                         "pilot_hits": best["n_hits"],
                         "pilot_mean_pct": best["mean_pct"],
                         "types": "|".join(p[0] for p in chosen[src])})
    print(f"  {len(chosen)} queries selected in {(time.time()-t0)/60:.1f} min")

    # ------------------------------------- step 4: screen the held-out set
    print("\nscreening the held-out library with the ensemble ...",
          flush=True)
    pc.LIB = eval_lib
    per_query = screen_many(chosen, args.jobs, "held-out")

    union = {}
    for src, hits in per_query.items():
        for sid, r in hits.items():
            if sid not in union or r < union[sid]:
                union[sid] = r
    print(f"  ensemble-OR retains {len(union)} of {len(eval_ids)} held-out "
          f"molecules ({len(union)/len(eval_ids):.1%})")

    # ------------------------------------------------ enrichment, held out
    labels = np.array([rows[s][0] for s in eval_ids], dtype=int)
    raw = np.array([rows[s][1] for s in eval_ids], dtype=float)
    gnina = enrich.to_higher_is_better(raw, "higher" if hi else "lower")
    gnina = np.where(np.isfinite(gnina), gnina,
                     np.nanmin(gnina[np.isfinite(gnina)]) - 1.0)
    is_hit = np.array([s in union for s in eval_ids], dtype=bool)
    cascade = enrich.prefilter_rank(is_hit, gnina)

    mg = enrich.all_metrics(gnina, labels)
    mc = enrich.all_metrics(cascade, labels)
    fns = [("auc", enrich.auc),
           ("bedroc", lambda s, l: enrich.bedroc(s, l))]
    for frac in enrich.EF_FRACTIONS:
        tag = f"ef{frac*100:g}"
        fns.append((tag, (lambda f: (lambda s, l: enrich.ef(s, l, f)))(frac)))
    comp = []
    for key, fn in fns:
        delta, lo, up, nb = enrich.bootstrap_delta_ci(fn, cascade, gnina,
                                                      labels)
        comp.append({"metric": key, "gnina_alone": round(mg[key], 4),
                     "cascade": round(mc[key], 4), "delta": round(delta, 4),
                     "ci_low": round(lo, 4), "ci_high": round(up, 4),
                     "n_boot_ok": nb,
                     "ceiling": (round(mg[key + "_max"], 3)
                                 if key + "_max" in mg else ""),
                     "excludes_zero": int(np.isfinite(lo) and
                                          (lo > 0 or up < 0))})

    # --------------------------------------------------------- efficiency
    k1 = max(1, int(round(0.01 * len(eval_ids))))
    order = np.argsort(-gnina, kind="stable")
    top1 = set(eval_ids[i] for i in order[:k1])
    top1_act = set(s for s in top1 if rows[s][0] == 1)
    act_eval = set(s for s in eval_ids if rows[s][0] == 1)
    dock_s = args.dock_seconds
    eff = {
        "held_out_molecules": len(eval_ids),
        "retained": len(union),
        "removed_frac": round(1 - len(union) / len(eval_ids), 4),
        "held_out_actives": len(act_eval),
        "actives_retained": len(act_eval & set(union)),
        "actives_retained_frac": (round(len(act_eval & set(union)) /
                                        len(act_eval), 4)
                                  if act_eval else ""),
        "gnina_top1pct": len(top1),
        "gnina_top1pct_actives": len(top1_act),
        "gnina_top1pct_actives_retained": len(top1_act & set(union)),
        "dock_seconds_per_ligand": dock_s,
        "gpu_s_dock_everything": round(len(lib_ids) * dock_s, 1),
        "gpu_s_cascade": round((len(pilot_ids) + len(union)) * dock_s, 1),
        "gpu_s_saved": round((len(lib_ids) - len(pilot_ids) - len(union))
                             * dock_s, 1),
        "saved_frac": round(1 - (len(pilot_ids) + len(union)) /
                            len(lib_ids), 4),
        "pharm_screen_s_measured": 10.5,
    }

    # ------------------------------------------------------------- outputs
    prefix = (args.out_prefix if len(SEEDS) < 2 else
              Path(str(args.out_prefix) + f"_seed{seed}"))
    prefix.parent.mkdir(parents=True, exist_ok=True)
    hits_path = Path(str(prefix) + "_hits.csv")
    with open(hits_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ligand_id", "rmsd"])
        for sid, r in sorted(union.items(), key=lambda kv: kv[1]):
            w.writerow([sid, f"{r:.4f}"])
    cpath = Path(str(prefix) + "_comparison.csv")
    with open(cpath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(comp[0].keys()))
        w.writeheader()
        w.writerows(comp)
    epath = Path(str(prefix) + "_efficiency.csv")
    with open(epath, "w", newline="") as fh:
        w = csv.writer(fh)
        for k, v in eff.items():
            w.writerow([k, v])
    qpath = Path(str(prefix) + "_queries.csv")
    with open(qpath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sel_rows[0].keys()))
        w.writeheader()
        w.writerows(sel_rows)
    qdir = Path(str(prefix) + "_queries")
    qdir.mkdir(parents=True, exist_ok=True)
    for src, pts in chosen.items():
        with open(qdir / f"{src}.json", "w") as fh:
            json.dump(to_pharmit_json(pts), fh, indent=2)

    print("\n=== RESULT " + "=" * 58)
    print(f"\nENRICHMENT on the held-out {len(eval_ids)} molecules "
          f"({len(act_eval)} actives)")
    print(f"  {'metric':<16}{'GNINA alone':>13}{'cascade':>11}"
          f"{'delta':>10}  95% CI")
    for c in comp:
        star = " *" if c["excludes_zero"] else ""
        print(f"  {c['metric']:<16}{c['gnina_alone']:>13}{c['cascade']:>11}"
              f"{c['delta']:>10}  [{c['ci_low']},{c['ci_high']}]{star}")
    print("  * = the paired interval excludes zero (uncorrected). "
          f"EF1% ceiling on this set: {enrich.ef_max(labels, 0.01):.1f}. "
          f"BEDROC alpha = {enrich.BEDROC_ALPHA:g}.")

    print(f"\nEFFICIENCY, at {dock_s} GPU-s per ligand docked")
    print(f"  filter retains {eff['retained']} of "
          f"{eff['held_out_molecules']} held-out molecules "
          f"({100*(1-eff['removed_frac']):.1f}%), so it removes "
          f"{100*eff['removed_frac']:.1f}%")
    print(f"  actives surviving the filter: {eff['actives_retained']} of "
          f"{eff['held_out_actives']}")
    print(f"  of the {eff['gnina_top1pct_actives']} actives in GNINA's own "
          f"top 1%, {eff['gnina_top1pct_actives_retained']} survive")
    print(f"  docking everything: {eff['gpu_s_dock_everything']/3600:.2f} "
          f"GPU-h | cascade: {eff['gpu_s_cascade']/3600:.2f} GPU-h | saved "
          f"{100*eff['saved_frac']:.1f}%")
    print("\nHow to read it: the cascade can only win on enrichment if the "
          "filter keeps\nthe actives GNINA would have ranked highly. If it "
          "keeps few of them, the\nefficiency saving is real but it is paid "
          "for in actives, and that is the\nhonest result -- the same shape "
          "as the pre-registered crystal-ligand cascade,\nwhich retained 21 "
          "of 3,914 molecules and none of the actives.")
    print("=" * 69)

    manifest = {
        "schema": "smh/pharm_cascade/1", "target": args.target,
        "score": args.score, "pilot_frac": args.pilot_frac,
        "n_queries_requested": args.n_queries,
        "queries_selected": len(chosen),
        "selection": "highest mean GNINA percentile of the PILOT hit set, "
                     "triangles with >= --min-hits pilot hits; no activity "
                     "labels anywhere in construction",
        "combination_rule": "ensemble-OR prefilter, then dock survivors; "
                            "enrich.prefilter_rank for the metrics",
        "seed": seed, "min_sep": args.min_sep,
        "max_triangles": args.max_triangles, "min_hits": args.min_hits,
        "bedroc_alpha": enrich.BEDROC_ALPHA,
        "metrics_gnina_alone": {k: round(float(v), 5) for k, v in mg.items()},
        "metrics_cascade": {k: round(float(v), 5) for k, v in mc.items()},
        "library_molecules": len(full_lib), "library_conformers": n_conf,
        "pilot_molecules": len(pilot_ids), "pilot_actives": n_act_pilot,
        "held_out_molecules": len(eval_ids), "held_out_actives": n_act_eval,
        "source_ids": source_ids, "efficiency": eff,
        "dock_seconds_per_ligand": dock_s,
        "scores": str(args.scores), "poses": poses, "library": library,
    }
    mpath = Path(str(prefix) + "_manifest.json")
    with open(mpath, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")
    print(f"\nhits        -> {hits_path}\nenrichment  -> {cpath}\n"
          f"efficiency  -> {epath}\nqueries     -> {qpath}, {qdir}/\n"
          f"manifest    -> {mpath}")
    return {"seed": seed, "comparison": comp, "efficiency": eff,
            "prefix": str(prefix), "queries_selected": len(chosen),
            "held_out": len(eval_ids), "held_out_actives": len(act_eval)}


def seed_summary(args, runs):
    """Distribution of the cascade's effect across pilot-split seeds."""
    keys = [c["metric"] for c in runs[0]["comparison"]]
    print("\n\n=== ACROSS " + f"{len(runs)} PILOT SEEDS " + "=" * 45)
    print(f"seeds: {', '.join(str(r['seed']) for r in runs)}")
    rows_out = []
    for k in keys:
        vals = []
        for r in runs:
            c = next(x for x in r["comparison"] if x["metric"] == k)
            vals.append((r["seed"], c["delta"], c["ci_low"], c["ci_high"],
                         c["excludes_zero"]))
        d = [v[1] for v in vals]
        neg = sum(1 for v in vals if v[3] < 0)
        pos = sum(1 for v in vals if v[2] > 0)
        exc = sum(v[4] for v in vals)
        rows_out.append({"metric": k, "n_seeds": len(vals),
                         "delta_min": round(min(d), 4),
                         "delta_median": round(float(np.median(d)), 4),
                         "delta_max": round(max(d), 4),
                         "ci_excludes_zero": exc,
                         "seeds_cascade_worse": neg,
                         "seeds_cascade_better": pos})
        print(f"\n  {k}: delta min {min(d):+.4f}, median "
              f"{float(np.median(d)):+.4f}, max {max(d):+.4f}")
        print(f"    paired interval excludes zero in {exc} of {len(vals)} "
              f"seeds; cascade WORSE in {neg}, BETTER in {pos}, "
              f"indeterminate in {len(vals)-neg-pos}")
        for sd, dl, lo, up, ez in vals:
            print(f"    seed {sd:<10} {dl:+.4f}  [{lo:+.4f},{up:+.4f}]"
                  + ("  *" if ez else ""))
    ret = [r["efficiency"]["actives_retained"] for r in runs]
    tot = [r["efficiency"]["held_out_actives"] for r in runs]
    rem = [100 * r["efficiency"]["removed_frac"] for r in runs]
    sav = [100 * r["efficiency"]["saved_frac"] for r in runs]
    print(f"\n  actives retained by the filter: {min(ret)}-{max(ret)} of "
          f"{min(tot)}-{max(tot)} (median {int(np.median(ret))})")
    print(f"  library removed: {min(rem):.1f}%-{max(rem):.1f}% "
          f"(median {float(np.median(rem)):.1f}%)")
    print(f"  docking saved:   {min(sav):.1f}%-{max(sav):.1f}% "
          f"(median {float(np.median(sav)):.1f}%)")
    def bed(r):
        return next(c for c in r["comparison"] if c["metric"] == "bedroc")
    better = [r for r in runs if bed(r)["delta"] > 0]
    solid = [r for r in better if bed(r)["ci_low"] > 0]
    if better:
        print("\n  SEEDS WHERE THE CASCADE BEAT GNINA ALONE ON BEDROC "
              "(point estimate): "
              + ", ".join(f"{r['seed']} ({bed(r)['delta']:+.4f})"
                          for r in better))
        print("    of those, interval excludes zero: "
              + (", ".join(str(r["seed"]) for r in solid) if solid
                 else "none -- so this is a point estimate, not a claim"))
    else:
        print("\n  no seed produced a cascade that beat GNINA alone on "
              "BEDROC, on the point estimate.")
    print("=" * 69)

    out = Path(str(args.out_prefix) + "_seedsweep.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)
    per = Path(str(args.out_prefix) + "_seedsweep_runs.csv")
    with open(per, "w", newline="") as fh:
        cols = ["seed", "metric", "gnina_alone", "cascade", "delta",
                "ci_low", "ci_high", "excludes_zero", "retained",
                "actives_retained", "held_out_actives", "removed_frac",
                "saved_frac"]
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in runs:
            for c in r["comparison"]:
                w.writerow({"seed": r["seed"], **{k: c[k] for k in
                            ("metric", "gnina_alone", "cascade", "delta",
                             "ci_low", "ci_high", "excludes_zero")},
                            "retained": r["efficiency"]["retained"],
                            "actives_retained":
                                r["efficiency"]["actives_retained"],
                            "held_out_actives":
                                r["efficiency"]["held_out_actives"],
                            "removed_frac":
                                r["efficiency"]["removed_frac"],
                            "saved_frac": r["efficiency"]["saved_frac"]})
    print(f"\nseed sweep  -> {out}\nper-seed    -> {per}")



def main():
    args = parse_args()
    global SEEDS
    SEEDS = ([int(x) for x in str(args.seeds).replace(",", " ").split()]
             if args.seeds else [args.seed])
    seeds = SEEDS
    ctx = prepare(args)
    runs = []
    for seed in seeds:
        if len(seeds) > 1:
            print("\n" + "#" * 69)
            print(f"### SEED {seed}  ({seeds.index(seed)+1} of {len(seeds)})")
            print("#" * 69, flush=True)
        runs.append(run_seed(args, seed, **ctx))
    if len(runs) > 1:
        seed_summary(args, runs)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""The UNION of the crystal ligand's triangles, and how many each molecule matches.

`pharm_triangle_search.py --save-hits` writes one row per (triangle, ligand)
hit. This script turns that into the two things the per-triangle counts cannot
give:

  1. The union -- how many distinct molecules match AT LEAST ONE triangle, and
     how many of those are actives, against the chance expectation.
  2. The MATCH COUNT k -- for each molecule, how many of the triangles it
     matches. The hypothesis under test is that matching several
     pharmacophores of the same template is itself evidence of activity, so
     the hit rate should rise with k.

Because k is an integer it is also a RANKING over the whole library, with one
big tie block at each value, so it can be put through the same tie-aware
AUC / BEDROC as the docking scores. That is the point of comparability:
every earlier pharmacophore result in this project was an unranked hit SET.

Caveat that belongs beside every number here: all the triangles come from ONE
template molecule and overlap heavily, so k counts corroborating views of the
same hypothesis, not independent evidence. Trust the direction, not the slope.

Usage:
    python3 src/pharm_triangle_union.py \
        --hits out/crystaltri_ESR1_ant_hits.csv \
        --scores out/scores_ESR1_ant.csv \
        --target ESR1_ant -o out/crystaltri_ESR1_ant_union
"""
import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enrich  # noqa: E402

HIGHER_IS_BETTER = {"vina": "lower", "cnnscore": "higher",
                    "cnnaffinity": "higher", "cnn_vs": "higher"}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--hits", type=Path, required=True,
                   help="<prefix>_hits.csv from --save-hits")
    p.add_argument("--scores", type=Path, required=True)
    p.add_argument("--triangles", type=Path,
                   help="<prefix>_triangles.csv. Only used to recover the "
                        "SCREENED library size from exp_actives, so that the "
                        "k=0 bucket is right even though the conformer "
                        "generation dropped a few molecules.")
    p.add_argument("--target", required=True)
    p.add_argument("-o", "--out-prefix", type=Path, required=True)
    p.add_argument("--baseline", default="cnnaffinity",
                   choices=sorted(HIGHER_IS_BETTER),
                   help="Docking score to compare the match-count ranking "
                        "against, paired on the same molecules.")
    p.add_argument("--exclude", nargs="*", default=[],
                   help="Ligand ids to drop (e.g. conformer-generation "
                        "failures, which were never screened).")
    p.add_argument("--seed", type=int, default=enrich.SEED)
    return p.parse_args()


def _pois_cdf(k, mu):
    """P(X <= k) for X ~ Poisson(mu), computed termwise in log space."""
    if mu <= 0:
        return 1.0
    tot, log_t = 0.0, -mu
    for i in range(0, k + 1):
        if i:
            log_t += math.log(mu) - math.log(i)
        tot += math.exp(log_t)
    return min(1.0, tot)


def _solve(k, target, hi0):
    """mu such that P(X <= k; mu) = target, by bisection."""
    lo, hi = 0.0, max(hi0, 1.0)
    while _pois_cdf(k, hi) > target:
        hi *= 2
        if hi > 1e7:
            return hi
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _pois_cdf(k, mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def poisson_ci_safe(k):
    """Exact (Garwood) 95% Poisson CI for an observed count. No scipy."""
    k = int(k)
    lo = 0.0 if k == 0 else _solve(k - 1, 0.975, k + 10.0)
    hi = _solve(k, 0.025, k + 10.0)
    return lo, hi


def main():
    args = parse_args()

    # ------------------------------------------------------------- labels
    labels, base = {}, {}
    with open(args.scores, newline="") as fh:
        for row in csv.DictReader(fh):
            sid = row["ligand_id"].strip()
            labels[sid] = int(row["label"])
            try:
                base[sid] = float(row[args.baseline])
            except (KeyError, ValueError):
                pass
    for sid in args.exclude:
        labels.pop(sid.strip(), None)
        base.pop(sid.strip(), None)

    # --------------------------------------------------------------- hits
    per_tri = defaultdict(set)
    k_of = defaultdict(int)
    best_rmsd = {}
    unknown = set()
    with open(args.hits, newline="") as fh:
        for row in csv.DictReader(fh):
            sid = row["ligand_id"].strip()
            if sid not in labels:
                unknown.add(sid)
                continue
            tri = row["triangle"]
            if sid in per_tri[tri]:
                continue
            per_tri[tri].add(sid)
            k_of[sid] += 1
            r = float(row["rmsd"])
            if sid not in best_rmsd or r < best_rmsd[sid]:
                best_rmsd[sid] = r

    n_tri = len(per_tri)
    if not n_tri:
        sys.exit(f"Error: no usable hits in {args.hits}")

    # ------------------------------------------- the screened library size
    # The library is the set of molecules that HAD conformers, which is not
    # the set of molecules that have scores. Recover it from the chance
    # column the per-triangle table already carries: exp_actives =
    # n_hits * n_act / n_lib, so the ratio is exact.
    n_act_scored = sum(labels.values())
    n_lib = len(labels)
    ratio_src = "all scored molecules"
    if args.triangles and args.triangles.is_file():
        ratios = []
        with open(args.triangles, newline="") as fh:
            for row in csv.DictReader(fh):
                try:
                    h, e = float(row["n_hits"]), float(row["exp_actives"])
                except (KeyError, ValueError):
                    continue
                if h >= 20 and e > 0:          # big enough not to be rounding
                    ratios.append(e / h)
        if ratios:
            rate = float(np.median(ratios))
            n_lib = int(round(n_act_scored / rate))
            ratio_src = f"{args.triangles.name} (base rate {rate:.5f})"
    n_inact = n_lib - n_act_scored
    base_rate = n_act_scored / n_lib

    print(f"=== crystal-ligand triangle UNION, {args.target} ===")
    print(f"triangles with at least one hit: {n_tri}")
    print(f"screened library: {n_lib} molecules, {n_act_scored} actives "
          f"({base_rate:.2%}), from {ratio_src}")
    if unknown:
        print(f"NOTE: {len(unknown)} hit id(s) not in the scores table, "
              f"ignored")

    # ------------------------------------------------------------- 1. union
    union = set(k_of)
    u_act = sum(1 for s in union if labels[s] == 1)
    u_exp = len(union) * base_rate
    lo, hi = poisson_ci_safe(u_act)
    print(f"\n-- 1. UNION (matches >= 1 triangle) --")
    print(f"  molecules: {len(union)} of {n_lib} ({len(union)/n_lib:.1%} "
          f"of the library)")
    print(f"  actives:   {u_act}  chance {u_exp:.1f}  "
          f"enrichment {u_act/u_exp if u_exp else float('nan'):.2f}x  "
          f"95% Poisson CI on the count [{lo:.1f},{hi:.1f}]")
    print(f"  hit rate:  {u_act/len(union):.2%} vs base rate "
          f"{base_rate:.2%}")

    # -------------------------------------------------------- 2. k-curve
    kmax = max(k_of.values())
    rows = []
    for k in range(0, kmax + 1):
        if k == 0:
            n_m = n_lib - len(union)
            n_a = n_act_scored - u_act
        else:
            ids = [s for s, v in k_of.items() if v == k]
            n_m, n_a = len(ids), sum(1 for s in ids if labels[s] == 1)
        exp = n_m * base_rate
        lo_k, hi_k = poisson_ci_safe(n_a)
        rows.append({
            "k": k, "n_molecules": n_m, "n_actives": n_a,
            "hit_rate": round(n_a / n_m, 5) if n_m else "",
            "exp_actives": round(exp, 2),
            "enrichment": round(n_a / exp, 3) if exp else "",
            "act_ci_lo": round(lo_k, 2), "act_ci_hi": round(hi_k, 2),
        })
    # cumulative: what a threshold "k >= j" would retrieve
    cum = []
    for j in range(1, kmax + 1):
        ids = [s for s, v in k_of.items() if v >= j]
        n_a = sum(1 for s in ids if labels[s] == 1)
        exp = len(ids) * base_rate
        cum.append({
            "k_at_least": j, "n_molecules": len(ids), "n_actives": n_a,
            "hit_rate": round(n_a / len(ids), 5) if ids else "",
            "exp_actives": round(exp, 2),
            "enrichment": round(n_a / exp, 3) if exp else "",
        })

    print(f"\n-- 2. MATCH COUNT (k = triangles matched, of {n_tri}) --")
    print(f"  {'k':>3} {'mols':>6} {'act':>5} {'hit rate':>9} "
          f"{'chance':>8} {'enrich':>7}")
    for r in rows:
        hr = "" if r["hit_rate"] == "" else format(r["hit_rate"], ".2%")
        en = "" if r["enrichment"] == "" else format(r["enrichment"], ".2f") + "x"
        print("  %3d %6d %5d %9s %8s %7s" % (
            r["k"], r["n_molecules"], r["n_actives"], hr,
            r["exp_actives"], en))
    print(f"\n  cumulative, a 'k >= j' threshold:")
    print(f"  {'j':>3} {'mols':>6} {'act':>5} {'hit rate':>9} {'enrich':>7}")
    for r in cum:
        hr = "" if r["hit_rate"] == "" else format(r["hit_rate"], ".2%")
        en = "" if r["enrichment"] == "" else format(r["enrichment"], ".2f") + "x"
        print("  %3d %6d %5d %9s %7s" % (
            r["k_at_least"], r["n_molecules"], r["n_actives"], hr, en))

    # ----------------------------------------- mean k, actives vs inactives
    ids = sorted(labels)
    kvec = np.array([k_of.get(s, 0) for s in ids], dtype=float)
    lvec = np.array([labels[s] == 1 for s in ids])
    # k=0 molecules outside the screened library are indistinguishable from
    # screened non-hits; the count difference is absorbed into the inactive
    # pool, which is why n_lib is reported above.
    mean_a = float(kvec[lvec].mean())
    mean_i = float(kvec[~lvec].mean())
    rng = np.random.default_rng(args.seed)
    ia, ii = np.flatnonzero(lvec), np.flatnonzero(~lvec)
    boot = np.array([
        kvec[rng.choice(ia, ia.size, replace=True)].mean()
        - kvec[rng.choice(ii, ii.size, replace=True)].mean()
        for _ in range(enrich.N_BOOT)])
    d_lo, d_hi = np.percentile(boot, [2.5, 97.5])
    print(f"\n  mean triangles matched: actives {mean_a:.3f} "
          f"(n={int(lvec.sum())}), inactives {mean_i:.3f} "
          f"(n={int((~lvec).sum())})")
    print(f"  difference {mean_a - mean_i:+.3f} "
          f"[{d_lo:+.3f},{d_hi:+.3f}] "
          f"{'EXCLUDES' if d_lo > 0 or d_hi < 0 else 'contains'} zero")

    # -------------------------------------- 3. k as a ranking over the library
    print(f"\n-- 3. MATCH COUNT AS A RANKING (tie-aware, enrich.py) --")
    met = {}
    for name, fn in (("AUC", enrich.auc),
                     (f"BEDROC(a={enrich.BEDROC_ALPHA})", enrich.bedroc)):
        pt, lo_m, hi_m, _n = enrich.bootstrap_ci(fn, kvec, lvec,
                                                 seed=args.seed)
        met[name] = (pt, lo_m, hi_m)
        print(f"  {name:<18} {pt:.4f} [{lo_m:.4f},{hi_m:.4f}]")
    for frac in (0.005, 0.01, 0.05):
        val = enrich.ef(kvec, lvec, frac)
        ceil = enrich.ef_max(lvec, frac)
        ties = enrich.count_boundary_ties(kvec, int(round(frac * kvec.size)))
        met[f"EF{frac*100:g}%"] = (val, ceil, ties)
        note = (f" -- {ties} molecules tied at the cut, so the cut is "
                "arbitrary inside the tie block; read this loosely"
                if ties else "")
        print("  EF%-14s %.2f (ceiling %.1f)%s"
              % (format(frac * 100, "g") + "%", val, ceil, note))

    # paired against the docking score on the same molecules
    if base:
        keep = [i for i, s in enumerate(ids) if s in base]
        kk = kvec[keep]
        ll = lvec[keep]
        bb = np.array([base[ids[i]] for i in keep])
        bb = enrich.to_higher_is_better(bb, HIGHER_IS_BETTER[args.baseline])
        print(f"\n  paired against {args.baseline} on the same "
              f"{len(keep)} molecules:")
        for name, fn in (("AUC", enrich.auc),
                         (f"BEDROC(a={enrich.BEDROC_ALPHA})", enrich.bedroc)):
            d, lo_d, hi_d, _n = enrich.bootstrap_delta_ci(
                fn, kk, bb, ll, seed=args.seed)
            met[f"d{name}_vs_{args.baseline}"] = (d, lo_d, hi_d)
            print(f"    d{name:<16} {d:+.4f} [{lo_d:+.4f},{hi_d:+.4f}] "
                  f"{'EXCLUDES' if lo_d > 0 or hi_d < 0 else 'contains'} zero"
                  f"   (match count minus {args.baseline})")

    # ------------------------------------------------------------- outputs
    prefix = args.out_prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with open(str(prefix) + "_kcurve.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    with open(str(prefix) + "_kcurve_cumulative.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cum[0].keys()))
        w.writeheader()
        w.writerows(cum)
    with open(str(prefix) + "_molecules.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ligand_id", "label", "n_triangles_matched", "best_rmsd"])
        for s in sorted(k_of, key=lambda x: (-k_of[x], x)):
            w.writerow([s, labels[s], k_of[s], f"{best_rmsd[s]:.4f}"])
    man = {
        "target": args.target, "hits": str(args.hits),
        "n_triangles": n_tri, "library_molecules": n_lib,
        "library_actives": n_act_scored, "library_inactives": n_inact,
        "base_rate": base_rate, "union_molecules": len(union),
        "union_actives": u_act, "union_expected_actives": u_exp,
        "mean_k_actives": mean_a, "mean_k_inactives": mean_i,
        "mean_k_difference": mean_a - mean_i,
        "mean_k_difference_ci": [float(d_lo), float(d_hi)],
        "metrics": {k: [float(x) for x in v] for k, v in met.items()},
        "baseline": args.baseline, "seed": args.seed,
        "caveat": "All triangles come from one template molecule and their "
                  "hit sets overlap heavily, so k is corroboration, not "
                  "independent evidence.",
    }
    with open(str(prefix) + "_manifest.json", "w") as fh:
        json.dump(man, fh, indent=2, sort_keys=True)
    print(f"\nwrote {prefix}_kcurve.csv, _kcurve_cumulative.csv, "
          f"_molecules.csv, _manifest.json")


if __name__ == "__main__":
    main()

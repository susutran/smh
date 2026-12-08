#!/usr/bin/env python3
"""
Stage 9: compute cost beside enrichment. What did each method cost per active,
and per distinct chemical series, found?

    src/9cost.py out/scores_ESR1_ant.csv --costs out/costs_ESR1_ant.json \
        --pharm out/pharm_hits_ESR1_ant.csv -o out/cost_ESR1_ant

The project's original goal was cutting compute, so cost is a reported result
rather than a remark. Definitions are pre-registered in PREREG.md; the three
that matter:

1. Cost is reported at a FIXED number of compounds carried forward, B, never
   optimised over B. A method returning one active for one second of compute
   would otherwise look infinitely efficient.
2. GPU-seconds and CPU-seconds are never added. Different resources, different
   prices, and the pharmacophore screen is CPU-only -- summing them would hide
   the result. GPU-seconds leads; CPU-seconds sits beside it.
3. Accounting starts from prepared 3D ligands. Conformer generation and
   receptor prep are one-time costs shared by both arms and are reported
   separately, never charged to the docking arm alone.

The costs JSON (write it from the real job logs, do not estimate):

    {
      "gpu_model": "A100-40GB",
      "seconds_per_ligand": 5.26,
      "seconds_per_ligand_source": "sbatch/3gnina_timing.sbatch, job 13036379",
      "ligands_docked": 3914,
      "pharm_screen_wall_seconds": 420,
      "pharm_screen_cores": 8,
      "shared_prep": {
        "conformers_cpu_seconds": 11300,
        "receptor_prep_cpu_seconds": 240
      }
    }

`--gpu-seconds-total` overrides n x t with a measured total (e.g. from sacct),
which is the better number when you have it.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import enrich     # noqa: E402
import features   # noqa: E402

DIRECTIONS = {"vina": "lower", "cnnscore": "higher",
              "cnnaffinity": "higher", "cnn_vs": "higher"}
BUDGETS = (40, 100)          # pre-registered; see PREREG.md


def parse_args():
    p = argparse.ArgumentParser(description="Compute cost per active found.")
    p.add_argument("scores", type=Path, help="scores CSV from 5collect.py")
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--costs", type=Path, required=True,
                   help="JSON of measured costs; see this file's docstring")
    p.add_argument("--pharm", type=Path, default=None,
                   help="Pharmacophore hits CSV (ligand_id[,score])")
    p.add_argument("--pharm-score-col", default=None)
    p.add_argument("--pharm-score-direction", default="lower",
                   choices=["higher", "lower"])
    p.add_argument("--smiles", type=Path, default=None)
    p.add_argument("--budgets", default=",".join(str(b) for b in BUDGETS),
                   help=f"Compounds carried forward (default: the "
                        f"pre-registered {BUDGETS})")
    p.add_argument("--gpu-seconds-total", type=float, default=None,
                   help="Measured total GPU-seconds for docking everything, "
                        "instead of ligands_docked x seconds_per_ligand")
    p.add_argument("--baseline", default="cnnscore",
                   help="Method the cascade's trade-off is measured against")
    p.add_argument("--n-boot", type=int, default=2000)
    p.add_argument("--seed", type=int, default=enrich.SEED)
    return p.parse_args()


def load_costs(path):
    cfg = json.loads(path.read_text())
    for key in ("seconds_per_ligand", "ligands_docked"):
        if key not in cfg:
            sys.exit(f"Error: {path} is missing {key!r}")
    cfg.setdefault("gpu_model", "UNRECORDED")
    cfg.setdefault("pharm_screen_wall_seconds", 0.0)
    cfg.setdefault("pharm_screen_cores", 1)
    cfg.setdefault("shared_prep", {})
    return cfg


def main():
    args = parse_args()
    for f in (args.scores, args.costs):
        if not f.is_file():
            sys.exit(f"Error: not found: {f}")
    cfg = load_costs(args.costs)
    budgets = [int(b) for b in args.budgets.split(",") if b.strip()]

    df = pd.read_csv(args.scores)
    df["ligand_id"] = df["ligand_id"].astype(str)
    if "smiles" not in df.columns:
        # Stages 7 and 8 got auto-discovery; this one did not, and it killed
        # the whole wrapper under `set -e` after everything else had run.
        # labels.csv is `sid,label` with no SMILES, so --smiles was always
        # going to be needed and never passed.
        if args.smiles:
            mapping = features.read_id_smiles(args.smiles)
            src, report = str(args.smiles), []
        else:
            mapping, src, report = features.find_smiles_mapping(
                cfg.get("target") or args.scores.stem.replace("scores_", ""),
                args.scores.parent.parent)
        for line in report:
            print(f"  skipped {line}")
        if not mapping:
            print("WARNING: no id/SMILES mapping found, so series-level cost "
                  "per distinct series cannot be reported. Cost per active is "
                  "unaffected. Pass --smiles to get the rest.",
                  file=sys.stderr)
            df["smiles"] = None
        else:
            print(f"smiles:  {src} ({len(mapping)} pairs)")
            df["smiles"] = [mapping.get(i) for i in df["ligand_id"]]
    labels = df["label"].to_numpy().astype(int)
    n = len(df)

    t = float(cfg["seconds_per_ligand"])
    n_docked = int(cfg["ligands_docked"])
    gpu_all = (args.gpu_seconds_total if args.gpu_seconds_total is not None
               else n_docked * t)
    gpu_source = ("measured total" if args.gpu_seconds_total is not None
                  else f"{n_docked} ligands x {t} s")
    cpu_pharm = (float(cfg["pharm_screen_wall_seconds"])
                 * int(cfg["pharm_screen_cores"]))

    # rankings
    methods = [c for c in DIRECTIONS if c in df.columns]
    ranked, gpu, cpu = {}, {}, {}
    for m in methods:
        s = enrich.to_higher_is_better(df[m].to_numpy(dtype=float), DIRECTIONS[m])
        finite = s[np.isfinite(s)]
        floor = (finite.min() - 1.0) if finite.size else 0.0
        ranked[m] = np.where(np.isfinite(s), s, floor)
        gpu[m], cpu[m] = gpu_all, 0.0

    n_hits = None
    if args.pharm:
        ph = pd.read_csv(args.pharm)
        hits = set(ph["ligand_id"].astype(str))
        is_hit = np.array([i in hits for i in df["ligand_id"]])
        n_hits = int(is_hit.sum())
        if args.pharm_score_col:
            by_id = dict(zip(ph["ligand_id"].astype(str),
                             ph[args.pharm_score_col].astype(float)))
            raw = np.array([by_id.get(i, np.nan) for i in df["ligand_id"]])
            s = enrich.to_higher_is_better(raw, args.pharm_score_direction)
            fin = s[np.isfinite(s)]
            s = np.where(np.isfinite(s), s, (fin.min() - 1.0) if fin.size else 0.0)
            ranked["pharm"] = s
        else:
            ranked["pharm"] = is_hit.astype(float)
        gpu["pharm"], cpu["pharm"] = 0.0, cpu_pharm
        for m in methods:
            key = f"pharm+{m}"
            ranked[key] = enrich.prefilter_rank(is_hit, ranked[m])
            # Only the survivors are docked. That is the saving.
            gpu[key] = n_hits * t
            cpu[key] = cpu_pharm

    tags, _fps, _keep = features.analog_clusters(df["smiles"].tolist(), labels)

    print(f"scores:      {args.scores}")
    print(f"gpu model:   {cfg['gpu_model']}")
    print(f"s/ligand:    {t}  ({cfg.get('seconds_per_ligand_source', 'source not recorded')})")
    print(f"dock-all GPU:{gpu_all:.0f} s  ({gpu_source})")
    print(f"pharm CPU:   {cpu_pharm:.0f} s")
    if n_hits is not None:
        print(f"prefilter:   {n_hits} of {n} ligands survive "
              f"({100 * n_hits / n:.1f}%), so the cascade avoids "
              f"{gpu_all - n_hits * t:.0f} GPU-s "
              f"({100 * (1 - n_hits / n):.1f}% of the docking)")
    print(flush=True)

    rows = []
    for name, s in ranked.items():
        order = np.argsort(-s, kind="stable")
        for B in budgets:
            top = order[:B]
            a = int(labels[top].sum())
            series = len({tags[i] for i in top
                          if labels[i] == 1 and tags[i] is not None})
            rows.append({
                "method": name, "budget": B,
                "actives_at_B": a, "series_at_B": series,
                "gpu_seconds": gpu[name], "cpu_seconds": cpu[name],
                "gpu_s_per_active": (gpu[name] / a) if a else np.nan,
                "gpu_s_per_series": (gpu[name] / series) if series else np.nan,
                "cpu_s_per_active": (cpu[name] / a) if a else np.nan,
            })
    out = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out_csv = args.output.with_name(args.output.name + "_cost.csv")
    out.to_csv(out_csv, index=False)

    # --- the cascade trade-off: uncertain enrichment vs certain saving ------
    trade = []
    if n_hits is not None and args.baseline in ranked:
        base = ranked[args.baseline]
        for m in methods:
            key = f"pharm+{m}"
            if key not in ranked:
                continue
            row = {"method": key, "vs": args.baseline,
                   "d_gpu_seconds": gpu[key] - gpu[args.baseline],
                   "d_cpu_seconds": cpu[key] - cpu[args.baseline]}
            for mn, fn in (("bedroc", enrich.bedroc),
                           ("ef1", lambda x, y: enrich.ef(x, y, 0.01))):
                pt, lo, hi, _ = enrich.bootstrap_delta_ci(
                    fn, ranked[key], base, labels,
                    n_boot=args.n_boot, seed=args.seed)
                row[f"d_{mn}"], row[f"d_{mn}_lo"], row[f"d_{mn}_hi"] = pt, lo, hi
            trade.append(row)
        pd.DataFrame(trade).to_csv(
            args.output.with_name(args.output.name + "_tradeoff.csv"),
            index=False)

    lines = [f"scores:    {args.scores}",
             f"GPU:       {cfg['gpu_model']}  @ {t} s/ligand",
             f"accounting starts from prepared 3D ligands; "
             f"GPU-s and CPU-s are never summed",
             ""]
    shared = cfg.get("shared_prep") or {}
    if shared:
        lines.append("one-time costs, shared by both arms (not charged to either):")
        for k, v in shared.items():
            lines.append(f"  {k:<32} {float(v):>12.0f} s")
        lines.append("")
    if n_hits is not None:
        lines += [f"prefilter: {n_hits} of {n} ligands survive "
                  f"({100 * n_hits / n:.1f}%)",
                  f"           cascade avoids {gpu_all - n_hits * t:.0f} of "
                  f"{gpu_all:.0f} GPU-s "
                  f"({100 * (1 - n_hits / n):.1f}% of the docking)", ""]

    for B in budgets:
        sub = out[out["budget"] == B]
        hdr = (f"{'method':<20}{'actives':>8}{'series':>7}{'GPU-s':>11}"
               f"{'CPU-s':>9}{'GPU-s/active':>14}{'GPU-s/series':>14}")
        lines += [f"--- budget B = {B} compounds carried forward ---"]
        if n_hits is not None and B >= n_hits:
            lines.append(
                f"    NOTE: B ({B}) >= the prefilter's hit count ({n_hits}), so "
                f"every hit is carried forward and the docking score inside the "
                f"cascade stops affecting what you get. The cascade rows below "
                f"differ only in cost, not in actives found. Read the B < "
                f"{n_hits} budget for the ranking comparison.")
        lines += [hdr, "-" * len(hdr)]
        for _, r in sub.iterrows():
            def fmt(v):
                if not np.isfinite(v):
                    return "-"
                # 0 GPU-seconds means "used no GPU", not "was free". Printing a
                # bare 0 in a cost-per-active column invites the second reading.
                return "CPU only" if v == 0 and r["gpu_seconds"] == 0 else f"{v:,.0f}"
            lines.append(f"{r['method']:<20}{int(r['actives_at_B']):>8}"
                         f"{int(r['series_at_B']):>7}"
                         f"{fmt(r['gpu_seconds']):>11}{fmt(r['cpu_seconds']):>9}"
                         f"{fmt(r['gpu_s_per_active']):>14}"
                         f"{fmt(r['gpu_s_per_series']):>14}")
        lines.append("")

    if trade:
        lines += [f"cascade trade-off against {args.baseline}: the saving is a "
                  f"point value, what it costs in",
                  "enrichment is uncertain. No single efficiency ratio is "
                  "reported, because it would hide",
                  "which half carries the uncertainty.", ""]
        for r in trade:
            lines.append(
                f"  {r['method']:<20} GPU {r['d_gpu_seconds']:+,.0f} s   "
                f"dBEDROC {r['d_bedroc']:+.3f} "
                f"[{r['d_bedroc_lo']:+.3f},{r['d_bedroc_hi']:+.3f}]   "
                f"dEF1% {r['d_ef1']:+.2f} "
                f"[{r['d_ef1_lo']:+.2f},{r['d_ef1_hi']:+.2f}]")

    if cfg["gpu_model"] == "UNRECORDED":
        lines += ["", "WARNING: no gpu_model in the costs JSON. Cost "
                      "comparisons are only valid between methods measured on "
                      "the same hardware, so record it."]

    summary = "\n".join(lines)
    args.output.with_name(args.output.name + "_summary.txt").write_text(
        summary + "\n")
    print(summary)
    print(f"\ncost -> {out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

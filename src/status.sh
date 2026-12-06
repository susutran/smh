#!/bin/bash
#
# Where is the screen up to? One screenful, no arguments.
#
#   bash src/status.sh
#   bash src/status.sh ESR1_ant          # one target
#
# Reports, per prepared target: the ligand sets and their counts, whether the
# receptor prep ran and what the ligand identity check said, the redock RMSD,
# the docked output, and the collected scores. Then the queue and any recent
# job that failed.
#
# Reads files only -- it starts nothing and changes nothing, so it is safe to
# run on a login node while jobs are in flight. Needs no container: counts
# come from grep and python's stdlib.

set -uo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"
PREPARED="data/litpcba/prepared"

mark() { [[ -s "$1" ]] && echo "yes" || echo "--"; }
sdf_count() { [[ -s "$1" ]] && grep -c '^\$\$\$\$' "$1" 2>/dev/null || echo 0; }

echo "=== smh status  $(date -Is) ==="
echo "repo:   $REPO"
echo "commit: $(git rev-parse --short HEAD 2>/dev/null || echo '?')$(
    [[ -n "$(git status --porcelain 2>/dev/null)" ]] && echo " (+ uncommitted changes)")"

# --- raw data -------------------------------------------------------------
echo
echo "--- LIT-PCBA archive ---"
arch=$(ls -1 data/litpcba/*.tar.gz data/litpcba/*.tgz 2>/dev/null | head -1)
if [[ -n "$arch" ]]; then
    echo "archive:  $arch  $(stat -c %s "$arch") bytes"
else
    echo "archive:  -- (run src/litpcba_fetch.sh on a login node)"
fi
n_tgt=$(find data/litpcba/raw -maxdepth 4 -iname 'active*.smi' 2>/dev/null | wc -l)
echo "extracted target dirs: $n_tgt"

# --- per target -----------------------------------------------------------
targets=("${@:-}")
if [[ -z "${targets[0]:-}" ]]; then
    mapfile -t targets < <(find "$PREPARED" -mindepth 1 -maxdepth 1 -type d \
        -printf '%f\n' 2>/dev/null | sort)
fi

if [[ ${#targets[@]} -eq 0 || -z "${targets[0]:-}" ]]; then
    echo
    echo "No prepared targets under $PREPARED."
    echo "Next: sbatch sbatch/litpcba.sbatch prepare ESR1_ant MAPK1"
else
    for t in "${targets[@]}"; do
        d="$PREPARED/$t"
        [[ -d "$d" ]] || { echo; echo "--- $t --- (no such prepared target)"; continue; }
        echo
        echo "--- $t ---"

        if [[ -s "$d/manifest.json" ]]; then
            python3 - "$d/manifest.json" <<'PY'
import json, sys
m = json.load(open(sys.argv[1]))
print(f"  ligands:   {m.get('n_actives','?')} actives, "
      f"{m.get('n_inactives_kept','?')} inactives"
      f"  (seed {m.get('seed','?')}, {m.get('smiles_comparison','?')},"
      f" overlap {m.get('overlap_policy','?')})")
print(f"  dropped:   {m.get('n_duplicate_actives_dropped',0)} dup actives, "
      f"{m.get('n_duplicate_inactives_dropped',0)} dup inactives, "
      f"{m.get('n_actives_dropped_as_ambiguous',0)} ambiguous actives")
PY
        else
            echo "  ligands:   -- (prepare has not run)"
        fi

        # Receptor prep and the ligand identity check.
        if [[ -s "$d/receptor_prep.log" ]]; then
            tmpl=$(grep -m1 '^pdb id:' "$d/receptor_prep.log" | awk '{print $3}')
            verdict=$(grep -hoE '^(PASS[^:]*|FAIL|WARNING)' "$d/receptor_prep.log" | tail -1)
            echo "  receptor:  template ${tmpl:-?}, receptor.pdb $(mark "$d/receptor.pdb"),"\
                 "box $(mark "$d/receptor_box.json"), ligand.sdf $(mark "$d/ligand.sdf")"
            echo "  ligand id: ${verdict:-no verdict in log}"
        else
            echo "  receptor:  -- (run src/litpcba_receptor.sh)"
        fi

        # 3D ligands.
        for f in t100 screen; do
            [[ -s "$d/$f.sdf" ]] && echo "  $f.sdf: $(sdf_count "$d/$f.sdf") poses"
        done

        # Does screen.sdf cover the whole labelled set? A short file is either a
        # stage-1 job still writing or embed failures, and both change what is
        # docked -- silently, because the array splits whatever file it finds.
        if [[ -s "$d/screen.sdf" && -s "$d/labels.csv" ]]; then
            SMH_N3D="$(sdf_count "$d/screen.sdf")" python3 - "$d/labels.csv" \
                "$d/screen.failed.txt" <<'COVERAGE'
import csv, os, sys
text = open(sys.argv[1]).read().splitlines()
delim = "\t" if "\t" in text[0] else ","
lab = {}
for r in csv.DictReader(text, delimiter=delim):
    k = r.get("sid") or r.get("ligand_id") or r.get("id")
    if k:
        lab[k] = str(r.get("label", "")).strip()
n_lab, n_3d = len(lab), int(os.environ["SMH_N3D"])
if not n_lab:
    print("  coverage:  labels.csv has no usable id column")
elif n_3d >= n_lab:
    print(f"  coverage:  screen.sdf covers all {n_lab} labelled ligands")
else:
    short = n_lab - n_3d
    print(f"  coverage:  screen.sdf has {n_3d} of {n_lab} labelled ligands"
          f" -- SHORT BY {short}")
    try:
        rows = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
    except OSError:
        print("             no screen.failed.txt, so stage 1 is probably still"
              " writing -- do NOT split or dock this file yet")
    else:
        reasons = {}
        for r in rows:
            reasons[r.get("reason", "?")] = reasons.get(r.get("reason", "?"), 0) + 1
        act = [r for r in rows if lab.get(r.get("id", "")) == "1"]
        print(f"             {len(rows)} logged failures ("
              + ", ".join(f"{v} {k}" for k, v in sorted(reasons.items()))
              + f"), {len(act)} of them ACTIVE")
        for r in rows[:10]:
            cls = "ACTIVE" if lab.get(r.get("id", "")) == "1" else "inactive"
            print(f"             {r.get('id')}  {r.get('reason')}  {cls}")
        if len(rows) != short:
            print(f"             WARNING: {len(rows)} failures logged but {short}"
                  " missing -- stage 1 is probably still writing")
COVERAGE
        fi

        # Redock gate.
        if [[ -s "$d/redock_rmsd.csv" ]]; then
            python3 - "$d/redock_rmsd.csv" <<'PY'
import csv, sys
rows = [r for r in csv.DictReader(l for l in open(sys.argv[1])
                                  if not l.startswith("#"))]
col = next((c for c in ("rmsd_in_place", "rmsd", "rmsd_A") if rows and c in rows[0]), None)
vals = [(float(r[col]), r) for r in rows if col and r.get(col) not in (None, "")]
if vals:
    top = vals[0][0]
    print(f"  redock:    top pose {top:.2f} A -> "
          f"{'PASS' if top <= 2.0 else 'FAIL'}; best {min(v for v, _ in vals):.2f} A")
else:
    print("  redock:    file present but no usable RMSD")
PY
        elif [[ -s "$d/redock.sdf" ]]; then
            echo "  redock:    poses written, RMSD not computed yet (src/redock_rmsd.py)"
        else
            echo "  redock:    -- (the gate before any production screen)"
        fi

        # Docking and scores, wherever they landed under out/.
        docked=$(ls -1 out/*"$t"*.sdf out/*"$t"*/*.sdf 2>/dev/null | head -3)
        if [[ -n "$docked" ]]; then
            while read -r f; do
                [[ -n "$f" ]] && echo "  docked:    $f  $(sdf_count "$f") poses"
            done <<< "$docked"
        else
            echo "  docked:    --"
        fi
        scores=$(ls -1 out/scores*"$t"*.csv 2>/dev/null | head -1)
        if [[ -n "$scores" ]]; then
            echo "  scores:    $scores  $(( $(wc -l < "$scores") - 1 )) rows"
        else
            echo "  scores:    --"
        fi
    done
fi

# --- timing probes --------------------------------------------------------
echo
echo "--- timing probes ---"
found=0
for f in out/timing-*/timing.txt; do
    [[ -s "$f" ]] || continue
    found=1
    sp=$(grep -m1 '^s_per_ligand:' "$f" | awk '{print $2}')
    pt=$(grep -m1 '^partition:' "$f" | awk '{print $2}')
    echo "  $f: ${sp:-still running} s/ligand on ${pt:-?}"
done
[[ $found -eq 0 ]] && echo "  -- (sbatch sbatch/3gnina_timing.sbatch ...)"

# --- queue ----------------------------------------------------------------
echo
echo "--- queue ---"
if command -v squeue >/dev/null; then
    squeue -u "$USER" -o '%.10i %.14j %.10P %.2t %.10M %.6D %R' 2>/dev/null \
        | sed 's/^/  /' || echo "  squeue failed"
    n=$(squeue -u "$USER" -h 2>/dev/null | wc -l)
    echo "  $n job(s) queued or running, of a 40-job submit cap"
else
    echo "  squeue not on PATH (not a cluster node)"
fi

# --- recent failures ------------------------------------------------------
echo
# With the age shown, because an .err from a run that has since been fixed
# looks exactly like a current failure when it is only sorted by recency.
echo "--- recent errors (last 5 non-empty .err, newest first) ---"
found=0
now=$(date +%s)
while read -r ts f; do
    [[ -n "$f" ]] || continue
    found=1
    age=$(( (now - ${ts%.*}) / 60 ))
    if   [[ $age -lt 90   ]]; then when="${age}m ago"
    elif [[ $age -lt 2880 ]]; then when="$((age / 60))h ago"
    else                           when="$((age / 1440))d ago -- probably stale"
    fi
    echo "  $f  ($when):"
    tail -3 "$f" | sed 's/^/      /'
done < <(find logs -name '*.err' -size +0 -printf '%T@ %p\n' 2>/dev/null \
         | sort -rn | head -5)
[[ $found -eq 0 ]] && echo "  none"

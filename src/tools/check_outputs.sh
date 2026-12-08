#!/bin/bash
# Dump every evaluation output for one or more targets, truncated to a
# readable paste, and shout about anything missing or empty.
#
#   bash src/tools/check_outputs.sh                 # ESR1_ant MAPK1
#   bash src/tools/check_outputs.sh MAPK1
#
# Read-only. Touches nothing.

cd "${SMH_REPO:-$(dirname "$0")/../..}" || exit 1
TARGETS=("$@"); [[ ${#TARGETS[@]} -eq 0 ]] && TARGETS=(ESR1_ant MAPK1)
MISSING=0

hdr() { printf '\n========== %s ==========\n' "$1"; }

# show <path> [lines]  -- loud about absent/empty, truncated otherwise
show() {
    local f="$1" n="${2:-40}"
    if [[ ! -e "$f" ]]; then
        printf '!! MISSING: %s\n' "$f"; MISSING=$((MISSING+1)); return
    fi
    if [[ ! -s "$f" ]]; then
        printf '!! ZERO BYTES: %s\n' "$f"; MISSING=$((MISSING+1)); return
    fi
    local total; total=$(wc -l < "$f")
    printf -- '--- %s (%s lines, %s) ---\n' "$f" "$total" \
        "$(du -h "$f" | cut -f1)"
    head -n "$n" "$f"
    (( total > n )) && printf '   ... [%s more lines]\n' "$((total - n))"
    return 0   # callers use `show x || ...`; a short file must not look failed
}

echo "repo:  $PWD"
echo "head:  $(git log --oneline -1 2>/dev/null)"
echo "when:  $(date -Is)"

hdr "slurm logs, newest first"
ls -lt logs/6eval-*.out logs/6eval-*.err logs/pharm*-*.out 2>/dev/null | head -12
for f in $(ls -t logs/6eval-*.out 2>/dev/null | head -2); do
    printf -- '\n--- tail of %s ---\n' "$f"; tail -n 25 "$f"
done
for f in $(ls -t logs/6eval-*.err 2>/dev/null | head -2); do
    if [[ -s "$f" ]]; then
        printf -- '\n--- STDERR %s (%s lines) ---\n' "$f" "$(wc -l < "$f")"
        head -n 30 "$f"
    else
        printf -- '\n(empty stderr: %s)\n' "$f"
    fi
done

for T in "${TARGETS[@]}"; do
    hdr "$T : inputs"
    show "out/scores_$T.csv" 3
    for x in "out/scores_$T.csv.no_pose.tsv" "out/scores_$T.csv.both_class.txt"; do
        [[ -e "$x" ]] && printf -- '--- %s: %s line(s) ---\n' "$x" "$(wc -l < "$x")"
    done
    if [[ -e "out/scores_$T.csv" ]]; then
        python3 - "$T" <<'PY'
import csv, sys
t = sys.argv[1]
with open(f"out/scores_{t}.csv") as fh:
    r = list(csv.DictReader(fh))
na = sum(1 for x in r if x["label"] == "1")
nop = sum(1 for x in r if not x.get("vina"))
print(f"    {len(r)} rows, {na} actives, {len(r)-na} inactives, "
      f"{nop} with no score")
PY
    fi

    hdr "$T : stage 6 (metrics)"
    show "out/eval_${T}_summary.txt" 60
    show "out/eval_${T}_deltas.csv" 12
    [[ -e "out/eval_${T}_vsaff_summary.txt" ]] && \
        show "out/eval_${T}_vsaff_summary.txt" 60

    hdr "$T : stage 7 (coverage)"
    show "out/strat_${T}_summary.txt" 80
    show "out/strat_${T}_coverage.csv" 14

    hdr "$T : stage 8 (rank model)"
    show "out/rank_${T}_summary.txt" 80

    hdr "$T : pharmacophore"
    if [[ -e "out/pharm_hits_$T.csv" ]]; then
        printf -- '--- out/pharm_hits_%s.csv: %s hit(s) ---\n' "$T" \
            "$(($(wc -l < "out/pharm_hits_$T.csv") - 1))"
        head -4 "out/pharm_hits_$T.csv"
        show "out/pharm_hits_$T.csv.manifest.json" 30
    else
        printf '(no pharmacophore hits file for %s)\n' "$T"
    fi

    hdr "$T : unplanned + cost (optional, absence is fine)"
    for f in "out/sizebias_${T}_matching.csv" "out/matched_$T.csv" \
             "out/cost_${T}_summary.txt"; do
        if [[ -e "$f" ]]; then show "$f" 20; else printf '(not run: %s)\n' "$f"; fi
    done
done

hdr "verdict"
if (( MISSING )); then
    echo "$MISSING required output(s) MISSING OR EMPTY -- see the !! lines above."
else
    echo "every required output is present and non-empty."
fi

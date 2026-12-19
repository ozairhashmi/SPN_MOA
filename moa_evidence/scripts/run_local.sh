#!/usr/bin/env bash
# Dock the panel on a local machine. Resumable: poses already on disk are kept.
#   usage: bash run_local.sh <work_dir> [jobs]
set -euo pipefail

WORK="${1:?usage: run_local.sh <work_dir> [jobs]}"
JOBS="${2:-$(( $(getconf _NPROCESSORS_ONLN) - 1 ))}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REVDOCK="${REVDOCK:-$HERE/../../reverse_docking}"

for t in vina obabel; do
    command -v "$t" >/dev/null || { echo "missing: $t  (see RUNNING_LOCALLY.md)"; exit 1; }
done
[ -f "$WORK/sites.csv" ]   || { echo "no sites.csv in $WORK";   exit 1; }
[ -f "$WORK/ligands.csv" ] || { echo "no ligands.csv in $WORK"; exit 1; }

case "$(readlink -f "$WORK")" in
    */drive/*|*/gdrive/*|/mnt/*|/media/*)
        echo "! $WORK looks like a mounted or network drive."
        echo "  Docking there is dominated by filesystem latency, not compute."
        echo "  Copy it to a local disk first. Ctrl-C now, or wait 10 s to continue."
        sleep 10 ;;
esac

N_S=$(( $(wc -l < "$WORK/sites.csv") - 1 ))
N_L=$(( $(wc -l < "$WORK/ligands.csv") - 1 ))
DONE=$(find "$WORK/poses" -name '*.pdbqt' 2>/dev/null | wc -l)
LOG="$WORK/run_local_$(date +%Y%m%d_%H%M%S).log"

echo "work      : $WORK"
echo "panel     : $N_S sites x $N_L ligands = $(( N_S * N_L )) pairs"
echo "already   : $DONE pose file(s) on disk, which will be skipped"
echo "jobs      : $JOBS"
echo "log       : $LOG"
echo

python "$REVDOCK/scripts/04_run_docking.py" \
    --outdir "$WORK" --jobs "$JOBS" \
    --exhaustiveness "${EXHAUSTIVENESS:-8}" --seed 42 --num-modes 9 \
    --scoring "${SCORING:-vina}" 2>&1 | tee "$LOG"

echo
echo "docking_best.csv: $(( $(wc -l < "$WORK/docking_best.csv") - 1 )) pairs"
echo "Copy $WORK back to Drive, then run section 8 in the notebook."

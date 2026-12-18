#!/usr/bin/env bash
# Slurm array task of the parallel redo (submit_redo.sh, docs/csc/redo_parallel.md): task i refines the animal on
# line i+1 of the task list (run_refine.sh: metaWRAP refinement, CheckM2, summary, plant tables, bin gene calls).
# usage (inside the array job): run_refine_task.sh <tasks_<array>.tsv>    (lines: sample, mode, expected seconds)
#   mode tmpdir:  work folder $TMPDIR/refine_<sample> (the job's node-local disk; Slurm sets a TMPDIR per job)
#   mode scratch: work folder WORK_ROOT/refine/<sample> on scratch; the task first waits (5 min steps, at most
#                 REDO_GUARD_MAX_WAIT s, default 6 h) while fewer than REDO_MIN_FREE_FILES (40000) files are free
#                 (free_files.sh), and fails if the free count cannot be read
# The work folder is removed at the end, also after a failure.
set -euo pipefail
source "$(dirname "$0")/common.sh"
LIST=$1; i=${SLURM_ARRAY_TASK_ID:?not an array task}
read -r S MODE _ <<< "$(awk -F'\t' -v i="$i" 'NR == i + 1 {print $1, $2, $3}' "$LIST")"
[ -n "${S:-}" ] || die "no line $((i + 1)) in $LIST"
case $MODE in
  tmpdir)
    [ -n "${TMPDIR:-}" ] && [ -d "$TMPDIR" ] || die "$S: no job TMPDIR for the tmpdir mode"
    W=$TMPDIR/refine_$S ;;
  scratch)
    W=$WORK_ROOT/refine/$S; min=${REDO_MIN_FREE_FILES:-40000}; max=${REDO_GUARD_MAX_WAIT:-21600}; waited=0
    while :; do
      free=$(bash "$TOP/scripts/csc/free_files.sh") || die "$S: cannot read the free file count (free_files.sh)"
      [ "$free" -ge "$min" ] && break
      [ "$waited" -ge "$max" ] && die "$S: still only $free files free after $waited s"
      echo "$(date -u +%T) $S: $free files free < $min, waiting"; sleep 300; waited=$((waited + 300))
    done
    echo "$S: $free files free, starting" ;;
  *) die "unknown mode '$MODE' for $S" ;;
esac
echo "refine task $i: $S, mode $MODE, work folder $W, node $(hostname)"
trap 'rm -rf "$W"' EXIT
bash "$TOP/scripts/csc/run_refine.sh" "$S" "$W"

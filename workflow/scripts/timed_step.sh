#!/bin/bash
# Run one Stage 3b/3c tool step the way the original per-sample drivers did, so the step directories (and the tables
# built from them) keep their layout: the command runs inside <step dir>, its output goes to <step dir>/<step>.log,
# and on success <step dir>/timing.tsv and <step dir>/.done are written.
#
# usage: timed_step.sh <step dir> <run> <step> <threads> <timing style: tool|rss> <command>
#   tool: timing.tsv = run, tool, seconds, threads, end                  (Stage 3b)
#   rss:  timing.tsv = run, step, seconds, peak_rss_kb, threads, end     (Stage 3c; peak = summed RSS of the command's
#         process group, sampled every 5 s)
# The command is evaluated by bash with T set to <threads>.
set -uo pipefail
o=$1 r=$2 t=$3 th=$4 style=$5 cmd=$6
rm -rf "$o"; mkdir -p "$o"
export T=$th
s=$(date +%s)
if [ "$style" = rss ]; then
  setsid bash -c "cd '$o' && eval \"\$0\"" "$cmd" > "$o/$t.log" 2>&1 &
  p=$! peak=0
  while kill -0 $p 2>/dev/null; do
    kb=$(ps -e -o sid=,rss= | awk -v s=$p '$1==s{t+=$2} END{print t+0}'); [ "$kb" -gt "$peak" ] && peak=$kb; sleep 5
  done
  wait $p; rc=$?
else
  (cd "$o" && eval "$cmd") > "$o/$t.log" 2>&1; rc=$?
fi
if [ $rc != 0 ]; then echo "$r $t FAILED rc=$rc (see $o/$t.log)" >&2; exit $rc; fi
if [ "$style" = rss ]; then
  printf "run\tstep\tseconds\tpeak_rss_kb\tthreads\tend\n%s\t%s\t%s\t%s\t%s\t%s\n" $r $t $(( $(date +%s)-s )) $peak $th $(date -u +%FT%TZ) > "$o/timing.tsv"
else
  printf "run\ttool\tseconds\tthreads\tend\n%s\t%s\t%s\t%s\t%s\n" $r $t $(( $(date +%s)-s )) $th $(date -u +%FT%TZ) > "$o/timing.tsv"
fi
touch "$o/.done"

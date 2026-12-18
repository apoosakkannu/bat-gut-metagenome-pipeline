#!/usr/bin/env bash
# Submit the GTDB-Tk job (module py-gtdbtk/2.7.2, R232, 120 GB) of ONE batch, or of the whole set.
#   bash scripts/csc/submit_gtdbtk.sh A [--sample S]... [--i-approve B|C|N] [--no-host-removal] [--dry]
#       one job, classify_wf per finished sample of the batch (8 cores, GTDBTK_HOURS)
#   bash scripts/csc/submit_gtdbtk.sh ALL --i-approve ALL [--dry]      (needs config/csc/tests_passed.txt)
#       ONE classify_wf over all bins of the set (16 cores, 120 GB), set name ALL. Included: every sample with a
#       summary.tsv, and every sample whose job is still in the queue, except deep_last samples; the job waits
#       (--dependency=afterany) for those queued jobs. Left out: deep_last samples without a summary.tsv (expected to
#       run past 72 h; see --deep-last) and samples with neither a summary.tsv nor a queued job (failed or not
#       submitted; resubmit_failed.sh, then `submit_gtdbtk.sh <batch> --sample S`).
#       At the start of the job, run_gtdbtk.sh --set keeps only the samples that have a summary.tsv by then (a waited-for
#       job that failed or timed out is left out, not fatal) and writes the left-out ones to
#       results/public_bats_csc/gtdbtk_set/<set>/left_out.txt.
#   bash scripts/csc/submit_gtdbtk.sh ALL --i-approve ALL --deep-last [--dry]
#       the same for the deep_last samples on their own (set name ALL_deep_last), later, once they have finished:
#       deep_last samples with a summary.tsv and no GTDB-Tk table yet, plus queued deep_last jobs (afterany).
# Every call prints one line per sample (include / wait / leave out, with the reason and bins); --dry prints that list,
# the budget check and the sbatch line, and submits nothing. A real ALL submission also keeps the list in
# logs/public_bats_csc/slurm/gtdbtk_<set>[_nohost]_samples.tsv. Bins of the GTDB-Tk set runs are classified one by one
# (pplacer placement per genome), so splitting the set into ALL + ALL_deep_last does not change the result.
# add --partition <name> (default small) and --work-dir <folder> (TMPDIR of the job under it): common.sh, "Partition and work folder".
# Budget guard before the sbatch. UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: submit_gtdbtk.sh <batch|ALL> [--sample S]... [--i-approve B|C|N|ALL] [--deep-last] [--no-host-removal] [--partition P] [--work-dir DIR] [--dry]"
BATCH=$1; shift; PLACE_OK=1; parse_common_args "$@"
check_batch "$BATCH" "${APPROVALS[@]}"
DRY=0; HOST=""; SUB=samples; TAG=""; DEEP=0
for x in "${EXTRA[@]}"; do case $x in --dry) DRY=1 ;; --deep-last) DEEP=1 ;; --no-host-removal) HOST=--no-host-removal; SUB=samples_nohost; TAG=_nohost ;;
  *) die "unknown option $x" ;; esac; done
[ $DEEP -eq 0 ] || [ "$BATCH" = ALL ] || die "--deep-last is for ALL only (single batches: --sample S)"
SETNAME=$BATCH; [ $DEEP -eq 1 ] && SETNAME=ALL_deep_last
job_place_info
mkdir -p "$TOP/logs/public_bats_csc/slurm"
done_list=(); wait_ids=(); plan=()
nbins() { local f=$TOP/$RESULTS/$SUB/$1/bins/refined_bins.checkm2.tsv; [ -s "$f" ] && echo $(( $(wc -l < "$f") - 1 )) || echo "11?"; }
for s in $(selected_samples "$BATCH"); do
  if [ "$BATCH" != ALL ]; then
    if [ -s "$TOP/$RESULTS/$SUB/$s/summary.tsv" ]; then done_list+=("$s"); else echo "not finished, left out: $s"; fi
    continue
  fi
  dl=$(sample_field "$s" deep_last); [ "$dl" = yes ] || dl=no; b=$(sample_field "$s" batch)
  [ $DEEP -eq 1 ] && [ "$dl" != yes ] && continue
  id=$(queued_job_id "pbcsc_s_$s$TAG")
  if [ -s "$TOP/$RESULTS/$SUB/$s/summary.tsv" ]; then
    if [ $DEEP -eq 1 ] && [ -s "$TOP/$RESULTS/$SUB/$s/gtdbtk/gtdbtk.summary.tsv" ]; then
      plan+=("leave_out\t$s\t$b\t$dl\t-\thas a GTDB-Tk table already"); continue; fi
    done_list+=("$s"); plan+=("include\t$s\t$b\t$dl\t$(nbins "$s")\tfinished (summary.tsv)")
  elif [ -n "$id" ] && { [ "$dl" != yes ] || [ $DEEP -eq 1 ]; }; then
    done_list+=("$s"); wait_ids+=("$id")
    plan+=("wait\t$s\t$b\t$dl\t11?\tjob $id in the queue: waited for (afterany); left out at the start if it has no summary.tsv by then")
  elif [ "$dl" = yes ]; then
    why="deep_last, not finished${id:+ (job $id in the queue)}: later with --deep-last"
    [ $DEEP -eq 1 ] && why="no summary.tsv and no queued job: resubmit_failed.sh first"
    plan+=("leave_out\t$s\t$b\t$dl\t-\t$why")
  else
    plan+=("leave_out\t$s\t$b\t$dl\t-\tno summary.tsv and no queued job: resubmit_failed.sh, then submit_gtdbtk.sh $b --sample $s")
  fi
done
if [ "$BATCH" = ALL ]; then
  PLAN=$(printf 'decision\tsample\tbatch\tdeep_last\tbins\treason\n'; for l in "${plan[@]}"; do printf '%b\n' "$l"; done)
  echo "$PLAN" | awk -F'\t' '{printf "%-9s  %-13s  %-5s  %-9s  %-4s  %s\n", $1, $2, $3, $4, $5, $6}'
  echo "$PLAN" | awk -F'\t' -v n="$SETNAME$TAG" 'NR>1 {c[$1]++} END {printf "set %s: %d include (finished), %d wait (queued), %d leave out\n", n, c["include"], c["wait"], c["leave_out"]}'
fi
[ ${#done_list[@]} -gt 0 ] || die "no finished or queued sample for GTDB-Tk $SETNAME$TAG"
LIST=$(IFS=,; echo "${done_list[*]}")
if [ "$BATCH" = ALL ]; then
  # one classify_wf over all bins: ~0.5 min per bin + 1 h (workstation, 23 samples / 245 bins: 13 min per sample incl.
  # loading the reference each time) x 1.5; bins estimated at 11 per sample where not yet known
  nb=$(for s in "${done_list[@]}"; do nbins "$s"; done | tr -d '?' | awk '{t+=$1} END{print t}')
  hours=$(awk -v b="$nb" 'BEGIN { h = int(1.5 * (1 + b * 0.5 / 60)) + 1; print (h > 72 ? 72 : h) }')
  cores=$GTDBTK_SET_CORES; mem=${GTDBTK_SET_MEM%G}; name=pbcsc_gtdbtk_set_$SETNAME$TAG; extra=(--set)
  exp=$(awk -v h="$hours" -v r="$(rate_bu "$cores" "$mem" 0)" 'BEGIN { printf "%.1f", h / 1.5 * r }')
  echo "GTDB-Tk once over ~$nb bins of ${#done_list[@]} samples: $hours h requested, $cores cores, ${mem} GB"
else
  hours=$GTDBTK_HOURS; cores=$GTDBTK_CORES; mem=${GTDBTK_MEM%G}; name=pbcsc_gtdbtk_$BATCH$TAG; extra=()
  exp=$(awk -v n="${#done_list[@]}" -v r="$(rate_bu "$cores" "$mem" 0)" 'BEGIN { printf "%.1f", n * 0.33 * r }')
fi
budget_guard "$exp" "GTDB-Tk $SETNAME$TAG"
dep=(); [ ${#wait_ids[@]} -gt 0 ] && dep=(--dependency="afterany:$(IFS=:; echo "${wait_ids[*]}")")
cmd=(sbatch --parsable --job-name "$name" --account="$PROJECT" --partition="$JOB_PARTITION" --nodes 1 --ntasks 1
     --cpus-per-task "$cores" --mem "${mem}G" --time "$hours:00:00" "${dep[@]}"
     --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
     --wrap "$(job_tmp_wrap "$name" "bash $TOP/scripts/csc/run_gtdbtk.sh $SETNAME $LIST $HOST ${extra[*]}")")
if [ $DRY -eq 1 ]; then printf '%q ' "${cmd[@]}"; echo
else id=$("${cmd[@]}"); id=${id%%;*}; record gtdbtk "$SETNAME" "$SUB" "$id" "$hours" "$mem" 0; record_sbatch "$id" gtdbtk "$SETNAME" "${cmd[@]}"
  [ "$BATCH" = ALL ] && echo "$PLAN" > "$TOP/logs/public_bats_csc/slurm/gtdbtk_$SETNAME${TAG}_samples.tsv"
  echo "submitted GTDB-Tk $SETNAME$TAG: job $id${dep:+ (waits for ${#wait_ids[@]} sample jobs, afterany)}"; fi

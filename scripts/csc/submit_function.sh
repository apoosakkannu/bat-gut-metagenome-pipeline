#!/usr/bin/env bash
# Submit the function steps (scripts/csc/rules/function_screens.smk): one job per sample, then one set job over all
# bins of the batch (or of ALL) that waits for them (--dependency=afterok). FUNCTION_CORES / FUNCTION_MEM (route.env):
# 16 cores, 64 GiB = 24 BU/h (eggNOG-mapper needs ~43 GB at DIAMOND block size 4). --account=$PROJECT
# --partition=small (or --partition), budget guard first, every sbatch recorded (logs/public_bats_csc/slurm/submitted.tsv).
#   bash scripts/csc/submit_function.sh old23 --sample RAE_8 [--dry]      one sample, and the set job of that sample
#   bash scripts/csc/submit_function.sh ALL --i-approve ALL [--no-set]    every sample; set job unless --no-set
#   add --partition <name> (default small) and --work-dir <folder> (TMPDIR of each job under it): common.sh, "Partition and work folder"
# The set job needs the set's GTDB-Tk tables (samples/<s>/gtdbtk/gtdbtk.summary.tsv); it waits for a queued
# GTDB-Tk job of the same batch (ALL: also ALL_deep_last). Per sample: 2 h requested, FUNCTION_SAMPLE_HOURS expected;
# set job: FUNCTION_SET_LIMIT_HOURS requested (12 h since 2026-12-04, was 6 h), FUNCTION_SET_HOURS expected. UNTESTED on CSC.
set -euo pipefail
# One submission at a time, across login nodes (several loops may be running): a lock folder; a lock older than 10 min is stale.
LOCKD="$HOME/fn_submit.lockdir"
find "$LOCKD" -maxdepth 0 -mmin +10 -exec rmdir {} \; 2>/dev/null || true
for _i in $(seq 1 150); do mkdir "$LOCKD" 2>/dev/null && break; sleep 2; done
[ -d "$LOCKD" ] || { echo "submit lock busy, try again"; exit 1; }
trap 'rmdir "$LOCKD" 2>/dev/null || true' EXIT
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: submit_function.sh <batch|ALL> [--sample S]... [--i-approve B|C|N|ALL] [--no-set] [--partition P] [--work-dir DIR] [--dry]"
BATCH=$1; shift; PLACE_OK=1; parse_common_args "$@"
check_batch "$BATCH" "${APPROVALS[@]}"
DRY=0; SET=1
for x in "${EXTRA[@]}"; do case $x in --dry) DRY=1 ;; --no-set) SET=0 ;; *) die "unknown option $x" ;; esac; done
job_place_info
mkdir -p "$TOP/logs/public_bats_csc/slurm"
todo=(); all=()
for s in $(selected_samples "$BATCH" | sort_by_size); do
  [ -s "$TOP/$RESULTS/samples/$s/summary.tsv" ] || { echo "sample job not finished, left out: $s"; continue; }
  all+=("$s")
  [ -s "$TOP/$RESULTS/function/runs/$s/contigs/totals_by_animal.tsv" ] && { echo "done already: $s"; continue; }
  [ -n "$(queued_job_id "pbcsc_function_$s")" ] && { echo "in the queue already: $s"; continue; }
  todo+=("$s")
done
[ ${#all[@]} -gt 0 ] || { echo "nothing to submit"; exit 0; }
rate=$(rate_bu "$FUNCTION_CORES" "${FUNCTION_MEM%G}" 0)
exp=$(awk -v n="${#todo[@]}" -v h="$FUNCTION_SAMPLE_HOURS" -v s="$SET" -v hs="$FUNCTION_SET_HOURS" -v r="$rate" \
  'BEGIN{printf "%.1f", (n * h + s * hs) * r}')
budget_guard "$exp" "${#todo[@]} function job(s) of $BATCH$([ $SET -eq 1 ] && echo ' + 1 set job')"
ids=()
for s in "${todo[@]}"; do
  # The plant screens (in the main screens job) call the genes this job reuses: wait for a queued screens job.
  sd=$(queued_job_id "pbcsc_screens_$s")
  name="pbcsc_function_$s"
  cmd=(sbatch --parsable --job-name "$name" --account="$PROJECT" --partition="$JOB_PARTITION" --nodes 1 --ntasks 1
       --cpus-per-task "$FUNCTION_CORES" --mem "$FUNCTION_MEM" --time "${FUNCTION_SAMPLE_LIMIT_HOURS:-2}:00:00" ${sd:+--dependency=afterok:$sd}
       --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out" --wrap "$(job_tmp_wrap "$name" "bash $TOP/scripts/csc/run_function.sh $s")")
  if [ $DRY -eq 1 ]; then printf '%q ' "${cmd[@]}"; echo
  else id=$("${cmd[@]}"); id=${id%%;*}; ids+=("$id"); record function "$s" samples "$id" 2 "${FUNCTION_MEM%G}" 0; record_sbatch "$id" function "$s" "${cmd[@]}"
    echo "submitted function $s: job $id"; fi
done
[ $SET -eq 1 ] || exit 0
SETNAME=$BATCH; [ ${#ONLY[@]} -gt 0 ] && SETNAME=${BATCH}_$(IFS=_; echo "${ONLY[*]}")
dep=$(IFS=:; echo "${ids[*]}")
g=$(gtdbtk_queued_ids "$BATCH")
[ -n "$g" ] && dep=${dep:+$dep:}$g
name="pbcsc_function_set_$SETNAME"
cmd=(sbatch --parsable --job-name "$name" --account="$PROJECT" --partition="$JOB_PARTITION" --nodes 1
     --ntasks 1 --cpus-per-task "$FUNCTION_CORES" --mem "$FUNCTION_MEM" --time "$FUNCTION_SET_LIMIT_HOURS:00:00"
     ${dep:+--dependency=afterok:$dep} --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
     --wrap "$(job_tmp_wrap "$name" "bash $TOP/scripts/csc/run_function.sh --set $SETNAME $(IFS=,; echo "${all[*]}")")")
if [ $DRY -eq 1 ]; then printf '%q ' "${cmd[@]}"; echo
else id=$("${cmd[@]}"); id=${id%%;*}; record function_set "$SETNAME" samples "$id" "$FUNCTION_SET_LIMIT_HOURS" "${FUNCTION_MEM%G}" 0
  record_sbatch "$id" function_set "$SETNAME" "${cmd[@]}"
  echo "submitted function set $SETNAME (${#all[@]} samples): job $id"; fi

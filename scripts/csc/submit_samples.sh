#!/usr/bin/env bash
# Submit one Slurm job per sample of ONE batch, or of the whole set (ALL): 16 cores, 48 GB, in `small` with
# --account=$PROJECT. Time and local disk per sample from config/csc/samples.tsv: job_hours (1.5 x workstation hours
# incl. host removal, 4-72 h) and local_disk_gb (disaggregated storage, --bb; shared-node jobs otherwise get only
# 20 GiB). Separate sbatch jobs, not an array, because Roihu does not support disaggregated storage in array jobs.
#   bash scripts/csc/submit_samples.sh old23 --sample RAE_8          # one test sample
#   bash scripts/csc/submit_samples.sh A                             # whole batch
#   bash scripts/csc/submit_samples.sh B --i-approve B               # B, C and N only when named twice
#   bash scripts/csc/submit_samples.sh ALL --i-approve ALL           # every sample; also needs config/csc/tests_passed.txt
#   add --chain to submit every remaining sample at once, each held (--dependency=afterany) until the job
#       MAX_ACTIVE_SAMPLE_JOBS places earlier has ended, so at most that many run at once
#   add --max-active <N|all> to set the limit for this call (default MAX_ACTIVE_SAMPLE_JOBS of route.env, 15);
#       `all` = no limit: every remaining sample of the selection is submitted in this one call, without dependencies
#       bash scripts/csc/submit_samples.sh ALL --i-approve ALL --max-active all --dry   # print first, then without --dry
#   add --no-host-removal for the comparison run of the test plan (results/public_bats_csc/samples_nohost/)
#   add --no-local-disk to work on project scratch (WORK_ROOT) instead of --bb
#   add --partition <name> (default small; e.g. longrun) and --work-dir <folder> (work folder <folder>/<sample>, no --bb;
#       needed outside small): common.sh, "Partition and work folder". Example of the 7 Dec longrun runs:
#       bash scripts/csc/submit_samples.sh F --i-approve F --sample S --partition longrun --work-dir /scratch/$PROJECT/public_bats_csc/work
#   add --dry to print the sbatch commands (and the budget check) without submitting
# Order: smallest sample first (gbp); samples with deep_last = yes in the sheet after all others (smallest of them
# first). With --max-active all, Slurm gets the jobs in that order; it starts them by priority, then submission order
# (backfill may start a later job early on a free gap). Throttle: without --chain, only as many samples as there are free slots under
# MAX_ACTIVE_SAMPLE_JOBS (pending or running pbcsc_s_* jobs) are submitted; run the script again to top up. Samples
# with a summary.tsv or a job already in the queue are skipped; so are samples whose host index
# (<DB_ROOT>/host_index/<host_index>/.done) is not built yet, with a warning (host-removal runs only). Budget guard before any sbatch (route.env).
# Every sbatch is recorded in logs/public_bats_csc/slurm/submitted.tsv. UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: submit_samples.sh <batch|ALL> [--sample S]... [--i-approve B|C|N|ALL] [--max-active N|all] [--chain] [--no-host-removal] [--no-local-disk] [--partition P] [--work-dir DIR] [--dry]"
BATCH=$1; shift; PLACE_OK=1; parse_common_args "$@"
check_batch "$BATCH" "${APPROVALS[@]}"
LOCAL=1; DRY=0; HOST=""; SUB=samples; TAG=""; CHAIN=0; MAX=$MAX_ACTIVE_SAMPLE_JOBS
i=0; while [ $i -lt ${#EXTRA[@]} ]; do x=${EXTRA[$i]}
  case $x in --no-local-disk) LOCAL=0 ;; --dry) DRY=1 ;; --chain) CHAIN=1 ;;
  --max-active) i=$((i + 1)); MAX=${EXTRA[$i]:-} ;;
  --no-host-removal) HOST=--no-host-removal; SUB=samples_nohost; TAG=_nohost ;; *) die "unknown option $x" ;; esac
  i=$((i + 1)); done
job_place_info
[ -n "$JOB_WORK_DIR" ] && LOCAL=0
[ "$JOB_PARTITION" = small ] || [ $LOCAL -eq 0 ] || die "--bb local disk is set up for the small partition only: with --partition $JOB_PARTITION add --work-dir <folder> or --no-local-disk"
[[ $MAX == all || $MAX =~ ^[1-9][0-9]*$ ]] || die "--max-active / MAX_ACTIVE_SAMPLE_JOBS must be a positive number or 'all' (got '$MAX')"
mkdir -p "$TOP/logs/public_bats_csc/slurm"
ACTIVE=$(active_sample_jobs)
todo=(); noidx=()
for s in $(selected_samples "$BATCH" | sort_by_size); do
  if [ -s "$TOP/$RESULTS/$SUB/$s/summary.tsv" ]; then continue; fi
  if grep -qx "pbcsc_s_$s$TAG" <<< "$ACTIVE"; then echo "in the queue already: $s"; continue; fi
  # host removal needs the sample's combined index (scripts/csc/build_host_indexes.sh builds the missing ones)
  if [ -z "$HOST" ]; then ix=$(sample_field "$s" host_index)
    [ -e "$DB_ROOT/host_index/$ix/.done" ] || { echo "host index $ix not built, left out: $s"; noidx+=("$s"); continue; }; fi
  todo+=("$s")
done
[ ${#noidx[@]} -eq 0 ] || echo "WARNING: ${#noidx[@]} sample(s) left out because their host index is not built (bash scripts/csc/build_host_indexes.sh --dry); run this again once it is"
[ ${#todo[@]} -gt 0 ] || { echo "nothing to submit for $BATCH$TAG (all finished, queued or without a host index)"; exit 0; }
n_active=$(grep -c . <<< "$ACTIVE" || true)
# all = room for every sample still to submit: nothing is left out and no job waits for another (also with --chain)
[ "$MAX" = all ] && MAX=$((n_active + ${#todo[@]}))
n_todo=${#todo[@]}
if [ $CHAIN -eq 0 ]; then
  free=$((MAX - n_active)); [ $free -gt 0 ] || { echo "$n_active sample jobs active >= the limit of $MAX; nothing submitted"; exit 0; }
  todo=("${todo[@]:0:$free}")
fi
exp=0; for s in "${todo[@]}"; do exp=$(awk -v a="$exp" -v b="$(sample_expected_bu "$s")" 'BEGIN{printf "%.1f", a + b}'); done
budget_guard "$exp" "${#todo[@]} sample job(s) of $BATCH$TAG"
# --chain: the queue as one list (jobs already active, then the new ones); job k waits for job k - MAX.
ids=(); [ $CHAIN -eq 1 ] && mapfile -t ids < <(active_sample_ids)
i=0
for s in "${todo[@]}"; do
  read -r h mem disk <<< "$(sample_request "$s")"
  [ -n "$h" ] && [ -n "$disk" ] || die "$s: no job_hours/local_disk_gb in the sample sheet"
  if [ $LOCAL -eq 1 ]; then bb=(--bb="#BB_LUA SBF storagesize=${disk}G path=/sbf/data"); work=/sbf/data/work
  else bb=(); work=${JOB_WORK_DIR:-$WORK_ROOT}/$s$TAG; fi
  dep=()
  k=${#ids[@]}
  if [ $CHAIN -eq 1 ] && [ $k -ge $MAX ]; then dep=(--dependency="afterany:${ids[$((k - MAX))]}"); fi
  cmd=(sbatch --parsable --job-name "pbcsc_s_$s$TAG" --account="$PROJECT" --partition="$JOB_PARTITION" --nodes 1 --ntasks 1
       --cpus-per-task "$SAMPLE_CORES" --mem "${mem}G" --time "$h:00:00" "${bb[@]}" "${dep[@]}"
       --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
       --wrap "bash $TOP/scripts/csc/run_sample.sh $s $work $HOST")
  if [ $DRY -eq 1 ]; then printf '%q ' "${cmd[@]}"; echo; id=DRY$i
  else id=$("${cmd[@]}"); id=${id%%;*}; record sample "$s" "$SUB" "$id" "$h" "$mem" "$disk"; record_sbatch "$id" sample "$s" "${cmd[@]}"; echo "submitted $s: job $id ($h h, ${mem} GB, ${disk} GB disk)"; fi
  ids+=("$id"); i=$((i + 1))
done
left=$((n_todo - ${#todo[@]}))
if [ $left -gt 0 ]; then echo "$BATCH$TAG: ${#todo[@]} submitted this time (smallest first), $left left; run again to top up while the limit of $MAX active sample jobs holds"
else echo "$BATCH$TAG: ${#todo[@]} submitted (smallest first, deep_last samples last); none left (limit $MAX active sample jobs)"; fi

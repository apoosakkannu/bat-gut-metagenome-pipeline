#!/usr/bin/env bash
# List the samples of ONE batch (or ALL) whose last sample job failed or timed out, and resubmit only those.
#   bash scripts/csc/resubmit_failed.sh <batch|ALL> [--i-approve B|C|N|ALL] [--no-host-removal] [--retry-errors] [--partition P] [--work-dir DIR] [--dry]
# For every sample with no summary.tsv and no job in the queue, the state of its last job (submitted.tsv) comes from
# sacct, and the job log is checked:
#   TIMEOUT                         -> resubmitted with 1.5 x the time (at most 72 h, the small-partition limit)
#   OUT_OF_MEMORY                   -> resubmitted with 2 x the memory (at most 192 GB)
#   FAILED with a disk message      -> resubmitted with 1.5 x the --bb disk ("No space left", "GB free at")
#   NODE_FAIL / BOOT_FAIL           -> resubmitted with the same request
#   FAILED for another reason, CANCELLED, COMPLETED without summary.tsv
#                                   -> listed with the end of its log, NOT resubmitted unless --retry-errors
# New requests go to logs/public_bats_csc/slurm/overrides.tsv and are used by submit_samples.sh, which does the
# submission (same throttle, order, budget guard and record). UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: resubmit_failed.sh <batch|ALL> [--i-approve B|C|N|ALL] [--no-host-removal] [--retry-errors] [--partition P] [--work-dir DIR] [--dry]"
BATCH=$1; shift; PLACE_OK=1; ARGS=("$@"); parse_common_args "$@"
check_batch "$BATCH" "${APPROVALS[@]}"
SUB=samples; TAG=""; RETRY=0; DRY=0; PASS=()
for x in "${EXTRA[@]}"; do case $x in --no-host-removal) SUB=samples_nohost; TAG=_nohost; PASS+=("$x") ;;
  --retry-errors) RETRY=1 ;; --dry) DRY=1; PASS+=("$x") ;; *) die "unknown option $x" ;; esac; done
for a in "${APPROVALS[@]}"; do PASS+=(--i-approve "$a"); done
PASS+=("${PLACE_ARGS[@]}")   # --partition / --work-dir go on to submit_samples.sh
ACTIVE=$(active_sample_jobs); redo=()
mkdir -p "$(dirname "$OVERRIDES")"; [ -s "$OVERRIDES" ] || echo -e "sample\thours\tmem_gb\tdisk_gb\treason" > "$OVERRIDES"
printf '%-14s %-10s %-14s %s\n' sample job state action
for s in $(selected_samples "$BATCH"); do
  [ -s "$TOP/$RESULTS/$SUB/$s/summary.tsv" ] && continue
  grep -qx "pbcsc_s_$s$TAG" <<< "$ACTIVE" && continue
  id=$( [ -s "$SUBMITTED" ] && awk -F'\t' -v s="$s" -v m="$SUB" '$2=="sample" && $3==s && $4==m {v=$5} END{print v}' "$SUBMITTED")
  if [ -z "$id" ]; then printf '%-14s %-10s %-14s %s\n' "$s" - "never submitted" "use submit_samples.sh"; continue; fi
  state=$(sacct -j "$id" -X -n -P -o State 2>/dev/null | head -1 | awk '{print $1}'); state=${state:-UNKNOWN}
  log=$(ls "$TOP"/logs/public_bats_csc/slurm/pbcsc_s_"$s$TAG"_"$id".out 2>/dev/null | head -1 || true)
  read -r h mem disk <<< "$(sample_request "$s")"; action=""; new=""
  case $state in
    TIMEOUT) new="$(awk -v h="$h" 'BEGIN{n=int(h*1.5+0.999); print (n>72?72:n)}')\t$mem\t$disk"; action="time $h -> ${new%%\\t*} h"
             [ "$h" -ge 72 ] && { action="already 72 h (small limit): not resubmitted"; new=""; } ;;
    OUT_OF_MEMORY|OUT_OF_ME*) nm=$((mem * 2)); [ $nm -gt 192 ] && nm=192
             [ "$mem" -ge 192 ] && { action="already 192 GB: not resubmitted"; } || { new="$h\t$nm\t$disk"; action="memory $mem -> $nm GB"; } ;;
    NODE_FAIL|BOOT_FAIL) new="$h\t$mem\t$disk"; action="same request (node failure)" ;;
    FAILED)
      if [ -n "$log" ] && grep -q -e "No space left on device" -e "GB free at" -e "GB free in" "$log"; then
        nd=$(awk -v d="$disk" 'BEGIN{print int((d*1.5+9)/10)*10}'); new="$h\t$mem\t$nd"; action="disk $disk -> $nd GB"
      elif [ $RETRY -eq 1 ]; then new="$h\t$mem\t$disk"; action="error, retried (--retry-errors)"
      else action="error, NOT resubmitted (see log; --retry-errors to repeat)"; fi ;;
    *) if [ $RETRY -eq 1 ]; then new="$h\t$mem\t$disk"; action="retried (--retry-errors)"; else action="NOT resubmitted"; fi ;;
  esac
  printf '%-14s %-10s %-14s %s\n' "$s" "$id" "$state" "$action"
  if [ -z "$new" ] && [ -n "$log" ] && [[ $action == *NOT* ]]; then tail -3 "$log" | sed 's/^/      | /'; fi
  if [ -n "$new" ]; then redo+=("$s"); [ $DRY -eq 1 ] || echo -e "$s\t$new\t$state" >> "$OVERRIDES"; fi
done
[ ${#redo[@]} -gt 0 ] || { echo "nothing to resubmit"; exit 0; }
only=(); for s in "${redo[@]}"; do only+=(--sample "$s"); done
bash "$TOP/scripts/csc/submit_samples.sh" "$BATCH" "${only[@]}" "${PASS[@]}"

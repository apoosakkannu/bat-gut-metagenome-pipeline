#!/usr/bin/env bash
# Submit the screens of ONE batch or of the whole set (screens patch only): one job per sample, 8 cores, 128 GiB (Kraken2
# PlusPF runs in it; Anbu 2026-12-04; 48 GB for --short-contigs, which has no Kraken2),
# --account=$PROJECT --partition=small (or --partition), budget guard first, every sbatch recorded (logs/public_bats_csc/slurm/submitted.tsv).
#   bash scripts/csc/submit_screens.sh old23 --sample KM1902 [--dry]
#   bash scripts/csc/submit_screens.sh ALL --i-approve ALL                      (needs config/csc/tests_passed.txt)
#   add --short-contigs for the supporting-information run on contigs of 200-499 bp (contig screens only; OPTIONAL since
#   2026-12-04, every screen of the paper uses contigs >= 500 bp; not in the cost total)
#   add --partition <name> (default small) and --work-dir <folder> (TMPDIR of the job under it instead of node disk):
#   common.sh, "Partition and work folder"
# Main screens: 6 h requested, ~3 h expected; short contigs: 4 h requested, ~1.5 h expected. UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: submit_screens.sh <batch|ALL> [--sample S]... [--i-approve B|C|N|ALL] [--short-contigs] [--partition P] [--work-dir DIR] [--dry]"
BATCH=$1; shift; PLACE_OK=1; parse_common_args "$@"
check_batch "$BATCH" "${APPROVALS[@]}"
[ -f "$TOP/workflow/rules/public_bat_screens.smk" ] || die "the screens patch is not applied"
DRY=0; SHORT=""; TAG=""; HOURS=${SCREENS_HOURS:-6}; EXP_H=3.1; MEM=128   # 3 h + K2_LOAD_HOURS
# SCREENS_KRAKEN2=sample (route.env): no Kraken2 in the job (the sample job's lines are reused), ~19 min less, less memory
[ "${SCREENS_KRAKEN2:-rerun}" = sample ] && { EXP_H=2.8; MEM=${SCREENS_MEM_SAMPLE_K2:-48}; }
for x in "${EXTRA[@]}"; do case $x in --dry) DRY=1 ;; --short-contigs) SHORT=--short-contigs; TAG=_short; HOURS=4; EXP_H=1.5; MEM=48 ;;
  *) die "unknown option $x" ;; esac; done
job_place_info
mkdir -p "$TOP/logs/public_bats_csc/slurm"
todo=()
for s in $(selected_samples "$BATCH" | sort_by_size); do
  [ -s "$TOP/$RESULTS/samples/$s/summary.tsv" ] || { echo "sample job not finished, left out: $s"; continue; }
  [ -n "$(queued_job_id "pbcsc_screens${TAG}_$s")" ] && { echo "in the queue already: $s"; continue; }
  todo+=("$s")
done
[ ${#todo[@]} -gt 0 ] || { echo "nothing to submit"; exit 0; }
budget_guard "$(awk -v n="${#todo[@]}" -v h="$EXP_H" -v r="$(rate_bu 8 "$MEM" 0)" 'BEGIN{printf "%.1f", n * h * r}')" "${#todo[@]} screen job(s)$TAG of $BATCH"
for s in "${todo[@]}"; do
  name="pbcsc_screens${TAG}_$s"
  cmd=(sbatch --parsable --job-name "$name" --account="$PROJECT" --partition="$JOB_PARTITION" --nodes 1 --ntasks 1
       --cpus-per-task 8 --mem "${MEM}G" --time "$HOURS:00:00" --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
       --wrap "$(job_tmp_wrap "$name" "bash $TOP/scripts/csc/run_screens.sh $s $SHORT")")
  if [ $DRY -eq 1 ]; then printf '%q ' "${cmd[@]}"; echo
  else id=$("${cmd[@]}"); id=${id%%;*}; record "screens$TAG" "$s" samples "$id" "$HOURS" "$MEM" 0; record_sbatch "$id" "screens$TAG" "$s" "${cmd[@]}"; echo "submitted screens$TAG $s: job $id"; fi
done

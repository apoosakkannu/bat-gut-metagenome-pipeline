#!/usr/bin/env bash
# Submit one set-level job of the second paper (scripts/csc/run_post.sh, docs/csc/post/README.md) for ONE batch or ALL,
# after its sample, screens, tables, function and GTDB-Tk jobs have finished. Nothing it runs changes their results.
#   bash scripts/csc/submit_post.sh <batch|ALL> <target> [--i-approve <batch>|ALL] [--partition <name>] [--dry]
#   --dry: prints the sbatch command and runs `snakemake -n` on the login node (which samples are in, which rules
#          would run, which inputs are missing); submits nothing.
# Resources per target (POST_RESOURCES below: cores, memory GB, hours): one job, no local disk.
# Partition: POST_PARTITION of config/csc/route.env (default longrun; patch 13, 14 Dec), or --partition <name> for one call.
# Read only here, when the job is submitted; a queued or running job is moved with scontrol update, not by this file.
# UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 2 ] || die "usage: submit_post.sh <batch|ALL> <target> [--i-approve B|ALL] [--dry]"
B=$1; TARGET=$2; shift 2; JOB_PARTITION=$POST_PARTITION; PLACE_OK=1; parse_common_args "$@"
[ -z "$JOB_WORK_DIR" ] || die "post jobs take no --work-dir"
check_batch "$B" "${APPROVALS[@]}"
DRY=0; for x in "${EXTRA[@]}"; do case $x in --dry) DRY=1 ;; *) die "unknown option $x" ;; esac; done
# target  cores  mem_gb  hours   (patch 1: resistance; the later patches add their rows in their own files)
POST_RESOURCES="post_resistance_draft 4 32 6
post_resistance 4 32 6"
for f in "$TOP"/config/csc/post/resources_*.tsv; do [ -e "$f" ] && POST_RESOURCES+=$'\n'$(grep -v '^#' "$f"); done
read -r C M H <<< "$(awk -v t="$TARGET" '$1==t {print $2, $3, $4}' <<< "$POST_RESOURCES")"
[ -n "${C:-}" ] || die "no resources listed for target $TARGET"
mkdir -p "$TOP/logs/public_bats_csc/slurm"
cmd=(sbatch --parsable --job-name "pbcsc_post_${B}_$TARGET" --account="$PROJECT" --partition="$JOB_PARTITION" --nodes 1 --ntasks 1
     --cpus-per-task "$C" --mem "${M}G" --time "$H:00:00" --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
     --wrap "cd $TOP && bash scripts/csc/run_post.sh $B $TARGET")
job_place_info
if [ $DRY -eq 1 ]; then
  printf '%q ' "${cmd[@]}"; echo
  echo "limit: $H h x $(rate_bu "$C" "$M" 0) CPU BU/h = $(awk -v h="$H" -v r="$(rate_bu "$C" "$M" 0)" 'BEGIN{printf "%.1f", h*r}') CPU BU at most"
  bash "$TOP/scripts/csc/run_post.sh" "$B" "$TARGET" --dry
else
  budget_guard "$(awk -v h="$H" -v r="$(rate_bu "$C" "$M" 0)" 'BEGIN{printf "%.1f", h * r}')" "post $B $TARGET"
  jid=$("${cmd[@]}"); jid=${jid%%;*}; record post "$B:$TARGET" main "$jid" "$H" "$M" 0; echo "submitted post $B $TARGET: job $jid"
fi

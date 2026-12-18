#!/usr/bin/env bash
# Submit the refinement rerun (scripts/csc/run_refine.sh; fix 8427e92, docs/csc/refine_rerun.md): one Slurm job per
# sample, 16 cores, 48 GiB, node-local disk (--bb, REFINE_DISK_GB), --account=$PROJECT --partition=small.
# Run scripts/csc/move_overlap_outputs.sh --apply first: a sample is submitted only when its
# samples/<s>/bins/refined_bins.checkm2.tsv is absent (moved away, or not made yet) and its sample job had finished
# (summary.tsv and the three binner folders present). Samples with a pbcsc_refine_<s> job in the queue are skipped.
#   bash scripts/csc/submit_refine.sh ALL --i-approve ALL --max-active 15 --dry     # list, hours, CPU BU, sbatch lines
#   bash scripts/csc/submit_refine.sh ALL --i-approve ALL --max-active 15           # submit up to 15; run again to top up
#   bash scripts/csc/submit_refine.sh ALL --i-approve ALL --max-active 15 --chain   # all at once, at most 15 running
#   bash scripts/csc/submit_refine.sh old23 --sample RAE_8                          # one sample
#   add --dry-run-job: each job runs only `snakemake -n` (REFINE_DRY=1) - the plan of the rules, nothing written
#   add --no-local-disk: work folder on scratch (WORK_ROOT/refine/<s>) instead of --bb - this puts metaWRAP's
#       ~10-15k temporary files per running job on the project's file quota; avoid while the quota is tight
# Time limit per sample: the first run's metaWRAP + CheckM2 seconds (benchmarks/public_bats_csc/samples/<s>.metawrap.tsv
# and .checkm2.tsv: the copies under the backup of move_overlap_outputs.sh first, else the ones in place), h = ceil(2 x (s / 3600) + 1), at least 2,
# at most 72; REFINE_DEFAULT_HOURS (6) when no benchmark is found. Whole hours only (--time "<h>:00:00").
# Every sbatch is recorded in logs/public_bats_csc/slurm/submitted.tsv and sbatch_lines.tsv. UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: submit_refine.sh <batch|ALL> [--sample S]... [--i-approve B|ALL] [--max-active N] [--chain] [--dry] [--dry-run-job] [--no-local-disk]"
BATCH=$1; shift; parse_common_args "$@"
check_batch "$BATCH" "${APPROVALS[@]}"
REFINE_CORES=${REFINE_CORES:-16}; REFINE_MEM_GB=${REFINE_MEM_GB:-48}; REFINE_DISK_GB=${REFINE_DISK_GB:-40}
REFINE_DEFAULT_HOURS=${REFINE_DEFAULT_HOURS:-6}
BACKUP=${OVERLAP_BACKUP:-/scratch/$PROJECT/public_bats_csc/backup_overlap_20261212}
DRY=0; CHAIN=0; LOCAL=1; JOBDRY=""; MAX=""
i=0; while [ $i -lt ${#EXTRA[@]} ]; do x=${EXTRA[$i]}
  case $x in --dry) DRY=1 ;; --chain) CHAIN=1 ;; --no-local-disk) LOCAL=0 ;; --dry-run-job) JOBDRY="REFINE_DRY=1 " ;;
    --max-active) i=$((i + 1)); MAX=${EXTRA[$i]:-} ;; *) die "unknown option $x" ;; esac
  i=$((i + 1)); done
[[ $MAX =~ ^[1-9][0-9]*$ ]] || die "--max-active <N> is required (how many refinement jobs may run at once; see docs/csc/refine_rerun.md, file quota)"
B=benchmarks/public_bats_csc/samples
bench_s() {  # seconds of metaWRAP + CheckM2 of the first run, or empty
  local s=$1 f t=0 n=0
  for f in metawrap checkm2; do
    for p in "$BACKUP/$B/$s.$f.tsv" "$TOP/$B/$s.$f.tsv"; do   # the first run's time first
      [ -s "$p" ] && { t=$(awk -v t="$t" 'NR==2 {printf "%.0f", t + $1}' "$p"); n=$((n + 1)); break; }
    done
  done
  [ $n -gt 0 ] && echo "$t"
}
hours_for() { local s; s=$(bench_s "$1"); [ -z "$s" ] && { echo "$REFINE_DEFAULT_HOURS"; return; }
  awk -v s="$s" 'BEGIN { h = int(2 * s / 3600 + 1 + 0.999); if (h < 2) h = 2; if (h > 72) h = 72; print h }'; }
active() { squeue -h -u "${USER:-$(id -un)}" -o '%i %j' 2>/dev/null | awk '$2 ~ /^pbcsc_refine_/' || true; }
ACT=$(active); n_active=$(grep -c . <<< "$ACT" || true)
todo=(); skipped=0
for s in $(selected_samples "$BATCH" | sort_by_size); do
  D=$TOP/$RESULTS/samples/$s
  if [ -e "$D/bins/refined_bins.checkm2.tsv" ]; then skipped=$((skipped + 1)); continue; fi
  if grep -q " pbcsc_refine_$s\$" <<< "$ACT"; then echo "in the queue already: $s"; continue; fi
  if [ ! -s "$D/summary.tsv" ] || [ ! -d "$D/bins/metabat2" ]; then echo "no finished sample job, left out: $s"; continue; fi
  todo+=("$s")
done
echo "$skipped sample(s) still have refined_bins.checkm2.tsv (not moved, or done already): not submitted"
[ ${#todo[@]} -gt 0 ] || { echo "nothing to submit"; exit 0; }
n_todo=${#todo[@]}
if [ $CHAIN -eq 0 ]; then
  free=$((MAX - n_active)); [ $free -gt 0 ] || { echo "$n_active refinement jobs active >= $MAX; nothing submitted"; exit 0; }
  todo=("${todo[@]:0:$free}")
fi
disk=$REFINE_DISK_GB; [ $LOCAL -eq 1 ] || disk=0
rate=$(rate_bu "$REFINE_CORES" "$REFINE_MEM_GB" "$disk")
exp=0; for s in "${todo[@]}"; do
  bs=$(bench_s "$s"); h=$(awk -v s="${bs:-0}" -v d="$REFINE_DEFAULT_HOURS" 'BEGIN { print (s > 0 ? 1.5 * s / 3600 : d / 2) }')
  exp=$(awk -v a="$exp" -v h="$h" -v r="$rate" 'BEGIN { printf "%.1f", a + h * r }'); done
[ $DRY -eq 1 ] && echo "expected about $exp CPU BU for ${#todo[@]} job(s) ($rate BU/h each)" || budget_guard "$exp" "${#todo[@]} refinement job(s)"
mkdir -p "$TOP/logs/public_bats_csc/slurm"
ids=(); [ $CHAIN -eq 1 ] && mapfile -t ids < <(awk '{print $1}' <<< "$ACT" | grep . || true)
k=0
for s in "${todo[@]}"; do
  h=$(hours_for "$s")
  if [ $LOCAL -eq 1 ]; then bb=(--bb="#BB_LUA SBF storagesize=${REFINE_DISK_GB}G path=/sbf/data"); work=/sbf/data/work
  else bb=(); work=$WORK_ROOT/refine/$s; fi
  dep=(); n=${#ids[@]}
  if [ $CHAIN -eq 1 ] && [ "$n" -ge "$MAX" ]; then dep=(--dependency="afterany:${ids[$((n - MAX))]}"); fi
  cmd=(sbatch --parsable --job-name "pbcsc_refine_$s" --account="$PROJECT" --partition=small --nodes 1 --ntasks 1
       --cpus-per-task "$REFINE_CORES" --mem "${REFINE_MEM_GB}G" --time "$h:00:00" "${bb[@]}" "${dep[@]}"
       --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
       --wrap "${JOBDRY}bash $TOP/scripts/csc/run_refine.sh $s $work")
  if [ $DRY -eq 1 ]; then printf '%q ' "${cmd[@]}"; echo; id=DRY$k
  else id=$("${cmd[@]}"); id=${id%%;*}; record refine "$s" samples "$id" "$h" "$REFINE_MEM_GB" "$disk"
    record_sbatch "$id" refine "$s" "${cmd[@]}"; echo "submitted $s: job $id ($h h)"; fi
  ids+=("$id"); k=$((k + 1))
done
left=$((n_todo - ${#todo[@]}))
echo "$BATCH: ${#todo[@]} refinement job(s) $([ $DRY -eq 1 ] && echo listed || echo submitted), $left left (limit $MAX at once)"

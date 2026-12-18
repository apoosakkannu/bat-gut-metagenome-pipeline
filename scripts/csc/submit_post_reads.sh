#!/usr/bin/env bash
# Submit patch 5's per-sample jobs (scripts/csc/run_post_reads.sh): Kraken2 PlusPF + Bracken on the kept host-free
# reads, and the read-supported reads. One small-partition job per sample, 8 cores (config.yaml reads_profile.threads),
# 128 GiB (SAMPLE_MEM: the PlusPF hash is 103.4 GiB), time limit from the sheet's gbp (below). Order: smallest first,
# deep_last samples last (sort_by_size). Before: submit_post.sh <set> post_reads_prepare (the read-supported samples).
# After all: submit_post.sh <set> post_reads_tables.
#   bash scripts/csc/submit_post_reads.sh <batch|ALL> [--i-approve B|ALL] [--sample S]... [--dry]
#   --dry: per sample the sbatch command, expected hours and CPU BU, the total, and `snakemake -n` of the first sample.
# Expected hours = 0.2 (hash load + Bracken) + 0.11 h per Gbp of the sheet's gbp (raw; host-free is less): the first
# manuscript's Kraken2 main + summary at 160 s/Gbp (Standard-16, 8 threads) taken twice for PlusPF (not measured), plus
# KMA of three databases at 86 s/Gbp (read_supported_taxonomy benchmarks). Limit = max(1, 2 x expected + 0.5) h.
# UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: submit_post_reads.sh <batch|ALL> [--i-approve B|ALL] [--sample S]... [--dry]"
B=$1; shift; parse_common_args "$@"
check_batch "$B" "${APPROVALS[@]}"
DRY=0; for x in "${EXTRA[@]}"; do case $x in --dry) DRY=1 ;; *) die "unknown option $x" ;; esac; done
CORES=8; MEM=${SAMPLE_MEM%G}
mkdir -p "$TOP/logs/public_bats_csc/slurm"
rate=$(rate_bu "$CORES" "$MEM" 0); total=0; jobs=()
for s in $(selected_samples "$B" | sort_by_size); do
  g=$(sample_field "$s" gbp); [[ $g =~ ^[0-9.]+$ ]] || die "no gbp for $s in $SHEET"
  read -r exp lim <<< "$(awk -v g="$g" 'BEGIN { e = 0.2 + 0.11 * g; l = 2 * e + 0.5; if (l < 1) l = 1; printf "%.2f %d", e, l + 0.999 }')"
  bu=$(awk -v e="$exp" -v r="$rate" 'BEGIN { printf "%.1f", e * r }')
  total=$(awk -v t="$total" -v b="$bu" 'BEGIN { printf "%.1f", t + b }'); jobs+=("$s $g $exp $lim $bu")
done
[ ${#jobs[@]} -gt 0 ] || die "no samples"
echo "${#jobs[@]} samples, expected $total CPU BU ($rate CPU BU/h each; x $BUDGET_FACTOR = $(awk -v t="$total" -v f="$BUDGET_FACTOR" 'BEGIN{printf "%.0f", t*f}'))"
[ $DRY -eq 1 ] || budget_guard "$total" "post reads $B"
for j in "${jobs[@]}"; do
  read -r s g exp lim bu <<< "$j"
  cmd=(sbatch --parsable --job-name "pbcsc_post_reads_$s" --account="$PROJECT" --partition=small --nodes 1 --ntasks 1
       --cpus-per-task "$CORES" --mem "${MEM}G" --time "$lim:00:00" --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
       --wrap "cd $TOP && bash scripts/csc/run_post_reads.sh $B $s")
  if [ $DRY -eq 1 ]; then echo "$s gbp=$g expected=${exp}h limit=${lim}h ${bu} CPU BU"; [ "$j" = "${jobs[0]}" ] && { printf '  %q' "${cmd[@]}"; echo; }
  else jid=$("${cmd[@]}"); jid=${jid%%;*}; record post_reads "$B:$s" main "$jid" "$lim" "$MEM" 0; echo "submitted $s: job $jid"; fi
done
[ $DRY -eq 1 ] && bash "$TOP/scripts/csc/run_post_reads.sh" "$B" "${jobs[0]%% *}" --dry
exit 0

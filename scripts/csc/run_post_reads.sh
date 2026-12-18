#!/usr/bin/env bash
# Slurm job of patch 5 (docs/csc/post/p5_reads.md): Kraken2 + Bracken on ONE sample's kept host-free reads, and the
# read-supported reads of that sample (KMA with the fragment file, Kraken2 on them) when the set's runs.txt lists it.
# Only the per-sample rules of scripts/csc/post/rules/p5_reads.smk may run here (--allowed-rules): nothing else of the
# set, and nothing of a sample, screens, function or GTDB-Tk job.
#   run_post_reads.sh <batch|ALL> <sample> [--dry]
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 2 ] || die "usage: run_post_reads.sh <batch|ALL> <sample> [--dry]"
B=$1; S=$2; DRY=${3:-}
cd "$TOP"
source scripts/csc/env_setup.sh
batch_samples "$B" | grep -qx "$S" || die "sample $S is not in set $B"
mkdir -p "$RESULTS/run"
RT=$RESULTS/run/post_reads_${B}_$S.runtime.yaml
printf "post_set:\n  name: %s\n  db_root: %s\n  samples: ['%s']\n" "$B" "$DB_ROOT" "$S" > "$RT"
ALLOWED=(post_reads_inputs post_reads_kraken2 post_reads_bracken post_rst_kma post_rst_reads post_rst_kraken2 post_reads_sample)
ARGS=(-s scripts/csc/Snakefile_post post_reads_sample --workflow-profile config/csc/profile
      --configfile config/config.yaml config/csc/csc.yaml config/csc/post.yaml "$RT" --allowed-rules "${ALLOWED[@]}"
      --cores "${SLURM_CPUS_PER_TASK:-8}" --nolock)
if [ "$DRY" = --dry ]; then snakemake "${ARGS[@]}" -n --quiet rules; else snakemake "${ARGS[@]}"; fi

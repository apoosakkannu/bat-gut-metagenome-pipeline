#!/usr/bin/env bash
# Slurm job (or a dry run on the login node): the set-level steps of the second paper on the finished CSC results
# (scripts/csc/Snakefile_post, docs/csc/post/README.md). Reads the sample, screens, tables, function and GTDB-Tk results
# of one set and writes only results/public_bats_csc/post/ (and logs/public_bats_csc/post/). Runs no sample, screens,
# function or GTDB-Tk step and changes none of their files.
# usage: run_post.sh <batch|ALL> <target> [--dry]
#   targets: post_resistance_draft (patch 1, up to the MEGARes review list), post_resistance (patch 1), and the targets
#   of the later patches' rule files (scripts/csc/post/rules/*.smk).
#   --dry: `snakemake -n` (no job, nothing written except the runtime file under results/public_bats_csc/run/).
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 2 ] || die "usage: run_post.sh <batch|ALL> <target> [--dry]"
B=$1; TARGET=$2; DRY=${3:-}
cd "$TOP"
source scripts/csc/env_setup.sh
mkdir -p "$RESULTS/run"
RT=$RESULTS/run/post_$B.runtime.yaml
{ printf 'post_set:\n  name: %s\n  db_root: %s\n  samples: [' "$B" "$DB_ROOT"
  batch_samples "$B" | sed "s/.*/'&'/" | paste -sd, - | sed 's/,/, /g'; printf ']\n'; } > "$RT"
ARGS=(-s scripts/csc/Snakefile_post "$TARGET" --workflow-profile config/csc/profile
      --configfile config/config.yaml config/csc/csc.yaml config/csc/post.yaml "$RT"
      --cores "${SLURM_CPUS_PER_TASK:-1}" --nolock)
if [ "$DRY" = --dry ]; then
  snakemake "${ARGS[@]}" -n --quiet rules
else
  bash scripts/csc/write_versions.sh "post:$B:$TARGET:${SLURM_JOB_ID:-local}" > /dev/null || true
  snakemake "${ARGS[@]}"
fi

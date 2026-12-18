#!/usr/bin/env bash
# Slurm job (or a dry run): several set-level targets of the second paper in ONE Snakemake call (scripts/csc/Snakefile_post),
# so Snakemake runs their independent rules side by side and never two copies of a shared rule. Used by submit_redo.sh
# (docs/csc/redo_parallel.md); run_post.sh stays for single targets.
# Differs from run_post.sh only in: any number of targets, and its own runtime file per job
# (run/post_<set>.<job id>.runtime.yaml, written to a temporary name and moved), so jobs starting at the same moment
# never read each other's half-written file. Never run two jobs whose plans share a rule in the same results folder:
# with --nolock and rerun-incomplete, the second would delete and remake the first one's files.
# usage: run_post_targets.sh <batch|ALL> <target>... [--dry]
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 2 ] || die "usage: run_post_targets.sh <batch|ALL> <target>... [--dry]"
B=$1; shift; DRY=0; T=()
for x in "$@"; do case $x in --dry) DRY=1 ;; post_*) T+=("$x") ;; *) die "not a post target: $x" ;; esac; done
[ ${#T[@]} -gt 0 ] || die "no target"
cd "$TOP"
source scripts/csc/env_setup.sh
mkdir -p "$RESULTS/run"
RT=$RESULTS/run/post_$B.${SLURM_JOB_ID:-$$}.runtime.yaml
{ printf 'post_set:\n  name: %s\n  db_root: %s\n  samples: [' "$B" "$DB_ROOT"
  batch_samples "$B" | sed "s/.*/'&'/" | paste -sd, - | sed 's/,/, /g'; printf ']\n'; } > "$RT.part"
mv "$RT.part" "$RT"
ARGS=(-s scripts/csc/Snakefile_post "${T[@]}" --workflow-profile config/csc/profile
      --configfile config/config.yaml config/csc/csc.yaml config/csc/post.yaml "$RT"
      --cores "${SLURM_CPUS_PER_TASK:-1}" --nolock)
if [ $DRY -eq 1 ]; then
  snakemake "${ARGS[@]}" -n --quiet rules
else
  bash scripts/csc/write_versions.sh "post:$B:$(IFS=+; echo "${T[*]}"):${SLURM_JOB_ID:-local}" > /dev/null || true
  snakemake "${ARGS[@]}"
fi

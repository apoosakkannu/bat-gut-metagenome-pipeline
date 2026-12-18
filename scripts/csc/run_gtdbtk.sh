#!/usr/bin/env bash
# Slurm job: GTDB-Tk 2.7.2 (module py-gtdbtk/2.7.2) with the CSC copy of GTDB R232 on the refined bins of finished
# samples, written to results/public_bats_csc/<samples>/<s>/gtdbtk/gtdbtk.summary.tsv.
# usage (inside the job): run_gtdbtk.sh <batch|ALL> <sample>[,<sample>...] [--no-host-removal] [--set]
#   default: rule public_bats_gtdbtk, one classify_wf per sample (single batches, the tests)
#   --set:   rule csc_gtdbtk_set, ONE classify_wf over all bins of the listed samples (the whole set, ALL or
#            ALL_deep_last); samples without a summary.tsv at the start of the job (a sample job it waited for failed
#            or timed out) are left out and listed in results/public_bats_csc/gtdbtk_set/<set>/left_out.txt
# UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
B=$1; LIST=$2; shift 2; SUB=samples; SET=0; export CSC_HOST_REMOVAL=1
for x in "$@"; do case $x in --no-host-removal) SUB=samples_nohost; CSC_HOST_REMOVAL=0 ;; --set) SET=1 ;; *) die "unknown option $x" ;; esac; done
cd "$TOP"
if [ $SET -eq 1 ]; then
  TAG0=""; [ "$SUB" = samples_nohost ] && TAG0=_nohost
  keep=(); out=(); for s in ${LIST//,/ }; do
    if [ -s "$RESULTS/$SUB/$s/summary.tsv" ]; then keep+=("$s"); else out+=("$s"); fi; done
  mkdir -p "$RESULTS/gtdbtk_set/$B$TAG0"
  printf '%s\n' "${out[@]}" | grep . > "$RESULTS/gtdbtk_set/$B$TAG0/left_out.txt" || true
  echo "GTDB-Tk set $B$TAG0: ${#keep[@]} samples with a summary.tsv, ${#out[@]} left out (no summary.tsv: ${out[*]:-none})"
  [ ${#keep[@]} -gt 0 ] || die "no sample of set $B$TAG0 has a summary.tsv"
  LIST=$(IFS=,; echo "${keep[*]}")
fi
# No module in this shell: gtdbtk starts through scripts/csc/bin/modtool with `module purge` and only
# bio-apps/v202603 + py-gtdbtk/2.7.2 (GTDBTK_MODULE). GTDBTK_DATA_PATH = the CSC copy of R232 (route.env).
source scripts/csc/env_setup.sh
[ -d "$GTDBTK_DATA_PATH" ] || die "GTDBTK_DATA_PATH $GTDBTK_DATA_PATH is not a folder"
RT=$RESULTS/run/gtdbtk_$B.$SUB.runtime.yaml
bash scripts/csc/write_runtime_config.sh "$RT" "${TMPDIR:-/tmp}/gtdbtk_work" "$LIST" > /dev/null
bash scripts/csc/write_versions.sh "gtdbtk:$B:${SLURM_JOB_ID:-local}" > /dev/null || true
if [ $SET -eq 1 ]; then
  TAG=""; [ "$SUB" = samples_nohost ] && TAG=_nohost
  printf 'csc_set:\n  name: %s\n  tag: "%s"\n  samples: [%s]\n' "$B" "$TAG" "$(echo "$LIST" | tr ',' '\n' | sed "s/.*/'&'/" | paste -sd, - | sed 's/,/, /g')" >> "$RT"
  T=("$RESULTS/gtdbtk_set/$B$TAG/gtdbtk.summary.tsv" --set-threads "csc_gtdbtk_set=${SLURM_CPUS_PER_TASK:-16}"); RULE=csc_gtdbtk_set
else
  T=(); for s in ${LIST//,/ }; do T+=("$RESULTS/$SUB/$s/gtdbtk/gtdbtk.summary.tsv"); done; RULE=public_bats_gtdbtk
fi
snakemake -s scripts/csc/Snakefile "${T[@]}" --workflow-profile config/csc/profile \
  --configfile config/config.yaml config/csc/csc.yaml "$RT" \
  --allowed-rules "$RULE" --cores "${SLURM_CPUS_PER_TASK:-8}" --resources mem_mb=120000 --nolock

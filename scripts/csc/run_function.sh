#!/usr/bin/env bash
# Slurm job: the function steps of the CSC route (scripts/csc/rules/function_screens.smk), written under
# results/public_bats_csc/function/.
# usage (inside the job):
#   run_function.sh <sample>                        contigs (set B >= 500 bp) + bin gene calls of ONE sample (target
#                                                   csc_function_screens); needs the sample job, and the plant screens'
#                                                   gene calls (made here if missing)
#   run_function.sh --set <batch|ALL> <s1,s2,...>   eggNOG, KEGG modules, funcgen tables and the function catalogue
#                                                   over all bins of the listed samples (target csc_function_set);
#                                                   needs their per-sample function jobs and the set's GTDB-Tk tables
# UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
cd "$TOP"
source scripts/csc/env_setup.sh
[ -d "$EGGNOG_DATA_DIR" ] || die "EGGNOG_DATA_DIR $EGGNOG_DATA_DIR is not a folder"
mkdir -p "$RESULTS/run"
if [ "${1:-}" = --set ]; then
  B=$2; LIST=$3
  RT=$RESULTS/run/function_set_$B.runtime.yaml
  bash scripts/csc/write_runtime_config.sh "$RT" "${TMPDIR:-/tmp}/function_work" "$LIST" > /dev/null
  printf 'csc_function_set:\n  name: %s\n  tag: ""\n  samples: [%s]\n' "$B" \
    "$(echo "$LIST" | tr ',' '\n' | sed "s/.*/'&'/" | paste -sd, - | sed 's/,/, /g')" >> "$RT"
  TARGET=csc_function_set; NAME="function_set:$B"
else
  S=$1
  [ -s "$RESULTS/samples/$S/summary.tsv" ] || die "the sample job of $S has not finished"
  RT=$RESULTS/run/$S.function.runtime.yaml
  bash scripts/csc/write_runtime_config.sh "$RT" "${TMPDIR:-/tmp}/function_work" "$S" > /dev/null
  TARGET=csc_function_screens; NAME="function:$S"
fi
bash scripts/csc/write_versions.sh "$NAME:${SLURM_JOB_ID:-local}" > /dev/null || true
# Local copy of the eggNOG database on the node's disk (opt-in: FUNCTION_LOCAL_DB=1 or the file ~/fn_local_db.on).
# Only the four files diamond mode reads; the runtime config of this job points to the copy, versions keep the original.
if [ "${FUNCTION_LOCAL_DB:-0}" = 1 ] || [ -e "$HOME/fn_local_db.on" ]; then
  LDB="${TMPDIR:-/tmp}/eggnog_local"; mkdir -p "$LDB"; t0=$(date +%s)
  for f in eggnog.db eggnog_proteins.dmnd eggnog.taxa.db eggnog.taxa.db.traverse.pkl; do
    cp "$EGGNOG_DATA_DIR/$f" "$LDB/$f"
    [ "$(stat -c %s "$EGGNOG_DATA_DIR/$f")" = "$(stat -c %s "$LDB/$f")" ] || die "copy of $f is incomplete"
  done
  sed -i "s#^\(  eggnog_data_dir: \).*#\1$LDB#" "$RT"
  echo "eggNOG database copied to $LDB in $(( $(date +%s)-t0 )) s"
fi
# Snakemake's memory budget = the job's memory (SLURM_MEM_PER_NODE, MB) minus 2 GB; eggNOG declares
# funcgen.eggnog_mem_mb (40000), so one eggNOG-mapper runs at a time.
MEM_MB=$(( ${SLURM_MEM_PER_NODE:-$(( ${FUNCTION_MEM%G} * 1024 ))} - 2048 ))
# Only the function rules (and the plant screens' gene calls, if the screens job has not made them): nothing of the
# sample job is ever re-run here; a missing input stops the job instead.
ALLOWED=(public_bat_plant_genes csc_function_contig_select csc_function_contig_eggnog csc_function_contig_tables
         csc_function_bin_genes csc_function_screens csc_function_set_inputs csc_function_set_eggnog csc_function_set_kegg
         csc_function_set_tables csc_function_set)
# FUNCTION_SET_EGGNOG_THREADS (submit_redo.sh: 32): eggNOG-mapper --cpu of the set job instead of csc_function.threads.
THR=(); [ -n "${FUNCTION_SET_EGGNOG_THREADS:-}" ] && [ "$TARGET" = csc_function_set ] \
  && THR=(--set-threads "csc_function_set_eggnog=$FUNCTION_SET_EGGNOG_THREADS")
snakemake -s scripts/csc/Snakefile "$TARGET" --workflow-profile config/csc/profile \
  --configfile config/config.yaml config/csc/csc.yaml "$RT" --allowed-rules "${ALLOWED[@]}" "${THR[@]}" \
  --cores "${SLURM_CPUS_PER_TASK:-$FUNCTION_CORES}" --resources mem_mb="$MEM_MB" --nolock

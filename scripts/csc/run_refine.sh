#!/usr/bin/env bash
# Slurm job of ONE sample (submitted by submit_refine.sh, or an array task of submit_redo.sh): metaWRAP refinement again
# on the sample's existing MetaBAT2, MaxBin2 and CONCOCT bins, then CheckM2, the sample's summary.tsv, its plant marker
# tables (markers_by_bin.tsv) and the gene calls of its refined bins (function/runs/<s>/bins/, read by the set job).
# Why: with MetaBAT2 2.18 headers metaWRAP kept MetaBAT2 bins beside their refined versions (fix 8427e92, 12 Dec 2026,
# docs/csc/refine_rerun.md). Nothing before the refinement is run again: no download, assembly, mapping or binner.
# usage (inside the job): run_refine.sh <sample> <work dir>
#   <work dir>: the job's node-local disk (--bb, /sbf/data/work) or a scratch folder. metaWRAP's and CheckM1's
#   temporary files (bin set copies, CheckM folders per bin; ~10-15k files) and CheckM2's work folder go there, and
#   TMPDIR too; nothing temporary is written under the project's scratch results.
# Guards: --allowed-rules lists the only rules that may run (any other rule's outputs count as plain existing files, so
# an mtime change upstream, e.g. conda_envs/samtools.path rewritten by a later sample job, cannot pull the mapping,
# binning or download back into the plan); --forcerun runs the refinement even though its output folder exists;
# workflow/scripts/binning_refinement.sh fails if two refined bins share a contig.
set -euo pipefail
source "$(dirname "$0")/common.sh"
S=$1; WORK=$2
export CSC_HOST_REMOVAL=1
cd "$TOP"
mkdir -p "$WORK/tmp"; export TMPDIR=$WORK/tmp
source scripts/csc/env_setup.sh
mkdir -p "$RESULTS/run"
D=$RESULTS/samples/$S
[ -d "$D/bins/metabat2" ] && [ -d "$D/bins/maxbin2" ] && [ -d "$D/bins/concoct" ] \
  || die "$S: binner folders missing under $D/bins (the sample job must have finished binning)"
[ -s "$D/summary.tsv" ] || die "$S: no $D/summary.tsv (the sample job has not finished; use submit_samples.sh)"
RT=$RESULTS/run/$S.refine.runtime.yaml
bash scripts/csc/write_runtime_config.sh "$RT" "$WORK" "$S" > /dev/null
bash scripts/csc/write_versions.sh "refine:$S:${SLURM_JOB_ID:-local}" > /dev/null || true
MEM_MB=$(( ${SLURM_MEM_PER_NODE:-49152} - 2048 ))
SMK=(-s scripts/csc/Snakefile --workflow-profile config/csc/profile --configfile config/config.yaml config/csc/csc.yaml "$RT"
     --cores "${SLURM_CPUS_PER_TASK:-16}" --resources mem_mb="$MEM_MB" --nolock ${REFINE_DRY:+-n})
# Step 1: refinement, CheckM2, summary.tsv, and the gene calls of the refined bins (funcgen_genes, rule
# csc_function_bin_genes: inputs refined_bins/ + refined_bins.checkm2.tsv, so it runs after CheckM2; the function set job
# would otherwise make them for all samples one after another; the contig function outputs are not in this plan).
# Targets FIRST: --forcerun and --allowed-rules take every word up to the next option.
snakemake "$D/summary.tsv" "$RESULTS/function/runs/$S/bins/genes.tsv" --forcerun public_bats_binning_refinement \
  --allowed-rules public_bats_binning_refinement public_bats_binning_checkm2 public_bats_summary_base csc_public_bats_summary \
  csc_function_bin_genes "${SMK[@]}"
# Step 2, a separate call: public_bat_plant_tables reads refined_bins/ and refined_bins.checkm2.tsv by path, not as
# inputs (plant_screens.smk), so in one call Snakemake may start it before CheckM2 has written the new table. Only when
# the sample's plant screens exist (main screens job).
if [ -e "$RESULTS/plant_screens/runs/$S/.sample_done" ]; then
  snakemake "$RESULTS/plant_screens/runs/$S/.sample_done" --forcerun public_bat_plant_tables \
    --allowed-rules public_bat_plant_tables "${SMK[@]}"
fi
[ -n "${REFINE_DRY:-}" ] && exit 0
# The refined bins must not share a contig (binning_refinement.sh checks it too; this line is the job's record).
# (find, not a glob: an animal without bins has an empty folder, and `cat *.fa` would fail under pipefail)
n=$(find "$D/bins/refined_bins" -maxdepth 1 -name '*.fa' -exec cat {} + | awk '/^>/ {print $1}' | sort | uniq -d | wc -l)
b=$(find "$D/bins/refined_bins" -maxdepth 1 -name '*.fa' | wc -l)
echo "refine $S: $b refined bins, $n contigs in more than one bin"
[ "$n" -eq 0 ] || die "$S: $n contigs in more than one refined bin"

#!/usr/bin/env bash
# Slurm job of ONE sample (submitted by submit_samples.sh): download, fastp, MEGAHIT, mapping, Kraken2 labels, the
# three binners, metaWRAP refinement and CheckM2, written to results/public_bats_csc/samples/<sample>/.
# usage (inside the job): run_sample.sh <sample> <work dir> [--no-host-removal]
# With host removal (default) the fastp-cleaned pairs go through bowtie2 against the sample's combined bat + human
# index first (scripts/csc/rules/host_removal.smk); --no-host-removal is the comparison run of the test plan and
# writes to results/public_bats_csc/samples_nohost/<sample>/.
# The quality-filtered reads are copied to KEEP_READS/<sample>/ before they are deleted, for the screens
# (only when the screens patch is applied; see docs/csc/screens_for_public_bats.patch). UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
S=$1; WORK=$2; MODE=${3:-}
export CSC_HOST_REMOVAL=1; SUB=samples
[ "$MODE" = --no-host-removal ] && { CSC_HOST_REMOVAL=0; SUB=samples_nohost; }
cd "$TOP"
# Shared-node jobs have only 20 GiB of local disk ($TMPDIR); temporary files go to the requested work disk instead.
mkdir -p "$WORK/tmp"; export TMPDIR=$WORK/tmp
source scripts/csc/env_setup.sh
mkdir -p "$WORK" "$RESULTS/run" "$RESULTS/conda_envs"
# public_bats_map finds samtools through this file (written by a conda rule on the workstation). Here it points to
# scripts/csc, so the rule runs scripts/csc/bin/samtools (modtool: only the samtools module).
dirname "$(dirname "$(command -v samtools)")" > "$RESULTS/conda_envs/samtools.path"
RT=$RESULTS/run/$S.$SUB.runtime.yaml
bash scripts/csc/write_runtime_config.sh "$RT" "$WORK" "$S" > /dev/null
bash scripts/csc/write_versions.sh "sample:$S:${SLURM_JOB_ID:-local}" > /dev/null || true
TARGETS=("$RESULTS/$SUB/$S/summary.tsv")
# With the screens patch applied, also keep the quality-filtered reads (rule public_bats_keep_reads).
if [ -f workflow/rules/public_bat_screens.smk ]; then
  TARGETS+=("$KEEP_READS/$S/${S}_hostfree_1.fastq.gz" "$KEEP_READS/$S/${S}_hostfree_2.fastq.gz")
  echo "public_bat_screens: {keep_dir: $KEEP_READS}" > "$RESULTS/run/$S.keep.yaml"; KEEPCFG=("$RESULTS/run/$S.keep.yaml")
else KEEPCFG=(); fi
# Snakemake's memory budget = the job's memory (SLURM_MEM_PER_NODE, MB) minus 2 GB; Kraken2 declares 125000 MB
# (reads_profile.kraken2_mem_mb in csc.yaml), so no other rule runs beside it while hash.k2d (103.4 GiB) is in memory.
MEM_MB=$(( ${SLURM_MEM_PER_NODE:-$(( ${SAMPLE_MEM%G} * 1024 ))} - 2048 ))
snakemake -s scripts/csc/Snakefile "${TARGETS[@]}" \
  --workflow-profile config/csc/profile \
  --configfile config/config.yaml config/csc/csc.yaml "$RT" "${KEEPCFG[@]}" \
  --cores "${SLURM_CPUS_PER_TASK:-16}" --resources mem_mb="$MEM_MB" download_slots=1 --nolock

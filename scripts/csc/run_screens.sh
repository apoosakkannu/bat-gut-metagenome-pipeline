#!/usr/bin/env bash
# Slurm job (screens patch only): the Stage 3b/3c/3f resistance and virulence screens of ONE public bat sample,
# on its kept quality-filtered reads (KEEP_READS/<s>/) and its contigs, written under results/public_bats_csc/.
# usage (inside the job): run_screens.sh <sample> [--short-contigs]      UNTESTED on CSC.
#   --short-contigs (optional since 2026-12-04): supporting information only - the contig screens on the sample's contigs of 200-499 bp, written to
#   results/public_bats_csc/si_contigs_200_499/ (separate results, logs and benchmarks folders; not in the main tables).
set -euo pipefail
source "$(dirname "$0")/common.sh"
S=$1; SHORT=0; [ "${2:-}" = --short-contigs ] && SHORT=1; cd "$TOP"
[ -f workflow/rules/public_bat_screens.smk ] || die "the screens patch is not applied"
[ -s "$KEEP_READS/$S/${S}_hostfree_1.fastq.gz" ] || die "no kept reads for $S (run the sample job with the patch applied)"
source scripts/csc/env_setup.sh
mkdir -p "$RESULTS/run" "$RESULTS/conda_envs"
dirname "$(dirname "$(command -v samtools)")" > "$RESULTS/conda_envs/samtools.path"
dirname "$(dirname "$(command -v seqkit)")" > "$RESULTS/conda_envs/seqkit.path"
SI=$RESULTS/si_contigs_200_499
if [ $SHORT -eq 1 ]; then mkdir -p "$SI/conda_envs"; cp "$RESULTS"/conda_envs/*.path "$SI/conda_envs/"; fi
# databases.yaml with databases_dir = DB_ROOT (the file of the first manuscript stays unchanged)
sed "s|^databases_dir: .*|databases_dir: $DB_ROOT|" config/databases.yaml > "$RESULTS/run/databases.yaml"
# PHI-base: the FASTA of setup_databases.sh (2026-11-23; rule virulence_phibase_subset reads it through config/csc/csc.yaml
# virulence.phibase.fasta), recorded in the copy with its sha256 from RECORD.tsv; the table stays 2026-03-25.
PHI=phi-base_v4-19_2026-11-23.fas; [ -s "$DB_ROOT/phibase/$PHI" ] || die "no $DB_ROOT/phibase/$PHI (setup_databases.sh phibase)"
PHI_SHA=$(awk -F'\t' -v f="$PHI" '$1==f {s=$2} END {print s}' "$DB_ROOT/phibase/RECORD.tsv" 2> /dev/null || true)
sed -i "/^  phibase:/,/^  [a-z]/{s|phi-base_v4-19_2026-03-01.fas|$PHI|g; s|^    release_date: .*|    release_date: '2026-11-23'|
  s|^    fasta_sha256: .*|    fasta_sha256: ${PHI_SHA:-not recorded}|; s|^    size_bytes: .*|    size_bytes: $(stat -c %s "$DB_ROOT/phibase/$PHI")|
  s|^    sequences: .*|    sequences: $(grep -c '^>' "$DB_ROOT/phibase/$PHI" || true)|}" "$RESULTS/run/databases.yaml"
RT=$RESULTS/run/$S.screens$([ $SHORT -eq 1 ] && echo _short || true).runtime.yaml
bash scripts/csc/write_runtime_config.sh "$RT" "${TMPDIR:-/tmp}/screens_work" "$S" > /dev/null
cat >> "$RT" <<YAML
databases_file: $RESULTS/run/databases.yaml
public_bat_screens:
  keep_dir: $KEEP_READS
YAML
# SCREENS_KRAKEN2=sample (route.env): the contig screens reuse the sample job's Kraken2 lines (public_bat_screen_kraken2)
case ${SCREENS_KRAKEN2:-rerun} in sample) echo "  kraken2_from_sample: true" >> "$RT" ;; rerun) ;;
  *) die "SCREENS_KRAKEN2 must be rerun or sample (got $SCREENS_KRAKEN2)" ;; esac
TARGET=public_bat_screens
if [ $SHORT -eq 1 ]; then
  # contigs from the main samples folder, kept in the 200-499 bp range; everything written under $SI
  cat >> "$RT" <<YAML
  contigs_dir: $TOP/$RESULTS/samples
  min_contig_length: 200
  max_contig_length: 499
paths:
  results_dir: $SI
  logs_dir: logs/public_bats_csc/si_contigs_200_499
  benchmarks_dir: benchmarks/public_bats_csc/si_contigs_200_499
YAML
  TARGET=public_bat_short_contig_screens
fi
# reads_profile.hostfree_dirs must list KEEP_READS; the first manuscript's folders do not exist on CSC.
sed -i "s|^reads_profile:|reads_profile:\n  hostfree_dirs: [$KEEP_READS]|" "$RT"
bash scripts/csc/write_versions.sh "screens:$S:${SLURM_JOB_ID:-local}" > /dev/null || true
# Snakemake's memory budget = the job's memory (SLURM_MEM_PER_NODE, MB) minus 2 GB. The main screens job has 128 GiB
# because public_bat_assembly_kraken2 (PlusPF, hash.k2d 103.4 GiB, 125000 MB declared) runs in it; nothing runs beside it.
# With SCREENS_KRAKEN2=sample no Kraken2 runs here and submit_screens.sh asks for SCREENS_MEM_SAMPLE_K2 instead.
MEM_MB=$(( ${SLURM_MEM_PER_NODE:-49152} - 2048 ))
snakemake -s scripts/csc/Snakefile "$TARGET" --workflow-profile config/csc/profile \
  --configfile config/config.yaml config/csc/csc.yaml "$RT" \
  --cores "${SLURM_CPUS_PER_TASK:-8}" --resources mem_mb="$MEM_MB" --nolock

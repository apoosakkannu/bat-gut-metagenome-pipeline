#!/usr/bin/env bash
# Test of the "no contig reached the binning length" case on a real sample's files (ERR15951188, batch G: 15,368 read
# pairs, 3 Mbp; its CONCOCT step failed with EmptyDataError, 2026-12-06). A sandbox copy of the repository runs the
# binning steps of the sample job from its finished files (contigs, depth table, fastp, Kraken2 labels, flagstat, host
# removal counts) with the real binners: binning_contigs, MetaBAT2, MaxBin2, CONCOCT, metaWRAP, CheckM2, the binners'
# status and summary.tsv. Expected: each binner writes "no contigs >= 1500 bp", binners_status.tsv says
# "no contigs of binning length", CheckM2 writes a header-only table and summary.tsv has no_bins = yes.
# Nothing in the repository's results/ changes. Login node or `test` partition, about a minute; not a Slurm job itself.
# The BAM of the sample job is gone (temporary, job-local disk); the binners do not read it when no contig is long
# enough, so empty placeholders stand in for it.
# usage: bash scripts/csc/test_no_long_contigs.sh [<sample> [<sandbox dir>]]      (default ERR15951188)
set -euo pipefail
source "$(dirname "$0")/common.sh"
S=${1:-ERR15951188}; SB=${2:-${TMPDIR:-/tmp}/csc_no_long_contigs_test}
SRC=$TOP/$RESULTS/samples/$S
for f in "$S.contigs.fa" bins/depth.txt fastp.json download.tsv contig_labels.tsv.gz flagstat.txt; do
  [ -s "$SRC/$f" ] || die "no $SRC/$f (the sample job writes it before binning)"; done
rm -rf "$SB"; mkdir -p "$SB/repo" "$SB/work/w/map/$S" "$SB/work/checkm1" "$SB/work/host_index"
tar -C "$TOP" --exclude=./results --exclude=./logs --exclude=./benchmarks --exclude=./.snakemake --exclude=./.git \
  -cf - . | tar -C "$SB/repo" -xf -
cd "$SB/repo"
D=$RESULTS/samples/$S; mkdir -p "$D/bins"
for f in "$S.contigs.fa" megahit.log bins/depth.txt fastp.json download.tsv contig_labels.tsv.gz flagstat.txt \
         coverage.tsv.gz host_removal_counts.tsv; do if [ -e "$SRC/$f" ]; then cp "$SRC/$f" "$D/$f"; fi; done
[ -s "$D/host_removal_counts.tsv" ] && HOST=true || HOST=false
touch "$SB/work/w/map/$S/$S.bam" "$SB/work/w/map/$S/$S.bam.bai"
ix=$(sample_field "$S" host_index); mkdir -p "$SB/work/host_index/$ix"; touch "$SB/work/host_index/$ix/.done"
find results "$SB/work/w" -type f -exec touch -d '-2 hours' {} +
cat > "$SB/rt.yaml" <<Y
public_bats: {results_name: samples, work_dir: $SB/work/w, run_samples: ['$S']}
binning: {checkm1_data: $DB_ROOT/checkm1, checkm2_db: ${CSC_CHECKM2DB:-/none}}
reads_profile: {kraken2_db: /none}
funcgen: {gtdbtk_data_dir: /none, eggnog_data_dir: /none}
csc_host: {enabled: $HOST, index_root: $SB/work/host_index}
Y
source scripts/csc/env_setup.sh > /dev/null
T=("$D/summary.tsv")
AR=(--allowed-rules public_bats_binning_contigs public_bats_binning_metabat2 public_bats_binning_maxbin2
    public_bats_binning_concoct public_bats_binning_refinement public_bats_binning_checkm2 csc_binning_status
    public_bats_summary_base csc_public_bats_summary)
C=(--workflow-profile config/csc/profile --configfile config/config.yaml config/csc/csc.yaml "$SB/rt.yaml" --cores 4 --nolock)
echo "== $S: $(grep -c '^>' "$D/$S.contigs.fa") contigs, longest $(awk '/^>/{if(l>m)m=l; l=0; next}{l+=length($0)} END{if(l>m)m=l; print m+0}' "$D/$S.contigs.fa") bp"
snakemake -s scripts/csc/Snakefile "${T[@]}" "${AR[@]}" "${C[@]}" > "$SB/run.txt" 2>&1 || { tail -40 "$SB/run.txt"; die "binning steps failed (log $SB/run.txt)"; }
for m in metabat2 maxbin2 concoct; do echo "$m: $(cat "$D/bins/$m/no_contigs.txt" 2>/dev/null || echo "binner ran")"; done
cat "$D/bins/binners_status.tsv"
echo "CheckM2 table: $(wc -l < "$D/bins/refined_bins.checkm2.tsv") line(s)"
nb=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="no_bins") c=i; next} {print $c}' "$D/summary.tsv")
echo "summary.tsv: no_bins = $nb"
[ "$nb" = yes ] || die "no_bins is not yes"
echo "NO-LONG-CONTIGS CHECK PASSES (sandbox $SB)"

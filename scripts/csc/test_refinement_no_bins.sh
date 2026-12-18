#!/usr/bin/env bash
# Test of the "metaWRAP cannot produce refined bins" case on a real sample's files (default SRR14860638, batch J: MetaBAT2
# and MaxBin2 0 bins, CONCOCT 1 bin, 0 good bins in CheckM; longrun job 3747232 failed in public_bats_binning_refinement,
# 2026-12-07). A sandbox copy of the repository runs, from the sample's finished binner folders, the real metaWRAP
# refinement (CheckM 1 of the one bin set), CheckM2, the binners' status and summary.tsv. Expected: the refinement log
# says "only one bin set" (or "no bin passed"), refined_bins/ is empty (only Snakemake's .snakemake_timestamp), the
# CheckM2 table is header-only and summary.tsv has bins = 0, no_bins = yes. Nothing in the repository's results/
# changes; the binners are not run again.
# CheckM 1 needs ~16 GB and takes ~20 min: run it in an interactive or `test` partition shell, not on the login node,
# e.g. srun -A <project> -p test -c 8 --mem 24G -t 0:59:00 bash scripts/csc/test_refinement_no_bins.sh
# The BAM and the binning contigs are temporary files of the sample job; the refinement does not read them, so empty
# placeholders stand in for them.
# usage: bash scripts/csc/test_refinement_no_bins.sh [<sample> [<sandbox dir> [<cores>]]]      (default SRR14860638)
set -euo pipefail
source "$(dirname "$0")/common.sh"
S=${1:-SRR14860638}; SB=${2:-${TMPDIR:-/tmp}/csc_refinement_no_bins_test}; N=${3:-8}
SRC=$TOP/$RESULTS/samples/$S
for f in "$S.contigs.fa" bins/depth.txt bins/metabat2 bins/maxbin2 bins/concoct fastp.json download.tsv \
         contig_labels.tsv.gz flagstat.txt; do
  [ -e "$SRC/$f" ] || die "no $SRC/$f (the sample job writes it before the refinement)"; done
rm -rf "$SB"; mkdir -p "$SB/repo" "$SB/work/w/map/$S" "$SB/work/host_index"
tar -C "$TOP" --exclude=./results --exclude=./logs --exclude=./benchmarks --exclude=./.snakemake --exclude=./.git \
  -cf - . | tar -C "$SB/repo" -xf -
cd "$SB/repo"
D=$RESULTS/samples/$S; mkdir -p "$D/bins"
for f in "$S.contigs.fa" megahit.log bins/depth.txt fastp.json download.tsv contig_labels.tsv.gz flagstat.txt \
         coverage.tsv.gz host_removal_counts.tsv; do if [ -e "$SRC/$f" ]; then cp "$SRC/$f" "$D/$f"; fi; done
for m in metabat2 maxbin2 concoct; do cp -a "$SRC/bins/$m" "$D/bins/$m"; done
[ -s "$D/host_removal_counts.tsv" ] && HOST=true || HOST=false
touch "$SB/work/w/map/$S/$S.bam" "$SB/work/w/map/$S/$S.bam.bai" "$D/bins/contigs.fa" "$D/bins/maxbin2_abund.txt"
ix=$(sample_field "$S" host_index); mkdir -p "$SB/work/host_index/$ix"; touch "$SB/work/host_index/$ix/.done"
find results "$SB/work/w" -type f -exec touch -d '-2 hours' {} +
for m in metabat2 maxbin2 concoct; do find "$D/bins/$m" -exec touch -d '-1 hour' {} +; done
cat > "$SB/rt.yaml" <<Y
public_bats: {results_name: samples, work_dir: $SB/work/w, run_samples: ['$S']}
binning: {checkm1_data: $DB_ROOT/checkm1, checkm2_db: ${CSC_CHECKM2DB:-/none}}
reads_profile: {kraken2_db: /none}
funcgen: {gtdbtk_data_dir: /none, eggnog_data_dir: /none}
csc_host: {enabled: $HOST, index_root: $SB/work/host_index}
Y
source scripts/csc/env_setup.sh > /dev/null
T=("$D/summary.tsv")
AR=(--allowed-rules public_bats_binning_refinement public_bats_binning_checkm2 csc_binning_status
    public_bats_summary_base csc_public_bats_summary)
C=(--workflow-profile config/csc/profile --configfile config/config.yaml config/csc/csc.yaml "$SB/rt.yaml" --cores "$N" --nolock)
cat "$D/bins/metabat2/no_contigs.txt" 2>/dev/null || true
for m in metabat2/:fa maxbin2/:fasta concoct/bins/:fa; do echo "${m%%/*}: $(find "$D/bins/${m%:*}" -maxdepth 1 -name "*.${m#*:}" | wc -l) bins"; done
snakemake -s scripts/csc/Snakefile "${T[@]}" "${AR[@]}" "${C[@]}" > "$SB/run.txt" 2>&1 || { tail -40 "$SB/run.txt"; die "refinement steps failed (log $SB/run.txt)"; }
L=logs/$(basename "$RESULTS")/samples/$S.metawrap.log; [ -s "$L" ] || L=$(find logs -name "$S.metawrap.log" | head -1)
grep -e '^set [ABC] = ' -e '^left out' -e "'good' bins" -e '^only one bin set' -e '^no bin passed' -e '^no refined bins' "$L" || true
cat "$D/bins/binners_status.tsv"
echo "refined_bins/: $(find "$D/bins/refined_bins" -mindepth 1 ! -name .snakemake_timestamp | wc -l) file(s); CheckM2 table: $(wc -l < "$D/bins/refined_bins.checkm2.tsv") line(s)"
read -r b nb why < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {print $h["bins"], $h["no_bins"], $h["no_bins_reason"]}' "$D/summary.tsv")
echo "summary.tsv: bins = $b, no_bins = $nb ($why)"
[ "$b" = 0 ] && [ "$nb" = yes ] || die "bins is not 0 / no_bins is not yes"
[ "$(find "$D/bins/refined_bins" -mindepth 1 ! -name .snakemake_timestamp | wc -l)" = 0 ] || die "refined_bins/ is not empty"
echo "REFINEMENT-NO-BINS CHECK PASSES (sandbox $SB)"

#!/usr/bin/env bash
# Function steps (scripts/csc/rules/function_screens.smk) of ONE sample: what must be there before, and what the function
# jobs must have written after. Login node or test partition; reads only, starts no job.
#   bash scripts/csc/check_function.sh <sample> pre    inputs of the sample job, eggNOG 5.0.2 data, eggNOG-mapper,
#                                                      pyrodigal and kegg-pathways-completeness, and a Snakemake dry run
#   bash scripts/csc/check_function.sh <sample> post   after the sample's function job: outputs and their row counts;
#                                                      and, when the set job of that sample ran, the bin tables
# Exit 0 only when every line is OK.
set -euo pipefail
source "$(dirname "$0")/common.sh"
cd "$TOP"
[ $# -eq 2 ] || die "usage: check_function.sh <sample> pre|post"
S=$1; MODE=$2
fail=0
ok() { printf 'OK    %s\n' "$*"; }
bad() { printf 'FAIL  %s\n' "$*"; fail=1; }
need() { if [ -s "$1" ] || [ -d "$1" ]; then ok "$1"; else bad "missing: $1"; fi; }
rows() { if [[ $1 == *.gz ]]; then gzip -dc "$1" | tail -n +2 | wc -l; else tail -n +2 "$1" | wc -l; fi; }
D=$RESULTS/samples/$S
F=$RESULTS/function/runs/$S

if [ "$MODE" = pre ]; then
  echo "== 1. inputs from the sample job"
  for f in "$D/summary.tsv" "$D/$S.contigs.fa" "$D/kraken2/report.txt" "$D/kraken2/contigs.tsv.gz" \
           "$D/contig_labels.tsv.gz" "$D/coverage.tsv.gz" "$D/bins/refined_bins" "$D/bins/refined_bins.checkm2.tsv"; do
    need "$f"; done
  echo "== 2. definitions (tracked in the repository)"
  for f in config/function_catalogue.tsv results/contig_function_counts/counts_by_sample.tsv \
           results/plant_association/plant_association_definitions.tsv; do need "$f"; done
  echo "== 3. eggNOG 5.0.2 data and tools"
  source scripts/csc/env_setup.sh
  for f in eggnog.db eggnog_proteins.dmnd eggnog.taxa.db; do need "$EGGNOG_DATA_DIR/$f"; done
  if v=$(scripts/csc/bin/emapper.py --version 2>&1 | grep -i emapper | tail -1); then
    ok "$v (module eggnog-mapper; first manuscript 2.1.13 + DIAMOND 2.1.10)"; else bad "emapper.py: $v"; fi
  if v=$("$ENV_ROOT/pyrodigal/bin/python" -c 'import pyrodigal; print(pyrodigal.__version__)' 2>&1); then
    ok "pyrodigal $v (first manuscript 3.7.1)"; else bad "pyrodigal: $v"; fi
  if v=$(scripts/csc/bin/hostexec --which give_completeness 2>&1) && [ "$v" != "not found" ]; then
    ok "give_completeness: $v (Tykky kegg_completeness, kegg-pathways-completeness 1.4.4)"
  else bad "give_completeness not found: bash scripts/csc/build_software.sh kegg_completeness"; fi
  echo "== 4. Snakemake dry run of the function rules for $S"
  RT=$(mktemp "${TMPDIR:-/tmp}/function_check.XXXXXX.yaml")
  bash scripts/csc/write_runtime_config.sh "$RT" "${TMPDIR:-/tmp}/function_check_work" "$S" > /dev/null
  printf 'csc_function_set:\n  name: check\n  tag: ""\n  samples: [%s]\n' "'$S'" >> "$RT"
  if snakemake -s scripts/csc/Snakefile csc_function_screens csc_function_set --workflow-profile config/csc/profile \
       --configfile config/config.yaml config/csc/csc.yaml "$RT" -n --cores 16 --nolock > "$RT.dry.txt" 2>&1; then
    awk '/^Job stats/,/^total/' "$RT.dry.txt"
    n=$(grep -c -E '^(local)?rule (public_bats_|binning_|public_bat_assembly|assembly_|csc_gtdbtk)' "$RT.dry.txt" || true)
    if [ "$n" -eq 0 ]; then ok "dry run: only function (and plant gene) rules planned"
    else bad "dry run plans $n sample-job rules: $RT.dry.txt"; fi
  else tail -20 "$RT.dry.txt"; bad "dry run failed: $RT.dry.txt"; fi
elif [ "$MODE" = post ]; then
  echo "== per-sample outputs of $S"
  for f in contigs/denominators.tsv contigs/protein_sources.tsv contigs/contig_genes.tsv.gz \
           contigs/eggnog.annotations.tsv.gz contigs/s5e_marker_counts_by_animal.tsv contigs/plant_functions_by_animal.tsv \
           contigs/totals_by_animal.tsv contigs/cazy_families_by_sample.tsv contigs/kegg_ko_by_sample.tsv \
           contigs/summary_by_sample.tsv bins/genes.tsv bins/proteins.faa; do need "$F/$f"; done
  if [ -s "$F/contigs/s5e_marker_counts_by_animal.tsv" ]; then
    n=$(rows "$F/contigs/s5e_marker_counts_by_animal.tsv")
    if [ "$n" -eq 13 ]; then ok "13 marker families"; else bad "$n marker-family rows (expected 13)"; fi
  fi
  if [ -s "$F/contigs/contig_genes.tsv.gz" ] && [ -s "$F/contigs/protein_sources.tsv" ]; then
    g=$(gzip -dc "$F/contigs/contig_genes.tsv.gz" | awk -F'\t' 'NR>1 {n++; h+=$8; if ($5 < 500) s++} END {print n+0, h+0, s+0}')
    read -r n h s <<< "$g"
    p=$(awk -F'\t' 'NR==2 {print $5}' "$F/contigs/protein_sources.tsv")
    if [ "$n" -eq "$p" ]; then ok "$n contig genes = proteins selected"; else bad "$n contig genes vs $p selected"; fi
    if [ "$s" -eq 0 ]; then ok "no gene on a contig < 500 bp"; else bad "$s genes on contigs < 500 bp"; fi
    awk -v h="$h" -v n="$n" 'BEGIN {printf "INFO  eggNOG hits %d of %d genes (%.1f %%; first manuscript public bats 30.5 %% at >= 1.5 kb)\n", h, n, n ? 100 * h / n : 0}'
  fi
  for t in "$RESULTS"/function/sets/*/bin_function_table.tsv; do
    [ -s "$t" ] || continue
    d=$(dirname "$t")
    n=$(awk -F'\t' -v s="$S" 'NR>1 && index($1, s "__") == 1' "$t" | wc -l)
    echo "== set $(basename "$d"): $n analysis-set bins of $S in bin_function_table.tsv"
    for f in funcgen_bins.tsv kegg_modules.tsv cazy_families.tsv ko_counts.tsv csc_not_computed.tsv; do need "$d/$f"; done
  done
else
  die "mode must be pre or post"
fi
[ $fail -eq 0 ] && echo "ALL CHECKS OK ($S $MODE)" || { echo "SOME CHECKS FAILED ($S $MODE)"; exit 1; }

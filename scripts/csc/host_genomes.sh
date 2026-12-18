#!/usr/bin/env bash
# Helpers for the host genomes of the CSC route (sourced by setup_databases.sh and build_host_index.sh).
# Source of truth: docs/csc/host_genomes.tsv (approved by Anbu 2026-12-03); one combined index per bat nuclear genome
# (column index_id), holding that genome, the bat mitochondrial genomes of every species mapped to it (column
# mito_accession where mito_action starts with "added"; "in assembly" = already inside the nuclear assembly, not added
# twice), human GCF_009914755.1 and human NC_012920.1.
HG_TSV=$TOP/docs/csc/host_genomes.tsv
HG_ROOT=$DB_ROOT/host_genomes
HI_ROOT=$DB_ROOT/host_index
HUMAN=GCF_009914755.1
HUMAN_MT=NC_012920.1
hg_col() { awk -F'\t' -v n="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==n){print i; exit}}' "$HG_TSV"; }
# hg_url <nuclear accession>: its NCBI FTP genomic.fna.gz URL
hg_url() { local c; c=$(hg_col nuclear_url); awk -F'\t' -v c="$c" -v a="$1" -v k="$(hg_col accession)" 'NR>1 && $k==a {print $c; exit}' "$HG_TSV"; }
# hg_mitos <index id>: the bat mitochondrial accessions added to that index (unique)
hg_mitos() {
  awk -F'\t' -v i="$1" -v ci="$(hg_col index_id)" -v cm="$(hg_col mito_accession)" -v ca="$(hg_col mito_action)" \
    'NR>1 && $ci==i && $ca ~ /^added/ {print $cm}' "$HG_TSV" | sort -u
}
# hg_indexes_of_sheet: index ids used by the samples of config/csc/samples.tsv
hg_indexes_of_sheet() {
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="host_index") c=i; next} {print $c}' "$TOP/config/csc/samples.tsv" | sort -u
}

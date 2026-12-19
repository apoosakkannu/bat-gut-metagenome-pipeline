#!/usr/bin/env bash
# Plant marker screens (scripts/csc/rules/plant_screens.smk) of ONE sample: what must be there before, and what the
# screens job must have written after. Login node or test partition; reads only, starts no job.
#   bash scripts/csc/check_plant_screens.sh <sample> pre    inputs of the sample job, both panels (sha256), pyrodigal
#                                                           and DIAMOND, and a Snakemake dry run of the plant rules
#   bash scripts/csc/check_plant_screens.sh <sample> post   after the screens job: outputs, logs, tier summary
# Exit 0 only when every line is OK.
set -euo pipefail
source "$(dirname "$0")/common.sh"
cd "$TOP"
[ $# -eq 2 ] || die "usage: check_plant_screens.sh <sample> pre|post"
S=$1; MODE=$2
fail=0
tab() { if command -v column > /dev/null; then column -t -s $'\t' "$1"; else cat "$1"; fi; }
ok() { printf 'OK    %s\n' "$*"; }
bad() { printf 'FAIL  %s\n' "$*"; fail=1; }
need() { if [ -s "$1" ] || [ -d "$1" ]; then ok "$1"; else bad "missing: $1"; fi; }
D=$RESULTS/samples/$S
P=$RESULTS/plant_screens/runs/$S

if [ "$MODE" = pre ]; then
  echo "== 1. inputs from the sample job"
  for f in "$D/$S.contigs.fa" "$D/kraken2/report.txt" "$D/kraken2/contigs.tsv.gz" "$D/contig_labels.tsv.gz" \
           "$D/bins/refined_bins" "$D/bins/refined_bins.checkm2.tsv"; do need "$f"; done
  echo "== 2. panels (sha256 of the files the first manuscript searched)"
  while read -r h f; do
    if [ "$(sha256sum "$f" | cut -d' ' -f1)" = "$h" ]; then ok "$f"; else bad "sha256 differs: $f"; fi
  done <<'EOF'
ae64a5ac6e3837394c14edef18d58b12b314ad1c1434d151d6cd5bc37d2fafe7 resources/plant_pathogen_markers/marker_proteins.faa
f7eb45fc244cb060bccc0299bfd98321fd9ba6e31a2277c8f4c673a3a20388f6 resources/plant_association_markers/plant_association_panel.faa
61504e8d57e13963fe4345688d4399a13721cc2951dc5aeadf490bed93fdf455 resources/plant_association_markers/plant_association_panel.tsv
EOF
  echo "== 3. tools"
  source scripts/csc/env_setup.sh
  if v=$("$ENV_ROOT/pyrodigal/bin/python" -c 'import pyrodigal; print(pyrodigal.__version__)' 2>&1); then
    ok "pyrodigal $v ($ENV_ROOT/pyrodigal/bin/python; first manuscript 3.7.1)"; else bad "pyrodigal: $v"; fi
  if v=$(scripts/csc/bin/diamond version 2>&1 | tail -1); then ok "$v (module; first manuscript 2.1.10)"; else bad "diamond: $v"; fi
  echo "== 4. Snakemake dry run of the plant rules for $S"
  RT=$(mktemp "${TMPDIR:-/tmp}/plant_check.XXXXXX.yaml")
  bash scripts/csc/write_runtime_config.sh "$RT" "${TMPDIR:-/tmp}/plant_check_work" "$S" > /dev/null
  if snakemake -s scripts/csc/Snakefile public_bat_plant_screens --workflow-profile config/csc/profile \
       --configfile config/config.yaml config/csc/csc.yaml "$RT" -n --cores 8 --nolock > "$RT.dry.txt" 2>&1; then
    awk '/^Job stats/,/^total/' "$RT.dry.txt"
    n=$(grep -c -E '^(local)?rule (public_bats_|binning_|public_bat_assembly|assembly_)' "$RT.dry.txt" || true)
    if [ "$n" -eq 0 ]; then ok "dry run: only plant rules planned"; else bad "dry run plans $n sample-job rules: $RT.dry.txt"; fi
  else tail -20 "$RT.dry.txt"; bad "dry run failed: $RT.dry.txt"; fi
elif [ "$MODE" = post ]; then
  echo "== outputs of $S"
  need "$P/.sample_done"
  for w in long short; do need "$P/genes/$w/$S.faa"; done
  for f in hits_pathogen.tsv.gz hits_association.tsv.gz markers_by_sample.tsv markers_by_bin.tsv tier_summary.tsv \
           protein_sources.tsv panels.txt; do need "$P/$f"; done
  n=$(ls "$P"/markers_by_contig_*.tsv.gz 2>/dev/null | wc -l || true)
  if [ "$n" -eq 6 ]; then ok "6 markers_by_contig files"; else bad "$n markers_by_contig files (expected 6)"; fi
  if [ -s "$P/tier_summary.tsv" ]; then
    rows=$(tail -n +2 "$P/tier_summary.tsv" | wc -l)
    if [ "$rows" -eq 6 ]; then ok "tier_summary: 6 rows (2 panels x 3 tiers on contigs >= 500 bp)"; else bad "tier_summary: $rows rows"; fi
    tab "$P/tier_summary.tsv" | cut -c1-170
  fi
  if [ -s "$P/protein_sources.tsv" ]; then tab "$P/protein_sources.tsv"; fi
  for l in logs/public_bats_csc/plant_screens/"$S".*.log; do
    [ -e "$l" ] || { bad "no logs in logs/public_bats_csc/plant_screens/"; break; }
    if grep -q -i -E 'error|traceback|sha256 differs' "$l"; then bad "$l"; else ok "$l"; fi
  done
  for b in benchmarks/public_bats_csc/plant_screens/"$S".*.tsv; do
    [ -e "$b" ] && printf '      %-28s %8s s  %8s MB\n' "$(basename "$b" .tsv | cut -d. -f2)" \
      "$(tail -1 "$b" | cut -f1)" "$(tail -1 "$b" | cut -f3)"
  done
else
  die "mode must be pre or post"
fi
[ $fail -eq 0 ] && echo "PLANT SCREENS CHECK $MODE: ALL OK" || { echo "PLANT SCREENS CHECK $MODE: FAILED"; exit 1; }

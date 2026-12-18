#!/usr/bin/env bash
# Append the versions of every tool and database to results/public_bats_csc/versions.tsv at the start of a job.
# usage: write_versions.sh <job label>     (needs the job environment of env_setup.sh)
set -uo pipefail
source "$(dirname "$0")/common.sh"
OUT=$TOP/$RESULTS/versions.tsv; mkdir -p "$(dirname "$OUT")"
[ -s "$OUT" ] || echo -e "started_utc\tjob\thost\tkind\tname\tversion\tsource" > "$OUT"
NOW=$(date -u +%FT%TZ); JOB=$1; H=$(hostname)
row() { echo -e "$NOW\t$JOB\t$H\t$1\t$2\t$3\t$4" >> "$OUT"; }
v() { "$@" 2>&1 | grep -m1 -oE '[0-9]+(\.[0-9]+)+[A-Za-z0-9.-]*' || echo unknown; }
# src <command>: the module that modtool loads for it (config/csc/tool_modules.tsv), else its path (Tykky).
src() {
  local m; m=$(awk -F'\t' -v c="$1" '!/^#/ && $1==c {print $2; exit}' "$TOP/config/csc/tool_modules.tsv")
  if [ -n "$m" ]; then echo "module $BIOAPPS $m (modtool)"
  elif [ "$1" = snakemake ]; then echo "$ENV_ROOT/snakemake/bin/snakemake"
  else "$TOP/scripts/csc/bin/hostexec" --which "$1"; fi
}
row tool snakemake "$(v snakemake --version)" "$(src snakemake)"
row tool sra-tools "$(v fasterq-dump --version)" "$(src fasterq-dump)"
row tool fastp "$(v fastp --version)" "$(src fastp)"
row tool megahit "$(v megahit --version)" "$(src megahit)"
row tool bowtie2 "$(bowtie2 --version 2>&1 | head -1 | grep -oE '[0-9]+(\.[0-9]+)+' | head -1)" "$(src bowtie2)"
row tool samtools "$(v samtools --version)" "$(src samtools)"
row tool kraken2 "$(v kraken2 --version)" "$(src kraken2)"
row tool metabat2 "$(metabat2 2>&1 | grep -m1 -oE 'version [0-9.]+[^ ]*' | cut -d' ' -f2 || echo unknown)" "$(src metabat2)"
row tool maxbin2 "$(run_MaxBin.pl -v 2>&1 | grep -m1 -oE '[0-9]+(\.[0-9]+)+' || echo unknown)" "$(src run_MaxBin.pl)"
row tool concoct "$(v concoct --version)" "$(src concoct)"
row tool metawrap "$(v metawrap --version)" "$(src metawrap)"
row tool checkm2 "$(v checkm2 --version)" "$(src checkm2)"
row tool gtdbtk "$(v gtdbtk --version)" "$(src gtdbtk)"
row tool pyrodigal "$(v pyrodigal --version)" "$(src pyrodigal)"
row tool blast "$(v blastn -version)" "$(src blastn)"
row tool diamond "$(v diamond version)" "$(src diamond)"
row tool kma "$(v kma -v)" "$(src kma)"
row tool amrfinderplus "$(v amrfinder --version)" "$(src amrfinder)"
row tool rgi "$(v rgi main --version)" "$(src rgi)"
row tool genomad "$(v genomad --version)" "$(src genomad)"
row tool abricate "$(v abricate --version)" "$(src abricate)"
row tool args_oap "$(v args_oap --version)" "$(src args_oap)"
row tool virulencefinder "$("$TOP/scripts/csc/bin/hostexec" "$ENV_ROOT/virulencefinder/bin/python" -c 'import importlib.metadata as m; print(m.version("virulencefinder"))' 2>/dev/null | tail -1 || echo unknown)" "$ENV_ROOT/virulencefinder/bin/python -m virulencefinder"
row db virulencefinder_db "$(cat "$DB_ROOT/virulencefinder_db/VERSION" 2>/dev/null || echo 'not set up')" "$DB_ROOT/virulencefinder_db (tag virulencefinder-3.2.1, commit 065b8d1e)"
row tool eggnog-mapper "$(v emapper.py --version)" "$(src emapper.py)"
row tool seqkit "$(v seqkit version)" "$(src seqkit)"
row db gtdbtk "${GTDBTK_DATA_PATH:-not set}" "CSC copy (GTDBTK_DATA_PATH)"
row db eggnog "${EGGNOG_DATA_DIR:-not set}" "CSC copy (EGGNOG_DATA_DIR)"
row db checkm2 "${CHECKM2DB:-not set}" "CSC copy (CHECKM2DB)"
for d in "$DB_ROOT"/*/; do
  n=$(basename "$d"); s="not set up"
  [ -e "$d/.done" ] && s="set up $(awk -F'\t' 'NR==2{print $5}' "$d/RECORD.tsv" 2>/dev/null)"
  row db "$n" "$(grep -A1 -m1 "^  $n:" "$TOP/config/csc/databases_csc.yaml" | sed -n 's/^ *version: //p')" "$d ($s)"
done
echo "$OUT"

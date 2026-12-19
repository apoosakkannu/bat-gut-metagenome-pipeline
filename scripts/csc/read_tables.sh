#!/usr/bin/env bash
# Per-set read-level resistance tables with copies per cell (Stage 3b layout) for ONE batch or ALL (screens patch only).
#   bash scripts/csc/read_tables.sh <batch|ALL> [<out dir>]     (inside the tables job, submit_tables.sh; or by hand)
# Runs the first manuscript's workflow/scripts/reads_resistance_tables.py, unchanged in method, on a view of the
# finished samples: every sample of the selection with a Stage 3b .sample_done (screens job) and a cells.tsv
# (results/public_bats_csc/stage2_cells/<s>/, scripts/csc/rules/cells.smk). Others are listed in
# read_tables_missing.txt and left out. Writes <out dir> (default results/public_bats_csc/tables/<batch>/stage3b_reads/):
# hits, grid.tsv.gz, gene_summary, compare_gene, compare_class, class_mapping, samples.tsv (cells, cells_source) and the
# *_card_internal.tsv twins (CARD licence: internal checks only). copies per cell = KMA / DIAMOND depth / cells.
# Databases: DB_ROOT (setup_databases.sh); CARD's aro_index.tsv is copied once from the CARD archive in DB_ROOT/card when
# the card folder was set up before setup_databases.sh kept it. DeepARG is not part of this route. UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: read_tables.sh <batch|ALL> [<out dir>]"
B=$1; cd "$TOP"
OUT=${2:-$RESULTS/tables/$B/stage3b_reads}
RRW=$RESULTS/stage3b_reads; CELLS=$RESULTS/stage2_cells
PY=python3; [ -x "$ENV_ROOT/snakemake/bin/python" ] && PY=$ENV_ROOT/snakemake/bin/python
if [ ! -s "$DB_ROOT/card/aro_index.tsv" ]; then
  a=$(find "$DB_ROOT/card/archive" -name aro_index.tsv 2>/dev/null | head -1 || true)
  [ -n "$a" ] || die "no aro_index.tsv in $DB_ROOT/card or its archive/ (setup_databases.sh card)"
  cp "$a" "$DB_ROOT/card/aro_index.tsv"; echo "copied $a -> $DB_ROOT/card/aro_index.tsv"
fi
V=$(mktemp -d "${TMPDIR:-/tmp}/read_tables_$B.XXXXXX"); trap 'rm -rf "$V"' EXIT
mkdir -p "$V/out" "$V/stage2_runs" "$OUT"
printf 'run_accession\tsample_id\tgroup\n' > "$V/samples.tsv"
: > "$OUT/read_tables_missing.txt"; n=0
for s in $(batch_samples "$B"); do
  if [ ! -e "$RRW/runs/$s/.sample_done" ]; then echo -e "$s\tno Stage 3b .sample_done (screens job)" >> "$OUT/read_tables_missing.txt"; continue; fi
  if [ ! -s "$CELLS/$s/cells.tsv" ]; then echo -e "$s\tno stage2_cells/$s/cells.tsv" >> "$OUT/read_tables_missing.txt"; continue; fi
  ln -s "$TOP/$RRW/runs/$s" "$V/out/$s"; ln -s "$TOP/$CELLS/$s" "$V/stage2_runs/$s"
  printf '%s\t%s\t%s\n' "$s" "$s" "$(sample_field "$s" batch)" >> "$V/samples.tsv"; n=$((n + 1))
done
[ $n -gt 0 ] || die "$B: no sample with Stage 3b results and cells"
echo "$B: $n samples in the read tables, $(wc -l < "$OUT/read_tables_missing.txt") left out (read_tables_missing.txt)"
BIRDS_BAT_DB_DIR=$DB_ROOT S3B_SET_LABEL=$B S3B_SAMPLES_TSV=$V/samples.tsv S3B_RUN_PREFIX="" \
  S3B_TOOLS=resfinder,card,amrfinderplus,megares3,megares4,resfinderfg,abricate_ncbi,abricate_argannot,bacmet,args_oap \
  "$PY" -I workflow/scripts/reads_resistance_tables.py "$V" "$TOP" "$OUT"
gzip -n -f "$OUT/grid.tsv" "$OUT/grid_card_internal.tsv"

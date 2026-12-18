#!/usr/bin/env bash
# Submit the job that combines the per-sample results of ONE batch, or of the whole set (ALL), into
# results/public_bats_csc/tables/<batch>/{samples,bins}.tsv (scripts/csc/combine_tables.py) and the contig tier tables
# (scripts/csc/contig_tables.py: Kraken2 contig profile all / >= 500 bp, screens on set B contigs >= 500 bp, and
# under supporting_info/ the hits on other domains and the optional 200-499 bp screens) and the plant marker screens (scripts/csc/plant_screens.py combine, into
# tables/<batch>/plant_screens/, with the GTDB-Tk names; host-removed run only) and the per-set read tables with copies
# per cell (scripts/csc/read_tables.sh into tables/<batch>/stage3b_reads/; host-removed run only); 1 core, TABLES_MEM
# (32 GB), TABLES_HOURS (1 h).
# ALL: one table pair for every sample of the sheet, the batch, study, diet, species and floor columns on every row;
# it waits (--dependency=afterok) for the set's GTDB-Tk job(s) still in the queue (ALL, ALL_deep_last). Run it again
# after the deep_last GTDB-Tk (submit_gtdbtk.sh ALL --deep-last) so that the tables include those samples.
#   bash scripts/csc/submit_tables.sh A [--i-approve B|C|N] [--no-host-removal] [--dry]
#   bash scripts/csc/submit_tables.sh ALL --i-approve ALL [--dry]          UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: submit_tables.sh <batch|ALL> [--i-approve B|C|N|ALL] [--no-host-removal] [--dry]"
BATCH=$1; shift; parse_common_args "$@"
check_batch "$BATCH" "${APPROVALS[@]}"
DRY=0; ARGS=""; TAG=""; CARGS=""
for x in "${EXTRA[@]}"; do case $x in --dry) DRY=1 ;;
  --no-host-removal) TAG=_nohost; ARGS="$RESULTS/samples_nohost $RESULTS/tables/${BATCH}_nohost"
    CARGS="$RESULTS/samples_nohost $RESULTS/stage3c_assembly_nohost $RESULTS/si_contigs_200_499/stage3c_assembly_nohost $RESULTS/tables/${BATCH}_nohost" ;; *) die "unknown option $x" ;; esac; done
mkdir -p "$TOP/logs/public_bats_csc/slurm"
# Plant marker screens (results/public_bats_csc/plant_screens/runs/<s>/, main screens job): the host-removed run only.
PLANT=""; [ -z "$TAG" ] && PLANT=" && $ENV_ROOT/snakemake/bin/python -I scripts/csc/plant_screens.py combine $BATCH"
# Per-set read-level resistance tables with copies per cell (scripts/csc/read_tables.sh; host-removed run only).
[ -z "$TAG" ] && PLANT="$PLANT && bash scripts/csc/read_tables.sh $BATCH"
dep=(); id=$(gtdbtk_queued_ids "$BATCH" "$TAG")
[ -n "$id" ] && dep=(--dependency="afterok:$id")
budget_guard "$(awk -v h="$TABLES_HOURS" -v r="$(rate_bu 1 "${TABLES_MEM%G}" 0)" 'BEGIN{printf "%.1f", h * r}')" "tables $BATCH$TAG"
cmd=(sbatch --parsable --job-name "pbcsc_tables_$BATCH$TAG" --account="$PROJECT" --partition=small --nodes 1 --ntasks 1
     --cpus-per-task 1 --mem "$TABLES_MEM" --time "$TABLES_HOURS:00:00" "${dep[@]}"
     --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
     --wrap "cd $TOP && $ENV_ROOT/snakemake/bin/python -I scripts/csc/combine_tables.py $BATCH $ARGS && $ENV_ROOT/snakemake/bin/python -I scripts/csc/contig_tables.py $BATCH $CARGS$PLANT")
if [ $DRY -eq 1 ]; then printf '%q ' "${cmd[@]}"; echo
else jid=$("${cmd[@]}"); jid=${jid%%;*}; record tables "$BATCH" "$TAG" "$jid" "$TABLES_HOURS" "${TABLES_MEM%G}" 0; echo "submitted tables $BATCH$TAG: job $jid"; fi

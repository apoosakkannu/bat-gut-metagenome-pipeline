#!/usr/bin/env bash
# GTDB-Tk in groups: one job per list ~/gtdb_chunks/chunk_N.txt (made by ~/chunks.sh), set names ALL_g01 ... ALL_g10.
# Same rule and settings as submit_gtdbtk.sh ALL (csc_gtdbtk_set); every genome is placed on its own, so the groups give the
# same result as one run. Default is a DRY run (prints, submits nothing); add --go to submit.
#   bash scripts/csc/submit_gtdbtk_groups.sh [--go]        env: G_CORES (8) G_MEM (192, GB) G_HOURS (24) CHUNK_DIR
set -euo pipefail
source "$(dirname "$0")/common.sh"
GO=0; [ "${1:-}" = --go ] && GO=1
PLACE_OK=1; parse_common_args --i-approve ALL
check_batch ALL "${APPROVALS[@]}"
job_place_info
CH=${CHUNK_DIR:-$HOME/gtdb_chunks}; CORES=${G_CORES:-8}; MEM=${G_MEM:-192}; HOURS=${G_HOURS:-24}
mkdir -p "$TOP/logs/public_bats_csc/slurm"
ls "$CH"/chunk_*.txt > /dev/null
for f in "$CH"/chunk_*.txt; do
  n=${f##*chunk_}; n=$(printf '%02d' "$((10#${n%.txt}))"); SET=ALL_g$n; LIST=$(tr -d '\n ' < "$f")
  [ -n "$LIST" ] || { echo "$SET: empty list, skipped"; continue; }
  name=pbcsc_gtdbtk_set_$SET; ns=$(echo "$LIST" | tr ',' '\n' | wc -l)
  if [ -s "$TOP/$RESULTS/gtdbtk_set/$SET/gtdbtk.summary.tsv" ]; then echo "$SET: finished already, skipped"; continue; fi
  id=$(queued_job_id "$name"); if [ -n "$id" ]; then echo "$SET: in the queue already (job $id), skipped"; continue; fi
  cmd=(sbatch --parsable --job-name "$name" --account="$PROJECT" --partition="$JOB_PARTITION" --nodes 1 --ntasks 1
       --cpus-per-task "$CORES" --mem "${MEM}G" --time "$HOURS:00:00"
       --output "$TOP/logs/public_bats_csc/slurm/%x_%j.out"
       --wrap "$(job_tmp_wrap "$name" "bash $TOP/scripts/csc/run_gtdbtk.sh $SET $LIST --set")")
  if [ $GO -eq 0 ]; then
    echo "DRY $SET: $ns samples, $CORES cores, ${MEM} GB, $HOURS h"; echo "    ${cmd[*]:0:${#cmd[@]}-1} --wrap $(printf '%s' "${cmd[${#cmd[@]}-1]}" | cut -c1-260)..."
  else
    id=$("${cmd[@]}"); id=${id%%;*}; record gtdbtk "$SET" samples "$id" "$HOURS" "$MEM" 0; record_sbatch "$id" gtdbtk "$SET" "${cmd[@]}"
    echo "submitted $SET: job $id ($ns samples)"
  fi
done

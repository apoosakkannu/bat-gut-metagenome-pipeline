#!/usr/bin/env bash
# Slurm job of one GTDB-Tk group of the parallel redo (submit_redo.sh): check A on the group's animals
# (scripts/csc/redo_check.py group), then GTDB-Tk once over their refined bins as set <ALL_gNN>
# (run_gtdbtk.sh --set: rule csc_gtdbtk_set, which also writes samples/<s>/gtdbtk/gtdbtk.summary.tsv).
# usage (inside the job): run_redo_group.sh <plan dir> <ALL_gNN> <s1,s2,...>
set -euo pipefail
source "$(dirname "$0")/common.sh"
PD=$1; SET=$2; LIST=$3
cd "$TOP"
"$ENV_ROOT/snakemake/bin/python" -I scripts/csc/redo_check.py group "$PD" "$SET" "$LIST"
bash scripts/csc/run_gtdbtk.sh "$SET" "$LIST" --set

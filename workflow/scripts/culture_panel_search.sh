#!/usr/bin/env bash
# Stage 3j step 2: sensitive read search of host-free reads against the full ResFinder database.
# bowtie2 --very-sensitive-local against ALL ResFinder sequences (so reads go to their best template,
# and non-panel homologues absorb their own reads); only aligned reads are kept (SAM, gzipped).
# Thresholds (80 % identity, 50 % template coverage, 5 fragments) are applied later by culture_panel.py.
#
# usage: culture_panel_search.sh <run> <r1.fastq.gz> <r2.fastq.gz> <bowtie2_index_prefix> <outdir> [threads]
# env:   BOWTIE2 (path to bowtie2; default from PATH)
set -euo pipefail
run=$1; r1=$2; r2=$3; idx=$4; out=$5; t=${6:-4}
BOWTIE2=${BOWTIE2:-bowtie2}
mkdir -p "$out"
[ -e "$out/$run.done" ] && exit 0
start=$(date +%s)
"$BOWTIE2" --very-sensitive-local --no-unal --no-hd -p "$t" -x "$idx" -1 "$r1" -2 "$r2" \
    2> "$out/$run.bowtie2.log" \
  | awk -F'\t' '$6 != "*"' | gzip -c > "$out/$run.sam.gz.part"
mv "$out/$run.sam.gz.part" "$out/$run.sam.gz"
printf '%s\t%s\n' "$run" "$(( $(date +%s) - start ))" > "$out/$run.done"

#!/usr/bin/env bash
# Download the SRA runs of one batch on a Roihu LOGIN node into SRA_CACHE (the login node reaches NCBI: Anbu,
# 2026-12-03; compute nodes may have no internet).
# The sample jobs then copy them from there (scripts/csc/bin/prefetch). One batch per call; B, C and N need
# --i-approve <batch>.
#   bash scripts/csc/prefetch.sh A
#   bash scripts/csc/prefetch.sh old23 --sample RAE_8 --sample KM1902
#   bash scripts/csc/prefetch.sh B --i-approve B
# Each run is checked with vdb-validate. Network use only; no conversion here. UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 1 ] || die "usage: prefetch.sh <batch> [--sample S]... [--i-approve B|C|N|ALL]"
BATCH=$1; shift; parse_common_args "$@"
check_batch "$BATCH" "${APPROVALS[@]}"
# sra-tools through modtool: `module purge`, then only bio-apps/v202603 + the sra-tools module.
M=$TOP/scripts/csc/bin/modtool
mkdir -p "$SRA_CACHE"
LIST_S=$(selected_samples "$BATCH") || exit 1
for s in $LIST_S; do
  for acc in $(sample_field "$s" runs | tr ',' ' '); do
    if [ -s "$SRA_CACHE/$acc/$acc.sra" ]; then echo "have $s $acc"; continue; fi
    echo "fetch $s $acc"
    "$M" prefetch --max-size u --verify yes --output-directory "$SRA_CACHE" "$acc"
    "$M" vdb-validate "$SRA_CACHE/$acc/$acc.sra"
  done
done
du -sh "$SRA_CACHE"

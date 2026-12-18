#!/usr/bin/env bash
# Write the runtime config of one job: the site paths that config/csc/csc.yaml leaves as placeholders.
# usage: write_runtime_config.sh <out.yaml> <work dir> <sample>[,<sample>...]
# CSC_HOST_REMOVAL=0 in the environment writes the run WITHOUT host removal (test plan): csc_host.enabled false and
# outputs under results/public_bats_csc/samples_nohost/ instead of samples/.
# Reads DB_ROOT (route.env) and CHECKM2DB, GTDBTK_DATA_PATH, EGGNOG_DATA_DIR (env_setup.sh sets them to the CSC
# copies of route.env when no module did).
set -euo pipefail
# route.env values are not exported to child processes, so read them here (the callers run this script with bash).
source "$(dirname "$0")/common.sh"
OUT=$1; WORK=$2; SAMPLES=$3
# CHECKM2DB may name the .dmnd file or its folder.
ck2=${CHECKM2DB:-}
if [ -n "$ck2" ] && [ -d "$ck2" ]; then ck2=$(find "$ck2" -name '*.dmnd' | head -1); fi
# Quoted sample names: batch N names such as 91 or 4550 would otherwise be read as numbers.
QS=$(echo "$SAMPLES" | tr ',' '\n' | sed "s/.*/'&'/" | paste -sd, - | sed 's/,/, /g')
mkdir -p "$(dirname "$OUT")"
cat > "$OUT" <<YAML
# Written $(date -u +%FT%TZ) by scripts/csc/write_runtime_config.sh on $(hostname)
public_bats:
  results_name: $( [ "${CSC_HOST_REMOVAL:-1}" = 0 ] && echo samples_nohost || echo samples )
  work_dir: $WORK
  run_samples: [$QS]
binning:
  checkm1_data: $DB_ROOT/checkm1
  checkm2_db: ${ck2:-/CHECKM2DB-not-set}
reads_profile:
  kraken2_db: $KRAKEN2_DB
funcgen:
  gtdbtk_data_dir: ${GTDBTK_DATA_PATH:-/GTDBTK_DATA_PATH-not-set}
  eggnog_data_dir: ${EGGNOG_DATA_DIR:-/EGGNOG_DATA_DIR-not-set}
csc_host:
  enabled: $( [ "${CSC_HOST_REMOVAL:-1}" = 0 ] && echo false || echo true )
  index_root: $DB_ROOT/host_index
YAML
echo "$OUT"

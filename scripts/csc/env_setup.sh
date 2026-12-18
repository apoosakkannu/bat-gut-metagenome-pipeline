#!/usr/bin/env bash
# Sourced by the job scripts (run_sample.sh, run_gtdbtk.sh). The job shell loads NO tool module: `module purge`, then
# only PATH: scripts/csc/bin first (modtool links: each CSC module tool starts in its own `module purge` +
# `module load bio-apps/v202603 <one module>`, config/csc/tool_modules.tsv). So CheckM2 1.1.0 and GTDB-Tk 2.7.2
# (different Python builds) are never loaded together, and Snakemake's own Python (Tykky) never sees a module's PYTHONPATH.
# The Tykky environments are NOT on PATH (since 2026-12-04): their commands are links to scripts/csc/bin/hostexec, which
# starts them outside the Snakemake container (a Tykky wrapper does not start inside another Tykky container), and
# `snakemake`/`python` are scripts/csc/bin/snakemake and scripts/csc/bin/python. Otherwise a rule's `python`, `perl`
# or `gzip` could be the wrapper of some Tykky environment (by PATH order, `python` was args_oap's).
if type module > /dev/null 2>&1; then module purge > /dev/null 2>&1 || true; fi
unset PYTHONPATH PYTHONHOME
PATH=$TOP/scripts/csc/bin:$PATH
# Database copies of CSC (route.env), since no module sets their variables in this shell.
GTDBTK_DATA_PATH=${GTDBTK_DATA_PATH:-$CSC_GTDBTK_DATA_PATH}
CHECKM2DB=${CHECKM2DB:-$CSC_CHECKM2DB}
EGGNOG_DATA_DIR=${EGGNOG_DATA_DIR:-$CSC_EGGNOG_DATA_DIR}
export PATH SRA_CACHE GTDBTK_DATA_PATH CHECKM2DB EGGNOG_DATA_DIR
# metaWRAP's CheckM writes its data path into the (read-only) image: bind a writable copy over that file.
cfg=$ENV_ROOT/metawrap/checkm_data_config_path.txt
if [ -s "$cfg" ]; then
  W_CFG=${TMPDIR:-/tmp}/checkm_DATA_CONFIG.$$
  echo '{"dataRoot": "", "remoteManifestURL": "", "manifestType": "CheckM", "localManifestName": ".dmanifest", "remoteManifestName": ".dmanifest"}' > "$W_CFG"
  export APPTAINER_BIND="${APPTAINER_BIND:+$APPTAINER_BIND,}$W_CFG:$(cat "$cfg")"
fi

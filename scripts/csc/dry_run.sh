#!/usr/bin/env bash
# Snakemake dry runs (-n) of the CSC job types for one sample, with the same Snakefile, profile and config files as the
# jobs (run_sample.sh, run_screens.sh, run_gtdbtk.sh per sample and --set). Login node, about a minute, no Slurm job;
# writes only the runtime files under $TMPDIR (or /tmp) and Snakemake's .snakemake/ bookkeeping (--nolock).
# Prints the job counts of each dry run and the PHI-base / GTDB-Tk command lines the jobs would use.
# usage: bash scripts/csc/dry_run.sh [<sample>]      (default RAE_8)
set -euo pipefail
source "$(dirname "$0")/common.sh"
S=${1:-RAE_8}; cd "$TOP"
batch_samples ALL all | grep -qx "$S" || die "sample $S is not in config/csc/samples.tsv"
source scripts/csc/env_setup.sh > /dev/null
D=$(mktemp -d "${TMPDIR:-/tmp}/csc_dry_run.XXXXXX")
export CSC_HOST_REMOVAL=1
C=(--workflow-profile config/csc/profile --configfile config/config.yaml config/csc/csc.yaml)
run() {  # <name> <log> snakemake args...: dry run, job counts, rc
  local name=$1 log=$D/$2 rc=0; shift 2
  snakemake -s scripts/csc/Snakefile -n --nolock "$@" > "$log" 2>&1 || rc=$?
  echo "== $name: rc $rc ($log)"
  awk '/^Job stats/ {f++} f == 1 {print "   " $0} f == 1 && /^total/ {exit}' "$log" || true
  [ $rc -eq 0 ] || { tail -20 "$log"; FAIL=1; }
}
FAIL=0
RT=$D/$S.samples.runtime.yaml
bash scripts/csc/write_runtime_config.sh "$RT" "$D/work" "$S" > /dev/null
T=("$RESULTS/samples/$S/summary.tsv"); K=()
if [ -f workflow/rules/public_bat_screens.smk ]; then
  T+=("$KEEP_READS/$S/${S}_hostfree_1.fastq.gz" "$KEEP_READS/$S/${S}_hostfree_2.fastq.gz")
  echo "public_bat_screens: {keep_dir: $KEEP_READS}" > "$D/$S.keep.yaml"; K=("$D/$S.keep.yaml")
fi
run "sample job (run_sample.sh)" sample.txt "${T[@]}" "${C[@]}" "$RT" "${K[@]}" --cores 16 --forceall
if [ -f workflow/rules/public_bat_screens.smk ]; then
  # as run_screens.sh: the databases.yaml copy, keep_dir and hostfree_dirs (the PHI-base FASTA comes from csc.yaml)
  RS=$D/$S.screens.runtime.yaml
  sed "s|^databases_dir: .*|databases_dir: $DB_ROOT|" config/databases.yaml > "$D/databases.yaml"
  bash scripts/csc/write_runtime_config.sh "$RS" "$D/screens_work" "$S" > /dev/null
  printf 'databases_file: %s\npublic_bat_screens:\n  keep_dir: %s\n' "$D/databases.yaml" "$KEEP_READS" >> "$RS"
  sed -i "s|^reads_profile:|reads_profile:\n  hostfree_dirs: [$KEEP_READS]|" "$RS"
  run "screens job (run_screens.sh)" screens.txt public_bat_screens "${C[@]}" "$RS" --cores 8 --forceall
  grep -m1 -o "phibase_subset.py [^ ]* [^ ]*" "$D/screens.txt" | sed 's/^/   PHI-base files: /' || echo "   (rule virulence_phibase_subset not in this dry run)"
fi
RG=$D/gtdbtk.runtime.yaml
bash scripts/csc/write_runtime_config.sh "$RG" "$D/gtdbtk_work" "$S" > /dev/null
run "GTDB-Tk per sample (run_gtdbtk.sh)" gtdbtk.txt "$RESULTS/samples/$S/gtdbtk/gtdbtk.summary.tsv" "${C[@]}" "$RG" \
  --allowed-rules public_bats_gtdbtk --cores 8 --forceall
RG2=$D/gtdbtk_set.runtime.yaml; cp "$RG" "$RG2"
printf "csc_set:\n  name: DRY\n  tag: \"\"\n  samples: ['%s']\n" "$S" >> "$RG2"
run "GTDB-Tk set (run_gtdbtk.sh --set)" gtdbtk_set.txt "$RESULTS/gtdbtk_set/DRY/gtdbtk.summary.tsv" "${C[@]}" "$RG2" \
  --allowed-rules csc_gtdbtk_set --cores 8 --forceall
grep -h -o "gtdbtk classify_wf [^;]*" "$D/gtdbtk.txt" "$D/gtdbtk_set.txt" | sort -u | sed 's/^/   /' || true
[ $FAIL -eq 0 ] && echo "ALL DRY RUNS OK ($D)" || { echo "SOME DRY RUNS FAILED ($D)"; exit 1; }

#!/usr/bin/env bash
# Item 4 test (Anbu, 2026-12-04): before resubmitting RAE_8, check that every tool the rules start works from inside
# the Snakemake container, through scripts/csc/bin/hostexec (no sample data except 40 reads for an ARGs-OAP stage one,
# 2026-12-07; ~2-5 min). Run in the CSC checkout:
#   sbatch --account=project_XXXXXXX --partition=test --time=00:15:00 --cpus-per-task=2 --mem=8G \
#     --output=logs/public_bats_csc/nested_test_%j.out --wrap "bash scripts/csc/test_nested_tools.sh"
# Prints (1) the lines of the metabat2 Tykky wrapper that decide what happens inside a container, (2) where hostexec
# finds each tool, (3) logs/public_bats_csc/nested_test/<job>/summary.tsv; exit 0 only when every row is PASS.
# The last line of the output is the summary: `ALL TOOLS PASS (...)` or `<n> FAILED: <names> ...` (exit 1).
set -euo pipefail
source "$(dirname "$0")/common.sh"
cd "$TOP"
W=$TOP/logs/public_bats_csc/nested_test/${SLURM_JOB_ID:-local}
rm -rf "$W"; mkdir -p "$W/tmp"; export TMPDIR=$W/tmp
source scripts/csc/env_setup.sh
w=$ENV_ROOT/metabat2/bin/jgi_summarize_bam_contig_depths
cp "$w" "$W/metabat2_wrapper.txt"
echo "== 1. $w (copy: $W/metabat2_wrapper.txt), container lines:"
grep -n -i -E 'singularity|apptainer|mounted|container|exec ' "$w" || true
echo "== 2. hostexec --which (job shell, outside the container)"
for t in jgi_summarize_bam_contig_depths metabat2 run_MaxBin.pl metawrap checkm pyrodigal kma amrfinder rgi genomad \
         abricate args_oap give_completeness concoct checkm2 gtdbtk emapper.py; do
  printf '   %-32s %s\n' "$t" "$(scripts/csc/bin/hostexec --which "$t" 2>&1)"
done
# VirulenceFinder is a Python module (no program in bin): the two absolute paths run_virulencefinder.sh calls
for f in "$ENV_ROOT/virulencefinder/bin/python" "$ENV_ROOT/virulencefinder/bin/blastn"; do
  printf '   %-32s %s\n' "virulencefinder" "$f $([ -x "$f" ] && echo found || echo MISSING)"
done
echo "== 3. Snakemake as in run_sample.sh (scripts/csc/bin/snakemake, config/csc/profile)"
rc=0
snakemake -s scripts/csc/tests/nested_tools/Snakefile --workflow-profile config/csc/profile \
  --config out="$W" env_root="$ENV_ROOT" vf_db="$DB_ROOT/virulencefinder_db" argsoap_db="$ARGSOAP_DB_DIR" --cores "${SLURM_CPUS_PER_TASK:-2}" --nolock > "$W/snakemake.log" 2>&1 || rc=$?
[ $rc -eq 0 ] || { tail -40 "$W/snakemake.log"; echo "Snakemake failed (exit $rc), log: $W/snakemake.log"; exit 1; }
column -t -s $'\t' "$W/summary.tsv" 2>/dev/null || cat "$W/summary.tsv"
# find, not ls: with set -o pipefail, `ls` of no match (the expected case) failed the assignment and set -e ended the
# script right after the table, without the summary line (test job 3712347).
left=$(find "$TOP/logs/public_bats_csc/hostexec" -mindepth 1 -maxdepth 1 -name "${SLURM_JOB_ID:-local}.*" 2>/dev/null | wc -l)
echo "hostexec folders left behind: $left (expected 0)"
n=$(awk -F'\t' 'NR>1 && $3!="PASS"' "$W/summary.tsv" | wc -l)
failed=$(awk -F'\t' 'NR>1 && $3!="PASS" {printf "%s%s", s, $1; s=","}' "$W/summary.tsv")
if [ "$n" -eq 0 ]; then echo "ALL TOOLS PASS ($W/summary.tsv)"; else echo "$n FAILED: $failed (see $W/tools/<name>.txt)"; exit 1; fi

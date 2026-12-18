#!/usr/bin/env bash
# Check that every command-line option the CSC route passes to GTDB-Tk, CheckM2, eggNOG-mapper, geNomad, Kraken2 and Bracken is
# in the installed tool's help text (after job 3723355: GTDB-Tk 2.7.2 has no --skip_ani_screen). Only `--help` is run:
# seconds on a login node, no Slurm job, nothing written. One line per option: OK or MISSING.
# usage: bash scripts/csc/check_tool_options.sh
set -uo pipefail
source "$(dirname "$0")/common.sh"
cd "$TOP"; source scripts/csc/env_setup.sh > /dev/null
bad=0
chk() {  # <label> <help command> <option>...
  local label=$1 cmd=$2 help o; shift 2
  help=$(bash -c "$cmd" 2>&1) || true
  [ -n "$help" ] || { echo "MISSING $label: no help text from '$cmd'"; bad=$((bad + 1)); return; }
  for o in "$@"; do
    if grep -q -- "$o\b" <<< "$help"; then echo "OK      $label $o"; else echo "MISSING $label $o"; bad=$((bad + 1)); fi
  done
}
# workflow/rules/supplement_s11.smk public_bats_gtdbtk, scripts/csc/rules/gtdbtk_set.smk csc_gtdbtk_set (--place_species =
# funcgen.gtdbtk_classify_options of config/csc/csc.yaml, 2026-12-07)
chk "gtdbtk classify_wf" "gtdbtk classify_wf -h" --genome_dir --extension --out_dir --cpus --pplacer_cpus --place_species
# GTDB-Tk 2.2-2.4 ran the ANI screen only with --mash_db or --no_mash; the route passes neither
if gtdbtk classify_wf -h 2>&1 | grep -q -- "--mash_db"; then echo "MISSING gtdbtk classify_wf: this version lists --mash_db (the ANI screen then needs --mash_db or --no_mash)"; bad=$((bad + 1)); fi
# workflow/rules/binning.smk binning_checkm2
chk "checkm2 predict" "checkm2 predict -h" -i -x -o -t --database_path
# scripts/csc/rules/function_screens.smk FN_EMAPPER
chk "emapper.py" "emapper.py -h" -i --itype -m --sensmode --block_size --index_chunks --data_dir --output --output_dir \
  --temp_dir --cpu --override
# workflow/rules/assembly.smk assembly_genomad (public_bat_assembly_genomad)
chk "genomad end-to-end" "genomad end-to-end --help" --cleanup --disable-find-proviruses --splits --threads
# workflow/rules/public_bats.smk public_bats_kraken2, assembly.smk assembly_kraken2, reads_profile.smk, post p5
chk "kraken2" "kraken2 --help" --db --threads --memory-mapping --confidence --report --output --use-names --paired \
  --gzip-compressed
# scripts/csc/post/rules/p5_reads.smk post_reads_bracken (Bracken of the post bin/ folder, else on PATH)
PATH="$PATH:$TOP/scripts/csc/post/bin" chk "bracken" "bracken -h" -d -i -o -w -r -l -t
echo "$bad option(s) missing"
[ $bad -eq 0 ]

#!/usr/bin/env bash
# Patch 42 (the bins flagged for a host group) on a built fixture: standard library, no CSC file, no network.
#   (a) the flagged-bin table: the flags are read, never recomputed; the diagnostic hits come from the column the
#       lens's own filter names; the NCBI species and the pathogen calls come from the map and the two lists
#   (b) the summary: distinct against summed, the flag combinations, the per-diet shares, every genus and species
#   (c) the checks: the expected counts, the sums named as sums, the four flag columns and the two column rows
#   (d) that no species-to-lens table enters a flag, read off workflow/scripts/virulence_lens.py itself
#   (e) the shipped numbering and resources files, and that the patch writes new files only
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
S=$P/lens_flag_bins_42.py
C=config/csc/post
N=$C/paper_numbering_patch42.tsv
RES=$C/resources_42_lens_flag_bins.tsv
SMK=$P/rules/p42_lens_flag_bins.smk
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
val() { local f=$1 k=$2 c=$3; awk -F'\t' -v k="$k" -v c="$c" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h["check"]==k{print $h[c]}' "$f"; }
srow() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- the fixture -------------------------------------------------------------------------------------------------
# Five animals (A5 has no bin), six bins. The flags are written by hand, which is the point: the step must read
# them and never apply the genus / hit rule again.
#   B1 A1 plant   Escherichia   animal;human   a 5  h 4  p 0   taxid 562
#   B2 A1 plant   Erwinia       plant          p 3                taxid 551
#   B3 A2 insect  Escherichia   animal         a 3  h 1           taxid 562
#   B4 A2 insect  Pantoea       plant          p 4                taxid 53335
#   B5 A3 plant   Klebsiella    human          h 3  a 1           taxid 573; bacterial_lens_flag left EMPTY on
#                                                                 purpose, so the four-column check must fail
#   B6 A4 fish    Bacillus      (none)                            taxid 1396
AH=animal_commensal_diagnostic_hits_bacteria_only
HH=human_commensal_diagnostic_hits_bacteria_only
PH=plant_diagnostic_hits_bacteria_only
{ printf 'bin_id\trun_accession\tsample_id\tstudy\tspecies\tdiet_sheet\tdiet\tbin\tquality\tgtdb_genus\tgtdb_species\tkraken2_majority_genus\t%s\t%s\t%s\tlens_flag\tlens_flag_bacteria_only\tlens_flag_hits\tlens_flag_hits_bacteria_only\tbacterial_lens_flag\tbacterial_lens_flag_bacteria_only\n' "$AH" "$HH" "$PH"
  printf 'B1\tR1\tA1\tP1\tbat1\tfruit\tplant\tbin.1\thigh\tEscherichia\tEscherichia coli\tEscherichia\t5\t4\t0\tanimal;human\tanimal;human\t5;4\t5;4\tanimal;human\tanimal;human\n'
  printf 'B2\tR1\tA1\tP1\tbat1\tfruit\tplant\tbin.2\tmedium\tErwinia\tErwinia aphidicola\tErwinia\t0\t0\t3\tplant\tplant\t3\t3\tplant\tplant\n'
  printf 'B3\tR2\tA2\tP1\tbat2\tinsect\tinsect\tbin.1\thigh\tEscherichia\tEscherichia coli\tEscherichia\t3\t1\t0\tanimal\tanimal\t3\t3\tanimal\tanimal\n'
  printf 'B4\tR2\tA2\tP1\tbat2\tinsect\tinsect\tbin.2\thigh\tPantoea\tPantoea agglomerans\tPantoea\t0\t0\t4\tplant\tplant\t4\t4\tplant\tplant\n'
  printf 'B5\tR3\tA3\tP2\tbird1\tnectar\tplant\tbin.1\tmedium\tKlebsiella\tKlebsiella pneumoniae\tKlebsiella\t1\t3\t0\thuman\thuman\t3\t3\t\thuman\n'
  printf 'B6\tR4\tA4\tP2\tbird2\tfish\tfish\tbin.1\thigh\tBacillus\tBacillus cereus\tBacillus\t0\t0\t0\t\t\t\t\t\t\n'
} > "$W"/lens_by_bin.tsv
{ printf 'bin_id\tncbi_taxid\tncbi_name\tgtdb_genus\tgtdb_species\tgtdb_only\treason_unmatched\n'
  printf 'B1\t562\tEscherichia coli\tEscherichia\tEscherichia coli\tno\t\n'
  printf 'B2\t551\tErwinia aphidicola\tErwinia\tErwinia aphidicola\tno\t\n'
  printf 'B3\t562\tEscherichia coli\tEscherichia\tEscherichia coli\tno\t\n'
  printf 'B4\t53335\tPantoea agglomerans\tPantoea\tPantoea agglomerans\tno\t\n'
  printf 'B5\t573\tKlebsiella pneumoniae\tKlebsiella\tKlebsiella pneumoniae\tno\t\n'
  printf 'B6\t\t\tBacillus\tBacillus cereus\tyes\tno NCBI taxon for the GTDB name\n'; } > "$W"/map.tsv
{ printf 'taxid\tncbi_name\tcombined_call\n'
  printf '562\tEscherichia coli\testablished\n573\tKlebsiella pneumoniae\temerging\n'
  printf '551\tErwinia aphidicola\tnot_counted\n'; } > "$W"/s12bf.tsv
{ printf 'taxid\tspecies\thost_group\tcall\n'
  printf '562\tEscherichia coli\tanimal\temerging\n'
  printf '551\tErwinia aphidicola\tplant\testablished\n'
  printf '53335\tPantoea agglomerans\tplant\tno_evidence\n'; } > "$W"/s12bh.tsv
# as patch 12 writes it: `diet_sheet` raw, `diet` already merged (fruit and nectar -> plant)
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\n'
  printf 'A1\tP1\tbat1\tfruit\tplant\nA2\tP1\tbat2\tinsect\tinsect\nA3\tP2\tbird1\tnectar\tplant\n'
  printf 'A4\tP2\tbird2\tfish\tfish\nA5\tP2\tbat3\tfruit\tplant\n'; } > "$W"/by_animal.tsv

SET=$($PY -I - <<'EOF'
import json
print(json.dumps({"host_groups": ["animal", "human", "plant"],
                  "flag_columns": ["lens_flag", "lens_flag_bacteria_only", "bacterial_lens_flag",
                                   "bacterial_lens_flag_bacteria_only"],
                  "flag_column": "lens_flag_bacteria_only", "figure1_flag_column": "lens_flag",
                  "lens_filter": {"plant": "all", "human": "commensal", "animal": "commensal",
                                  "shared": "all", "generic": "all"},
                  "bin_flag": {"min_diagnostic_hits": 3,
                               "genera": {"animal": ["Escherichia", "Klebsiella"],
                                          "human": ["Escherichia", "Klebsiella"],
                                          "plant": ["Erwinia", "Pantoea"]}},
                  "combined_calls": ["established", "emerging"],
                  "pathogen_calls": ["established", "emerging"],
                  "expected": {"bins_in_table_S14g": 6, "animals_in_the_set": 5,
                               "bins_flagged_distinct": 5, "bins_flagged_animal": 2,
                               "bins_flagged_human": 2, "bins_flagged_plant": 2,
                               "bins_flagged_exactly_animal_and_human": 1, "bins_flagged_exactly_human": 1,
                               "animals_with_a_flagged_bin_distinct": 3,
                               "animals_with_a_flagged_bin_animal": 2,
                               "animals_with_a_flagged_bin_human": 2,
                               "animals_with_a_flagged_bin_plant": 2}}, separators=(",", ":")))
EOF
)
$PY -I "$S" "$W"/lens_by_bin.tsv "$W"/map.tsv "$W"/s12bf.tsv "$W"/s12bh.tsv "$W"/by_animal.tsv "$SET" "$W"/out > "$W"/run.log 2>&1 \
  || { echo "FAIL the step ran"; cat "$W"/run.log; exit 1; }
B=$W/out/lens_flagged_bins.tsv
M=$W/out/lens_flag_summary.tsv
K=$W/out/lens_flag_checks.tsv

# ---- (a) the flagged-bin table -------------------------------------------------------------------------------
ok "S14ag holds the five flagged bins and not the unflagged one" '[ "$(tail -n +2 "$B" | wc -l)" = 5 ] && ! cut -f1 "$B" | grep -qx B6'
OUT=flag; ok "B1 keeps the flag written in the file, both lenses" '[ "$(srow "$B" bin_id=B1)" = "animal;human" ]'
OUT=flagged_animal; ok "B1 is flagged animal" '[ "$(srow "$B" bin_id=B1)" = yes ]'
OUT=flagged_plant; ok "B1 is not flagged plant" '[ "$(srow "$B" bin_id=B1)" = no ]'
OUT=animal_diagnostic_hits; ok "the animal hits come from the commensal column of the bacteria-only layer" '[ "$(srow "$B" bin_id=B1)" = 5 ]'
OUT=human_diagnostic_hits; ok "the human hits come from the commensal column" '[ "$(srow "$B" bin_id=B1)" = 4 ]'
OUT=plant_diagnostic_hits; ok "the plant hits come from the all-relatives column" '[ "$(srow "$B" bin_id=B2)" = 3 ]'
OUT=plant_diagnostic_hits; ok "a flagged bin still reports the hits of a lens it is not flagged for" '[ "$(srow "$B" bin_id=B1)" = 0 ]'
OUT=ncbi_species; ok "the NCBI species comes from patch 29 map" '[ "$(srow "$B" bin_id=B4)" = "Pantoea agglomerans" ]'
OUT=human_pathogen_call_S12bf; ok "B1 is marked a counted human pathogen" '[ "$(srow "$B" bin_id=B1)" = established ]'
OUT=animal_pathogen_call_S12bh; ok "B1 is marked a counted animal pathogen" '[ "$(srow "$B" bin_id=B1)" = emerging ]'
OUT=plant_pathogen_call_S12bh; ok "B2 is marked a counted plant pathogen" '[ "$(srow "$B" bin_id=B2)" = established ]'
OUT=plant_pathogen_call_S12bh; ok "a no_evidence species is not marked" '[ -z "$(srow "$B" bin_id=B4)" ]'
OUT=human_pathogen_call_S12bf; ok "an uncounted species is not marked" '[ -z "$(srow "$B" bin_id=B2)" ]'
OUT=flag_columns_agree; ok "B5 is the bin whose four flag columns differ" '[ "$(srow "$B" bin_id=B5)" = no ]'
OUT=flag_columns_agree; ok "B1 four flag columns agree" '[ "$(srow "$B" bin_id=B1)" = yes ]'
OUT=diet; ok "fruit and nectar are merged as plant" '[ "$(srow "$B" bin_id=B5)" = plant ]'
OUT=diet_sheet; ok "the sheet diet is kept beside it" '[ "$(srow "$B" bin_id=B5)" = nectar ]'
ok "the step writes the four flag columns of Table S14g into S14ag" 'head -1 "$B" | tr "\t" "\n" | grep -qx bacterial_lens_flag_bacteria_only'
ok "S14ag names no bin twice" '[ "$(cut -f1 "$B" | tail -n +2 | sort -u | wc -l)" = 5 ]'

# ---- (b) the summary ------------------------------------------------------------------------------------------
OUT=bins; ok "all_host_groups counts the distinct bins" '[ "$(srow "$M" row_type=all_host_groups)" = 5 ]'
OUT=bins; ok "all_host_groups_summed is 2+2+2" '[ "$(srow "$M" row_type=all_host_groups_summed)" = 6 ]'
OUT=animals; ok "all_host_groups counts the distinct animals" '[ "$(srow "$M" row_type=all_host_groups)" = 3 ]'
OUT=animals; ok "all_host_groups_summed adds the animals over the groups" '[ "$(srow "$M" row_type=all_host_groups_summed)" = 6 ]'
OUT=denominator_animals; ok "the share denominator is every animal of the set" '[ "$(srow "$M" row_type=all_host_groups)" = 5 ]'
OUT=animals_share_pct; ok "3 of 5 animals is 60 %" '[ "$(srow "$M" row_type=all_host_groups)" = 60 ]'
OUT=bins; ok "the animal host-group row has two bins" '[ "$(srow "$M" row_type=host_group host_group=animal)" = 2 ]'
OUT=bins; ok "the flag combination animal;human has one bin" '[ "$(srow "$M" row_type=flag_combination "host_group=animal;human")" = 1 ]'
OUT=bins; ok "the flag combination plant has two bins" '[ "$(srow "$M" row_type=flag_combination host_group=plant)" = 2 ]'
ok "the flag combinations add up to the distinct bins" '[ "$(awk -F"\t" "NR==1{for(i=1;i<=NF;i++)h[\$i]=i; next} \$h[\"row_type\"]==\"flag_combination\"{s+=\$h[\"bins\"]} END{print s}" "$M")" = 5 ]'
OUT=denominator_animals; ok "the plant diet holds three animals" '[ "$(srow "$M" row_type=diet host_group=animal diet=plant)" = 3 ]'
OUT=animals_share_pct; ok "one of three plant-diet animals has an animal-flagged bin" '[ "$(srow "$M" row_type=diet host_group=animal diet=plant)" = 33.33 ]'
OUT=animals_share_pct; ok "the single insect animal is 100 %" '[ "$(srow "$M" row_type=diet host_group=animal diet=insect)" = 100 ]'
OUT=bins; ok "the Kraken2 genus row is the genus the flag rule tests" '[ "$(srow "$M" row_type=kraken2_genus host_group=animal name=Escherichia)" = 2 ]'
OUT=bins; ok "the GTDB-Tk species rows are there too" '[ "$(srow "$M" row_type=gtdb_species host_group=plant "name=Erwinia aphidicola")" = 1 ]'
OUT=ncbi_species; ok "a species row carries its NCBI name" '[ "$(srow "$M" row_type=gtdb_species host_group=plant "name=Pantoea agglomerans")" = "Pantoea agglomerans" ]'
OUT=human_pathogen_call_S12bf; ok "a species row is marked a counted human pathogen" '[ "$(srow "$M" row_type=gtdb_species host_group=animal "name=Escherichia coli")" = established ]'
OUT=animal_pathogen_call_S12bh; ok "a species row is marked a counted animal pathogen" '[ "$(srow "$M" row_type=gtdb_species host_group=animal "name=Escherichia coli")" = emerging ]'
ok "every genus and species of every host group is listed, none dropped" '[ "$(awk -F"\t" "NR==1{for(i=1;i<=NF;i++)h[\$i]=i; next} \$h[\"row_type\"]==\"gtdb_species\"{n++} END{print n}" "$M")" = 5 ]'
ok "the summary has one row_type column and no two rows of the same kind collide" '[ "$(cut -f1 "$M" | tail -n +2 | sort -u | tr "\n" " ")" = "all_host_groups all_host_groups_summed diet flag_combination gtdb_genus gtdb_species host_group kraken2_genus " ]'

# ---- (c) the checks -------------------------------------------------------------------------------------------
for c in bins_in_table_S14g animals_in_the_set bins_flagged_distinct bins_flagged_animal bins_flagged_human \
         bins_flagged_plant bins_flagged_exactly_animal_and_human bins_flagged_exactly_human \
         animals_with_a_flagged_bin_distinct animals_with_a_flagged_bin_animal \
         animals_with_a_flagged_bin_human animals_with_a_flagged_bin_plant; do
  ok "check $c agrees with the expected count" '[ "$(val "$K" '"$c"' agrees)" = yes ]'
done
ok "the sum over the host groups is 6 and is named a sum" '[ "$(val "$K" bins_flagged_summed_over_host_groups value)" = 6 ] && [ "$(val "$K" bins_flagged_summed_over_host_groups kind)" = sum ]'
ok "the sum over the host groups carries no expected value of its own" '[ -z "$(val "$K" bins_flagged_summed_over_host_groups expected)" ]'
ok "the animal sum over the host groups is 6 and is named a sum" '[ "$(val "$K" animals_with_a_flagged_bin_summed_over_host_groups value)" = 6 ]'
ok "the distinct rows are named distinct" '[ "$(val "$K" bins_flagged_distinct kind)" = distinct ] && [ "$(val "$K" animals_with_a_flagged_bin_distinct kind)" = distinct ]'
ok "the flag combinations are checked against the distinct bins" '[ "$(val "$K" bins_flagged_summed_over_flag_combinations agrees)" = yes ]'
ok "the column this patch reads counts five bins" '[ "$(val "$K" bins_flagged_in_column_lens_flag_bacteria_only value)" = 5 ]'
ok "the emptied bacterial_lens_flag column is caught" '[ "$(val "$K" bins_flagged_in_column_bacterial_lens_flag value)" = 4 ] && [ "$(val "$K" bins_flagged_in_column_bacterial_lens_flag agrees)" = no ]'
ok "the bin-by-bin disagreement is counted and B5 named" '[ "$(val "$K" bins_whose_four_flag_columns_differ value)" = 1 ] && val "$K" bins_whose_four_flag_columns_differ note | grep -q B5'
ok "the disagreement file is written when a bin disagrees" '[ -s "$W"/out/flag_column_disagreements.tsv ]'
ok "Figure 1 column row names lens_flag" '[ "$(val "$K" flag_column_behind_Figure_1 value)" = lens_flag ]'
ok "the column this patch reads is recorded" '[ "$(val "$K" flag_column_read_by_this_patch value)" = lens_flag_bacteria_only ]'
ok "the species-to-lens row says no table enters a flag" '[ "$(val "$K" species_to_lens_table_behind_the_flags value)" = none ]'
ok "no two check rows are the same check" '[ "$(cut -f1 "$K" | tail -n +2 | sort | uniq -d | wc -l)" = 0 ]'
ok "a check row with an expected value always says agrees" 'awk -F"\t" "NR>1 && \$4!=\"\" && \$5!=\"yes\" && \$5!=\"no\"{n++} END{exit n>0}" "$K"'

# ---- (d) no species-to-lens table enters a flag, read off the paper's own script -------------------------------
V=workflow/scripts/virulence_lens.py
ok "bin_flag reads lens_counts and nothing else" 'grep -q "hits = lens_counts(run, key, sc)" "$V"'
ok "lens_counts reads only the PHI-base bin counters" 'grep -q "counts = {\"all\": SC\[sc\]\[\"bin_diag\"\]\[(run, key)\], \"commensal\": SC\[sc\]\[\"bin_com\"\]\[(run, key)\]}" "$V"'
ok "SPECIES_LENS is used once, in the VFDB / Victors / E. coli set loop" '[ "$(grep -c "SPECIES_LENS.get" "$V")" = 1 ]'
ok "the species-lens label reaches the db_ columns only" 'grep -q "db_bin\[(run, key)\]\[col\] += 1" "$V"'

# ---- (e) the shipped files ------------------------------------------------------------------------------------
ok "the numbering file numbers exactly the three tables" '[ "$(grep -vc "^#" "$N")" = 4 ]'
for t in S14ag S14ah S14ai; do ok "$t is numbered" 'cut -f1 "$N" | grep -qx '"$t"''; done
ok "the numbers are free of every other numbering file" '[ -z "$(cat $C/paper_numbering_patch*.tsv | grep -v "^#" | grep -v "^item	" | cut -f1 | sort | uniq -d)" ]'
ok "each numbered source is a table the step writes" 'for s in $(grep -v "^#" "$N" | tail -n +2 | cut -f6); do [ -f "$W/out/$s" ] || exit 1; done'
ok "every caption is one line" '[ "$(grep -vc "^#" "$N")" = "$(grep -v "^#" "$N" | wc -l)" ]'
ok "both new targets have a resources row" 'grep -q "^post_lens_flag_bins_42\s" "$RES" && grep -q "^post_lens_flag_bins_42_tables\s" "$RES"'
ok "the rule file declares both rules local" 'grep -q "^localrules: post_lens_flag_bins_42_tables, post_lens_flag_bins_42$" "$SMK"'
ok "the rule file writes under its own folder only" '[ "$(grep -c "P42 = f\"{O}/lens_flag_bins_42\"" "$SMK")" = 1 ]'
ok "the rule file reads Table S14g and does not write it" 'grep -q "lens_by_bin=f\"{P11_WORK}/lens_by_bin.tsv\"" "$SMK" && ! grep -q "output:.*lens_by_bin" "$SMK"'
ok "the patch touches no other script" '[ -z "$(cd "$TOP" && git diff --name-only HEAD -- . ":(exclude)*42*" ":(exclude)docs/csc/post/p42*")" ]'
ok "the docs name the four flag columns and the Figure 1 column" 'grep -q "lens_flag_bacteria_only" docs/csc/post/p42_lens_flag_bins.md && grep -q "Figure 1 uses .lens_flag., column 98" docs/csc/post/p42_lens_flag_bins.md'

echo; [ $fail -eq 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }

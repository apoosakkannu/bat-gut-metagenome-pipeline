#!/usr/bin/env bash
# scripts/csc/post/plant_contigs_16.py on a small built tree: four animals in three diets, Kraken2 reports and contig
# labels, an S4 with Gibbsiella quercinecans bins (one kept, one left out by patch 10, one not analysed), patch 9's
# tables built by pathogen_extended.py on the same S4, a patch 4 plant screen row. Standard library, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/plant_contigs_16.py
C=config/csc/post
L=$C/plant_list_patch16.tsv
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
val() { awk -F'\t' -v k="$2" -v c="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==k{print $h[c]}' "$1"; }
sel() { awk -F'\t' -v a="$2" -v l="$3" -v n="$4" -v c="$5" -v p="${6:-0.05pct}" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h["presence_rule"]==p&&$h["animal_set"]==a&&$h["level"]==l&&$h["name"]==n{print $h[c]}' "$1"; }

# Sheet: B1 fruit (P1), B2 insect (P1), B3 blood (P2), B4 insect (P2).
{ printf 'sample\truns\tstudy\tspecies\tdiet\tgbp\n'
  printf 'B1\tB1\tP1\tsp1\tfruit\t6\nB2\tB2\tP1\tsp2\tinsect\t6\nB3\tB3\tP2\tsp3\tblood\t6\nB4\tB4\tP2\tsp2\tinsect\t6\n'; } > "$W"/samples.tsv
printf 'B1\nB2\nB3\nB4\n' > "$W"/post.txt
REP=$'50\t10\t0\tR\t1\troot\n40\t8\t0\tD\t2\t  Bacteria\n'
REP+=$'2\t1\t0\tG\t551\t    Erwinia\n2\t1\t1\tS\t1700\t      Erwinia aphidicola\n'
REP+=$'2\t1\t0\tG\t53335\t    Pantoea\n2\t1\t1\tS\t472705\t      Pantoea allii\n'
REP+=$'2\t1\t0\tG\t929812\t    Gibbsiella\n2\t1\t1\tS\t929813\t      Gibbsiella quercinecans\n'
REP+=$'2\t1\t0\tG\t2370\t    Xylella\n2\t1\t1\tS\t2371\t      Xylella fastidiosa\n'
REP+=$'2\t1\t0\tG\t286\t    Pseudomonas\n2\t1\t1\tS\t317\t      Pseudomonas syringae\n'
for a in B1 B2 B3 B4; do mkdir -p "$W"/samples/$a/kraken2 "$W"/samples/$a/bins/refined_bins; printf '%s' "$REP" > "$W"/samples/$a/kraken2/report.txt; done
lab() { local a=$1; shift; { printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\n'; for x in "$@"; do printf '%s\n' "$x"; done; } | tr ' ' '\t' | gzip -n > "$W"/samples/$a/contig_labels.tsv.gz; }
# B1: E. aphidicola (in bin.1) + G. quercinecans (in bin.2) + unclassified. B2: P. allii + X. fastidiosa + 2 unclassified
# (each taxon 1 of 4 set B contigs = 25 %). B3: P. syringae + G. quercinecans + unclassified. B4: unclassified only.
lab B1 "a1 5000 1700 no" "a2 6000 929813 no" "a3 21000000 0 no"
lab B2 "b1 900 472705 no" "b2 800 2371 no" "b3 300 2371 no" "b4 20000000 0 no" "b5 900 0 no"
lab B3 "c1 700 317 no" "c2 4000 929813 no" "c3 22000000 0 no"
lab B4 "d1 25000000 0 no"
printf '>a1\nACGT\n' > "$W"/samples/B1/bins/refined_bins/bin.1.fa
printf '>a2\nACGT\n' > "$W"/samples/B1/bins/refined_bins/bin.2.fa
printf '>c2\nACGT\n' > "$W"/samples/B3/bins/refined_bins/bin.1.fa
H='bin_id\trun_accession\tsample_id\thost\tbin\tquality\tcheckm2_completeness\tcheckm2_contamination\tsize_bp\tcontigs\tmean_depth\tgtdb_genus\tgtdb_species\tgtdb_closest_reference\tgtdb_closest_ani\tgtdb_closest_af\tgtdb_ani_source\tspecies_at_95ani\teukaryotic_flag\tbacterial\tanalysis_set\n'
{ printf "$H"
  printf 'B1__bin.1\tB1\tB1\th\tbin.1\thigh\t95\t1\t3000000\t40\t10\tErwinia\tErwinia aphidicola\tGCF_054780415.1\t99.24\t0.969\tclosest_genome\tyes\tno\tyes\tyes\n'
  printf 'B1__bin.2\tB1\tB1\th\tbin.2\thigh\t93\t1\t4000000\t50\t12\tGibbsiella\tGibbsiella quercinecans\tGCF_002291425.1\t98.21\t0.833\tclosest_genome\tyes\tno\tyes\tyes\n'
  printf 'B3__bin.1\tB3\tB3\th\tbin.1\thigh\t90\t2\t4100000\t60\t20\tGibbsiella\tGibbsiella quercinecans\tGCF_002291425.1\t98.47\t0.927\tclosest_genome\tyes\tno\tyes\tyes\n'
  printf 'B3__bin.2\tB3\tB3\th\tbin.2\tmedium\t70\t3\t5000000\t90\t8\tPseudomonas_E\tPseudomonas_E syringae\tGCF_000007805.1\t97.1\t0.8\tclosest_genome\tyes\tno\tyes\tyes\n'
  printf 'B2__bin.1\tB2\tB2\th\tbin.1\tlow\t40\t9\t2000000\t200\t3\tGibbsiella\tGibbsiella quercinecans\tGCF_002291425.1\t97.90\t0.512\tclosest_genome\tyes\tno\tyes\tno\n'; } > "$W"/S4.tsv
printf 'bin_id\ttaxon\nB3__bin.1\tGibbsiella quercinecans\n' > "$W"/excluded.tsv
printf 'sample\tset_b_mb\nB1\t21.011\nB2\t20.0026\nB3\t22.0047\nB4\t25\n' > "$W"/markers.tsv
{ printf 'run_accession\tbin\tskani_best_genus\tskani_best_species\tanib_confirms_ge95\n'
  printf 'B1\tbin.1\tErwinia\taphidicola\tyes\nB3\tbin.2\tPseudomonas\tsyringae\tno\n'; } > "$W"/screen.tsv
# Patch 9 itself on the same S4 (its own list), for the p9_ columns.
$PY -I scripts/csc/post/pathogen_extended.py $C/pathogen_taxa_second_paper.tsv $C/pathogen_taxa_second_paper_extension.tsv \
  $C/reagent_contaminants_salter_2014.tsv $C/rule_b_non_pathogen_species.tsv $C/group_genus_pathogen_side_only.tsv \
  "$W"/S4.tsv "$W"/samples.tsv '' "$W"/p9 > "$W"/p9.log

ok "the list: 53 + 3 rows, the 53 equal to config/plant_pathogen_taxa.tsv's species with a genome" '$PY -I -c "
import sys, importlib.util
spec = importlib.util.spec_from_file_location(\"m\", sys.argv[1]); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
r = m.check_list(sys.argv[2], \"config/plant_pathogen_taxa.tsv\"); sys.exit(0 if len(r) == 56 else 1)" $S $L'
grep -v -P '^Lonsdalea quercina\t' $L > "$W"/short_list.tsv
ok "a list that drops one of the 53 stops the step" '! $PY -I $S bins "$W"/short_list.tsv config/plant_pathogen_taxa.tsv $C/reagent_contaminants_salter_2014.tsv $C/rule_b_non_pathogen_species.tsv $C/group_genus_pathogen_side_only.tsv "$W"/S4.tsv "$W"/samples.tsv "" "$W"/x > "$W"/x.log 2>&1 && grep -q "rows of list_group plant_pathogen_taxa, expected 53" "$W"/x.log'

$PY -I $S bins $L config/plant_pathogen_taxa.tsv $C/reagent_contaminants_salter_2014.tsv $C/rule_b_non_pathogen_species.tsv \
  $C/group_genus_pathogen_side_only.tsv "$W"/S4.tsv "$W"/samples.tsv '' "$W"/bins > "$W"/bins.log
SET='{"min_bp":500,"min_mb":20,"n_perm":999,"seed":1,"presence_pct":[0.05,40],"min_carriers_taxon_test":2}'
$PY -I $S taxa $L config/plant_pathogen_taxa.tsv $C/ncbi_to_gtdb_names_patch16.tsv $C/rule_b_non_pathogen_species.tsv \
  $C/group_genus_pathogen_side_only.tsv "$W"/samples.tsv "$W"/post.txt "$W"/samples "$W"/S4.tsv "$W"/bins "$W"/excluded.tsv \
  "$W"/markers.tsv "$W"/p9/pathogen_taxa_extended.tsv "$W"/screen.tsv "$SET" "$W"/out P1 > "$W"/taxa.log
O="$W"/out
T=$O/taxa_contigs.tsv
ok "56 taxon rows; category = list_group" '[ $(($(wc -l < $T) - 1)) = 56 ] && [ "$(val $T "Gibbsiella quercinecans" category)" = added ] && [ "$(val $T "Erwinia aphidicola" category)" = plant_pathogen_taxa ]'
ok "G. quercinecans: contigs in B1 and B3, kept bin B1 only (B3 left out by patch 10, B2 not analysed)" '[ "$(val $T "Gibbsiella quercinecans" contig_animals)" = 2 ] && [ "$(val $T "Gibbsiella quercinecans" bins)" = 1 ] && [ "$(val $T "Gibbsiella quercinecans" bins_any_bin_row)" = 2 ] && [ "$(val $T "Gibbsiella quercinecans" found_as)" = contigs_and_bins ]'
ok "G. quercinecans: same bins as patch 9; no ANI-screen value for an added taxon" '[ "$(val $T "Gibbsiella quercinecans" p9_bins)" = 1 ] && [ "$(val $T "Gibbsiella quercinecans" p9_bin_animals)" = 1 ] && [ "$(val $T "Gibbsiella quercinecans" bins_ani_screen)" = NA ]'
ok "E. aphidicola: contig + bin + ANI screen bin in B1; not a patch 9 taxon" '[ "$(val $T "Erwinia aphidicola" contig_animals)" = 1 ] && [ "$(val $T "Erwinia aphidicola" bins)" = 1 ] && [ "$(val $T "Erwinia aphidicola" bins_ani_screen)" = 1 ] && [ "$(val $T "Erwinia aphidicola" p9_bins)" = NA ]'
ok "P. syringae: bin through the GTDB suffix (Pseudomonas_E), ANI screen does not confirm it" '[ "$(val $T "Pseudomonas syringae" bins)" = 1 ] && [ "$(val $T "Pseudomonas syringae" bins_ani_screen)" = 0 ] && [ "$(val $T "Pseudomonas syringae" contig_animals)" = 1 ]'
ok "Xylella genus row and X. fastidiosa species row both from the B2 contig (300 bp contig ignored)" '[ "$(val $T Xylella contig_animals)" = 1 ] && [ "$(val $T "Xylella fastidiosa" contig_animals)" = 1 ] && [ "$(val $T Xylella contigs)" = 1 ]'
ok "relative rule: P. allii 1 of 4 set B contigs in B2, present at 0.05 %, not at 40 %" '[ "$(val $T "Pantoea allii" contig_animals)" = 1 ] && [ "$(val $T "Pantoea allii" contig_animals_40pct)" = 0 ] && [ "$(val $O/by_animal.tsv B2 set_b_contigs)" = 4 ]'
ok "summary: taxa found on contigs 6, as bins 3, patch 9 taxa agree" '[ "$(val $O/summary.tsv "0.05pct: taxa found on contigs" value)" = 6 ] && [ "$(val $O/summary.tsv "taxa as bins (GTDB-Tk names, patch 9'"'"'s method)" value)" = 3 ] && [ "$(val $O/summary.tsv "patch 9 plant-group taxa whose bins differ from patch 9'"'"'s" value)" = none ]'
ok "taxa per list: 53 / 3 / 56 (no human or animal list)" 'grep -q "^taxa per list: plant_pathogen_taxa 53; added 3; plant_pathogen_list 56$" "$W"/taxa.log'
ok "tests: whole-list row 3 of 4 carriers, insect 1/2; list_group rows" '[ "$(sel $O/tests.tsv all list plant_pathogen_list carrier_animals)" = 3 ] && [ "$(sel $O/tests.tsv all list plant_pathogen_list insect_carriers_of_n)" = 1/2 ] && [ "$(sel $O/tests.tsv all category added carrier_animals)" = 3 ]'
ok "no ANI screen file: the screen columns are NA" '$PY -I $S taxa $L config/plant_pathogen_taxa.tsv $C/ncbi_to_gtdb_names_patch16.tsv $C/rule_b_non_pathogen_species.tsv $C/group_genus_pathogen_side_only.tsv "$W"/samples.tsv "$W"/post.txt "$W"/samples "$W"/S4.tsv "$W"/bins "$W"/excluded.tsv "$W"/markers.tsv "$W"/p9/pathogen_taxa_extended.tsv "" "$SET" "$W"/out2 P1 > "$W"/taxa2.log && [ "$(val $W/out2/taxa_contigs.tsv "Erwinia aphidicola" bins_ani_screen)" = NA ]'

$PY -I $S ani "$W"/S4.tsv "$W"/samples.tsv "$W"/bins "$W"/excluded.tsv "Gibbsiella quercinecans" "$W"/ani.tsv > "$W"/ani.log
A="$W"/ani.tsv
ok "ANI table: the three Gibbsiella bins with GTDB-Tk ANI and AF" '[ $(($(wc -l < $A) - 1)) = 3 ] && [ "$(val $A B1__bin.2 gtdb_closest_ani)" = 98.21 ] && [ "$(val $A B3__bin.1 gtdb_closest_af)" = 0.927 ] && [ "$(val $A B2__bin.1 gtdb_closest_ani)" = 97.90 ]'
ok "ANI table: analysed / left out / kept flags and diet" '[ "$(val $A B1__bin.2 kept_in_bins_step)" = yes ] && [ "$(val $A B3__bin.1 left_out_patch10)" = yes ] && [ "$(val $A B3__bin.1 kept_in_bins_step)" = no ] && [ "$(val $A B2__bin.1 analysis_set)" = no ] && [ "$(val $A B1__bin.2 diet)" = plant ]'
[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

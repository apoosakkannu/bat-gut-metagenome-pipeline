#!/usr/bin/env bash
# scripts/csc/post/pathogen_contigs_12.py on a small built tree: six animals in three diets, Kraken2 reports and contig
# labels, one bin set, patch 9's tables built by pathogen_extended.py on the same S4. Standard library, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/pathogen_contigs_12.py
C=config/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
val() { awk -F'\t' -v k="$2" -v c="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==k{print $h[c]}' "$1"; }
# sel FILE SET LEVEL NAME COLUMN [RULE]: rows of tests / by_diet tables; RULE (presence_rule) defaults to 0.05pct.
sel() { awk -F'\t' -v a="$2" -v l="$3" -v n="$4" -v c="$5" -v p="${6:-0.05pct}" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h["presence_rule"]==p&&$h["animal_set"]==a&&$h["level"]==l&&$h["name"]==n{print $h[c]}' "$1"; }

# Sheet: A1 A2 fruit/nectar (plant, study P1), A3 A4 insect (P1 and P2), A5 A6 blood (P1, P2). P1 has three diets.
{ printf 'sample\truns\tstudy\tspecies\tdiet\tgbp\n'
  printf 'A1\tA1\tP1\tsp1\tfruit\t6\nA2\tA2\tP1\tsp2\tnectar\t6\nA3\tA3\tP1\tsp3\tinsect\t6\n'
  printf 'A4\tA4\tP2\tsp3\tinsect\t6\nA5\tA5\tP1\tsp4\tblood\t6\nA6\tA6\tP2\tsp4\tblood\t6\n'; } > "$W"/samples.tsv
printf 'A1\nA2\nA3\nA4\nA5\nA6\n' > "$W"/post.txt
# One Kraken2 tree for every animal: Bacteria > Escherichia (coli; Shigella flexneri under Shigella), Clostridium
# perfringens, Streptococcus gallolyticus subsp. pasteurianus, Yersinia entomophaga, Homo sapiens, Enterobacterales.
REP=$'50\t10\t0\tR\t1\troot\n40\t8\t0\tD\t2\t  Bacteria\n5\t1\t0\tO\t91347\t    Enterobacterales\n'
REP+=$'5\t1\t1\tG\t561\t      Escherichia\n3\t1\t1\tS\t562\t        Escherichia coli\n'
REP+=$'2\t1\t0\tG\t620\t      Shigella\n2\t1\t1\tS\t623\t        Shigella flexneri\n'
REP+=$'2\t1\t0\tG\t1485\t      Clostridium\n2\t1\t1\tS\t1502\t        Clostridium perfringens\n'
REP+=$'2\t1\t0\tG\t1301\t      Streptococcus\n2\t1\t0\tS\t1304\t        Streptococcus gallolyticus\n2\t1\t1\tS1\t197614\t          Streptococcus gallolyticus subsp. pasteurianus\n'
REP+=$'2\t1\t1\tS\t1\t      Yersinia entomophaga\n'
REP+=$'5\t1\t1\tD\t2759\t  Eukaryota\n5\t1\t1\tS\t9606\t    Homo sapiens\n'
# Fix the Yersinia taxid (1 is the root above); use 935293 and a genus line.
REP=${REP//$'\t1\t      Yersinia entomophaga'/$'\t935293\t      Yersinia entomophaga'}
REP=${REP/$'2\t1\t1\tS\t935293\t      Yersinia entomophaga'/$'2\t1\t0\tG\t629\t      Yersinia\n2\t1\t1\tS\t935293\t        Yersinia entomophaga'}
for a in A1 A2 A3 A4 A5 A6; do mkdir -p "$W"/samples/$a/kraken2 "$W"/samples/$a/bins/refined_bins; printf '%s' "$REP" > "$W"/samples/$a/kraken2/report.txt; done
lab() { local a=$1; shift; { printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\n'; for x in "$@"; do printf '%s\n' "$x"; done; } | tr ' ' '\t' | gzip -n > "$W"/samples/$a/contig_labels.tsv.gz; }
# A1: E. coli x2 (one 400 bp: below 500, ignored), unclassified 20 Mb. A2: Shigella flexneri + Shigella genus only.
# A3: C. perfringens (-> Sarcina perfringens). A4: S. pasteurianus subspecies + Yersinia entomophaga (rule B).
# A5: E. coli in a bin + Homo sapiens 30 Mb (not set B). A6: Enterobacterales only (above the genus) and 10 Mb.
lab A1 "a1 1000 562 no" "a2 400 562 no" "a3 20000000 0 no"
lab A2 "b1 800 623 no" "b2 900 620 no" "b3 25000000 0 no"
lab A3 "c1 700 1502 no" "c2 21000000 0 no"
lab A4 "d1 600 197614 no" "d2 600 935293 no" "d3 30000000 0 no"
lab A5 "e1 5000 562 no" "e2 30000000 9606 yes" "e3 22000000 0 no"
lab A6 "f1 900 91347 no" "f2 10000000 0 no"
printf '>e1\nACGT\n' > "$W"/samples/A5/bins/refined_bins/bin.1.fa
printf '>b1\nACGT\n' > "$W"/samples/A2/bins/refined_bins/bin.1.fa
# S4: A5 bin.1 E. coli; A2 bin.1 Escherichia flexneri; A6 bin.1 E. coli but left out by patch 10.
{ printf 'bin_id\trun_accession\tsample_id\thost\tbin\tquality\tgtdb_genus\tgtdb_species\tmean_depth\teukaryotic_flag\tbacterial\tanalysis_set\n'
  printf 'A5__bin.1\tA5\tA5\th\tbin.1\thigh\tEscherichia\tEscherichia coli\t10\tno\tyes\tyes\n'
  printf 'A2__bin.1\tA2\tA2\th\tbin.1\thigh\tEscherichia\tEscherichia flexneri\t10\tno\tyes\tyes\n'
  printf 'A6__bin.1\tA6\tA6\th\tbin.1\thigh\tEscherichia\tEscherichia coli\t10\tno\tyes\tyes\n'; } > "$W"/S4.tsv
printf 'bin_id\ttaxon\nA6__bin.1\tEscherichia coli\n' > "$W"/excluded.tsv
{ printf 'sample\tset_b_mb\n'; for a in A1 A2 A3 A4 A5 A6; do :; done
  printf 'A1\t20.001\nA2\t25.0017\nA3\t21.0007\nA4\t30.0012\nA5\t22.005\n'; } > "$W"/markers.tsv
$PY -I scripts/csc/post/pathogen_extended.py $C/pathogen_taxa_second_paper.tsv $C/pathogen_taxa_second_paper_extension.tsv \
  $C/reagent_contaminants_salter_2014.tsv $C/rule_b_non_pathogen_species.tsv $C/group_genus_pathogen_side_only.tsv \
  "$W"/S4.tsv "$W"/samples.tsv '' "$W"/p9 > "$W"/p9.log
# Categories as pathogen_two_groups.py reads them: every list taxon *_human except the animal_human group, and E. coli
# moved to the animal list (so the lists come from the file, not from the groups).
$PY -I -c "
import sys, importlib.util
sys.path.insert(0, 'workflow/scripts')
spec = importlib.util.spec_from_file_location('m', 'scripts/csc/post/pathogen_extended.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
t, _ = m.load_targets(*sys.argv[1:4])
with open(sys.argv[4], 'w') as h:
    h.write('label\tcategory\tbasis\n')
    for x in t:
        if x['group'] in ('pathogen', 'animal_human', 'human_opportunist'):
            c = 'established_animal' if x['group'] == 'animal_human' or x['label'] == 'Escherichia coli' else 'established_human'
            h.write(x['label'] + '\t' + c + '\ttest\n')
" $C/pathogen_taxa_second_paper.tsv $C/pathogen_taxa_second_paper_extension.tsv $C/group_genus_pathogen_side_only.tsv "$W"/cat.tsv
head -40 "$W"/cat.tsv > "$W"/cat_a.tsv; { head -1 "$W"/cat.tsv; tail -n +41 "$W"/cat.tsv; } > "$W"/cat_b.tsv
SET='{"min_bp":500,"min_mb":20,"n_perm":999,"seed":1,"expected_targets":71,"presence_pct":[0.05,40],"min_carriers_taxon_test":2,"list_categories":["'"$W"'/cat_a.tsv","'"$W"'/cat_b.tsv"]}'
$PY -I $S taxa $C/pathogen_taxa_second_paper.tsv $C/pathogen_taxa_second_paper_extension.tsv $C/rule_b_non_pathogen_species.tsv \
  $C/group_genus_pathogen_side_only.tsv $C/ncbi_to_gtdb_names_patch12.tsv "$W"/samples.tsv "$W"/post.txt "$W"/samples \
  "$W"/S4.tsv "$W"/p9/pathogen_bins_extended.tsv "$W"/p9/pathogen_taxa_extended.tsv "$W"/excluded.tsv "$W"/markers.tsv \
  "$SET" "$W"/out P1 > "$W"/taxa.log
O="$W"/out
ok "E. coli on contigs in A1 and A5 (400 bp contig ignored)" '[ "$(val $O/taxa_contigs.tsv "Escherichia coli" contig_animals)" = 2 ] && [ "$(val $O/taxa_contigs.tsv "Escherichia coli" contigs)" = 2 ]'
ok "E. coli also a bin in A5 only (A6 bin left out)" '[ "$(val $O/taxa_contigs.tsv "Escherichia coli" bin_animals)" = 1 ] && [ "$(val $O/taxa_contigs.tsv "Escherichia coli" animals_contigs_only)" = 1 ]'
ok "Shigella: flexneri converted + genus-only contig, both in A2" '[ "$(val $O/taxa_contigs.tsv Shigella contigs)" = 2 ] && [ "$(val $O/taxa_contigs.tsv Shigella found_as)" = contigs_and_bins ]'
ok "C. perfringens matched through Sarcina perfringens" '[ "$(val $O/taxa_contigs.tsv "Clostridium perfringens" contig_animals)" = 1 ] && [ "$(val $O/taxa_contigs.tsv "Clostridium perfringens" gtdb_names_on_contigs)" = "Sarcina perfringens" ]'
ok "S. pasteurianus from the NCBI subspecies, not S. gallolyticus" '[ "$(val $O/taxa_contigs.tsv "Streptococcus pasteurianus" contig_animals)" = 1 ] && [ "$(val $O/taxa_contigs.tsv "Streptococcus gallolyticus" contig_animals)" = 0 ]'
ok "71 taxa, found_as adds up" '[ $(($(wc -l < $O/taxa_contigs.tsv) - 1)) = 71 ] && [ "$(val $O/summary.tsv "0.05pct: taxa found on contigs" value)" = 4 ] && [ "$(val $O/summary.tsv "0.05pct: taxa not found" value)" = 67 ]'
ok "conversion table counts" '[ "$(val $O/name_conversion.tsv "Clostridium perfringens" contigs_converted)" = 1 ] && [ "$(val $O/name_conversion.tsv Shigella contigs_converted)" = 1 ] && [ "$(val $O/name_conversion.tsv "Shigella flexneri" contigs_converted)" = 1 ]'
ok "set B Mb from the plant screens; A6 falls back to the value computed here" '[ "$(val $O/by_animal.tsv A1 set_b_mb)" = 20.001 ] && [ "$(val $O/by_animal.tsv A6 set_b_mb_computed_here)" = 10.001 ] && [ "$(val $O/by_animal.tsv A5 set_b_mb_computed_here)" = 22.005 ]'
ok "animal sets: set_b_20mb drops A6, two_studies = P1" '[ "$(val $O/by_animal.tsv A6 in_set_b_20mb)" = no ] && [ "$(val $O/by_animal.tsv A4 in_two_studies)" = no ] && [ "$(val $O/by_animal.tsv A3 in_two_studies)" = yes ]'
ok "list row: 5 of 6 carriers, per-diet counts" '[ "$(sel $O/tests.tsv all list human_and_animal_list carrier_animals)" = 5 ] && [ "$(sel $O/tests.tsv all list human_and_animal_list blood_carriers_of_n)" = 1/2 ]'
# The relative rule: A4 has 3 set B contigs, 1 of them S. pasteurianus (33 %): present at 0.05 %, absent at 40 %.
ok "relative rule: S. pasteurianus present at 0.05 %, not at 40 %" '[ "$(val $O/taxa_contigs.tsv "Streptococcus pasteurianus" contig_animals_40pct)" = 0 ] && [ "$(val $O/taxa_contigs.tsv "Streptococcus pasteurianus" found_as_40pct)" = not_found ] && [ "$(val $O/by_animal.tsv A4 contigs_needed_40pct)" = 2 ] && [ "$(val $O/by_animal.tsv A4 set_b_contigs)" = 3 ]'
ok "relative rule: denominator = set B contigs >= 500 bp (A5: Homo sapiens and nothing below 500 bp counted)" '[ "$(val $O/by_animal.tsv A5 set_b_contigs)" = 2 ] && [ "$(val $O/by_animal.tsv A1 set_b_contigs)" = 2 ] && [ "$(val $O/by_animal.tsv A1 labelled_contigs_all_lengths)" = 3 ]'
ok "list row at 40 %: 4 of 6 carriers (A4 drops)" '[ "$(sel $O/tests.tsv all list human_and_animal_list carrier_animals 40pct)" = 4 ]'
ok "taxa per animal by diet: plant median 1, quartiles 1-1; animal_list (E. coli) blood 0-1" '[ "$(awk -F"\t" "\$1==\"0.05pct\"&&\$2==\"all\"&&\$4==\"human_and_animal_list\"&&\$6==\"plant\"{print \$9\" \"\$10\" \"\$11}" $O/taxa_per_animal_by_diet.tsv)" = "1 1 1" ] && [ "$(awk -F"\t" "\$1==\"0.05pct\"&&\$2==\"all\"&&\$4==\"animal_list\"&&\$6==\"blood\"{print \$12\" \"\$13}" $O/taxa_per_animal_by_diet.tsv)" = "0 1" ]'
ok "Kruskal-Wallis rows: 3 categories + 2 lists + whole list per set and rule" '[ $(($(wc -l < $O/taxa_per_animal_tests.tsv) - 1)) = 36 ] && [ "$(sel $O/taxa_per_animal_tests.tsv all list human_and_animal_list df)" = 2 ]'
# S12ag: at 0.05 % E. coli, Shigella (also bins), C. perfringens, S. pasteurianus (contigs only); at 40 % S.
# pasteurianus drops out. All four are in the pathogen category / human_list placeholder.
fl() { awk -F'\t' -v p="$2" -v n="$3" -v c="$4" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==p&&$3==n{print $h[c]}' "$1"; }
ok "S12ag: whole list 4 found, 2 also bins, 2 only contigs at 0.05 %; 3 found at 40 %" '[ "$(fl $O/taxa_found_by_list.tsv 0.05pct human_and_animal_list found_on_contigs)" = 4 ] && [ "$(fl $O/taxa_found_by_list.tsv 0.05pct human_and_animal_list found_on_contigs_and_as_bins)" = 2 ] && [ "$(fl $O/taxa_found_by_list.tsv 0.05pct human_and_animal_list found_only_on_contigs)" = 2 ] && [ "$(fl $O/taxa_found_by_list.tsv 40pct human_and_animal_list found_on_contigs)" = 3 ]'
ok "S12ag: list sizes 57/10/4; lists from the category files: human 60, animal 11" '[ "$(fl $O/taxa_found_by_list.tsv 0.05pct pathogen taxa_in_list)" = 57 ] && [ "$(fl $O/taxa_found_by_list.tsv 0.05pct human_list taxa_in_list)" = 60 ] && [ "$(fl $O/taxa_found_by_list.tsv any_contig animal_list taxa_in_list)" = 11 ] && [ "$(val $O/taxa_contigs.tsv "Escherichia coli" list)" = animal_list ]'
ok "log prints taxa per list and found / bins / contigs-only per list" 'grep -q "^taxa per list: pathogen 57; animal_human 10; human_opportunist 4; human_list 60; animal_list 11; human_and_animal_list 71$" "$W"/taxa.log && grep -q "^0.05pct: human_and_animal_list: found on contigs / also as bins / only on contigs (of 71): 4 / 2 / 2; with any bin row (as pathogen_two_groups.py): 2 taxa, 2 of them found on contigs$" "$W"/taxa.log'
ok "S12z and S12af: asymptotic q beside the permutation q, never below the asymptotic p" '$PY -I -c "
import csv,sys
for f in sys.argv[1:]:
    for r in csv.DictReader(open(f),delimiter=\"\t\"):
        if r[\"q_bh_asymptotic\"]!=\"NA\" and float(r[\"q_bh_asymptotic\"])<float(r[\"p_asymptotic\"])-1e-12: sys.exit(1)" $O/tests.tsv $O/taxa_per_animal_tests.tsv'
ok "any bin row: E. coli also in A6 (bin left out by patch 10), kept bins A5 only" '[ "$(val $O/taxa_contigs.tsv "Escherichia coli" bin_animals_any_bin_row)" = 2 ] && [ "$(val $O/taxa_contigs.tsv "Escherichia coli" bin_animals)" = 1 ]'
ok "taxon rows below min_carriers_taxon_test (2) are not tested; E. coli (2 carriers) is" '[ "$(sel $O/tests.tsv all taxon "Clostridium perfringens" chi_square)" = NA ] && [ "$(sel $O/tests.tsv all taxon "Escherichia coli" chi_square)" != NA ] && [ "$(sel $O/tests.tsv all list human_and_animal_list chi_square)" != NA ]'
{ head -1 "$W"/cat.tsv; tail -n +3 "$W"/cat.tsv; } > "$W"/cat_short.tsv
ok "a list taxon without a category stops the step" '! $PY -I $S taxa $C/pathogen_taxa_second_paper.tsv $C/pathogen_taxa_second_paper_extension.tsv $C/rule_b_non_pathogen_species.tsv $C/group_genus_pathogen_side_only.tsv $C/ncbi_to_gtdb_names_patch12.tsv "$W"/samples.tsv "$W"/post.txt "$W"/samples "$W"/S4.tsv "$W"/p9/pathogen_bins_extended.tsv "$W"/p9/pathogen_taxa_extended.tsv "$W"/excluded.tsv "$W"/markers.tsv "${SET/cat_a.tsv\",\"$W\/cat_b.tsv/cat_short.tsv}" "$W"/out_x P1 > "$W"/x.log 2>&1 && grep -q "list taxa have no category" "$W"/x.log'
ok "pair table: A2 flexneri contig agrees with its bin" '[ "$(awk -F"\t" "\$1==\"Shigella flexneri\"{print \$6}" $O/name_pairs_in_bins.tsv)" = yes ]'
ok "q never below p" '$PY -I -c "
import csv,sys
for r in csv.DictReader(open(sys.argv[1]),delimiter=\"\t\"):
    if r[\"q_bh\"]!=\"NA\" and float(r[\"q_bh\"])<float(r[\"p_permutation\"])-1e-12: sys.exit(1)" $O/tests.tsv'
# acquired: A1 A5 carry a gene in a bin.
{ printf 'host_group\trun_accession\tsample_id\tacquired_genes_bin_n\tacquired_genes_bin\n'
  printf 'fruit\tA1\tA1\t2\tx;y\nnectar\tA2\tA2\t0\t\ninsect\tA3\tA3\t0\t\ninsect\tA4\tA4\t0\t\nblood\tA5\tA5\t1\tz\nblood\tA6\tA6\t0\t\n'; } > "$W"/acq.tsv
$PY -I $S acquired "$W"/acq.tsv "$W"/S4.tsv "$W"/excluded.tsv "$W"/samples.tsv $O/by_animal.tsv "$SET" $O P1 > "$W"/acq.log
ok "acquired: plant 1/2, blood 1/2 over all animals" '[ "$(awk -F"\t" "\$1==\"all\"&&\$2==\"all animals of the set\"{print \$11\" \"\$13}" $O/acquired_bins_tests.tsv)" = "1/2 1/2" ]'
ok "acquired: with-a-bin denominator = A2 A5" '[ "$(awk -F"\t" "\$1==\"all\"&&\$2!=\"all animals of the set\"{print \$3}" $O/acquired_bins_tests.tsv)" = 2 ]'
[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

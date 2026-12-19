#!/usr/bin/env bash
# Patch 46d (Anbu, 18 December: the 59 hits of the folder built with patches 45, 46 and 46b): standard library, no
# CSC file. The cells are the ones the steps write on every run - the S14z reasons are read from the rule file itself,
# the other cells are the scripts' own strings, and each of those is first checked to be still in its script, so a
# change of the script's text shows up here and not first on CSC.
#   (a) as the steps write them, the check reports exactly the hits of the five tables (S14af, S14t, S14z, S14aa, S12bm)
#   (b) after the folder copy: no hit, the words of the request in place, every other cell (every number) unchanged
#   (c) a real hit in those columns still fails the check
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/wording_44.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
check() { "$PY" -I "$S" check "$@" > "$W/hits.tsv" 2> /dev/null; }
copy() { "$PY" -I "$S" copy "$1" "$2"; }
col() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}{print $h[c]}' "$1"; }
in_script() { tr -d '"' < "$1" | tr -s ' \n' ' ' | grep -qF -- "$2"; }   # the script's string, quotes and line breaks joined

E=scripts/csc/post/vfdb_effectors_38c.py
C=scripts/csc/post/vfdb_categories_38.py
A=scripts/csc/post/pathogen_per_animal_39.py
RULE=config/csc/post/vfdb_b3_rule.tsv
NOTE="the set's species-to-lens table has no row for this species, so its references take the lens \`unknown\`; the table holds the species the hits of the first manuscript and of this set fell on, and Tables S14k and S14l never look a reference up unless it has a hit"
NOLENS="source species of the database that the set's species-to-lens table (stage3f_virulence_lens/virulence_species_lens.tsv, the one Tables S14k and S14l read) has no row for"
NOHIT="hits whose gene has no reference of a species the lens table holds; Tables S14k and S14l stop on such a hit, so 0 means this patch and those tables cannot disagree on any hit of this run"
SINGLE="hits of the Effector delivery system category whose component is \`single_protein\` and whose virulence factor the rule does NOT name: the adhesins and enzymes Anbu left out on 17 December (Intimin, YadA, LigA, IgA1 protease, LasA, LasB). The secreted toxins among the single proteins are in B3 through their own rows of config/csc/post/vfdb_b3_rule.tsv"
ok "the S14af, S14aa strings are vfdb_effectors_38c.py's" 'in_script $E "the table holds the species the hits of the first manuscript and of this set fell on" &&
  in_script $E "species with no row in " && in_script $E "species-to-lens table (stage3f_virulence_lens/ virulence_species_lens.tsv, the one Tables S14k and S14l read) has no row for" &&
  in_script $E "so 0 means this patch and those tables cannot disagree on any hit of this run" &&
  in_script $E "through their own rows of config/csc/post/vfdb_b3_rule.tsv"'
ok "the S14t strings are vfdb_categories_38.py's" 'in_script $C "total_hits of {s14m_path}" && in_script $C "hits on runs that are not animals of {taxa_by_animal}"'
ok "the S12bm string is pathogen_per_animal_39.py's" 'in_script $A "animal rows of {s12bk} whose value differs from the human columns here"'

# ---- (a) the five tables as the steps write them (paths as on CSC, set ALL) ---------------------------------------------
R=results/public_bats_csc/post/ALL
mkdir -p "$W/raw" "$W/out"
{ printf 'row_type\tspecies\treferences\tshare_of_references_pct\titem\tvalue\texpected\tagrees\tnote\n'
  printf 'species\tLegionella pneumophila\t464\t10.10\tNA\tNA\tNA\tNA\t%s\n' "$NOTE"
  printf 'species\tCoxiella burnetii\t144\t3.14\tNA\tNA\tNA\tNA\t%s\n' "$NOTE"
  printf 'total\t2 species with no row in %s/stage3f_virulence_lens/virulence_species_lens.tsv\t608\t13.24\tNA\tNA\tNA\tNA\tof the 4592 reference sequences of the database; one gene name can appear under several species, so the species rows do not add up to this gene count\n' "$R"
  printf 'check\tNA\tNA\tNA\tspecies_without_a_lens\t2\tNA\tNA\t%s\n' "$NOLENS"
  printf 'check\tNA\tNA\tNA\thits_on_a_gene_with_no_lensed_reference\t0\t0\tyes\t%s\n' "$NOHIT"
} > "$W/raw/Additional_file_14_Table_S14af.tsv"
{ printf 'row_type\tcategory\titem\tvalue\texpected\tagrees\treason\n'
  printf 'check\tNA\thits_vs_s14m\t19779\t19779\tyes\ttotal_hits of %s/relative_14/vfdb_contigs_by_diet.tsv\n' "$R"
  printf 'check\tNA\tanimals_with_a_hit_vs_s14m\t215\t215\tyes\tanimals_with_a_hit of %s/relative_14/vfdb_contigs_by_diet.tsv\n' "$R"
  printf 'check\tNA\tanimals_vs_s14m\t270\t270\tyes\tanimals of %s/relative_14/vfdb_contigs_by_diet.tsv\n' "$R"
  printf 'check\tNA\thits_all_contigs_vs_s14m\t20444\t20444\tyes\ttotal_hits_all_contigs of %s/relative_14/vfdb_contigs_by_diet.tsv, the vfdb_genes column\n' "$R"
  printf 'check\tNA\thits_outside_the_animals\t0\t0\tyes\thits on runs that are not animals of %s/pathogen_contigs_12/by_animal.tsv\n' "$R"
} > "$W/raw/Additional_file_14_Table_S14t.tsv"
{ printf 'row_type\tcategory\tcomponent\tin_b3\tdecided_by\treason\tgenes\thits\n'
  awk -F'\t' '!/^#/ && $1!="category" && NF>=6 {print "rule\t"$1"\t"$2"\t"$4"\t"$5"\t"$6"\t3\t"NR}' $RULE
} > "$W/raw/Additional_file_14_Table_S14z.tsv"
{ printf 'row_type\titem\tvalue\texpected\tagrees\tnote\n'
  printf 'check\tsingle_protein_hits_left_out_of_b3\t1234\tNA\tNA\t%s\n' "$SINGLE"
} > "$W/raw/Additional_file_14_Table_S14aa.tsv"
{ printf 'row_type\thost_group\tcall\tdiet\titem\tvalue\texpected\tagrees\treason\n'
  printf 'check\tNA\tNA\tNA\thuman_per_animal_vs_s12bk\t0\t0\tyes\tanimal rows of %s/human_combined_33/figure/figure_2_data.tsv whose value differs from the human columns here (810 rows compared)\n' "$R"
} > "$W/raw/Additional_file_12_Table_S12bm.tsv"
ok "S14z: the 7 rule rows that name patch 38 are in the rule file" '[ "$(grep -c " in patch 38$" $RULE)" = 7 ]'
# the names (patch 46e) are counted in test_wording_46e.sh, not here
ok "as written: the check fails with 2 + 3 + 1 + 1 S14af, 10 S14t, 7 S14z, 2 S14aa and 2 S12bm hits" 'rc=0; check "$W/raw" || rc=$?
  got=$(awk -F"\t" "tolower(\$4) !~ /^(anbu|resi|claude)\$/ {n=\$1; sub(/.*Table_/, \"\", n); print n}" "$W/hits.tsv" | LC_ALL=C sort | uniq -c | awk "{printf \"%s=%s \", \$2, \$1}")
  [ $rc -ne 0 ] && [ "$got" = "S12bm.tsv=2 S14aa.tsv=2 S14af.tsv=7 S14t.tsv=10 S14z.tsv=7 " ] || { echo "     exit $rc, hits: $got"; false; }'

# ---- (b) the folder copy ------------------------------------------------------------------------------------------------
for f in "$W"/raw/*.tsv; do copy "$f" "$W/out/$(basename "$f")"; done
ok "after the copy: no hit" 'check "$W/out" || { cut -f2- "$W/hits.tsv"; false; }'
O="$W/out/Additional_file_14_Table_S14af.tsv"
ok "S14af note of a species row: the curated species and this set, no first manuscript" '[ "$(col "$O" note | head -1)" = "the set'"'"'s species-to-lens table has no row for this species, so its references take the lens \`unknown\`; the table holds the curated species and the species the hits of this set fell on, and Tables S14k and S14l never look a reference up unless it has a hit" ]'
ok "S14af species of the total row: the table in words" '[ "$(col "$O" species | sed -n 3p)" = "2 species with no row in the species-to-lens table of the set" ]'
ok "S14af check notes: no path, this table" '[ "$(col "$O" note | sed -n 4p)" = "source species of the database that the set'"'"'s species-to-lens table (the one Tables S14k and S14l read) has no row for" ] &&
  col "$O" note | sed -n 5p | grep -qF "so 0 means this table and those tables cannot disagree on any hit of this run"'
ok "S14t reasons: Table S14m and the per-animal screened-contig table" '[ "$(col "$W/out/Additional_file_14_Table_S14t.tsv" reason | tr "\n" "|")" = "total_hits of Table S14m|animals_with_a_hit of Table S14m|animals of Table S14m|total_hits_all_contigs of Table S14m, the vfdb_genes column|hits on runs that are not animals of the per-animal screened-contig table|" ]'
ok "S14z reasons: group A / neither of Table S14u" '[ "$(col "$W/out/Additional_file_14_Table_S14z.tsv" reason | grep -c "of Table S14u$")" = 7 ] &&
  col "$W/out/Additional_file_14_Table_S14z.tsv" reason | grep -qx "Not one of the two categories the rule names, and in group A of Table S14u"'
ok "S14aa note: the rows of the B3 rule (Table S14z)" 'col "$W/out/Additional_file_14_Table_S14aa.tsv" note | grep -q "through their own rows of the B3 rule (Table S14z)$"'
ok "S12bm reason: Table S12bk" '[ "$(col "$W/out/Additional_file_12_Table_S12bm.tsv" reason)" = "animal rows of Table S12bk whose value differs from the human columns here (810 rows compared)" ]'
# decided_by: patch 46e rewords anbu and resi there
ok "headers and every cell outside the reworded columns unchanged (all numbers)" 'for f in "$W"/raw/*.tsv; do b=$(basename "$f")
    h=$(head -1 "$f"); [ "$h" = "$(head -1 "$W/out/$b")" ] || { echo "     header $b"; exit 1; }
    keep=$(echo "$h" | tr "\t" "\n" | grep -nvxE "species|note|reason|decided_by" | cut -d: -f1 | paste -sd,)
    [ "$(cut -f"$keep" "$f" | md5sum)" = "$(cut -f"$keep" "$W/out/$b" | md5sum)" ] || { echo "     cells $b"; exit 1; }
  done'
ok "species names of the species rows unchanged" '[ "$(col "$O" species | head -2 | tr "\n" "|")" = "Legionella pneumophila|Coxiella burnetii|" ]'

# ---- (c) ---------------------------------------------------------------------------------------------------------------
mkdir -p "$W/c"; printf 'item\treason\nx\tsee results/x/y.tsv of patch 38\n' > "$W/c/Additional_file_14_Table_S14t.tsv"
ok "a real hit in a reason column still fails the check" '! check "$W/c"'

echo; [ $fail -eq 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }

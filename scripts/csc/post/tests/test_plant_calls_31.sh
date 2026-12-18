#!/usr/bin/env bash
# Patch 31 step 1 (plant_calls_31.py) on built inputs: standard library, no CSC file, no network and NO DRAWING.
# The built amsH tree has 4 bat members and 3 references; two of the bat members belong to a species the new plant
# list holds, one to a species it does not, and one to a bin the map cannot place. So the new list must leave 2 of
# the 4, which is what the comparison has to say before anything is redrawn.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- the inputs ------------------------------------------------------------------------------------------------------
# Erwinia aphidicola (66791) and Pantoea agglomerans (549) are called for plants; Escherichia coli (562) is not.
{ printf 'species\ttaxid\thost_group\tcall\n'
  printf 'Erwinia aphidicola\t66791\tplant\testablished\n'
  printf 'Pantoea agglomerans\t549\tplant\temerging\n'
  printf 'Gibbsiella quercinecans\t929813\tplant\tno_evidence\n'
  printf 'Escherichia coli\t562\tanimal\testablished\n'; } > $W/s12at.tsv
{ printf 'rank\ttaxid\tncbi_name\tanimals\n'
  printf 'species\t66791\tErwinia aphidicola\t9\n'
  printf 'species\t549\tPantoea agglomerans\t4\n'
  printf 'species\t562\tEscherichia coli\t5\n'; } > $W/s12an.tsv
# the 56-taxon list: holds P. agglomerans and a taxon the new list does not have
{ printf 'label\trank\tncbi_name\n'
  printf 'Pantoea agglomerans\tspecies\tPantoea agglomerans\n'
  printf 'Xylella fastidiosa\tspecies\tXylella fastidiosa\n'; } > $W/plant_list.tsv
{ printf 'bin_id\trun_accession\tgtdb_genus\tgtdb_species\tncbi_name\tncbi_taxid\tgtdb_only\treason_unmatched\n'
  printf 'A1__bin.1\tA1\tErwinia\tErwinia aphidicola\tErwinia aphidicola\t66791\tno\t\n'
  printf 'A2__bin.1\tA2\tPantoea\tPantoea agglomerans\tPantoea agglomerans\t549\tno\t\n'
  printf 'A3__bin.1\tA3\tEscherichia\tEscherichia coli\tEscherichia coli\t562\tno\t\n'
  printf 'A4__bin.1\tA4\tRosenbergiella\tRosenbergiella sp01\t\t\tyes\tthe GTDB-Tk species name reaches no NCBI species taxon number\n'; } > $W/map.tsv
{ printf 'panel\tmarker\ttree_key\tbat_sequences\treference_sequences\tsequences\tanimals\tbins\treference_genomes\ttree_built\tskip_reason\n'
  printf 'plant_pathogen\tamsH\tplant_pathogen__amsH\t4\t3\t7\t4\t4\t3\tyes\t\n'
  printf 'plant_pathogen\tgcd\tplant_pathogen__gcd\t2\t2\t4\t2\t2\t2\tyes\t\n'; } > $W/markers.tsv
{ printf 'panel\tmarker\ttree_key\tlabel\tsample\tbin\tgtdb_name\tidentity\tbitscore\n'
  printf 'plant_pathogen\tamsH\tplant_pathogen__amsH\tbat_A1_ams\tA1\tbin.1\tErwinia aphidicola\t99\t700\n'
  printf 'plant_pathogen\tamsH\tplant_pathogen__amsH\tbat_A2_ams\tA2\tbin.1\tPantoea agglomerans\t98\t690\n'
  printf 'plant_pathogen\tamsH\tplant_pathogen__amsH\tbat_A3_ams\tA3\tbin.1\tEscherichia coli\t85\t500\n'
  printf 'plant_pathogen\tamsH\tplant_pathogen__amsH\tbat_A4_ams\tA4\tbin.1\tRosenbergiella sp01\t84\t480\n'
  printf 'plant_pathogen\tgcd\tplant_pathogen__gcd\tbat_A1_gcd\tA1\tbin.1\tErwinia aphidicola\t97\t600\n'
  printf 'plant_pathogen\tgcd\tplant_pathogen__gcd\tbat_A3_gcd\tA3\tbin.1\tEscherichia coli\t90\t520\n'; } > $W/bat.tsv
{ printf 'panel\tmarker\ttree_key\taccession\torganism\tlabel\n'
  printf 'plant_pathogen\tamsH\tplant_pathogen__amsH\tGCF_1\tErwinia amylovora\tref_amy\n'
  printf 'plant_pathogen\tamsH\tplant_pathogen__amsH\tGCF_2\tErwinia aphidicola\tref_aph\n'
  printf 'plant_pathogen\tamsH\tplant_pathogen__amsH\tGCF_3\tPantoea ananatis\tref_ana\n'
  printf 'plant_pathogen\tgcd\tplant_pathogen__gcd\tGCF_4\tErwinia amylovora\tref_g1\n'
  printf 'plant_pathogen\tgcd\tplant_pathogen__gcd\tGCF_5\tPantoea ananatis\tref_g2\n'; } > $W/refs.tsv

SET='{"figure_markers":["plant_pathogen__amsH"],"expect_bat":4,"expect_ref":3}'
$PY -I $P/plant_calls_31.py $W/map.tsv $W/s12at.tsv $W/s12an.tsv $W/plant_list.tsv $W/markers.tsv $W/bat.tsv \
    $W/refs.tsv "$SET" "$W"/out > "$W"/run.log 2>&1 || { cat "$W"/run.log; exit 1; }
SP=$W/out/plant_species.tsv; MK=$W/out/plant_species_markers.tsv; TM=$W/out/tree_members.tsv
CP=$W/out/tree_member_comparison.tsv; LC=$W/out/plant_list_comparison.tsv

# ---- (a) the new plant list is the plant calls of S12at, read as they stand ------------------------------------------
ok "the list is the established and emerging plant calls, and nothing else" \
  '[ "$(tail -n +2 $SP | wc -l)" = 2 ] && ! grep -q "Gibbsiella" $SP && ! grep -qP "\t562\t" $SP'
OUT=call ok "the call is carried" '[ "$(row $SP taxid=66791)" = established ] && [ "$(row $SP taxid=549)" = emerging ]'
OUT=animals_on_contigs ok "the animals on contigs come from S12an" '[ "$(row $SP taxid=66791)" = 9 ]'
OUT=bins ok "the bins come through the map, by taxon number" \
  '[ "$(row $SP taxid=66791)" = 1 ] && [ "$(OUT=animals_with_a_bin row $SP taxid=549)" = 1 ]'
OUT=on_the_56_taxon_list ok "a species of the old list is marked, one that is not is not" \
  '[ "$(row $SP taxid=549)" = yes ] && [ "$(row $SP taxid=66791)" = no ]'

# ---- (b) the comparison with the 56-taxon list -------------------------------------------------------------------------
OUT=where ok "the comparison says which list holds a taxon" \
  '[ "$(row $LC taxon="Pantoea agglomerans")" = both ] \
   && [ "$(row $LC taxon="Erwinia aphidicola")" = "the new plant list only" ] \
   && [ "$(row $LC taxon="Xylella fastidiosa")" = "the 56-taxon list only" ]'

# ---- (c) which plant species carry which marker -------------------------------------------------------------------------
ok "only the species of the new list are in the marker table" \
  '[ "$(tail -n +2 $MK | wc -l)" = 3 ] && ! grep -q "Escherichia" $MK && ! grep -q "Rosenbergiella" $MK'
OUT=in_a_figure_3_tree ok "the markers of Figure 3 are marked, the others are not" \
  '[ "$(row $MK taxid=66791 marker=amsH)" = yes ] && [ "$(row $MK taxid=66791 marker=gcd)" = no ]'
OUT=bin_id ok "the bin identifier is built the way the map writes it" '[ "$(row $MK taxid=549 marker=amsH)" = A2__bin.1 ]'

# ---- (d) the tree members, and the comparison that must be read before redrawing ---------------------------------------
ok "every member of the amsH tree is a row, bat and reference" \
  '[ "$(awk -F"\t" "NR>1 && \$2==\"bat\"" $TM | wc -l)" = 4 ] \
   && [ "$(awk -F"\t" "NR>1 && \$2==\"reference\"" $TM | wc -l)" = 3 ]'
OUT=kept_by_the_new_plant_list ok "a bat member of a plant-call species is kept" \
  '[ "$(row $TM label=bat_A1_ams)" = yes ] && [ "$(row $TM label=bat_A2_ams)" = yes ]'
OUT=why_not ok "a bat member whose species is on no plant call is dropped, with the reason" \
  '[ "$(row $TM label=bat_A3_ams)" = "its species is on no plant call of Table S12bh" ]'
# patch 34: the table number in that reason is `plant_calls_table`, which the rule reads out of the numbering files
OUT=why_not ok "the reason names whatever number the settings give the plant-call table, not a fixed S12at" \
  '$PY -I $P/plant_calls_31.py $W/map.tsv $W/s12at.tsv $W/s12an.tsv $W/plant_list.tsv $W/markers.tsv $W/bat.tsv \
     $W/refs.tsv "{\"plant_calls_table\":\"S12zz\"}" "$W"/numtbl > "$W"/numtbl.log 2>&1 \
   && [ "$(row $W/numtbl/tree_members.tsv label=bat_A3_ams)" = "its species is on no plant call of Table S12zz" ]'
ok "and the rule takes that number from the numbering file that holds pathogen_calls_animal_plant.tsv" \
  '[ "$(grep -A1 "plant_calls_table" $P/rules/p31_plant_calls.smk | grep -c "pathogen_calls_animal_plant.tsv")" = 1 ]'
OUT=why_not ok "a bat member whose bin the map cannot place is dropped, with its own reason" \
  '[ "$(row $TM label=bat_A4_ams)" = "the bin reaches no NCBI species in the map" ]'
OUT=kept_by_the_new_plant_list ok "a reference member is kept by either rule" '[ "$(row $TM label=ref_amy)" = yes ]'
OUT=under_plant_call_species_only ok "the comparison says the new list leaves 2 of the 4 bat members" \
  '[ "$(row $CP tree_key=plant_pathogen__amsH member=bat)" = 2 ]'
OUT=now ok "and what the tree has now" '[ "$(row $CP tree_key=plant_pathogen__amsH member=bat)" = 4 ]'
OUT=figure3_16_expects ok "and what figure3_16.py asserts today" \
  '[ "$(row $CP tree_key=plant_pathogen__amsH member=bat)" = 4 ] \
   && [ "$(row $CP tree_key=plant_pathogen__amsH member=reference)" = 3 ]'
OUT=changes_under_the_chosen_rule ok "and that the bat count changes while the reference count does not" \
  '[ "$(row $CP tree_key=plant_pathogen__amsH member=bat)" = yes ] \
   && [ "$(row $CP tree_key=plant_pathogen__amsH member=reference)" = no ]'

# ---- (e) the step draws nothing and leaves the member tables for step 2 --------------------------------------------------
ok "no figure file is written by step 1" '! ls "$W"/out | grep -qE "\.(png|pdf|svg)$"'
ok "the run says so" 'grep -q "NOTHING WAS DRAWN" "$W"/run.log'
ok "the filtered bat table keeps only the members the rule keeps, with the same columns" \
  '[ "$(head -1 $W/out/bat_hits_plant.tsv)" = "$(head -1 $W/bat.tsv)" ] \
   && [ "$(awk -F"\t" "NR>1 && \$3==\"plant_pathogen__amsH\"" $W/out/bat_hits_plant.tsv | wc -l)" = 2 ] \
   && grep -q bat_A1_ams $W/out/bat_hits_plant.tsv && ! grep -q bat_A3_ams $W/out/bat_hits_plant.tsv'
ok "a marker that is not a Figure 3 tree is not filtered" \
  '[ "$(awk -F"\t" "NR>1 && \$3==\"plant_pathogen__gcd\"" $W/out/bat_hits_plant.tsv | wc -l)" = 2 ]'
ok "the reference table is passed through unchanged" \
  '[ "$(tail -n +2 $W/out/reference_copies_plant.tsv | wc -l)" = "$(tail -n +2 $W/refs.tsv | wc -l)" ]'
ok "under the all_bat_bins rule nothing is filtered out" \
  '$PY -I $P/plant_calls_31.py $W/map.tsv $W/s12at.tsv $W/s12an.tsv $W/plant_list.tsv $W/markers.tsv $W/bat.tsv \
     $W/refs.tsv "{\"figure_markers\":[\"plant_pathogen__amsH\"],\"member_rule\":\"all_bat_bins\"}" "$W"/all \
     > "$W"/all.log 2>&1 \
   && [ "$(tail -n +2 $W/all/bat_hits_plant.tsv | wc -l)" = 6 ] \
   && [ "$(OUT=changes_under_the_chosen_rule row $W/all/tree_member_comparison.tsv tree_key=plant_pathogen__amsH member=bat)" = no ]'

# ---- (f) every column the step reads must be in its table: a missing one stops it, it is never read as empty -------------
dropcol() { awk -F'\t' -v OFS='\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i}
  {o=""; n=0; for(i=1;i<=NF;i++) if(i!=k) o=o (n++ ? OFS : "") $i; print o}' "$1" > "$3"; }
declare -A F=([map]=$W/map.tsv [s12at]=$W/s12at.tsv [s12an]=$W/s12an.tsv [plant_list]=$W/plant_list.tsv \
              [markers]=$W/markers.tsv [bat_hits]=$W/bat.tsv [reference_copies]=$W/refs.tsv)
for spec in map:bin_id map:ncbi_taxid map:run_accession s12at:species s12at:taxid s12at:host_group s12at:call \
            s12an:rank s12an:taxid s12an:animals plant_list:ncbi_name markers:tree_key bat_hits:tree_key \
            bat_hits:marker bat_hits:panel bat_hits:label bat_hits:gtdb_name bat_hits:identity bat_hits:bitscore \
            reference_copies:tree_key reference_copies:label reference_copies:organism reference_copies:accession; do
  slot=${spec%%:*}; c=${spec#*:}; d=drop_${slot}_$c
  dropcol "${F[$slot]}" "$c" "$W"/$d.tsv
  G=(); for k in map s12at s12an plant_list markers bat_hits reference_copies; do
    if [ $k = $slot ]; then G+=("$W"/$d.tsv); else G+=("${F[$k]}"); fi; done
  ok "$slot without $c stops the step and names the column" \
    '! $PY -I $P/plant_calls_31.py "${G[@]}" "$SET" "$W"/$d > "$W"/$d.log 2>&1 \
     && grep -q "($slot) has no column \[.$c.\]" "$W"/$d.log && [ ! -e "$W"/$d ]'
done
ok "bat hits with neither bin_id nor sample stop the step (no bat member could reach its bin)" \
  'dropcol $W/bat.tsv sample "$W"/bat_nosample.tsv
   ! $PY -I $P/plant_calls_31.py $W/map.tsv $W/s12at.tsv $W/s12an.tsv $W/plant_list.tsv $W/markers.tsv \
     "$W"/bat_nosample.tsv $W/refs.tsv "$SET" "$W"/nosample > "$W"/nosample.log 2>&1 \
   && grep -q "has neither bin_id nor both sample and bin" "$W"/nosample.log'
ok "bat hits that carry bin_id instead of sample and bin are accepted and give the same members" \
  'awk -F"\t" -v OFS="\t" "NR==1{print \$0, \"bin_id\"; next}{print \$0, \$5 \"__\" \$6}" $W/bat.tsv \
     | cut -f1-4,7- > "$W"/bat_binid.tsv
   $PY -I $P/plant_calls_31.py $W/map.tsv $W/s12at.tsv $W/s12an.tsv $W/plant_list.tsv $W/markers.tsv \
     "$W"/bat_binid.tsv $W/refs.tsv "$SET" "$W"/binid > "$W"/binid.log 2>&1 \
   && cmp -s <(cut -f1-4,6- "$W"/binid/tree_members.tsv) <(cut -f1-4,6- $TM)'

# ---- (g) the step stops rather than guessing -----------------------------------------------------------------------------
ok "an unknown tree_key stops the step" \
  '! $PY -I $P/plant_calls_31.py $W/map.tsv $W/s12at.tsv $W/s12an.tsv $W/plant_list.tsv $W/markers.tsv $W/bat.tsv \
     $W/refs.tsv "{\"figure_markers\":[\"plant_pathogen__nope\"]}" "$W"/bad > "$W"/bad.log 2>&1 \
   && grep -q "has no row for the tree_key" "$W"/bad.log'
ok "an unknown member_rule stops the step" \
  '! $PY -I $P/plant_calls_31.py $W/map.tsv $W/s12at.tsv $W/s12an.tsv $W/plant_list.tsv $W/markers.tsv $W/bat.tsv \
     $W/refs.tsv "{\"figure_markers\":[\"plant_pathogen__amsH\"],\"member_rule\":\"whatever\"}" "$W"/bad2 \
     > "$W"/bad2.log 2>&1 && grep -q "is none of" "$W"/bad2.log'
ok "a classification with no plant call stops the step" \
  'printf "species\ttaxid\thost_group\tcall\nX y\t1\tanimal\testablished\n" > "$W"/nocall.tsv
   ! $PY -I $P/plant_calls_31.py $W/map.tsv "$W"/nocall.tsv $W/s12an.tsv $W/plant_list.tsv $W/markers.tsv \
     $W/bat.tsv $W/refs.tsv "$SET" "$W"/bad3 > "$W"/bad3.log 2>&1 \
   && grep -q "names no plant species called" "$W"/bad3.log'

# ---- (h) the numbering, and that the old tables keep theirs ---------------------------------------------------------------
ok "S12bb-S12bd are numbered once each" \
  '[ "$(grep -vc "^#" config/csc/post/paper_numbering_patch31.tsv)" = 4 ] \
   && for n in S12bb S12bc S12bd; do \
        [ "$(grep -v "^#" config/csc/post/paper_numbering*.tsv | grep -cP "^[^:]+:$n\t")" = 1 ] || exit 1; done'
ok "Table S12u keeps its number and the 56-taxon list is still in the repository" \
  'grep -qP "^S12u\t" config/csc/post/paper_numbering_patch16.tsv \
   && [ -s config/csc/post/plant_list_patch16.tsv ]'
ok "the redraw target is gated on a file that has to be written by hand" \
  'grep -q "APPROVED_REDRAW" scripts/csc/post/rules/p31_plant_calls.smk \
   && grep -q "post_figure3_panelb_31" scripts/csc/post/rules/p31_plant_calls.smk'
ok "the redraw points figure3_16.py at the filtered tables and does not change the script" \
  'grep -q "\"bat_hits\": input.bat" scripts/csc/post/rules/p31_plant_calls.smk \
   && [ -z "$(git diff --name-only HEAD -- scripts/csc/post/figure3_16.py)" ]'
ok "the redraw writes into its own folder, not over figures_16" \
  '! grep -q "P16B_FIG}/figure_3" scripts/csc/post/rules/p31_plant_calls.smk \
   && grep -q "P31_FIG" scripts/csc/post/rules/p31_plant_calls.smk'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

#!/usr/bin/env bash
# Patch 30 (bin_groups_30.py) on built inputs: standard library, no CSC file and no network. The bins, the map, the
# two screen tables, the skani pairs and the sample sheet are all built here, so the strain clusters the step finds
# are known in advance and can be asserted exactly.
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

# ---- the built bins ------------------------------------------------------------------------------------------------
# E. coli (562): A1, A2 (study P1) and A3 (study P2) -> one cluster of 3 animals and 2 studies at both thresholds
# C. perfringens (1502): A1 and A4, 98.5 % apart -> a cluster at no threshold
# P. coronafaciens (264462): A2 and A3 at 99.5 % -> a cluster at 99 only
# Rosenbergiella sp012345678: in the bin set but gtdb_only, so it is unmapped and in no group
L=$W/lens_by_bin.tsv; M=$W/map.tsv; S4=$W/s4.tsv
{ printf 'bin_id\trun_accession\tsample_id\tstudy\tdiet\tgtdb_genus\tgtdb_species\tvfdb_hits_bacteria_only\thuman_diagnostic_hits_bacteria_only\tanimal_diagnostic_hits_bacteria_only\tvictors_hits_bacteria_only\tecoli_vf_hits_bacteria_only\tbacterial_human_diagnostic_hits_bacteria_only\tbacterial_animal_diagnostic_hits_bacteria_only\n'
  printf 'A1__bin.1\tA1\ts1\tP1\tplant\tEscherichia\tEscherichia coli\t40\t4\t2\t1\t3\t4\t2\n'
  printf 'A2__bin.1\tA2\ts2\tP1\tplant\tEscherichia\tEscherichia coli\t60\t6\t3\t1\t3\t6\t3\n'
  printf 'A3__bin.1\tA3\ts3\tP2\tinsect\tEscherichia\tEscherichia coli\t20\t2\t1\t1\t3\t2\t1\n'
  printf 'A1__bin.2\tA1\ts1\tP1\tplant\tClostridium\tClostridium perfringens\t10\t1\t5\t0\t0\t1\t5\n'
  printf 'A4__bin.1\tA4\ts4\tP2\tmeat\tClostridium\tClostridium perfringens\t5\t0\t2\t0\t0\t0\t2\n'
  printf 'A2__bin.2\tA2\ts2\tP1\tplant\tPseudomonas_E\tPseudomonas_E coronafaciens\t3\t0\t0\t0\t0\t0\t0\n'
  printf 'A3__bin.2\tA3\ts3\tP2\tinsect\tPseudomonas_E\tPseudomonas_E coronafaciens\t2\t0\t0\t0\t0\t0\t0\n'
  printf 'A4__bin.2\tA4\ts4\tP2\tmeat\tRosenbergiella\tRosenbergiella sp012345678\t1\t0\t0\t0\t0\t0\t0\n'; } > $L
{ printf 'bin_id\trun_accession\tgtdb_genus\tgtdb_species\tncbi_name\tncbi_taxid\tgtdb_only\treason_unmatched\n'
  printf 'A1__bin.1\tA1\tEscherichia\tEscherichia coli\tEscherichia coli\t562\tno\t\n'
  printf 'A2__bin.1\tA2\tEscherichia\tEscherichia coli\tEscherichia coli\t562\tno\t\n'
  printf 'A3__bin.1\tA3\tEscherichia\tEscherichia coli\tEscherichia coli\t562\tno\t\n'
  printf 'A1__bin.2\tA1\tClostridium\tClostridium perfringens\tClostridium perfringens\t1502\tno\t\n'
  printf 'A4__bin.1\tA4\tClostridium\tClostridium perfringens\tClostridium perfringens\t1502\tno\t\n'
  printf 'A2__bin.2\tA2\tPseudomonas_E\tPseudomonas_E coronafaciens\tPseudomonas coronafaciens\t264462\tno\t\n'
  printf 'A3__bin.2\tA3\tPseudomonas_E\tPseudomonas_E coronafaciens\tPseudomonas coronafaciens\t264462\tno\t\n'
  printf 'A4__bin.2\tA4\tRosenbergiella\tRosenbergiella sp012345678\t\t\tyes\tthe GTDB-Tk species name reaches no NCBI species taxon number\n'; } > $M
{ printf 'bin_id\tsize_bp\n'
  for b in A1__bin.1 A2__bin.1 A3__bin.1 A1__bin.2 A4__bin.1 A2__bin.2 A3__bin.2 A4__bin.2; do
    printf '%s\t2000000\n' "$b"; done; } > $S4
{ printf 'sample\trun_accession\tstudy\tcountry\tspecies\tdiet\n'
  printf 'A1\tA1\tP1\tFinland\tMyotis\tplant\nA2\tA2\tP1\tFinland\tMyotis\tplant\n'
  printf 'A3\tA3\tP2\tSpain\tPipistrellus\tinsect\nA4\tA4\tP2\tSpain\tPipistrellus\tmeat\n'; } > $W/samples.tsv
# skani: the Ref_file / Query_file paths the step parses the bin identifier out of
sk() { printf '/x/runs/%s/refined_bins/bin.%s.fa\t/x/runs/%s/refined_bins/bin.%s.fa\t%s\t%s\t%s\n' "$@"; }
{ printf 'Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n'
  sk A1 1 A2 1 99.95 95 94
  sk A2 1 A3 1 99.92 93 92
  sk A1 2 A4 1 98.50 90 90
  sk A2 2 A3 2 99.50 88 87; } > $W/skani.tsv
# the two group tables of patch 33 (patch 34: the human group is the combined list, S12bf, not the Bartlett list)
# S12bf: E. coli counted established (both), C. perfringens counted emerging (the list alone), B. cereus counted
# established by the SCREEN ALONE (not on the Bartlett list, so it was in no human group before patch 34; it has no
# bin here), P. coronafaciens listed but not_counted, so it is in no human group.
{ printf 'taxid\tncbi_name\tlist_status\tscreen_call\tcombined_call\thow_found\n'
  printf '562\tEscherichia coli\testablished\testablished\testablished\tboth\n'
  printf '1502\tClostridium perfringens\tputative\tneeds_check\temerging\tlist\n'
  printf '1396\tBacillus cereus\tnot_listed\testablished\testablished\tscreen\n'
  printf '264462\tPseudomonas coronafaciens\tputative\tbeneficial_or_commensal\tnot_counted\tnone\n'; } > $W/s12bf.tsv
{ printf 'species\ttaxid\thost_group\tcall\n'
  printf 'Clostridium perfringens\t1502\tanimal\testablished\n'
  printf 'Pseudomonas coronafaciens\t264462\tplant\temerging\n'
  printf 'Escherichia coli\t562\tplant\tno_evidence\n'; } > $W/s12bh.tsv

$PY -I $P/bin_groups_30.py $M $L $S4 $W/s12bf.tsv $W/s12bh.tsv $W/skani.tsv $W/samples.tsv '{}' "$W"/out \
    > "$W"/run.log 2>&1 || { cat "$W"/run.log; exit 1; }
SB=$W/out/species_bins.tsv; CL=$W/out/strain_clusters.tsv; PR=$W/out/strain_pairs.tsv
VR=$W/out/virulence_by_species.tsv; GS=$W/out/group_summary.tsv; UN=$W/out/bins_unmapped.tsv

# ---- (a) the three groups come from the two tables as they stand ----------------------------------------------------
ok "the human group is the counted species of the combined list (S12bf), one human group and no second one" \
  '[ "$(awk -F"\t" "NR>1 && \$1==\"human\"" $SB | wc -l)" = 3 ]'
OUT=call ok "the human call is the combined call, established or emerging, not the Bartlett status" \
  '[ "$(row $SB group=human taxid=1502)" = emerging ] && [ "$(row $SB group=human taxid=562)" = established ] \
   && ! awk -F"\t" "NR>1 && \$1==\"human\" && \$2==\"putative\"" $SB | grep -q .'
ok "a species the screen alone supports is in the human group (it was in no group before patch 34)" \
  '[ "$(OUT=has_bin row $SB group=human taxid=1396)" = no ] && [ "$(OUT=species row $SB group=human taxid=1396)" = "Bacillus cereus" ]'
ok "a species of the combined list that is not_counted is in no human group" \
  '! awk -F"\t" "NR>1 && \$1==\"human\" && \$4==\"264462\"" $SB | grep -q .'
ok "the animal and plant groups are the established and emerging rows of S12bh" \
  '[ "$(awk -F"\t" "NR>1 && \$1==\"animal\"" $SB | wc -l)" = 1 ] \
   && [ "$(awk -F"\t" "NR>1 && \$1==\"plant\"" $SB | wc -l)" = 1 ]'
ok "a row of S12bh that is neither established nor emerging is in no group" \
  '! awk -F"\t" "NR>1 && \$1==\"plant\" && \$4==\"562\"" $SB | grep -q .'

# ---- (b) bins, animals and the join through the map ------------------------------------------------------------------
OUT=bins ok "a species counts its bins through the map" '[ "$(row $SB group=human taxid=562)" = 3 ]'
OUT=animals ok "and its animals" '[ "$(row $SB group=human taxid=562)" = 3 ]'
OUT=bins_in_at_least_two_animals ok "bins in at least two animals is flagged" \
  '[ "$(row $SB group=human taxid=562)" = yes ] && [ "$(row $SB group=plant taxid=264462)" = yes ]'
OUT=studies ok "the studies come from the sample sheet" '[ "$(row $SB group=human taxid=562)" = 2 ]'
ok "a bin the map cannot place is not counted and is listed with its reason" \
  '[ "$(tail -n +2 $UN | wc -l)" = 1 ] \
   && [ "$(OUT=reason_unmatched row $UN bin_id=A4__bin.2)" = "the GTDB-Tk species name reaches no NCBI species taxon number" ] \
   && grep -q "placed on an NCBI species: 7" "$W"/run.log'
ok "a species of a group with no bin is still a row, marked has_bin no" \
  'printf "species\ttaxid\thost_group\tcall\nNowhere species\t999999\tplant\testablished\n" >> $W/s12bh.tsv
   $PY -I $P/bin_groups_30.py $M $L $S4 $W/s12bf.tsv $W/s12bh.tsv $W/skani.tsv $W/samples.tsv "{}" "$W"/nb \
     > "$W"/nb.log 2>&1 \
   && [ "$(OUT=has_bin row $W/nb/species_bins.tsv group=plant taxid=999999)" = no ] \
   && [ "$(OUT=bins row $W/nb/species_bins.tsv group=plant taxid=999999)" = 0 ]'

# ---- (c) the strain clusters are the method of S12r-S12t on the NCBI species -----------------------------------------
OUT=animals ok "E. coli makes one cluster of three animals at both thresholds" \
  '[ "$(row $CL group=human taxid=562 ani_threshold=99.9)" = 3 ] \
   && [ "$(row $CL group=human taxid=562 ani_threshold=99.0)" = 3 ]'
OUT=studies ok "that cluster spans two studies and names them" \
  '[ "$(row $CL group=human taxid=562 ani_threshold=99.9)" = 2 ] \
   && [ "$(OUT=study_ids row $CL group=human taxid=562 ani_threshold=99.9)" = "P1;P2" ]'
OUT=best_between_study_ani ok "the best between-study ANI inside the cluster is reported" \
  '[ "$(row $CL group=human taxid=562 ani_threshold=99.9)" = 99.92 ]'
OUT=countries ok "countries and bat species come from the sample sheet" \
  '[ "$(row $CL group=human taxid=562 ani_threshold=99.9)" = "Finland;Spain" ]'
ok "a pair below both thresholds makes no cluster (C. perfringens at 98.5 %)" \
  '! awk -F"\t" "NR>1 && \$5==\"1502\"" $CL | grep -q .'
ok "a pair at 99.5 % makes a cluster at 99 only" \
  '[ "$(awk -F"\t" "NR>1 && \$5==\"264462\" && \$3==\"99.0\"" $CL | wc -l)" = 1 ] \
   && [ "$(awk -F"\t" "NR>1 && \$5==\"264462\" && \$3==\"99.9\"" $CL | wc -l)" = 0 ]'
OUT=clusters_ani_99.0 ok "the species row carries its cluster counts" \
  '[ "$(row $SB group=plant taxid=264462)" = 1 ] \
   && [ "$(OUT=clusters_ani_99.9 row $SB group=plant taxid=264462)" = 0 ]'
OUT=ani ok "the between-study pairs are the ones at the lower threshold, and only those across studies" \
  '[ "$(row $PR group=human taxid=562 bin_a=A2__bin.1)" = 99.92 ] \
   && [ "$(tail -n +2 $PR | wc -l)" = 2 ] \
   && ! grep -qP "\tA1__bin.1\tA2__bin.1\t" $PR'
ok "two bins of the same animal never make a cluster" \
  '! grep -qP "\tA1;A1\t" $CL'

# ---- (d) the virulence numbers ----------------------------------------------------------------------------------------
OUT=hits ok "the hits are summed over a species' bins" \
  '[ "$(row $VR group=human taxid=562 measure=vfdb_hits)" = 120 ]'
OUT=hits_per_mb ok "and divided by the megabases of those bins (3 bins x 2 Mb = 6 Mb)" \
  '[ "$(row $VR group=human taxid=562 measure=vfdb_hits)" = 20 ]'
OUT=source_column ok "the bacteria-only layer is used when the per-bin table has it" \
  '[ "$(row $VR group=human taxid=562 measure=vfdb_hits)" = vfdb_hits_bacteria_only ] \
   && grep -q "the bacteria_only layer" "$W"/run.log'
OUT=hits ok "every lens measure gets a row" \
  '[ "$(awk -F"\t" "NR>1 && \$4==\"562\" && \$1==\"human\"" $VR | wc -l)" = 7 ]'
ok "a species with no bin has no virulence row" '! awk -F"\t" "NR>1 && \$4==\"999999\"" $W/nb/virulence_by_species.tsv | grep -q .'

# ---- (e) the summary the text quotes ----------------------------------------------------------------------------------
OUT=species_with_a_bin ok "the summary counts the species with a bin per group" \
  '[ "$(row $GS group=human call=all)" = 2 ] && [ "$(row $GS group=plant call=all)" = 1 ]'
OUT=species_with_bins_in_two_animals ok "and those with bins in at least two animals" \
  '[ "$(row $GS group=human call=all)" = 2 ]'
OUT=clusters_ani_99.9 ok "and the clusters per threshold" \
  '[ "$(row $GS group=human call=all)" = 1 ] && [ "$(OUT=clusters_ani_99.0 row $GS group=human call=all)" = 1 ]'
OUT=between_study_pairs ok "and the between-study pairs (the A1-A2 pair is one study, so it is not one)" \
  '[ "$(row $GS group=human call=all)" = 1 ] && [ "$(row $GS group=plant call=all)" = 1 ]'
ok "the summary has a row per call and an all row" \
  '[ "$(awk -F"\t" "NR>1 && \$1==\"human\"" $GS | wc -l)" = 3 ]'
OUT=species ok "and the human all row counts every counted species of the combined list, with or without a bin" \
  '[ "$(row $GS group=human call=all)" = 3 ] && [ "$(row $GS group=human call=established)" = 2 ] \
   && [ "$(row $GS group=human call=emerging)" = 1 ]'

# ---- (f) every column the step reads must be in its table: a missing one stops it, it is never read as empty -----------
dropcol() { awk -F'\t' -v OFS='\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i}
  {o=""; n=0; for(i=1;i<=NF;i++) if(i!=k) o=o (n++ ? OFS : "") $i; print o}' "$1" > "$3"; }
cp $L "$W"/lens_ok.tsv
declare -A F=([map]=$M [lens]=$L [s4]=$S4 [s12bf]=$W/s12bf.tsv [s12bh]=$W/s12bh.tsv [skani]=$W/skani.tsv \
              [samples]=$W/samples.tsv)
for spec in map:bin_id map:ncbi_taxid map:ncbi_name map:gtdb_genus map:gtdb_species map:gtdb_only map:reason_unmatched \
            lens:bin_id lens:run_accession s4:bin_id s12bf:taxid s12bf:ncbi_name s12bf:combined_call \
            s12bh:species s12bh:taxid s12bh:host_group s12bh:call skani:Ref_file skani:Query_file skani:ANI \
            skani:Align_fraction_ref skani:Align_fraction_query samples:sample samples:study samples:country \
            samples:species; do
  slot=${spec%%:*}; c=${spec#*:}; d=drop_${slot}_$c
  dropcol "${F[$slot]}" "$c" "$W"/$d.tsv
  G=(); for k in map lens s4 s12bf s12bh skani samples; do
    if [ $k = $slot ]; then G+=("$W"/$d.tsv); else G+=("${F[$k]}"); fi; done
  ok "$slot without $c stops the step and names the column" \
    '! $PY -I $P/bin_groups_30.py "${G[@]}" "{}" "$W"/$d > "$W"/$d.log 2>&1 \
     && grep -q "($slot) has no column \[.$c.\]" "$W"/$d.log && [ ! -e "$W"/$d ]'
done
ok "skani rows whose paths hold no bin identifier stop the step instead of giving no clusters" \
  'sed "s#/refined_bins/#/other/#g" $W/skani.tsv > "$W"/skani_bad.tsv
   ! $PY -I $P/bin_groups_30.py $M $L $S4 $W/s12bf.tsv $W/s12bh.tsv "$W"/skani_bad.tsv $W/samples.tsv "{}" \
     "$W"/badsk > "$W"/badsk.log 2>&1 && grep -q "none of the 4 rows" "$W"/badsk.log'

# ---- (g) the step stops rather than guessing ---------------------------------------------------------------------------
ok "an analysed bin with no map row stops the step" \
  'printf "A9__bin.1\tA9\ts9\tP2\tmeat\tX\tX y\t0\t0\t0\t0\t0\t0\t0\n" >> $L
   ! $PY -I $P/bin_groups_30.py $M $L $S4 $W/s12bf.tsv $W/s12bh.tsv $W/skani.tsv $W/samples.tsv "{}" "$W"/bad \
     > "$W"/bad.log 2>&1 && grep -q "have no row in" "$W"/bad.log'
ok "a size table with no size column stops the step instead of writing NA everywhere" \
  'printf "bin_id\tsomething\nA1__bin.1\t1\n" > "$W"/bads4.tsv
   ! $PY -I $P/bin_groups_30.py $M "$W"/lens_ok.tsv "$W"/bads4.tsv $W/s12bf.tsv $W/s12bh.tsv $W/skani.tsv \
     $W/samples.tsv "{}" "$W"/bad2 > "$W"/bad2.log 2>&1 && grep -q "none of the size columns" "$W"/bad2.log'

# ---- (h) the numbering -------------------------------------------------------------------------------------------------
ok "S12ax-S12ba are numbered once each and in no other numbering file" \
  '[ "$(grep -vc "^#" config/csc/post/paper_numbering_patch30.tsv)" = 5 ] \
   && for n in S12ax S12ay S12az S12ba; do \
        [ "$(grep -v "^#" config/csc/post/paper_numbering*.tsv | grep -cP "^[^:]+:$n\t")" = 1 ] || exit 1; done'
ok "the tables it replaces keep their numbers" \
  'for n in S12a S12q S12r S12s S12t S12ag S14k S14l; do \
     grep -qP "^$n\t" config/csc/post/paper_numbering*.tsv || exit 1; done'

ok "S12ax-S12ba carry no p value, so S18h has no row for them (and none is added)" \
  '! grep -qP "^(S12ax|S12ay|S12az|S12ba)\t" config/csc/post/statistical_tests_16.tsv \
   && ! head -1 $SB | grep -qE "p_asymptotic|q_bh" && ! head -1 $CL | grep -qE "p_asymptotic|q_bh" \
   && ! head -1 $PR | grep -qE "p_asymptotic|q_bh" && ! head -1 $VR | grep -qE "p_asymptotic|q_bh"'

# ---- (i) patch 34: one human group, and no step outside patch 33 reads a table patch 33 replaced ----------------------
R30=$P/rules/p30_bin_groups.smk; R31=$P/rules/p31_plant_calls.smk; R33=$P/rules/p33_human_combined.smk
R32=$P/rules/p32_figure2.smk
ok "the rule feeds the step the combined list and S12bh, and no longer S12ao or patch 27's pathogen_calls" \
  'grep -q "s12bf=f\"{P30_P33}/human_pathogens_combined.tsv\"" $R30 \
   && grep -q "s12bh=f\"{P30_P33}/pathogen_calls_animal_plant.tsv\"" $R30 \
   && ! grep -q "pathogen_species_diet.tsv" $R30 && ! grep -q "{P27}/pathogen_calls.tsv" $R30'
ok "p30 and p31 name the same patch 33 folder the patch 33 rule file does (they are included before it)" \
  '[ "$(grep -hoP "P3[01]_P33 = f\"\{O\}/\K[a-z_0-9]+" $R30 $R31 | sort -u)" = "$(grep -oP "^P33 = f\"\{O\}/\K[a-z_0-9]+" $R33)" ]'
# Patch 34: no step outside patches 26, 27, 32 and 33 reads a table patch 33 replaced (patch 29 read S12at until the
# second cut of patch 34, and now reads S12bf and S12bh). A NEW reader of a replaced table fails this check.
ok "no step outside patches 26, 27, 32 and 33 reads a table patch 33 replaced" \
  '[ -z "$(for f in $P/rules/*.smk; do case $(basename $f) in p26_*|p27_*|p32_*|p33_*) continue;; esac
        grep -lP "\{P2[67]\}/(pathogen_species_diet|pathogen_per_animal_tests|pathogen_calls|pathogen_calls_species_diet|pathogen_calls_per_animal)\.tsv|\{P32\}/figure_2_data\.tsv" $f
      done)" ]'
ok "patches 30, 31, 32 and 33 pass their settings to the shell quoted by snakemake, never inside single quotes" \
  'for f in $R30 $R31 $R32 $R33; do grep -q "{params.settings:q}" $f || exit 1
     grep -q "'"'"'{params.settings}'"'"'" $f && exit 1; done; true'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

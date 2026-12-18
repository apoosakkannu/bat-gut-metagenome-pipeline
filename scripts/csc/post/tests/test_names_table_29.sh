#!/usr/bin/env bash
# Patch 29 (names_table_29.py) on a built names.dmp / nodes.dmp, a built bin table and built lists: standard library,
# no CSC file and no network. The cases are the ones the request names - a GTDB split genus (Pseudomonas_E), a
# reviewed conversion that wins over the name lookup (Sarcina perfringens -> Clostridium perfringens), an old name
# that only the second pass reaches, and a placeholder name that reaches nothing and must be marked gtdb_only.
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

# ---- the built taxonomy ------------------------------------------------------------------------------------------------
# Pseudomonadota > Pseudomonas > P. coronafaciens (GTDB calls the genus Pseudomonas_E)
#                > Escherichia > E. coli, Shigella > S. boydii (GTDB calls it Escherichia boydii)
# Bacillota > Clostridium > C. perfringens (GTDB calls it Sarcina perfringens; the conversion table says so)
#           > Streptococcus > S. pneumoniae, in names.dmp ONLY with its author and year (the second pass)
# Rosenbergiella has a genus name and no species: the placeholder case.
cat > "$W"/names.dmp <<'EOF'
2	|	Bacteria	|		|	scientific name	|
1224	|	Pseudomonadota	|		|	scientific name	|
286	|	Pseudomonas	|		|	scientific name	|
264462	|	Pseudomonas coronafaciens	|		|	scientific name	|
561	|	Escherichia	|		|	scientific name	|
562	|	Escherichia coli	|		|	scientific name	|
620	|	Shigella	|		|	scientific name	|
621	|	Shigella boydii	|		|	scientific name	|
1239	|	Bacillota	|		|	scientific name	|
1485	|	Clostridium	|		|	scientific name	|
1502	|	Clostridium perfringens	|		|	scientific name	|
1301	|	Streptococcus	|		|	scientific name	|
1313	|	Streptococcus pneumoniae (Klein 1884) Chester 1901 (Approved Lists 1980)	|		|	authority	|
1333996	|	Rosenbergiella	|		|	scientific name	|
EOF
cat > "$W"/nodes.dmp <<'EOF'
1	|	1	|	no rank	|
2	|	1	|	superkingdom	|
1224	|	2	|	phylum	|
286	|	1224	|	genus	|
264462	|	286	|	species	|
561	|	1224	|	genus	|
562	|	561	|	species	|
620	|	1224	|	genus	|
621	|	620	|	species	|
1239	|	2	|	phylum	|
1485	|	1239	|	genus	|
1502	|	1485	|	species	|
1301	|	1239	|	genus	|
1313	|	1301	|	species	|
1333996	|	1224	|	genus	|
EOF

# ---- the inputs ---------------------------------------------------------------------------------------------------------
# The bin table is built on the REAL header of paper_11/work/lens_by_bin.tsv (paper_tables_11.py lens), copied as it is
# written: it has gtdb_genus and gtdb_species and NO has_gtdb_species. lens_rows OUT 'col=value|col=value' ... writes
# that header and one row per spec, every other column empty; a column name that is not in the header stops the test.
cat > "$W"/lens_header.tsv <<'EOF'
bin_id	run_accession	sample_id	study	species	diet_sheet	diet	bin	quality	gtdb_genus	gtdb_species	kraken2_majority_genus	sample_id_bacteria_only	host_group	host_group_bacteria_only	kraken2_majority_genus_bacteria_only	checkm2_completeness	checkm2_completeness_bacteria_only	checkm2_contamination	checkm2_contamination_bacteria_only	quality_bacteria_only	contigs	contigs_bacteria_only	size_bp	size_bp_bacteria_only	phibase_hits	phibase_hits_bacteria_only	phibase_diagnostic_hits	phibase_diagnostic_hits_bacteria_only	phibase_commensal_diagnostic_hits	phibase_commensal_diagnostic_hits_bacteria_only	human_hits	human_hits_bacteria_only	animal_hits	animal_hits_bacteria_only	plant_hits	plant_hits_bacteria_only	shared_hits	shared_hits_bacteria_only	generic_hits	generic_hits_bacteria_only	human_diagnostic_hits	human_diagnostic_hits_bacteria_only	animal_diagnostic_hits	animal_diagnostic_hits_bacteria_only	plant_diagnostic_hits	plant_diagnostic_hits_bacteria_only	shared_diagnostic_hits	shared_diagnostic_hits_bacteria_only	generic_diagnostic_hits	generic_diagnostic_hits_bacteria_only	human_commensal_diagnostic_hits	human_commensal_diagnostic_hits_bacteria_only	animal_commensal_diagnostic_hits	animal_commensal_diagnostic_hits_bacteria_only	plant_commensal_diagnostic_hits	plant_commensal_diagnostic_hits_bacteria_only	shared_commensal_diagnostic_hits	shared_commensal_diagnostic_hits_bacteria_only	generic_commensal_diagnostic_hits	generic_commensal_diagnostic_hits_bacteria_only	phibase_bacterial_hits	phibase_bacterial_hits_bacteria_only	phibase_bacterial_diagnostic_hits	phibase_bacterial_diagnostic_hits_bacteria_only	phibase_bacterial_commensal_diagnostic_hits	phibase_bacterial_commensal_diagnostic_hits_bacteria_only	bacterial_human_hits	bacterial_human_hits_bacteria_only	bacterial_animal_hits	bacterial_animal_hits_bacteria_only	bacterial_plant_hits	bacterial_plant_hits_bacteria_only	bacterial_shared_hits	bacterial_shared_hits_bacteria_only	bacterial_generic_hits	bacterial_generic_hits_bacteria_only	bacterial_human_diagnostic_hits	bacterial_human_diagnostic_hits_bacteria_only	bacterial_animal_diagnostic_hits	bacterial_animal_diagnostic_hits_bacteria_only	bacterial_plant_diagnostic_hits	bacterial_plant_diagnostic_hits_bacteria_only	bacterial_shared_diagnostic_hits	bacterial_shared_diagnostic_hits_bacteria_only	bacterial_generic_diagnostic_hits	bacterial_generic_diagnostic_hits_bacteria_only	bacterial_human_commensal_diagnostic_hits	bacterial_human_commensal_diagnostic_hits_bacteria_only	bacterial_animal_commensal_diagnostic_hits	bacterial_animal_commensal_diagnostic_hits_bacteria_only	bacterial_plant_commensal_diagnostic_hits	bacterial_plant_commensal_diagnostic_hits_bacteria_only	bacterial_shared_commensal_diagnostic_hits	bacterial_shared_commensal_diagnostic_hits_bacteria_only	bacterial_generic_commensal_diagnostic_hits	bacterial_generic_commensal_diagnostic_hits_bacteria_only	lens_flag	lens_flag_bacteria_only	lens_flag_hits	lens_flag_hits_bacteria_only	bacterial_lens_flag	bacterial_lens_flag_bacteria_only	bacterial_lens_flag_hits	bacterial_lens_flag_hits_bacteria_only	vfdb_hits	vfdb_hits_bacteria_only	vfdb_human_hits	vfdb_human_hits_bacteria_only	vfdb_animal_hits	vfdb_animal_hits_bacteria_only	vfdb_shared_hits	vfdb_shared_hits_bacteria_only	vfdb_unknown_hits	vfdb_unknown_hits_bacteria_only	vfdb_hits_all_lengths	vfdb_hits_all_lengths_bacteria_only	vfdb_human_hits_all_lengths	vfdb_human_hits_all_lengths_bacteria_only	vfdb_animal_hits_all_lengths	vfdb_animal_hits_all_lengths_bacteria_only	vfdb_shared_hits_all_lengths	vfdb_shared_hits_all_lengths_bacteria_only	vfdb_unknown_hits_all_lengths	vfdb_unknown_hits_all_lengths_bacteria_only	victors_hits	victors_hits_bacteria_only	victors_human_hits	victors_human_hits_bacteria_only	victors_animal_hits	victors_animal_hits_bacteria_only	victors_shared_hits	victors_shared_hits_bacteria_only	victors_unknown_hits	victors_unknown_hits_bacteria_only	victors_hits_all_lengths	victors_hits_all_lengths_bacteria_only	victors_human_hits_all_lengths	victors_human_hits_all_lengths_bacteria_only	victors_animal_hits_all_lengths	victors_animal_hits_all_lengths_bacteria_only	victors_shared_hits_all_lengths	victors_shared_hits_all_lengths_bacteria_only	victors_unknown_hits_all_lengths	victors_unknown_hits_all_lengths_bacteria_only	ecoli_vf_hits	ecoli_vf_hits_bacteria_only	ecoli_vf_human_hits	ecoli_vf_human_hits_bacteria_only	ecoli_vf_animal_hits	ecoli_vf_animal_hits_bacteria_only	ecoli_vf_shared_hits	ecoli_vf_shared_hits_bacteria_only	ecoli_vf_unknown_hits	ecoli_vf_unknown_hits_bacteria_only	ecoli_vf_hits_all_lengths	ecoli_vf_hits_all_lengths_bacteria_only	ecoli_vf_human_hits_all_lengths	ecoli_vf_human_hits_all_lengths_bacteria_only	ecoli_vf_animal_hits_all_lengths	ecoli_vf_animal_hits_all_lengths_bacteria_only	ecoli_vf_shared_hits_all_lengths	ecoli_vf_shared_hits_all_lengths_bacteria_only	ecoli_vf_unknown_hits_all_lengths	ecoli_vf_unknown_hits_all_lengths_bacteria_only
EOF
lens_rows() { local out=$1; shift; cp "$W"/lens_header.tsv "$out"; local spec
  for spec in "$@"; do
    awk -F'\t' -v OFS='\t' -v spec="$spec" 'NR==1{n=split(spec,s,"|"); for(k=1;k<=n;k++){i=index(s[k],"=")
        v[substr(s[k],1,i-1)]=substr(s[k],i+1)}; o=""; for(c=1;c<=NF;c++){o=o (c>1?OFS:"") (($c in v)?v[$c]:""); u[$c]=1}
      for(x in v) if(!(x in u)){print "lens_rows: no column " x > "/dev/stderr"; exit 1}; print o}' \
      "$W"/lens_header.tsv >> "$out" || exit 1
  done; }
ok "the copied lens_by_bin.tsv header has gtdb_species and no has_gtdb_species" \
  'head -1 "$W"/lens_header.tsv | tr "\t" "\n" | grep -qx gtdb_species \
   && ! head -1 "$W"/lens_header.tsv | tr "\t" "\n" | grep -qx has_gtdb_species'
# S12an: the taxa found on contigs carry their own taxon number
{ printf 'rank\ttaxid\tncbi_name\tgtdb_tk_name\tanimals\n'
  printf 'phylum\t1224\tPseudomonadota\t\t6\n'
  printf 'genus\t561\tEscherichia\t\t5\n'
  printf 'species\t562\tEscherichia coli\t\t5\n'
  printf 'species\t1502\tClostridium perfringens\tSarcina perfringens\t3\n'; } > "$W"/taxa_found.tsv
# the ANALYSED bins (lens_by_bin.tsv), which is the bin set the map must cover
L='quality=high|diet=Insect-eating|diet_sheet=insectivore'
lens_rows "$W"/bins.tsv \
  "bin_id=A1__bin.1|run_accession=A1|sample_id=s1|study=P1|bin=bin.1|gtdb_genus=Escherichia|gtdb_species=Escherichia coli|$L" \
  "bin_id=A2__bin.1|run_accession=A2|sample_id=s2|study=P1|bin=bin.1|gtdb_genus=Escherichia|gtdb_species=Escherichia coli|$L" \
  "bin_id=A2__bin.2|run_accession=A2|sample_id=s2|study=P1|bin=bin.2|gtdb_genus=Pseudomonas_E|gtdb_species=Pseudomonas_E coronafaciens|$L" \
  "bin_id=A3__bin.1|run_accession=A3|sample_id=s3|study=P2|bin=bin.1|gtdb_genus=Rosenbergiella|gtdb_species=Rosenbergiella sp012345678|$L" \
  "bin_id=A3__bin.2|run_accession=A3|sample_id=s3|study=P2|bin=bin.2|gtdb_genus=Streptococcus|gtdb_species=Streptococcus pneumoniae|$L" \
  "bin_id=A4__bin.1|run_accession=A4|sample_id=s4|study=P2|bin=bin.1|gtdb_genus=Lonsdalea|gtdb_species=|$L"
# the 71-taxon bin table, which holds only the bins that matched that list: label and primary_group only
{ printf 'bin_id\tlabel\tprimary_group\n'
  printf 'A1__bin.1\tEscherichia coli\tpathogen\n'
  printf 'A2__bin.1\tEscherichia coli\tpathogen\n'; } > "$W"/p9_bins.tsv
# the 71-taxon list and the plant list, both NCBI names
{ printf 'label\trank\tncbi_name\n'; printf 'Escherichia coli\tspecies\tEscherichia coli\n'
  printf 'Shigella boydii\tspecies\tShigella boydii\n'; } > "$W"/p9_taxa.tsv
{ printf 'label\trank\tncbi_name\n'; printf 'Pseudomonas coronafaciens\tspecies\tPseudomonas coronafaciens\n'; } \
  > "$W"/plant_list.tsv
# the classification, as patch 33 ships it (patch 34): S12bf the combined human list, S12bh the animal and plant calls
{ printf 'taxid\tncbi_name\tlist_status\tcombined_call\n'; printf '1313\tStreptococcus pneumoniae\testablished\testablished\n'; } > "$W"/s12bf.tsv
{ printf 'species\ttaxid\thost_group\tcall\n'; printf 'Clostridium perfringens\t1502\tanimal\testablished\n'; } > "$W"/s12bh.tsv
# the reviewed conversion table, read backwards by the step
{ printf 'ncbi_name\tncbi_rank\tgtdb_name\ttarget_label\tbasis\tnote\n'
  printf 'Clostridium perfringens\tspecies\tSarcina perfringens\t\ttest\t\n'
  printf 'Shigella boydii\tspecies\tEscherichia boydii\t\ttest\t\n'; } > "$W"/conversion.tsv

$PY -I $P/names_table_29.py "$W"/taxa_found.tsv "$W"/bins.tsv "$W"/p9_bins.tsv "$W"/p9_taxa.tsv \
    "$W"/plant_list.tsv "$W"/s12bf.tsv "$W"/s12bh.tsv "$W"/conversion.tsv "$W"/names.dmp "$W"/nodes.dmp '{}' "$W"/out \
    > "$W"/run.log 2>&1 || { cat "$W"/run.log; exit 1; }
T=$W/out/taxon_names.tsv; M=$W/out/bin_species_map.tsv; K=$W/out/names_check.tsv

# ---- (a) a GTDB split genus is stripped before the lookup, and the name stays as GTDB-Tk writes it ----------------------
OUT=ncbi_name ok "Pseudomonas_E coronafaciens reaches Pseudomonas coronafaciens" \
  '[ "$(row $T rank=species gtdb_tk_name="Pseudomonas_E coronafaciens")" = "Pseudomonas coronafaciens" ]'
OUT=gtdb_genus_suffix_stripped ok "the row records that the genus suffix was stripped" \
  '[ "$(row $T rank=species gtdb_tk_name="Pseudomonas_E coronafaciens")" = yes ]'
OUT=matched_on ok "and says the lookup needed the stripped form" \
  '[ "$(row $T rank=species gtdb_tk_name="Pseudomonas_E coronafaciens")" = gtdb_suffix_stripped_names_dmp_pass1 ]'
OUT=gtdb_tk_name ok "the GTDB-Tk name itself is not rewritten" \
  '[ "$(row $T rank=species ncbi_name="Pseudomonas coronafaciens")" = "Pseudomonas_E coronafaciens" ] \
   && [ "$(OUT=gtdb_tk_name row $T rank=genus ncbi_name=Pseudomonas)" = "Pseudomonas_E" ]'
OUT=ncbi_taxid ok "the stripped genus itself resolves too" '[ "$(row $T rank=genus ncbi_name=Pseudomonas)" = 286 ]'

# ---- (b) the reviewed conversion table wins -----------------------------------------------------------------------------
OUT=matched_on ok "Sarcina perfringens is carried by the conversion table, not by a name lookup" \
  '[ "$(row $T rank=species ncbi_name="Clostridium perfringens")" = given ]'
# the same step with the conversion table as the ONLY way across, and with the two optional sources left out (`-`)
{ printf 'rank\ttaxid\tncbi_name\tgtdb_tk_name\tanimals\n'; } > "$W"/empty_taxa.tsv
lens_rows "$W"/bins2.tsv \
  "bin_id=B1__bin.1|run_accession=B1|sample_id=b1|study=P3|bin=bin.1|gtdb_genus=Sarcina|gtdb_species=Sarcina perfringens"
$PY -I $P/names_table_29.py "$W"/empty_taxa.tsv "$W"/bins2.tsv - "$W"/p9_taxa.tsv - - - "$W"/conversion.tsv \
    "$W"/names.dmp "$W"/nodes.dmp '{}' "$W"/conv > "$W"/conv.log 2>&1
OUT=matched_on ok "a bin named only Sarcina perfringens is carried to Clostridium perfringens by the table" \
  '[ "$(row $W/conv/taxon_names.tsv rank=species gtdb_tk_name="Sarcina perfringens")" = conversion_table ] \
   && [ "$(OUT=ncbi_taxid row $W/conv/taxon_names.tsv rank=species gtdb_tk_name="Sarcina perfringens")" = 1502 ]'

# ---- (c) the second pass of patch 28 is used here too --------------------------------------------------------------------
OUT=matched_on ok "a name names.dmp holds only with its author and year is reached by the second pass" \
  '[ "$(row $T rank=species gtdb_tk_name="Streptococcus pneumoniae")" = names_dmp_pass2 ]'
OUT=ncbi_taxid ok "and it gets the right taxon number" \
  '[ "$(row $T rank=species gtdb_tk_name="Streptococcus pneumoniae")" = 1313 ]'

# ---- (d) the placeholder case -------------------------------------------------------------------------------------------
OUT=gtdb_only ok "a placeholder GTDB-Tk species is marked gtdb_only" \
  '[ "$(row $T rank=species gtdb_tk_name="Rosenbergiella sp012345678")" = yes ]'
OUT=ncbi_name ok "its NCBI name is empty, not guessed from the genus" \
  '[ -z "$(row $T rank=species gtdb_tk_name="Rosenbergiella sp012345678")" ] \
   && [ -z "$(OUT=ncbi_taxid row $T rank=species gtdb_tk_name="Rosenbergiella sp012345678")" ]'
OUT=gtdb_tk_name ok "the placeholder name is kept exactly as written" \
  '[ "$(row $T rank=species gtdb_only=yes)" = "Rosenbergiella sp012345678" ]'
OUT=ncbi_taxid ok "its genus does resolve, so only the species row is gtdb_only" \
  '[ "$(row $T rank=genus ncbi_name=Rosenbergiella)" = 1333996 ]'
OUT=gtdb_only ok "a GTDB genus that reaches no NCBI genus is marked too (Lonsdalea is in no names.dmp here)" \
  '[ "$(row $T rank=genus gtdb_tk_name=Lonsdalea)" = yes ]'

# ---- (e) the bin map, which is what patches 30 and 31 join on ------------------------------------------------------------
ok "every bin has exactly one row of the map" '[ "$(tail -n +2 $M | wc -l)" = 6 ] && [ "$(cut -f1 $M | tail -n +2 | sort -u | wc -l)" = 6 ]'
OUT=ncbi_taxid ok "a bin carries the NCBI species behind its GTDB-Tk name" \
  '[ "$(row $M bin_id=A1__bin.1)" = 562 ] && [ "$(row $M bin_id=A2__bin.2)" = 264462 ]'
OUT=gtdb_genus_suffix_stripped ok "the map records the stripped form for the split genus" \
  '[ "$(row $M bin_id=A2__bin.2)" = yes ] && [ "$(row $M bin_id=A1__bin.1)" = no ]'
OUT=gtdb_only ok "the placeholder bin is gtdb_only with its reason" \
  '[ "$(row $M bin_id=A3__bin.1)" = yes ] \
   && [ "$(OUT=reason_unmatched row $M bin_id=A3__bin.1)" = "the GTDB-Tk species name reaches no NCBI species taxon number" ]'
OUT=reason_unmatched ok "a bin with no GTDB-Tk species says so and is not gtdb_only" \
  '[ "$(row $M bin_id=A4__bin.1)" = "the bin has no GTDB-Tk species name" ] \
   && [ "$(OUT=gtdb_only row $M bin_id=A4__bin.1)" = no ]'
OUT=bins ok "the taxon row counts the bins and animals carrying the name" \
  '[ "$(row $T rank=species ncbi_name="Escherichia coli")" = 2 ] \
   && [ "$(OUT=animals row $T rank=species ncbi_name="Escherichia coli")" = 2 ]'

# ---- (f) the sources, and that nothing is invented -----------------------------------------------------------------------
OUT=sources ok "a taxon names every table it comes from" \
  '[ "$(row $T rank=species ncbi_name="Escherichia coli")" = "S12an;bins;S12a" ]'
OUT=in_S12bh ok "the animal and plant classification (S12bh) is a source of its species" \
  '[ "$(row $T rank=species ncbi_name="Clostridium perfringens")" = yes ] \
   && [ "$(OUT=in_S12bf row $T rank=species ncbi_name="Clostridium perfringens")" = no ] \
   && [ "$(OUT=in_S12u row $T rank=species ncbi_name="Pseudomonas coronafaciens")" = yes ]'
OUT=in_S12bf ok "the combined human list (S12bf) is a source of its species, and S12at is a source of none" \
  '[ "$(row $T rank=species ncbi_name="Streptococcus pneumoniae")" = yes ] \
   && [ "$(OUT=sources row $T rank=species ncbi_name="Streptococcus pneumoniae")" = "bins;S12bf" ] \
   && ! head -1 $T | tr "\t" "\n" | grep -qx in_S12at && ! cut -f"$(head -1 $T | tr "\t" "\n" | grep -nx sources | cut -d: -f1)" $T | grep -q S12at'
for c in ncbi_name taxid; do
  cut -f"$(head -1 "$W"/s12bf.tsv | tr '\t' '\n' | grep -nx "$c" | cut -d: -f1)" --complement "$W"/s12bf.tsv > "$W"/bf_no_$c.tsv
  ok "S12bf without $c stops the step and names the column" \
    '! $PY -I $P/names_table_29.py "$W"/taxa_found.tsv "$W"/bins.tsv - "$W"/p9_taxa.tsv - "$W"/bf_no_$c.tsv "$W"/s12bh.tsv \
       "$W"/conversion.tsv "$W"/names.dmp "$W"/nodes.dmp "{}" "$W"/bf_$c > "$W"/bf_$c.log 2>&1 && grep -q "has no column \[.$c.\]" "$W"/bf_$c.log'
done
for c in species taxid; do
  cut -f"$(head -1 "$W"/s12bh.tsv | tr '\t' '\n' | grep -nx "$c" | cut -d: -f1)" --complement "$W"/s12bh.tsv > "$W"/bh_no_$c.tsv
  ok "S12bh without $c stops the step and names the column" \
    '! $PY -I $P/names_table_29.py "$W"/taxa_found.tsv "$W"/bins.tsv - "$W"/p9_taxa.tsv - "$W"/s12bf.tsv "$W"/bh_no_$c.tsv \
       "$W"/conversion.tsv "$W"/names.dmp "$W"/nodes.dmp "{}" "$W"/bh_$c > "$W"/bh_$c.log 2>&1 && grep -q "has no column \[.$c.\]" "$W"/bh_$c.log'
done
ok "the rule reads S12bf and S12bh from the folder patch 33 writes, and no longer patch 27's pathogen_calls" \
  'R=$P/rules/p29_names_table.smk; grep -q "s12bf=f\"{P29_P33}/human_pathogens_combined.tsv\"" $R \
   && grep -q "s12bh=f\"{P29_P33}/pathogen_calls_animal_plant.tsv\"" $R && ! grep -q "pathogen_calls.tsv\"" $R \
   && [ "$(grep -oP "^P29_P33 = f\"\{O\}/\K[a-z_0-9]+" $R)" = "$(grep -oP "^P33 = f\"\{O\}/\K[a-z_0-9]+" $P/rules/p33_human_combined.smk)" ]'
ok "the S12aw caption names in_S12bf and in_S12bh and no longer in_S12at" \
  'grep -q "in_S12bf, the species of the combined human-pathogen list; in_S12bh" config/csc/post/paper_numbering_patch29.tsv \
   && ! grep -v "^#" config/csc/post/paper_numbering_patch29.tsv | grep -q in_S12at'
OUT=ncbi_taxid ok "a list name that is only an NCBI name still gets its taxon number" \
  '[ "$(row $T rank=species ncbi_name="Shigella boydii")" = 621 ]'
ok "a species name that only reaches a genus is not given that genus as its taxon number" \
  '! awk -F"\t" "NR==1{for(i=1;i<=NF;i++)h[\$i]=i} \$h[\"rank\"]==\"species\" && \$h[\"ncbi_taxid\"]!=\"\" {print \$h[\"ncbi_taxid\"]}" $T \
     | grep -qx "286\|561\|620\|1485\|1301\|1333996"'
OUT=label ok "the 71-taxon label is lent to the bins that list holds, and is empty for the others" \
  '[ "$(row $M bin_id=A1__bin.1)" = "Escherichia coli" ] && [ -z "$(row $M bin_id=A2__bin.2)" ]'
ok "a bin outside the 71-taxon list is still in the map (that list is not the bin set)" \
  'grep -qP "^A3__bin.1\t" $M && grep -qP "^A4__bin.1\t" $M'
ok "the check table counts the ways the two names were joined" \
  'grep -q "^taxon rows" $K && grep -q "^named by source" $K && grep -q "^bins" $K'
ok "the run says how many bins were mapped" 'grep -q "bins mapped: 4 of 6" "$W"/run.log'

# ---- patch 34: names_changes_34.py lists what changed in S12aw ----------------------------------------------------------
# A "before" table as patch 29 wrote it: S12bf/S12bh tags folded back into S12at, plus a row S12at alone named.
$PY -I - "$T" "$W"/before.tsv <<'PYB'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline=""), delimiter="\t"))
cols = [c for c in rows[0] if c not in ("in_S12bf", "in_S12bh")]
cols.insert(cols.index("sources"), "in_S12at")
out = []
for r in rows:
    src = [x for x in r["sources"].split(";") if x]
    at = any(x in ("S12bf", "S12bh") for x in src)
    src = [x for x in src if x not in ("S12bf", "S12bh")] + (["S12at"] if at else [])
    out.append({**r, "in_S12at": "yes" if at else "no", "sources": ";".join(src)})
out.append({**{c: "" for c in cols}, "rank": "species", "ncbi_name": "Yersinia ruckeri", "ncbi_taxid": "29486",
            "in_S12at": "yes", "sources": "S12at"})
w = csv.DictWriter(open(sys.argv[2], "w", newline=""), cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
w.writeheader(); w.writerows(out)
PYB
$PY -I $P/names_changes_34.py "$W"/before.tsv "$T" "$W"/changes.tsv > "$W"/changes.log 2>&1 || { cat "$W"/changes.log; exit 1; }
OUT=ncbi_name ok "S12aw changes: the first row names the column change (in_S12at out, in_S12bf and in_S12bh in)" \
  '[ "$(row "$W"/changes.tsv change=columns)" = "removed: in_S12at; added: in_S12bf,in_S12bh" ]'
OUT=change ok "a row whose only change is the S12at tag is marked so, and a row only S12at named is listed as gone" \
  '[ "$(row "$W"/changes.tsv ncbi_name="Clostridium perfringens")" = "S12at tag replaced" ] \
   && [ "$(row "$W"/changes.tsv ncbi_name="Streptococcus pneumoniae")" = "S12at tag replaced" ] \
   && [ "$(row "$W"/changes.tsv ncbi_name="Yersinia ruckeri")" = "row gone (named only by S12at)" ] \
   && [ -z "$(row "$W"/changes.tsv ncbi_name="Escherichia coli")" ]'

# ---- (g) has_gtdb_species is derived from gtdb_species, and missing columns stop the step --------------------------------
OUT=has_gtdb_species ok "has_gtdb_species is derived from gtdb_species and written to the map" \
  '[ "$(row $M bin_id=A1__bin.1)" = yes ] && [ "$(row $M bin_id=A3__bin.1)" = yes ] && [ "$(row $M bin_id=A4__bin.1)" = no ]'
ok "five of the six bins carry a GTDB-Tk species, and the run and the check table say so" \
  'grep -qF "bins with a GTDB-Tk species: 5 of 6 (83.3%)" "$W"/run.log \
   && grep -qP "^bins by has_gtdb_species\tyes\t5\t" $K && grep -qP "^bins by has_gtdb_species\tno\t1\t" $K'
run29() { $PY -I $P/names_table_29.py "$W"/taxa_found.tsv "$1" - "$W"/p9_taxa.tsv - - - "$W"/conversion.tsv \
            "$W"/names.dmp "$W"/nodes.dmp '{}' "$W"/$2 > "$W"/$2.log 2>&1; }
for c in gtdb_species gtdb_genus run_accession; do
  cut -f"$(head -1 "$W"/bins.tsv | tr '\t' '\n' | grep -nx "$c" | cut -d: -f1)" --complement "$W"/bins.tsv > "$W"/no_$c.tsv
  ok "a bin table without $c stops the step and names the column" \
    '! run29 "$W"/no_$c.tsv no_$c && grep -q "has no column \[.$c.\]" "$W"/no_$c.log && [ ! -e "$W"/no_$c/bin_species_map.tsv ]'
done
lens_rows "$W"/unnamed.tsv \
  "bin_id=C1__bin.1|run_accession=C1|sample_id=c1|study=P4|gtdb_genus=Escherichia|gtdb_species=" \
  "bin_id=C2__bin.1|run_accession=C2|sample_id=c2|study=P4|gtdb_genus=Lonsdalea|gtdb_species="
ok "a bin table in which no bin has a GTDB-Tk species stops the step" \
  '! run29 "$W"/unnamed.tsv unnamed && grep -q "none of the 2 bins" "$W"/unnamed.log \
   && [ ! -e "$W"/unnamed/bin_species_map.tsv ]'
{ printf 'rank\tncbi_name\n'; printf 'species\tEscherichia coli\n'; } > "$W"/no_taxid_taxa.tsv
ok "a list table without a column the step reads stops it too (S12an without taxid)" \
  '! $PY -I $P/names_table_29.py "$W"/no_taxid_taxa.tsv "$W"/bins.tsv - "$W"/p9_taxa.tsv - - - "$W"/conversion.tsv \
     "$W"/names.dmp "$W"/nodes.dmp "{}" "$W"/nt > "$W"/nt.log 2>&1 && grep -q "has no column" "$W"/nt.log'

# ---- (h) the shipped numbering ------------------------------------------------------------------------------------------
ok "S12aw is numbered once and taxon_names.tsv is its source" \
  '[ "$(grep -vc "^#" config/csc/post/paper_numbering_patch29.tsv)" = 2 ] \
   && grep -qP "^S12aw\tadditional\t12\tS12aw\t" config/csc/post/paper_numbering_patch29.tsv \
   && grep -q "taxon_names.tsv" config/csc/post/paper_numbering_patch29.tsv'
ok "S12aw is numbered in no other numbering file (a comment naming it does not count)" \
  '[ "$(grep -v "^#" config/csc/post/paper_numbering*.tsv | grep -cP "^[^:]+:S12aw\t")" = 1 ]'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

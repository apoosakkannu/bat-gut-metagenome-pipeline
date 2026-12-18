#!/usr/bin/env bash
# Patch 37 (the plant-pathogen panel check and its extension) on built inputs: standard library, no CSC file,
# no network, nothing of the paper read or written.
#   (a) the candidate rule: the structural filters, the class rules, the overrides and how a marker is named
#   (b) the pinned panel: order, sha256, the decoys taken from the existing panel byte for byte
#   (c) item 1 on designed DIAMOND rows, and on the shipped panel against the PHI-base FASTA when one is there
#   (d) item 1's second table: the denominator is every bin of the genus, not only the bins with a marker
#   (e) item 2 on the shipped tables: the 34 species and their three groups
#   (f) item 4: the tier and decoy rule of the extension screen on a built sample
#   (g) item 4's diet tables: patch 10h's statistics with the extension's panel id and one marker set
#   (h) the shipped rule file, numbering and resources rows
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
C=config/csc/post
RES=resources/plant_pathogen_markers_ext
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
col() { awk -F'\t' -v c="$2" -v k="$3" -v o="$4" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $h[c]==k{print $h[o]}' "$1"; }

# ---- (a) the candidate rule ----------------------------------------------------------------------------------------
mkdir -p "$W"/db
cat > "$W"/db/meta.tsv <<'EOF'
protein_id	pathogen_species	host_groups	host_type	diseases
P_EFF	Xanthomonas campestris	Eudicots	plant	black rot
P_HRC	Xanthomonas campestris	Eudicots	plant	black rot
P_REG	Ralstonia solanacearum	Eudicots	plant	wilt
P_T6	Burkholderia glumae	Monocots	plant	panicle blight
P_ANIM	Xanthomonas oryzae	Rodents	animal	none
P_PHEN	Burkholderia glumae	Monocots	plant	panicle blight
P_NOSEQ	Ralstonia solanacearum	Eudicots	both	wilt
P_TAG	Ralstonia solanacearum	Eudicots	plant	wilt
P_CASE	Xanthomonas campestris	Eudicots	plant	black rot
P_OTHER	Xanthomonas oryzae	Monocots	plant	blight
P_OFF	Xanthomonas citri	Eudicots	plant	canker
P_EFFRV	Xanthomonas campestris	Eudicots	plant	black rot
P_CWUN	Burkholderia glumae	Monocots	plant	blight
P_EPSRV	Xanthomonas campestris	Eudicots	plant	black rot
EOF
hdr='Record ID,PHI_MolConn_ID,ProteinID,Gene_name,Pathogen_species,Function,Phenotype_of_mutant'
{ echo "$hdr"
  echo '1,PHI:1,P_EFF,XopZ,Xanthomonas campestris,Type III effector,effector (plant avirulence determinant)'
  echo '2,PHI:2,P_HRC,hrcV,Xanthomonas campestris,Effector protein,loss of pathogenicity'
  echo '3,PHI:3,P_REG,phcA,Ralstonia solanacearum,Transcription regulator,loss of pathogenicity'
  echo '4,PHI:4,P_T6,tssD1 (bglu_1g03910),Burkholderia glumae,Effector protein,loss of pathogenicity'
  echo '5,PHI:5,P_ANIM,XopQ,Xanthomonas oryzae,Type III effector,effector (plant avirulence determinant)'
  echo '6,PHI:6,P_PHEN,toxA,Burkholderia glumae,Toxoflavin,reduced virulence'
  echo '7,PHI:7,P_NOSEQ,RipX,Ralstonia solanacearum,Effector protein,loss of pathogenicity'
  echo '8,PHI:8,P_TAG,RSp9999|RipZZ (RSp9999),Ralstonia solanacearum,Effector protein,loss of pathogenicity'
  echo '9,PHI:9,P_CASE,xopZ,Xanthomonas campestris,Effector protein,loss of pathogenicity'
  echo '10,PHI:10,P_OTHER,aroG9,Xanthomonas oryzae,Phospho-2-dehydro-3-deoxyheptonate aldolase,loss of pathogenicity'
  echo '11,PHI:11,no data found,RipQ,Ralstonia solanacearum,Effector protein,loss of pathogenicity'
  echo '12,PHI:12,P_OFF,XopR,Xanthomonas citri,Type III effector,effector (plant avirulence determinant)'
  echo '13,PHI:13,P_EFFRV,XopW,Xanthomonas campestris,Type III effector,reduced virulence'
  echo '14,PHI:14,P_CWUN,PehZ,Burkholderia glumae,Polygalacturonases,unaffected pathogenicity'
  echo '15,PHI:15,P_EPSRV,gumZ,Xanthomonas campestris,Exopolysaccharide xanthan biosynthesis,reduced virulence'
} > "$W"/db/phi.csv
for a in P_EFF P_HRC P_REG P_T6 P_ANIM P_PHEN P_TAG P_CASE P_OTHER P_EFFRV P_CWUN P_EPSRV; do
  printf '>%s#PHI:x#g#1#Species_x#loss_of_pathogenicity\nMKAVIL%sDDQWERTYIPASDFGHKLCVNM\n' "$a" "${a: -1}"
done > "$W"/db/phi.fas
printf 'phibase_protein\tgene\tdecision\tclass\treason\nP_HRC\thrcV\tinclude\tt3ss_hrc\tthe core pore, not an effector\n' > "$W"/db/over.tsv
$PY -I $P/plant_ext_candidates_37.py candidates "$W"/db/phi.csv "$W"/db/meta.tsv "$W"/db/phi.fas \
  $C/plant_ext_species_37.tsv "$W"/db/over.tsv "$W"/cand 2> "$W"/cand.log
D() { col "$W"/cand/candidates.tsv phibase_protein "$1" decision; }
R() { col "$W"/cand/candidates.tsv phibase_protein "$1" reason; }
M() { col "$W"/cand/candidates.tsv phibase_protein "$1" marker; }
ok "an effector of a target species with a phenotype of the rule is included" '[ "$(D P_EFF)" = include ]'
ok "host_type animal is excluded, whatever the phenotype and the class" \
  '[ "$(D P_ANIM)" = exclude ] && case "$(R P_ANIM)" in host_type_animal*) true;; *) false;; esac'
A() { col "$W"/cand/candidates.tsv phibase_protein "$1" added_by_reduced_virulence; }
ok "reduced virulence is kept outside the effector classes (toxin, exopolysaccharide) and marked as such" \
  '[ "$(D P_PHEN)" = include ] && [ "$(A P_PHEN)" = yes ] && [ "$(D P_EPSRV)" = include ] && [ "$(A P_EPSRV)" = yes ]'
ok "reduced virulence is still not enough for an effector" \
  '[ "$(D P_EFFRV)" = exclude ] && case "$(R P_EFFRV)" in phenotype_not_in_rule*) true;; *) false;; esac'
ok "unaffected pathogenicity is rejected in every class, so pehA and pehB stay out" \
  '[ "$(D P_CWUN)" = exclude ] && case "$(R P_CWUN)" in phenotype_not_in_rule*) true;; *) false;; esac'
ok "a candidate of the strict rule is not marked as added by the change" \
  '[ "$(D P_EFF)" = include ] && [ "$(A P_EFF)" = no ]'
ok "Table S17j keeps the strict definition and says whether the current rule keeps the row" \
  '[ "$(col "$W"/cand/phenotype_cost.tsv phibase_protein P_PHEN kept_by_current_rule)" = yes ] \
   && [ "$(col "$W"/cand/phenotype_cost.tsv phibase_protein P_CWUN kept_by_current_rule)" = no ]'
ok "an accession without a sequence in the PHI-base FASTA is excluded" \
  '[ "$(D P_NOSEQ)" = exclude ] && case "$(R P_NOSEQ)" in no_sequence*) true;; *) false;; esac'
ok "an entry without a protein accession is excluded" \
  '[ "$(D "no data found")" = exclude ] && case "$(R "no data found")" in no_accession*) true;; *) false;; esac'
ok "a regulator is excluded although its phenotype and host type pass" \
  '[ "$(D P_REG)" = exclude ] && case "$(R P_REG)" in regulator*) true;; *) false;; esac'
ok "a type VI secretion gene whose PHI-base function says Effector protein is excluded by its name" \
  '[ "$(D P_T6)" = exclude ] && case "$(R P_T6)" in type_vi_secretion*) true;; *) false;; esac'
ok "metabolism is excluded by its function text" \
  '[ "$(D P_OTHER)" = exclude ] && case "$(R P_OTHER)" in metabolism_or_housekeeping*) true;; *) false;; esac'
ok "an override decides a single protein and says so in the reason" \
  '[ "$(D P_HRC)" = include ] && [ "$(col "$W"/cand/candidates.tsv phibase_protein P_HRC class)" = t3ss_hrc ] \
   && case "$(R P_HRC)" in override:*) true;; *) false;; esac'
ok "the marker is named after the gene symbol, not the locus tag PHI-base writes beside it" '[ "$(M P_TAG)" = RipZZ ]'
ok "one spelling per marker: XopZ and xopZ become the same marker name" \
  '[ "$(M P_EFF)" = "$(M P_CASE)" ]'
ok "the phenotype cost lists the toxin that only the phenotype rule rejects, with the class it would have had" \
  '[ "$(col "$W"/cand/phenotype_cost.tsv phibase_protein P_PHEN class)" = toxin ]'
ok "a species of the five genera that the species file does not list is reported, not dropped silently" \
  '[ "$(awk -F"\t" "NR>1 && \$4==\"no\"" "$W"/cand/species_coverage.tsv | wc -l)" -gt 0 ]'
printf 'phibase_protein\tgene\tdecision\tclass\treason\nP_GONE\tx\texclude\tNA\tnot in the pool\n' > "$W"/db/stale.tsv
ok "an override for a protein that is not in the pool stops the step" \
  '! $PY -I $P/plant_ext_candidates_37.py candidates "$W"/db/phi.csv "$W"/db/meta.tsv "$W"/db/phi.fas \
      $C/plant_ext_species_37.tsv "$W"/db/stale.tsv "$W"/cand2 2>/dev/null'

# ---- (b) the pinned panel ------------------------------------------------------------------------------------------
$PY -I $P/plant_ext_candidates_37.py panel "$W"/cand resources/plant_pathogen_markers/marker_proteins.faa \
  resources/plant_pathogen_markers/reference_proteins.tsv "$W"/cand/panel.faa "$W"/db/phi.fas 2>/dev/null
ok "the built panel takes the existing panel's decoys unchanged" \
  '[ "$(awk -F"\t" "NR>1 && \$5==\"true\"" "$W"/cand/reference_proteins.tsv | wc -l)" \
   = "$(awk -F"\t" "NR>1 && \$5==\"true\"" resources/plant_pathogen_markers/reference_proteins.tsv | wc -l)" ]'
ok "the shipped panel FASTA is in the order of the shipped table, protein for protein" \
  '[ "$(grep "^>" $RES/marker_proteins.faa | sed "s/^>//")" \
   = "$(awk -F"\t" "NR>1{print \$1\"|\"\$8}" $RES/reference_proteins.tsv)" ]'
$PY -I - "$RES" <<'PYS' > "$W"/sha.txt
import csv, hashlib, sys
d = sys.argv[1]
seq, name = {}, None
for line in open(f"{d}/marker_proteins.faa"):
    if line.startswith(">"): name = line[1:].strip(); seq[name] = ""
    else: seq[name] += line.strip()
bad = [r["marker"] for r in csv.DictReader(open(f"{d}/reference_proteins.tsv"), delimiter="\t")
       if hashlib.sha256(seq[f"{r['marker']}|{r['accession']}"].encode()).hexdigest() != r["sha256"]]
print(len(bad))
PYS
ok "every protein of the shipped panel matches its pinned sha256" '[ "$(cat "$W"/sha.txt)" = 0 ]'
ok "the shipped panel has no marker in two families" \
  '[ "$(awk -F"\t" "NR>1{print \$1\"\t\"\$2}" $RES/reference_proteins.tsv | sort -u | cut -f1 | sort | uniq -d | wc -l)" = 0 ]'
ok "the shipped candidate table is the one the shipped panel was built from" \
  '[ "$($PY -I -c "
import csv,sys
rows=list(csv.DictReader(open(sys.argv[1]),delimiter=chr(9)))
print(sorted(r[chr(39)+chr(39)] if False else (r[\"marker\"]+chr(124)+r[\"phibase_protein\"]) for r in rows if r[\"decision\"]==\"include\")==sorted(r[\"marker\"]+chr(124)+r[\"accession\"] for r in csv.DictReader(open(sys.argv[2]),delimiter=chr(9)) if r[\"decoy\"]!=\"true\"))
" $RES/candidates.tsv $RES/reference_proteins.tsv)" = True ]'

# ---- (c) item 1, specificity ---------------------------------------------------------------------------------------
mkdir -p "$W"/spec
printf 'marker\tfamily_id\tfamily\tspecific\tdecoy\tsource\treference\taccession\torganism\tlength_aa\tsha256\n' > "$W"/spec/panel.tsv
printf 'mkA\tfamA\tfamily A\tfalse\tfalse\trefseq\tr\tACC1\tErwinia amylovora\t10\t-\n' >> "$W"/spec/panel.tsv
printf 'mkA\tfamA\tfamily A\tfalse\tfalse\trefseq\tr\tACC2\tErwinia amylovora\t10\t-\n' >> "$W"/spec/panel.tsv
printf 'mkB\tfamA\tfamily A\tfalse\tfalse\trefseq\tr\tACC3\tPantoea ananatis\t10\t-\n' >> "$W"/spec/panel.tsv
printf 'dcY\tfamD\tdecoys\tfalse\ttrue\trefseq\tr\tACC4\tSalmonella enterica\t10\t-\n' >> "$W"/spec/panel.tsv
for k in "mkA|ACC1" "mkA|ACC2" "mkB|ACC3" "dcY|ACC4"; do printf '>%s\nMKAVIL\n' "$k"; done > "$W"/spec/panel.faa
# The PHI-base FASTA with the three header shapes phibase_virulence.faa really has: a space after the accession
# (Q887C1 on CSC), a space inside the header, and no space at all.
{ printf '>P_PL #PHI:1__PHI:2#GeneA#552#Erwinia_amylovora#loss_of_pathogenicity__reduced_virulence\nMKAVIL\n'
  printf '>P_LO#PHI:3#GeneB#552 #Erwinia_amylovora#reduced_virulence\nMKAVIL\n'
  printf '>P_AN#PHI:4#GeneC#28901#Salmonella_enterica#reduced_virulence\nMKAVIL\n'
} > "$W"/spec/phibase.faa
# sseqid is what DIAMOND writes: the first word of the header, never the whole title.
sid() { grep "^>$1[ #]" "$W"/spec/phibase.faa | cut -c2- | awk '{print $1}'; }
{ printf 'mkA|ACC1\t%s\t95.0\t9\t10\t10\t1\t9\t1\t9\t1e-30\t100\n' "$(sid P_PL)"
  printf 'mkA|ACC1\t%s\t99.0\t9\t10\t10\t1\t9\t1\t9\t1e-20\t50\n' "$(sid P_LO)"
  printf 'mkA|ACC2\t%s\t99.0\t9\t10\t10\t1\t9\t1\t9\t1e-20\t50\n' "$(sid P_LO)"
  printf 'dcY|ACC4\t%s\t97.0\t10\t10\t10\t1\t10\t1\t10\t1e-30\t120\n' "$(sid P_AN)"
} > "$W"/spec/hits.tsv
printf 'protein_id\tpathogen_species\thost_groups\thost_type\tdiseases\nP_PL\tErwinia amylovora\tEudicots\tplant\tfire blight\nP_AN\tSalmonella enterica\tPrimates\tanimal\tinfection\nP_LO\tErwinia amylovora\tEudicots\tplant\tfire blight\n' > "$W"/spec/meta.tsv
$PY -I $P/plant_panel_check_37.py specificity "$W"/spec/panel.faa "$W"/spec/panel.tsv "$W"/spec/hits.tsv \
  "$W"/spec/phibase.faa "$W"/spec/meta.tsv plant_pathogen "$W"/spec 2>/dev/null
S() { awk -F'\t' -v k="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $2=="SUMMARY" && $3 ~ k {print $h[c]}' "$W"/spec/specificity.tsv; }
ok "the best hit wins by bitscore, not by identity" \
  '[ "$(col "$W"/spec/specificity.tsv accession ACC1 phibase_protein)" = P_PL ]'
ok "the phenotype is the last #-field of the header, several joined by __" \
  '[ "$(col "$W"/spec/specificity.tsv accession ACC1 phenotype)" = "loss_of_pathogenicity__reduced_virulence" ]'
ok "the fixture's sseqid is the first word only, as DIAMOND writes it: an accession alone and a header fragment" \
  '[ "$(cut -f2 "$W"/spec/hits.tsv | head -1)" = P_PL ] && [ "$(cut -f2 "$W"/spec/hits.tsv | sed -n 3p)" = "P_LO#PHI:3#GeneB#552" ]'
ok "a hit whose sseqid is the accession alone gets species, phenotype and host_type from the PHI-base files" \
  '[ "$(col "$W"/spec/specificity.tsv accession ACC1 phibase_species)" = "Erwinia amylovora" ] \
   && [ "$(col "$W"/spec/specificity.tsv accession ACC1 host_type)" = plant ]'
ok "a hit whose sseqid is a fragment (space inside the header) is read from the whole header" \
  '[ "$(col "$W"/spec/specificity.tsv accession ACC2 phibase_protein)" = P_LO ] \
   && [ "$(col "$W"/spec/specificity.tsv accession ACC2 phenotype)" = reduced_virulence ] \
   && [ "$(col "$W"/spec/specificity.tsv accession ACC2 phibase_species)" = "Erwinia amylovora" ]'
ok "a subject that is not the first word of a PHI-base header stops the step (a whole title in sseqid)" \
  '{ printf "mkA|ACC1\tP_PL #PHI:1__PHI:2#GeneA#552#Erwinia_amylovora#loss_of_pathogenicity__reduced_virulence\t95.0\t9\t10\t10\t1\t9\t1\t9\t1e-30\t100\n" > "$W"/spec/title.tsv; \
     ! $PY -I $P/plant_panel_check_37.py specificity "$W"/spec/panel.faa "$W"/spec/panel.tsv "$W"/spec/title.tsv \
       "$W"/spec/phibase.faa "$W"/spec/meta.tsv plant_pathogen "$W"/spec3 2>/dev/null; }'
ok "two PHI-base headers with the same first word stop the step" \
  '{ { cat "$W"/spec/phibase.faa; printf ">P_PL #PHI:9#GeneZ#552#Erwinia_amylovora#reduced_virulence\nMKAVIL\n"; } > "$W"/spec/dup.faa; \
     ! $PY -I $P/plant_panel_check_37.py specificity "$W"/spec/panel.faa "$W"/spec/panel.tsv "$W"/spec/hits.tsv \
       "$W"/spec/dup.faa "$W"/spec/meta.tsv plant_pathogen "$W"/spec4 2>/dev/null; }'
ok "a reference protein without a match is a row with NA, not a missing row" \
  '[ "$(col "$W"/spec/specificity.tsv accession ACC3 phibase_protein)" = NA ]'
ok "the summary counts reference proteins over the panel without its decoys" '[ "$(S "reference proteins with a PHI-base entry$" phibase_phi_id)" = 3 ]'
ok "the summary counts a marker once, however many of its proteins match" \
  '[ "$(S "^markers with a PHI-base entry$" phibase_protein)" = 1 ] && [ "$(S "^markers with a PHI-base entry$" phibase_phi_id)" = 2 ]'
ok "the plant summary counts host_type plant or both only" '[ "$(S "plant pathogen" phibase_protein | head -1)" = 2 ]'
ok "the decoys are reported, and their animal-pathogen hits counted" \
  '[ "$(S "decoy proteins with a PHI-base entry of an animal pathogen" phibase_protein)" = 1 ]'
ok "a panel FASTA that is not in the order of its table stops the step" \
  '{ printf ">mkB|ACC3\nMKAVIL\n>mkA|ACC1\nMKAVIL\n>mkA|ACC2\nMKAVIL\n>dcY|ACC4\nMKAVIL\n" > "$W"/spec/bad.faa; \
     ! $PY -I $P/plant_panel_check_37.py specificity "$W"/spec/bad.faa "$W"/spec/panel.tsv "$W"/spec/hits.tsv \
       "$W"/spec/phibase.faa "$W"/spec/meta.tsv plant_pathogen "$W"/spec2 2>/dev/null; }'

# ---- (d) item 1, bins per genus, against the two Table S4 denominators ----------------------------------------
printf 'bin_id\tquality\tanalysis_set\tgtdb_genus\n' > "$W"/spec/bins.tsv
printf 'S1__bin.1\thigh\tyes\tErwinia\nS1__bin.2\tmedium\tyes\tErwinia\nS1__bin.3\thigh\tyes\tPantoea\nS1__bin.4\tlow\tyes\tErwinia\n' >> "$W"/spec/bins.tsv
printf 'panel\ttier\tsample\tbin\tmarker\n' > "$W"/spec/by_bin.tsv
printf 'plant_pathogen\tprimary\tS1\tbin.1\thrcC\nplant_pathogen\tprimary\tS1\tbin.1\thrpL\nplant_pathogen\tprimary\tS1\tbin.4\thrcC\n' >> "$W"/spec/by_bin.tsv
$PY -I $P/plant_panel_check_37.py bins "$W"/spec/by_bin.tsv "$W"/spec/bins.tsv '{"qualities":["high","medium"]}' "$W"/spec 2>/dev/null
G() { awk -F'\t' -v g="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $3==g{print $h[c]}' "$W"/spec/bins_by_genus.tsv; }
ok "the first denominator is every bin of the genus in Table S4, low quality included" '[ "$(G Erwinia bins_s4)" = 3 ]'
ok "the second denominator is the high and medium bins of the genus" '[ "$(G Erwinia bins_hq_mq)" = 2 ]'
ok "the numerator counts every bin of the genus with a marker" '[ "$(G Erwinia bins_with_marker)" = 2 ]'
ok "the two per cents use their own denominator, and the low-quality carrier is left out of the second" \
  '[ "$(G Erwinia bins_with_marker_pct_s4)" = 66.7 ] && [ "$(G Erwinia bins_with_marker_pct_hq_mq)" = 50.0 ]'
ok "a genus without a marker is still a row, with zero" '[ "$(G Pantoea bins_with_marker)" = 0 ]'
ok "the markers of the genus are listed" '[ "$(G Erwinia marker_list)" = "hrcC;hrpL" ]'

# ---- (e) item 2, coverage ------------------------------------------------------------------------------------------
$PY -I $P/plant_panel_check_37.py coverage $C/pathogen_calls_animal_plant.tsv docs/plant_marker_gene_trees/tree_members.tsv \
  $C/plant_ext_species_37.tsv $RES/candidates.tsv "$W"/db/phi.csv "$W"/db/meta.tsv \
  '{"pathogen_calls":["established","emerging"]}' "$W"/cov 2>/dev/null
n() { awk -F'\t' -v k="$1" 'NR>1 && $4==k' "$W"/cov/coverage.tsv | wc -l; }
ok "the coverage table has the 34 plant pathogens of Table S12bh" '[ "$(( $(wc -l < "$W"/cov/coverage.tsv) - 1 ))" = 34 ]'
ok "17 of them are covered by the existing panel, as the request says" '[ "$(n existing_panel)" = 17 ]'
ok "every species is in exactly one of the three groups" '[ "$(( $(n existing_panel) + $(n extension) + $(n neither) ))" = 34 ]'
ok "Burkholderia is covered once reduced virulence is allowed for the toxin class (toxA, toxK)" \
  '[ "$(col "$W"/cov/coverage.tsv species "Burkholderia glumae" covered_by)" = extension ] \
   && [ "$(col "$W"/cov/coverage.tsv species "Burkholderia contaminans" covered_by)" = extension ]'
ok "the three groups are 17 existing panel, 10 extension and 7 neither" \
  '[ "$(n existing_panel)" = 17 ] && [ "$(n extension)" = 10 ] && [ "$(n neither)" = 7 ]'
ok "Enterobacter, Gibbsiella and Brenneria are uncovered with a counted reason, not an asserted one" \
  '[ "$(col "$W"/cov/coverage.tsv species "Gibbsiella quercinecans" phibase_entries_genus)" = 0 ] \
   && [ "$(col "$W"/cov/coverage.tsv species "Enterobacter mori" phibase_entries_genus)" = 0 ]'
ok "Ralstonia and Xanthomonas are covered by the extension" \
  '[ "$(col "$W"/cov/coverage.tsv species "Ralstonia solanacearum" covered_by)" = extension ] \
   && [ "$(col "$W"/cov/coverage.tsv species "Xanthomonas oryzae" covered_by)" = extension ]'

# ---- (f) item 4, the screen ----------------------------------------------------------------------------------------
B="$W"/screen
mkdir -p "$B"/pub/S1/bins/refined_bins "$B"/runs/S1/work "$B"/out
printf 'sample\tstudy\tbatch\tspecies\tdiet\tdiet_recorded\nS1\tPRJ1\tb1\tBat sp.\tinsect\tinsect\n' > "$B"/sheet.tsv
printf '>c1\nACGT\n' > "$B"/pub/S1/bins/refined_bins/bin.1.fa
printf 'Name\tCompleteness\tContamination\nbin.1\t95\t1\n' > "$B"/pub/S1/bins/refined_bins.checkm2.tsv
{ printf 'cohort\tsample\tcontig\tcontig_bp\tdomain\tkraken2_genus\tlength_class\tgene\tquery\n'
  printf 'x\tS1\tc1\t2000\tbacteria\tRalstonia\tlong\tc1_1\tS1__c1_1\n'
  printf 'x\tS1\tc2\t600\tbacteria\tNA\tshort\tc2_1\tS1__c2_1\n'
  printf 'x\tS1\tc1\t2000\tbacteria\tRalstonia\tlong\tc1_2\tS1__c1_2\n'; } | gzip -n > "$B"/runs/S1/work/genes.tsv.gz
printf 'length_class\tcontig_bp\nlong\t2000000\nshort\t600\n' > "$B"/runs/S1/work/denom.tsv
MK=$(awk -F'\t' 'NR>1 && $5!="true"{print $1"|"$8; exit}' $RES/reference_proteins.tsv)
DC=$(awk -F'\t' 'NR>1 && $5=="true"{print $1"|"$8; exit}' $RES/reference_proteins.tsv)
{ printf 'qseqid\tsseqid\tpident\tlength\tqlen\tslen\tqcovhsp\tscovhsp\tevalue\tbitscore\n'
  printf 'S1__c1_1\t%s\t85.0\t100\t100\t100\t90.0\t90.0\t1e-40\t200\n' "$MK"
  printf 'S1__c1_2\t%s\t95.0\t100\t100\t100\t95.0\t95.0\t1e-50\t400\n' "$DC"
  printf 'S1__c1_2\t%s\t85.0\t100\t100\t100\t90.0\t90.0\t1e-30\t150\n' "$MK"
  printf 'S1__c2_1\t%s\t50.0\t100\t100\t100\t60.0\t60.0\t1e-15\t80\n' "$MK"; } | gzip -n > "$B"/out/hits_pathogen_ext.tsv.gz
$PY -I - "$B" "$RES" "$TOP" > "$B"/settings.json <<'PYS'
import json, sys
b, res, top = sys.argv[1:4]
print(json.dumps({
    "public_dir": f"{b}/pub", "script_dir": f"{top}/workflow/scripts",
    "genes_dir": f"{b}/runs/{{run}}/genes", "work_dir": f"{b}/runs/{{run}}/work",
    "sample_sheet": f"{b}/sheet.tsv", "ext_faa": f"{res}/marker_proteins.faa",
    "ext_references": f"{res}/reference_proteins.tsv", "short_contig_bp": [500, 1500],
    "domains": ["bacteria", "unclassified"], "bacteria_domain": "bacteria", "max_evalue": 1e-10,
    "tiers": [{"tier_id": "primary", "length_class": "all", "min_identity": 80.0, "min_query_cover": 80.0,
               "min_subject_cover": 80.0, "partial_gene": False},
              {"tier_id": "sens40", "length_class": "all", "min_identity": 40.0, "min_query_cover": 50.0,
               "min_subject_cover": 50.0, "partial_gene": False}],
    "plant_diets": ["fruit", "nectar"], "insect_diets": ["insect"], "low_yield_mb": 20, "excluded_markers": [],
    "quality": {"high": {"completeness": 90, "contamination": 5}, "medium": {"completeness": 50, "contamination": 10}},
    "analysis_qualities": ["high", "medium"]}, separators=(",", ":")))
PYS
$PY -I $P/plant_ext_screen_37.py tables "$(cat "$B"/settings.json)" S1 "$B"/out 2> "$B"/tables.log
T() { awk -F'\t' -v t="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $3==t{print $h[c]}' "$B"/out/tier_summary.tsv; }
ok "the primary tier keeps the hit at 85 % identity and 90 % cover" '[ "$(T primary marker_genes)" = 1 ]'
ok "a query whose best hit is a decoy is dropped, and counted against the marker it would have been" \
  '[ "$(T primary genes_dropped_to_decoy)" = 1 ]'
ok "the loose tier keeps the 50 % hit the primary tier rejects" '[ "$(T sens40 marker_genes)" = 2 ]'
ok "the panel markers of the tier summary are the extension's, decoys left out" \
  '[ "$(T primary panel_markers)" = "$(awk -F"\t" "NR>1 && \$5!=\"true\"{print \$1}" $RES/reference_proteins.tsv | sort -u | wc -l)" ]'
ok "the per-bin table names the bin the contig is in, with its CheckM2 quality" \
  '[ "$(col "$B"/out/markers_by_bin.tsv tier primary quality)" = high ]'
ok "the per-sample table has one marker set, and the extension's panel id" \
  '[ "$(col "$B"/out/markers_by_sample.tsv tier primary marker_set)" = all ] \
   && [ "$(col "$B"/out/markers_by_sample.tsv tier primary panel)" = plant_pathogen_ext ]'
ok "the columns are the existing screen's, so the two panels can be put side by side" \
  '[ "$(head -1 "$B"/out/markers_by_sample.tsv)" \
   = "$(printf "panel\ttier\tmarker_set\tsample\tcohort\thost_species\tdiet\tdiet_group\tstudy\tset_b_mb\tlow_set_b_yield\tgenes\tmarkers\tpanel_markers\tgenes_per_mb\tmarkers_per_mb")" ]'
ok "a panel protein whose sha256 does not match the pinned table stops the step" \
  '{ sed "s/MKAVIL/MKAVIQ/" $RES/marker_proteins.faa > "$B"/bad.faa; \
     $PY -I - "$B" > "$B"/bad.json <<< "import json,sys; c=json.load(open(sys.argv[1]+\"/settings.json\")); c[\"ext_faa\"]=sys.argv[1]+\"/bad.faa\"; print(json.dumps(c))"; \
     ! $PY -I $P/plant_ext_screen_37.py tables "$(cat "$B"/bad.json)" S1 "$B"/out2 2>/dev/null; }'

# ---- (g) item 4, the diet tables -------------------------------------------------------------------------------
mkdir -p "$W"/diet
{ printf 'panel\ttier\tmarker_set\tsample\tset_b_mb\tmarkers\tgenes_per_mb\n'
  i=0; for s in A B C D; do for t in primary sens60 sens40; do
    i=$((i + 1))
    printf 'plant_pathogen_ext\t%s\tall\t%s\t30.0\t%s\t%s.0\n' "$t" "$s" "$((i % 5))" "$((i % 7))"
  done; done; } > "$W"/diet/markers.tsv
{ printf 'sample\tstudy\tbatch\tspecies\tdiet\n'
  printf 'A\tP1\tb\tsp\tfruit\nB\tP1\tb\tsp\tinsect\nC\tP1\tb\tsp\tnectar\nD\tP2\tb\tsp\tinsect\n'; } > "$W"/diet/samples.tsv
printf 'A\nB\nC\nD\n' > "$W"/diet/post.txt
$PY -I $P/plant_ext_diet_37.py "$W"/diet/markers.tsv "$W"/diet/samples.tsv "$W"/diet/post.txt "$W"/diet 20 P1 2>/dev/null
ok "the diet tables are built on the extension panel alone" \
  '[ "$(awk -F"\t" "NR>1{print \$3}" "$W"/diet/by_diet.tsv | sort -u)" = plant_pathogen_ext ]'
ok "the Benjamini-Hochberg family is the 2 tests of a tier and animal set, not patch 10h's 8" \
  '[ "$(awk -F"\t" "NR>1{print \$12}" "$W"/diet/tests.tsv | sort -u | tr "\n" " ")" = "2 " ]'
ok "fruit and nectar are one diet, as in Table S16a" \
  '[ "$(awk -F"\t" "NR>1 && \$5==\"plant\"{print \$6; exit}" "$W"/diet/by_diet.tsv)" = 2 ]'
ok "patch 10h's own script is not changed by the wrapper" \
  '[ "$(git diff --name-only -- $P/plant_diet_10h.py | wc -l)" = 0 ]'

# ---- (i) addition 1, the family table -----------------------------------------------------------------------
FD="$W"/fam; mkdir -p "$FD"/runs
printf 'sample\tstudy\tbatch\tspecies\tdiet\n' > "$FD"/samples.tsv
CC=$(printf 'panel\ttier\tsample\tcohort\thost_species\tdiet\tdiet_group\tstudy\tlow_set_b_yield\tcontig\tcontig_bp\tdomain\tkraken2_genus\tlength_class\tpartial_gene\tbin\tgtdb_name\tgtdb_genus\tbin_quality\tbin_completeness\tgene\tmarker\tfamily_id\tspecific\texcluded_marker\treference_accession\tidentity\tquery_cover\tsubject_cover\tevalue\tbitscore')
row() { printf '%s\n' "plant_pathogen	primary	$1	c	sp	$2	other	P1	no	c1	2000	bacteria	Erwinia	long	no	bin.1	NA	NA	high	95	g1	$3	$4	$5	no	WP_1	90.0	90.0	90.0	1e-40	200"; }
# A: fruit, hrcC (t3ss_hrc, not specific); B: nectar, hrpL (t3ss_hrp, specific); C: insect, none; D: insect, hrpL
for s in A B C D; do mkdir -p "$FD"/runs/$s; done
printf 'A\tP1\tb\tsp\tfruit\nB\tP1\tb\tsp\tnectar\nC\tP1\tb\tsp\tinsect\nD\tP1\tb\tsp\tinsect\n' >> "$FD"/samples.tsv
{ echo "$CC"; row A fruit hrcC t3ss_hrc no; }   | gzip -n > "$FD"/runs/A/markers_by_contig_plant_pathogen_primary.tsv.gz
{ echo "$CC"; row B nectar hrpL t3ss_hrp yes; } | gzip -n > "$FD"/runs/B/markers_by_contig_plant_pathogen_primary.tsv.gz
{ echo "$CC"; }                                  | gzip -n > "$FD"/runs/C/markers_by_contig_plant_pathogen_primary.tsv.gz
{ echo "$CC"; row D insect hrpL t3ss_hrp yes; }  | gzip -n > "$FD"/runs/D/markers_by_contig_plant_pathogen_primary.tsv.gz
$PY -I $P/plant_family_diet_37.py "$FD"/runs "$FD"/samples.tsv docs/plant_markers_loose_tier/loose_tier_panel.tsv "$FD" 2>/dev/null
FF() { awk -F'\t' -v f="$1" -v d="$2" -v c="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==f && $4==d{print $h[c]}' "$FD"/by_family_diet.tsv; }
FDI() { awk -F'\t' -v d="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $4==d{print $h[c]}' "$FD"/specific_by_diet.tsv; }
ok "fruit and nectar are one diet in the family table, as in Table S16a" '[ "$(FF t3ss_hrp plant animals)" = 2 ]'
ok "an animal is counted once per family, however many markers of it it carries" '[ "$(FF t3ss_hrp plant animals_with_family)" = 1 ]'
ok "the specific flag of the family comes from the loose-tier panel" \
  '[ "$(FF t3ss_hrp plant specific)" = yes ] && [ "$(FF t3ss_hrc plant specific)" = no ]'
ok "every family of the panel is a row of every diet, also with zero" '[ "$(FF amylovoran insect animals_with_family)" = 0 ]'
ok "decoy families are not rows of the family table" '! awk -F"\t" "NR>1{print \$1}" "$FD"/by_family_diet.tsv | grep -q "^decoy_"'
ok "the per-diet table counts animals with a marker of a specific family only" \
  '[ "$(FDI plant animals_with_specific_family)" = 1 ] && [ "$(FDI insect animals_with_specific_family)" = 1 ]'
ok "the hrc carrier alone does not count as a specific-family carrier" '[ "$(FDI plant animals)" = 2 ]'
ok "the tests are the three measures, with the Benjamini-Hochberg q over them" \
  '[ "$(( $(wc -l < "$FD"/specific_tests.tsv) - 1 ))" = 3 ] \
   && [ "$(awk -F"\t" "NR>1{print \$12}" "$FD"/specific_tests.tsv | sort -u)" = 3 ]'
ok "an animal of the sample table without a contig file is reported, not counted" \
  '{ printf "E\tP1\tb\tsp\tmeat\n" >> "$FD"/samples.tsv; \
     $PY -I $P/plant_family_diet_37.py "$FD"/runs "$FD"/samples.tsv docs/plant_markers_loose_tier/loose_tier_panel.tsv "$FD" 2>/dev/null; \
     [ "$(col "$FD"/family_checks.tsv check "animals of the sample table without a file" value)" = 1 ] \
     && [ "$(col "$FD"/family_checks.tsv check "animals read" value)" = 4 ]; }'
ok "a specific flag in the screens that disagrees with the loose-tier panel stops the step" \
  '{ { echo "$CC"; row A fruit hrcC t3ss_hrc yes; } | gzip -n > "$FD"/runs/A/markers_by_contig_plant_pathogen_primary.tsv.gz; \
     ! $PY -I $P/plant_family_diet_37.py "$FD"/runs "$FD"/samples.tsv docs/plant_markers_loose_tier/loose_tier_panel.tsv "$FD"/bad 2>/dev/null; }'
ok "the loose-tier panel and the shipped panel table agree on every family" \
  '[ -z "$($PY -I -c "
import csv
a={r[chr(39)+chr(39)] if False else r[\"family_id\"]: r[\"specific\"] for r in csv.DictReader(open(\"docs/plant_markers_loose_tier/loose_tier_panel.tsv\"),delimiter=chr(9)) if r[\"role\"]==\"marker\"}
b={r[\"family_id\"]: r[\"specific\"] for r in csv.DictReader(open(\"resources/plant_pathogen_markers/reference_proteins.tsv\"),delimiter=chr(9)) if r[\"decoy\"]!=\"true\"}
print(\"\".join(k for k in a if (a[k]==\"yes\")!=(b.get(k)==\"true\")))
")" ]'

# ---- (j) addition 2, the Gibbsiella and Brenneria candidates ---------------------------------------------------
AD="$W"/aod; mkdir -p "$AD"
printf 'label\torganism\tstrain\taccession_requested\taccession_used\tproteins\tsha256\tfetched_utc\n' > "$AD"/provenance.tsv
printf 'b_goodwinii_FRB141\tBrenneria goodwinii\tFRB141\tMJLX00000000\tGCA_000000001.1\t10\tx\tnow\n' >> "$AD"/provenance.tsv
MK2=$(awk -F'\t' 'NR>1 && $5!="true"{print $1"|"$8; exit}' resources/plant_pathogen_markers/reference_proteins.tsv)
DC2=$(awk -F'\t' 'NR>1 && $5=="true"{print $1"|"$8; exit}' resources/plant_pathogen_markers/reference_proteins.tsv)
{ printf 'qseqid\tsseqid\tpident\tlength\tqlen\tslen\tqcovhsp\tscovhsp\tevalue\tbitscore\n'
  printf 'b_goodwinii_FRB141|P1\t%s\t72.0\t100\t100\t100\t90.0\t90.0\t1e-40\t200\n' "$MK2"
  printf 'b_goodwinii_FRB141|P2\t%s\t95.0\t100\t100\t100\t95.0\t95.0\t1e-60\t400\n' "$DC2"
  printf 'b_goodwinii_FRB141|P2\t%s\t80.0\t100\t100\t100\t90.0\t90.0\t1e-30\t150\n' "$MK2"
  printf 'b_goodwinii_FRB141|P3\t%s\t55.0\t100\t100\t100\t90.0\t90.0\t1e-20\t120\n' "$MK2"; } | gzip -n > "$AD"/hits.tsv.gz
$PY -I $P/plant_aod_candidates_37.py "$AD"/hits.tsv.gz "$AD"/provenance.tsv \
  resources/plant_pathogen_markers/reference_proteins.tsv $RES/reference_proteins.tsv \
  '{"min_identity":60,"min_query_cover":80,"min_subject_cover":80,"max_evalue":1e-10}' "$AD" 2>/dev/null
ok "a genome protein that a panel marker matches is a candidate, with the marker's family" \
  '[ "$(col "$AD"/aod_candidates.tsv protein P1 decision)" = candidate ] \
   && [ -n "$(col "$AD"/aod_candidates.tsv protein P1 family_id)" ]'
ok "a genome protein whose best hit is a decoy is dropped" '[ -z "$(col "$AD"/aod_candidates.tsv protein P2 decision)" ]'
ok "a hit below 60 % identity is not a candidate" '[ -z "$(col "$AD"/aod_candidates.tsv protein P3 decision)" ]'
ok "host_type and phenotype are reported as not applicable, not as passed" \
  '[ "$(col "$AD"/aod_candidates.tsv protein P1 host_type)" = not_applicable_genome_source ] \
   && [ "$(col "$AD"/aod_candidates.tsv protein P1 phenotype)" = not_applicable_genome_source ]'
ok "the resolved assembly accession is carried into every row" \
  '[ "$(col "$AD"/aod_candidates.tsv protein P1 accession)" = GCA_000000001.1 ]'
ok "without the downloaded genomes the step stops with the instruction, and downloads nothing" \
  '{ $PY -I $P/plant_aod_candidates_37.py "$AD"/hits.tsv.gz "$AD"/nope.tsv \
       resources/plant_pathogen_markers/reference_proteins.tsv $RES/reference_proteins.tsv "{}" "$AD"/x 2>&1 \
     || true; } | grep -q "fetch_aod_genomes.sh --i-approve"'
ok "no rule of patch 37 downloads a genome; only the hand-run script does, with curl and no NCBI datasets" \
  '! grep -qE "datasets |curl |wget " $P/rules/p37_plant_pathogen_check.smk \
   && grep -q "i-approve" scripts/csc/fetch_aod_genomes.sh \
   && grep -q "curl --fail" scripts/csc/fetch_aod_genomes.sh \
   && ! grep -qE "command -v datasets|datasets +(summary|download)" scripts/csc/fetch_aod_genomes.sh'
ok "the four acute oak decline strains of the paper are the ones configured" \
  '[ "$(grep -v "^#" $C/plant_aod_genomes_37.tsv | awk -F"\t" "NR>1{print \$3}" | sort | tr "\n" " ")" = "FRB124 FRB141 FRB97 N78 " ]'

# ---- (h) the shipped files ---------------------------------------------------------------------------------------
ok "every number of patch 37 is free in every other numbering file" \
  '[ "$($PY -I - <<<"
import csv, glob, os
mine = {(r[\"additional_file\"], r[\"number\"]) for r in csv.DictReader((l for l in open(\"'$C'/paper_numbering_patch37.tsv\") if not l.startswith(\"#\")), delimiter=\"\t\")}
clash = set()
for p in glob.glob(\"'$C'/paper_numbering*.tsv\"):
    if os.path.basename(p) == \"paper_numbering_patch37.tsv\" or \".bak\" in p: continue
    clash |= mine & {(r.get(\"additional_file\"), r.get(\"number\")) for r in csv.DictReader((l for l in open(p) if not l.startswith(\"#\")), delimiter=\"\t\")}
print(len(clash))
")" = 0 ]'
ok "the numbers are the next free letters of Additional files 16 and 17" \
  '[ "$(grep -v "^#" $C/paper_numbering_patch37.tsv | awk -F"\t" "NR>1{print \$4}" | tr "\n" " ")" = "S16d S16e S16f S16g S16h S16i S17f S17g S17h S17i S17j S17k " ]'
ok "every target of the rule file has a row in the resources file" \
  '[ -z "$(comm -23 <(grep -o "^rule post_[a-z0-9_]*" $P/rules/p37_plant_pathogen_check.smk | sed "s/^rule //" | sort -u) \
                   <(grep -v "^#" $C/resources_37_plant_check.tsv | cut -f1 | sort -u))" ]'
ok "the rule file adds files only: every declared output is under plant_check_37" \
  '[ "$($PY -I - $P/rules/p37_plant_pathogen_check.smk <<"PYO"
import re, sys
block, bad = False, []
for line in open(sys.argv[1]):
    if re.match(r"^ {4}\w+:", line):
        block = line.strip().startswith("output:")
        continue
    if block and line.strip() and not line.startswith(" " * 8):
        block = False
    if block and "f\"" in line and "P37" not in line:
        bad.append(line.strip())
print(len(bad))
PYO
)" = 0 ]'
ok "the existing panel, its screen and patch 10h/10i are not changed" \
  '[ "$(git diff --name-only -- resources/plant_pathogen_markers scripts/csc/plant_screens.py \
        scripts/csc/rules/plant_screens.smk $P/plant_diet_10h.py $P/plant_trees_10i.py \
        $P/rules/p10h_plant_diet.smk $P/rules/p10i_plant_trees.smk | wc -l)" = 0 ]'
ok "the plant-association panel is not read by patch 37" \
  '! grep -q "plant_association_markers/" $P/plant_ext_screen_37.py $P/plant_panel_check_37.py $P/plant_ext_candidates_37.py'

echo; [ $fail = 0 ] && echo "all checks passed" || { echo "$fail check group(s) failed"; exit 1; }

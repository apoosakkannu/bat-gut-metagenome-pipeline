#!/usr/bin/env bash
# Patch 38c (group B3, toxins and effectors) on built inputs: standard library, no CSC file, no network.
#   (a) the rule: B3 is read off (category, component) plus Anbu's named single proteins and nothing else, a
#       missing category or component stops the run, in_b3 must be yes or no, every row needs a reason, a named
#       row must match the secretion file by name and component, and the six adhesins and enzymes stay out
#   (b) the lens: a VFDB reference takes the lens of its source species through the paper's own two functions, a
#       species the lens table has no row for takes `unknown` and is listed in full in Table S14af instead of
#       stopping the run, and a gene with two lenses is resolved by majority
#   (c) the tables: S14z names both sides of the rule, S14aa holds B3 beside the others and rebuilds B2 and the
#       removed hits, S14ab is per VF name with the bin genera, S14ac splits by lens and adds up, S14ad counts
#       the pathogen species and bins, S14ae lists the seven names' genes with the housekeeping judgement
#   (d) the arithmetic: A + B3 + other virulence + removed + neither + unassigned = the total of S14t, and B3
#       straddling B2 and the removed hits is reported rather than hidden
#   (38d) the lens step reads the set's species-to-lens table, and S14ad names its two sums as sums beside the
#       distinct counts, lists the species in both host groups and checks that their hits are the whole gap
#   (e) what is shipped: the rule file, the review file, numbering, resources, and that patches 38 and 38b and
#       their files are not touched
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
S=$P/vfdb_effectors_38c.py
S38=$P/vfdb_categories_38.py
S38B=$P/vfdb_secretion_38b.py
C=config/csc/post
G=$C/vfdb_category_groups.tsv
SEC=$C/vfdb_secretion_systems.tsv
R=$C/vfdb_b3_rule.tsv
RV=$C/vfdb_surface_gene_review.tsv
N=$C/paper_numbering_patch38c.tsv
SMK=$P/rules/p38c_vfdb_effectors.smk
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- the fixture database ----------------------------------------------------------------------------------------
# `>vfdb~~~<id>~~~<gene>~~~ (<gene>) <product> [<VF name> (VF####) - <category> (VFC####)] [<source species>]`
vf() { printf '>vfdb~~~%s~~~%s~~~ (%s) %s [%s (VF%s) - %s (%s)] [%s]\nACGT\n' \
       "$1" "$2" "$1" "$7" "$3" "$4" "$5" "$6" "$8"; }
{ vf hlyA AA1 HlyA 0006 Exotoxin VFC0235 'alpha-hemolysin' 'Escherichia coli'
  vf stx2 AA2 Stx 0007 Exotoxin VFC0235 'Shiga toxin 2 subunit A' 'Escherichia coli'
  vf sipB AA3 TTSS 0004 'Effector delivery system' VFC0086 'translocation machinery protein' 'Salmonella enterica'
  vf sseF AA4 'TTSS-2 secreted effectors' 0008 'Effector delivery system' VFC0086 'secreted effector SseF' 'Salmonella enterica'
  vf hcp  AA5 T6SS 0002 'Effector delivery system' VFC0086 'type VI secretion tube protein Hcp' 'Escherichia coli'
  vf vgrG AA6 'T6SS secreted effectors' 0009 'Effector delivery system' VFC0086 'secreted effector VgrG' 'Escherichia coli'
  vf toxB AA7 ToxB 0010 'Effector delivery system' VFC0086 'toxin B' 'Escherichia coli'
  vf intimin AC1 Intimin 0016 'Effector delivery system' VFC0086 'intimin adhesin' 'Escherichia coli'
  vf fimA AA8 Fim 0011 Adherence VFC0001 'type 1 fimbrial subunit' 'Escherichia coli'
  vf acrA AA9 AcrAB 0568 'Antimicrobial activity/Competitive advantage' VFC0325 'efflux pump subunit' 'Escherichia coli'
  vf cpsA AB1 Capsule 0012 'Immune modulation' VFC0258 'undecaprenyl pyrophosphate synthase' 'Enterococcus faecalis'
  vf wza  AB2 Capsule 0012 'Immune modulation' VFC0258 'capsule export protein' 'Enterococcus faecalis'
  vf kpsD AB3 'K1 capsule' 0013 'Immune modulation' VFC0258 'capsule export protein' 'Escherichia coli'
  vf traJ AB4 TraJ 0014 'Immune modulation' VFC0258 'transfer operon regulator' 'Escherichia coli'
  # two reference sequences of one gene with two different source species, so the lens has to be resolved
  vf espZ AB5 'TTSS secreted effectors' 0015 'Effector delivery system' VFC0086 'secreted effector EspZ' 'Escherichia coli'
  vf espZ AB6 'TTSS secreted effectors' 0015 'Effector delivery system' VFC0086 'secreted effector EspZ' 'Yersinia pestis'
  vf espZ AB7 'TTSS secreted effectors' 0015 'Effector delivery system' VFC0086 'secreted effector EspZ' 'Yersinia pestis'; } > "$W"/vfdb.fa
{ printf 'genus\tspecies\tdatabases\tproposed_lens\treasoning\tsource_status\tcitations\n'
  printf 'Escherichia\tEscherichia coli\tvfdb\tshared\tr\ts\tc\n'
  printf 'Salmonella\tSalmonella enterica\tvfdb\thuman\tr\ts\tc\n'
  printf 'Yersinia\tYersinia pestis\tvfdb\tanimal\tr\ts\tc\n'
  printf 'Enterococcus\tEnterococcus faecalis\tvfdb\tunknown\tr\ts\tc\n'; } > "$W"/species_lens.tsv
{ printf 'vf_name\tfamily\tcomponent\treferences\tgenes\texclude_from_b2\tdecided_by\treason\n'
  printf 'TTSS\tt3ss\tapparatus\t1\t1\tno\tnot_yet_decided\ttype III machine\n'
  printf 'TTSS-2 secreted effectors\tt3ss\tsecreted_effector\t1\t1\tno\tnot_yet_decided\ttype III effectors\n'
  printf 'TTSS secreted effectors\tt3ss\tsecreted_effector\t3\t1\tno\tnot_yet_decided\ttype III effectors\n'
  printf 'T6SS\tt6ss\tapparatus\t1\t1\tyes\tanbu\ttype VI machine\n'
  printf 'T6SS secreted effectors\tt6ss\tsecreted_effector\t1\t1\tyes\tanbu\ttype VI effectors, removed with the family in patch 38b\n'
  for n in ToxB Exolysin 'Lymphostatin/LifA' 'Efa-1/LifA' CpnT Sat Vat Pet EspC EspP Pic Tsh \
           Intimin YadA LigA 'IgA1 protease' LasA LasB; do
    printf '%s\tnot_a_secretion_system\tsingle_protein\t1\t1\tno\tnot_yet_decided\ta single protein\n' "$n"
  done; } > "$W"/sec.tsv
SET38='{"groups_tsv":"'$G'","group_b":"B","top_group_b_genes":10,"expected":{}}'
$PY -I $S38 genes "$W"/vfdb.fa $G "$SET38" "$W"/p38 > "$W"/p38.log 2>&1
GC="$W"/p38/vfdb_gene_categories.tsv
SETB='{"groups_tsv":"'$G'","secretion_tsv":"'$W'/sec.tsv","group_b":"B","split_category":"Effector delivery system","top_b2_genes":10,"candidate_min_animals":1,"max_genera":12,"expected":{}}'
$PY -I $S38B names "$W"/vfdb.fa $GC "$W"/sec.tsv "$SETB" "$W"/p38b > "$W"/p38b.log 2>&1
VF="$W"/p38b/vfdb_gene_vf_names.tsv
{ printf 'vf_name\tgene\thousekeeping\tfunction_class\tfunction\tdecided_by\treason\n'
  printf 'Capsule\tcpsA\tyes\thousekeeping\tundecaprenyl pyrophosphate synthase (UppS)\tanbu\tAnbu example\n'
  printf 'Capsule\twza\tno\tdedicated_virulence\tcapsule export\tresi\tcapsule only\n'
  printf 'TraJ\ttraJ\tno\tplasmid_conjugation\ttransfer operon regulator\tresi\tconjugation, not virulence\n'
  printf 'LPS\tgalE\tyes\thousekeeping\tUDP-glucose 4-epimerase\tresi\tnot in this fixture database\n'; } > "$W"/review.tsv
SET='{"groups_tsv":"'$G'","secretion_tsv":"'$W'/sec.tsv","b3_rule_tsv":"'$R'","review_tsv":"'$W'/review.tsv","group_b":"B","split_category":"Effector delivery system","top_b3_genes":10,"max_genera":12,"review_vf_names":["Capsule","K1 capsule","Ibes","AslA","LPS","Vi antigen","TraJ"],"combined_calls":["established","emerging"],"pathogen_calls":["established","emerging"],"pathogen_host_groups":["human","animal"],"expected":{"hits":16}}'

# ---- (a) and (b) the rule and the lens ---------------------------------------------------------------------------
$PY -I $S lens "$W"/vfdb.fa $GC $VF "$W"/species_lens.tsv $R "$W"/review.tsv "$SET" "$W"/m > "$W"/lens.log 2>&1
M="$W"/m/vfdb_gene_lens.tsv
OUT=in_b3 ok "B3 takes the Exotoxin category whole and the Effector delivery system effectors" \
  '[ "$(row $M gene=hlyA)" = yes ] && [ "$(row $M gene=stx2)" = yes ] && [ "$(row $M gene=sseF)" = yes ] \
   && [ "$(row $M gene=vgrG)" = yes ] && [ "$(row $M gene=espZ)" = yes ]'
OUT=in_b3 ok "the machine, the unnamed single protein and every other category stay out of B3" \
  '[ "$(row $M gene=sipB)" = no ] && [ "$(row $M gene=hcp)" = no ] && [ "$(row $M gene=intimin)" = no ] \
   && [ "$(row $M gene=fimA)" = no ] && [ "$(row $M gene=acrA)" = no ] && [ "$(row $M gene=cpsA)" = no ] \
   && [ "$(row $M gene=kpsD)" = no ]'
OUT=in_b3 ok "a named secreted toxin among the single proteins is in B3, and an adhesin single protein is not" \
  '[ "$(row $M gene=toxB)" = yes ] && [ "$(row $M gene=intimin)" = no ]'
OUT=b3_rule_is_named ok "the table says which decisions came from a named row and which from the category rule" \
  '[ "$(row $M gene=toxB)" = yes ] && [ "$(OUT=b3_rule_vf_name row $M gene=toxB)" = ToxB ] \
   && [ "$(row $M gene=intimin)" = no ] && [ "$(row $M gene=hlyA)" = no ] \
   && [ "$(row $M gene=sseF)" = no ]'
OUT=b3_decided_by ok "a named row carries Anbu's own decision and its reason" \
  '[ "$(row $M gene=toxB)" = anbu ] \
   && [ -n "$(OUT=b3_reason row $M gene=toxB)" ] \
   && [ "$(OUT=b3_reason row $M gene=toxB)" != "$(OUT=b3_reason row $M gene=intimin)" ]'
OUT=b3_rule_component ok "a category decided whatever the component is matches through the * row" \
  '[ "$(row $M gene=hlyA)" = "*" ] && [ "$(row $M gene=sseF)" = secreted_effector ] \
   && [ "$(row $M gene=intimin)" = single_protein ]'
OUT=lens ok "a VFDB reference takes the lens of its source species, through the paper's own lens table" \
  '[ "$(row $M gene=hlyA)" = shared ] && [ "$(row $M gene=sipB)" = human ] && [ "$(row $M gene=cpsA)" = unknown ]'
OUT=lens ok "a gene whose references carry two lenses takes the lens of the most references" \
  '[ "$(row $M gene=espZ)" = animal ] && [ "$(OUT=lens_basis row $M gene=espZ)" = majority ] \
   && [ "$(OUT=lens_all row $M gene=espZ)" = "animal=2;shared=1" ] \
   && [ "$(OUT=lens_ambiguous row $M gene=espZ)" = yes ]'
ok "no VFDB gene can carry a plant or a generic lens, and the script says the vocabulary is the species one" \
  '! awk -F"\t" "NR>1{print \$11}" $M | grep -qE "^(plant|generic)$" \
   && grep -q "human / animal / shared / unknown" $S'
# a source species the lens table has no row for: espZ keeps one lensed reference and two without, sipB and
# sseF lose their only one, so both kinds of gene are in the fixture
sed -e 's/\[Yersinia pestis\]/[Nocardia nowhere]/' -e 's/\[Salmonella enterica\]/[Nocardia elsewhere]/' \
  "$W"/vfdb.fa > "$W"/vfdb_badsp.fa
$PY -I $S lens "$W"/vfdb_badsp.fa $GC $VF "$W"/species_lens.tsv $R "$W"/review.tsv "$SET" "$W"/mbad \
  > "$W"/mbad.log 2>&1
MB="$W"/mbad/vfdb_gene_lens.tsv; NL="$W"/mbad/vfdb_species_no_lens.tsv
ok "a source species the lens table has no row for does not stop the run" '[ -s "$MB" ] && [ -s "$NL" ]'
OUT=lens ok "its references take the lens unknown, the label the lens table itself uses for a species it cannot place" \
  '[ "$(OUT=lens row $MB gene=sipB)" = unknown ] && [ "$(OUT=lens row $MB gene=sseF)" = unknown ] \
   && [ "$(OUT=lens row $MB gene=espZ)" = unknown ] \
   && [ "$(OUT=lens_all row $MB gene=espZ)" = "unknown=2;shared=1" ]'
OUT=lens_from ok "lens_from keeps a gene with no lensed reference apart from one that mixes the two kinds" \
  '[ "$(row $MB gene=sipB)" = no_species_lens ] && [ "$(row $MB gene=espZ)" = both ] \
   && [ "$(row $MB gene=hlyA)" = species_lens_table ] \
   && [ "$(OUT=references_without_a_species_lens row $MB gene=espZ)" = 2 ]'
OUT=references ok "every such species is listed with its reference sequences, in full, with a total row" \
  '[ "$(row $NL "row_type=species|species=Nocardia nowhere")" = 2 ] \
   && [ "$(row $NL "row_type=species|species=Nocardia elsewhere")" = 2 ] \
   && [ "$(row $NL row_type=total)" = 4 ] \
   && [ "$(OUT=genes row $NL row_type=total)" = 3 ] \
   && [ "$(OUT=gene_names row $NL "row_type=species|species=Nocardia elsewhere")" = "sipB;sseF" ]'
ok "the lens step prints the total rather than reporting the first five species" \
  'grep -q "4 of 17 reference sequences" "$W"/mbad.log && grep -q "vfdb_species_no_lens.tsv" "$W"/mbad.log'
ok "the species with a lens are not in that list" '! awk -F"\t" "NR>1" $NL | grep -qE "Escherichia|Enterococcus"'
ok "the main fixture, whose species all have a lens, writes the list empty with a total of 0" \
  '[ "$(OUT=references row "$W"/m/vfdb_species_no_lens.tsv row_type=total)" = 0 ]'
grep -v '^Exotoxin' $R > "$W"/rule_missing.tsv
ok "a category with no row in the rule file stops the run instead of being grouped silently" \
  '! $PY -I $S lens "$W"/vfdb.fa $GC $VF "$W"/species_lens.tsv "$W"/rule_missing.tsv "$W"/review.tsv "$SET" \
      "$W"/bad2 > "$W"/bad2.log 2>&1 && grep -q "has no row for category" "$W"/bad2.log'
sed 's/^Exotoxin\t\*\t\tyes/Exotoxin\t*\t\tmaybe/' $R > "$W"/rule_maybe.tsv
ok "in_b3 must be yes or no" \
  '! $PY -I $S lens "$W"/vfdb.fa $GC $VF "$W"/species_lens.tsv "$W"/rule_maybe.tsv "$W"/review.tsv "$SET" \
      "$W"/bad3 > "$W"/bad3.log 2>&1 && grep -q "not yes or no" "$W"/bad3.log'
sed 's/\tsingle_protein\tToxB\t/\tsingle_protein\tToxC\t/' $R > "$W"/rule_badname.tsv
ok "a named row for a virulence factor the secretion file does not hold stops the run" \
  '! $PY -I $S lens "$W"/vfdb.fa $GC $VF "$W"/species_lens.tsv "$W"/rule_badname.tsv "$W"/review.tsv "$SET" \
      "$W"/bad5 > "$W"/bad5.log 2>&1 && grep -q "does not list it" "$W"/bad5.log'
sed 's/\tsingle_protein\tToxB\t/\tapparatus\tToxB\t/' $R > "$W"/rule_badcomp.tsv
ok "a named row under a component the secretion file does not file that name under stops the run" \
  '! $PY -I $S lens "$W"/vfdb.fa $GC $VF "$W"/species_lens.tsv "$W"/rule_badcomp.tsv "$W"/review.tsv "$SET" \
      "$W"/bad6 > "$W"/bad6.log 2>&1 && grep -q "files it as" "$W"/bad6.log'
awk -F'\t' 'BEGIN{OFS="\t"} /^#/{print;next} $3=="ToxB"{$6=""} {print}' $R > "$W"/rule_noreason.tsv
ok "a rule row with no reason stops the run, named or not" \
  '! $PY -I $S lens "$W"/vfdb.fa $GC $VF "$W"/species_lens.tsv "$W"/rule_noreason.tsv "$W"/review.tsv "$SET" \
      "$W"/bad7 > "$W"/bad7.log 2>&1 && grep -q "carries no reason" "$W"/bad7.log'
sed 's/^Capsule\tcpsA/Nonesuch\tcpsA/' "$W"/review.tsv > "$W"/review_bad.tsv
ok "a review row under a name that is not one of the seven stops the run" \
  '! $PY -I $S lens "$W"/vfdb.fa $GC $VF "$W"/species_lens.tsv $R "$W"/review_bad.tsv "$SET" "$W"/bad4 \
      > "$W"/bad4.log 2>&1 && grep -q "is not one of the review names" "$W"/bad4.log'
SF="$W"/m/vfdb_surface_genes.tsv
OUT=references ok "the genes of the seven review names come from the database, with their header description" \
  '[ "$(row $SF "vf_name=Capsule|gene=cpsA")" = 1 ] && [ "$(row $SF "vf_name=TraJ|gene=traJ")" = 1 ] \
   && [ "$(OUT=header_description row $SF "vf_name=Capsule|gene=cpsA")" = "undecaprenyl pyrophosphate synthase" ]'
ok "no gene of a name outside the seven is listed there" '! awk -F"\t" "NR>1" $SF | grep -qE "hlyA|sipB|fimA"'
ok "nothing in the script downloads anything" '! grep -nE "urllib|requests|curl |wget |https?://" $S'

# ---- the rest of the fixture -------------------------------------------------------------------------------------
{ printf 'sample\truns\tstudy\tspecies\tdiet\n'
  printf 'A1\tSRR1\tP1\tsp1\tfruit\nA2\tA2\tP1\tsp2\tnectar\nA3\tA3\tP1\tsp3\tinsect\n'; } > "$W"/samples.tsv
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tfruit\tplant\t200\tyes\tyes\tyes\nA2\tP1\tsp2\tnectar\tplant\t100\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tinsect\t50\tyes\tyes\tyes\n'; } > "$W"/by_animal.tsv
for x in A1:200000000 A2:100000000 A3:50000000; do
  mkdir -p "$W"/samples/${x%%:*}; printf 'run\ttotal_bp\tcontigs\n%s\t%s\t1\n' ${x%%:*} ${x#*:} > "$W"/samples/${x%%:*}/summary.tsv; done
{ printf 'bin_id\trun_accession\tbin\tgtdb_genus\tgtdb_species\n'
  printf 'SRR1__bin.1\tSRR1\tbin.1\tEscherichia\tEscherichia coli\n'
  printf 'A2__bin.1\tA2\tbin.1\tSalmonella\tSalmonella enterica\n'
  printf 'A3__bin.1\tA3\tbin.1\tBacteroides\tBacteroides sp.\n'; } > "$W"/s4.tsv
{ printf 'bin_id\trun_accession\n'; printf 'SRR1__bin.1\tSRR1\nA2__bin.1\tA2\nA3__bin.1\tA3\n'; } > "$W"/lens_by_bin.tsv
{ printf 'bin_id\tncbi_taxid\tncbi_name\tgtdb_genus\tgtdb_species\tgtdb_only\treason_unmatched\n'
  printf 'SRR1__bin.1\t562\tEscherichia coli\tEscherichia\tEscherichia coli\tno\t\n'
  printf 'A2__bin.1\t28901\tSalmonella enterica\tSalmonella\tSalmonella enterica\tno\t\n'
  printf 'A3__bin.1\t\t\tBacteroides\tBacteroides sp.\tyes\tno NCBI species\n'; } > "$W"/map.tsv
{ printf 'taxid\tncbi_name\tcombined_call\n'; printf '562\tEscherichia coli\testablished\n'
  printf '28901\tSalmonella enterica\testablished\n9999\tNowhere absentis\temerging\n'; } > "$W"/s12bf.tsv
{ printf 'species\ttaxid\thost_group\tcall\n'; printf 'Escherichia coli\t562\tanimal\testablished\n'
  printf 'Erwinia amylovora\t8888\tplant\testablished\n'; } > "$W"/s12bh.tsv
# hits: 16 in all. B3 = hlyA, stx2, sseF, vgrG, espZ, espZ and toxB (a named row) = 7
{ printf 'run_accession\tcontig\tbin\tvfdb_genes\tvfdb_genes_bacteria_only\n'
  printf 'SRR1\tc1\tbin.1\thlyA;stx2;sipB;hcp;fimA\thlyA;stx2;sipB;hcp;fimA\n'
  printf 'SRR1\tc2\t\tvgrG;toxB;espZ;intimin\tvgrG;toxB;espZ;intimin\n'
  printf 'A2\tc3\tbin.1\tsseF;espZ;acrA\tsseF;espZ;acrA\n'
  printf 'A3\tc4\tbin.1\tcpsA;wza;kpsD;traJ\tcpsA;wza;kpsD;traJ\n'; } > "$W"/lens_contigs.tsv
{ printf 'row_type\tcategory\thits\n'; printf "category\tAdherence\t1\ntotal\tall categories\t16\n"; } > "$W"/s14t.tsv
O="$W"/out
$PY -I $S tables "$W"/lens_contigs.tsv $GC $VF $M $SF "$W"/m/vfdb_species_no_lens.tsv $R "$W"/s14t.tsv "$W"/s4.tsv "$W"/map.tsv \
   "$W"/lens_by_bin.tsv "$W"/s12bf.tsv "$W"/s12bh.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples \
   "$SET" "$O" > "$W"/tables.log 2>&1
Z=$O/vfdb_b3_membership.tsv; AA=$O/vfdb_group_b3.tsv; AB=$O/vfdb_b3_vf_names.tsv
AC=$O/vfdb_b3_by_lens.tsv; AD=$O/vfdb_b3_pathogen_species.tsv; AE=$O/vfdb_surface_gene_review.tsv
AF=$O/vfdb_species_without_lens.tsv

# ---- (c) S14z: both sides of the rule ----------------------------------------------------------------------------
OUT=in_b3 ok "S14z carries the rule file's own rows, so the rule can be read off the table" \
  '[ "$(row $Z "row_type=rule|category=Exotoxin")" = yes ] \
   && [ "$(row $Z "row_type=rule|category=Effector delivery system|component=apparatus")" = no ] \
   && [ "$(row $Z "row_type=rule|category=Effector delivery system|component=secreted_effector")" = yes ]'
OUT=in_b3 ok "S14z names every virulence factor of the two B categories, in B3 and out of it, with the reason" \
  '[ "$(row $Z "row_type=vf_name|vf_name=HlyA")" = yes ] \
   && [ "$(row $Z "row_type=vf_name|vf_name=TTSS-2 secreted effectors")" = yes ] \
   && [ "$(row $Z "row_type=vf_name|vf_name=TTSS")" = no ] \
   && [ "$(row $Z "row_type=vf_name|vf_name=ToxB")" = yes ] \
   && [ "$(row $Z "row_type=vf_name|vf_name=Intimin")" = no ] \
   && [ "$(row $Z "row_type=vf_name|vf_name=Capsule")" = no ]'
OUT=in_b3 ok "S14z carries the twelve named rows of the rule file as rows of their own" \
  '[ "$(awk -F"\t" "\$1==\"named_rule\"" $Z | wc -l)" = 12 ] \
   && [ "$(row $Z "row_type=named_rule|vf_name=ToxB")" = yes ] \
   && [ "$(awk -F"\t" "\$1==\"named_rule\" && \$5!=\"anbu\"" $Z | wc -l)" = 0 ]'
OUT=header_description ok "the database's own description stands beside a named row that the file holds" \
  '[ "$(row $Z "row_type=named_rule|vf_name=ToxB")" = "toxin B" ]'
ok "no name Anbu left out has a named row" \
  '! awk -F"\t" "\$1==\"named_rule\"{print \$7}" $Z | grep -qxE "Intimin|YadA|LigA|IgA1 protease|LasA|LasB"'
ok "every virulence-factor row of S14z carries a non-empty reason" \
  '[ "$(awk -F"\t" "\$1==\"vf_name\" && \$6==\"\"" $Z | wc -l)" = 0 ]'
ok "no group A or neither name is in S14z" '! awk -F"\t" "\$1==\"vf_name\"" $Z | grep -qE "\bFim\b|AcrAB"'

# ---- (c) S14aa: the groups ---------------------------------------------------------------------------------------
OUT=hits ok "B3 is 7 hits: two exotoxins, two type III effectors, the type VI effector and the named ToxB" \
  '[ "$(row $AA "row_type=group|group=B3")" = 7 ]'
OUT=hits ok "the other groups are A 1, other virulence 6, removed 1 and neither 1" \
  '[ "$(row $AA "row_type=group|group=A")" = 1 ] \
   && [ "$(row $AA "row_type=group|group=other_virulence")" = 6 ] \
   && [ "$(row $AA "row_type=group|group=removed_secretion_system")" = 1 ] \
   && [ "$(row $AA "row_type=group|group=neither")" = 1 ]'
OUT=value ok "the groups add up to the 16 of S14t and to the expected count" \
  '[ "$(row $AA "row_type=check|item=hits_total")" = 16 ] \
   && [ "$(OUT=agrees row $AA "row_type=check|item=hits_total")" = yes ] \
   && [ "$(OUT=agrees row $AA "row_type=check|item=hits_total_vs_expected")" = yes ]'
OUT=value ok "B3 straddles B2 and the removed hits, and the table says which side each hit is on" \
  '[ "$(row $AA "row_type=check|item=b3_is_a_subset_of_b2")" = no ] \
   && [ "$(row $AA "row_type=check|item=b3_hits_inside_b2")" = 6 ] \
   && [ "$(row $AA "row_type=check|item=b3_hits_inside_the_removed_secretion_systems")" = 1 ]'
OUT=value ok "patch 38b's B2 and removed hits are rebuilt from their two pieces" \
  '[ "$(row $AA "row_type=check|item=b2_rebuilt")" = 12 ] \
   && [ "$(row $AA "row_type=check|item=removed_rebuilt")" = 2 ]'
OUT=value ok "the check row counts only the single proteins that stay out, not the named secreted toxins" \
  '[ "$(row $AA "row_type=check|item=single_protein_hits_left_out_of_b3")" = 1 ] \
   && [ "$(row $AA "row_type=check|item=single_protein_genes_left_out_of_b3")" = 1 ] \
   && [ "$(row $AA "row_type=check|item=b3_hits_from_named_single_proteins")" = 1 ]'
OUT=value ok "the named rows that no hit falls on are counted, so a decision that changes nothing is visible" \
  '[ "$(row $AA "row_type=check|item=named_rule_rows_with_no_hit")" = 11 ]'
OUT=value ok "the animals with a B3 hit and the B3 gene names are reported" \
  '[ "$(row $AA "row_type=check|item=animals_with_a_b3_hit")" = 2 ] \
   && [ "$(row $AA "row_type=check|item=b3_genes")" = 6 ]'
OUT=per_mb_max ok "hits per Mb over every animal: B3 max is A1 with 5 hits over 200 Mb = 0.025" \
  '[ "$(row $AA "row_type=group|group=B3")" = 0.025 ]'
OUT=label ok "which part of the rule the B3 hits come from is written out, the named rows on their own line" \
  '[ "$(OUT=hits row $AA "row_type=b3_source|label=Exotoxin")" = 2 ] \
   && [ "$(OUT=hits row $AA "row_type=b3_source|label=Effector delivery system (secreted_effector)")" = 4 ] \
   && [ "$(OUT=hits row $AA "row_type=b3_source|label=Effector delivery system (single_protein)")" = 1 ]'
OUT=gene ok "the ten most frequent B3 genes carry their virulence factor, category and lens" \
  '[ "$(row $AA "row_type=top_b3_gene|rank=1")" = espZ ] \
   && [ "$(OUT=lens row $AA "row_type=top_b3_gene|rank=1")" = animal ] \
   && [ "$(OUT=hits row $AA "row_type=top_b3_gene|rank=1")" = 2 ]'
ok "no gene outside B3 is in the B3 top list, and the named ToxB is in it" \
  '! awk -F"\t" "\$1==\"top_b3_gene\"" $AA | grep -qE "sipB|hcp|intimin|fimA|cpsA" \
   && awk -F"\t" "\$1==\"top_b3_gene\"" $AA | grep -q "toxB"'

# ---- (c) S14ab: per virulence-factor name ------------------------------------------------------------------------
OUT=hits ok "S14ab is one row per B3 virulence factor with its hits" \
  '[ "$(row $AB vf_name=HlyA)" = 1 ] && [ "$(row $AB "vf_name=TTSS secreted effectors")" = 2 ] \
   && [ "$(row $AB "vf_name=T6SS secreted effectors")" = 1 ]'
OUT=bin_genera ok "the GTDB genera of the bins carrying the name are reported, as in Table S14x" \
  '[ "$(row $AB vf_name=HlyA)" = "Escherichia=1" ] \
   && [ "$(row $AB "vf_name=TTSS-2 secreted effectors")" = "Salmonella=1" ] \
   && [ "$(row $AB "vf_name=T6SS secreted effectors")" = "no bin" ]'
OUT=in_b2_or_removed ok "each B3 name says whether it sits in B2 or among the removed secretion systems" \
  '[ "$(row $AB "vf_name=T6SS secreted effectors")" = removed_secretion_system ] \
   && [ "$(row $AB vf_name=HlyA)" = B2 ]'
ok "S14ab holds the six B3 virulence factors with a hit, ToxB among them and no name that is out of B3" \
  '[ "$(awk -F"\t" "NR>1" $AB | wc -l)" = 6 ] \
   && [ -n "$(OUT=hits row $AB vf_name=ToxB)" ] \
   && ! awk -F"\t" "NR>1{print \$2}" $AB | grep -qxE "Intimin|TTSS|T6SS|Capsule"'

# ---- (c) S14ac: the host lens ------------------------------------------------------------------------------------
OUT=hits ok "B3 splits by the lens of the reference gene: shared 4, animal 2, human 1" \
  '[ "$(row $AC "row_type=lens|lens=shared")" = 4 ] && [ "$(row $AC "row_type=lens|lens=animal")" = 2 ] \
   && [ "$(row $AC "row_type=lens|lens=human")" = 1 ] && [ "$(row $AC "row_type=lens|lens=unknown")" = 0 ]'
OUT=agrees ok "the lenses add up to the B3 total" \
  '[ "$(row $AC "row_type=check|item=lenses_add_up_to_b3")" = yes ] \
   && [ "$(OUT=value row $AC "row_type=check|item=lenses_add_up_to_b3")" = 7 ]'
OUT=hits ok "plant and generic are written as rows of their own with 0 hits and the reason" \
  '[ "$(row $AC "row_type=lens|lens=plant")" = 0 ] && [ "$(row $AC "row_type=lens|lens=generic")" = 0 ] \
   && [ -n "$(OUT=note row $AC "row_type=lens|lens=plant")" ]'
ok "the plant and generic rows say why a VFDB hit cannot carry them" \
  'awk -F"\t" "\$1==\"lens\" && \$2==\"plant\"" $AC | grep -q "PHI-base host label"'
OUT=gene ok "each lens carries its own ten most frequent genes" \
  '[ "$(row $AC "row_type=top_gene|lens=animal|rank=1")" = espZ ] \
   && [ "$(row $AC "row_type=top_gene|lens=human|rank=1")" = sseF ]'

OUT=hits ok "each lens is given over every counted hit as well, so the share of all hits can be read" \
  '[ "$(row $AC "row_type=lens_all_hits|lens=unknown")" = 2 ] \
   && [ "$(OUT=share_of_all_hits_pct row $AC "row_type=lens_all_hits|lens=unknown")" = 12.50 ] \
   && [ "$(row $AC "row_type=lens_all_hits|lens=shared")" = 10 ]'
OUT=value ok "the share of all hits and of the B3 hits that carry the lens unknown are check rows of their own" \
  '[ "$(row $AC "row_type=check|item=unknown_share_of_all_hits_pct")" = 12.50 ] \
   && [ "$(row $AC "row_type=check|item=unknown_share_of_b3_hits_pct")" = 0.00 ] \
   && [ "$(row $AC "row_type=check|item=b3_hits_on_a_gene_with_no_lensed_reference")" = 0 ]'

# ---- (c) S14af: the species with no lens --------------------------------------------------------------------------
OUT=value ok "with every species lensed, S14af is empty and the agreement with Tables S14k and S14l is yes" \
  '[ "$(row $AF "row_type=check|item=species_without_a_lens")" = 0 ] \
   && [ "$(row $AF "row_type=check|item=hits_on_a_gene_with_no_lensed_reference")" = 0 ] \
   && [ "$(OUT=agrees row $AF "row_type=check|item=hits_on_a_gene_with_no_lensed_reference")" = yes ]'
# the same tables over the fixture whose species have no lens, so the hits of such a species are checked
$PY -I $S tables "$W"/lens_contigs.tsv $GC $VF $MB "$W"/mbad/vfdb_surface_genes.tsv \
   "$W"/mbad/vfdb_species_no_lens.tsv $R "$W"/s14t.tsv "$W"/s4.tsv "$W"/map.tsv \
   "$W"/lens_by_bin.tsv "$W"/s12bf.tsv "$W"/s12bh.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples \
   "$SET" "$W"/out3 > "$W"/tables3.log 2>&1
AF3="$W"/out3/vfdb_species_without_lens.tsv; AC3="$W"/out3/vfdb_b3_by_lens.tsv
OUT=hits ok "S14af joins the hits of the database's gene names onto every species with no lens" \
  '[ "$(row $AF3 "row_type=species|species=Nocardia nowhere")" = 2 ] \
   && [ "$(row $AF3 "row_type=species|species=Nocardia elsewhere")" = 2 ] \
   && [ "$(row $AF3 row_type=total)" = 4 ]'
OUT=b3_hits ok "and their B3 hits with the share of B3, so the usefulness of the lens split can be judged" \
  '[ "$(row $AF3 "row_type=species|species=Nocardia nowhere")" = 2 ] \
   && [ "$(row $AF3 "row_type=species|species=Nocardia elsewhere")" = 1 ] \
   && [ "$(row $AF3 row_type=total)" = 3 ] \
   && [ "$(OUT=share_of_b3_hits_pct row $AF3 row_type=total)" = 42.86 ]'
OUT=genes_with_a_hit ok "the gene names of a species and the ones with a hit are both given" \
  '[ "$(row $AF3 "row_type=species|species=Nocardia elsewhere")" = 2 ] \
   && [ "$(OUT=genes row $AF3 "row_type=species|species=Nocardia elsewhere")" = 2 ]'
OUT=value ok "a hit on a gene with no lensed reference is reported as a difference, because S14k and S14l stop on it" \
  '[ "$(row $AF3 "row_type=check|item=hits_on_a_gene_with_no_lensed_reference")" = 2 ] \
   && [ "$(OUT=agrees row $AF3 "row_type=check|item=hits_on_a_gene_with_no_lensed_reference")" = no ] \
   && [ "$(row $AF3 "row_type=check|item=b3_hits_on_a_gene_with_no_lensed_reference")" = 1 ] \
   && [ "$(row $AF3 "row_type=check|item=b3_hits_on_a_gene_of_both_kinds")" = 2 ] \
   && grep -q "DIFFERENCE hits_on_a_gene_with_no_lensed_reference" "$W"/tables3.log'
OUT=hits ok "those hits carry the lens unknown in S14ac, so the two tables tell the same story" \
  '[ "$(row $AC3 "row_type=lens|lens=unknown")" = 3 ] \
   && [ "$(OUT=value row $AC3 "row_type=check|item=unknown_share_of_b3_hits_pct")" = 42.86 ]'

# ---- (c) S14ad: the pathogen species -----------------------------------------------------------------------------
OUT=species_with_bins ok "the denominator is the counted species with at least one analysed bin" \
  '[ "$(row $AD "row_type=host_group|host_group=human")" = 2 ] \
   && [ "$(row $AD "row_type=host_group|host_group=animal")" = 1 ]'
OUT=species_with_a_b3_hit ok "the species whose bins carry at least one B3 hit are counted per host group" \
  '[ "$(row $AD "row_type=host_group|host_group=human")" = 2 ] \
   && [ "$(row $AD "row_type=host_group|host_group=animal")" = 1 ]'
OUT=bins_with_a_b3_hit ok "and the bins of those species, per host group and per species" \
  '[ "$(row $AD "row_type=host_group|host_group=human")" = 2 ] \
   && [ "$(row $AD "row_type=species|host_group=human|taxid=562")" = 1 ] \
   && [ "$(row $AD "row_type=species|host_group=human|taxid=28901")" = 1 ]'
OUT=hits ok "a species with no bin is left out, and the hits per species are the B3 hits on its bins" \
  '[ "$(row $AD "row_type=species|host_group=human|taxid=562")" = 2 ] \
   && [ "$(row $AD "row_type=species|host_group=human|taxid=28901")" = 2 ] \
   && [ -z "$(row $AD "row_type=species|taxid=9999")" ]'
OUT=value ok "a B3 hit on an unbinned contig cannot reach a species, and the check row says so with both numbers" \
  '[ "$(row $AD "row_type=check|item=b3_hits_on_those_bins")" = 4 ] \
   && [ "$(row $AD "row_type=check|item=b3_hits_on_those_bins_summed_per_host_group")" = 6 ] \
   && [ "$(row $AD "row_type=check|item=b3_hits_total")" = 7 ]'
ok "no plant species is counted: only the host groups of the settings are read" \
  '! awk -F"\t" "NR>1" $AD | grep -q "Erwinia"'
# patch 38d: E. coli (562) is a counted human AND animal pathogen of the fixture, so it has two species rows
OUT=value ok "38d: the two sums are named as sums and the distinct counts stand beside them" \
  '[ "$(row $AD "row_type=check|item=species_with_bins_summed_over_host_groups")" = 3 ] \
   && [ "$(row $AD "row_type=check|item=species_with_bins_distinct")" = 2 ] \
   && [ "$(row $AD "row_type=check|item=species_with_a_b3_hit_summed_over_host_groups")" = 3 ] \
   && [ "$(row $AD "row_type=check|item=species_with_a_b3_hit_distinct")" = 2 ] \
   && [ "$(row $AD "row_type=check|item=bins_with_a_b3_hit_distinct")" = 2 ]'
ok "38d: no row is called a total any more except the B3 total itself" \
  '[ "$(awk -F"\t" "\$1==\"check\"" $AD | cut -f14 | grep "_total" | tr "\n" " ")" = "b3_hits_total " ]'
OUT=value ok "38d: the species in both host groups are counted, and those with bins" \
  '[ "$(row $AD "row_type=check|item=species_in_both_host_groups")" = 1 ] \
   && [ "$(row $AD "row_type=check|item=species_in_both_host_groups_with_bins")" = 1 ]'
ok "38d: a species in both groups has its own row with both calls, its bins and its hits counted once" \
  '[ "$(OUT=taxid row $AD "row_type=species_in_both_host_groups")" = 562 ] \
   && [ "$(OUT=host_group row $AD "row_type=species_in_both_host_groups")" = "human;animal" ] \
   && [ "$(OUT=call row $AD "row_type=species_in_both_host_groups")" = "human: established; animal: established" ] \
   && [ "$(OUT=bins row $AD "row_type=species_in_both_host_groups")" = 1 ] \
   && [ "$(OUT=hits row $AD "row_type=species_in_both_host_groups")" = 2 ]'
ok "38d: the hits on their bins are exactly the gap between the summed and the once-counted hits" \
  '[ "$(OUT=value row $AD "row_type=check|item=b3_hits_on_bins_of_species_in_both_host_groups")" = 2 ] \
   && [ "$(OUT=expected row $AD "row_type=check|item=b3_hits_on_bins_of_species_in_both_host_groups")" = 2 ] \
   && [ "$(OUT=agrees row $AD "row_type=check|item=b3_hits_on_bins_of_species_in_both_host_groups")" = yes ]'

# ---- (c) S14ae: the seven names, review only ---------------------------------------------------------------------
OUT=housekeeping ok "the housekeeping judgement is joined to the gene the database holds" \
  '[ "$(row $AE "row_type=gene|gene=cpsA")" = yes ] && [ "$(row $AE "row_type=gene|gene=wza")" = no ] \
   && [ "$(row $AE "row_type=gene|gene=traJ")" = no ]'
OUT=housekeeping ok "a gene of the seven names with no judgement is written as not_assessed, not dropped" \
  '[ "$(row $AE "row_type=gene|gene=kpsD")" = not_assessed ]'
OUT=hits ok "every gene of the seven names carries its hits, animals and bin genera" \
  '[ "$(row $AE "row_type=gene|gene=cpsA")" = 1 ] \
   && [ "$(OUT=bin_genera row $AE "row_type=gene|gene=cpsA")" = "Bacteroides=1" ] \
   && [ "$(OUT=animals row $AE "row_type=gene|gene=cpsA")" = 1 ]'
OUT=value ok "the assessed, unassessed and unmatched rows are counted" \
  '[ "$(row $AE "row_type=check|item=genes_listed")" = 4 ] \
   && [ "$(row $AE "row_type=check|item=genes_assessed")" = 3 ] \
   && [ "$(row $AE "row_type=check|item=genes_not_assessed")" = 1 ] \
   && [ "$(row $AE "row_type=check|item=unmatched_review_rows")" = 1 ]'
OUT=note ok "a judgement for a gene the database does not hold is kept as an unmatched row, not silently dropped" \
  '[ -n "$(row $AE "row_type=unmatched_review_row|gene=galE")" ]'
OUT=value ok "the hits that fall on a housekeeping or shared gene are counted against all hits of the seven names" \
  '[ "$(row $AE "row_type=check|item=hits_on_housekeeping_or_partly")" = 1 ] \
   && [ "$(row $AE "row_type=check|item=hits_on_the_seven_names")" = 4 ]'
ok "no row of S14ae changes a group: the review file is read by this table and nothing else" \
  '[ "$(grep -c "review_tsv" $S)" -le 4 ] && ! grep -q "review" <(sed -n "/---- the rule/,/---- lens/p" $S)'

# ---- (d) a difference is reported, not hidden --------------------------------------------------------------------
sed 's/^total\tall categories\t16/total\tall categories\t17/' "$W"/s14t.tsv > "$W"/s14t_bad.tsv
$PY -I $S tables "$W"/lens_contigs.tsv $GC $VF $M $SF "$W"/m/vfdb_species_no_lens.tsv $R "$W"/s14t_bad.tsv "$W"/s4.tsv "$W"/map.tsv \
   "$W"/lens_by_bin.tsv "$W"/s12bf.tsv "$W"/s12bh.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples \
   "$SET" "$W"/out2 > "$W"/tables2.log 2>&1
OUT=agrees ok "a total that does not match Table S14t is written as agrees=no and printed, and does not stop the run" \
  '[ "$(row "$W"/out2/vfdb_group_b3.tsv "row_type=check|item=hits_total")" = no ] \
   && grep -q "DIFFERENCE hits_total" "$W"/tables2.log'
ok "the log says whether B3 is a subset of B2" 'grep -q "NOT a subset of B2" "$W"/tables.log'

# ---- (e) what is shipped -----------------------------------------------------------------------------------------
ok "patches 38 and 38b keep their scripts, rules, numbering and configuration files" \
  '! grep -q "38c" $S38 && ! grep -q "38c" $S38B && ! grep -q "38c" $P/rules/p38_vfdb_categories.smk \
   && ! grep -q "38c" $P/rules/p38b_vfdb_secretion.smk && ! grep -q "38c" $C/paper_numbering_patch38.tsv \
   && ! grep -q "38c" $C/paper_numbering_patch38b.tsv && ! grep -q "38c" $G && ! grep -q "38c" $SEC'
ok "the shipped rule file has the category columns plus vf_name, with yes or no and a reason everywhere" \
  '[ "$(grep -v "^#" $R | head -1 | tr "\t" " ")" = "category component vf_name in_b3 decided_by reason" ] \
   && [ "$(grep -v "^#" $R | awk -F"\t" "NR>1{print \$4}" | sort -u | tr "\n" " ")" = "no yes " ] \
   && [ "$(grep -v "^#" $R | awk -F"\t" "NR>1 && \$6==\"\"" | wc -l)" = 0 ]'
ok "the shipped rule file names exactly Anbu's twelve secreted toxins, all yes and all his own decision" \
  '[ "$(grep -v "^#" $R | awk -F"\t" "NR>1 && \$3!=\"\"" | wc -l)" = 12 ] \
   && [ "$(grep -v "^#" $R | awk -F"\t" "NR>1 && \$3!=\"\" && (\$4!=\"yes\" || \$5!=\"anbu\")" | wc -l)" = 0 ] \
   && [ "$(grep -v "^#" $R | awk -F"\t" "NR>1 && \$3!=\"\"{print \$3}" | sort | tr "\n" "," )" = "CpnT,Efa-1/LifA,EspC,EspP,Exolysin,Lymphostatin/LifA,Pet,Pic,Sat,ToxB,Tsh,Vat," ]'
ok "every named row is a single protein of the Effector delivery system, and the six adhesins and enzymes are not named" \
  '[ "$(grep -v "^#" $R | awk -F"\t" "NR>1 && \$3!=\"\" && (\$1!=\"Effector delivery system\" || \$2!=\"single_protein\")" | wc -l)" = 0 ] \
   && ! grep -v "^#" $R | awk -F"\t" "NR>1{print \$3}" | grep -qxE "Intimin|YadA|LigA|IgA1 protease|LasA|LasB"'
ok "every name the shipped rule file decides is a name of the shipped secretion file, with that component" \
  '[ "$($PY -I -c "
import csv,sys
def rows(p):
    h=open(p); return list(csv.DictReader((l for l in h if not l.startswith(chr(35))),delimiter=chr(9)))
sec={r[chr(118)+chr(102)+chr(95)+chr(110)+chr(97)+chr(109)+chr(101)]:r for r in rows(sys.argv[1])}
bad=0
for r in rows(sys.argv[2]):
    n=r[chr(118)+chr(102)+chr(95)+chr(110)+chr(97)+chr(109)+chr(101)].strip()
    if n and (n not in sec or sec[n][chr(99)+chr(111)+chr(109)+chr(112)+chr(111)+chr(110)+chr(101)+chr(110)+chr(116)]!=r[chr(99)+chr(111)+chr(109)+chr(112)+chr(111)+chr(110)+chr(101)+chr(110)+chr(116)]):
        bad+=1
print(bad)" $SEC $R)" = 0 ]'
ok "only Anbu's two category halves and his named single proteins say yes, and every yes is his own decision" \
  '[ "$(grep -v "^#" $R | awk -F"\t" "\$4==\"yes\" && \$3==\"\"{print \$1\"/\"\$2}" | sort | tr "\n" " ")" = "Effector delivery system/secreted_effector Exotoxin/* " ] \
   && [ "$(grep -v "^#" $R | awk -F"\t" "\$4==\"yes\" && \$5!=\"anbu\"" | wc -l)" = 0 ] \
   && [ "$(grep -v "^#" $R | awk -F"\t" "NR>1 && \$3==\"\" && \$1==\"Effector delivery system\" && \$2==\"single_protein\"{print \$4}")" = no ]'
ok "the category rule still decides every category, so the named rows are an override and not the whole rule" \
  '[ "$(grep -v "^#" $R | awk -F"\t" "NR>1 && \$3==\"\"" | wc -l)" = 17 ]'
ok "every category of the groups file has a row in the rule file" \
  '[ "$($PY -I -c "
import csv,sys
def rows(p):
    h=open(p); return list(csv.DictReader((l for l in h if not l.startswith(chr(35))),delimiter=chr(9)))
cats={r[chr(99)+\"ategory\"] for r in rows(sys.argv[1])}
have={r[chr(99)+\"ategory\"] for r in rows(sys.argv[2]) if not r[chr(118)+\"f_name\"].strip()}
print(len(cats-have))" $G $R)" = 0 ]'
ok "every component of the secretion file has a row under the split category" \
  '[ "$($PY -I -c "
import csv,sys
def rows(p):
    h=open(p); return list(csv.DictReader((l for l in h if not l.startswith(chr(35))),delimiter=chr(9)))
comp={r[chr(99)+\"omponent\"] for r in rows(sys.argv[1])}
have={r[chr(99)+\"omponent\"] for r in rows(sys.argv[2]) if r[chr(99)+\"ategory\"]==\"Effector delivery system\" and not r[chr(118)+\"f_name\"].strip()}
print(len(comp-have))" $SEC $R)" = 0 ]'
ok "the shipped review file carries only the seven names, with yes, no or partly and a reason everywhere" \
  '[ "$(grep -v "^#" $RV | awk -F"\t" "NR>1{print \$1}" | sort -u | wc -l)" = 7 ] \
   && [ "$(grep -v "^#" $RV | awk -F"\t" "NR>1{print \$3}" | sort -u | tr "\n" " ")" = "no partly yes " ] \
   && [ "$(grep -v "^#" $RV | awk -F"\t" "NR>1 && (\$5==\"\" || \$7==\"\")" | wc -l)" = 0 ]'
ok "the review file is not read by the rule: no virulence-factor or gene name of it appears in the rule file" \
  '[ "$(grep -v "^#" $RV | awk -F"\t" "NR>1{print \$2}" | sort -u | while read g; do grep -q "	$g	" $R && echo x; done | wc -l)" = 0 ]'
ok "the numbering file uses S14z-S14af and no other numbering file takes those numbers" \
  '[ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$4}" | tr "\n" " ")" = "S14z S14aa S14ab S14ac S14ad S14ae S14af " ] \
   && [ "$(grep -l -E "^S14(z|a[a-f])\b" $C/paper_numbering*.tsv)" = "$N" ]'
ok "every numbered source is one of the seven tables the rules build, and each caption is one line" \
  '[ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$6}" | sort | tr "\n" " ")" = "vfdb_b3_by_lens.tsv vfdb_b3_membership.tsv vfdb_b3_pathogen_species.tsv vfdb_b3_vf_names.tsv vfdb_group_b3.tsv vfdb_species_without_lens.tsv vfdb_surface_gene_review.tsv " ] \
   && for s in $(grep -v "^#" $N | awk -F"\t" "NR>1{print \$6}"); do grep -q "\"$s\"" $SMK || exit 1; done \
   && [ "$(grep -v "^#" $N | awk -F"\t" "NR>1 && NF==6" | wc -l)" = 7 ]'
ok "the resources file carries the target of this patch" \
  '[ "$(grep -v "^#" $C/resources_38c_vfdb_effectors.tsv | awk "{print \$1}")" = post_vfdb_effectors_38c_paper ]'
ok "the rules write new files only: every output path is under the patch folder" \
  '[ "$($PY -I -c "
import re,sys
t=open(sys.argv[1]).read()
bad=[]
for m in re.finditer(r\"\n    output:\n((?:        .*\n)+)\", t):
    for line in m.group(1).strip().split(chr(10)):
        v=line.split(\"=\",1)[-1].strip().rstrip(\",\")
        if \"P38C\" not in v:
            bad.append(v)
print(len(bad))" $SMK)" = 0 ]'
ok "the rules reuse the earlier steps as inputs rather than repeating them, and define no other variable" \
  'grep -q "rules.post_vfdb_gene_categories_38.output" $SMK \
   && grep -q "rules.post_vfdb_vf_names_38b.output" $SMK \
   && grep -q "rules.post_vfdb_category_tables_38.output.s14t" $SMK \
   && ! grep -nE "^(P[0-9]+[A-Z_]*|[A-Z_]+) *=" $SMK | grep -vE "^[0-9]+:(P38C|NUMBERING_P38C)"'
ok "38d: the lens step reads the set's species-to-lens table, the first manuscript's rows alone nowhere" \
  '! grep -n "species_lens=\"config/virulence_species_lens.tsv\"" $SMK \
   && grep -q "rule post_species_lens:" $P/rules/p2_virulence.smk \
   && [ "$(grep -c "species_lens=rules.post_species_lens.output\[0\]" $P/rules/p2_virulence.smk)" -ge 1 ]'
ok "the lens helpers of the first manuscript are inputs, so the lens cannot drift from Tables S14k and S14l" \
  'grep -q "workflow/scripts/virulence_lens_common.py" $SMK \
   && grep -q "workflow/scripts/virulence_source_species.py" $SMK \
   && grep -q "species_lens=rules.post_species_lens.output\[0\]," $SMK \
   && grep -q "from virulence_lens_common import species_lens" $S \
   && grep -q "from virulence_source_species import source" $S'
ok "the target, the two steps and the docs are named in the rule file" \
  'grep -q "rule post_vfdb_effectors_38c_paper:" $SMK && grep -q "rule post_vfdb_gene_lens_38c:" $SMK \
   && grep -q "rule post_vfdb_effectors_38c:" $SMK && grep -q "docs/csc/post/p38c_vfdb_effectors.md" $SMK \
   && [ -f docs/csc/post/p38c_vfdb_effectors.md ]'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

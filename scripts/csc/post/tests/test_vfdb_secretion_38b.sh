#!/usr/bin/env bash
# Patch 38b (the Effector delivery system split by secretion system, and group B2) on built inputs: standard
# library, no CSC file, no network.
#   (a) the VF-name mapping: the name is read out of the abricate header before the category, a header without one
#       stops the run, a name missing from the secretion file stops the run, a reference count that disagrees with
#       the file stops the run, and a gene name under two VF names is resolved with the family kept certain
#   (b) the tables: S14w carries the VF columns beside patch 38's gene rows, S14x is the candidate list with the
#       animals and the bin genera, S14y holds B2 beside B
#   (c) the arithmetic: B = B2 + removed, and A + B2 + removed + neither + unassigned = the total of S14t
#   (d) the shipped rule file, numbering, secretion file and resources, and that patch 38 is not touched
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
S=$P/vfdb_secretion_38b.py
S38=$P/vfdb_categories_38.py
C=config/csc/post
G=$C/vfdb_category_groups.tsv
SEC=$C/vfdb_secretion_systems.tsv
N=$C/paper_numbering_patch38b.tsv
SMK=$P/rules/p38b_vfdb_secretion.smk
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- the fixture database ----------------------------------------------------------------------------------------
vf() { printf '>vfdb~~~%s~~~%s~~~ (%s) product [%s (VF%s) - %s (%s)] [Escherichia coli]\nACGT\n' \
       "$1" "$2" "$2" "$3" "$4" "$5" "$6"; }
{ vf gspG AA1 T2SS 0001 'Effector delivery system' VFC0086
  vf gspF AA2 T2SS 0001 'Effector delivery system' VFC0086
  vf hcp  AA3 T6SS 0002 'Effector delivery system' VFC0086
  vf hcp1 AA4 T6SS 0002 'Effector delivery system' VFC0086     # hcp1 under two VF names, both t6ss
  vf hcp1 AA5 HSI-1 0003 'Effector delivery system' VFC0086
  vf sipB AA6 TTSS 0004 'Effector delivery system' VFC0086
  vf cagA AA7 CagA 0005 'Effector delivery system' VFC0086
  vf hlyA AA8 HlyA 0006 Exotoxin VFC0235
  vf fimA AA9 Fim 0007 Adherence VFC0001
  vf acrA AB1 AcrAB 0568 'Antimicrobial activity/Competitive advantage' VFC0325; } > "$W"/vfdb.fa
# The secretion file of the fixture: the two families Anbu named are excluded, the other two are not yet decided.
{ printf 'vf_name\tfamily\tcomponent\treferences\tgenes\texclude_from_b2\tdecided_by\treason\n'
  printf 'T2SS\tt2ss\tapparatus\t2\t2\tyes\tanbu\ttype II secretion\n'
  printf 'T6SS\tt6ss\tapparatus\t2\t2\tyes\tanbu\ttype VI secretion\n'
  printf 'HSI-1\tt6ss\tapparatus\t1\t1\tyes\tanbu\ttype VI secretion, HSI-1 locus\n'
  printf 'TTSS\tt3ss\tapparatus\t1\t1\tno\tnot_yet_decided\ttype III secretion, candidate only\n'
  printf 'CagA\tt4ss\tsecreted_effector\t1\t1\tno\tnot_yet_decided\ttype IV secretion effector\n'; } > "$W"/sec.tsv
SET38='{"groups_tsv":"'$G'","group_b":"B","top_group_b_genes":10,"expected":{}}'
$PY -I $S38 genes "$W"/vfdb.fa $G "$SET38" "$W"/p38 > "$W"/p38.log 2>&1
GC="$W"/p38/vfdb_gene_categories.tsv
SET='{"groups_tsv":"'$G'","secretion_tsv":"'$W'/sec.tsv","group_b":"B","split_category":"Effector delivery system","top_b2_genes":10,"candidate_min_animals":1,"max_genera":12,"expected":{"hits":11}}'

# ---- (a) the VF-name mapping ---------------------------------------------------------------------------------
$PY -I $S names "$W"/vfdb.fa $GC "$W"/sec.tsv "$SET" "$W"/m > "$W"/names.log 2>&1
M="$W"/m/vfdb_gene_vf_names.tsv
OUT=vf_name ok "the virulence-factor name is read out of the header, before the category" \
  '[ "$(row $M gene=gspG)" = T2SS ] && [ "$(row $M gene=sipB)" = TTSS ] && [ "$(row $M gene=hlyA)" = HlyA ]'
OUT=vf_family ok "the family comes from the secretion file, and a name outside the split category is marked as such" \
  '[ "$(row $M gene=gspG)" = t2ss ] && [ "$(row $M gene=sipB)" = t3ss ] \
   && [ "$(row $M gene=hlyA)" = not_in_the_split_category ]'
OUT=exclude_from_b2 ok "only the families the secretion file excludes carry yes" \
  '[ "$(row $M gene=gspG)" = yes ] && [ "$(row $M gene=hcp)" = yes ] && [ "$(row $M gene=sipB)" = no ] \
   && [ "$(row $M gene=cagA)" = no ]'
OUT=vf_basis ok "a gene under two VF names of its category is resolved, and on a tie the first name is kept" \
  '[ "$(row $M gene=hcp1)" = first_name ] && [ "$(OUT=vf_name row $M gene=hcp1)" = HSI-1 ] \
   && [ "$(OUT=vf_names row $M gene=hcp1)" = 2 ]'
OUT=vf_family_ambiguous ok "the family stays certain when both VF names of the gene are the same system" \
  '[ "$(row $M gene=hcp1)" = no ] && [ "$(OUT=vf_family row $M gene=hcp1)" = t6ss ] \
   && [ "$(OUT=vf_names_all row $M gene=hcp1)" = "HSI-1=1;T6SS=1" ]'
ok "every reference sequence of the fixture carries a VF name, and the log says so" \
  'grep -q "every one with a virulence-factor name" "$W"/names.log'
sed 's/ \[T2SS (VF0001) - / [(VF0001) - /' "$W"/vfdb.fa > "$W"/vfdb_noname.fa
ok "a header with no virulence-factor name stops the run instead of being counted silently" \
  '! $PY -I $S names "$W"/vfdb_noname.fa $GC "$W"/sec.tsv "$SET" "$W"/bad1 > "$W"/bad1.log 2>&1 \
   && grep -q "carry no virulence-factor name" "$W"/bad1.log'
grep -v '^TTSS' "$W"/sec.tsv > "$W"/sec_missing.tsv
ok "a VF name of the split category that the secretion file does not list stops the run" \
  '! $PY -I $S names "$W"/vfdb.fa $GC "$W"/sec_missing.tsv "$SET" "$W"/bad2 > "$W"/bad2.log 2>&1 \
   && grep -q "are not in" "$W"/bad2.log'
sed 's/^T2SS\tt2ss\tapparatus\t2/T2SS\tt2ss\tapparatus\t9/' "$W"/sec.tsv > "$W"/sec_count.tsv
ok "a reference count in the secretion file that the database does not hold stops the run" \
  '! $PY -I $S names "$W"/vfdb.fa $GC "$W"/sec_count.tsv "$SET" "$W"/bad3 > "$W"/bad3.log 2>&1 \
   && grep -q "reference sequences" "$W"/bad3.log'
sed 's/\tyes\tanbu/\tmaybe\tanbu/' "$W"/sec.tsv > "$W"/sec_maybe.tsv
ok "exclude_from_b2 must be yes or no" \
  '! $PY -I $S names "$W"/vfdb.fa $GC "$W"/sec_maybe.tsv "$SET" "$W"/bad4 > "$W"/bad4.log 2>&1 \
   && grep -q "not yes or no" "$W"/bad4.log'
ok "nothing in the script downloads anything" '! grep -nE "urllib|requests|curl |wget |https?://" $S'

# ---- (b) the tables -------------------------------------------------------------------------------------------
{ printf 'sample\truns\tstudy\tspecies\tdiet\n'
  printf 'A1\tSRR1\tP1\tsp1\tfruit\nA2\tA2\tP1\tsp2\tnectar\nA3\tA3\tP1\tsp3\tinsect\n'
  printf 'A4\tA4\tP2\tsp3\tinsect\nA5\tA5\tP1\tsp4\tblood\nA6\tA6\tP2\tsp4\tblood\n'; } > "$W"/samples.tsv
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tfruit\tplant\t200\tyes\tyes\tyes\nA2\tP1\tsp2\tnectar\tplant\t100\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tinsect\t150\tyes\tyes\tyes\nA4\tP2\tsp3\tinsect\tinsect\t50\tyes\tyes\tno\n'
  printf 'A5\tP1\tsp4\tblood\tblood\t21\tyes\tyes\tyes\nA6\tP2\tsp4\tblood\tblood\t10\tyes\tno\tno\n'; } > "$W"/by_animal.tsv
for x in A1:250000000 A2:100000000 A3:200000000 A4:50000000 A5:25000000 A6:10000000; do
  mkdir -p "$W"/samples/${x%%:*}; printf 'run\ttotal_bp\tcontigs\n%s\t%s\t1\n' ${x%%:*} ${x#*:} > "$W"/samples/${x%%:*}/summary.tsv; done
{ printf 'bin_id\trun_accession\tbin\tgtdb_genus\tgtdb_species\n'
  printf 'SRR1__b1\tSRR1\tb1\tEscherichia\tE. coli\nA2__b1\tA2\tb1\tBacteroides\tB. sp.\n'
  printf 'A3__b1\tA3\tb1\tErwinia\tE. sp.\n'; } > "$W"/s4.tsv
{ printf 'run_accession\tcontig\tbin\tvfdb_genes\tvfdb_genes_bacteria_only\n'
  printf 'SRR1\tc1\tb1\tgspG;hcp;sipB;hlyA;fimA\tgspG;hcp;sipB;hlyA;fimA\n'
  printf 'SRR1\tc2\t\tgspF\tgspF\n'
  printf 'A2\tc3\tb1\thcp1;sipB\thcp1;sipB\n'
  printf 'A3\tc4\tb1\tcagA;acrA\tcagA;acrA\n'
  printf 'A5\tc5\t\tfimA\tfimA\n'; } > "$W"/lens.tsv
{ printf 'row_type\tcategory\thits\n'; printf 'category\tAdherence\t2\ntotal\tall categories\t11\n'; } > "$W"/s14t.tsv
O="$W"/out
$PY -I $S tables "$W"/lens.tsv $GC $M "$W"/s14t.tsv "$W"/s4.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples \
   "$SET" "$O" > "$W"/tables.log 2>&1
WT=$O/vfdb_category_genes_vf.tsv; X=$O/vfdb_vf_name_summary.tsv; Y=$O/vfdb_group_b2.tsv
OUT=vf_name ok "S14w carries the VF name, family and component beside every gene of patch 38's table" \
  '[ "$(row $WT gene=gspG)" = T2SS ] && [ "$(OUT=vf_family row $WT gene=hcp1)" = t6ss ] \
   && [ "$(OUT=component row $WT gene=sipB)" = apparatus ] && [ "$(OUT=group row $WT gene=fimA)" = A ]'
OUT=hits ok "S14w keeps patch 38's hit unit: 11 hits over all its rows" \
  '[ "$($PY -I -c "
import csv,sys
print(sum(int(r[chr(104)+chr(105)+chr(116)+chr(115)]) for r in csv.DictReader(open(sys.argv[1]),delimiter=chr(9))))" $WT)" = 11 ]'
OUT=hits ok "S14x is per VF name of group B: T2SS 2 hits, TTSS 2, T6SS 1, HSI-1 1, CagA 1, HlyA 1" \
  '[ "$(row $X vf_name=T2SS)" = 2 ] && [ "$(row $X vf_name=TTSS)" = 2 ] && [ "$(row $X vf_name=T6SS)" = 1 ] \
   && [ "$(row $X vf_name=HSI-1)" = 1 ] && [ "$(row $X vf_name=CagA)" = 1 ] && [ "$(row $X vf_name=HlyA)" = 1 ]'
ok "S14x holds no group A or neither name" '! awk -F"\t" "NR>1" $X | grep -qE "\bFim\b|AcrAB"'
OUT=genes ok "T2SS: 2 genes on 2 contigs of one animal, one of them unbinned, so 1 bin" \
  '[ "$(row $X vf_name=T2SS)" = 2 ] && [ "$(OUT=contigs row $X vf_name=T2SS)" = 2 ] \
   && [ "$(OUT=animals row $X vf_name=T2SS)" = 1 ] && [ "$(OUT=bins row $X vf_name=T2SS)" = 1 ]'
OUT=bin_genera ok "the GTDB genera of the bins carrying the name are reported, which is what the candidate list needs" \
  '[ "$(row $X vf_name=T2SS)" = "Escherichia=1" ] && [ "$(row $X vf_name=HSI-1)" = "Bacteroides=1" ] \
   && [ "$(row $X vf_name=TTSS)" = "Escherichia=1;Bacteroides=1" ]'
OUT=per_mb_max ok "hits per Mb over every animal: T2SS max 2/200 = 0.01" '[ "$(row $X vf_name=T2SS)" = 0.01 ]'
OUT=candidate ok "an excluded name is marked excluded, a name over the animal threshold still inside B2 is a candidate" \
  '[ "$(row $X vf_name=T2SS)" = excluded ] && [ "$(row $X vf_name=T6SS)" = excluded ] \
   && [ "$(row $X vf_name=TTSS)" = yes ] && [ "$(OUT=decided_by row $X vf_name=TTSS)" = not_yet_decided ]'
OUT=candidate ok "a VF name outside the split category is never a candidate, whatever its animals" \
  '[ "$(row $X vf_name=HlyA)" = no ] && [ "$(OUT=vf_family row $X vf_name=HlyA)" = not_in_the_split_category ]'

# ---- (c) the groups and the arithmetic ------------------------------------------------------------------------
OUT=hits ok "group B is unchanged at 8 hits and splits into B2 4 and removed 4" \
  '[ "$(row $Y "row_type=group|group=B")" = 8 ] && [ "$(row $Y "row_type=group|group=B2")" = 4 ] \
   && [ "$(row $Y "row_type=group|group=removed_secretion_system")" = 4 ]'
OUT=hits ok "A, B2, the removed hits and neither add up to the 11 of S14t" \
  '[ "$(row $Y "row_type=group|group=A")" = 2 ] && [ "$(row $Y "row_type=group|group=neither")" = 1 ] \
   && [ "$(OUT=value row $Y "row_type=check|item=hits_total")" = 11 ] \
   && [ "$(OUT=agrees row $Y "row_type=check|item=hits_total")" = yes ] \
   && [ "$(OUT=agrees row $Y "row_type=check|item=hits_total_vs_expected")" = yes ]'
OUT=agrees ok "the check that group B equals B2 plus the removed hits holds" \
  '[ "$(row $Y "row_type=check|item=b_equals_b2_plus_removed")" = yes ]'
OUT=value ok "how many hits stay and how many are removed are reported as their own rows" \
  '[ "$(row $Y "row_type=check|item=hits_moved_from_b_to_b2")" = 4 ] \
   && [ "$(row $Y "row_type=check|item=hits_removed_from_b")" = 4 ]'
OUT=animals_with_a_hit ok "the animals carrying a B2 hit are counted, beside the removed group's own animals" \
  '[ "$(row $Y "row_type=group|group=B2")" = 3 ] && [ "$(row $Y "row_type=group|group=B")" = 3 ] \
   && [ "$(row $Y "row_type=group|group=removed_secretion_system")" = 2 ] \
   && [ "$(OUT=value row $Y "row_type=check|item=animals_with_a_b2_hit")" = 3 ]'
OUT=gene ok "the ten most frequent B2 genes, most hits first, with their virulence factor" \
  '[ "$(row $Y "row_type=top_b2_gene|rank=1")" = sipB ] \
   && [ "$(OUT=vf_name row $Y "row_type=top_b2_gene|rank=1")" = TTSS ] \
   && [ "$(OUT=hits row $Y "row_type=top_b2_gene|rank=1")" = 2 ]'
ok "no gene of an excluded secretion system is in the B2 top list" \
  '! awk -F"\t" "\$1==\"top_b2_gene\"" $Y | grep -qE "gspG|gspF|hcp"'
OUT=value ok "the undecided names and the candidates over the threshold are counted" \
  '[ "$(row $Y "row_type=check|item=vf_names_still_undecided")" = 2 ] \
   && [ "$(row $Y "row_type=check|item=candidates_over_the_animal_threshold")" = 1 ]'
sed 's/^total\tall categories\t11/total\tall categories\t12/' "$W"/s14t.tsv > "$W"/s14t_bad.tsv
$PY -I $S tables "$W"/lens.tsv $GC $M "$W"/s14t_bad.tsv "$W"/s4.tsv "$W"/by_animal.tsv "$W"/samples.tsv \
   "$W"/samples "$SET" "$W"/out2 > "$W"/tables2.log 2>&1
OUT=agrees ok "a total that does not match Table S14t is written as agrees=no and printed, and does not stop the run" \
  '[ "$(row "$W"/out2/vfdb_group_b2.tsv "row_type=check|item=hits_total")" = no ] \
   && grep -q "DIFFERENCE hits_total" "$W"/tables2.log'

# ---- (d) what is shipped --------------------------------------------------------------------------------------
ok "patch 38's script, rules, numbering and groups file are not touched by this patch" \
  '! grep -q "38b" $S38 && ! grep -q "38b" $P/rules/p38_vfdb_categories.smk \
   && ! grep -q "38b" $C/paper_numbering_patch38.tsv && ! grep -q "38b" $G'
ok "the shipped secretion file lists 75 VF names, each in a family, with yes or no and a reason" \
  '[ "$(grep -vc "^#" $SEC)" = 76 ] \
   && [ "$(grep -v "^#" $SEC | awk -F"\t" "NR>1{print \$6}" | sort -u | tr "\n" " ")" = "no yes " ] \
   && [ "$(grep -v "^#" $SEC | awk -F"\t" "NR>1 && \$8==\"\"" | wc -l)" = 0 ]'
ok "only the two families Anbu named are excluded there, and every other row says it is undecided" \
  '[ "$(grep -v "^#" $SEC | awk -F"\t" "\$6==\"yes\"{print \$2}" | sort -u | tr "\n" " ")" = "t2ss t6ss " ] \
   && [ "$(grep -v "^#" $SEC | awk -F"\t" "\$6==\"yes\" && \$7!=\"anbu\"" | wc -l)" = 0 ] \
   && [ "$(grep -v "^#" $SEC | awk -F"\t" "NR>1 && \$6==\"no\" && \$7!=\"not_yet_decided\"" | wc -l)" = 0 ]'
ok "every family of the shipped file is one of the seven, and every component one of the three" \
  '[ "$(grep -v "^#" $SEC | awk -F"\t" "NR>1{print \$2}" | sort -u | tr "\n" " ")" = "not_a_secretion_system t2ss t3ss t4ss t5ss_autotransporter t6ss t7ss " ] \
   && [ "$(grep -v "^#" $SEC | awk -F"\t" "NR>1{print \$3}" | sort -u | tr "\n" " ")" = "apparatus secreted_effector single_protein " ]'
ok "the numbering file uses S14w-S14y and no other numbering file does" \
  '[ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$4}" | tr "\n" " ")" = "S14w S14x S14y " ] \
   && [ "$(grep -l -E "^S14[wxy]\b" $C/paper_numbering*.tsv)" = "$N" ]'
ok "every numbered source is one of the three tables the rules build, and each caption is one line" \
  '[ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$6}" | sort | tr "\n" " ")" = "vfdb_category_genes_vf.tsv vfdb_group_b2.tsv vfdb_vf_name_summary.tsv " ] \
   && for s in $(grep -v "^#" $N | awk -F"\t" "NR>1{print \$6}"); do grep -q "\"$s\"" $SMK || exit 1; done \
   && [ "$(grep -v "^#" $N | awk -F"\t" "NR>1 && NF==6" | wc -l)" = 3 ]'
ok "the resources file carries the target of this patch" \
  '[ "$(grep -v "^#" $C/resources_38b_vfdb_secretion.tsv | awk "{print \$1}")" = post_vfdb_secretion_38b_paper ]'
ok "the rules write new files only: every output path is under the patch folder" \
  '[ "$($PY -I -c "
import re,sys
t=open(sys.argv[1]).read()
bad=[]
for m in re.finditer(r\"\n    output:\n((?:        .*\n)+)\", t):
    for line in m.group(1).strip().split(chr(10)):
        v=line.split(\"=\",1)[-1].strip().rstrip(\",\")
        if \"P38B\" not in v:
            bad.append(v)
print(len(bad))" $SMK)" = 0 ]'
ok "the rules reuse patch 38's two steps as inputs rather than repeating them" \
  'grep -q "rules.post_vfdb_gene_categories_38.output" $SMK \
   && grep -q "rules.post_vfdb_category_tables_38.output.s14t" $SMK \
   && ! grep -nE "^(P[0-9]+[A-Z_]*|[A-Z_]+) *=" $SMK | grep -vE "^[0-9]+:P38B"'
ok "the target, the two steps and the docs are named in the rule file" \
  'grep -q "rule post_vfdb_secretion_38b_paper:" $SMK && grep -q "rule post_vfdb_vf_names_38b:" $SMK \
   && grep -q "rule post_vfdb_secretion_38b:" $SMK && grep -q "docs/csc/post/p38b_vfdb_secretion.md" $SMK \
   && [ -f docs/csc/post/p38b_vfdb_secretion.md ]'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

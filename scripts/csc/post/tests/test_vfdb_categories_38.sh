#!/usr/bin/env bash
# Patch 38 (the VFDB hits of Table S14m by category and group) on built inputs: standard library, no CSC file, no
# network.
#   (a) the mapping: the VFDB category is read out of the abricate header, the groups come from the config file, a
#       category missing from it or a header without a category stops the run, and a gene name under several
#       categories is decided by the majority of reference sequences, by precedence only on a tie
#   (b) the tables on a built contig lens table: the hit unit of Table S14m, the per-category and per-gene counts,
#       the hits per Mb over every animal, the two groups, the ten most frequent group B genes and the `unassigned`
#       row
#   (c) the checks: agreement with the built Table S14m and with Anbu's counts, and `agrees` = no when they differ
#   (d) the shipped rule file, numbering, groups and resources, and that the patch writes new files only
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/vfdb_categories_38.py
C=config/csc/post
G=$C/vfdb_category_groups.tsv
N=$C/paper_numbering_patch38.tsv
SMK=scripts/csc/post/rules/p38_vfdb_categories.smk
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
# row FILE COL=VAL|COL=VAL ... -> print column $OUT of the matching row (values may hold spaces and slashes)
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- (a) the mapping -------------------------------------------------------------------------------------------
# abricate VFDB headers: >vfdb~~~<gene>~~~<accession>~~~ (<acc>) <product> [<VF> (VF####) - <category> (VFC####)] [<organism>]
vf() { printf '>vfdb~~~%s~~~%s~~~ (%s) product [%s (VF%s) - %s (%s)] [Escherichia coli]\nACGT\n' \
       "$1" "$2" "$2" "$3" "$4" "$5" "$6"; }
{ vf fimA AAA1 Fim 0001 Adherence VFC0001
  vf fliC AAA2 Flagella 0002 Motility VFC0204
  vf entB AAA3 Enterobactin 0003 'Nutritional/Metabolic factor' VFC0272
  vf espA AAA4 T3SS 0004 'Effector delivery system' VFC0086
  vf hlyA AAA5 HlyA 0005 Exotoxin VFC0235
  vf acrA AAA6 AcrAB 0568 'Antimicrobial activity/Competitive advantage' VFC0325
  vf pilM AAA7 Tfp 0007 Adherence VFC0001           # majority: 2 adherence
  vf pilM AAA8 Tfp 0007 Adherence VFC0001
  vf pilM AAA9 Tfp 0008 Invasion VFC0083
  vf ace  AB01 Ace 0009 Adherence VFC0001           # tie: 1 adherence, 1 exotoxin -> precedence
  vf ace  AB02 Ace 0010 Exotoxin VFC0235; } > "$W"/vfdb.fa
SET='{"groups_tsv":"'$G'","group_b":"B","top_group_b_genes":10,"expected":{"hits":11,"animals_with_a_hit":4}}'
M="$W"/map; $PY -I $S genes "$W"/vfdb.fa $G "$SET" "$M" > "$W"/genes.log 2>&1
GC=$M/vfdb_gene_categories.tsv
OUT=category ok "the category is read out of the header, not from any other file" \
  '[ "$(row $GC gene=fimA)" = Adherence ] && [ "$(row $GC gene=espA)" = "Effector delivery system" ] && [ "$(row $GC gene=entB)" = "Nutritional/Metabolic factor" ]'
OUT=group ok "the group of every category comes from the config file (A, B, neither)" \
  '[ "$(row $GC gene=fliC)" = A ] && [ "$(row $GC gene=hlyA)" = B ] && [ "$(row $GC gene=acrA)" = neither ]'
OUT=vfc_id ok "the VFC id travels with the category" '[ "$(row $GC gene=espA)" = VFC0086 ] && [ "$(row $GC gene=acrA)" = VFC0325 ]'
OUT=basis ok "a gene name under several categories: the majority of reference sequences wins (pilM 2 adherence, 1 invasion)" \
  '[ "$(row $GC gene=pilM)" = majority ] && [ "$(OUT=category row $GC gene=pilM)" = Adherence ] && [ "$(OUT=categories row $GC gene=pilM)" = 2 ]'
OUT=basis ok "on a tie the precedence column decides, and the row says so (ace 1 adherence, 1 exotoxin)" \
  '[ "$(row $GC gene=ace)" = precedence ] && [ "$(OUT=category row $GC gene=ace)" = Adherence ]'
OUT=groups_all ok "both groups of an ambiguous name are kept in the row, so the choice is visible" \
  '[ "$(row $GC gene=ace)" = "A;B" ] && [ "$(OUT=categories_all row $GC gene=pilM)" = "Adherence=2;Invasion=1" ]'
OUT=basis ok "a name under one category only is marked single" '[ "$(row $GC gene=fimA)" = single ]'
OUT=references ok "references counts the sequences of the name, not the names" '[ "$(row $GC gene=pilM)" = 3 ] && [ "$(row $GC gene=fimA)" = 1 ]'
sed 's/Adherence (VFC0001)/Made up category (VFC9999)/' "$W"/vfdb.fa > "$W"/vfdb_bad.fa
ok "a VFDB category that the groups file does not list stops the run" \
  '! $PY -I $S genes "$W"/vfdb_bad.fa $G "$SET" "$W"/bad1 > "$W"/bad1.log 2>&1 && grep -q "is not in" "$W"/bad1.log'
sed 's/ \[Fim (VF0001) - Adherence (VFC0001)\]//' "$W"/vfdb.fa > "$W"/vfdb_nocat.fa
ok "a header with no category stops the run instead of being counted silently" \
  '! $PY -I $S genes "$W"/vfdb_nocat.fa $G "$SET" "$W"/bad2 > "$W"/bad2.log 2>&1 && grep -q "no .*category" "$W"/bad2.log'
ok "nothing in the script downloads anything" \
  '! grep -nE "urllib|requests|curl |wget |https?://" $S'

# ---- (b) the tables --------------------------------------------------------------------------------------------
{ printf 'sample\truns\tstudy\tspecies\tdiet\n'
  printf 'A1\tSRR1\tP1\tsp1\tfruit\nA2\tA2\tP1\tsp2\tnectar\nA3\tA3\tP1\tsp3\tinsect\n'
  printf 'A4\tA4\tP2\tsp3\tinsect\nA5\tA5\tP1\tsp4\tblood\nA6\tA6\tP2\tsp4\tblood\n'; } > "$W"/samples.tsv
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tfruit\tplant\t200\tyes\tyes\tyes\nA2\tP1\tsp2\tnectar\tplant\t100\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tinsect\t150\tyes\tyes\tyes\nA4\tP2\tsp3\tinsect\tinsect\t50\tyes\tyes\tno\n'
  printf 'A5\tP1\tsp4\tblood\tblood\t21\tyes\tyes\tyes\nA6\tP2\tsp4\tblood\tblood\t10\tyes\tno\tno\n'; } > "$W"/by_animal.tsv
for x in A1:250000000 A2:100000000 A3:200000000 A4:50000000 A5:25000000 A6:10000000; do
  mkdir -p "$W"/samples/${x%%:*}; printf 'run\ttotal_bp\tcontigs\n%s\t%s\t1\n' ${x%%:*} ${x#*:} > "$W"/samples/${x%%:*}/summary.tsv; done
# The contig lens table as patch 2 writes it. vfdb_genes_bacteria_only is the column S14m counts; vfdb_genes (all
# contigs) is its check column. A6 has a hit on all contigs only, XX is a run that is not an animal, zzzz is a gene
# name that is not in the sequence file.
{ printf 'run_accession\tcontig\tbin\tphibase_hits\tvfdb_genes\tvfdb_genes_bacteria_only\n'
  printf 'SRR1\tc1\tb1\t0\tfimA;fliC;espA;hlyA\tfimA;fliC;espA\n'
  printf 'SRR1\tc2\t\t0\tfimA;entB\tfimA;entB\n'
  printf 'A2\tc3\tb1\t0\thlyA;zzzz\thlyA;zzzz\n'
  printf 'A3\tc4\tb1\t0\tpilM;ace;acrA\tpilM;ace;acrA\n'
  printf 'A5\tc5\t\t0\tespA\tespA\n'
  printf 'A6\tc6\tb1\t0\tfimA\t\n'
  printf 'XX\tc7\t\t0\tfimA\tfimA\n'; } > "$W"/lens_contigs.tsv
# Table S14m as patch 19 writes it: the `all` / per_animal test row carries the totals.
{ printf 'row_type\tanimal_set\tscale\tdiet\tanimals\tanimals_with_a_hit\ttotal_hits\ttotal_hits_all_contigs\n'
  printf 'diet\tall\tper_animal\tplant\t2\t2\t7\t8\n'
  printf 'test\tall\tper_animal\tplant;insect;blood\t6\t4\t11\t14\n'; } > "$W"/s14m.tsv
O="$W"/out
$PY -I $S tables "$W"/lens_contigs.tsv $GC "$W"/s14m.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples "$SET" "$O" > "$W"/tables.log 2>&1
T=$O/vfdb_category_summary.tsv; GN=$O/vfdb_category_genes.tsv; U=$O/vfdb_group_summary.tsv; AMB=$O/vfdb_category_ambiguous.tsv
OUT=hits ok "the hit unit is S14m's: one gene name on one contig, 11 hits on the six animals" \
  '[ "$(row $T row_type=total)" = 11 ] && [ "$($PY -I -c "import csv,sys;r=[x for x in csv.DictReader(open(sys.argv[1]),delimiter=chr(9)) if x[chr(114)+chr(111)+chr(119)+chr(95)+chr(116)+chr(121)+chr(112)+chr(101)]==chr(99)+chr(97)+chr(116)+chr(101)+chr(103)+chr(111)+chr(114)+chr(121)];print(sum(int(x[chr(104)+chr(105)+chr(116)+chr(115)]) for x in r))" $T)" = 11 ]'
OUT=hits ok "adherence 4 hits (fimA twice, pilM, ace), motility 1, nutritional 1" \
  '[ "$(row $T "row_type=category|category=Adherence")" = 4 ] && [ "$(row $T "row_type=category|category=Motility")" = 1 ] && [ "$(row $T "row_type=category|category=Nutritional/Metabolic factor")" = 1 ]'
OUT=hits ok "effector delivery 2 (two animals), exotoxin 1, antimicrobial activity 1" \
  '[ "$(row $T "row_type=category|category=Effector delivery system")" = 2 ] && [ "$(row $T "row_type=category|category=Exotoxin")" = 1 ] && [ "$(row $T "row_type=category|category=Antimicrobial activity/Competitive advantage")" = 1 ]'
OUT=hits ok "a gene name that is not in the sequence file is counted in an unassigned row, not dropped" \
  '[ "$(row $T "row_type=category|category=unassigned")" = 1 ]'
OUT=contigs ok "adherence: 3 contigs, 2 animals of 6, 2 bins (one hit is on an unbinned contig)" \
  '[ "$(row $T "row_type=category|category=Adherence")" = 3 ] && [ "$(OUT=animals_with_a_hit row $T "row_type=category|category=Adherence")" = 2 ] && [ "$(OUT=animals row $T "row_type=category|category=Adherence")" = 6 ] && [ "$(OUT=bins row $T "row_type=category|category=Adherence")" = 2 ]'
OUT=bins ok "a category whose only hit is on an unbinned contig has 0 bins" '[ "$(row $T "row_type=category|category=Nutritional/Metabolic factor")" = 0 ]'
OUT=per_mb_max ok "hits per Mb of screened contigs: adherence max 2/150 = 0.01333, q3 0.0075 over all six animals" \
  '[ "$(row $T "row_type=category|category=Adherence")" = 0.01333 ] && [ "$(OUT=per_mb_q3 row $T "row_type=category|category=Adherence")" = 0.0075 ]'
OUT=per_mb_median ok "an animal without a hit counts as 0, as in S14m (median 0 with two carriers of six)" \
  '[ "$(row $T "row_type=category|category=Adherence")" = 0 ]'
OUT=group ok "every category row carries its group and who decided it" \
  '[ "$(row $T "row_type=category|category=Exotoxin")" = B ] && [ "$(OUT=decided_by row $T "row_type=category|category=Exotoxin")" = anbu ] && [ "$(OUT=decided_by row $T "row_type=category|category=Antimicrobial activity/Competitive advantage")" = resi ]'
OUT=references_in_database ok "the category rows carry the database's own size (pilM's 3 sequences are adherence 2 + invasion 1)" \
  '[ "$(row $T "row_type=category|category=Adherence")" = 4 ]'
OUT=hits ok "per gene: fimA 2 hits on 2 contigs of one animal (1 bin, 1 unbinned contig), espA 2 on 2 animals" \
  '[ "$(row $GN gene=fimA)" = 2 ] && [ "$(OUT=contigs row $GN gene=fimA)" = 2 ] && [ "$(OUT=animals row $GN gene=fimA)" = 1 ] && [ "$(OUT=bins row $GN gene=fimA)" = 1 ] && [ "$(OUT=animals row $GN gene=espA)" = 2 ]'
OUT=group ok "the gene table carries the group too, so the split can be checked gene by gene" \
  '[ "$(row $GN gene=fimA)" = A ] && [ "$(row $GN gene=espA)" = B ]'
OUT=hits ok "group A (colonisation) 6 hits, group B (core virulence) 3, neither 1, unassigned 1" \
  '[ "$(row $U "row_type=group|group=A")" = 6 ] && [ "$(row $U "row_type=group|group=B")" = 3 ] && [ "$(row $U "row_type=group|group=neither")" = 1 ] && [ "$(row $U "row_type=group|group=unassigned")" = 1 ]'
OUT=animals_with_a_hit ok "3 of the 6 animals carry at least one group B hit" '[ "$(row $U "row_type=check|group=B")" = 3 ]'
OUT=gene ok "the ten most frequent group B genes, most hits first: espA 2 then hlyA 1" \
  '[ "$(row $U "row_type=top_group_b_gene|rank=1")" = espA ] && [ "$(row $U "row_type=top_group_b_gene|rank=2")" = hlyA ] && [ "$(OUT=category row $U "row_type=top_group_b_gene|rank=1")" = "Effector delivery system" ]'
OUT=hits ok "the groups add up to the hits of the summary" '[ "$(row $U "row_type=check|group=all")" = 11 ]'
OUT=hits ok "S14v lists the ambiguous names with the hits that depend on the rule (ace 1, pilM 1)" \
  '[ "$(row $AMB gene=ace)" = 1 ] && [ "$(row $AMB gene=pilM)" = 1 ] && [ "$(OUT=basis row $AMB gene=ace)" = precedence ]'
ok "S14v holds only the names with more than one category" '[ "$(tail -n +2 $AMB | wc -l)" = 2 ]'

# ---- (c) the checks --------------------------------------------------------------------------------------------
OUT=agrees ok "the total agrees with the built Table S14m (hits, animals with a hit, animals)" \
  '[ "$(row $T "row_type=check|item=hits_vs_s14m")" = yes ] && [ "$(row $T "row_type=check|item=animals_with_a_hit_vs_s14m")" = yes ] && [ "$(row $T "row_type=check|item=animals_vs_s14m")" = yes ]'
OUT=agrees ok "the all-contigs count agrees with S14m's total_hits_all_contigs (14, the check column)" \
  '[ "$(row $T "row_type=check|item=hits_all_contigs_vs_s14m")" = yes ] && [ "$(OUT=value row $T "row_type=check|item=hits_all_contigs_vs_s14m")" = 14 ]'
OUT=agrees ok "the totals agree with the expected counts of the rule file" \
  '[ "$(row $T "row_type=check|item=hits_vs_expected")" = yes ] && [ "$(row $T "row_type=check|item=animals_with_a_hit_vs_expected")" = yes ]'
OUT=value ok "hits on runs that are not animals are reported, not counted (c7 of run XX)" \
  '[ "$(row $T "row_type=check|item=hits_outside_the_animals")" = 1 ]'
OUT=value ok "the ambiguity check rows say how many hits the tie rule decides" \
  '[ "$(row $T "row_type=check|item=hits_on_a_gene_name_with_several_categories")" = 2 ] && [ "$(row $T "row_type=check|item=hits_on_a_gene_name_whose_categories_are_in_different_groups")" = 2 ]'
BAD='{"groups_tsv":"'$G'","group_b":"B","top_group_b_genes":10,"expected":{"hits":12,"animals_with_a_hit":9}}'
$PY -I $S tables "$W"/lens_contigs.tsv $GC "$W"/s14m.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples "$BAD" "$W"/out2 > "$W"/tables2.log 2>&1
OUT=agrees ok "a disagreement is written as agrees=no and printed, and does not stop the run" \
  '[ "$(row "$W"/out2/vfdb_category_summary.tsv "row_type=check|item=hits_vs_expected")" = no ] && grep -q "DIFFERENCE hits_vs_expected" "$W"/tables2.log'
sed 's/^test\tall\tper_animal/test\tall\tper_bin/' "$W"/s14m.tsv > "$W"/s14m_bad.tsv
ok "a table that is not S14m (no all / per_animal test row) stops the run" \
  '! $PY -I $S tables "$W"/lens_contigs.tsv $GC "$W"/s14m_bad.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples "$SET" "$W"/out3 > "$W"/bad3.log 2>&1 && grep -q "is it Table S14m" "$W"/bad3.log'

# ---- (d) what is shipped ---------------------------------------------------------------------------------------
ok "the groups file lists all 14 VFDB categories, each in A, B or neither" \
  '[ "$(grep -vc "^#" $G)" = 15 ] && [ "$(awk -F"\t" "NR>1 && \$0 !~ /^#/ {print \$3}" <(grep -v "^#" $G) | sort -u | tr "\n" " ")" = "A B neither " ]'
ok "Anbu's ten categories are marked anbu and the four pipeline placed are marked resi with a reason" \
  '[ "$(grep -v "^#" $G | awk -F"\t" "NR>1 && \$6==\"anbu\"" | wc -l)" = 10 ] && [ "$(grep -v "^#" $G | awk -F"\t" "NR>1 && \$6==\"resi\" && \$7!=\"\"" | wc -l)" = 4 ]'
ok "the four categories Anbu did not name are Exoenzyme in B and three in neither" \
  '[ "$(grep -v "^#" $G | awk -F"\t" "\$1==\"Exoenzyme\"{print \$3}")" = B ] \
   && [ "$(grep -v "^#" $G | awk -F"\t" "\$6==\"resi\" && \$3==\"neither\"" | wc -l)" = 3 ]'
ok "every precedence is a distinct number, so the tie rule is deterministic" \
  '[ "$(grep -v "^#" $G | awk -F"\t" "NR>1{print \$5}" | sort -u | wc -l)" = 14 ]'
ok "the numbering file uses S14s-S14v, the next free letters of Additional file 14" \
  '[ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$4}" | tr "\n" " ")" = "S14s S14t S14u S14v " ] \
   && [ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$3}" | sort -u)" = 14 ]'
ok "no other numbering file uses S14s-S14v" \
  '[ "$(grep -h -oE "^S14[stuv]\b" $C/paper_numbering*.tsv | sort -u | wc -l)" = 4 ] \
   && [ "$(grep -l -E "^S14[stuv]\b" $C/paper_numbering*.tsv)" = "$N" ]'
ok "every numbered source is one of the four tables the rules build" \
  '[ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$6}" | sort | tr "\n" " ")" = "vfdb_category_ambiguous.tsv vfdb_category_genes.tsv vfdb_category_summary.tsv vfdb_group_summary.tsv " ] \
   && for s in $(grep -v "^#" $N | awk -F"\t" "NR>1{print \$6}"); do grep -q "\"$s\"" $SMK || exit 1; done'
ok "every caption is one line and names its table" \
  '[ "$(grep -vc "^#" $N)" = 5 ] && [ "$(grep -v "^#" $N | awk -F"\t" "NR>1 && NF==6" | wc -l)" = 4 ]'
ok "the resources file carries the target of this patch" \
  '[ "$(grep -v "^#" $C/resources_38_vfdb_categories.tsv | awk "{print \$1}")" = post_vfdb_categories_38 ]'
ok "the hit unit is relative_14.py's own, so it cannot drift from Table S14m" \
  '[ "$($PY -I -c "import importlib.util,sys;s=importlib.util.spec_from_file_location(chr(114),\"scripts/csc/post/relative_14.py\");m=importlib.util.module_from_spec(s);s.loader.exec_module(m);print(m.DEFAULTS[\"contig_vfdb_column\"],m.DEFAULTS[\"contig_vfdb_check_column\"])")" = "vfdb_genes_bacteria_only vfdb_genes" ] \
   && grep -q "\"contig_vfdb_column\": \"vfdb_genes_bacteria_only\"" $SMK \
   && grep -q "\"contig_vfdb_check_column\": \"vfdb_genes\"" $SMK'
ok "the rules write new files only: every output path is under the patch folder" \
  '[ "$($PY -I -c "
import re,sys
t=open(sys.argv[1]).read()
bad=[]
for m in re.finditer(r\"\n    output:\n((?:        .*\n)+)\", t):
    for line in m.group(1).strip().split(chr(10)):
        v=line.split(\"=\",1)[-1].strip().rstrip(\",\")
        if \"P38\" not in v:
            bad.append(v)
print(len(bad))" $SMK)" = 0 ]'
ok "the rules read the finished tables and change no script or settings of another patch" \
  '! grep -nE "^(P[0-9]+[A-Z_]*|[A-Z_]+) *=" $SMK | grep -vE "^[0-9]+:P38" \
   && ! grep -qE "output:.*(paper/|relative_14/|stage3f_virulence_lens/)" $SMK \
   && grep -q "{O}/stage3f_virulence_lens/virulence_lens_contigs.tsv" $SMK'
ok "the target, the two steps and the docs are named in the rule file" \
  'grep -q "rule post_vfdb_categories_38:" $SMK && grep -q "rule post_vfdb_gene_categories_38:" $SMK \
   && grep -q "rule post_vfdb_category_tables_38:" $SMK && grep -q "docs/csc/post/p38_vfdb_categories.md" $SMK \
   && [ -f docs/csc/post/p38_vfdb_categories.md ]'
ok "the patch adds files only: no file of another patch is referenced for writing" \
  '! grep -qE "shutil.copyfile\(.*(paper_14|paper_35|supplement)" $SMK'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

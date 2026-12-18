#!/usr/bin/env bash
# Patch 39 (pathogen species per animal) on built inputs: standard library, no CSC file, no network.
#   (a) the per-animal table: patch 26's presence rule and patch 27's count, the human calls from the combined list
#       and the animal and plant calls from the literature table, `either` as the union, the animal-set columns
#   (b) the summary: animals with at least one species, in total and per diet, and the shares
#   (c) the checks: against S12bk animal by animal, against the distributions of S12bg and S12bj, against the
#       expected counts, and `agrees` = no when any of them differs
#   (d) the shipped rule file, numbering and resources, and that the patch writes new files only
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
S=$P/pathogen_per_animal_39.py
C=config/csc/post
N=$C/paper_numbering_patch39.tsv
SMK=$P/rules/p39_pathogen_per_animal.smk
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- six built animals, the fixture of test_human_pathogen_screen_26.sh -------------------------------------------
# Every contig 600 bp, one host contig and one 400 bp contig each; the threshold is 2 contigs for every animal.
#   A1 plant  562 x3, 1505 x2, 573 x2   A2 plant  562 x3, 573 x2, 1396 x1 (below the threshold)
#   A3 insect 562 x2, 1505 x2           A4 insect 562 x2, 573 x2
#   A5 meat   1396 x2                   A6 fish   562 x2, 1396 x2
$PY -I - "$W" <<'EOF'
import gzip, os, sys
W = sys.argv[1]
REPORT = [("U", "0", 0, "unclassified"), ("R", "1", 0, "root"), ("D", "2", 1, "Bacteria"),
          ("P", "1224", 2, "Pseudomonadota"), ("G", "561", 3, "Escherichia"), ("S", "562", 4, "Escherichia coli"),
          ("G", "570", 3, "Klebsiella"), ("S", "573", 4, "Klebsiella pneumoniae"),
          ("P", "1239", 2, "Bacillota"), ("G", "2726937", 3, "Paraclostridium"),
          ("S", "1505", 4, "Paraclostridium sordellii"), ("G", "1386", 3, "Bacillus"),
          ("S", "1396", 4, "Bacillus cereus"), ("D", "2759", 1, "Eukaryota"), ("S", "9606", 2, "Homo sapiens")]
ANIMALS = {"A1": [("562", 3), ("1505", 2), ("573", 2)], "A2": [("562", 3), ("573", 2), ("1396", 1)],
           "A3": [("562", 2), ("1505", 2)], "A4": [("562", 2), ("573", 2)], "A5": [("1396", 2)],
           "A6": [("562", 2), ("1396", 2)]}
for s, spec in ANIMALS.items():
    os.makedirs(f"{W}/samples/{s}/kraken2", exist_ok=True)
    with open(f"{W}/samples/{s}/kraken2/report.txt", "w") as h:
        for rank, taxid, depth, name in REPORT:
            h.write(f" 1.0\t1\t1\t{rank}\t{taxid}\t{'  ' * depth}{name}\n")
    with gzip.open(f"{W}/samples/{s}/contig_labels.tsv.gz", "wt") as h:
        h.write("contig\tlength\tkraken2_taxid\thost\n")
        i = 0
        for taxid, n in spec:
            for _ in range(n):
                h.write(f"c{i}\t600\t{taxid}\tno\n"); i += 1
        h.write(f"c{i}\t600\t9606\tyes\n")
        h.write(f"c{i + 1}\t400\t562\tno\n")
EOF
{ printf 'sample\tstudy\tspecies\tdiet\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tplant\tyes\tyes\tyes\nA2\tP1\tsp2\tplant\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tyes\tyes\tyes\nA4\tP1\tsp4\tinsect\tyes\tyes\tyes\n'
  printf 'A5\tP2\tsp5\tmeat\tyes\tno\tno\nA6\tP2\tsp6\tfish\tyes\tyes\tno\n'; } > "$W"/p12.tsv
# Patch 17's table carries the same diets and studies as patch 12's; the step merges the two rows.
{ printf 'sample\tstudy\tspecies\tdiet\tcontigs_needed_0.05pct_set_b\n'
  printf 'A1\tP1\tsp1\tplant\t2\nA2\tP1\tsp2\tplant\t2\nA3\tP1\tsp3\tinsect\t2\n'
  printf 'A4\tP1\tsp4\tinsect\t2\nA5\tP2\tsp5\tmeat\t2\nA6\tP2\tsp6\tfish\t2\n'; } > "$W"/p17.tsv
# The calls: 562 established and 573 emerging for the human group (combined list); 1505 established and 1396
# emerging for the animal group, 573 established for the plant group, 562 no_evidence (never counted).
{ printf 'taxid\tncbi_name\tgtdb_tk_name\tcombined_call\n'
  printf '562\tEscherichia coli\tE. coli\testablished\n573\tKlebsiella pneumoniae\tK. pneumoniae\temerging\n'
  printf '1396\tBacillus cereus\tB. cereus\tnot_counted\n1505\tParaclostridium sordellii\tP. sordellii\tnot_counted\n'; } > "$W"/combined.tsv
{ printf 'taxid\tspecies\thost_group\tcall\n'
  printf '1505\tParaclostridium sordellii\tanimal\testablished\n1396\tBacillus cereus\tanimal\temerging\n'
  printf '573\tKlebsiella pneumoniae\tplant\testablished\n562\tEscherichia coli\tplant\tno_evidence\n'; } > "$W"/animal_plant.tsv

# The expected per-animal counts, written by hand, and S12bg / S12bj / S12bk built from them with patch 27's own
# summary(), so the comparison does not go through the screen or the call join this patch is being tested on.
$PY -I - "$W" "$TOP" <<'EOF'
import csv, importlib.util, os, sys
W, TOP = sys.argv[1], sys.argv[2]
spec = importlib.util.spec_from_file_location("p27", os.path.join(TOP, "scripts/csc/post/pubmed_tables_27.py"))
P27 = importlib.util.module_from_spec(spec); spec.loader.exec_module(P27)
DIET = {"A1": "plant", "A2": "plant", "A3": "insect", "A4": "insect", "A5": "meat", "A6": "fish"}
SETS = {"all": list(DIET), "set_b_20mb": ["A1", "A2", "A3", "A4", "A6"], "two_studies": ["A1", "A2", "A3", "A4"]}
#            human est, human emg, animal est, animal emg, plant est, plant emg
EXP = {"A1": (1, 1, 1, 0, 1, 0), "A2": (1, 1, 0, 0, 1, 0), "A3": (1, 0, 1, 0, 0, 0),
       "A4": (1, 1, 0, 0, 1, 0), "A5": (0, 0, 0, 1, 0, 0), "A6": (1, 0, 0, 1, 0, 0)}
Q = [("human", "established", 0), ("human", "emerging", 1), ("animal", "established", 2),
     ("animal", "emerging", 3), ("plant", "established", 4), ("plant", "emerging", 5)]
with open(f"{W}/expected.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "human_established", "human_emerging", "human_either", "animal_established",
                "animal_emerging", "animal_either", "plant_established", "plant_emerging", "plant_either"])
    for s, v in EXP.items():
        w.writerow([s, v[0], v[1], v[0] + v[1], v[2], v[3], v[2] + v[3], v[4], v[5], v[4] + v[5]])
cols = ["row_type", "animal_set", "host_group", "call", "diet", "animals", "median", "q1", "q3", "min", "max"]
def dist(path, groups):
    rows = []
    for set_name, members in SETS.items():
        for hg, call, i in Q:
            if hg not in groups:
                continue
            for d in ["plant", "insect", "meat", "fish", "all"]:
                dm = [s for s in members if d == "all" or DIET[s] == d]
                if not dm:
                    continue
                rows.append({"row_type": "diet", "animal_set": set_name, "host_group": hg, "call": call,
                             "diet": d, "animals": len(dm), **P27.summary([EXP[s][i] for s in dm])})
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
dist(f"{W}/s12bg.tsv", {"human"})
dist(f"{W}/s12bj.tsv", {"animal", "plant"})
with open(f"{W}/s12bk.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["panel", "row_type", "item", "host_group", "call", "diet", "sample", "value"])
    w.writerow(["B", "box", "human established species per animal", "human", "established", "plant", "", "1"])
    for s, v in EXP.items():
        for call, i in (("established", 0), ("emerging", 1)):
            w.writerow(["B", "animal", f"human {call} species per animal", "human", call, DIET[s], s, v[i]])
EOF
SET='{"main_rule":"0.05pct_set_b","min_bp":500,"expected":{"human_established":5,"human_emerging":3,"human_either":5,"animals":6}}'
O="$W"/out
$PY -I $S "$W"/combined.tsv "$W"/animal_plant.tsv "$W"/s12bg.tsv "$W"/s12bj.tsv "$W"/s12bk.tsv "$W"/p12.tsv \
   "$W"/p17.tsv "$W"/samples "$SET" "$O" > "$W"/run.log 2>&1
PA=$O/pathogen_species_per_animal.tsv; SU=$O/pathogen_species_animals.tsv; DC=$O/distribution_check.tsv

# ---- (a) the per-animal table --------------------------------------------------------------------------------
ok "one row per animal and no more" '[ "$(tail -n +2 $PA | wc -l)" = 6 ]'
ok "every count of every animal is the hand-written one (9 columns x 6 animals)" \
  '[ "$($PY -I -c "
import csv,sys
a={r[chr(115)+chr(97)+chr(109)+chr(112)+chr(108)+chr(101)]:r for r in csv.DictReader(open(sys.argv[1]),delimiter=chr(9))}
b={r[chr(115)+chr(97)+chr(109)+chr(112)+chr(108)+chr(101)]:r for r in csv.DictReader(open(sys.argv[2]),delimiter=chr(9))}
print(sum(1 for s in b for c in b[s] if c!=chr(115)+chr(97)+chr(109)+chr(112)+chr(108)+chr(101) and a[s][c]!=b[s][c]))" $PA "$W"/expected.tsv)" = 0 ]'
OUT=human_established ok "the human calls come from the combined list: 562 established, 573 emerging, 1396 and 1505 not counted" \
  '[ "$(row $PA sample=A1)" = 1 ] && [ "$(OUT=human_emerging row $PA sample=A1)" = 1 ] && [ "$(OUT=human_established row $PA sample=A5)" = 0 ]'
OUT=animal_established ok "the animal and plant calls come from the literature table, and a call that is not established or emerging is never counted" \
  '[ "$(row $PA sample=A1)" = 1 ] && [ "$(OUT=plant_established row $PA sample=A1)" = 1 ] && [ "$(OUT=plant_emerging row $PA sample=A1)" = 0 ]'
OUT=human_either ok "either is the union of the two calls of that host group" \
  '[ "$(row $PA sample=A1)" = 2 ] && [ "$(OUT=animal_either row $PA sample=A5)" = 1 ] && [ "$(OUT=plant_either row $PA sample=A3)" = 0 ]'
OUT=animal_emerging ok "patch 26's presence rule holds: A2's single Bacillus contig is below the threshold and is not a species" \
  '[ "$(row $PA sample=A2)" = 0 ] && [ "$(row $PA sample=A5)" = 1 ]'
OUT=diet ok "the diet, the study and the three animal-set columns travel with the animal" \
  '[ "$(row $PA sample=A5)" = meat ] && [ "$(OUT=study row $PA sample=A5)" = P2 ] && [ "$(OUT=in_set_b_20mb row $PA sample=A5)" = no ] && [ "$(OUT=in_two_studies row $PA sample=A6)" = no ]'

# ---- (b) the summary ------------------------------------------------------------------------------------------
OUT=animals_with_at_least_one ok "animals with at least one species: human 5 established, 3 emerging, 5 either of 6" \
  '[ "$(row $SU "row_type=summary|host_group=human|call=established|diet=all")" = 5 ] \
   && [ "$(row $SU "row_type=summary|host_group=human|call=emerging|diet=all")" = 3 ] \
   && [ "$(row $SU "row_type=summary|host_group=human|call=either|diet=all")" = 5 ]'
OUT=animals_with_at_least_one ok "animal group 2 established, 2 emerging, 4 either; plant 3 established, 0 emerging" \
  '[ "$(row $SU "row_type=summary|host_group=animal|call=established|diet=all")" = 2 ] \
   && [ "$(row $SU "row_type=summary|host_group=animal|call=either|diet=all")" = 4 ] \
   && [ "$(row $SU "row_type=summary|host_group=plant|call=established|diet=all")" = 3 ] \
   && [ "$(row $SU "row_type=summary|host_group=plant|call=emerging|diet=all")" = 0 ]'
OUT=share_pct ok "the share is of the animals of that row, and the per-diet rows carry their own denominator" \
  '[ "$(row $SU "row_type=summary|host_group=human|call=established|diet=all")" = 83.3 ] \
   && [ "$(OUT=animals row $SU "row_type=summary|host_group=human|call=established|diet=plant")" = 2 ] \
   && [ "$(row $SU "row_type=summary|host_group=human|call=established|diet=plant")" = 100.0 ]'
OUT=animals_with_at_least_one ok "per diet: the meat animal carries no human pathogen and one animal-group one" \
  '[ "$(row $SU "row_type=summary|host_group=human|call=either|diet=meat")" = 0 ] \
   && [ "$(row $SU "row_type=summary|host_group=animal|call=emerging|diet=meat")" = 1 ]'
OUT=species_in_the_group ok "the species each call holds is reported beside the animals" \
  '[ "$(row $SU "row_type=summary|host_group=human|call=established|diet=all")" = 1 ] \
   && [ "$(row $SU "row_type=summary|host_group=human|call=either|diet=all")" = 2 ]'

# ---- (c) the checks -------------------------------------------------------------------------------------------
OUT=agrees ok "the human carrier counts agree with the expected numbers" \
  '[ "$(row $SU "row_type=check|item=human_established_animals_with_at_least_one")" = yes ] \
   && [ "$(row $SU "row_type=check|item=human_emerging_animals_with_at_least_one")" = yes ] \
   && [ "$(row $SU "row_type=check|item=human_either_animals_with_at_least_one")" = yes ] \
   && [ "$(row $SU "row_type=check|item=animals")" = yes ]'
OUT=value ok "every animal row of S12bk is compared, not only the medians, and none differs" \
  '[ "$(row $SU "row_type=check|item=human_per_animal_vs_s12bk")" = 0 ] \
   && [ "$(row $SU "row_type=check|item=samples_of_s12bk_not_here")" = 0 ] \
   && grep -q "12 animal rows compared, 0 differ" "$W"/run.log'
OUT=value ok "the per-diet distributions of S12bg and S12bj are reproduced, in all three animal sets" \
  '[ "$(row $SU "row_type=check|item=distribution_vs_s12bg")" = 0 ] \
   && [ "$(row $SU "row_type=check|item=distribution_vs_s12bj")" = 0 ] \
   && [ "$(row $SU "row_type=check|item=host_group_calls_without_a_published_distribution")" = 0 ]'
ok "distribution_check.tsv holds every statistic of every set, group, call and diet, all agreeing" \
  '[ "$(awk -F"\t" "NR>1" $DC | wc -l)" -gt 100 ] && ! awk -F"\t" "NR>1" $DC | grep -qw no \
   && [ "$(awk -F"\t" "NR>1{print \$1}" $DC | sort -u | tr "\n" " ")" = "all set_b_20mb two_studies " ]'
# One wrong value in S12bk and one wrong median in S12bg must both be caught.
$PY -I -c "
import sys
p=sys.argv[1]; out=sys.argv[2]
lines=open(p).read().split(chr(10))
for i,l in enumerate(lines):
    f=l.split(chr(9))
    if len(f)>7 and f[1]=='animal' and f[6]=='A1' and f[4]=='established':
        f[7]='9'; lines[i]=chr(9).join(f); break
open(out,'w').write(chr(10).join(lines))" "$W"/s12bk.tsv "$W"/s12bk_bad.tsv
$PY -I $S "$W"/combined.tsv "$W"/animal_plant.tsv "$W"/s12bg.tsv "$W"/s12bj.tsv "$W"/s12bk_bad.tsv "$W"/p12.tsv \
   "$W"/p17.tsv "$W"/samples "$SET" "$W"/out2 > "$W"/run2.log 2>&1
OUT=value ok "a wrong value in S12bk is found and named, and the run does not stop" \
  '[ "$(row $W/out2/pathogen_species_animals.tsv "row_type=check|item=human_per_animal_vs_s12bk")" = 1 ] \
   && [ "$(OUT=agrees row $W/out2/pathogen_species_animals.tsv "row_type=check|item=human_per_animal_vs_s12bk")" = no ] \
   && grep -q "DIFFERENCE A1 human established" "$W"/run2.log'
sed 's/^diet\tall\thuman\testablished\tplant\t2\t1/diet\tall\thuman\testablished\tplant\t2\t7/' "$W"/s12bg.tsv > "$W"/s12bg_bad.tsv
$PY -I $S "$W"/combined.tsv "$W"/animal_plant.tsv "$W"/s12bg_bad.tsv "$W"/s12bj.tsv "$W"/s12bk.tsv "$W"/p12.tsv \
   "$W"/p17.tsv "$W"/samples "$SET" "$W"/out3 > "$W"/run3.log 2>&1
OUT=agrees ok "a per-diet median that the table does not reproduce is counted and printed" \
  '[ "$(row $W/out3/pathogen_species_animals.tsv "row_type=check|item=distribution_vs_s12bg")" = no ] \
   && grep -q "DIFFERENCE all human established plant median" "$W"/run3.log \
   && [ "$(awk -F"\t" "\$11==\"no\"" $W/out3/distribution_check.tsv | wc -l)" = 1 ]'
BAD='{"main_rule":"0.05pct_set_b","min_bp":500,"expected":{"human_established":267,"human_emerging":253,"human_either":269,"animals":270}}'
$PY -I $S "$W"/combined.tsv "$W"/animal_plant.tsv "$W"/s12bg.tsv "$W"/s12bj.tsv "$W"/s12bk.tsv "$W"/p12.tsv \
   "$W"/p17.tsv "$W"/samples "$BAD" "$W"/out4 > "$W"/run4.log 2>&1
OUT=agrees ok "an expected count that does not hold is written as agrees=no with both numbers" \
  '[ "$(row $W/out4/pathogen_species_animals.tsv "row_type=check|item=human_established_animals_with_at_least_one")" = no ] \
   && [ "$(OUT=expected row $W/out4/pathogen_species_animals.tsv "row_type=check|item=human_established_animals_with_at_least_one")" = 267 ] \
   && grep -q "DIFFERENCE human_established_animals_with_at_least_one: 5 here, 267 expected" "$W"/run4.log'
ok "settings without patch 27's presence rule stop the run" \
  '! $PY -I $S "$W"/combined.tsv "$W"/animal_plant.tsv "$W"/s12bg.tsv "$W"/s12bj.tsv "$W"/s12bk.tsv "$W"/p12.tsv \
      "$W"/p17.tsv "$W"/samples "{}" "$W"/out5 > "$W"/bad5.log 2>&1 && grep -q "main_rule" "$W"/bad5.log'
ok "a calls table without one of the host groups stops the run" \
  'grep -v plant "$W"/animal_plant.tsv > "$W"/ap_bad.tsv; \
   ! $PY -I $S "$W"/combined.tsv "$W"/ap_bad.tsv "$W"/s12bg.tsv "$W"/s12bj.tsv "$W"/s12bk.tsv "$W"/p12.tsv \
      "$W"/p17.tsv "$W"/samples "$SET" "$W"/out6 > "$W"/bad6.log 2>&1 && grep -q "host group plant" "$W"/bad6.log'

# ---- (d) what is shipped --------------------------------------------------------------------------------------
ok "the count and the presence rule are imported from patches 26 and 27, never copied" \
  'grep -q "P27 = load(\"pubmed_tables_27\")" $S && grep -q "P26 = P27.P26" $S \
   && grep -q "P26.screen(animals, sdir, st)" $S && grep -q "P27.summary(" $S \
   && ! grep -qE "^def (screen|summary)\(" $S'
ok "the numbering file uses S12bl and S12bm, the next free letters of Additional file 12" \
  '[ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$4}" | tr "\n" " ")" = "S12bl S12bm " ] \
   && [ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$3}" | sort -u)" = 12 ]'
ok "no other numbering file uses S12bl or S12bm" \
  '[ "$(grep -l -E "^S12b[lm]\b" $C/paper_numbering*.tsv)" = "$N" ]'
ok "every numbered source is one of the two tables the rules build, and each caption is one line" \
  '[ "$(grep -v "^#" $N | awk -F"\t" "NR>1{print \$6}" | sort | tr "\n" " ")" = "pathogen_species_animals.tsv pathogen_species_per_animal.tsv " ] \
   && for s in $(grep -v "^#" $N | awk -F"\t" "NR>1{print \$6}"); do grep -q "\"$s\"" $SMK || exit 1; done \
   && [ "$(grep -v "^#" $N | awk -F"\t" "NR>1 && NF==6" | wc -l)" = 2 ]'
ok "the resources file carries the target of this patch" \
  '[ "$(grep -v "^#" $C/resources_39_pathogen_per_animal.tsv | awk "{print \$1}")" = post_pathogen_per_animal_39 ]'
ok "the rules write new files only: every output path is under the patch folder" \
  '[ "$($PY -I -c "
import re,sys
t=open(sys.argv[1]).read()
bad=[]
for m in re.finditer(r\"\n    output:\n((?:        .*\n)+)\", t):
    for line in m.group(1).strip().split(chr(10)):
        v=line.split(\"=\",1)[-1].strip().rstrip(\",\")
        if \"P39\" not in v:
            bad.append(v)
print(len(bad))" $SMK)" = 0 ]'
ok "the rules define only their own names and read patch 33's finished tables" \
  '! grep -nE "^(P[0-9]+[A-Z_]*|[A-Z_]+) *=" $SMK | grep -vE "^[0-9]+:P39" \
   && grep -q "{P33}/human_pathogens_combined.tsv" $SMK && grep -q "{P33}/figure/figure_2_data.tsv" $SMK'
ok "the target, the table step and the docs are named in the rule file" \
  'grep -q "rule post_pathogen_per_animal_39:" $SMK && grep -q "rule post_pathogen_per_animal_39_tables:" $SMK \
   && grep -q "docs/csc/post/p39_pathogen_per_animal.md" $SMK && [ -f docs/csc/post/p39_pathogen_per_animal.md ]'
ok "the expected counts of the rule file are Anbu's 267 / 253 / 269 and 270 animals" \
  'grep -q "\"human_established\": 267" $SMK && grep -q "\"human_emerging\": 253" $SMK \
   && grep -q "\"human_either\": 269" $SMK && grep -q "\"animals\": 270" $SMK'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

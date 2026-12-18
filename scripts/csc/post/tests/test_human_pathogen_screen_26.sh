#!/usr/bin/env bash
# Patch 26 (human_pathogen_screen_26.py) on six small built animals and a built names.dmp / nodes.dmp: standard
# library, no CSC file read. The point of the patch - matching by taxon number instead of by name - is checked against
# a plain name match written here as a second implementation, not against the tested code. The real list file
# config/csc/post/bartlett_2022_human_pathogens.tsv is read as it is shipped.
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

# ---- the built taxonomy ---------------------------------------------------------------------------------------------
# Bacteria 2 > Pseudomonadota 1224 > Escherichia 561 > E. coli 562 > E. coli K-12 83333 (strain)
#                                  > Klebsiella 570 > K. pneumoniae 573 > subsp. ozaenae 574 (subspecies)
#            > Bacillota 1239 > Paraclostridium 2726937 > P. sordellii 1505 (synonym: Clostridium sordellii)
#                             > Bacillus 1386 > B. cereus 1396
#            (Acinetobacter 470 > A. pittii 48296: on the list, never on a contig)
# 620 is given the rank genus on purpose, so a list name that resolves only above species has a case here.
cat > "$W"/names.dmp <<'EOF'
2	|	Bacteria	|		|	scientific name	|
1224	|	Pseudomonadota	|		|	scientific name	|
561	|	Escherichia	|		|	scientific name	|
562	|	Escherichia coli	|		|	scientific name	|
83333	|	Escherichia coli K-12	|		|	scientific name	|
570	|	Klebsiella	|		|	scientific name	|
573	|	Klebsiella pneumoniae	|		|	scientific name	|
574	|	Klebsiella pneumoniae subsp. ozaenae	|		|	scientific name	|
1239	|	Bacillota	|		|	scientific name	|
2726937	|	Paraclostridium	|		|	scientific name	|
1505	|	Paraclostridium sordellii	|		|	scientific name	|
1505	|	Clostridium sordellii	|		|	synonym	|
1386	|	Bacillus	|		|	scientific name	|
1396	|	Bacillus cereus	|		|	scientific name	|
470	|	Acinetobacter	|		|	scientific name	|
48296	|	Acinetobacter pittii	|		|	scientific name	|
620	|	Shigella	|		|	scientific name	|
620	|	Shigella dysenteriae	|		|	equivalent name	|
48296	|	Acinetobacter pittii Nemec et al. 2011	|		|	authority	|
1301	|	Streptococcus	|		|	scientific name	|
1313	|	Streptococcus pneumoniae (Klein 1884) Chester 1901 (Approved Lists 1980)	|		|	authority	|
EOF
cat > "$W"/nodes.dmp <<'EOF'
1	|	1	|	no rank	|
2	|	1	|	superkingdom	|
1224	|	2	|	phylum	|
561	|	1224	|	genus	|
562	|	561	|	species	|
83333	|	562	|	strain	|
570	|	1224	|	genus	|
573	|	570	|	species	|
574	|	573	|	subspecies	|
1239	|	2	|	phylum	|
2726937	|	1239	|	genus	|
1505	|	2726937	|	species	|
1386	|	1239	|	genus	|
1396	|	1386	|	species	|
470	|	1224	|	genus	|
48296	|	470	|	species	|
620	|	1224	|	genus	|
1301	|	1239	|	genus	|
1313	|	1301	|	species	|
EOF

# ---- the built list (the real file's columns) -------------------------------------------------------------------------
# Row 2 is the renamed-taxon case Anbu named: the list says Clostridium sordellii, Kraken2 says Paraclostridium
# sordellii. Row 3 resolves to a subspecies and is lifted to the species. Row 5 ends in the workbook's mojibake
# no-break space. Rows 4 and 6 are the two ways a name is lost.
printf 'superkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\tyear\tstatus\treference\n' > "$W"/list.tsv
{ printf 'Bacteria\tx\tx\tx\tx\tEscherichia\tcoli\t1885\testablished\tt\n'
  printf 'Bacteria\tx\tx\tx\tx\tClostridium\tsordellii\t1922\testablished\tt\n'
  printf 'Bacteria\tx\tx\tx\tx\tKlebsiella\tpneumoniae subsp. ozaenae\t1925\tputative\tt\n'
  printf 'Bacteria\tx\tx\tx\tx\tClostridium\tbotulinum\t1897\testablished\tt\n'
  printf 'Bacteria\tx\tx\tx\tx\tAcinetobacter\tpittiiÂ¬Â \t2011\testablished\tt\n'
  printf 'Bacteria\tx\tx\tx\tx\tShigella\tdysenteriae\t1897\testablished\tt\n'
  printf 'Bacteria\tx\tx\tx\tx\tStreptococcus\tpneumoniae\t1886\testablished\tt\n'; } >> "$W"/list.tsv
# the mojibake is the two characters the workbook left behind; write them as bytes so the file is the real shape
$PY -I - "$W"/list.tsv <<'EOF'
import sys
p = sys.argv[1]
s = open(p, encoding="utf-8").read().replace("pittiiÂ¬Â ", "pittii¬†")
open(p, "w", encoding="utf-8").write(s)
EOF
ok "the built list carries the trailing mojibake of the real file" 'grep -q "pittii¬†" "$W"/list.tsv'

# ---- six built animals ------------------------------------------------------------------------------------------------
# contigs per animal (every contig 600 bp, one host contig each; threshold 2 contigs for every animal):
#   A1 plant  562 x3, 1505 x2, 573 x2      A2 plant  562 x3, 573 x2, 1396 x1 (below the threshold)
#   A3 insect 562 x2, 1505 x2              A4 insect 562 x2, 573 x2
#   A5 meat   1396 x2                      A6 fish   562 x2, 1396 x2
# A5 carries no E. coli, so E. coli has 5 of 6 carriers and is testable (all six would make the chi-square undefined).
$PY -I - "$W" <<'EOF'
import gzip, os, sys
W = sys.argv[1]
REPORT = [("U", "0", 0, "unclassified"), ("R", "1", 0, "root"), ("D", "2", 1, "Bacteria"),
          ("P", "1224", 2, "Pseudomonadota"), ("G", "561", 3, "Escherichia"), ("S", "562", 4, "Escherichia coli"),
          ("S1", "83333", 5, "Escherichia coli K-12"), ("G", "570", 3, "Klebsiella"),
          ("S", "573", 4, "Klebsiella pneumoniae"), ("P", "1239", 2, "Bacillota"),
          ("G", "2726937", 3, "Paraclostridium"), ("S", "1505", 4, "Paraclostridium sordellii"),
          ("G", "1386", 3, "Bacillus"), ("S", "1396", 4, "Bacillus cereus"),
          ("D", "2759", 1, "Eukaryota"), ("S", "9606", 2, "Homo sapiens")]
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
        h.write(f"c{i}\t600\t9606\tyes\n")                       # host, never counted
        h.write(f"c{i + 1}\t400\t562\tno\n")                     # under 500 bp, never counted
EOF
# patch 12's by_animal.tsv (diet, study and the three animal sets) and patch 17's S12ai (threshold and counts)
{ printf 'sample\tstudy\tspecies\tdiet\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tplant\tyes\tyes\tyes\nA2\tP1\tsp2\tplant\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tyes\tyes\tyes\nA4\tP1\tsp4\tinsect\tyes\tyes\tyes\n'
  printf 'A5\tP2\tsp5\tmeat\tyes\tno\tno\nA6\tP2\tsp6\tfish\tyes\tyes\tno\n'; } > "$W"/p12_by_animal.tsv
s12ai() { printf 'sample\tstudy\tspecies\tdiet\tcontigs_needed_0.05pct_set_b\tphyla_n_0.05pct_set_b\tgenera_n_0.05pct_set_b\tspecies_n_0.05pct_set_b\n'
  printf 'A1\tP1\tsp1\tplant\t2\t2\t3\t3\nA2\tP1\tsp2\tplant\t2\t1\t2\t2\nA3\tP1\tsp3\tinsect\t2\t2\t2\t2\n'
  printf 'A4\tP1\tsp4\tinsect\t2\t1\t2\t2\nA5\tP2\tsp5\tmeat\t2\t%s\t1\t1\nA6\tP2\tsp6\tfish\t2\t2\t2\t2\n' "$1"; }
s12ai 1 > "$W"/p17_by_animal.tsv

SET='{"expected_list_rows":7,"n_perm":200,"seed":7}'
$PY -I $P/human_pathogen_screen_26.py "$W"/list.tsv "$W"/names.dmp "$W"/nodes.dmp "$W"/p12_by_animal.tsv \
    "$W"/p17_by_animal.tsv "$W"/samples config/csc/post/ncbi_to_gtdb_names_patch12.tsv "$SET" "$W"/out > "$W"/run.log
F=$W/out/taxa_found.tsv; D=$W/out/pathogen_species_diet.tsv; T=$W/out/pathogen_per_animal_tests.tsv
U=$W/out/list_names_unmatched.tsv; RSV=$W/out/list_name_resolution.tsv

# ---- the screen is Anbu's rule, checked against S12ai ------------------------------------------------------------------
OUT=animals ok "S12an: E. coli in 5 of the 6 animals (A5 has none), the strain contigs of A5 are not E. coli's" '[ "$(row $F taxid=562)" = 5 ]'
OUT=animals ok "S12an: B. cereus in 2 animals (A2's single contig is below the threshold)" '[ "$(row $F taxid=1396)" = 2 ]'
OUT=plant_animals ok "S12an: K. pneumoniae in both plant animals, one insect animal" '[ "$(row $F taxid=573)" = 2 ] && [ "$(OUT=insect_animals row $F taxid=573)" = 1 ]'
ok "S12an: the host contig and the 400 bp contig are not counted (no Homo sapiens row)" '! cut -f3 $F | grep -q "Homo sapiens"'
ok "the per-animal counts are checked against S12ai: a wrong phyla_n stops the step" \
  's12ai 2 > "$W"/bad.tsv; ! $PY -I $P/human_pathogen_screen_26.py "$W"/list.tsv "$W"/names.dmp "$W"/nodes.dmp \
     "$W"/p12_by_animal.tsv "$W"/bad.tsv "$W"/samples config/csc/post/ncbi_to_gtdb_names_patch12.tsv "$SET" \
     "$W"/bad_out > "$W"/bad.log 2>&1 && grep -q "A5: 1 phyla under rule 0.05pct_set_b, S12ai says 2" "$W"/bad.log'

# ---- matching by taxon number, not by name -----------------------------------------------------------------------------
OUT=pathogen_status ok "S12ao: Clostridium sordellii of the list matches Paraclostridium sordellii through the synonym" '[ "$(row $D taxid=1505)" = established ] && [ "$(OUT=list_names row $D taxid=1505)" = "Clostridium sordellii" ]'
OUT=pathogen_status ok "S12ao: a subspecies name is lifted to its species (K. pneumoniae, putative)" '[ "$(row $D taxid=573)" = putative ]'
OUT=on_pathogen_list ok "S12an: B. cereus is found but not on the list" '[ "$(row $F taxid=1396)" = no ]'
ok "S12ao holds the three matched species and nothing else" '[ "$(tail -n +2 $D | wc -l)" = 3 ]'
# second implementation: a plain match of the list names against the Kraken2 names of the species found
$PY -I - "$W"/list.tsv "$F" > "$W"/plain.txt <<'EOF'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline=""), delimiter="\t"))
listed = {f'{r["genus"]} {r["species"]}'.strip() for r in rows}
found = {r["ncbi_name"] for r in csv.DictReader(open(sys.argv[2], newline=""), delimiter="\t") if r["rank"] == "species"}
print(len(listed & found))
EOF
ok "a plain name match finds 1 of the 3 species the taxon numbers find (the reason the name match loses names)" '[ "$(cat "$W"/plain.txt)" = 1 ]'

# ---- the genus is flagged, never counted as a pathogen taxon ------------------------------------------------------------
OUT=genus_holds_listed_species ok "S12an: Escherichia and Paraclostridium hold a listed species, Bacillus does not" '[ "$(row $F taxid=561)" = yes ] && [ "$(row $F taxid=2726937)" = yes ] && [ "$(row $F taxid=1386)" = no ]'
OUT=on_pathogen_list ok "S12an: a genus is never on the list itself (NA), and a phylum neither" '[ "$(row $F taxid=561)" = NA ] && [ "$(row $F taxid=1224)" = NA ]'
OUT=listed_species_in_genus ok "S12an: the listed species of Escherichia is named on the genus row" '[ "$(row $F taxid=561)" = "Escherichia coli" ]'
OUT=gtdb_tk_name ok "S12an: gtdb_tk_name is empty where the pipeline asserts no conversion" '[ -z "$(row $F taxid=562)" ]'

# ---- the unmatched names (S12aq) ----------------------------------------------------------------------------------------
ok "S12aq: two names are lost, numbered 1 and 2" '[ "$(tail -n +2 $U | wc -l)" = 2 ] && [ "$(cut -f1 $U | tail -n +2 | tr "\n" " ")" = "1 2 " ]'
OUT=matched_pass ok "pass 1 matches a list name against the full text of a names.dmp entry" \
  '[ "$(row $RSV list_name="Escherichia coli")" = "1 (full name)" ]'
OUT=matched_pass ok "pass 2 matches a name names.dmp stores only with its author and year" \
  '[ "$(row $RSV list_name="Streptococcus pneumoniae")" = "2 (name before the authority)" ] \
   && [ "$(OUT=species_taxids row $RSV list_name="Streptococcus pneumoniae")" = 1313 ]'
OUT=found_on_contigs ok "the pass 2 name is on no contig here, so no count of the screen moves" \
  '[ "$(row $RSV list_name="Streptococcus pneumoniae")" = no ]'
OUT=reason_unmatched ok "S12aq: Clostridium botulinum is in no name class of names.dmp" '[ "$(row $U list_name="Clostridium botulinum")" = "no name of these classes in names.dmp" ]'
OUT=reason_unmatched ok "S12aq: Shigella dysenteriae resolves only to a genus here, so it matches nothing" '[ "$(row $U list_name="Shigella dysenteriae")" = "resolves only above the rank species" ]'
OUT=found_on_contigs ok "the mojibake name is cleaned and resolved (A. pittii), but it is on no contig" '[ "$(row $RSV list_name="Acinetobacter pittii")" = no ] && [ "$(OUT=resolved row $RSV list_name="Acinetobacter pittii")" = yes ]'
ok "every list name has one row of the resolution table" '[ "$(tail -n +2 $RSV | wc -l)" = 7 ]'

# ---- the tests ----------------------------------------------------------------------------------------------------------
OUT=tested ok "S12ao: only the species in at least 5 animals is tested" '[ "$(row $D taxid=562)" = yes ] && [ "$(row $D taxid=573)" = no ] && [ "$(row $D taxid=1505)" = no ]'
OUT=q_bh_asymptotic ok "S12ao: the untested species have no q, the tested one has q = p (one test)" '[ "$(row $D taxid=573)" = NA ] && [ "$(row $D taxid=562)" = "$(OUT=p_asymptotic row $D taxid=562)" ]'
OUT=min_animals_tested ok "S12ao: the floor of 5 animals is written into the table" '[ "$(row $D taxid=1505)" = 5 ]'
# A1 2 established, A2 1, A3 2, A4 1, A5 0, A6 1; putative (K. pneumoniae) in A1, A2 and A4.
OUT=median ok "S12ap: established species per animal, plant 1.5, insect 1.5, meat 0, fish 1" '[ "$(row $T row_type=diet animal_set=all pathogen_status=established diet=plant)" = 1.5 ] && [ "$(row $T row_type=diet animal_set=all pathogen_status=established diet=insect)" = 1.5 ] && [ "$(row $T row_type=diet animal_set=all pathogen_status=established diet=meat)" = 0 ] && [ "$(row $T row_type=diet animal_set=all pathogen_status=established diet=fish)" = 1 ]'
OUT=max ok "S12ap: putative species per animal are 0 or 1 (K. pneumoniae alone)" '[ "$(row $T row_type=test animal_set=all pathogen_status=putative)" = 1 ] && [ "$(OUT=min row $T row_type=test animal_set=all pathogen_status=putative)" = 0 ]'
ok "S12ap: the three animal sets of patch 12 are all there" '[ "$(cut -f2 $T | tail -n +2 | sort -u | tr "\n" " ")" = "all set_b_20mb two_studies " ]'
OUT=animals ok "S12ap: set_b_20mb holds 5 animals, two_studies 4" '[ "$(row $T row_type=test animal_set=set_b_20mb pathogen_status=established)" = 5 ] && [ "$(row $T row_type=test animal_set=two_studies pathogen_status=established)" = 4 ]'
ok "S12ap: q_bh_asymptotic and q_bh_asymptotic_within_set are both written" 'head -1 $T | grep -q "q_bh_asymptotic" && head -1 $T | grep -q "q_bh_asymptotic_within_set"'

# ---- the shipped list file ---------------------------------------------------------------------------------------------
L=config/csc/post/bartlett_2022_human_pathogens.tsv
$PY -I - "$L" > "$W"/real.txt <<'EOF'
import csv, sys, collections
rows = [r for r in csv.DictReader((l for l in open(sys.argv[1], newline="") if not l.startswith("#")), delimiter="\t")]
c = collections.Counter(r["status"] for r in rows)
moj = sum(1 for r in rows if "¬†" in r["genus"] + r["species"])
print(len(rows), c["established"], c["putative"], moj, len({r["superkingdom"] for r in rows}))
EOF
ok "the shipped list is 1,513 species, 1,110 established and 403 putative, all Bacteria, 28 with the mojibake" '[ "$(cat "$W"/real.txt)" = "1513 1110 403 28 1" ]'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

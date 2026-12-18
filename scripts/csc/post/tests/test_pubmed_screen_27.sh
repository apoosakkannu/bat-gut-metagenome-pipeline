#!/usr/bin/env bash
# Patch 27 (pubmed_screen_27.py and pubmed_tables_27.py) on the six small built animals of the patch 26 test and a
# built names.dmp / nodes.dmp: standard library, no CSC file read AND NO NETWORK. The searches of step 1 are checked
# through its --dry-run, which prints the exact query text without asking PubMed anything; step 2 runs on a built
# pubmed_counts.tsv / pubmed_titles.tsv. taxa_all_ncbi.tsv is not built by hand: patch 26 is run first, so the test
# also checks that the two patches fit together. The shipped config/csc/post/pathogen_calls_animal_plant.tsv and
# config/csc/post/pubmed_extra_species.tsv are read as they are shipped.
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

# ---- the built taxonomy and animals (the patch 26 test's, unchanged) --------------------------------------------------
# Bacteria 2 > Pseudomonadota 1224 > Escherichia 561 > E. coli 562 > E. coli K-12 83333 (strain)
#                                  > Klebsiella 570 > K. pneumoniae 573
#            > Bacillota 1239 > Paraclostridium 2726937 > P. sordellii 1505 (synonym: Clostridium sordellii)
#                             > Bacillus 1386 > B. cereus 1396
#            (Acinetobacter 470 > A. pittii 48296: never on a contig; Shigella 620 has the rank genus on purpose)
cat > "$W"/names.dmp <<'EOF'
2	|	Bacteria	|		|	scientific name	|
1224	|	Pseudomonadota	|		|	scientific name	|
561	|	Escherichia	|		|	scientific name	|
562	|	Escherichia coli	|		|	scientific name	|
562	|	Bacillus coli	|		|	synonym	|
83333	|	Escherichia coli K-12	|		|	scientific name	|
570	|	Klebsiella	|		|	scientific name	|
573	|	Klebsiella pneumoniae	|		|	scientific name	|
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
562	|	environmental samples	|		|	synonym	|
562	|	Escherichia O24:H4	|		|	equivalent name	|
1505	|	Clostridium novyi-NT	|		|	synonym	|
1396	|	"Bacillus albolactis"	|		|	synonym	|
1396	|	'Bacillus cereus sensu lato'	|		|	synonym	|
1396	|	Mycobacterium w	|		|	synonym	|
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
1239	|	2	|	phylum	|
2726937	|	1239	|	genus	|
1505	|	2726937	|	species	|
1386	|	1239	|	genus	|
1396	|	1386	|	species	|
470	|	1224	|	genus	|
48296	|	470	|	species	|
620	|	1224	|	genus	|
EOF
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
        h.write(f"c{i}\t600\t9606\tyes\n")
        h.write(f"c{i + 1}\t400\t562\tno\n")
EOF
{ printf 'sample\tstudy\tspecies\tdiet\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tplant\tyes\tyes\tyes\nA2\tP1\tsp2\tplant\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tyes\tyes\tyes\nA4\tP1\tsp4\tinsect\tyes\tyes\tyes\n'
  printf 'A5\tP2\tsp5\tmeat\tyes\tno\tno\nA6\tP2\tsp6\tfish\tyes\tyes\tno\n'; } > "$W"/p12.tsv
{ printf 'sample\tstudy\tspecies\tdiet\tcontigs_needed_0.05pct_set_b\tphyla_n_0.05pct_set_b\tgenera_n_0.05pct_set_b\tspecies_n_0.05pct_set_b\n'
  printf 'A1\tP1\tsp1\tplant\t2\t2\t3\t3\nA2\tP1\tsp2\tplant\t2\t1\t2\t2\nA3\tP1\tsp3\tinsect\t2\t2\t2\t2\n'
  printf 'A4\tP1\tsp4\tinsect\t2\t1\t2\t2\nA5\tP2\tsp5\tmeat\t2\t1\t1\t1\nA6\tP2\tsp6\tfish\t2\t2\t2\t2\n'; } > "$W"/p17.tsv

# ---- taxa_all_ncbi.tsv comes from patch 26, not from this test ---------------------------------------------------------
printf 'superkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\tyear\tstatus\treference\n' > "$W"/list.tsv
printf 'Bacteria\tx\tx\tx\tx\tEscherichia\tcoli\t1885\testablished\tt\n' >> "$W"/list.tsv
$PY -I $P/human_pathogen_screen_26.py "$W"/list.tsv "$W"/names.dmp "$W"/nodes.dmp "$W"/p12.tsv "$W"/p17.tsv \
    "$W"/samples - '{"expected_list_rows":1,"n_perm":200,"seed":7}' "$W"/p26 > "$W"/p26.log
TAXA=$W/p26/taxa_found.tsv
OUT=animals ok "the patch 26 table this patch reads holds E. coli in 5 animals" '[ "$(row $TAXA taxid=562)" = 5 ]'

# ---- step 1: which species are searched, and with which names ----------------------------------------------------------
# Below the 5-animal cut-off: P. sordellii (2), B. cereus (2), K. pneumoniae (3). The extra file puts the first two
# back - P. sordellii under its OLD name - adds A. pittii, which is on no contig, and a name that is only a genus.
{ printf 'species\tsource\tnote\n'
  printf 'Clostridium sordellii\ttest\tthe old name of the taxon Kraken2 calls Paraclostridium sordellii\n'
  printf 'Bacillus cereus\ttest\t\n'
  printf 'Acinetobacter pittii\ttest\ton no contig here\n'
  printf 'Shigella dysenteriae\ttest\tresolves only to a genus in this built taxonomy\n'
  printf 'Nonexistent name\ttest\tin no name class of names.dmp\n'; } > "$W"/extra.tsv
FSET='{"min_animals":5,"max_names_per_query":10,"retmax_counts":5,"retmax_titles":8,"title_groups":["animal","plant"]}'
$PY -I $P/pubmed_screen_27.py "$TAXA" "$W"/extra.tsv "$W"/names.dmp "$W"/nodes.dmp "$FSET" "$W"/fetch \
    --dry-run > "$W"/dry.txt 2> "$W"/dry.err
ok "step 1 searches 4 species: the one over the cut-off and the three resolvable extra names" \
  'grep -q "species to search: 4" "$W"/dry.txt'
ok "step 1 counts the two unresolvable extra names as skipped" \
  'grep -q "skipped (no proper species name or no taxon number): 2" "$W"/dry.txt'
OUT=reason ok "a name that resolves only to a genus is skipped with its reason" \
  '[ "$(row $W/fetch/pubmed_skipped.tsv name="Shigella dysenteriae")" = "no species taxon number for this name in names.dmp" ]'
ok "the extra species that is on no contig is still searched" 'grep -q "Acinetobacter pittii" "$W"/dry.txt'
ok "every searched species gets the five query groups" \
  '[ "$(awk -F"\t" "NF==4{print \$3}" "$W"/dry.txt | sort -u | tr "\n" " ")" = "animal disease_any human mentions plant " ]' \
   && ok "the dry run lists every searched species" '[ "$(awk -F"\t" "NF==4{print \$2}" "$W"/dry.txt | sort -u | wc -l)" = 4 ]'
ok "the old name is OR-ed into the query of the taxon that now carries it (the patch 26 taxid rule, reversed)" \
  'grep -P "^Paraclostridium sordellii\t1505\tmentions\t" "$W"/dry.txt | grep -q "\"Paraclostridium sordellii\"\[tiab\] OR \"Clostridium sordellii\"\[tiab\]"'
ok "a synonym of the species itself is OR-ed in too (Bacillus coli for E. coli)" \
  'grep -P "^Escherichia coli\t562\tmentions\t" "$W"/dry.txt | grep -q "\"Bacillus coli\"\[tiab\]"'
ok "a strain name that lifts to the species is NOT put into the query" '! grep -q "K-12" "$W"/dry.txt'
ok "the animal query excludes humans and the laboratory models" \
  'grep -P "\tanimal\t" "$W"/dry.txt | head -1 | grep -q "animals\[mh\] NOT humans\[mh\] NOT \"disease models, animal\"\[mh\] NOT mice\[mh\] NOT rats\[mh\]"'
ok "the plant query asks for plants[mh] or plant diseases[mh]" \
  'grep -P "\tplant\t" "$W"/dry.txt | head -1 | grep -q "(plants\[mh\] OR \"plant diseases\"\[mh\])"'
ok "a dry run writes no counts and no titles file" '[ ! -e "$W"/fetch/pubmed_counts.tsv ] && [ ! -e "$W"/fetch/pubmed_titles.tsv ]'

# ---- patch 28: only a genus word plus a lowercase species word reaches a query -----------------------------------------
# The names are the ones Anbu found in the queries of 15 December (29 of 852 species).
$PY -I - $P > "$W"/plain.txt <<'EOF'
import importlib.util, sys
spec = importlib.util.spec_from_file_location("ps27", sys.argv[1] + "/pubmed_screen_27.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
KEEP = ["Clostridium sordellii", "'Vibrio eltor'", '"Flavobacterium farinofermentans"',
        "'Acinetobacter variabilis", "'Corynebacterium asperum'", "'Alcaligenes odorans'"]
DROP = ["environmental samples", "78 group", "CNW group", "group EF-9", "Organism LC", "Mycobacterium w",
        "bacillus Calmette-Guerin", "Clostridium novyi-NT", "EAEC 042", "Escherichia O24:H4",
        "Escherichia/Shigella flexneri", "Bacillus cholerae-suis", "Achromobacter gr.D.V.",
        "Escherichia coli K-12", "Actinobacillus equuli-like", "Corynebacterium magnusson-holth",
        "Fusobacterium plauti-vincenti", "Pleuropneumonia cerebri-muris", "Actinomyces pseudo-necro-phorus"]
print("kept", sum(1 for n in KEEP if m.plain_binomial(n)), "of", len(KEEP))
print("dropped", sum(1 for n in DROP if not m.plain_binomial(n)), "of", len(DROP))
print("unquoted", m.unquote("'Vibrio eltor'"), "|", m.unquote("'Acinetobacter variabilis"))
EOF
ok "the quoted names are kept and the 19 malformed ones are dropped" \
  'grep -q "^kept 6 of 6$" "$W"/plain.txt && grep -q "^dropped 19 of 19$" "$W"/plain.txt'
ok "a kept name goes into the query without its quote marks, balanced or not" \
  'grep -qF "unquoted Vibrio eltor | Acinetobacter variabilis" "$W"/plain.txt'
ok "a name that is not a plain binomial is not in any query of the dry run" \
  '! grep -qE "environmental samples|Escherichia O24:H4|novyi-NT|sensu lato|Mycobacterium w" "$W"/dry.txt'
$PY -I - $P "$W" > "$W"/namerows.txt <<'EOF'
import importlib.util, sys
spec = importlib.util.spec_from_file_location("ps27", sys.argv[1] + "/pubmed_screen_27.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
W = sys.argv[2]
nodes = m.load_nodes(f"{W}/nodes.dmp")
by_species, _by_name, _sci = m.load_names(f"{W}/names.dmp", nodes, m.DEFAULTS["name_classes"])
used, rows = m.names_for("1396", "Bacillus cereus", by_species, m.DEFAULTS)
print("query:", "; ".join(used))
for r in rows:
    print("row:", r["name"], "|", r["used_in_query"], "|", r["reason_not_used"])
EOF
ok "every name that is not used is recorded with the new reason" \
  '[ "$(grep -c "| no | not a genus word plus a lowercase species word of at least three letters" "$W"/namerows.txt)" = 2 ]'
ok "the recorded name is the names.dmp text, the query holds the unquoted one" \
  'grep -qF "row: \"Bacillus albolactis\" | yes |" "$W"/namerows.txt \
   && grep -qF "query: Bacillus cereus; Bacillus albolactis" "$W"/namerows.txt'
ok "a quoted synonym reaches the query unquoted (Bacillus albolactis for B. cereus)" \
  'grep -P "^Bacillus cereus\t1396\tmentions\t" "$W"/dry.txt | grep -q "\"Bacillus albolactis\"\[tiab\]" \
   && ! grep -q "'"'"'Bacillus" "$W"/dry.txt'


# ---- step 1's output, built here (the real one is fetched on the login node) --------------------------------------------
mkdir -p "$W"/fetch
$PY -I - "$W" <<'EOF'
import csv, sys
W = sys.argv[1]
GROUPS = ["mentions", "disease_any", "human", "animal", "plant"]
SP = [("Escherichia coli", "562", "5", "yes", "taxa_all_ncbi (>= 5 animals; on the human pathogen list of Table S12ao)"),
      ("Paraclostridium sordellii", "1505", "2", "yes", "pubmed_extra_species (test)"),
      ("Bacillus cereus", "1396", "2", "yes", "taxa_all_ncbi (plant-pathogen genus Bacillus)"),
      ("Acinetobacter pittii", "48296", "0", "no", "pubmed_extra_species (test)")]
cols = ["ncbi_name", "taxid", "rank", "animals", "found_on_contigs", "source", "search_date", "names_in_query_n",
        "names_in_query", "names_dropped"] + [c for g in GROUPS for c in (f"{g}_n", f"{g}_pmids", f"{g}_query")]
with open(f"{W}/fetch/pubmed_counts.tsv", "w", newline="") as h:
    w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n"); w.writeheader()
    for name, taxid, animals, found, source in SP:
        r = {"ncbi_name": name, "taxid": taxid, "rank": "species", "animals": animals, "found_on_contigs": found,
             "source": source, "search_date": "2026-12-15", "names_in_query_n": 1, "names_in_query": name,
             "names_dropped": ""}
        for i, g in enumerate(GROUPS):
            r[f"{g}_n"] = str(10 + i)
            r[f"{g}_pmids"] = "1,2,3"
            r[f"{g}_query"] = f'"{name}"[tiab] AND {g}'
        w.writerow(r)
with open(f"{W}/fetch/pubmed_titles.tsv", "w", newline="") as h:
    w = csv.DictWriter(h, ["ncbi_name", "taxid", "host_group", "rank_in_result", "pmid", "year", "journal", "title",
                           "search_date"], delimiter="\t", lineterminator="\n"); w.writeheader()
    for name, taxid, _a, _f, _s in SP:
        for hg in ("animal", "plant"):
            for k in (1, 2):
                w.writerow({"ncbi_name": name, "taxid": taxid, "host_group": hg, "rank_in_result": k,
                            "pmid": f"{taxid}{hg[0]}{k}", "year": "2024", "journal": "J Test",
                            "title": f"{name} and {hg} disease, part {k}", "search_date": "2026-12-15"})
EOF
calls() { printf 'species\ttaxid\thost_group\tcall\tn_supporting_papers\tsupporting_PMIDs\tnote\tother_papers_read\n'
  printf 'Escherichia coli\t562\tanimal\testablished\t3\t1,2,3\t\t91,92\n'
  printf 'Paraclostridium sordellii\t1505\tanimal\temerging\t2\t4,5\t\t\n'
  printf 'Bacillus cereus\t1396\tplant\t%s\t0\t\tbiocontrol only\t6\n' "$1"
  printf 'Acinetobacter pittii\t48296\tanimal\tneeds_check\t0\t\topen\t7\n'; }
calls beneficial_or_commensal > "$W"/calls.tsv
# ---- the two published lists (built here; the real ones are never in the repository) ------------------------------------
# MBPD names P. sordellii under its OLD name and B. cereus; NEMESISdb's fish list names E. coli, and its human list
# names a species of the classification that is called beneficial_or_commensal, which is the comparison's whole point.
mkdir -p "$W"/lists
{ printf 'genus\tspecies\tmbpd_type\n'
  printf 'Clostridium\tClostridium sordellii\tAnimal\n'
  printf 'Bacillus\tBacillus cereus\tPlant\n'
  printf 'Bacillus\tBacillus cereus\tZoonotic\n'
  printf 'Nonexistent\tNonexistent name\tAnimal\n'; } > "$W"/lists/mbpd_species_types.tsv
printf 'Bacillus cereus\n' > "$W"/lists/Human_sp_pathogens_list.txt
printf '# NEMESISdb fish list\nEscherichia coli\n\n' > "$W"/lists/Fish_sp_pathogens_list.txt
# Crustacean_sp_pathogens_list.txt is deliberately absent: a missing file must not stop the step
{ printf 'column\tlist\tfile\tformat\tname_column\tvalue_column\tvalue\tcitation\n'
  printf 'in_MBPD\tMBPD\tmbpd_species_types.tsv\ttsv\tspecies\tmbpd_type\t\ttest\n'
  printf 'in_NEMESISdb\tNEMESISdb human\tHuman_sp_pathogens_list.txt\tlines\t\t\tHuman\ttest\n'
  printf 'in_NEMESISdb\tNEMESISdb fish\tFish_sp_pathogens_list.txt\tlines\t\t\tFish\ttest\n'
  printf 'in_NEMESISdb\tNEMESISdb crustacean\tCrustacean_sp_pathogens_list.txt\tlines\t\t\tCrustacean\ttest\n'; } > "$W"/lists.tsv

SET='{"n_perm":200,"seed":7}'
$PY -I $P/pubmed_tables_27.py "$W"/fetch/pubmed_counts.tsv "$W"/fetch/pubmed_titles.tsv "$W"/calls.tsv "$TAXA" \
    "$W"/names.dmp "$W"/nodes.dmp "$W"/lists.tsv "$W"/lists "$W"/p12.tsv "$W"/p17.tsv "$W"/samples "$SET" "$W"/out > "$W"/run.log
C=$W/out/pubmed_counts_by_species.tsv; T=$W/out/pubmed_titles_by_species.tsv; K=$W/out/pathogen_calls.tsv
D=$W/out/pathogen_calls_species_diet.tsv; A=$W/out/pathogen_calls_per_animal.tsv; X=$W/out/calls_check.tsv

# ---- (a) the counts, (b) the titles -------------------------------------------------------------------------------------
# the query text holds double quotes, so the cell is csv-quoted in the TSV (the pipeline's read() unquotes it again)
cell() { $PY -I - "$1" "$2" "$3" "$4" <<'EOF'
import csv, sys
for r in csv.DictReader(open(sys.argv[1], newline=""), delimiter="\t"):
    if r[sys.argv[2]] == sys.argv[3]:
        print(r[sys.argv[4]]); break
EOF
}
ok "S12ar: the exact query text of every group is in the table" \
  '[ "$(cell $C taxid 562 mentions_query)" = "\"Escherichia coli\"[tiab] AND mentions" ] \
   && [ "$(cell $C taxid 562 plant_query)" = "\"Escherichia coli\"[tiab] AND plant" ]'
OUT=search_date ok "S12ar: the search date is in the table" '[ "$(row $C taxid=562)" = 2026-12-15 ]'
OUT=found_on_contigs ok "S12ar: the extra species that is on no contig is marked" '[ "$(row $C taxid=48296)" = no ]'
OUT=call_animal ok "S12ar: the call is carried beside the counts" '[ "$(row $C taxid=562)" = established ] && [ "$(OUT=call_plant row $C taxid=1396)" = beneficial_or_commensal ]'
ok "S12ar and S12as carry the GTDB-Tk name column beside the NCBI name" 'head -1 $C | grep -q gtdb_tk_name && head -1 $T | grep -q gtdb_tk_name'
OUT=title ok "S12as: the full title is kept" '[ "$(row $T taxid=562 host_group=animal rank_in_result=1)" = "Escherichia coli and animal disease, part 1" ]'
ok "S12as: 16 example rows, animal and plant for each of the 4 species" '[ "$(tail -n +2 $T | wc -l)" = 16 ]'

# ---- (c) the classification is read as given ----------------------------------------------------------------------------
OUT=call ok "S12at: the calls are the file's, not recomputed" '[ "$(row $K taxid=562)" = established ] && [ "$(row $K taxid=1505)" = emerging ]'
OUT=counts_as_pathogen ok "S12at: only established and emerging count as a pathogen" '[ "$(row $K taxid=562)" = yes ] && [ "$(row $K taxid=1396)" = no ] && [ "$(row $K taxid=48296)" = no ]'
OUT=open ok "S12at: needs_check is open" '[ "$(row $K taxid=48296)" = yes ]'
OUT=n_supporting_papers ok "S12at: the supporting papers are the author's numbers" '[ "$(row $K taxid=562)" = 3 ] && [ "$(row $K taxid=1505)" = 2 ]'
ok "an unknown call stops the step" \
  'calls not_a_pathogen_of_plants > "$W"/bad.tsv; ! $PY -I $P/pubmed_tables_27.py "$W"/fetch/pubmed_counts.tsv \
     "$W"/fetch/pubmed_titles.tsv "$W"/bad.tsv "$TAXA" "$W"/names.dmp "$W"/nodes.dmp "$W"/lists.tsv "$W"/lists "$W"/p12.tsv "$W"/p17.tsv \
     "$W"/samples "$SET" "$W"/bad_out \
     > "$W"/bad.log 2>&1 && grep -q "is none of" "$W"/bad.log'
ok "a species that was not searched stops the step" \
  '{ calls beneficial_or_commensal; printf "Klebsiella pneumoniae\t573\tanimal\testablished\t3\t8,9,10\t\t\n"; } > "$W"/bad2.tsv
   ! $PY -I $P/pubmed_tables_27.py "$W"/fetch/pubmed_counts.tsv "$W"/fetch/pubmed_titles.tsv "$W"/bad2.tsv "$TAXA" \
     "$W"/names.dmp "$W"/nodes.dmp "$W"/lists.tsv "$W"/lists "$W"/p12.tsv "$W"/p17.tsv "$W"/samples "$SET" \
     "$W"/bad2_out > "$W"/bad2.log 2>&1 \
   && grep -q "was not searched in step 1" "$W"/bad2.log'

# ---- (d) per diet and per animal ----------------------------------------------------------------------------------------
ok "S12au holds the established and emerging rows only" '[ "$(tail -n +2 $D | wc -l)" = 2 ]'
OUT=tested ok "S12au: only the species in at least 5 animals is tested" '[ "$(row $D taxid=562)" = yes ] && [ "$(row $D taxid=1505)" = no ]'
OUT=q_bh_asymptotic ok "S12au: the tested row has a q (one test, so q = p)" '[ "$(row $D taxid=562)" = "$(OUT=p_asymptotic row $D taxid=562)" ]'
OUT=animals ok "S12au: the carriers are the taxa of Table S12an (E. coli 5, P. sordellii 2)" '[ "$(row $D taxid=562)" = 5 ] && [ "$(row $D taxid=1505)" = 2 ]'
ok "S12av holds the six host-group x call counts in the three animal sets of patch 12" \
  '[ "$(cut -f2 $A | tail -n +2 | sort -u | tr "\n" " ")" = "all set_b_20mb two_studies " ] \
   && [ "$(awk -F"\t" "\$1==\"test\"" $A | wc -l)" = 18 ]'
# established animal pathogens = E. coli: A1-A4 and A6 carry it, A5 does not.
OUT=median ok "S12av: established animal pathogens per animal, meat 0 and plant 1" \
  '[ "$(row $A row_type=diet animal_set=all host_group=animal call=established diet=meat)" = 0 ] \
   && [ "$(row $A row_type=diet animal_set=all host_group=animal call=established diet=plant)" = 1 ]'
OUT=max ok "S12av: there is no established plant pathogen here, so that count is 0 everywhere" \
  '[ "$(row $A row_type=test animal_set=all host_group=plant call=established)" = 0 ]'
ok "S12av: both q columns are written" 'head -1 $A | grep -q q_bh_asymptotic_within_set'
OUT=rows ok "the check table counts the loaded rows per class" '[ "$(row $X host_group=all call=all)" = 4 ] && [ "$(row $X host_group=animal call=established)" = 1 ]'

# ---- the cross-check against the two published lists (a comparison, never a call) ---------------------------------------
L=$W/out/external_lists_status.tsv; WL=$W/out/pathogen_calls_with_lists.tsv
OUT=in_MBPD ok "in_MBPD matches through a synonym, not by exact name (Clostridium sordellii -> Paraclostridium sordellii)" '[ "$(row $K taxid=1505)" = Animal ]'
OUT=in_MBPD ok "in_MBPD joins two host types of the same species" '[ "$(row $K taxid=1396)" = "Plant;Zoonotic" ]'
OUT=in_MBPD ok "in_MBPD is empty for a species the list does not hold" '[ -z "$(row $K taxid=562)" ]'
OUT=in_NEMESISdb ok "in_NEMESISdb carries the list the species is on" '[ "$(row $K taxid=562)" = Fish ] && [ "$(row $K taxid=1396)" = Human ]'
OUT=listed_and_beneficial_or_commensal ok "a listed species that Anbu calls beneficial_or_commensal is counted, not recalled" \
  '[ "$(row $L list="NEMESISdb human")" = 1 ] && [ "$(OUT=call row $K taxid=1396)" = beneficial_or_commensal ]'
OUT=read ok "a missing list file does not stop the step, it only empties its share of the column" \
  '[ "$(row $L list=MBPD)" = yes ] && [ "$(row $L list="NEMESISdb crustacean")" = no ] \
   && [ "$(row $L list="NEMESISdb human")" = yes ]'
OUT=names_unresolved ok "a list name with no taxon number is counted as unresolved" '[ "$(row $L list=MBPD)" = 1 ]'
ok "the step runs with no list folder at all and leaves both columns empty" \
  '$PY -I $P/pubmed_tables_27.py "$W"/fetch/pubmed_counts.tsv "$W"/fetch/pubmed_titles.tsv "$W"/calls.tsv "$TAXA" \
     "$W"/names.dmp "$W"/nodes.dmp "$W"/lists.tsv - "$W"/p12.tsv "$W"/p17.tsv "$W"/samples "$SET" "$W"/nolists \
     > "$W"/nolists.log 2>&1 \
   && [ "$(cut -f4 "$W"/nolists/external_lists_status.tsv | tail -n +2 | sort -u)" = no ] \
   && [ -z "$(OUT=in_MBPD row $W/nolists/pathogen_calls.tsv taxid=1505)" ]'
ok "pathogen_calls_with_lists.tsv is the given file plus the two columns, same rows and same calls" \
  '[ "$(tail -n +2 $WL | wc -l)" = 4 ] \
   && [ "$(head -1 $WL)" = "$(head -1 "$W"/calls.tsv)	in_MBPD	in_NEMESISdb" ] \
   && [ "$(OUT=call row $WL taxid=1396)" = beneficial_or_commensal ]'
# Patch 34 v3: the lists may be in the folder (they are on CSC, for the tables step); what matters is that git
# ignores them and never commits them, and that the README stays tracked.
ok "git ignores the list files in resources/csc/post/external_pathogen_lists/ (whether they are there or not)" \
  'git check-ignore -q resources/csc/post/external_pathogen_lists/mbpd_species_types.tsv \
   && git check-ignore -q resources/csc/post/external_pathogen_lists/Human_sp_pathogens_list.txt \
   && ! git check-ignore -q resources/csc/post/external_pathogen_lists/README.md'

# ---- patch 28: the long names_dropped cell, the Bartlett column, humans, and searching a species again -------------------
ok "S12ar shows the count and the first names of names_dropped, not the whole list" \
  'head -1 $C | grep -q names_dropped_n && head -1 $C | grep -q names_dropped_first && ! head -1 $C | grep -qw names_dropped'
$PY -I - $P "$W" > "$W"/dropped.txt <<'EOF'
import importlib.util, sys
spec = importlib.util.spec_from_file_location("pt27", sys.argv[1] + "/pubmed_tables_27.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
n, shown = m.dropped_cell("; ".join(f"name {i}" for i in range(40)), 5)
print(n, "|", shown)
print(len(shown) < 32767)
EOF
ok "a names_dropped cell of 40 names becomes a count and the first five" \
  'grep -q "^40 | name 0; name 1; name 2; name 3; name 4; \.\.\. (35 more)$" "$W"/dropped.txt'
OUT=on_bartlett_list ok "S12ar and S12at carry the Bartlett status beside the counts, as a comparison" \
  '[ "$(row $C taxid=562)" = yes ] && [ "$(OUT=bartlett_status row $K taxid=562)" = established ] \
   && [ "$(OUT=on_bartlett_list row $C taxid=1505)" = no ]'
ok "a human draft row is written for every searched species, and it is marked a draft" \
  '[ "$(tail -n +2 $W/out/pathogen_calls_human_draft.tsv | wc -l)" = 4 ] \
   && [ "$(OUT=host_group row $W/out/pathogen_calls_human_draft.tsv taxid=562)" = human ] \
   && [ "$(OUT=call row $W/out/pathogen_calls_human_draft.tsv taxid=562)" = established ] \
   && grep -q "DRAFT from the PubMed human count" $W/out/pathogen_calls_human_draft.tsv'
OUT=comparison ok "the Bartlett comparison marks a species that is on no list but has three or more human papers" \
  '[ "$(row $W/out/human_call_vs_bartlett.tsv taxid=562)" = agrees ] \
   && [ "$(row $W/out/human_call_vs_bartlett.tsv taxid=1396)" = "not on the list, 3 or more human papers" ] \
   && [ "$(OUT=to_check row $W/out/human_call_vs_bartlett.tsv taxid=1396)" = yes ]'
OUT=species ok "calls_vs_lists counts the list species per host group and call" \
  '[ "$(row $W/out/calls_vs_lists.tsv list="Bartlett et al. 2022" host_group=animal call=established)" = 1 ]'

# humans as a third host group, end to end: the same files with a human row in the classification
{ calls beneficial_or_commensal; printf "Escherichia coli\t562\thuman\testablished\t4\t11,12,13,14\t\t15\n"; } > "$W"/callsh.tsv
$PY -I $P/pubmed_tables_27.py "$W"/fetch/pubmed_counts.tsv "$W"/fetch/pubmed_titles.tsv "$W"/callsh.tsv "$TAXA" \
    "$W"/names.dmp "$W"/nodes.dmp "$W"/lists.tsv "$W"/lists "$W"/p12.tsv "$W"/p17.tsv "$W"/samples "$SET" "$W"/hum \
    > "$W"/hum.log 2>&1
OUT=call ok "a human row is read as given, like an animal or plant row" \
  '[ "$(row $W/hum/pathogen_calls.tsv taxid=562 host_group=human)" = established ]'
OUT=rows ok "the check table counts the human group" '[ "$(row $W/hum/calls_check.tsv host_group=human call=established)" = 1 ]'
ok "S12au gains the human row and S12av still holds 18 tests" \
  '[ "$(tail -n +2 $W/hum/pathogen_calls_species_diet.tsv | wc -l)" = 3 ] \
   && [ "$(awk -F"\t" "\$1==\"test\"" $W/hum/pathogen_calls_per_animal.tsv | wc -l)" = 18 ]'
ok "the species that already has a human row is not drafted again" \
  '[ "$(tail -n +2 $W/hum/pathogen_calls_human_draft.tsv | wc -l)" = 3 ] \
   && ! grep -qP "^Escherichia coli\t" $W/hum/pathogen_calls_human_draft.tsv'
OUT=species ok "calls_vs_lists counts the human group too" \
  '[ "$(row $W/hum/calls_vs_lists.tsv list="Bartlett et al. 2022" host_group=human call=established)" = 1 ]'

# --redo-changed: the scan reports, and the move takes the rows out without deleting anything
cp -r "$W"/fetch "$W"/fetch_redo
$PY -I - "$W" <<'EOF'
import csv, sys
W = sys.argv[1]
p = f"{W}/fetch_redo/pubmed_counts.tsv"
rows = list(csv.DictReader(open(p, newline=""), delimiter="\t"))
cols = list(rows[0])
for r in rows:
    if r["taxid"] == "1396":
        r["names_in_query"] = "Bacillus cereus"          # the old rule's query, before the quoted synonym
with open(p, "w", newline="") as h:
    w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
EOF
$PY -I $P/pubmed_screen_27.py "$TAXA" "$W"/extra.tsv "$W"/names.dmp "$W"/nodes.dmp "$FSET" "$W"/fetch_redo \
    --dry-run > "$W"/redo_dry.txt 2>&1
OUT=reason ok "the scan finds the species whose query the current rule changes, and only those" \
  '[ "$(row $W/fetch_redo/pubmed_redo.tsv taxid=1396)" = names_changed ] \
   && [ "$(tail -n +2 $W/fetch_redo/pubmed_redo.tsv | wc -l)" = 3 ] \
   && ! grep -qP "^48296\t" $W/fetch_redo/pubmed_redo.tsv'
ok "a dry run reports it and moves nothing" \
  'grep -q "3 species already searched would be searched again with --redo-changed" "$W"/redo_dry.txt \
   && [ "$(tail -n +2 "$W"/fetch_redo/pubmed_counts.tsv | wc -l)" = 4 ]'
$PY -I - $P "$W" > "$W"/moved.txt <<'EOF'
import importlib.util, sys
spec = importlib.util.spec_from_file_location("ps27", sys.argv[1] + "/pubmed_screen_27.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
W = sys.argv[2]
d = f"{W}/fetch_redo"
print("moved", m.move_out(f"{d}/pubmed_counts.tsv", {"1396"}, f"{d}/redone_test"),
      m.move_out(f"{d}/pubmed_titles.tsv", {"1396"}, f"{d}/redone_test"))
EOF
ok "the move takes the species out of both files and keeps its rows beside them" \
  'grep -q "^moved 1 4$" "$W"/moved.txt \
   && [ "$(tail -n +2 "$W"/fetch_redo/pubmed_counts.tsv | wc -l)" = 3 ] \
   && ! grep -qP "\t1396\t" "$W"/fetch_redo/pubmed_counts.tsv \
   && [ "$(tail -n +2 "$W"/fetch_redo/redone_test/pubmed_counts.tsv | wc -l)" = 1 ] \
   && [ "$(tail -n +2 "$W"/fetch_redo/redone_test/pubmed_titles.tsv | wc -l)" = 4 ]'
mkdir -p "$W"/badhdr; printf "taxid\tncbi_name\n1\tx\n" > "$W"/badhdr/pubmed_counts.tsv
ok "a counts file written with other columns stops the step instead of being appended to" \
  '! $PY -I $P/pubmed_screen_27.py "$TAXA" "$W"/extra.tsv "$W"/names.dmp "$W"/nodes.dmp "$FSET" "$W"/badhdr \
     > "$W"/badhdr.log 2>&1 && grep -q "Appending would shift every new row" "$W"/badhdr.log'
ok "both steps raise the csv field limit, so a 300,000-character names_dropped cell is readable" \
  'grep -q "csv.field_size_limit(10 \*\* 9)" $P/pubmed_tables_27.py \
   && grep -q "csv.field_size_limit(10 \*\* 9)" $P/pubmed_screen_27.py'
ok "a counts file with a 300,000-character names_dropped cell is read without stopping" \
  '$PY -I - "$W" <<EOF
import csv, sys
W = sys.argv[1]
p = f"{W}/fetch/pubmed_counts.tsv"
rows = list(csv.DictReader(open(p, newline=""), delimiter="\t"))
cols = list(rows[0])
rows[0]["names_dropped"] = "; ".join(f"Strain name number {i}" for i in range(12000))
with open(f"{W}/big_counts.tsv", "w", newline="") as h:
    w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
EOF
   $PY -I $P/pubmed_tables_27.py "$W"/big_counts.tsv "$W"/fetch/pubmed_titles.tsv "$W"/calls.tsv "$TAXA" \
     "$W"/names.dmp "$W"/nodes.dmp "$W"/lists.tsv "$W"/lists "$W"/p12.tsv "$W"/p17.tsv "$W"/samples "$SET" \
     "$W"/big > "$W"/big.log 2>&1 \
   && [ "$(OUT=names_dropped_n row $W/big/pubmed_counts_by_species.tsv taxid=562)" = 12000 ] \
   && [ "$(awk -F"\t" "NR==1{for(i=1;i<=NF;i++)if(\$i==\"names_dropped_first\")c=i} \$0 ~ /^Escherichia coli\t/{print length(\$c)}" $W/big/pubmed_counts_by_species.tsv)" -lt 32767 ]'

# ---- patch 28 (D3b): the plant-pathogen genera and searched_because ------------------------------------------------------
ok "S12ar, S12as, S12at and S12au carry searched_because" \
  'for f in $C $T $K $D; do head -1 $f | grep -q searched_because || exit 1; done'
OUT=searched_because ok "searched_because names every reason a species is in the screen" \
  '[ "$(row $C taxid=562)" = "at_least_5_animals;bartlett_list" ] \
   && [ "$(row $C taxid=1396)" = plant_genus ] && [ "$(row $C taxid=48296)" = extra_list ]'
ok "the genus file lists Anbu's genera and the one genus of S12u that is not on his list" \
  '[ "$(grep -vc "^#" config/csc/post/plant_pathogen_genera.tsv)" = 27 ] \
   && grep -qP "^Rathayibacter\t" config/csc/post/plant_pathogen_genera.tsv \
   && grep -qP "^Paracidovorax\t" config/csc/post/plant_pathogen_genera.tsv \
   && grep -q "Candidatus Liberibacter" config/csc/post/plant_pathogen_genera.tsv'
$PY -I $P/pubmed_screen_27.py "$TAXA" "$W"/extra.tsv "$W"/names.dmp "$W"/nodes.dmp \
    '{"min_animals":5,"plant_genera":["Klebsiella"],"title_groups":["animal","plant"]}' "$W"/fetch_genus \
    --dry-run > "$W"/genus.txt 2>&1
ok "a species below the cut-off is searched because its genus is a plant-pathogen genus" \
  'grep -q "1 in a plant-pathogen genus" "$W"/genus.txt && grep -q "Klebsiella pneumoniae" "$W"/genus.txt'

# ---- patch 28 (D5): only the disease papers count, and the call follows from their number -------------------------------
OUT=other_papers_read ok "S12at keeps the papers read that are not reports of disease in a column of their own" \
  '[ "$(row $K taxid=562 host_group=animal)" = "91,92" ] \
   && [ "$(OUT=other_papers_read_n row $K taxid=562 host_group=animal)" = 2 ] \
   && [ "$(OUT=supporting_PMIDs row $K taxid=562 host_group=animal)" = "1,2,3" ]'
ok "a call the paper count does not give stops the step and is listed" \
  '{ printf "species\ttaxid\thost_group\tcall\tn_supporting_papers\tsupporting_PMIDs\tnote\tother_papers_read\n";
     printf "Escherichia coli\t562\tanimal\temerging\t3\t1,2,3\t\t\n"; } > "$W"/badcount.tsv
   ! $PY -I $P/pubmed_tables_27.py "$W"/fetch/pubmed_counts.tsv "$W"/fetch/pubmed_titles.tsv "$W"/badcount.tsv \
     "$TAXA" "$W"/names.dmp "$W"/nodes.dmp "$W"/lists.tsv "$W"/lists "$W"/p12.tsv "$W"/p17.tsv "$W"/samples "$SET" \
     "$W"/badcount_out > "$W"/badcount.log 2>&1 \
   && grep -q "have a call the number of supporting papers does not give" "$W"/badcount.log \
   && [ "$(OUT=call_the_count_gives row $W/badcount_out/calls_count_mismatch.tsv taxid=562)" = "" ] \
   && grep -q established "$W"/badcount_out/calls_count_mismatch.tsv'
# Patch 34, second cut: the rows that do not follow the paper count are counted on a classification BUILT HERE, not on
# config/csc/post/pathogen_calls_animal_plant.tsv, which is edited by hand (the 24 rows of 15 December were that
# file's state, not a rule). Built: E. coli animal 3 papers established (follows), P. sordellii animal 2 papers
# established (does not follow: 2 gives emerging), B. cereus plant 0 papers emerging (a call with no paper), K.
# pneumoniae human 5 papers emerging (does not follow), A. pittii human 0 papers no_evidence (follows) -> 3 rows.
{ printf 'species\ttaxid\thost_group\tcall\tn_supporting_papers\tsupporting_PMIDs\tnote\tother_papers_read\n'
  printf 'Escherichia coli\t562\tanimal\testablished\t3\t1,2,3\t\t\n'
  printf 'Paraclostridium sordellii\t1505\tanimal\testablished\t2\t4,5\t\t\n'
  printf 'Bacillus cereus\t1396\tplant\temerging\t0\t\t\t\n'
  printf 'Klebsiella pneumoniae\t573\thuman\temerging\t5\t6,7,8,9,10\t\t\n'
  printf 'Acinetobacter pittii\t48296\thuman\tno_evidence\t0\t\t\t\n'; } > "$W"/notcount.tsv
notcount() { $PY -I - "$1" <<'EOF'
import csv, sys
rows = list(csv.DictReader((l for l in open(sys.argv[1], encoding="utf-8") if not l.startswith("#")), delimiter="\t"))
def want(n):
    return "established" if n >= 3 else ("emerging" if n >= 1 else "none")
bad = [r for r in rows if want(int(r["n_supporting_papers"] or 0)) not in (r["call"], "none")]
zero = [r for r in rows if int(r["n_supporting_papers"] or 0) == 0 and r["call"] in ("established", "emerging")]
print(len(bad) + len(zero))
EOF
}
ok "rows whose call does not follow the paper count are counted (built table: 2 against the count, 1 with no paper)" \
  '[ "$(notcount "$W"/notcount.tsv)" = 3 ]'
ok "the shipped classification can be counted that way, whatever rows it holds by hand" \
  '[ -n "$(notcount config/csc/post/pathogen_calls_animal_plant.tsv)" ]'
OUT=source ok "S12ar writes the CURRENT number of the human list into source (the fetched file says S12ao)" \
  '[ "$(row $C taxid=562)" = "taxa_all_ncbi (>= 5 animals; on the human pathogen list of Table S12bf)" ] \
   && ! cut -f"$(head -1 $C | tr "\t" "\n" | grep -nx source | cut -d: -f1)" $C | grep -q S12ao \
   && [ "$(OUT=searched_because row $C taxid=562)" = "at_least_5_animals;bartlett_list" ]'
ok "and the rule takes that number from the numbering file holding human_pathogens_combined.tsv" \
  '[ "$(grep -A1 "\"human_list_table\": p21_number" $P/rules/p27_pubmed_screen.smk | grep -c human_pathogens_combined.tsv)" = 2 ]'
# Patch 34 v3: the header is read into a variable first. `grep -v | head -1 | grep -q` ended the pipe early on the
# long hand-edited file, and under pipefail the check failed although the column is there.
ok "the shipped classification carries the other_papers_read column" \
  'H=$(awk "!/^#/{print; exit}" config/csc/post/pathogen_calls_animal_plant.tsv); [[ $'"'"'\t'"'"'"$H"$'"'"'\t'"'"' == *$'"'"'\tother_papers_read\t'"'"'* ]]'

# ---- the shipped files --------------------------------------------------------------------------------------------------
# Patch 34 (17 December): the counts are checked on a classification BUILT HERE, not on the shipped
# config/csc/post/pathogen_calls_animal_plant.tsv. That file is Anbu's working table: it is edited and extended by
# hand (patch 28 added the human rows), so a fixed row count there turns every edit into a failing test. What this
# check is for is the counting itself - rows, distinct species and the tally per call - so it runs on a table whose
# composition is written out beside it. The shipped file keeps the checks that do not depend on how large it is
# (the columns it carries, the binomials, Gibbsiella).
{ printf 'species\ttaxid\thost_group\tcall\tn_supporting_papers\tsupporting_PMIDs\tnote\tother_papers_read\n'
  printf 'Escherichia coli\t562\tanimal\testablished\t3\t1,2,3\t\t\n'
  printf 'Escherichia coli\t562\tplant\tbeneficial_or_commensal\t0\t\t\t\n'
  printf 'Escherichia coli\t562\thuman\testablished\t4\t11,12,13,14\t\t\n'
  printf 'Paraclostridium sordellii\t1505\tanimal\temerging\t2\t4,5\t\t\n'
  printf 'Bacillus cereus\t1396\tplant\tbeneficial_or_commensal\t0\t\t\t\n'
  printf 'Klebsiella pneumoniae\t573\thuman\tneeds_check\t0\t\t\t\n'; } > "$W"/shape.tsv
printf 'species\tnote\n' > "$W"/shape_extra.tsv
for sp in "Aeromonas hydrophila" "Yersinia enterocolitica"; do printf '%s\tx\n' "$sp" >> "$W"/shape_extra.tsv; done
count() { $PY -I - "$1" "$2" <<'EOF'
import csv, sys, collections
def rows(p):
    return list(csv.DictReader((l for l in open(p, newline="", encoding="utf-8") if not l.startswith("#")), delimiter="\t"))
c = rows(sys.argv[1])
n = collections.Counter(r["call"] for r in c)
print(len(c), len({r["species"] for r in c}), n["established"], n["emerging"], n["beneficial_or_commensal"],
      n["no_evidence"], n["needs_check"], len(rows(sys.argv[2])))
EOF
}
ok "the classification is counted as rows, distinct species and calls (6 rows over 4 species: 2 established, 1 emerging, 2 beneficial_or_commensal, 0 no_evidence, 1 open; extra list 2 species)" \
  '[ "$(count "$W"/shape.tsv "$W"/shape_extra.tsv)" = "6 4 2 1 2 0 1 2" ]'
ok "the shipped classification carries the columns the counts read, whatever rows it holds by hand" \
  '[ -n "$(count config/csc/post/pathogen_calls_animal_plant.tsv config/csc/post/pubmed_extra_species.tsv)" ]'
OUT=call ok "Gibbsiella quercinecans is established for plants, with the polymicrobial note" \
  '[ "$(grep -v "^#" config/csc/post/pathogen_calls_animal_plant.tsv | awk -F"\t" "\$1==\"Gibbsiella quercinecans\" && \$3==\"plant\"{print \$4}")" = established ] \
   && grep -q "member of a polymicrobial disease" config/csc/post/pathogen_calls_animal_plant.tsv'
ok "the two GTDB-Tk spellings are out of the extra list and their NCBI names are in it" \
  '! grep -qP "^(Escherichia boydii|Sarcina perfringens)\t" config/csc/post/pubmed_extra_species.tsv \
   && grep -qP "^Shigella boydii\t" config/csc/post/pubmed_extra_species.tsv \
   && grep -qP "^Clostridium perfringens\t" config/csc/post/pubmed_extra_species.tsv'
ok "every species of the shipped classification is a two-word binomial" \
  '! grep -v "^#" config/csc/post/pathogen_calls_animal_plant.tsv | tail -n +2 | cut -f1 | grep -qvP "^\S+ \S+$"'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

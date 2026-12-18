#!/usr/bin/env bash
# Patch 33 (human_combined_33.py, Figure 2 through figure2_32.py) on the six built animals of the patch 26/27 tests: no
# CSC file read and no network. The patch 27 test is run first (in a kept folder) for its built samples, names.dmp,
# PubMed files and comparison lists; patch 26 is run again with a three-species Bartlett list (E. coli and B. cereus
# established, K. pneumoniae putative) and patch 27's step 2 with human calls, so the combined list is built from
# tables made the way the real ones are. Every check reads the tables the step ships. The figure part needs
# matplotlib and numpy (PY, default treeplot_python on PATH, else python3).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-$(command -v treeplot_python || command -v python3)}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
C=config/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }
hdr() { awk -F'\t' '!/^#/{print; exit}' "$1" | tr '\t' '\n'; }

# ---- the inputs: patch 27's test folder, patch 26 with three listed species, patch 27's step 2 with human calls ------
# Presence (patch 26 screen): E. coli A1 A2 A3 A4 A6 (5 animals), K. pneumoniae A1 A2 A4 (3), P. sordellii A1 A3 (2),
# B. cereus A5 A6 (2); A. pittii is on no contig. Diets: A1 A2 plant, A3 A4 insect, A5 meat, A6 fish.
K=$W/p27
KEEP_DIR=$K bash $P/tests/test_pubmed_screen_27.sh > "$W"/p27.log 2>&1 || { tail -5 "$W"/p27.log; exit 1; }
{ printf 'superkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\tyear\tstatus\treference\n'
  printf 'Bacteria\tx\tx\tx\tx\tEscherichia\tcoli\t1885\testablished\tt\n'
  printf 'Bacteria\tx\tx\tx\tx\tKlebsiella\tpneumoniae\t1887\tputative\tt\n'
  printf 'Bacteria\tx\tx\tx\tx\tBacillus\tcereus\t1887\testablished\tt\n'; } > "$W"/list.tsv
python3 -I $P/human_pathogen_screen_26.py "$W"/list.tsv $K/names.dmp $K/nodes.dmp $K/p12.tsv $K/p17.tsv $K/samples - \
  '{"expected_list_rows":3,"n_perm":200,"seed":7}' "$W"/p26 > "$W"/p26.log 2>&1 || { cat "$W"/p26.log; exit 1; }
# K. pneumoniae was not searched in the patch 27 test (3 animals, no extra row): give it a counts row of its own
awk -F'\t' -v OFS='\t' '{print} $2=="562"{$1="Klebsiella pneumoniae"; $2="573"; $4=3; gsub(/Escherichia coli/,"Klebsiella pneumoniae"); print}' \
  $K/fetch/pubmed_counts.tsv > "$W"/counts.tsv
t27() { python3 -I $P/pubmed_tables_27.py "$W"/counts.tsv $K/fetch/pubmed_titles.tsv "$1" "$W"/p26/taxa_found.tsv \
  $K/names.dmp $K/nodes.dmp $K/lists.tsv $K/lists $K/p12.tsv $K/p17.tsv $K/samples '{"n_perm":200,"seed":7}' "$2" \
  > "$2".log 2>&1 || { cat "$2".log; exit 1; }; }
H='species\ttaxid\thost_group\tcall\tn_supporting_papers\tsupporting_PMIDs\tnote\tother_papers_read\n'
# Calls 1: E. coli list established + screen established (established, both); B. cereus list established + screen
# beneficial_or_commensal (established, list only - flagged); P. sordellii not listed + screen emerging (emerging,
# screen only); K. pneumoniae list putative + screen needs_check (emerging, list only); A. pittii is on no contig.
{ printf "$H"
  printf 'Escherichia coli\t562\tanimal\testablished\t3\t1,2,3\t\t\n'
  printf 'Paraclostridium sordellii\t1505\tanimal\temerging\t2\t4,5\t\t\n'
  printf 'Bacillus cereus\t1396\tplant\tbeneficial_or_commensal\t0\t\t\t\n'
  printf 'Escherichia coli\t562\thuman\testablished\t4\t11,12,13,14\t\t\n'
  printf 'Bacillus cereus\t1396\thuman\tbeneficial_or_commensal\t0\t\t\t7\n'
  printf 'Paraclostridium sordellii\t1505\thuman\temerging\t1\t31\t\t\n'
  printf 'Klebsiella pneumoniae\t573\thuman\tneeds_check\t0\t\t\t\n'
  printf 'Acinetobacter pittii\t48296\thuman\tno_evidence\t0\t\t\t\n'; } > "$W"/calls1.tsv
# Calls 2: E. coli list established + screen emerging (established, both); K. pneumoniae list putative + screen
# emerging (emerging, both); P. sordellii not listed + screen established (established, screen only); B. cereus has
# no human row (listed established, screen not_searched, counted by the list but outside the trial's denominator).
{ printf "$H"
  printf 'Escherichia coli\t562\tanimal\testablished\t3\t1,2,3\t\t\n'
  printf 'Paraclostridium sordellii\t1505\tanimal\temerging\t2\t4,5\t\t\n'
  printf 'Escherichia coli\t562\thuman\temerging\t2\t11,12\t\t\n'
  printf 'Klebsiella pneumoniae\t573\thuman\temerging\t1\t41\t\t\n'
  printf 'Paraclostridium sordellii\t1505\thuman\testablished\t3\t31,32,33\t\t\n'; } > "$W"/calls2.tsv
t27 "$W"/calls1.tsv "$W"/t1
t27 "$W"/calls2.tsv "$W"/t2
EXP='{"all/all":4,"established/all":2,"established/both":1,"established/list":1,"established/screen":0,"emerging/all":2,"emerging/both":0,"emerging/screen":1,"emerging/list":1,"counted/all":4,"list-only established with a human row (flagged, screen call differs)":1}'
run() { python3 -I $P/human_combined_33.py "$W"/p26/taxa_found.tsv "$1"/pathogen_calls.tsv \
  "$1"/pathogen_calls_species_diet.tsv "$1"/pathogen_calls_per_animal.tsv $K/names.dmp $K/nodes.dmp $K/lists.tsv \
  $K/lists $K/p12.tsv $K/p17.tsv $K/samples "$2" "$W"/$3 > "$W"/$3.log 2>&1; }
run "$W"/t1 "{\"n_perm\":200,\"seed\":7,\"expected_counts\":$EXP}" c1 || { cat "$W"/c1.log; exit 1; }
run "$W"/t2 '{"n_perm":200,"seed":7}' c2 || { cat "$W"/c2.log; exit 1; }
T=$W/c1/human_pathogens_combined.tsv; T2=$W/c2/human_pathogens_combined.tsv; N=$W/c1/combined_counts.tsv

ok "every table of the step is written" \
  'for f in human_pathogens_combined human_combined_per_animal pathogen_calls_animal_plant pathogen_calls_species_diet_animal_plant pathogen_calls_per_animal_animal_plant combined_counts combined_crosstab animal_plant_q_changes figure2_species external_lists_status; do [ -s "$W"/c1/$f.tsv ] || exit 1; done'

# ---- the rule -------------------------------------------------------------------------------------------------------
OUT=combined_call ok "list established + screen established: established, found by both" \
  '[ "$(row $T taxid=562)" = established ] && [ "$(OUT=how_found row $T taxid=562)" = both ]'
OUT=combined_call ok "list established + screen beneficial_or_commensal: established, list only, flagged with its screen call" \
  '[ "$(row $T taxid=1396)" = established ] && [ "$(OUT=how_found row $T taxid=1396)" = list ] \
   && [ "$(OUT=flag_list_only_established row $T taxid=1396)" = yes ] && [ "$(OUT=screen_call row $T taxid=1396)" = beneficial_or_commensal ]'
OUT=combined_call ok "not listed + screen emerging: emerging, screen only" \
  '[ "$(row $T taxid=1505)" = emerging ] && [ "$(OUT=how_found row $T taxid=1505)" = screen ]'
OUT=combined_call ok "list putative + screen needs_check: emerging, list only (needs_check gives no support)" \
  '[ "$(row $T taxid=573)" = emerging ] && [ "$(OUT=how_found row $T taxid=573)" = list ] && [ "$(OUT=flag_list_only_established row $T taxid=573)" = no ]'
OUT=combined_call ok "list established + screen emerging: established, both" \
  '[ "$(row $T2 taxid=562)" = established ] && [ "$(OUT=how_found row $T2 taxid=562)" = both ]'
OUT=combined_call ok "list putative + screen emerging: emerging, both" \
  '[ "$(row $T2 taxid=573)" = emerging ] && [ "$(OUT=how_found row $T2 taxid=573)" = both ]'
OUT=combined_call ok "not listed + screen established: established, screen only" \
  '[ "$(row $T2 taxid=1505)" = established ] && [ "$(OUT=how_found row $T2 taxid=1505)" = screen ]'
OUT=combined_call ok "a listed species without a human row keeps its list call, screen_call not_searched" \
  '[ "$(row $T2 taxid=1396)" = established ] && [ "$(OUT=screen_call row $T2 taxid=1396)" = not_searched ] \
   && [ "$(OUT=n_supporting_papers row $T2 taxid=1396)" = NA ]'
ok "a species on no contig is in no row" '[ -z "$(OUT=taxid row $T taxid=48296)" ]'
OUT=list_names ok "the list status and the list names are patch 26's" \
  '[ "$(OUT=list_status row $T taxid=573)" = putative ] && [ "$(row $T taxid=573)" = "Klebsiella pneumoniae" ] \
   && [ "$(OUT=list_status row $T taxid=1505)" = not_listed ]'
OUT=supporting_PMIDs ok "the screen papers and PMIDs are those of the human row" \
  '[ "$(row $T taxid=562)" = 11,12,13,14 ] && [ "$(OUT=n_supporting_papers row $T taxid=562)" = 4 ]'
OUT=in_NEMESISdb ok "in_MBPD and in_NEMESISdb come from the comparison lists (B. cereus Human, E. coli Fish)" \
  '[ "$(row $T taxid=1396)" = Human ] && [ "$(row $T taxid=562)" = Fish ]'

# ---- the counts against the expected numbers -------------------------------------------------------------------------
OUT=species ok "the trial denominator: 4 human-searched species found on contigs (A. pittii left out)" \
  '[ "$(row $N scope=human_searched_found_on_contigs combined_call=all how_found=all)" = 4 ]'
ok "every expected count agrees in the run built to match" \
  '[ "$(awk -F"\t" "NR>1 && \$5!=\"\"" $N | wc -l)" = 11 ] && [ "$(awk -F"\t" "NR>1 && \$6==\"no\"" $N | wc -l)" = 0 ]'
run "$W"/t1 '{"n_perm":200,"seed":7,"expected_counts":{"established/all":439,"emerging/screen":1}}' cbad \
  || { cat "$W"/cbad.log; exit 1; }
OUT=agrees ok "a count that differs from the expected one is written and printed, and does not stop the step" \
  '[ "$(row $W/cbad/combined_counts.tsv scope=human_searched_found_on_contigs combined_call=established how_found=all)" = no ] \
   && [ "$(row $W/cbad/combined_counts.tsv scope=human_searched_found_on_contigs combined_call=emerging how_found=screen)" = yes ] \
   && grep -q "WARNING: established / all: 2 species, expected 439" "$W"/cbad.log'
OUT=species ok "calls 2: the listed species without a human row is counted in the table but not in the trial denominator" \
  '[ "$(row $W/c2/combined_counts.tsv scope=human_searched_found_on_contigs combined_call=counted how_found=all)" = 3 ] \
   && [ "$(row $W/c2/combined_counts.tsv scope=combined_table combined_call=counted how_found=all)" = 4 ] \
   && [ "$(row $W/c2/combined_counts.tsv scope=note "combined_call=listed species with no human row (screen_call not_searched)")" = 1 ]'
run "$W"/t2 '{"n_perm":200,"seed":7,"count_listed_without_screen_row":false}' c3 || { cat "$W"/c3.log; exit 1; }
OUT=combined_call ok "count_listed_without_screen_row false leaves that species uncounted" \
  '[ "$(row $W/c3/human_pathogens_combined.tsv taxid=1396)" = not_counted ]'

# ---- the diet test of the species table ----------------------------------------------------------------------------------
OUT=tested ok "the diet test runs for counted species in at least 5 animals only (E. coli), with its q" \
  '[ "$(row $T taxid=562)" = yes ] && [ "$(OUT=q_bh_asymptotic row $T taxid=562)" != NA ] \
   && [ "$(row $T taxid=1396)" = no ] && [ "$(OUT=not_tested_because row $T taxid=1396)" = "fewer than 5 animals" ]'
OUT=p_asymptotic ok "the chi-square of E. coli is S12au's for the same carriers (patch 27, human row)" \
  '[ "$(row $T taxid=562)" = "$(row $W/t1/pathogen_calls_species_diet.tsv taxid=562 host_group=human)" ]'
OUT=plant_animals ok "animals per diet and shares (E. coli: 2 of 2 plant-eating, share 1)" \
  '[ "$(row $T taxid=562)" = 2 ] && [ "$(OUT=plant_share row $T taxid=562)" = 1 ] && [ "$(OUT=animals row $T taxid=562)" = 5 ]'

# ---- per animal on the combined list ---------------------------------------------------------------------------------
A=$W/c1/human_combined_per_animal.tsv
ok "two calls x three animal sets = six test rows, all host group human" \
  '[ "$(awk -F"\t" "\$1==\"test\"" $A | wc -l)" = 6 ] && [ "$(awk -F"\t" "NR>1{print \$3}" $A | sort -u)" = human ]'
# established per animal: E. coli + B. cereus -> A1 1, A2 1, A3 1, A4 1, A5 1, A6 2; emerging: P. sordellii +
# K. pneumoniae -> A1 2, A2 1, A3 1, A4 1, A5 0, A6 0
OUT=max ok "established per animal: all animals median 1, max 2 (A6 carries E. coli and B. cereus)" \
  '[ "$(OUT=median row $A row_type=diet animal_set=all call=established diet=all)" = 1 ] && [ "$(row $A row_type=diet animal_set=all call=established diet=all)" = 2 ]'
OUT=median ok "emerging per animal: plant-eating median 1.5 (A1 2, A2 1), meat 0" \
  '[ "$(row $A row_type=diet animal_set=all call=emerging diet=plant)" = 1.5 ] && [ "$(row $A row_type=diet animal_set=all call=emerging diet=meat)" = 0 ]'
ok "the BH q over all six tests and within a set are both there" \
  '[ "$(hdr $A | grep -cx "q_bh_asymptotic\|q_bh_asymptotic_within_set")" = 2 ]'

# ---- S12at, S12au and S12av without their human rows ------------------------------------------------------------------
ok "S12bh is S12at's header and animal and plant rows, byte for byte" \
  'diff <(awk -F"\t" "NR==1{for(i=1;i<=NF;i++)if(\$i==\"host_group\")c=i; print; next} \$c!=\"human\"" $W/t1/pathogen_calls.tsv) $W/c1/pathogen_calls_animal_plant.tsv'
ok "S12bi and S12bj hold no human row" \
  '! cut -f5 $W/c1/pathogen_calls_species_diet_animal_plant.tsv | grep -qx human && ! cut -f3 $W/c1/pathogen_calls_per_animal_animal_plant.tsv | grep -qx human'
ok "S12bj: two host groups x two calls x three sets = twelve test rows" \
  '[ "$(awk -F"\t" "\$1==\"test\"" $W/c1/pathogen_calls_per_animal_animal_plant.tsv | wc -l)" = 12 ]'
awk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} NR>1 && $h["host_group"]=="animal" && $h["taxid"]=="562" {$h["animals"]=$h["animals"]+1} 1' \
  $W/t1/pathogen_calls_species_diet.tsv > "$W"/au_bad.tsv
mkdir -p "$W"/tbad; cp $W/t1/pathogen_calls.tsv $W/t1/pathogen_calls_per_animal.tsv "$W"/tbad/; cp "$W"/au_bad.tsv "$W"/tbad/pathogen_calls_species_diet.tsv
ok "an animal or plant row of S12au that does not come back unchanged (apart from q) stops the step" \
  '! run "$W"/tbad "{\"n_perm\":200,\"seed\":7}" cbadau && grep -q "only the q may change" "$W"/cbadau.log'
mkdir -p "$W"/tnocol; cp $W/t1/pathogen_calls_species_diet.tsv $W/t1/pathogen_calls_per_animal.tsv "$W"/tnocol/
awk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="supporting_PMIDs")$i="pmids"} 1' $W/t1/pathogen_calls.tsv > "$W"/tnocol/pathogen_calls.tsv
ok "S12at without a column the step reads stops it and names the column" \
  '! run "$W"/tnocol "{\"n_perm\":200,\"seed\":7}" cnocol && grep -q "has no column \[.supporting_PMIDs.\]" "$W"/cnocol.log'

# ---- Figure 2 on the combined list (figure2_32.py, the rule's settings) ------------------------------------------------
if $PY -c 'import matplotlib, numpy' 2>/dev/null; then
  SET='{"diets":[["plant","Plant-eating","#009E73"],["insect","Insect-eating","#0072B2"],["meat","Meat-eating","#D55E00"],["fish","Fish-eating","#332288"],["blood","Blood-feeding","#AA4499"]],"numbers":{"S12at":"S12bf","S12au":"S12bi","S12av":"S12bg","S12be":"S12bk"},"highlight":["Paraclostridium sordellii"],"min_bp":500,"main_rule":"0.05pct_set_b","title":"Human-pathogen species of the combined list.","source_labels":{"combined":"combined list (S12bf)","animal_plant":"animal and plant calls (S12bi)","per_animal":"combined list per animal (S12bg)"}}'
  $PY -I $P/figure2_32.py $W/c1/figure2_species.tsv $W/c1/figure2_species.tsv $A $K/p12.tsv $K/p17.tsv $K/samples \
    "$SET" "$W"/fig > "$W"/fig.log 2>&1 || { cat "$W"/fig.log; exit 1; }
  D=$W/fig/figure_2_data.tsv; CK=$W/fig/figure_2_check.tsv
  ok "Figure 2: every check agrees (recomputed values against S12bf and S12bg)" \
    '[ "$(awk -F"\t" "NR>1 && \$4!=\"yes\"" $CK | wc -l)" = 0 ] && [ "$(tail -n +2 $CK | wc -l)" -gt 30 ]'
  ok "panel A: the established species of the combined list by animals, then the highlighted species" \
    '[ "$(awk -F"\t" "NR>1 && \$1==\"A\" && !s[\$3]++ {print \$3}" $D | tr "\n" "|")" = "Escherichia coli|Bacillus cereus|Paraclostridium sordellii|" ]'
  OUT=source ok "panel A rows name the table they come from (combined list; the highlight from the animal and plant calls)" \
    '[ "$(row $D panel=A item="Escherichia coli" diet=plant)" = "combined list (S12bf)" ] \
     && [ "$(row $D panel=A item="Paraclostridium sordellii" diet=plant)" = "animal and plant calls (S12bi)" ] \
     && [ "$(OUT=call row $D panel=A item="Paraclostridium sordellii" diet=plant)" = emerging ] \
     && [ "$(OUT=host_group row $D panel=A item="Paraclostridium sordellii" diet=plant)" = animal ]'
  OUT=value ok "panel B: an animal's value is its count of the call on the combined list (A6: 2 established, 0 emerging)" \
    '[ "$(row $D row_type=animal sample=A6 call=established)" = 2 ] && [ "$(row $D row_type=animal sample=A6 call=emerging)" = 0 ]'
  OUT=q ok "panel B (figure table only): q is S12bg q_bh_asymptotic" \
    '[ "$(row $D row_type=test call=established)" = "$(OUT=q_bh_asymptotic row $A row_type=test animal_set=all call=established)" ]'
  ok "the legend names the combined list, S12bf, S12bi and S12bk" \
    'grep -q "Human-pathogen species of the combined list" "$W"/fig/figure_2_legend.txt && grep -q "S12bf" "$W"/fig/figure_2_legend.txt \
     && grep -q "S12bi" "$W"/fig/figure_2_legend.txt && grep -q "S12bk" "$W"/fig/figure_2_legend.txt'

  # ---- patch 43: Figure 2 is panel A alone; panel B's values stay in the figure table (S12bk) ------------------------
  ok "the legend is single-panel: no panel letters, no box plots, no Kruskal-Wallis q, the highlight below the dashed line" \
    '! grep -qE "[.)] [AB] |Kruskal|box,|S12bg" "$W"/fig/figure_2_legend.txt \
     && grep -q "^Figure 2\. Human-pathogen species of the combined list\. Share of the animals" "$W"/fig/figure_2_legend.txt \
     && grep -q "shown below the dashed line for comparison" "$W"/fig/figure_2_legend.txt'
  ok "the step draws panel A only and still writes panel B's box, test and animal rows to the figure table" \
    'grep -q "^Figure 2 (panel A only)" "$W"/fig.log \
     && [ "$(awk -F"\t" "\$1==\"B\" && \$2==\"box\"" $D | wc -l)" -gt 0 ] \
     && [ "$(awk -F"\t" "\$1==\"B\" && \$2==\"test\"" $D | wc -l)" = 2 ] \
     && [ "$(awk -F"\t" "\$2==\"animal\"" $D | wc -l)" -gt 0 ]'

  # ---- patch 34: the real shell line survives an apostrophe in the settings ------------------------------------------
  # the rule's own shell line, with the rule's own title, which holds an apostrophe. {params.settings:q} is
  # snakemake's shell quoting (shlex.quote); the single-quoted form the rule used before patch 34 is run beside it
  # and MUST fail, so this check cannot pass silently again.
  APOS='{"diets":[["plant","Plant-eating","#009E73"],["insect","Insect-eating","#0072B2"],["meat","Meat-eating","#D55E00"],["fish","Fish-eating","#332288"],["blood","Blood-feeding","#AA4499"]],"numbers":{"S12at":"S12bf","S12au":"S12bi","S12av":"S12bg","S12be":"S12bk"},"highlight":["Paraclostridium sordellii"],"min_bp":500,"main_rule":"0.05pct_set_b","exact_q":true,"title":"Human-pathogen species of the combined list (established or putative on Bartlett et al. 2022'"'"'s list, or established or emerging in the PubMed literature screen).","source_labels":{"combined":"combined list (S12bf)","animal_plant":"animal and plant calls (S12bi)","per_animal":"combined list per animal (S12bg)"}}'
  printf '%s' "$APOS" > "$W"/apos.json
  Q=$($PY -I -c 'import shlex,sys;sys.stdout.write(shlex.quote(open(sys.argv[1]).read()))' "$W"/apos.json)
  ARGS="$P/figure2_32.py $W/c1/figure2_species.tsv $W/c1/figure2_species.tsv $A $K/p12.tsv $K/p17.tsv $K/samples"
  ok "the figure rule's shell line runs with settings that hold an apostrophe (2022's), quoted as {params.settings:q}" \
    'bash -c "$PY -I $ARGS $Q $W/figq" > "$W"/figq.log 2>&1 && [ -s "$W"/figq/figure_2.png ] \
     && grep -q "2022.s list" "$W"/figq/figure_2_legend.txt'
  ok "and the same line with the settings in single quotes fails, which is what broke patch 33 on CSC" \
    '! bash -c "$PY -I $ARGS '"'"'$APOS'"'"' $W/figbad" > "$W"/figbad.log 2>&1'
  ok "no rule of patch 33 puts params.settings inside single quotes" \
    '! grep -q "'"'"'{params.settings}'"'"'" $P/rules/p33_human_combined.smk \
     && [ "$(grep -c "{params.settings:q} " $P/rules/p33_human_combined.smk)" = 2 ]'
else
  echo "skip Figure 2 checks (no matplotlib for $PY)"
fi

# ---- numbering, replaced tables, S18h and resources -----------------------------------------------------------------------
NUM=$C/paper_numbering_patch33.tsv
ok "S12bf-S12bk are numbered once each, here and in no other numbering file" \
  '[ "$(grep -v "^#" $NUM | tail -n +2 | cut -f4 | tr "\n" " ")" = "S12bf S12bg S12bh S12bi S12bj S12bk " ] \
   && for n in S12bf S12bg S12bh S12bi S12bj S12bk; do [ "$(grep -v "^#" $C/paper_numbering*.tsv | grep -cP "^[^:]+:$n\t")" = 1 ] || exit 1; done'
ok "every numbered source is a table the step ships (the figure table under figure/)" \
  'for s in $(grep -v "^#" $NUM | tail -n +2 | cut -f6); do case $s in figure/*) [ -n "${D:-}" ] || continue; [ -s "$W/fig/${s#figure/}" ] || exit 1;; *) [ -s "$W/c1/$s" ] || exit 1;; esac; done'
ok "the rule writes exactly the numbered tables" \
  'for s in $(grep -v "^#" $NUM | tail -n +2 | cut -f6 | grep -v / | sed "s/\.tsv$//"); do grep -q "\"$s\"" $P/rules/p33_human_combined.smk || exit 1; done'
ok "each replaced table is numbered in the file the replaced list names, with the number replacing it numbered here" \
  'awk -F"\t" "!/^#/ && \$1!=\"additional_file\"{print \$2, \$3, \$4}" $C/replaced_tables_patch33.tsv | while read n f by; do
     grep -qP "^$n\tadditional\t12\t$n\t" $C/$f && grep -qP "^$by\t" $NUM || exit 1; done \
   && [ "$(awk -F"\t" "!/^#/ && \$1!=\"additional_file\"" $C/replaced_tables_patch33.tsv | cut -f2 | tr "\n" " ")" = "S12ao S12ap S12at S12au S12av S12be " ]'
ok "S18h lists the new tests and no longer the replaced tables" \
  'for n in S12bf S12bg S12bi S12bj; do grep -qP "^$n\thuman_combined_33/" $C/statistical_tests_16.tsv || exit 1; done \
   && ! grep -qP "^(S12ao|S12ap|S12au|S12av)\t" $C/statistical_tests_16.tsv'
# S18h counted from the shipped tables by methods_16.py itself (its rows for this patch, sources in a built post dir)
mkdir -p "$W"/post/human_combined_33; cp $W/c1/*.tsv "$W"/post/human_combined_33/
{ grep "^#" $C/statistical_tests_16.tsv; grep -P "^table\t" $C/statistical_tests_16.tsv; grep -P "^S12b[f-j]\t" $C/statistical_tests_16.tsv; } > "$W"/s18h.tsv
python3 -I $P/methods_16.py tests "$W"/s18h.tsv "$W"/post "$W"/s18h_out.tsv > "$W"/s18h.log 2>&1 || { cat "$W"/s18h.log; exit 1; }
OUT=tests ok "S18h counted on the shipped tables: S12bf one test (E. coli), S12bg two tests in the set all" \
  '[ "$(row $W/s18h_out.tsv table=S12bf)" = 1 ] && [ "$(row $W/s18h_out.tsv table=S12bg animal_set=all)" = 2 ]'
ok "resources: post_human_combined_33 and post_figure2_32 have whole-hour rows" \
  'grep -qP "^post_human_combined_33\t1\t16\t4$" $C/resources_33_human_combined.tsv && grep -qP "^post_figure2_32\t1\t16\t3$" $C/resources_32_figure2.tsv'

# ---- the manuscript folder ------------------------------------------------------------------------------------------------
MF=$W/mf; B=$MF/results/public_bats_csc/post/ALL
mkdir -p $B/human_combined_33/figure $B/human_combined_33/paper_33 $B/figures_32/paper_32 $B/human_pathogen_screen_26/paper_26 $B/pubmed_screen_27/paper_27
for s in .png .pdf _legend.txt; do echo new > $B/human_combined_33/figure/figure_2$s; echo old > $B/figures_32/figure_2$s; done
cap() { d=$1; shift; printf 'file\tlabel\ttitle\tsource\tversion\n' > $d/captions.tsv
  for n in "$@"; do echo t > $d/Additional_file_12_Table_$n.tsv; printf 'Additional_file_12_Table_%s.tsv\tx\tx\tx\tx\n' $n >> $d/captions.tsv; done; }
cap $B/human_combined_33/paper_33 S12bf S12bg S12bh S12bi S12bj S12bk
cap $B/figures_32/paper_32 S12be
cap $B/human_pathogen_screen_26/paper_26 S12an S12ao S12ap S12aq
cap $B/pubmed_screen_27/paper_27 S12ar S12as S12at S12au S12av
(cd $MF && bash "$TOP"/$P/make_manuscript_folder.sh > "$W"/mf.log 2>&1)
AF=$MF/results/public_bats_csc/manuscript/supplementary_tables/Additional_file_12
ok "the manuscript folder takes Figure 2 and its legend from patch 33" \
  '[ "$(cat $MF/results/public_bats_csc/manuscript/figures/Figure_2.png)" = new ] \
   && [ "$(cat $MF/results/public_bats_csc/manuscript/captions/Figure_2_legend.txt)" = new ]'
ok "it copies S12bf-S12bk and the tables nothing replaced (S12an, S12aq, S12ar, S12as)" \
  'for n in S12bf S12bg S12bh S12bi S12bj S12bk S12an S12aq S12ar S12as; do [ -f $AF/Additional_file_12_Table_$n.tsv ] || exit 1; done'
ok "and none of the replaced tables (S12ao, S12ap, S12at, S12au, S12av, S12be)" \
  'for n in S12ao S12ap S12at S12au S12av S12be; do [ ! -e $AF/Additional_file_12_Table_$n.tsv ] || exit 1; done \
   && [ "$(grep -c "replaced by a later patch" "$W"/mf.log)" = 6 ]'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

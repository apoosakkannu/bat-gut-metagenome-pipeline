#!/usr/bin/env bash
# Patch 32 (figure2_32.py) on the six built animals of the patch 26/27 tests: no CSC file read and no network. The
# patch 27 test is run first (in a kept folder) for its built samples, names.dmp and PubMed files, then patch 27's
# step 2 is run here with human calls, so Figure 2 is drawn from tables built the way the real ones are. Needs
# matplotlib and numpy (PY, default treeplot_python on PATH, else python3).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-$(command -v treeplot_python || command -v python3)}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- patch 27's tables with human calls ----------------------------------------------------------------------------------
# E. coli is in 5 animals, P. sordellii and B. cereus in 2 each (the patch 26 test's animals). E. coli and B. cereus are
# called established human pathogens, P. sordellii an emerging one; P. sordellii is also an emerging ANIMAL pathogen and
# stands in for the Helicobacter species as the highlighted species.
K=$W/p27
KEEP_DIR=$K bash $P/tests/test_pubmed_screen_27.sh > "$W"/p27.log 2>&1 \
  || { tail -5 "$W"/p27.log; exit 1; }
{ printf 'species\ttaxid\thost_group\tcall\tn_supporting_papers\tsupporting_PMIDs\tnote\tother_papers_read\n'
  printf 'Escherichia coli\t562\tanimal\testablished\t3\t1,2,3\t\t\n'
  printf 'Paraclostridium sordellii\t1505\tanimal\temerging\t2\t4,5\t\t\n'
  printf 'Bacillus cereus\t1396\tplant\tbeneficial_or_commensal\t0\t\t\t\n'
  printf 'Acinetobacter pittii\t48296\tanimal\tneeds_check\t0\t\t\t\n'
  printf 'Escherichia coli\t562\thuman\testablished\t4\t11,12,13,14\t\t\n'
  printf 'Bacillus cereus\t1396\thuman\testablished\t3\t21,22,23\t\t\n'
  printf 'Paraclostridium sordellii\t1505\thuman\temerging\t1\t31\t\t\n'; } > "$W"/calls.tsv
python3 -I $P/pubmed_tables_27.py $K/fetch/pubmed_counts.tsv $K/fetch/pubmed_titles.tsv "$W"/calls.tsv \
  $K/p26/taxa_found.tsv $K/names.dmp $K/nodes.dmp $K/lists.tsv $K/lists $K/p12.tsv $K/p17.tsv $K/samples \
  '{"n_perm":200,"seed":7}' "$W"/t27 > "$W"/t27.log 2>&1 || { cat "$W"/t27.log; exit 1; }
AT=$W/t27/pathogen_calls.tsv; AU=$W/t27/pathogen_calls_species_diet.tsv; AV=$W/t27/pathogen_calls_per_animal.tsv

# ---- Figure 2 ------------------------------------------------------------------------------------------------------------
SET='{"diets":[["plant","Plant-eating","#009E73"],["insect","Insect-eating","#0072B2"],["meat","Meat-eating","#D55E00"],["fish","Fish-eating","#332288"],["blood","Blood-feeding","#AA4499"]],"numbers":{"S12at":"S12at","S12au":"S12au","S12av":"S12av","S12be":"S12be"},"highlight":["Paraclostridium sordellii"],"min_bp":500,"main_rule":"0.05pct_set_b"}'
fig() { $PY -I $P/figure2_32.py "$1" "$2" "$3" $K/p12.tsv $K/p17.tsv $K/samples "$4" "$W"/$5 > "$W"/$5.log 2>&1; }
fig $AT $AU $AV "$SET" out || { cat "$W"/out.log; exit 1; }
D=$W/out/figure_2_data.tsv; C=$W/out/figure_2_check.tsv

ok "the figure, its draft legend, the check table and the figure table are written" \
  'for s in .png .pdf _legend.txt _check.tsv _data.tsv; do [ -s "$W"/out/figure_2$s ] || exit 1; done'
ok "every check agrees (recomputed values against S12au and S12av)" \
  '[ "$(awk -F"\t" "NR>1 && \$4!=\"yes\"" $C | wc -l)" = 0 ] && [ "$(tail -n +2 $C | wc -l)" -gt 40 ]'

# A: the established human pathogens by carrier animals, then the highlighted species with its own call
ok "panel A holds the two established human pathogens, the most widespread first, then the highlighted species" \
  '[ "$(awk -F"\t" "NR>1 && \$1==\"A\" && !s[\$3]++ {print \$3}" $D | tr "\n" "|")" = "Escherichia coli|Bacillus cereus|Paraclostridium sordellii|" ]'
OUT=call ok "the highlighted species keeps its own host group and call (animal, emerging)" \
  '[ "$(row $D panel=A item="Paraclostridium sordellii" diet=plant)" = emerging ] \
   && [ "$(OUT=host_group row $D panel=A item="Paraclostridium sordellii" diet=plant)" = animal ]'
OUT=share_pct ok "a share is the carriers over the animals of the diet (E. coli: 2 of 2 plant-eating, 1 of 1 meat-eating is 0)" \
  '[ "$(row $D panel=A item="Escherichia coli" diet=plant)" = 100 ] && [ "$(row $D panel=A item="Escherichia coli" diet=meat)" = 0 ]'
OUT=carriers ok "the carriers per diet are S12au's" \
  '[ "$(row $D panel=A item="Escherichia coli" diet=insect)" = "$(awk -F"\t" "NR==1{for(i=1;i<=NF;i++)h[\$i]=i;next} \$1==\"Escherichia coli\" && \$h[\"host_group\"]==\"human\"{print \$h[\"insect_animals\"]}" $AU)" ]'

# B: box plots of the per-animal counts, the q of S12av
# B is no longer drawn (patch 43) but its values stay in the figure table
ok "panel B has a box row per diet and call, and a test row per call" \
  '[ "$(awk -F"\t" "\$1==\"B\" && \$2==\"box\"" $D | wc -l)" = 8 ] && [ "$(awk -F"\t" "\$1==\"B\" && \$2==\"test\"" $D | wc -l)" = 2 ]'
ok "every animal has a value for each call (6 animals x 2 calls)" '[ "$(awk -F"\t" "\$2==\"animal\"" $D | wc -l)" = 12 ]'
OUT=value ok "an animal's value is the number of species of the call it carries (A1: E. coli only of the established; P. sordellii emerging)" \
  '[ "$(row $D row_type=animal sample=A1 call=established)" = 1 ] && [ "$(row $D row_type=animal sample=A1 call=emerging)" = 1 ]'
OUT=median ok "the drawn medians are S12av's" \
  '[ "$(row $D row_type=box call=established diet=plant)" = "$(row $AV row_type=diet animal_set=all host_group=human call=established diet=plant)" ]'
OUT=q ok "the q in the figure table is S12av q_bh_asymptotic of the test row, and the column is named" \
  '[ "$(row $D row_type=test call=established)" = "$(OUT=q_bh_asymptotic row $AV row_type=test animal_set=all host_group=human call=established)" ] \
   && [ "$(OUT=q_column row $D row_type=test call=emerging)" = q_bh_asymptotic ]'
ok "the legend is single-panel (patch 43): S12at, S12au and S12be, no panel B and no S12av" \
  'grep -q "Supplementary Tables S12at and S12au" "$W"/out/figure_2_legend.txt \
   && grep -q "Supplementary Table S12be" "$W"/out/figure_2_legend.txt \
   && ! grep -qE "S12av|Kruskal| B " "$W"/out/figure_2_legend.txt'

# ---- the step stops rather than drawing something it cannot reproduce --------------------------------------------------
ok "a highlighted species that is in no row of S12au stops the step" \
  '! fig $AT $AU $AV "${SET/Paraclostridium sordellii/Helicobacter mustelae}" nohl \
   && grep -q "highlight species .Helicobacter mustelae. is not in" "$W"/nohl.log'
awk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} NR>1 && $1=="diet" && $3=="human" && $4=="established" && $5=="plant" {$h["median"]=$h["median"]+1} 1' $AV > "$W"/av_bad.tsv
ok "a recomputed median that differs from S12av stops the step" \
  '! fig $AT $AU "$W"/av_bad.tsv "$SET" badmed && grep -q "checks failed" "$W"/badmed.log'
cut -f1-15,17- $AV > "$W"/av_noq.tsv
ok "S12av without its q column stops the step and names it" \
  '! fig $AT $AU "$W"/av_noq.tsv "$SET" noq && grep -q "has no column \[.q_bh_asymptotic.\]" "$W"/noq.log'
ok "an animal set the sheet does not have stops the step" \
  '! fig $AT $AU $AV "${SET%\}},\"animal_set\":\"nonesuch\"}" noset && grep -q "no column in_nonesuch\|0 test rows" "$W"/noset.log'

# ---- the numbering and the manuscript folder ---------------------------------------------------------------------------
ok "S12be is numbered once, from figure_2_data.tsv, and in no other numbering file" \
  '[ "$(grep -vc "^#" config/csc/post/paper_numbering_patch32.tsv)" = 2 ] \
   && grep -qP "^S12be\tadditional\t12\tS12be\t.*\tfigure_2_data.tsv$" config/csc/post/paper_numbering_patch32.tsv \
   && [ "$(grep -v "^#" config/csc/post/paper_numbering*.tsv | grep -cP "^[^:]+:S12be\t")" = 1 ]'
MF=$W/mf; mkdir -p $MF/results/public_bats_csc/post/ALL/figures_32/paper_32 $MF/results/public_bats_csc/post/ALL/figures_21
for s in .png .pdf _legend.txt; do echo new > $MF/results/public_bats_csc/post/ALL/figures_32/figure_2$s
  echo old > $MF/results/public_bats_csc/post/ALL/figures_21/figure_2$s; done
echo t > $MF/results/public_bats_csc/post/ALL/figures_32/paper_32/Additional_file_12_Table_S12be.tsv
printf 'file\tlabel\ttitle\tsource\tversion\nAdditional_file_12_Table_S12be.tsv\tx\tx\tx\tx\n' \
  > $MF/results/public_bats_csc/post/ALL/figures_32/paper_32/captions.tsv
(cd $MF && bash "$TOP"/$P/make_manuscript_folder.sh > "$W"/mf.log 2>&1)
# Patch 33 replaced Figure 2 and S12be with the combined-list versions (config/csc/post/replaced_tables_patch33.tsv;
# its own test checks the folder), so patch 32's figure is no longer copied, and neither is patch 21's.
ok "the manuscript folder copies neither patch 32's nor patch 21's Figure 2 any more (patch 33 replaced it)" \
  '! grep -rqx "new\|old" $MF/results/public_bats_csc/manuscript/figures/ 2>/dev/null \
   && grep -q "MISSING: results/public_bats_csc/post/ALL/human_combined_33/figure/figure_2.png" "$W"/mf.log'
ok "and S12be is reported as replaced, not copied into Additional_file_12" \
  '[ ! -e $MF/results/public_bats_csc/manuscript/supplementary_tables/Additional_file_12/Additional_file_12_Table_S12be.tsv ] \
   && grep -q "replaced by a later patch: .*Additional_file_12_Table_S12be.tsv" "$W"/mf.log'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

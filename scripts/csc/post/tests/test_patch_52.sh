#!/usr/bin/env bash
# Patch 52 on built files, no CSC file read: figure2_52.py (three-panel Figure 2) on a small S12bk and the Figure 3
# fixtures of test_methods_figures_16.sh, and renumber_52.py plan / apply on a small manuscript folder.
# PY: a python with matplotlib (the figure); the folder script is standard library only.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

# ---- the Figure 3 fixtures (small trees and S16a/S16b/S12m/S12n) -----------------------------------------------------
mkdir -p "$W"/m16
KEEP_DIR="$W"/m16 PLOT_PY="$PY" PY=python3 bash $P/tests/test_methods_figures_16.sh > "$W"/m16.log 2>&1 || { tail "$W"/m16.log; exit 1; }
F="$W"/m16/fig
S3=$(printf '{"s16a":"%s","s16b":"%s","plant_bins_by_diet":"%s","plant_bins_diet_test":"%s","bins_set":"bins all","markers":"%s","bat_hits":"%s","reference_copies":"%s","tree_key":"pp__amsH","expect_bat":2,"expect_ref":3,"outgroup_genera":["Pantoea"],"reference_strain":"GCF_054780415.1","software":{"mafft":"7.525","iqtree3":"3.1.4"},"bootstrap":1000,"dpi":100}' \
  "$F"/s16a.tsv "$F"/s16b.tsv "$F"/pbd.tsv "$F"/pbt.tsv "$F"/markers.tsv "$F"/bat.tsv "$F"/refs.tsv)
SA='{"diets":[["plant","Plant-eating","#009E73"],["insect","Insect-eating","#0072B2"],["blood","Blood-feeding","#AA4499"]],"top_species":2,"highlight":["Helicobacter mustelae"],"panel_a":{"host_group":"human","call":"established"}}'

# ---- S12bk panel A rows: two top species and one highlighted, three diets of 4, 2 and 2 animals ----------------------
{ printf 'panel\trow_type\titem\ttaxid\thost_group\tcall\tdiet\tsample\tanimals\tcarriers\tshare_pct\n'
  for x in "Escherichia coli:human:established:3:1:1" "Bacillus cereus:human:established:2:0:1" "Helicobacter mustelae:animal:established:1:0:0"; do
    IFS=: read -r s h c p i b <<< "$x"
    printf 'A\tshare\t%s\t1\t%s\t%s\tplant\t\t4\t%s\t%s\n' "$s" $h $c $p $(awk "BEGIN{printf \"%.4g\", 100*$p/4}")
    printf 'A\tshare\t%s\t1\t%s\t%s\tinsect\t\t2\t%s\t%s\n' "$s" $h $c $i $(awk "BEGIN{printf \"%.4g\", 100*$i/2}")
    printf 'A\tshare\t%s\t1\t%s\t%s\tblood\t\t2\t%s\t%s\n' "$s" $h $c $b $(awk "BEGIN{printf \"%.4g\", 100*$b/2}")
  done
  printf 'B\tanimal\thuman established species per animal\t\thuman\testablished\tplant\tA1\t\t\t\n'; } > "$W"/s12bk.tsv

# ---- 1. the figure ----------------------------------------------------------------------------------------------------
$PY -I $P/figure2_52.py "$W"/s12bk.tsv "$SA" "$S3" "$F"/trees "$F"/out/figure_3.tsv "$W"/fig > "$W"/fig.log 2>&1 || cat "$W"/fig.log
CK="$W"/fig/figure_2_check.tsv
ok "Figure 2: PNG, PDF, the drawn values and every check agrees" \
  '[ -s $W/fig/figure_2.png ] && [ -s $W/fig/figure_2.pdf ] && [ -s $W/fig/figure_2.tsv ] && [ "$(awk -F"\t" "NR>1 && \$4!=\"yes\"" $CK | wc -l)" = 0 ]'
ok "Figure 2: panels B and C checked against every value of the old Figure 3 (2 diets, q, 6 tree values, strain tip)" \
  '[ "$(grep -cE "^(B|C): " $CK)" = 10 ]'
ok "Figure 2 A: 9 shares checked against S12bk share_pct, the highlight below the top 2" \
  '[ "$(grep -c "^A: .* share, " $CK)" = 9 ] && grep -q "Helicobacter mustelae blood carriers / animals" $W/fig/figure_2.tsv'
# a changed old Figure 3 value stops the step and writes no figure
sed 's#^B\tn_bat\t2#B\tn_bat\t3#' "$F"/out/figure_3.tsv > "$W"/old3_bad.tsv
ok "a panel C value that differs from the old Figure 3 stops the step, no figure written" \
  '! $PY -I $P/figure2_52.py $W/s12bk.tsv "$SA" "$S3" $F/trees $W/old3_bad.tsv $W/figbad > $W/figbad.log 2>&1 && grep -q "checks failed" $W/figbad.log && [ ! -e $W/figbad/figure_2.png ]'
# a species after the top 2 that is not a highlight stops it
SA2=${SA/\"Helicobacter mustelae\"/\"Other one\"}
ok "a species after the top that is not a highlight species stops the step" \
  '! $PY -I $P/figure2_52.py $W/s12bk.tsv "$SA2" "$S3" $F/trees $F/out/figure_3.tsv $W/figbad2 > $W/figbad2.log 2>&1 && grep -q "not highlight species" $W/figbad2.log'

# ---- 2. the manuscript folder ----------------------------------------------------------------------------------------
M="$W"/mf/results/public_bats_csc/manuscript
mkdir -p $M/main_tables $M/figures $M/captions $M/supplementary_tables/Additional_file_1 $M/supplementary_tables/Additional_file_12
printf 'characteristic\tPlant-eating\tInsect-eating\tAll animals\nAnimals, n\t4\t2\t6\n' > $M/main_tables/Table_1.tsv
printf 'pathogen\tanimals\nE. coli\t3\n' > $M/main_tables/Table_2.tsv
printf 'marker\tanimals\nvirA\t2\n' > $M/main_tables/Table_3.tsv
printf 'Table 1. Animals, sequencing, assembly and bacterial bins by diet group. One column per diet group. Source: Supplementary Tables S1 and S4.\n' > $M/captions/Table_1_caption.txt
printf 'file\tlabel\ttitle\tsource\nTable_1.tsv\tTable 1\tSamples per host group\ttable1.tsv\nTable_2.tsv\tTable 2\tHuman pathogens by diet (see Figure 2)\tt2.tsv\nTable_3.tsv\tTable 3\tVirulence and plant markers (Figure 3A)\tt3.tsv\nAdditional_file_12_Table_S12bk.tsv\tAdditional file 12: Table S12bk\tEvery value plotted in Figure 2\tf.tsv\n' > $M/captions/captions_ALL_paper.tsv
for n in 1 2 3 4 5; do printf 'png%s' $n > $M/figures/Figure_$n.png; printf 'pdf%s' $n > $M/figures/Figure_$n.pdf; done
printf 'Figure 2. Human-pathogen species of the combined list (et al. 2022). Share of the animals of each diet.\n' > $M/captions/Figure_2_legend.txt
printf 'Figure 3. Plant-pathogen markers by diet, and the amylovoran marker tree.\n(A) Share of animals per diet with a marker.\n(B) Maximum-likelihood protein tree of amsH.\n' > $M/captions/Figure_3_legend.txt
printf 'Figure 4. Resistance. Panels as in Figure 4B; see Table 2 and Figures 4 and 5.\n' > $M/captions/Figure_4_legend.txt
printf 'Figure 5. Function, compare Figure 4C and Table 3.\n' > $M/captions/Figure_5_legend.txt
printf 'column\tdescription\tsource\nanimals\tAnimals. Table 1: Animals, n.\tS1\n' > $M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1.columns.tsv
printf 'S1 data\n' > $M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1.tsv
printf 'panel\tsource\nA\tFigure 2 (Table S12bf)\n' > $M/supplementary_tables/Additional_file_12/Additional_file_12_Table_S12bk.tsv
{ printf 'file\tcopied_from\tsource_modified\n'; (cd $M && find main_tables figures captions supplementary_tables -type f | sort | awk '{print $0"\t/src/"$0"\t2026-12-18 10:00"}'); } > $M/INDEX.tsv
cp -r $M "$W"/before

ok "plan before the figure is drawn: exits 1 naming the missing figure, the folder unchanged" \
  '! $PY -I $P/renumber_52.py plan $M $W/nofig $W/plan0 > $W/plan0.log 2>&1 && grep -q "not drawn yet" $W/plan0.log && diff -r $M $W/before > /dev/null'
$PY -I $P/renumber_52.py plan $M "$W"/fig "$W"/plan > "$W"/plan.log 2>&1 || { cat "$W"/plan.log; fail=1; }
ok "plan with the figure: exits 0, the folder unchanged, the composed caption in plan/new" \
  'diff -r $M $W/before > /dev/null && [ -s $W/plan/new/captions/Figure_2_legend.txt ]'
X="$W"/plan/renumber_52_xrefs.tsv
ok "plan lists 'Figures 4 and 5' as by hand" 'grep -q "Figures 4 and 5.*by hand" $X'
(cd $W/mf && $PY -I $TOP/$P/renumber_52.py apply results/public_bats_csc/manuscript $W/fig > $W/apply.log 2>&1) || { cat $W/apply.log; fail=1; }
S1B=$M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1b
ok "1: Table 1 is S1b byte for byte, with a 4-column column file, and main_tables has Table_1 and Table_2 only" \
  'cmp -s $W/before/main_tables/Table_1.tsv $S1B.tsv && [ "$(tail -n +2 $S1B.columns.tsv | wc -l)" = 4 ] && [ "$(ls $M/main_tables | tr "\n" " ")" = "Table_1.tsv Table_2.tsv " ]'
ok "1: S1b caption without 'Table 1.', with the source sentence; Table_1_caption.txt retired" \
  'grep -qP "^Additional_file_1_Table_S1b.tsv\tAdditional file 1: Table S1b\tAnimals, sequencing.*Source: Supplementary Tables S1 and S4\.\t" $M/captions/captions_renumber_52.tsv && [ ! -e $M/captions/Table_1_caption.txt ] && [ -e $M/_old_copies/renumber_52/captions/Table_1_caption.txt ]'
ok "2: pathogen table is Table_1, plant-marker table Table_2, contents unchanged" \
  'cmp -s $W/before/main_tables/Table_2.tsv $M/main_tables/Table_1.tsv && cmp -s $W/before/main_tables/Table_3.tsv $M/main_tables/Table_2.tsv'
ok "2: captions table: old Table_1 row dropped, Table 2 -> 1 and 3 -> 2 with labels, figure numbers in titles changed" \
  'grep -qP "^Table_1.tsv\tTable 1\tHuman pathogens by diet \(see Figure 2A\)" $M/captions/captions_ALL_paper.tsv && grep -qP "^Table_2.tsv\tTable 2\tVirulence and plant markers \(Figure 2B\)" $M/captions/captions_ALL_paper.tsv && [ "$(grep -c "^Table_" $M/captions/captions_ALL_paper.tsv)" = 2 ]'
ok "3: Figure 2 is the new drawing; old Figures 4 and 5 are Figures 3 and 4; no Figure_5" \
  'cmp -s $W/fig/figure_2.png $M/figures/Figure_2.png && [ "$(cat $M/figures/Figure_3.png)" = png4 ] && [ "$(cat $M/figures/Figure_4.pdf)" = pdf5 ] && [ ! -e $M/figures/Figure_5.png ] && [ "$(cat $M/_old_copies/renumber_52/figures/Figure_3.png)" = png3 ]'
ok "3: Figure 2 caption: title, then (A) old Figure 2 text, (B) and (C) old Figure 3 panel texts" \
  '[ "$(cat $M/captions/Figure_2_legend.txt)" = "$(printf "Figure 2. Pathogens and plant-pathogen markers.\n(A) Human-pathogen species of the combined list (et al. 2022). Share of the animals of each diet.\n(B) Share of animals per diet with a marker.\n(C) Maximum-likelihood protein tree of amsH.")" ]'
ok "3+4: old Figure 4 legend is Figure_3_legend.txt, its numbers moved; 'Figures 4 and 5' left" \
  '[ "$(cat $M/captions/Figure_3_legend.txt)" = "Figure 3. Resistance. Panels as in Figure 3B; see Table 1 and Figures 4 and 5." ] && [ "$(cat $M/captions/Figure_4_legend.txt)" = "Figure 4. Function, compare Figure 3C and Table 2." ]'
ok "4: S1 column file names Table S1b, S12bk names Figure 2A" \
  'grep -q "Table S1b: Animals, n." $M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1.columns.tsv && grep -q "Figure 2A (Table S12bf)" $M/supplementary_tables/Additional_file_12/Additional_file_12_Table_S12bk.tsv'
ok "5: INDEX.tsv: renamed files keep their source, retired ones gone, every folder file listed once" \
  'grep -qP "^main_tables/Table_1.tsv\t/src/main_tables/Table_2.tsv\t" $M/INDEX.tsv && grep -qP "^supplementary_tables/Additional_file_1/Additional_file_1_Table_S1b.tsv\t/src/main_tables/Table_1.tsv\t" $M/INDEX.tsv && ! grep -q "Table_1_caption" $M/INDEX.tsv && [ "$(cd $M && find main_tables figures captions supplementary_tables -type f | sort | tr "\n" " ")" = "$(tail -n +2 $M/INDEX.tsv | cut -f1 | sort | tr "\n" " ")" ]'
ok "backup: every changed file is in _old_copies/renumber_52 as it was" \
  'cmp -s $M/_old_copies/renumber_52/INDEX.tsv $W/before/INDEX.tsv && cmp -s $M/_old_copies/renumber_52/captions/captions_ALL_paper.tsv $W/before/captions/captions_ALL_paper.tsv && cmp -s $M/_old_copies/renumber_52/supplementary_tables/Additional_file_12/Additional_file_12_Table_S12bk.tsv $W/before/supplementary_tables/Additional_file_12/Additional_file_12_Table_S12bk.tsv'
cp -r $M "$W"/after
ok "a second apply stops and changes nothing" \
  '! (cd $W/mf && $PY -I $TOP/$P/renumber_52.py apply results/public_bats_csc/manuscript $W/fig > $W/apply2.log 2>&1) && grep -q "applied to this folder already" $W/apply2.log && diff -r $M $W/after > /dev/null'
ok "resources: post_figure2_52 has one whole-hour row (1 core, 4 GB, 1 h)" \
  'grep -qP "^post_figure2_52\t1\t4\t1$" config/csc/post/resources_52_figure2.tsv'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

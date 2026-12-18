#!/bin/bash
# Copies the numbered tables and figures of the second paper into results/public_bats_csc/manuscript/
# Table 1, Supplementary Table S1 and Supplementary Figure S1 come from the read-free (contigs-only) set; Figure 1 is
# patch 18's bin tree (excluded_bins/figure1_18/). relative_14/paper_14 holds S14k-S14m (S14m: patch 19, VFDB hits on
# all screened contigs), copied to supplementary_tables/Additional_file_14 by the loop below; taxa_richness_17/paper_17
# holds S12ai-S12al (S12al: patch 20, diet tests of taxa per animal), copied to Additional_file_12 the same way.
# Patch 21: Figures 2, 4 and 5 and Supplementary Figure S1 from figures_21/ (with legend texts), S12am from
# figures_21/paper_21; a numbered table file that its folder's captions.tsv no longer lists (S18f, dropped in patch 21;
# S15s-u of patch 14, removed in 14c) is not copied, and a copy in the manuscript folder that this run did not write is moved to _old_copies/.
# Patch 25: mobility_25/paper_25 holds S15v-S15x (the acquired genes' contigs labelled plasmid, virus or not listed),
# copied to supplementary_tables/Additional_file_15 by the loop below.
# Patch 32: Figure 2 and its draft legend come from figures_32/; figures_32/paper_32 holds S12be (every value plotted in Figure 2).
# Patch 35 (check only): phibase_rule_35/paper_35 holds S14n-S14r (the PHI-base hit rule compared on two rules),
# copied to supplementary_tables/Additional_file_14 by the loop below.
# Patch 44: every file is copied through scripts/csc/post/wording_44.py, which applies the wording rules of
# config/csc/post/wording_44.tsv (no other manuscript or paper, no pipeline patch or stage, no internal folder path in a
# numbered table, column description or caption; nothing recomputed), S1's column descriptions come from the read-free
# S1 the folder holds, and the folder is checked at the end: the hits go to wording_check.tsv and the script exits 1.
# Patch 45: the numbered tables of patches 37 to 42 (S16d-S16p, S17f-S17v, S14s-S14ai, S12bl-S12bm) are copied from
# their paper_NN/ folders like the earlier ones; a table its folder's captions.tsv does not list is still copied when a
# numbering file numbers it (S17k, which patch 37 copies from a target of its own), and such a table takes its caption
# from the numbering file (captions/captions_numbering_only.tsv). The folder is then checked against every numbering
# file (numbering_45.py check -> numbering_check.tsv): a numbered table missing from the folder or without a caption
# makes the script exit 1, as a wording hit does.
set -u
CONF=$(cd "$(dirname "$0")/../../.." && pwd)/config/csc/post
WORDING=$(cd "$(dirname "$0")" && pwd)/wording_44.py
NUMBERING=$(cd "$(dirname "$0")" && pwd)/numbering_45.py
PY=${PYTHON:-python3}
REPLACED=$(for f in "$CONF"/replaced_tables_*.tsv; do [ -f "$f" ] && awk -F'\t' '!/^#/ && $1!="additional_file" && NF>1 {print "Additional_file_"$1"_Table_"$2".tsv"}' "$f"; done)
P=results/public_bats_csc/post/ALL
M=results/public_bats_csc/manuscript
NUMBERED=$($PY -I "$NUMBERING" numbered) || { echo "numbering files unreadable"; exit 1; }
TG=$P/pathogens_extended/two_groups
CO=$P/excluded_bins/contigs_only/paper
TREE=$P/excluded_bins/bin_tree_pruned
mkdir -p $M/main_tables $M/figures $M/supplementary_figures $M/supplementary_tables $M/captions $M/_old_copies
printf "file\tcopied_from\tsource_modified\n" > $M/INDEX.tsv
cp_one () { # source dest
  [ -f "$1" ] || { echo "MISSING: $1"; return 0; }
  $PY -I "$WORDING" copy "$1" "$2" && printf "%s\t%s\t%s\n" "${2#$M/}" "$1" "$(date -r "$1" '+%F %H:%M')" >> $M/INDEX.tsv
}
for f in $P/paper/Table_[0-9]*; do b=$(basename "$f"); [ "$b" = Table_1.tsv ] && continue; cp_one "$f" $M/main_tables/$b; done
cp_one $CO/Table_1.tsv $M/main_tables/Table_1.tsv
cp_one $CO/work/table1_caption.txt $M/captions/Table_1_caption.txt  # patch 46: Table 1's caption, from the same S1
F21=$P/figures_21
for e in png pdf; do
  cp_one $F21/supplementary_figure_s1.$e $M/supplementary_figures/Supplementary_Figure_S1.$e
  cp_one $P/excluded_bins/figure1_18/Figure_1.$e $M/figures/Figure_1.$e
done
# Figure 3: patch 16's black-and-grey version (figures_16/), with its legend text; Figures 2, 4 and 5 from patch 21.
# Figure 2 from patch 32 (human-pathogen screen); Figures 4 and 5 from patch 21 (the comment above is out of date).
F32=$P/figures_32
F33=$P/human_combined_33
for e in png pdf; do cp_one $F33/figure/figure_2.$e $M/figures/Figure_2.$e; done
cp_one $F33/figure/figure_2_legend.txt $M/captions/Figure_2_legend.txt
for e in png pdf; do cp_one $F21/figure_4.$e $M/figures/Figure_4.$e; done
cp_one $F21/figure_4_legend.txt $M/captions/Figure_4_legend.txt
# Patch 36: Figure 5 (panels grouped by category, same tables S5e-S5g) and its draft legend from figures_36/.
F36=$P/figures_36
for e in png pdf; do cp_one $F36/figure_5.$e $M/figures/Figure_5.$e; done
cp_one $F36/figure_5_legend.txt $M/captions/Figure_5_legend.txt
cp_one $F21/supplementary_figure_s1_caption.txt $M/captions/Supplementary_Figure_S1_caption.txt
for e in png pdf; do cp_one $P/figures_16/figure_3.$e $M/figures/Figure_3.$e; done
cp_one $P/figures_16/figure_3_legend.txt $M/captions/Figure_3_legend.txt
for d in $P/paper $P/pathogens_extended/paper $P/excluded_bins/contigs_only/paper_10g $P/plant_diet_10h/paper_10h $P/plant_trees_10i/paper_10i $P/excluded_bins/paper_10f $P/paper_11 $P/pathogen_contigs_12/paper_12 $P/relative_14/paper_14 $P/plant_contigs_16/paper_16 $P/methods_16/paper_16b $P/taxa_richness_17/paper_17 $F21/paper_21 $P/mobility_25/paper_25 $P/human_pathogen_screen_26/paper_26 $P/pubmed_screen_27/paper_27 $P/names_29/paper_29 $P/bin_groups_30/paper_30 $P/plant_calls_31/paper_31 $P/figures_32/paper_32 $F33/paper_33 $P/phibase_rule_35/paper_35 $P/plant_check_37/paper_37 $P/vfdb_categories_38/paper_38 $P/vfdb_secretion_38b/paper_38b $P/vfdb_effectors_38c/paper_38c $P/pathogen_per_animal_39/paper_39 $P/plant_combined_40/paper_40 $P/ams_trees_41/paper_41 $P/lens_flag_bins_42/paper_42; do
  for f in $d/Additional_file_*; do
    [ -f "$f" ] || continue
    b=$(basename "$f"); [ "$d" = "$P/paper" ] && case "$b" in Additional_file_1_Table_S1.tsv|Additional_file_1_Table_S1.columns.tsv) continue;; esac
    if printf '%s\n' "$REPLACED" | grep -qxF "$b"; then echo "replaced by a later patch: $f"; continue; fi
    case "$b" in *_Table_*.columns.tsv|*_columns.tsv) ;; *_Table_*)  # numbered tables only, not column dictionaries
      if [ -f $d/captions.tsv ] && ! cut -f1 $d/captions.tsv | grep -qxF "$b" && ! printf '%s\n' "$NUMBERED" | grep -qxF "$b"; then
        echo "not numbered any more: $f"; continue; fi;;
    esac
    num=$(echo "$b" | sed -E 's/^Additional_file_([0-9]+)_.*/\1/')
    mkdir -p $M/supplementary_tables/Additional_file_$num
    cp_one "$f" $M/supplementary_tables/Additional_file_$num/$b
  done
  [ -f $d/captions.tsv ] && cp_one $d/captions.tsv $M/captions/captions_$(basename $(dirname $d))_$(basename $d).tsv
done
mkdir -p $M/supplementary_tables/Additional_file_1
cp_one $CO/Additional_file_1_Table_S1.tsv $M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1.tsv
# patch 44: the column descriptions of the read-free S1 above (without cell_equivalents and kraken2_bacterial_share),
# not those of patch 6's S1, which describe two columns this S1 does not have
cp_one $CO/work/S1_samples.columns.tsv $M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1.columns.tsv
# patch 49: the Table 1 row(s) each S1 column is counted for, added to its description (Table 1's caption no longer lists them)
[ -f $CO/work/table1_s1_columns.tsv ] && { $PY -I "$(dirname "$WORDING")/s1_table1_rows_49.py" $CO/work/table1_s1_columns.tsv \
  $M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1.columns.tsv || exit 1; }
# copies an earlier run wrote that this run did not (a dropped table such as S18f) go to _old_copies/
for f in $(find $M/main_tables $M/figures $M/supplementary_figures $M/supplementary_tables $M/captions -type f); do
  r=${f#$M/}
  if ! cut -f1 $M/INDEX.tsv | grep -qxF "$r"; then
    mkdir -p "$M/_old_copies/$(dirname "$r")"; mv "$f" "$M/_old_copies/$r"; echo "moved to _old_copies: $r"
  fi
done
# patch 45: a caption for every numbered table in the folder that no captions_*.tsv lists (S17k), from the numbering file;
# after the clean-up above, so that a stale caption or table of an earlier run counts for nothing
rm -f $M/captions/captions_numbering_only.tsv
mkdir -p $M/_build
$PY -I "$NUMBERING" captions $M > $M/_build/captions_numbering_only.tsv || exit 1
[ "$(wc -l < $M/_build/captions_numbering_only.tsv)" -gt 1 ] && cp_one $M/_build/captions_numbering_only.tsv $M/captions/captions_numbering_only.tsv
echo "main tables:   $(ls $M/main_tables | wc -l)"
echo "figure files:  $(ls $M/figures | wc -l)"
echo "supplementary: $(find $M/supplementary_tables -type f | wc -l) files in $(ls $M/supplementary_tables | wc -l) folders"
# patch 44: the wording check of everything the folder now holds (INDEX.tsv, _old_copies/ and figures are not read)
$PY -I "$WORDING" check $M/main_tables $M/supplementary_tables $M/captions > $M/wording_check.tsv
rc=$?
if [ $rc -ne 0 ]; then echo "wording check: $(wc -l < $M/wording_check.tsv) hit(s), listed in $M/wording_check.tsv"; fi
# patch 45: every table the numbering files number is in the folder, with a caption
$PY -I "$NUMBERING" check $M > $M/numbering_check.tsv
nrc=$?
if [ $nrc -ne 0 ]; then
  echo "numbering check: $(grep -c MISSING $M/numbering_check.tsv) numbered table(s) missing or without a caption, listed in $M/numbering_check.tsv"
  grep MISSING $M/numbering_check.tsv | cut -f1,2,4,5 | sed 's/^/  /'
fi
[ $rc -eq 0 ] && [ $nrc -eq 0 ] || exit 1

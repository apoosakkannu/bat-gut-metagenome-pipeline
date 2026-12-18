#!/usr/bin/env bash
# Patch 47 (the plant-pathogen markers per megabase, Table S16q) on patch 40's own fixture: standard library,
# no CSC file, no network, nothing of the paper read or written.
#   (a) patch 40's fixture and its animals step, run once with KEEP_DIR so that this test adds no second fixture
#   (b) by_animal (S16l): specific_genes and the four per-megabase columns, specific against all marker genes
#   (c) per_mb (S16q): the five diets and the all_diets row, animals with a hit, median, quartiles, range, mean
#   (d) the all_diets row is every animal of the set once, and the Kruskal-Wallis block never sees it
#   (e) by_diet (S16j): the renamed column, and the old name gone
#   (f) the shipped numbering row, the rule output and the documentation
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
C=config/csc/post
S=$P/plant_combined_40.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

# ---- (a) patch 40's fixture ----------------------------------------------------------------------------------------
KEEP_DIR=$W PY=$PY bash "$HERE/test_plant_combined_40.sh" > "$W"/p40.log 2>&1 || true
A=$W/outA
ok "fixture: patch 40's animals step ran" "[ -s $A/by_animal.tsv ] && [ -s $A/by_diet.tsv ]"
ok "fixture: patch 40's own checks still pass" "grep -q 'all checks passed' $W/p40.log"

an() { awk -F'\t' -v s="$1" -v o="$2" \
  'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $1==s{print $h[o]}' "$A/by_animal.tsv"; }
pm() { awk -F'\t' -v me="$1" -v d="$2" -v o="$3" \
  'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["animal_set"]=="all" && $h["tier"]=="primary" && \
   $h["marker_set"]=="all" && $h["measure"]==me && $h["diet"]==d {print $h[o]}' "$A/per_mb.tsv"; }

# ---- (b) by_animal: the specific half beside the whole panel --------------------------------------------------------
ok "by_animal: specific_genes is a column" "head -1 $A/by_animal.tsv | grep -q 'primary__all__specific_genes'"
ok "by_animal: A1 has three marker genes and two of a specific family" \
   "[ \"\$(an A1 primary__all__genes)\" = 3 ] && [ \"\$(an A1 primary__all__specific_genes)\" = 2 ]"
ok "by_animal: genes_per_mb still counts every marker gene" "[ \"\$(an A1 primary__all__genes_per_mb)\" = 0.075 ]"
ok "by_animal: specific_genes_per_mb counts the specific ones only" \
   "[ \"\$(an A1 primary__all__specific_genes_per_mb)\" = 0.050 ]"
ok "by_animal: markers_per_mb and specific_markers_per_mb are there" \
   "[ \"\$(an A1 primary__all__markers_per_mb)\" = 0.075 ] && [ \"\$(an A1 primary__all__specific_markers_per_mb)\" = 0.050 ]"
ok "by_animal: the insect animal's hrcC is not specific" \
   "[ \"\$(an A2 primary__all__specific_genes)\" = 0 ] && [ \"\$(an A2 primary__all__specific_markers_per_mb)\" = 0.000 ]"
ok "by_animal: the low-megabase animal uses its own megabases" \
   "[ \"\$(an A3 primary__all__genes_per_mb)\" = 0.000 ]"
ok "by_animal: the ams animal loses its specific marker in the second marker set" \
   "[ \"\$(an A5 primary__all__specific_markers_per_mb)\" = 0.025 ] && [ \"\$(an A5 primary__no_hrpR_hrpS_ams__specific_markers_per_mb)\" = 0.000 ]"

# ---- (c) per_mb: the distribution ------------------------------------------------------------------------------------
ok "per_mb: the table is written" "[ -s $A/per_mb.tsv ]"
ok "per_mb: four measures" "[ \$(awk -F'\t' 'NR>1{print \$5}' $A/per_mb.tsv | sort -u | wc -l) -eq 4 ]"
ok "per_mb: three animals carry a specific marker" \
   "[ \"\$(pm specific_markers_per_mb all_diets animals_with_a_hit)\" = 3 ]"
ok "per_mb: the animals without a hit are in the distribution with 0" \
   "[ \"\$(pm specific_markers_per_mb all_diets animals)\" = 6 ] && [ \"\$(pm specific_markers_per_mb all_diets per_mb_min)\" = 0 ]"
ok "per_mb: the median of the six animals" "[ \"\$(pm specific_markers_per_mb all_diets per_mb_median)\" = 0.0125 ]"
ok "per_mb: the quartiles" \
   "[ \"\$(pm specific_markers_per_mb all_diets per_mb_q1)\" = 0 ] && [ \"\$(pm specific_markers_per_mb all_diets per_mb_q3)\" = 0.025 ]"
ok "per_mb: the maximum is the animal with two specific markers" \
   "[ \"\$(pm specific_markers_per_mb all_diets per_mb_max)\" = 0.05 ]"
ok "per_mb: the mean is over every animal, not over the carriers" \
   "[ \"\$(pm specific_markers_per_mb all_diets per_mb_mean)\" = 0.01667 ]"
ok "per_mb: the plant diet is the two plant-eating animals" \
   "[ \"\$(pm specific_markers_per_mb plant animals)\" = 2 ] && [ \"\$(pm specific_markers_per_mb plant per_mb_median)\" = 0.0375 ]"
ok "per_mb: a diet without a carrier is a row of zeros" \
   "[ \"\$(pm specific_markers_per_mb blood animals_with_a_hit)\" = 0 ] && [ \"\$(pm specific_markers_per_mb blood per_mb_max)\" = 0 ]"
ok "per_mb: the whole panel has more carriers than the specific half" \
   "[ \"\$(pm markers_per_mb all_diets animals_with_a_hit)\" = 5 ]"
ok "per_mb: the second marker set drops the ams animal" \
   "[ \$(awk -F'\t' 'NR>1 && \$1==\"all\" && \$2==\"primary\" && \$4==\"no_hrpR_hrpS_ams\" && \$5==\"specific_markers_per_mb\" && \$7==\"all_diets\"{print \$10}' $A/per_mb.tsv) -eq 2 ]"
ok "per_mb: every animal set is a block" "[ \$(awk -F'\t' 'NR>1{print \$1}' $A/per_mb.tsv | sort -u | wc -l) -eq 3 ]"
ok "per_mb: the per-animal rows reproduce the all_diets median" \
   "[ \"\$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[\$i]=i;next}{print \$h[\"primary__all__specific_markers_per_mb\"]}' $A/by_animal.tsv | sort -n | awk 'NR==3{a=\$1} NR==4{print (a+\$1)/2}')\" = 0.0125 ]"

# ---- (d) the all_diets row and the tests -----------------------------------------------------------------------------
ok "all_diets: the row is every animal of the set once" \
   "[ \"\$(pm genes_per_mb all_diets animals)\" = \$(awk -F'\t' 'NR>1 && \$1==\"all\" && \$2==\"primary\" && \$4==\"all\" && \$5==\"specific_markers_per_mb\" && \$7!=\"all_diets\"{s+=\$8} END{print s}' $A/per_mb.tsv) ]"
ok "all_diets: by_diet carries it too" \
   "[ \"\$(awk -F'\t' 'NR>1 && \$1==\"all\" && \$2==\"primary\" && \$4==\"all\" && \$5==\"all_diets\"{print \$6}' $A/by_diet.tsv)\" = 6 ]"
ok "all_diets: the Kruskal-Wallis block is untouched, still 8 tests" \
   "[ \$(awk -F'\t' 'NR>1 && \$1==\"all\" && \$2==\"primary\"' $A/tests.tsv | wc -l) -eq 8 ]"
ok "all_diets: no test row mentions it" "! grep -q 'all_diets' $A/tests.tsv"
ok "all_diets: the checks name the number of animals" "grep -q 'all_diets row' $A/animal_checks.tsv"

# ---- (e) by_diet: the renamed column ----------------------------------------------------------------------------------
ok "by_diet: the column that repeated the animals is renamed" \
   "head -1 $A/by_diet.tsv | grep -q 'animals_with_screened_mb'"
ok "by_diet: the old name is gone" "! head -1 $A/by_diet.tsv | grep -q 'animals_genes_per_mb'"
ok "by_diet: it counts the animals with megabases, not the animals of the row" \
   "[ \"\$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[\$i]=i;next} \$1==\"all\" && \$2==\"primary\" && \$4==\"all\" && \$5==\"all_diets\"{print \$h[\"animals_with_screened_mb\"]}' $A/by_diet.tsv)\" = 6 ]"

# ---- (f) the shipped files ---------------------------------------------------------------------------------------------
NUM=$C/paper_numbering_patch40.tsv
SMK=$P/rules/p40_plant_combined.smk
ok "shipped: S16q is numbered" "[ \$(awk -F'\t' '\$1==\"S16q\" && \$6==\"animals/per_mb.tsv\"' <(grep -v '^#' $NUM) | wc -l) -eq 1 ]"
ok "shipped: S16q names the same target" \
   "[ \"\$(awk -F'\t' '\$1==\"S16q\"{print \$7}' <(grep -v '^#' $NUM))\" = post_plant_combined_40 ]"
ok "shipped: its caption is one line" "[ \$(awk -F'\t' '\$1==\"S16q\"' <(grep -v '^#' $NUM) | wc -l) -eq 1 ]"
ok "shipped: the caption says the basis is Table S14aa" \
   "awk -F'\t' '\$1==\"S16q\"{print \$5}' <(grep -v '^#' $NUM) | grep -q 'S14aa'"
ok "shipped: no S14 number is rewritten" \
   "! awk -F'\t' 'NR>1{print \$4}' <(grep -v '^#' $NUM) | grep -q '^S14'"
ok "shipped: per_mb.tsv is an output of the animals rule" "grep -q 'per_mb=f\"{P40}/animals/per_mb.tsv\"' $SMK"
ok "shipped: no new rule is added" "[ \$(grep -c '^rule post_plant_combined_40' $SMK) -eq 8 ]"
ok "docs: the per-megabase table is documented" "grep -q 'S16q' docs/csc/post/p40_plant_combined.md"
ok "script: standard library only" \
   "! grep -E '^(import|from) ' $S | grep -vE 'collections|csv|gzip|importlib|json|os|sys' | grep -q ."

echo
[ "$fail" = 0 ] && echo "all checks passed" || echo "FAILURES"
exit "$fail"

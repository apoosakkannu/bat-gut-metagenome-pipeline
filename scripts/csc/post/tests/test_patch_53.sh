#!/usr/bin/env bash
# Patch 53 on built files, no CSC file read: figure2_53.py (patch 52's Figure 2 + its legend) on a small S12bk and the
# Figure 3 fixtures of test_methods_figures_16.sh, renumber_53.py plan / apply on patch 52's small manuscript folder,
# and the DAG of rule post_figure2_53 against rule post_figure2_52 in a stand-in workflow that includes the real rule
# files of patches 52 and 53 (needs snakemake on PATH or SNAKEMAKE; that part is skipped, and said so, without it).
# PY: a python with matplotlib (the figure).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
SM=${SNAKEMAKE:-$(command -v snakemake || true)}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

# ---- patch 52's test, kept: the Figure 3 fixtures, its figure and its manuscript folder before apply ---------------
mkdir -p "$W"/t52
KEEP_DIR="$W"/t52 PY="$PY" bash $P/tests/test_patch_52.sh > "$W"/t52.log 2>&1 || { tail "$W"/t52.log; exit 1; }
F="$W"/t52/m16/fig
S3=$(printf '{"s16a":"%s","s16b":"%s","plant_bins_by_diet":"%s","plant_bins_diet_test":"%s","bins_set":"bins all","markers":"%s","bat_hits":"%s","reference_copies":"%s","tree_key":"pp__amsH","expect_bat":2,"expect_ref":3,"outgroup_genera":["Pantoea"],"reference_strain":"GCF_054780415.1","software":{"mafft":"7.525","iqtree3":"3.1.4"},"bootstrap":1000,"dpi":100}' \
  "$F"/s16a.tsv "$F"/s16b.tsv "$F"/pbd.tsv "$F"/pbt.tsv "$F"/markers.tsv "$F"/bat.tsv "$F"/refs.tsv)
SA='{"diets":[["plant","Plant-eating","#009E73"],["insect","Insect-eating","#0072B2"],["blood","Blood-feeding","#AA4499"]],"top_species":2,"highlight":["Helicobacter mustelae","Helicobacter himalayensis"],"panel_a":{"host_group":"human","call":"established"}}'

# ---- S12bk panel A rows: two top species, the two Helicobacter species with their animal calls below ---------------
{ printf 'panel\trow_type\titem\ttaxid\thost_group\tcall\tdiet\tsample\tanimals\tcarriers\tshare_pct\n'
  for x in "Escherichia coli:human:established:3:1:1" "Bacillus cereus:human:established:2:0:1" \
           "Helicobacter mustelae:animal:established:1:0:0" "Helicobacter himalayensis:animal:emerging:0:1:0"; do
    IFS=: read -r s h c p i b <<< "$x"
    printf 'A\tshare\t%s\t1\t%s\t%s\tplant\t\t4\t%s\t%s\n' "$s" $h $c $p $(awk "BEGIN{printf \"%.4g\", 100*$p/4}")
    printf 'A\tshare\t%s\t1\t%s\t%s\tinsect\t\t2\t%s\t%s\n' "$s" $h $c $i $(awk "BEGIN{printf \"%.4g\", 100*$i/2}")
    printf 'A\tshare\t%s\t1\t%s\t%s\tblood\t\t2\t%s\t%s\n' "$s" $h $c $b $(awk "BEGIN{printf \"%.4g\", 100*$b/2}")
  done
  printf 'B\tanimal\thuman established species per animal\t\thuman\testablished\tplant\tA1\t\t\t\n'; } > "$W"/s12bk.tsv

# ---- 1. the figure and its legend ----------------------------------------------------------------------------------
$PY -I $P/figure2_53.py "$W"/s12bk.tsv "$SA" "$S3" "$F"/trees "$F"/out/figure_3.tsv "$W"/fig > "$W"/fig.log 2>&1 || cat "$W"/fig.log
$PY -I $P/figure2_52.py "$W"/s12bk.tsv "$SA" "$S3" "$F"/trees "$F"/out/figure_3.tsv "$W"/fig52 > "$W"/fig52.log 2>&1 || cat "$W"/fig52.log
L="$W"/fig/figure_2_legend.txt
ok "Figure 2: PNG, PDF, legend written and every check of figure2_52.py agrees" \
  '[ -s $W/fig/figure_2.png ] && [ -s $W/fig/figure_2.pdf ] && [ -s $L ] && [ "$(awk -F"\t" "NR>1 && \$4!=\"yes\"" $W/fig/figure_2_check.tsv | wc -l)" = 0 ]'
ok "the drawn values and the checks are patch 52's, byte for byte" \
  'cmp -s $W/fig/figure_2.tsv $W/fig52/figure_2.tsv && cmp -s $W/fig/figure_2_check.tsv $W/fig52/figure_2_check.tsv'
ok "legend: a title line, then (A), (B), (C) lines and the diet note, nothing else" \
  '[ "$(cut -c1-4 $L | tr "\n" "|")" = "Figu|(A) |(B) |(C) |Frui|" ]'
ok "legend: the only panel letters are A, B and C, once each (no nested A and B inside (A))" \
  '[ "$(grep -oE "\([A-Z]\)" $L | tr -d "\n")" = "(A)(B)(C)" ] && ! grep -qE "(^|[ .;])[AB] (Number|Share)" $L'
ok "legend (A): the bar chart only - no box plot, quartile, whisker or per-animal text" \
  '! grep -qiE "box|quartile|whisker|per animal|Kruskal-Wallis test, q the" <(sed -n 2p $L)'
ok "legend (A): veterinary, not animal: H. mustelae (veterinary, established), H. himalayensis (veterinary, emerging)" \
  'grep -qF "Helicobacter mustelae (veterinary, established) and Helicobacter himalayensis (veterinary, emerging)" $L && ! grep -qE "\(animal, " $L'
ok "legend (A): two species, 8 animals (plant-eating 4, insect-eating 2, blood-feeding 2)" \
  'sed -n 2p $L | grep -qF "each of the 2 species called established human pathogens" && sed -n 2p $L | grep -qF "(8 animals: plant-eating 4, insect-eating 2 and blood-feeding 2)"'
ok "legend (B): marker bars coloured by diet only - no dark grey, light grey or bin bars" \
  'sed -n 3p $L | grep -qF "bars coloured by diet" && ! grep -qiE "grey|gray|bin of a plant-pathogen|plant-pathogen bins|permutation" <(sed -n 3p $L)'
ok "legend (B): the animal count and n per diet are S16a's (fixture: 2 diets)" \
  'n=$(awk -F"\t" "NR>1 && \$1==\"all\" && \$2==\"primary\" && \$3==\"plant_pathogen\" && \$4==\"all\" {s+=\$6} END{print s}" $F/s16a.tsv 2>/dev/null); sed -n 3p $L | grep -qE "\(${n:-x} animals: "'
ok "legend: no internal column, setting or file name" \
  '! grep -qE "q_bh|asymptotic|animals_with_marker_pct|animal set|tier primary|primary tier|marker set|\bpanel\b|\.contree|plant_pathogen" $L'
ok "legend: only the numbered tables S12bf, S12bh, S12bi, S12bk, S16a, S16b, S17a, S17b, S17c" \
  '[ "$(grep -oE "Table S[0-9]+[a-z]+" $L | sort -u | tr "\n" " ")" = "Table S12bf Table S12bh Table S12bi Table S12bk Table S16a Table S16b Table S17a Table S17b Table S17c " ]'
ok "panel A draws veterinary beside the highlighted species too (the rows figure2_52.py draws from)" \
  '[ "$(cd $P && $PY -c "import json,sys,importlib.util as u; s=u.spec_from_file_location(\"f\",\"figure2_53.py\"); m=u.module_from_spec(s); s.loader.exec_module(m); t,e,_a,_n=m.F52.panel_a_rows(sys.argv[1],{\"top_species\":2,\"panel_a\":{\"host_group\":\"human\",\"call\":\"established\"},**json.loads(sys.argv[2])},[]); print(\" \".join(r[\"host_group\"] for r in t+e))" $W/s12bk.tsv "$SA" 2>&1)" = "human human veterinary veterinary" ]'

# ---- 2. renumber_53.py: patch 52's operations, the caption from figure2_53.py ----------------------------------------
M0="$W"/t52/before
mkdir -p "$W"/mf/results/public_bats_csc; cp -r $M0 "$W"/mf/results/public_bats_csc/manuscript
M="$W"/mf/results/public_bats_csc/manuscript
$PY -I $P/renumber_53.py plan $M "$W"/fig "$W"/plan > "$W"/plan.log 2>&1 || { cat "$W"/plan.log; fail=1; }
$PY -I $P/renumber_52.py plan $M "$W"/fig "$W"/plan52 > "$W"/plan52.log 2>&1 || true
ok "plan: the new Figure 2 caption is figure2_53.py's legend; the folder unchanged" \
  'cmp -s $W/plan/new/captions/Figure_2_legend.txt $L && diff -r $M $M0 > /dev/null'
ok "plan: every file operation and number change is patch 52's" \
  'cmp -s $W/plan/renumber_52_plan.tsv $W/plan52/renumber_52_plan.tsv && cmp -s $W/plan/renumber_52_xrefs.tsv $W/plan52/renumber_52_xrefs.tsv'
ok "plan without the legend (figure2_52 output) stops and names rule post_figure2_53" \
  '! $PY -I $P/renumber_53.py plan $M $W/fig52 $W/plan0 > $W/plan0.log 2>&1 && grep -q "post_figure2_53" $W/plan0.log'
(cd "$W"/mf && $PY -I $TOP/$P/renumber_53.py apply results/public_bats_csc/manuscript "$W"/fig > "$W"/apply.log 2>&1) || { cat "$W"/apply.log; fail=1; }
ok "apply: captions/Figure_2_legend.txt is the legend, figures/Figure_2.png the new figure" \
  'cmp -s $M/captions/Figure_2_legend.txt $L && cmp -s $M/figures/Figure_2.png $W/fig/figure_2.png'
ok "a second apply (also with renumber_52.py) stops on _old_copies/renumber_52" \
  '! (cd $W/mf && $PY -I $TOP/$P/renumber_53.py apply results/public_bats_csc/manuscript $W/fig > $W/apply2.log 2>&1) && grep -q "applied to this folder already" $W/apply2.log'

# ---- 3. the DAG: post_figure2_53 never pulls in post_human_combined_33_figure ---------------------------------------
# A stand-in workflow: the real rule files of patches 52 and 53, stand-in rules for their producers. figure2_32.py is
# made newer than S12bk, as on CSC on 18 December (patch 43 after the 17 December run).
if [ -n "$SM" ]; then
  D="$W"/dag; mkdir -p $D/scripts/csc/post/rules $D/in $D/o/figure $D/o/figures_16 $D/logs
  cp $P/rules/p52_figure2_merged.smk $P/rules/p53_figure2_legend.smk $D/scripts/csc/post/rules/
  for f in figure2_53.py figure2_52.py figure3_16.py plant_tree_figure_10i.py figures_21.py; do echo "# $f" > $D/scripts/csc/post/$f; done
  cat > $D/Snakefile <<'EOF'
import json
O, POST, PLOGS, POST_TOOLS, PT_TREES = "o", "scripts/csc/post", "logs", "true", "in/trees"
P33_FIG, P16B_FIG, P16B_FIG3, PT_SETTINGS = "o/figure", "o/figures_16", {}, {"outgroup_genera": [], "bootstrap": 1}
p16b_versions = lambda: {}
p33_figure_settings = lambda w: "{}"
rule post_human_combined_33_figure:
    input: script=f"{POST}/figure2_32.py"
    output: f"{P33_FIG}/figure_2_data.tsv"
    shell: "cp {input.script} {output}"
rule post_figure3_16:
    input: s16a="in/s16a", s16b="in/s16b", plant_bins_by_diet="in/pbd", plant_bins_diet_test="in/pbt", trees="in/tl", markers="in/m", hits="in/h", copies="in/c"
    output: listing=f"{P16B_FIG}/figure_3.tsv"
    shell: "touch {output}"
include: "scripts/csc/post/rules/p52_figure2_merged.smk"
include: "scripts/csc/post/rules/p53_figure2_legend.smk"
EOF
  (cd $D && for f in s16a s16b pbd pbt tl m h c; do echo x > in/$f; done && echo old > scripts/csc/post/figure2_32.py \
     && touch -d '2026-12-17 10:00' in/* scripts/csc/post/*.py && echo s > o/figures_16/figure_3.tsv && echo s > o/figure/figure_2_data.tsv \
     && touch -d '2026-12-17 18:14' o/figures_16/figure_3.tsv o/figure/figure_2_data.tsv && touch -d '2026-12-18 00:55' scripts/csc/post/figure2_32.py)
  jobs() { (cd $D && "$SM" "$1" -n --cores 1 --nolock --quiet rules 2>&1) | awk '$1 ~ /^post_/ {print $1}' | sort | tr "\n" " "; }
  J52=$(jobs post_figure2_52); J53=$(jobs post_figure2_53)
  echo "     dry run post_figure2_52: $J52"; echo "     dry run post_figure2_53: $J53"
  ok "stand-in DAG reproduces CSC: post_figure2_52 lists two jobs, the old post_human_combined_33_figure among them" \
    '[ "$J52" = "post_figure2_52 post_human_combined_33_figure " ]'
  ok "post_figure2_53 lists exactly one job, itself" '[ "$J53" = "post_figure2_53 " ]'
  # the same with ancient() on patch 52's S12bk input instead: Snakemake 8.30 still schedules the out-of-date producer
  # (and, oddly, then leaves post_figure2_52 itself out of the list)
  sed 's#s12bk=f"{P33_FIG}/figure_2_data.tsv"#s12bk=ancient(f"{P33_FIG}/figure_2_data.tsv")#' $P/rules/p52_figure2_merged.smk > $D/p52_ancient.smk
  sed 's#scripts/csc/post/rules/p52_figure2_merged.smk#p52_ancient.smk#' $D/Snakefile > $D/Snakefile_ancient
  JA=$( (cd $D && "$SM" -s Snakefile_ancient post_figure2_52 -n --cores 1 --nolock --quiet rules 2>&1) | awk '$1 ~ /^post_/ {print $1}' | sort | tr "\n" " ")
  ok "ancient() is not enough: with it the dry run of post_figure2_52 still lists the old job" \
    'grep -q "ancient(" $D/p52_ancient.smk && echo "$JA" | grep -q "post_human_combined_33_figure"'
  rm $D/o/figure/figure_2_data.tsv
  ok "S12bk missing: still one job in the dry run, and the job stops naming S12bk" \
    '[ "$(jobs post_figure2_53)" = "post_figure2_53 " ] && ! (cd $D && "$SM" --cores 1 --nolock post_figure2_53 > run.log 2>&1) && grep -q "figure_2_data.tsv is missing or empty" $D/logs/figure2_53.log'
else
  echo "skip the DAG checks: no snakemake on PATH (set SNAKEMAKE=...)"
fi

ok "resources: post_figure2_53 has one whole-hour row (1 core, 4 GB, 1 h)" \
  'grep -qP "^post_figure2_53\t1\t4\t1$" config/csc/post/resources_53_figure2.tsv'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

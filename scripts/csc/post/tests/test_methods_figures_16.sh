#!/usr/bin/env bash
# Patch 16, second part, on small built trees, no CSC file read:
#   methods_16.py sizes (S18i / S18j), methods_16.py tests (S18h), figure3_16.py (Figure 3, when matplotlib is there:
#   PLOT_PY, default treeplot_python, then python3).
# The Kruskal-Wallis values are checked against a second implementation written here, not against the tested code.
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

# ---- shared animals: six animals, three diets, two studies (as test_paper_text_15.sh) --------------------------------
{ printf 'sample\truns\tstudy\tspecies\tdiet\tgbp\n'
  printf 'A1\tSRR1\tP1\tsp1\tfruit\t6\nA2\tA2\tP1\tsp2\tnectar\t6\nA3\tA3\tP1\tsp3\tinsect\t6\n'
  printf 'A4\tA4\tP2\tsp3\tinsect\t6\nA5\tA5\tP1\tsp4\tblood\t6\nA6\tA6\tP2\tsp4\tblood\t6\n'; } > "$W"/samples.tsv
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tfruit\tplant\t200\tyes\tyes\tyes\nA2\tP1\tsp2\tnectar\tplant\t100\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tinsect\t150\tyes\tyes\tyes\nA4\tP2\tsp3\tinsect\tinsect\t50\tyes\tyes\tno\n'
  printf 'A5\tP1\tsp4\tblood\tblood\t21\tyes\tyes\tyes\nA6\tP2\tsp4\tblood\tblood\t10\tyes\tno\tno\n'; } > "$W"/by_animal.tsv
# Assembly Mb: 400 300 250 120 30 25
for x in A1:400 A2:300 A3:250 A4:120 A5:30 A6:25; do s=${x%%:*}; mb=${x#*:}; mkdir -p "$W"/samples/$s
  printf 'run\ttotal_bp\tcontigs\n%s\t%s000000\t1\n' $s $mb > "$W"/samples/$s/summary.tsv; done

# ---- 1. S18i / S18j -------------------------------------------------------------------------------------------------
$PY -I $P/methods_16.py sizes "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples '{"n_perm":999,"seed":1}' "$W"/o1 > "$W"/o1.log
D="$W"/o1/contig_size_by_diet.tsv; T="$W"/o1/contig_size_tests.tsv
$PY -I - "$W"/expected.tsv <<'EOF'
import math, sys
def sf(x, k):
    a, x2 = k / 2, x / 2; t = 1.0 / a; s = t
    for n in range(1, 400):
        t *= x2 / (a + n); s += t
        if t < 1e-15: break
    return max(0.0, 1 - math.exp(-x2 + a * math.log(x2) - math.lgamma(a)) * s)
def kw(groups):
    v = sorted((x, g) for g, xs in enumerate(groups) for x in xs); n = len(v); rk = {}; i = 0; tie = 0
    while i < n:
        j = i
        while j + 1 < n and v[j + 1][0] == v[i][0]: j += 1
        for k in range(i, j + 1): rk[k] = (i + j) / 2 + 1
        tie += (j - i + 1) ** 3 - (j - i + 1); i = j + 1
    rs = [0.0] * len(groups)
    for k, (x, g) in enumerate(v): rs[g] += rk[k]
    h = (12 / (n * (n + 1)) * sum(rs[g] ** 2 / len(groups[g]) for g in range(len(groups))) - 3 * (n + 1)) / (1 - tie / (n ** 3 - n))
    return h, sf(h, len(groups) - 1)
scr = {"A1": 200, "A2": 100, "A3": 150, "A4": 50, "A5": 21, "A6": 10}
asm = {"A1": 400, "A2": 300, "A3": 250, "A4": 120, "A5": 30, "A6": 25}
diet = {"A1": "p", "A2": "p", "A3": "i", "A4": "i", "A5": "b", "A6": "b"}
sets = {"all": list(scr), "set_b_20mb": ["A1", "A2", "A3", "A4", "A5"], "two_studies": ["A1", "A2", "A3", "A5"]}
with open(sys.argv[1], "w") as h:
    for s, mem in sets.items():
        for m, val in (("screened_contigs_mb", scr), ("assembly_mb", asm)):
            g = [[val[a] for a in mem if diet[a] == d] for d in "pib" if any(diet[a] == d for a in mem)]
            H, p = kw(g)
            h.write(f"{s}\t{m}\t{H:.4g}\t{p:.4g}\n")
EOF
exp() { awk -F'\t' -v s="$1" -v m="$2" -v c="$3" '$1==s && $2==m {print $c}' "$W"/expected.tsv; }
OUT=screened_contigs_mb_median ok "S18i: plant (fruit + nectar) screened median 150 = (200 + 100) / 2, assembly 350" '[ "$(row $D animal_set=all diet=plant)" = 150 ] && [ "$(OUT=assembly_mb_median row $D animal_set=all diet=plant)" = 350 ]'
OUT=animals ok "S18i: all diets row 6 animals; set_b_20mb leaves A6 out (blood 1)" '[ "$(row "$D" animal_set=all "diet=all diets")" = 6 ] && [ "$(row $D animal_set=set_b_20mb diet=blood)" = 1 ]'
OUT=screened_share_of_assembly_pct_median ok "S18i: blood screened share median 55 % (A5 21/30 = 70, A6 10/25 = 40)" '[ "$(row $D animal_set=all diet=blood)" = 55 ]'
OUT=H ok "S18j: H = the second implementation for both measures in all sets" '[ "$(row $T animal_set=all measure=screened_contigs_mb)" = "$(exp all screened_contigs_mb 3)" ] && [ "$(row $T animal_set=all measure=assembly_mb)" = "$(exp all assembly_mb 3)" ] && [ "$(row $T animal_set=two_studies measure=assembly_mb)" = "$(exp two_studies assembly_mb 3)" ]'
OUT=p_asymptotic ok "S18j: asymptotic p = the second implementation ($(exp set_b_20mb screened_contigs_mb 4))" '[ "$(row $T animal_set=set_b_20mb measure=screened_contigs_mb)" = "$(exp set_b_20mb screened_contigs_mb 4)" ]'
ok "S18j: 6 rows; q_bh = BH over the 2 measures of a set, q_bh_all_sets over 6" "$PY -I - '$T' <<'EOF'
import csv, sys
r = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
def bh(ps):
    o = sorted(range(len(ps)), key=lambda i: ps[i]); q = [0] * len(ps); m = 1.0
    for k in range(len(ps), 0, -1):
        i = o[k - 1]; m = min(m, ps[i] * len(ps) / k); q[i] = m
    return q
okk = len(r) == 6
qa = bh([float(x['p_asymptotic']) for x in r])
okk &= all(abs(float(x['q_bh_all_sets']) - q) <= 1e-3 * q for x, q in zip(r, qa))
for s in ('all', 'set_b_20mb', 'two_studies'):
    rr = [x for x in r if x['animal_set'] == s]
    okk &= all(abs(float(x['q_bh']) - q) <= 1e-3 * q for x, q in zip(rr, bh([float(x['p_asymptotic']) for x in rr])))
sys.exit(0 if okk else 1)
EOF"
OUT=assembly_mb ok "S18i companion: per-animal assembly Mb from summary.tsv total_bp (A4 120)" '[ "$(row $W/o1/contig_size_by_animal.tsv sample=A4)" = 120.000 ]'

# ---- 2. S18h --------------------------------------------------------------------------------------------------------
mkdir -p "$W"/post/x "$W"/post/y
{ printf 'presence_rule\tanimal_set\tlevel\tname\tdiets\tp_permutation\tbh_family\n'
  printf '0.05pct\tall\ttaxon\tT1\tplant;insect\t0.01\ttaxa\n0.05pct\tall\ttaxon\tT2\tplant;insect;blood\t0.2\ttaxa\n'
  printf '0.05pct\tall\ttaxon\tT3\tplant\tNA\ttaxa\n0.05pct\tall\tlist\tL1\tplant;insect;blood\t0.03\tlists\n'
  printf '0.05pct\tsub\ttaxon\tT1\tplant;insect\t0.5\ttaxa\n0.1pct\tall\ttaxon\tT1\tplant;insect\t0.02\ttaxa\n'; } > "$W"/post/x/tests.tsv
{ printf 'category\tdiet\tp_fisher\n'; printf 'human\tplant\t0.1\nhuman\tinsect\t0.2\nanimal\tplant\tNA\n'; } > "$W"/post/y/fisher.tsv
{ printf '# comment line\n'
  printf 'table\tsource\ttest\tmeasure\tmeasure_columns\tset_column\tfamily_columns\tp_column\tdiets_column\tdiets_fixed\tfilter\tcorrection\tnote\n'
  printf 'SX\tx/tests.tsv\tperm\tcarriers\tlevel,name\tanimal_set\tpresence_rule,animal_set,bh_family\tp_permutation\tdiets\t\tpresence_rule=0.05pct\tBH\t\n'
  printf 'SY\ty/fisher.tsv\tfisher\tcarriers\tcategory,diet\t\t\tp_fisher\tdiet\t\t\tBH all rows\t\n'; } > "$W"/tests.tsv
$PY -I $P/methods_16.py tests "$W"/tests.tsv "$W"/post "$W"/s18h.tsv > "$W"/s18h.log
H="$W"/s18h.tsv
OUT=tests ok "S18h: SX all = 3 tests (T3 NA is not a test; the 0.1 % row filtered out), 1 not tested" '[ "$(row $H table=SX animal_set=all)" = 3 ] && [ "$(OUT=rows_not_tested row $H table=SX animal_set=all)" = 1 ]'
OUT=correction_families ok "S18h: SX all has 2 BH families (taxa 2, lists 1)" '[ "$(row $H table=SX animal_set=all)" = 2 ] && [ "$(OUT=tests_per_family row $H table=SX animal_set=all)" = "1;2" ]'
OUT=diets ok "S18h: diets named from the diets column in diet order" '[ "$(row $H table=SX animal_set=all)" = "3: plant, insect, blood" ]'
OUT=tests ok "S18h: a table without a set column is one set (SY: 2 tests, 1 family)" '[ "$(row "$H" table=SY "animal_set=all (one animal set)")" = 2 ] && [ "$(OUT=correction_families row "$H" table=SY "animal_set=all (one animal set)")" = 1 ]'
OUT=tests ok "S18h: SX sub set 1 test" '[ "$(row $H table=SX animal_set=sub)" = 1 ]'
sed 's/\tp_permutation\tdiets\t/\tp_missing\tdiets\t/' "$W"/tests.tsv > "$W"/tests_bad.tsv
ok "S18h: stops when a named column is not in the table" '! $PY -I $P/methods_16.py tests "$W"/tests_bad.tsv "$W"/post "$W"/bad.tsv > "$W"/bad.log 2>&1 && grep -q "has no column" "$W"/bad.log'
ok "S18h: the repository config names only columns of the tables it reads (header check)" "head -20 config/csc/post/statistical_tests_16.tsv | grep -q '^table	source	test	measure	measure_columns	set_column	family_columns	p_column	diets_column	diets_fixed	filter	correction	note$'"

# ---- 3. Figure 3 ----------------------------------------------------------------------------------------------------
PLOT_PY=${PLOT_PY:-$(command -v treeplot_python || echo python3)}
if "$PLOT_PY" -c 'import matplotlib' 2>/dev/null; then
  F="$W"/fig; mkdir -p "$F"/trees
  printf '((bat1:0.01,bat2:0.02)95:0.05,(refE:0.03,(refP1:0.1,refP2:0.12)80:0.2)70:0.04);\n' > "$F"/trees/pp__amsH.contree
  printf 'Best-fit model according to BIC: LG+G4\n' > "$F"/trees/pp__amsH.iqtree
  { printf 'panel\tmarker\ttree_key\tbat_sequences\treference_sequences\ttree_built\n'
    printf 'plant_pathogen\tamsH\tpp__amsH\t2\t3\tyes\nplant_pathogen\tamsA\tpp__amsA\t0\t3\tno\n'; } > "$F"/markers.tsv
  { printf 'tree_key\tlabel\tsample\tbin\tgtdb_name\n'; printf 'pp__amsH\tbat1\tA1\tbin.1\tErwinia aphidicola\npp__amsH\tbat2\tA3\tbin.2\tNA\n'; } > "$F"/bat.tsv
  { printf 'tree_key\tlabel\torganism\taccession\n'
    printf 'pp__amsH\trefE\tErwinia aphidicola\tGCF_054780415.1\npp__amsH\trefP1\tPantoea agglomerans\tGCF_1\npp__amsH\trefP2\tPantoea stewartii\tGCF_2\n'; } > "$F"/refs.tsv
  { printf 'animal_set\ttier\tpanel\tmarker_set\tdiet\tanimals\tanimals_with_marker_pct\n'
    printf 'all\tprimary\tplant_pathogen\tall\tplant\t2\t50.0\nall\tprimary\tplant_pathogen\tall\tinsect\t2\t0.0\nall\tsens60\tplant_pathogen\tall\tplant\t2\t99\n'; } > "$F"/s16a.tsv
  { printf 'animal_set\ttier\tpanel\tmarker_set\tmeasure\tq_bh\n'; printf 'all\tprimary\tplant_pathogen\tall\tmarkers\t0.04\nall\tprimary\tplant_pathogen\tall\tgenes_per_mb\t0.5\n'; } > "$F"/s16b.tsv
  { printf 'animal_set\tdiet\tanimals\tanimals_with_plant_pathogen_bins\tpct\n'; printf 'bins all\tplant\t2\t1\t50\nbins all\tinsect\t2\t0\t0\nother\tplant\t9\t9\t100\n'; } > "$F"/pbd.tsv
  { printf 'animal_set\tanimals\tp_permutation_chi_square\tq_bh\n'; printf 'bins all\t4\t0.3\t0.45\nother\t9\t0.01\t0.01\n'; } > "$F"/pbt.tsv
  S=$(printf '{"s16a":"%s","s16b":"%s","plant_bins_by_diet":"%s","plant_bins_diet_test":"%s","bins_set":"bins all","markers":"%s","bat_hits":"%s","reference_copies":"%s","tree_key":"pp__amsH","expect_bat":2,"expect_ref":3,"outgroup_genera":["Pantoea"],"reference_strain":"GCF_054780415.1","software":{"mafft":"7.525","iqtree3":"3.1.4"},"bootstrap":1000,"dpi":100}' \
      "$F"/s16a.tsv "$F"/s16b.tsv "$F"/pbd.tsv "$F"/pbt.tsv "$F"/markers.tsv "$F"/bat.tsv "$F"/refs.tsv)
  "$PLOT_PY" -I $P/figure3_16.py "$S" "$F"/trees "$F"/out > "$F"/run.log 2>&1
  L="$F"/out/figure_3.tsv
  ok "Figure 3: PDF and PNG of the figure and of panel B, and the legend" '[ -s $F/out/figure_3.pdf ] && [ -s $F/out/figure_3.png ] && [ -s $F/out/figure_3b.pdf ] && [ -s $F/out/figure_3_legend.txt ]'
  ok "Figure 3B: 2 bat + 3 reference tips, 1 reference-strain tip, rooted on the Pantoea clade" "grep -q \$'B\tn_bat\t2' $L && grep -q \$'B\tn_ref\t3' $L && grep -q \$'B\treference_strain_tips\t1' $L && grep -q \$'B\trooting\toutgroup' $L"
  ok "Figure 3: legend names MAFFT 7.525, IQ-TREE 3.1.4, the model LG+G4 (BIC) and the lettered tables" "grep -q 'MAFFT 7.525' $F/out/figure_3_legend.txt && grep -q 'IQ-TREE 3.1.4' $F/out/figure_3_legend.txt && grep -q 'LG+G4 (BIC)' $F/out/figure_3_legend.txt && grep -q 'Table S16a' $F/out/figure_3_legend.txt && grep -q 'Table S12n' $F/out/figure_3_legend.txt && grep -q 'Table S17b' $F/out/figure_3_legend.txt"
  ok "Figure 3A: primary tier and the bins_set rows only (plant 50.0 / 50.0, q 0.04 / 0.45)" "grep -q \$'A\tplant markers_pct / bins_pct\t50.0 / 50.0' $L && grep -q \$'A\tq markers / q bins\t0.04 / 0.45' $L"
  # Patch 34 v3: Figure 3 is coloured by diet on purpose (DIET_COL of figure3_16.py, one colour per diet); every other
  # colour of the drawing code is black, white or a grey. Read into variables, no pipe ending in grep -q.
  DIETC=$(grep -E '^DIET_COL = ' $P/figure3_16.py | grep -Eo '#[0-9a-fA-F]{6}' | tr 'A-F' 'a-f' | sort -u | tr '\n' ' ' || true)
  OTHERC=$(grep -Ev '^DIET_COL = ' $P/figure3_16.py | grep -Eo '#[0-9a-fA-F]{6}' | tr 'A-F' 'a-f' \
    | awk '{r=substr($0,2,2); g=substr($0,4,2); b=substr($0,6,2); if(r!=g||g!=b) print}' | sort -u | tr '\n' ' ' || true)
  ok "Figure 3: one colour for each of the five diets (DIET_COL), and only black, white and greys besides" \
    "grep -qE '^DIET_COL = \\{\"plant\": \"#[0-9a-fA-F]{6}\", \"insect\": \"#[0-9a-fA-F]{6}\", \"meat\": \"#[0-9a-fA-F]{6}\", \"fish\": \"#[0-9a-fA-F]{6}\", \"blood\": \"#[0-9a-fA-F]{6}\"\\}' $P/figure3_16.py \
     && [ \"\$(echo \$DIETC | wc -w)\" = 5 ] && [ -z \"\$OTHERC\" ]"
else
  echo "skip Figure 3 checks: no matplotlib for $PLOT_PY (set PLOT_PY to the treeplot_python wrapper)"
fi

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

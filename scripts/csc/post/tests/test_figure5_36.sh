#!/usr/bin/env bash
# Patch 36 (figure5_36.py, rules/p36_figure5.smk) on small built tables, no CSC file read: Figure 5 builds from S5e and
# S5g with the categories of the rule file, every one of the 13 families is drawn once under its heading, S5e and S5g
# are only read, and the step stops when the categories do not cover the families once each. Needs matplotlib
# (PY, default treeplot_python on PATH, else python3).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-$(command -v treeplot_python || command -v python3)}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

# ---- settings: the rule file's categories (P36_CATEGORIES, config not set) and patch 21's diets ---------------------
python3 -I - "$P/rules/p36_figure5.smk" config/config.yaml "$W" <<'EOF'
import ast, json, re, sys
smk, cfg, W = sys.argv[1:4]
src = open(smk).read()
m = re.search(r'^P36_CATEGORIES = config\.get\("figure5_36_categories"\) or (\[.*?^\])$', src, re.S | re.M)
cats = ast.literal_eval(m.group(1))
# the 13 marker families of config/config.yaml contig_function_counts (S5e's family_id values)
text = open(cfg).read()
block = text[text.index("\ncontig_function_counts:"):]
block = block[:re.search(r"\n\S", block[1:]).start() + 1]
fams = re.findall(r"- family_id: (\S+)", block)
diets = [["plant", "Plant-eating", "#009E73"], ["insect", "Insect-eating", "#0072B2"], ["meat", "Meat-eating", "#D55E00"],
         ["fish", "Fish-eating", "#332288"], ["blood", "Blood-feeding", "#AA4499"]]
st = {"diets": diets, "numbers": {"S5e": "S5e", "S5g": "S5g"}, "categories": cats}
json.dump(st, open(f"{W}/settings.json", "w"), separators=(",", ":"))
open(f"{W}/config_families.txt", "w").write("\n".join(fams) + "\n")
open(f"{W}/category_families.txt", "w").write("\n".join(f for _, fs in cats for f, _ in fs) + "\n")
open(f"{W}/headings.txt", "w").write("\n".join(h for h, _ in cats) + "\n")
# S5e in config order (as function_substrate_by_diet.py writes it), 11 animals in four diets (no fish)
A = [("A1", "plant"), ("A2", "plant"), ("A3", "insect"), ("A4", "insect"), ("A5", "insect"), ("A6", "meat"),
     ("A7", "blood"), ("A8", "blood"), ("A9", "blood"), ("A10", "plant"), ("A11", "insect")]
with open(f"{W}/s5e.tsv", "w") as h:
    h.write("sample\tstudy\tdiet\tfamily_id\tgenes_per_mb\n")
    for j, f in enumerate(fams):
        for i, (s, d) in enumerate(A):
            h.write(f"{s}\tP1\t{d}\t{f}\t{(i * 7 + j * 3) % 11 / 4:.4f}\n")
with open(f"{W}/s5g.tsv", "w") as h:
    h.write("family_id\tscope\tn_animals\tn_diets\tH\tp\tq_BH\n")
    for j, f in enumerate(fams):
        h.write(f"{f}\tall_animals\t11\t4\t2.1\t0.3\t{0.01 * (j + 1):.4g}\n")
        h.write(f"{f}\tset_b_20mb\t9\t4\t2.1\t0.3\t0.9\n")
EOF
S=$(cat "$W"/settings.json)
ok "rule file: 4 categories in the order plant polymers, insect substrates, host, fermentation" \
  '[ "$(paste -sd"|" "$W"/headings.txt)" = "Plant polymers|Insect substrates|Substrates from the host|Fermentation products" ]'
ok "rule file: the categories hold the 13 families of config.yaml contig_function_counts, each once" \
  '[ $(wc -l < "$W"/config_families.txt) = 13 ] && [ "$(sort "$W"/config_families.txt)" = "$(sort "$W"/category_families.txt)" ] && [ -z "$(sort "$W"/category_families.txt | uniq -d)" ]'
ok "rule file: families in the Methods order" \
  '[ "$(paste -sd" " "$W"/category_families.txt)" = "starch cellulose hemicellulose pectin chitin uric_acid urease bile_salt_hydrolase host_glycan_mucin butyrate_terminal propionate_propanediol propionate_succinate sulfate_reduction" ]'

# ---- the figure -------------------------------------------------------------------------------------------------------
md5() { md5sum "$W"/s5e.tsv "$W"/s5g.tsv | cut -d" " -f1 | paste -sd" "; }
before=$(md5)
$PY -I $P/figure5_36.py "$W"/s5e.tsv "$W"/s5g.tsv "$S" "$W"/f > "$W"/f5.log 2>&1 || cat "$W"/f5.log
C="$W"/f/figure_5_check.tsv
L="$W"/f/figure_5_legend.txt
ok "Figure 5 builds: PNG, PDF, legend and check table written" '[ -s "$W"/f/figure_5.png ] && [ -s "$W"/f/figure_5.pdf ] && [ -s "$L" ] && [ -s "$C" ]'
ok "Figure 5: every check agrees (no NO row)" '! grep -q "	NO$" "$C"'
ok "Figure 5: 13 'family drawn once' rows, each 1 of 1" '[ $(grep -c "^family drawn once: .*	1	1	yes$" "$C") = 13 ]'
ok "Figure 5: each of the 13 families drawn once (by name, from config.yaml)" \
  'for f in $(cat "$W"/config_families.txt); do [ $(grep -c "^family drawn once: $f	1	1	yes$" "$C") = 1 ] || exit 1; done'
ok "Figure 5: panels drawn = families of S5e (13)" 'grep -q "^panels drawn = families of S5e	13	13	yes$" "$C"'
ok "Figure 5: a heading axis per category" '[ $(grep -c "^overlapping tick labels in heading " "$C") = 4 ]'
ok "Figure 5: S5e and S5g only read" '[ "$(md5)" = "$before" ]'
ok "Figure 5 legend: patch 21's text kept (13 families, S5e to S5g, n per diet, fish left out with no animals)" \
  'grep -q "Marker genes of the 13 substrate families per Mb of screened contigs in the five diets" "$L" && grep -q "Supplementary Tables S5e to S5g" "$L" && grep -q "the diets hold 3 plant-eating, 4 insect-eating, 1 meat-eating, 3 blood-feeding animals (11)" "$L"'
ok "Figure 5 legend: the four headings with their families in order" \
  'grep -qF "The panels are grouped in four categories. Plant polymers: starch, cellulose, hemicellulose, pectin. Insect substrates: chitin, uric acid. Substrates from the host: urease, bile salt hydrolase, degradation of host glycans and mucin. Fermentation products: butyrate formation, propionate formation (propanediol route), propionate formation (succinate route), sulfate reduction." "$L"'

# ---- the step stops when the categories do not cover the families once each ------------------------------------------
bad() { python3 -I -c "import json,sys; s=json.load(open(sys.argv[1])); exec(sys.argv[2]); print(json.dumps(s))" "$W"/settings.json "$1"; }
stops() { ! $PY -I $P/figure5_36.py "$W"/s5e.tsv "$W"/s5g.tsv "$(bad "$1")" "$W"/x > "$W"/x.log 2>&1 && grep -q "categories do not cover" "$W"/x.log; }
ok "stops: a family in no category (sulfate_reduction dropped)" 'stops "s[\"categories\"][3][1].pop()"'
ok "stops: a family in two categories (chitin also under plant polymers)" 'stops "s[\"categories\"][0][1].append([\"chitin\", \"Chitin\"])"'
ok "stops: a category family not in S5e" 'stops "s[\"categories\"][1][1].append([\"lignin\", \"Lignin\"])"'

# ---- the rule: only Figure 5 of patch 36; patch 21's script and Figure 5 rule untouched --------------------------------
ok "rule: reads S5e and S5g from the paths of post_figure5_21" \
  'grep -q "s5e=f\"{P21_TG}/substrate_by_animal.tsv\"" $P/rules/p36_figure5.smk && grep -q "s5g=f\"{P21_TG}/substrate_diet_test.tsv\"" $P/rules/p36_figure5.smk'
ok "rule: one rule, writing figures_36/figure_5.* only" '[ $(grep -c "^rule " $P/rules/p36_figure5.smk) = 1 ] && grep -q "P36 = f\"{O}/figures_36\"" $P/rules/p36_figure5.smk'
ok "manuscript folder: Figure 5 and its legend from figures_36, Figure 4 still from figures_21" \
  'grep -q "cp_one \$F36/figure_5.\$e \$M/figures/Figure_5.\$e" $P/make_manuscript_folder.sh && grep -q "cp_one \$F36/figure_5_legend.txt \$M/captions/Figure_5_legend.txt" $P/make_manuscript_folder.sh && grep -q "cp_one \$F21/figure_4.\$e" $P/make_manuscript_folder.sh && ! grep -q "for n in 4 5" $P/make_manuscript_folder.sh'

[ $fail = 0 ] && echo "all patch 36 checks passed" || { echo "SOME CHECKS FAILED"; exit 1; }

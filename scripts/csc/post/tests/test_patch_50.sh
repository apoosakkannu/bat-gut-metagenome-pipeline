#!/usr/bin/env bash
# Patch 50 (Anbu, 18 December), no CSC file read:
#   (1) Supplementary Figure S1 panel C (figure_s1_21.py) counts Table 1's analysis-set columns, the bacterial high- and
#       medium-quality bins: 270 animals whose bacterial bins add up to 2,231 while S1 bins_analysis_set (archaeal bins
#       included) adds up to 2,243. The panel's total must be 2,231 and the step stops when it is not Table 1's hand count.
#   (2) S14ag and S14ah: the column animal_pathogen_call_S12bh is veterinary_pathogen_call_S12bh in the manuscript
#       folder (wording_44.tsv), and the check reports an animal_pathogen_call column.
# Needs matplotlib, numpy and pandas (PY, default treeplot_python on PATH, else python3).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-$(command -v treeplot_python || command -v python3)}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

# ---- (1) Supplementary Figure S1, panel C -------------------------------------------------------------------------------
$PY -I - "$W" <<'EOF'
import csv, json, random, sys
W = sys.argv[1]; r = random.Random(1)
n = {"Insect": 137, "Blood": 96, "Fruit": 10, "Nectar": 3, "Meat": 11, "Fish": 13}
cols = ["run_accession", "sample_id", "group", "host", "raw_bases_gbp", "host_share", "human_share", "bins_analysis_set",
        "raw_read_pairs", "host_free_pairs", "assembly_size_mb", "n50_bp", "contigs_ge_1500bp", "bins_high_quality",
        "bins_medium_quality", "bins_low_quality", "bacterial_bins_high_quality", "bacterial_bins_medium_quality",
        "bacterial_bins_low_quality", "binned", "country", "sample_type", "species", "host_group"]
rows, k = [], 0
for h, m in n.items():
    for _ in range(m):
        k += 1
        # bacterial high 6 + medium 2 per animal, one more medium for the first 71: 270 x 8 + 71 = 2,231;
        # one archaeal analysis-set bin in each of the first 12: bins_analysis_set adds up to 2,243
        hi, me = 6, 2 + (k <= 71)
        rows.append({"run_accession": f"R{k}", "sample_id": f"S{k}", "group": "sample", "host": h,
                     "raw_bases_gbp": r.uniform(5, 20), "host_share": r.random(), "human_share": r.random() / 10,
                     "bins_analysis_set": hi + me + (k <= 12), "raw_read_pairs": 1e7, "host_free_pairs": 5e6,
                     "assembly_size_mb": 100, "n50_bp": 1000, "contigs_ge_1500bp": 10, "bins_high_quality": hi,
                     "bins_medium_quality": me + (k <= 12), "bins_low_quality": 1, "bacterial_bins_high_quality": hi,
                     "bacterial_bins_medium_quality": me, "bacterial_bins_low_quality": 1, "binned": 0.5,
                     "country": "X", "sample_type": "faeces", "species": "sp", "host_group": h.lower()})
for b in ("Blank2", "Blank3"):
    rows.append({**rows[0], "run_accession": b, "sample_id": f"{b}_shotgun", "group": "control", "host": "control"})
def write(path, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
write(f"{W}/s1.tsv", rows)
# the same S1 with bins_analysis_set = the bacterial high + medium bins: patch 49's panel C drawn from it must be the
# picture patch 50 draws from the real S1
write(f"{W}/s1_bacterial.tsv", [{**x, "bins_analysis_set": x["bacterial_bins_high_quality"]
                                 + x["bacterial_bins_medium_quality"]} for x in rows])
hues = ["#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7", "#e8a33d", "#d6457d"]
old = {"expected_animals": k, "expected_blanks": ["Blank2", "Blank3"], "jitter_seed": 1,
       "hosts": [{"host": h, "label": h, "colour": c} for h, c in zip(n, hues)]}
json.dump(old, open(f"{W}/settings_49.json", "w"))
new = {**old, "analysis_set_columns": ["bacterial_bins_high_quality", "bacterial_bins_medium_quality"],
       "hand_counts": {"animals Plant-eating": 13, "analysis_set_bins": 2231}}
json.dump(new, open(f"{W}/settings.json", "w"))
json.dump({**new, "hand_counts": {"analysis_set_bins": 2232}}, open(f"{W}/settings_bad.json", "w"))
open(f"{W}/no_blank_like.tsv", "w").write("run_accession\n")
EOF
DJ='[["plant","Plant-eating","#009E73"],["insect","Insect-eating","#0072B2"],["meat","Meat-eating","#D55E00"],["fish","Fish-eating","#332288"],["blood","Blood-feeding","#AA4499"]]'
s1() { mkdir -p "$W/$1"; $PY -I $P/figure_s1_21.py "$W/$2" "$W/$3" "$W"/no_blank_like.tsv "$DJ" "$W/$1"/s1.png "$W/$1"/s1.pdf "$W/$1"/s1.txt "$W/$1"/check.tsv > "$W/$1"/log 2>&1; }
cp "$W"/s1.tsv "$W"/s1_before.tsv
ok "fixture: S1 bins_analysis_set adds up to 2,243, the bacterial high + medium bins to 2,231" \
  '[ "$(awk -F"\t" "NR>1 && \$3==\"sample\" {a+=\$8; b+=\$17+\$18} END {print a, b}" "$W"/s1.tsv)" = "2243 2231" ]'
s1 new settings.json s1.tsv || { sed -n '1,20p' "$W"/new/log; ok "S1 step ran" false; }
ok "panel C total is 2,231 and agrees with Table 1's hand count" \
  'grep -qP "^analysed bins in panel C, all animals \(vs Table 1.s hand count analysis_set_bins\)\t2231\t2231\tyes$" "$W"/new/check.tsv && grep -q "panel C bins 2231$" "$W"/new/log'
ok "the other check rows still agree (tick labels, 270 animals over the diets)" '! grep -q "	NO$" "$W"/new/check.tsv && grep -q "^animals over the diets.*	270	270	yes" "$W"/new/check.tsv'
s1 bact settings_49.json s1_bacterial.tsv
ok "panel C draws the bacterial high + medium bins: the same picture as patch 49 drawn from bins_analysis_set = those bins" \
  'cmp -s "$W"/new/s1.png "$W"/bact/s1.png'
s1 old settings_49.json s1.tsv
ok "without analysis_set_columns (patch 49 settings) the panel still reads bins_analysis_set, a different picture, no panel C row" \
  '! cmp -s "$W"/new/s1.png "$W"/old/s1.png && ! grep -q "^analysed bins in panel C" "$W"/old/check.tsv'
ok "caption: no bin count in it, so the same text as before (panel C: analysed bins; patch 51's words aside)" \
  'cmp -s <(sed "s/ (bacterial bins of high and medium quality)//" "$W"/new/s1.txt) "$W"/old/s1.txt && grep -q "(C) Analysed bins per sample" "$W"/new/s1.txt && ! grep -qE "2,?2(31|43)" "$W"/new/s1.txt'
ok "S1 itself is not changed (no new column, bins_analysis_set as it was)" 'cmp -s "$W"/s1.tsv "$W"/s1_before.tsv'
ok "the step stops when the panel total is not Table 1's hand count (2,232)" \
  '! s1 bad settings_bad.json s1.tsv && grep -qP "\t2231\t2232\tNO$" "$W"/bad/check.tsv'
awk -F'\t' 'BEGIN{OFS="\t"} NR==2{$18=""} 1' "$W"/s1.tsv > "$W"/s1_gap.tsv
ok "the step stops on an animal without a bacterial bin count" '! s1 gap settings.json s1_gap.tsv && grep -q "has no value in" "$W"/gap/log'
ok "the CSC settings: Table 1's hand count analysis_set_bins is 2231 and post_xe_table1 counts bacterial high + medium" \
  'grep -q "\"analysis_set_bins\": 2231}" $P/rules/p10e_contigs_only.smk && grep -q "\"analysis_set_columns\": \[\"bacterial_bins_high_quality\", \"bacterial_bins_medium_quality\"\]" $P/rules/p10e_contigs_only.smk'

# ---- (2) S14ag / S14ah: veterinary_pathogen_call_S12bh ------------------------------------------------------------------
S=$P/wording_44.py
hits() { "$PY" -I "$S" check "$@" > "$W/hits.tsv" 2> /dev/null || true; wc -l < "$W/hits.tsv"; }
awk '/^# ---- patch 50/{exit} 1' config/csc/post/wording_44.tsv > "$W/rules_49.tsv"
copy49() { "$PY" -I -c "import sys; sys.path.insert(0, 'scripts/csc/post'); import wording_44 as w; w.copy(sys.argv[1], sys.argv[2], w.read_rules(sys.argv[3]))" "$1" "$2" "$W/rules_49.tsv"; }
KEEP_DIR="$W/k42" bash $P/tests/test_lens_flag_bins_42.sh > "$W/k42.log" 2>&1 || { echo "FAIL test_lens_flag_bins_42 (fixture)"; tail "$W/k42.log"; exit 1; }
mkdir -p "$W/raw" "$W/b49" "$W/out"
for t in "S14ag lens_flagged_bins" "S14ah lens_flag_summary"; do
  set -- $t
  R="$W/raw/Additional_file_14_Table_$1.tsv"; B="$W/b49/Additional_file_14_Table_$1.tsv"; O="$W/out/Additional_file_14_Table_$1.tsv"
  cp "$W/k42/out/$2.tsv" "$R"
  copy49 "$R" "$B"
  ok "$1: with the rules of patch 49 the check reports the header animal_pathogen_call_S12bh" \
    '[ "$(hits "$B")" = 1 ] && [ "$(cut -f3,4 "$W/hits.tsv")" = "(header)	animal_pathogen_call" ]'
  "$PY" -I "$S" copy "$R" "$O"
  ok "$1: after the copy no hit, the column is veterinary_pathogen_call_S12bh, in the same place" \
    '[ "$(hits "$O")" = 0 ] && [ "$(head -1 "$O")" = "$(head -1 "$B" | sed "s/	animal_pathogen_call_S12bh	/	veterinary_pathogen_call_S12bh	/")" ]'
  ok "$1: every body line unchanged" 'cmp -s <(tail -n +2 "$B") <(tail -n +2 "$O")'
done
printf 'species\tanimal_pathogen_call_S12bh\nE. coli\testablished\n' > "$W/raw/Additional_file_12_Table_S12zz.tsv"
ok "the check reports an animal_pathogen_call column in any other numbered table" '[ "$(hits "$W/raw/Additional_file_12_Table_S12zz.tsv")" = 1 ]'
printf 'species\tnote\nE. coli\tan animal pathogen; flagged_animal; animal_diagnostic_hits\n' > "$W/raw/Additional_file_12_Table_S12zy.tsv"
ok "and not animal pathogen, flagged_animal or animal_diagnostic_hits" '[ "$(hits "$W/raw/Additional_file_12_Table_S12zy.tsv")" = 0 ]'
ok "no numbered-table script other than lens_flag_bins_42.py writes an animal_pathogen_call column" \
  '[ "$(grep -rl "animal_pathogen_call" $P/*.py workflow/scripts/*.py | sort | tr "\n" " ")" = "$P/lens_flag_bins_42.py $P/wording_44.py " ]'

[ $fail = 0 ] && echo "all patch 50 checks passed" || { echo "SOME CHECKS FAILED"; exit 1; }

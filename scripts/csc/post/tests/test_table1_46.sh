#!/usr/bin/env bash
# Patch 46 (Table 1 of the read-free S1): no CSC file, no network. Needs a python with pandas and matplotlib for
# table1_fig1_10e.py (TABLE1_PY, default python3); the S1 step is standard library.
#   (a) s1_bacterial_bins_46.py: the bacterial bins of each run by quality from S4 (`bacterial` = yes), after
#       bins_low_quality, with their column descriptions; stops on a second run, an S4 run not in S1, or more
#       bacterial bins than bins
#   (b) Table 1: columns Plant-eating (fruit + nectar), Insect-eating, Meat-eating, Fish-eating, Blood-feeding, All
#       animals; countries without the site; no Sample type row; the bin row from the bacterial columns with a total;
#       every number recomputed from S1 here
#   (c) the caption names the S1 column of every row and passes the wording check; the hand-count check file
#   (d) Figure 1 and the blanks table are unchanged by the Table 1 settings
#   (e) the rule passes the settings, the S4 and the new outputs; the folder copies the caption
#   (f) patch 49: the analysis-set rows count the bacterial high- and medium-quality bins (their sum = those of S4),
#       rows per animal, the new caption, the row-to-S1-column file and its notes in the S1 column descriptions
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
TPY=${TABLE1_PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
B=$P/s1_bacterial_bins_46.py
T=$P/table1_fig1_10e.py
SMK=$P/rules/p10e_contigs_only.smk
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

# ---- a small read-free S1 and S4 ------------------------------------------------------------------------------------------
"$PY" - "$W" <<'PYEOF'
import random, sys
w = sys.argv[1]
random.seed(3)
groups = {"fruit": 8, "nectar": 5, "insect": 20, "meat": 3, "fish": 2, "blood": 4}
places = ["China: Heilongjiang", "China: Yunnan", "Finland: Seurasaari", "Finland", "Brazil: Sao Paulo", "Kenya",
          "China (Guangdong, from lat_lon)"]  # patch 46b: a bracket, no colon
cols = ["run_accession", "study", "sample_id", "group", "host", "host_group", "species", "country", "sample_type",
        "raw_read_pairs", "raw_bases_gbp", "host_share", "human_share", "host_free_pairs", "assembly_size_mb", "n50_bp",
        "contigs_ge_1500bp", "bins_high_quality", "bins_medium_quality", "bins_low_quality", "bins_analysis_set", "binned"]
s1, s4, n = [], [], 0
for g, k in groups.items():
    for i in range(k):
        n += 1
        run = f"R{n:03d}"
        hq, mq, lq = random.randint(0, 9), random.randint(0, 3), random.randint(0, 2)
        s1.append([run, "PRJ1", f"S{n}", "sample", g.capitalize(), g, "bat", places[n % len(places)], "not recorded",
                   1000, round(random.uniform(1, 9), 3), round(random.random(), 4), 0.001, 400, 50.5, 900 + n, 30 + n,
                   hq, mq, lq, hq + mq, "yes"])
        for q, m in (("high", hq), ("medium", mq), ("low", lq)):
            for j in range(m):
                # the first high-quality bin of every fifth run is archaeal (bacterial = no)
                bac = "no" if (q == "high" and j == 0 and n % 5 == 0) else "yes"
                s4.append([f"{run}__bin.{q}{j}", run, q, bac])
with open(f"{w}/S1.tsv", "w") as h:
    h.write("\t".join(cols) + "\n")
    for r in s1:
        h.write("\t".join(map(str, r)) + "\n")
with open(f"{w}/S1.columns.tsv", "w") as h:
    h.write("column\tdescription\tsource\n")
    for c in cols:
        h.write(f"{c}\tAbout {c}.\tsample sheet\n")
with open(f"{w}/S4.tsv", "w") as h:
    h.write("bin_id\trun_accession\tquality\tbacterial\n")
    for r in s4:
        h.write("\t".join(r) + "\n")
PYEOF
cp "$W/S1.tsv" "$W/S1.orig.tsv"; cp "$W/S1.columns.tsv" "$W/S1.columns.orig.tsv"

# ---- (a) the S1 step ------------------------------------------------------------------------------------------------------------
ok "the bacterial bin step runs" '"$PY" -I $B "$W/S4.tsv" "$W/S1.tsv" "$W/S1.columns.tsv" > "$W/a.log" 2>&1'
ok "the three columns follow bins_low_quality" 'head -1 "$W/S1.tsv" | tr "\t" "\n" | grep -A3 -x bins_low_quality | tail -3 | tr "\n" " " | grep -qx "bacterial_bins_high_quality bacterial_bins_medium_quality bacterial_bins_low_quality "'
ok "every other column is as before" '[ "$(cut -f1-20,24- "$W/S1.tsv" | md5sum)" = "$(md5sum < "$W/S1.orig.tsv")" ]'
ok "each run's counts are its S4 rows with bacterial = yes, by quality" '"$PY" - "$W" <<"PYEOF"
import csv, sys
from collections import Counter
w = sys.argv[1]
s4 = list(csv.DictReader(open(f"{w}/S4.tsv"), delimiter="\t"))
n = Counter((b["run_accession"], b["quality"]) for b in s4 if b["bacterial"] == "yes")
for r in csv.DictReader(open(f"{w}/S1.tsv"), delimiter="\t"):
    for q in ("high", "medium", "low"):
        assert int(r[f"bacterial_bins_{q}_quality"]) == n[(r["run_accession"], q)], (r["run_accession"], q)
PYEOF'
ok "fewer high-quality bacterial bins than bins (the archaeal ones), the same elsewhere" '"$PY" - "$W/S1.tsv" <<"PYEOF"
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
t = lambda c: sum(int(r[c]) for r in rows)
assert t("bacterial_bins_high_quality") < t("bins_high_quality")
assert t("bacterial_bins_medium_quality") == t("bins_medium_quality") and t("bacterial_bins_low_quality") == t("bins_low_quality")
PYEOF'
ok "the column descriptions follow bins_low_quality's and name Table S4" '[ "$(grep -A3 "^bins_low_quality" "$W/S1.columns.tsv" | tail -3 | cut -f1 | tr "\n" " ")" = "bacterial_bins_high_quality bacterial_bins_medium_quality bacterial_bins_low_quality " ] && grep -q "^bacterial_bins_high_quality	.*Table S4 of this run with bacterial = yes and quality = high" "$W/S1.columns.tsv"'
ok "a second run stops" '! "$PY" -I $B "$W/S4.tsv" "$W/S1.tsv" "$W/S1.columns.tsv" > /dev/null 2>&1'
cp "$W/S1.orig.tsv" "$W/x.tsv"; cp "$W/S1.columns.orig.tsv" "$W/x.columns.tsv"; { cat "$W/S4.tsv"; printf 'Z__bin.1\tZ\thigh\tyes\n'; } > "$W/S4z.tsv"
ok "an S4 run that is not in S1 stops" '! "$PY" -I $B "$W/S4z.tsv" "$W/x.tsv" "$W/x.columns.tsv" > "$W/z.log" 2>&1 && grep -q "not in S1" "$W/z.log"'
{ cat "$W/S4.tsv"; for i in 1 2 3 4 5 6 7 8 9 10; do printf 'R001__extra%s\tR001\tlow\tyes\n' $i; done; } > "$W/S4o.tsv"
ok "more bacterial bins than bins stops" '! "$PY" -I $B "$W/S4o.tsv" "$W/x.tsv" "$W/x.columns.tsv" > "$W/o.log" 2>&1 && grep -q "more bacterial bins than bins" "$W/o.log"'

# ---- (b) Table 1 ------------------------------------------------------------------------------------------------------------------
# the settings as post_xe_table1 writes them, read from the rule file
"$PY" - "$SMK" "$W" <<'PYEOF'
import ast, json, re, sys
src = open(sys.argv[1]).read()
w = sys.argv[2]
cols = ast.literal_eval(re.search(r"P46_TABLE1_COLUMNS = (\[.*?\])\n", src, re.S).group(1))
hand = ast.literal_eval(re.search(r"P46_TABLE1_HAND = (\{.*?\})\n", src, re.S).group(1))
hosts = [{"host": g.capitalize(), "label": g.capitalize(), "colour": c} for g, c in
         zip(["insect", "blood", "fruit", "nectar", "meat", "fish"], ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#8c564b", "#17becf"])]
base = {"expected_animals": 42, "expected_blanks": [], "jitter_seed": 1, "hosts": hosts, "caption_source": "x"}
new = dict(base, table_columns=cols, country_only=True, sample_type_row=False,
           bin_columns=["bacterial_bins_high_quality", "bacterial_bins_medium_quality", "bacterial_bins_low_quality"],
           table_caption=f"{w}/new/table1_caption.txt", table_checks=f"{w}/new/table1_checks.tsv", hand_counts=hand)
# patch 49: the settings post_xe_table1 adds, the caption text read from the rule file as well
cap = ast.literal_eval(re.search(r"P49_TABLE1_CAPTION = (\(.*?\))\n", src, re.S).group(1))
new.update(analysis_set_columns=["bacterial_bins_high_quality", "bacterial_bins_medium_quality"], row_unit="animal",
           table_caption_text=cap, table_s1_columns=f"{w}/new/table1_s1_columns.tsv")
json.dump(base, open(f"{w}/old.json", "w")); json.dump(new, open(f"{w}/new.json", "w"))
PYEOF
printf 'run_accession\n' > "$W/nobl.tsv"
mkdir -p "$W/old" "$W/new"
run_t1() { "$TPY" -I $T "$(cat "$W/$1.json")" "$W/S1.tsv" "$W/nobl.tsv" "$W/$1/table1.tsv" "$W/$1/blanks.tsv" "$W/$1/f.png" "$W/$1/f.pdf" "$W/$1/cap.txt" > "$W/$1/log" 2>&1; }
ok "Table 1 builds with the patch 46 settings" 'run_t1 new || { tail -5 "$W/new/log"; false; }'
ok "Table 1 builds without them, as before" 'run_t1 old || { tail -5 "$W/old/log"; false; }'
ok "the columns: Plant-eating, Insect-eating, Meat-eating, Fish-eating, Blood-feeding, All animals" '[ "$(head -1 "$W/new/table1.tsv")" = "$(printf "characteristic\tPlant-eating\tInsect-eating\tMeat-eating\tFish-eating\tBlood-feeding\tAll animals")" ]'
row() { awk -F'\t' -v k="$2" '$1==k' "$W/$1/table1.tsv"; }
ok "Plant-eating holds the fruit and nectar animals (8 + 5)" '[ "$(row new Animals | cut -f2-)" = "$(printf "13\t20\t3\t2\t4\t42")" ]'
ok "no Sample type row" '! row new "Sample type" | grep -q . && row old "Sample type" | grep -q .'
ok "countries without the site, animals per country" '[ "$(row new "Countries (animals)" | cut -f7)" = "China 18, Finland 12, Brazil 6, Kenya 6" ]'
ok "46b: the bracketed entry counts as China, not as a country of its own" '! row new "Countries (animals)" | grep -q "Guangdong"'
ok "the bin row sums the bacterial columns, with the total" '"$PY" - "$W" <<"PYEOF"
import csv, sys
w = sys.argv[1]
s1 = [r for r in csv.DictReader(open(f"{w}/S1.tsv"), delimiter="\t") if r["group"] == "sample"]
cols = {"Plant-eating": {"fruit", "nectar"}, "Insect-eating": {"insect"}, "Meat-eating": {"meat"}, "Fish-eating": {"fish"},
        "Blood-feeding": {"blood"}, "All animals": None}
t = {r["characteristic"]: r for r in csv.DictReader(open(f"{w}/new/table1.tsv"), delimiter="\t")}
row = t["Bacterial bins high / medium / low quality (total)"]
for lab, gs in cols.items():
    d = [r for r in s1 if gs is None or r["host_group"] in gs]
    v = [sum(int(r[f"bacterial_bins_{q}_quality"]) for r in d) for q in ("high", "medium", "low")]
    want = " / ".join(f"{x:,}" for x in v) + f" ({sum(v):,})"
    assert row[lab] == want, (lab, row[lab], want)
PYEOF'
ok "every other row of the All animals column is as before (49: per sample -> per animal)" '[ "$(grep -v "^Countries\|^Sample type\|^Bins high\|^Bacterial bins\|nalysis-set" "$W/new/table1.tsv" | cut -f1,7)" = "$(grep -v "^Countries\|^Sample type\|^Bins high\|^Bacterial bins\|nalysis-set" "$W/old/table1.tsv" | awk -F"\t" "{print \$1\"\t\"\$NF}" | sed "s/^Samples\t/Animals\t/; s/^Raw yield per sample/Raw yield per animal/")" ]'

# ---- (c) caption and hand counts --------------------------------------------------------------------------------------------------
ok "49: the caption is the given text with the number of animals, and names no S1 column" '[ "$(cat "$W/new/table1_caption.txt")" = "Table 1. Animals, sequencing, assembly and bacterial bins by diet group. One column per diet group of the 42 animals, then all animals; plant-eating combines the fruit-eating and nectar-feeding bats. Bacterial bins are counted by CheckM2 quality, and the analysis set holds the bins of high and medium quality. Source: Supplementary Tables S1 and S4." ] && ! grep -q "_quality\|bins_analysis_set\|raw_bases" "$W/new/table1_caption.txt"'
ok "without the caption text the patch 46 caption (S1 columns, countries) is written as before" 'mkdir -p "$W/c46" && "$PY" -c "import json,sys; s=json.load(open(sys.argv[1])); s.pop(\"table_caption_text\"); s[\"table_caption\"]=sys.argv[3]; json.dump(s,open(sys.argv[2],\"w\"))" "$W/new.json" "$W/c46.json" "$W/c46/table1_caption.txt" && run_t1 c46 && grep -q "Plant-eating combines the fruit and nectar groups" "$W/c46/table1_caption.txt" && grep -q "Countries (animals): country, the text before the first colon or opening bracket" "$W/c46/table1_caption.txt" && grep -q "The countries (4) are taken from the S1 country column" "$W/c46/table1_caption.txt"'
ok "the caption passes the wording check" 'mkdir -p "$W/cw"; cp "$W/new/table1_caption.txt" "$W/cw/Table_1_caption.txt"; "$PY" -I $P/wording_44.py check "$W/cw" > /dev/null 2>&1'
ok "the hand counts are compared, and a disagreement does not stop the step" '[ "$(grep -v "as before" "$W/new/table1_checks.tsv" | cut -f1 | tail -n +2 | sort | tr "\n" " ")" = "analysis_set_bins animals Plant-eating bacterial_bins columns countries " ] && grep -qP "^columns\t.*\tyes$" "$W/new/table1_checks.tsv" && grep -qP "^animals Plant-eating\t13\t13\tyes$" "$W/new/table1_checks.tsv" && grep -qP "^countries\t13\t4\tNO$" "$W/new/table1_checks.tsv"'
ok "46b: the checks count the countries as the table row does" '[ "$(row new "Countries (animals)" | cut -f7 | tr "," "\n" | grep -c .)" = "$(awk -F"\t" "\$1==\"countries\"{print \$3}" "$W/new/table1_checks.tsv")" ]'
ok "the Table 1 title in the caption tables is reworded" 'printf "file\tlabel\ttitle\nTable_1.tsv\tTable 1\tSamples, sequencing, bacterial load, assembly and bins per host group\n" > "$W/cw/captions_x.tsv.src"; "$PY" -I $P/wording_44.py copy "$W/cw/captions_x.tsv.src" "$W/cw/captions_x.tsv"; grep -q "Animals, sequencing, assembly and bacterial bins by diet group" "$W/cw/captions_x.tsv"'

# ---- (d) the figure and the blanks table are unchanged ---------------------------------------------------------------------------
ok "Figure 1 (png), its caption and the blanks table are the same with and without the Table 1 settings" 'cmp -s "$W/old/f.png" "$W/new/f.png" && cmp -s "$W/old/cap.txt" "$W/new/cap.txt" && cmp -s "$W/old/blanks.tsv" "$W/new/blanks.tsv"'
ok "with \"-\" for the table (as figure_s1_21.py runs it) neither the caption nor the checks are written" 'mkdir -p "$W/dash" && rm -f "$W/new/table1_caption.txt" "$W/new/table1_checks.tsv" && "$TPY" -I $T "$(cat "$W/new.json")" "$W/S1.tsv" "$W/nobl.tsv" - - "$W/dash/f.png" "$W/dash/f.pdf" "$W/dash/cap.txt" > "$W/dash/log" 2>&1 && [ ! -e "$W/new/table1_caption.txt" ] && [ ! -e "$W/new/table1_checks.tsv" ] && cmp -s "$W/old/f.png" "$W/dash/f.png"'
ok "a host group no column lists stops the step" '"$PY" -c "import json,sys; s=json.load(open(sys.argv[1])); s[\"table_columns\"]=s[\"table_columns\"][:-1]; json.dump(s,open(sys.argv[2],\"w\"))" "$W/new.json" "$W/bad.json" && mkdir -p "$W/bad" && ! run_t1 bad && grep -q "Table 1 columns list host groups" "$W/bad/log"'

# ---- (e) the rule and the folder ---------------------------------------------------------------------------------------------------
ok "post_xe_s1 reads the paper's S4 and runs the step after the study step" 'grep -q "s4=f\"{XBF}/paper/work/S4_bins.tsv\"" $SMK && grep -q "python -I {input.bins_script} {input.s4} {output.s1} {output.columns}" $SMK'
ok "post_xe_table1 writes the caption and the checks and passes the settings" 'grep -q "table_caption=f\"{XEW}/table1_caption.txt\"" $SMK && grep -q "checks=f\"{XEW}/table1_checks.tsv\"" $SMK && grep -q "\"table_columns\": P46_TABLE1_COLUMNS, \"country_only\": True, \"sample_type_row\": False" $SMK'
ok "the manuscript folder copies the caption" 'grep -q "cp_one \$CO/work/table1_caption.txt \$M/captions/Table_1_caption.txt" $P/make_manuscript_folder.sh'
ok "the rule file changes in post_xe_s1, post_xe_table1 and the settings block only" '[ -z "$(git diff -U0 HEAD -- $SMK | grep "^@@" | grep -v "@@ rule post_xe_s1:$\|@@ rule post_xe_table1:$\|@@ XE_ACQ = \|@@ localrules\|@@ .*P46_\|@@ +[0-9,]* @@$")" ]'

# ---- (f) patch 49: the analysis-set rows from the bacterial bins -------------------------------------------------------------------
cp "$W/S1.tsv" "$W/S1.before49.tsv"
ok "49: Table 1 builds again (the dash run above removed its caption and checks)" 'run_t1 new'
ok "49: the rows say animal, not sample" '! cut -f1 "$W/new/table1.tsv" | grep -qi "sample" && row new "Analysis-set bins per animal, median (range)" | grep -q . && row new "Animals with no analysis-set bin, n (%)" | grep -q . && row new "Raw yield per animal, median (range) (Gbp)" | grep -q .'
ok "49: the analysis-set rows sum to the high- and medium-quality bacterial bins of S4, and are recomputed from S4 here" '"$PY" - "$W" <<"PYEOF"
import csv, statistics, sys
from collections import Counter
w = sys.argv[1]
s1 = [r for r in csv.DictReader(open(f"{w}/S1.tsv"), delimiter="\t") if r["group"] == "sample"]
s4 = list(csv.DictReader(open(f"{w}/S4.tsv"), delimiter="\t"))
n4 = Counter(b["run_accession"] for b in s4 if b["bacterial"] == "yes" and b["quality"] in ("high", "medium"))
total4 = sum(n4.values())
per = {r["run_accession"]: int(r["bacterial_bins_high_quality"]) + int(r["bacterial_bins_medium_quality"]) for r in s1}
assert per == {r["run_accession"]: n4[r["run_accession"]] for r in s1}, "S1 bacterial high + medium differ from S4"
assert sum(per.values()) == total4
allbins = sum(int(r["bins_analysis_set"]) for r in s1)
assert allbins > total4, (allbins, total4)  # the fixture has archaeal analysis-set bins, so the check can fail
checks = {r["item"]: r for r in csv.DictReader(open(f"{w}/new/table1_checks.tsv"), delimiter="\t")}
assert checks["analysis_set_bins"]["table"] == str(total4), checks["analysis_set_bins"]
cols = {"Plant-eating": {"fruit", "nectar"}, "Insect-eating": {"insect"}, "Meat-eating": {"meat"}, "Fish-eating": {"fish"},
        "Blood-feeding": {"blood"}, "All animals": None}
t = {r["characteristic"]: r for r in csv.DictReader(open(f"{w}/new/table1.tsv"), delimiter="\t")}
for lab, gs in cols.items():
    v = [n4[r["run_accession"]] for r in s1 if gs is None or r["host_group"] in gs]
    med = f"{statistics.median(v):,.0f} ({min(v):,.0f}\u2013{max(v):,.0f})"
    zero = f"{sum(x == 0 for x in v)} ({100 * sum(x == 0 for x in v) / len(v):.0f}%)"
    assert t["Analysis-set bins per animal, median (range)"][lab] == med, (lab, t["Analysis-set bins per animal, median (range)"][lab], med)
    assert t["Animals with no analysis-set bin, n (%)"][lab] == zero, (lab, zero)
PYEOF'
ok "49: the hand count 2231 is compared with the sum (the fixture has fewer, so NO)" 'grep -qP "^analysis_set_bins\t2231\t[0-9]+\tNO$" "$W/new/table1_checks.tsv"'
ok "49: the checks give each analysis-set row as S1 bins_analysis_set gave it, and whether it changed" '[ "$(grep -c "from bins_analysis_set, as before" "$W/new/table1_checks.tsv")" = 12 ] && grep -qP "^Analysis-set bins per animal, median \(range\) All animals: from bins_analysis_set, as before\t.*\t(yes|changed)$" "$W/new/table1_checks.tsv"'
ok "49: the Table 1 step leaves S1 (and its bins_analysis_set) as it was" 'cmp -s "$W/S1.tsv" "$W/S1.before49.tsv" && head -1 "$W/S1.tsv" | tr "\t" "\n" | grep -qx bins_analysis_set'
ok "49: the row-to-S1-column file lists every row of the table" '[ "$(tail -n +2 "$W/new/table1_s1_columns.tsv" | cut -f1)" = "$(tail -n +2 "$W/new/table1.tsv" | cut -f1)" ] && grep -qP "^Analysis-set bins per animal, median \(range\)\tbacterial_bins_high_quality \+ bacterial_bins_medium_quality$" "$W/new/table1_s1_columns.tsv"'
cp "$W/S1.columns.tsv" "$W/folder.columns.tsv"
ok "49: the folder's S1 column descriptions name their Table 1 rows" '"$PY" -I $P/s1_table1_rows_49.py "$W/new/table1_s1_columns.tsv" "$W/folder.columns.tsv" > /dev/null && grep -qP "^bacterial_bins_high_quality\t.* Table 1: Bacterial bins high / medium / low quality \(total\); Analysis-set bins per animal, median \(range\); Animals with no analysis-set bin, n \(%\)\.\t" "$W/folder.columns.tsv" && grep -qP "^raw_bases_gbp\t.* Table 1: Raw yield, total \(Gbp\); Raw yield per animal, median \(range\) \(Gbp\)\.\t" "$W/folder.columns.tsv" && grep -qP "^country\t.* Table 1: Countries \(animals\)\.\t" "$W/folder.columns.tsv" && ! grep -qP "^(bins_analysis_set|bins_high_quality|host_group)\t.*Table 1" "$W/folder.columns.tsv"'
ok "49: the notes pass the wording check, and a second run stops" 'mkdir -p "$W/cw49" && cp "$W/folder.columns.tsv" "$W/cw49/Additional_file_1_Table_S1.columns.tsv" && "$PY" -I $P/wording_44.py check "$W/cw49" > /dev/null 2>&1 && ! "$PY" -I $P/s1_table1_rows_49.py "$W/new/table1_s1_columns.tsv" "$W/folder.columns.tsv" > /dev/null 2>&1'
ok "49: the rule writes the file and passes the settings; the folder adds the notes" 'grep -q "s1_columns=f\"{XEW}/table1_s1_columns.tsv\"" $SMK && grep -q "\"analysis_set_columns\": \[\"bacterial_bins_high_quality\", \"bacterial_bins_medium_quality\"\]" $SMK && grep -q "\"analysis_set_bins\": 2231" $SMK && grep -q "s1_table1_rows_49.py\" \$CO/work/table1_s1_columns.tsv" $P/make_manuscript_folder.sh'

echo; [ $fail -eq 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }

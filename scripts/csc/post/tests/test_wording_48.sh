#!/usr/bin/env bash
# Patch 48 (Anbu, 18 December): the three wording hits left in the manuscript folder at patch 47 (S14ai rows 24 and 26,
# S14t row 9), plain labels for S13d (analysis_set_b), S14ad (animal -> veterinary) and the third animal set
# (two_studies -> multi_diet_studies), and a check that now reports every set_b and animal-pathogen.
# Standard library, no CSC file. The tables are the steps' own outputs on their test fixtures (patches 42 and 38c),
# S14t is the category file written by the step's own writer (which quotes a cell holding a quote: that is why the
# patch-46e rule missed it), and S13d's header is the script's own column list.
#   (a) the check reports patch, config/, results/, pipeline, Anbu, Claude, set_b (analysis_set_b too) and animal-pathogen
#   (b) each table has its hits before the copy and none after; the reworded cells read as intended; every other cell
#       and every number is unchanged
#   (c) the captions of every numbering file: no hit and no two_studies after the copy
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/wording_44.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
check() { "$PY" -I "$S" check "$@" > "$W/hits.tsv" 2> /dev/null; }
hits() { check "$@" || true; wc -l < "$W/hits.tsv"; }
copy() { "$PY" -I "$S" copy "$1" "$2"; }
# the copy with the rules as they were before this patch (the folder at patch 47), checked with this patch's check
awk '/^# ---- patch 48/{exit} !/\(patch 48\)$/' config/csc/post/wording_44.tsv > "$W/rules_47.tsv"
copy47() { "$PY" -I -c "import sys; sys.path.insert(0, 'scripts/csc/post'); import wording_44 as w; w.copy(sys.argv[1], sys.argv[2], w.read_rules(sys.argv[3]))" "$1" "$2" "$W/rules_47.tsv"; }
before() { mkdir -p "$W/b47"; copy47 "$1" "$W/b47/$(basename "$1")"; hits "$W/b47/$(basename "$1")"; }
col() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}{print $h[c]}' "$1"; }
# every cell of two tables, except the named columns, is the same
same_but() { "$PY" -I - "$@" <<'EOF'
import sys
a, b, skip = sys.argv[1], sys.argv[2], set(sys.argv[3:])
A = [l.rstrip("\n").split("\t") for l in open(a)]
B = [l.rstrip("\n").split("\t") for l in open(b)]
ok = len(A) == len(B) and all(len(x) == len(y) for x, y in zip(A, B))
idx = [j for j, c in enumerate(A[0]) if c not in skip]
ok = ok and all(x[j] == y[j] for x, y in zip(A[1:], B[1:]) for j in idx)
sys.exit(0 if ok else 1)
EOF
}
P=config/csc/post
mkdir -p "$W/raw" "$W/out"

# ---- (a) the check -----------------------------------------------------------------------------------------------------
mkdir -p "$W/a"
printf 'item\tnote\n1\tas in patch 12\n2\tread from config/csc/x.tsv\n3\tsee results/x\n4\tpipeline said\n5\tAnbu said\n6\tClaude said\n7\tanalysis_set_b\n8\tset_b_20mb\n9\tanimal-pathogen species\n10\tanimal pathogens, animals, veterinary-pathogen, two_studies\n' \
  > "$W/a/Additional_file_14_Table_S14x.tsv"
ok "the check reports the nine words of the request, and not animal pathogen, animals or veterinary-pathogen" \
  '[ "$(hits "$W/a")" = 9 ] && [ "$(cut -f2 "$W/hits.tsv" | tr "\n" " ")" = "2 3 4 5 6 7 8 9 10 " ]'

# ---- (b1) S14ai: patch 42's check rows ---------------------------------------------------------------------------------
KEEP_DIR="$W/k42" bash scripts/csc/post/tests/test_lens_flag_bins_42.sh > "$W/k42.log" 2>&1 || { echo "FAIL test_lens_flag_bins_42 (fixture)"; tail "$W/k42.log"; exit 1; }
cp "$W/k42/out/lens_flag_checks.tsv" "$W/raw/Additional_file_14_Table_S14ai.tsv"
R="$W/raw/Additional_file_14_Table_S14ai.tsv"; O="$W/out/Additional_file_14_Table_S14ai.tsv"
ok "S14ai: with the rules of patch 47 the two hits of the folder (row 24 patch, row 26 config/)" '[ "$(before "$R")" = 2 ] && [ "$(cut -f2,4 "$W/hits.tsv" | tr "\n\t" "| ")" = "24 patch|26 config/|" ] && [ "$(cut -f4 "$W/hits.tsv" | tr "\n" " ")" = "patch config/ " ]'
copy "$R" "$O"
ok "S14ai: no hit after the copy" '[ "$(hits "$O")" = 0 ]'
ok "S14ai: the item and the note read as intended" 'col "$O" check | grep -qx flag_column_counted &&
  col "$O" note | grep -q "so neither species-to-lens table (the reference one or this set.s) changes a flag$"'
ok "S14ai: every value, expected, agrees and difference unchanged" 'same_but "$R" "$O" check note'

# ---- (b2) S14t: the Exoenzyme row as the step writes it ------------------------------------------------------------------
"$PY" -I - "$P/vfdb_category_groups.tsv" "$W/raw/Additional_file_14_Table_S14t.tsv" <<'EOF'
import importlib.util, sys
spec = importlib.util.spec_from_file_location("p12", "scripts/csc/post/pathogen_contigs_12.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
rows = m.read(sys.argv[1])
m.write(sys.argv[2], list(rows[0]), rows)
EOF
R="$W/raw/Additional_file_14_Table_S14t.tsv"; O="$W/out/Additional_file_14_Table_S14t.tsv"
ok "S14t: with the rules of patch 47 the pipeline hit of the folder" '[ "$(before "$R")" = 1 ] && [ "$(cut -f4 "$W/hits.tsv")" = pipeline ]'
ok "S14t: the step writes the Exoenzyme reason quoted, quotes doubled" 'grep -qF "\"pipeline, under Anbu'"'"'s rule \"\"a toxin\"\":" "$R"'
copy "$R" "$O"
ok "S14t: no hit after the copy" '[ "$(hits "$O")" = 0 ] || { cut -f2- "$W/hits.tsv"; false; }'
ok "S14t: read back, the reason starts Under the rule \"a toxin\":" '"$PY" -I -c "
import csv, sys
r = [x for x in csv.DictReader(open(sys.argv[1], newline=\"\"), delimiter=\"\t\") if x[\"category\"] == \"Exoenzyme\"][0]
sys.exit(0 if r[\"reason\"].startswith(\"Under the rule \\\"a toxin\\\": secreted enzymes\") else 1)" "$O"'
ok "S14t: the unquoted form still reads the same (patch-46e rule)" 'printf "category\treason\nExoenzyme\tpipeline, under Anbu'"'"'s rule \"a toxin\": x\n" > "$W/raw/u.tsv" && mkdir -p "$W/u" && copy "$W/raw/u.tsv" "$W/u/Additional_file_14_Table_S14t.tsv" && [ "$(col "$W/u/Additional_file_14_Table_S14t.tsv" reason)" = "Under the rule \"a toxin\": x" ]'
ok "S14t: every other column unchanged" 'same_but "$R" "$O" reason decided_by'

# ---- (b3) S13d: the duplicate-bin table's header -------------------------------------------------------------------------
"$PY" -I - > "$W/raw/Additional_file_13_Table_S13d.tsv" <<'EOF'
import ast
src = open("scripts/csc/post/excluded_bins.py").read()
cols = [ast.literal_eval(n.value) for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Assign)
        and getattr(n.targets[0], "id", "") == "DUP_COLS"][0]
print("\t".join(cols)); print("\t".join("yes" if c.startswith("analysis_set") else "x" for c in cols))
EOF
R="$W/raw/Additional_file_13_Table_S13d.tsv"; O="$W/out/Additional_file_13_Table_S13d.tsv"
ok "S13d: with the rules of patch 47 set_b is now reported (analysis_set_b)" '[ "$(before "$R")" = 1 ]'
copy "$R" "$O"
ok "S13d: no hit after the copy, header bin_a/bin_b_in_analysis_set" '[ "$(hits "$O")" = 0 ] && head -1 "$O" | grep -qP "\tbin_a_in_analysis_set\tbin_b_in_analysis_set\t" && [ "$(tail -1 "$O")" = "$(tail -1 "$R")" ]'
printf 'column\tdescription\nanalysis_set_b\twhether bin b is in the analysis set\n' > "$W/raw/Additional_file_13_Table_S13d.columns.tsv"
copy "$W/raw/Additional_file_13_Table_S13d.columns.tsv" "$W/out/Additional_file_13_Table_S13d.columns.tsv"
ok "S13d: a column description of it follows the header" '[ "$(col "$W/out/Additional_file_13_Table_S13d.columns.tsv" column)" = bin_b_in_analysis_set ]'

# ---- (b4) S14ad: patch 38c's pathogen-species table ---------------------------------------------------------------------
KEEP_DIR="$W/k38c" bash scripts/csc/post/tests/test_vfdb_effectors_38c.sh > "$W/k38c.log" 2>&1 || { echo "FAIL test_vfdb_effectors_38c (fixture)"; tail "$W/k38c.log"; exit 1; }
cp "$W/k38c/out/vfdb_b3_pathogen_species.tsv" "$W/raw/Additional_file_14_Table_S14ad.tsv"
R="$W/raw/Additional_file_14_Table_S14ad.tsv"; O="$W/out/Additional_file_14_Table_S14ad.tsv"
ok "S14ad: with the rules of patch 47 animal-pathogen is now reported" '[ "$(before "$R")" -ge 1 ] && [ "$(cut -f4 "$W/hits.tsv" | sort -u)" = animal-pathogen ]'
copy "$R" "$O"
ok "S14ad: no hit after the copy" '[ "$(hits "$O")" = 0 ]'
ok "S14ad: host_group human / veterinary / human;veterinary, never animal" '[ "$(col "$O" host_group | grep -v "^NA$" | sort -u | tr "\n" " ")" = "human human;veterinary veterinary " ] &&
  [ "$(col "$R" host_group | grep -c "animal")" = "$(col "$O" host_group | grep -c "veterinary")" ]'
ok "S14ad: call and notes say veterinary" 'col "$O" call | grep -qx "human: established; veterinary: established" &&
  col "$O" note | grep -q "counted human-pathogen and veterinary-pathogen species" &&
  [ "$(col "$O" note | grep -c "a human and a veterinary pathogen")" = 2 ] && ! cat "$O" | grep -qiE "animal[- ]pathogen|(^|[^a-z])animal:"'
ok "S14ad: every number, species and item unchanged" 'same_but "$R" "$O" host_group call note'

# ---- (b5) two_studies -> multi_diet_studies, value and column name ---------------------------------------------------------
printf 'animal_set\tdiet\tanimals\tin_two_studies\nall\tplant\t4\tyes\ntwo_studies\tplant\t3\tno\nset_b_20mb\tplant\t2\tyes\n' > "$W/raw/Additional_file_12_Table_S12v.tsv"
copy "$W/raw/Additional_file_12_Table_S12v.tsv" "$W/out/Additional_file_12_Table_S12v.tsv"
ok "S12 animal sets: multi_diet_studies and in_multi_diet_studies, screened_20mb, numbers unchanged" '[ "$(cat "$W/out/Additional_file_12_Table_S12v.tsv" | tr "\n\t" "| ")" = "animal_set diet animals in_multi_diet_studies|all plant 4 yes|multi_diet_studies plant 3 no|screened_20mb plant 2 yes|" ]'

# ---- (c) captions of every numbering file -------------------------------------------------------------------------------
{ printf 'file\tlabel\ttitle\tsource\tversion\n'
  for f in $P/paper_numbering*.tsv; do awk -F'\t' '!/^#/ && $1!="item" && NF>=5 {print $4".tsv\t"$4"\t"$5"\t"$6"\tx"}' "$f"; done
} > "$W/raw/captions_ALL_all.tsv"
copy "$W/raw/captions_ALL_all.tsv" "$W/out/captions_ALL_all.tsv"
ok "captions of every numbering file: no hit after the copy" '[ "$(hits "$W/out/captions_ALL_all.tsv")" = 0 ] || { cut -f2- "$W/hits.tsv" | head; false; }'
ok "captions: no two_studies left, S14ad caption says veterinary" '! grep -q two_studies "$W/out/captions_ALL_all.tsv" &&
  awk -F"\t" "\$2==\"S14ad\"" "$W/out/captions_ALL_all.tsv" | grep -q "human-pathogen and veterinary-pathogen species.*S12bh (host group animal, the veterinary group here; call established or emerging).*both a human and a veterinary pathogen"'

[ $fail = 0 ] && echo "all checks passed" || { echo "SOME CHECKS FAILED"; exit 1; }

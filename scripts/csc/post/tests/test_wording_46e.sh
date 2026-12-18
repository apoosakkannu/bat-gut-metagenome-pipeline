#!/usr/bin/env bash
# Patch 46e (Anbu, 18 December): no person's or assistant's name (Anbu, pipeline, Claude) in the manuscript folder.
# Standard library, no CSC file. The tables are built from the real sources: the config files the steps copy into the
# numbered tables as they are, the scripts' own check-row strings (each first checked to be still in its script), and
# the captions of every numbering file.
#   (a) the check reports the three words, in any case, and not inside a word (resistance, Resistomap), a web address
#       or a kept literature title
#   (b) before the copy every source has name hits; after it none, and the captions and S18g have no hit at all
#   (c) the decided_by values, the reasons, the check rows and the captions read as intended; every other cell and every
#       number is unchanged
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/wording_44.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
check() { "$PY" -I "$S" check "$@" > "$W/hits.tsv" 2> /dev/null; }
names() { check "$@" || true; awk -F'\t' 'tolower($4) ~ /^(anbu|resi|claude)$/' "$W/hits.tsv" > "$W/names.tsv"; wc -l < "$W/names.tsv"; }
copy() { "$PY" -I "$S" copy "$1" "$2"; }
col() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}{print $h[c]}' "$1"; }
body() { grep -v '^#' "$1"; }   # a config file without its comment lines, as the steps read it
in_script() { tr -d '"' < "$1" | tr -s ' \n' ' ' | grep -qF -- "$2"; }
P=config/csc/post

# ---- (a) the check -----------------------------------------------------------------------------------------------------
mkdir -p "$W/a"
printf 'item\tnote\na\tAnbu said\nb\tresi\nc\tsee CLAUDE\nd\tantimicrobial resistance, Resistomap, anbus\ne\thttps://example.org/anbu/resi\n' > "$W/a/Additional_file_14_Table_S14x.tsv"
ok "the three words are reported in any case, and only as words" '[ "$(names "$W/a")" = 3 ] && [ "$(cut -f4 "$W/names.tsv" | tr "\n" " ")" = "Anbu resi CLAUDE " ]'
printf 'pmid\ttitle\tjournal\n1\tpipeline and Anbu: a study\tClaude Journal\n' > "$W/a/Additional_file_12_Table_S12as.tsv"
ok "a literature title and journal of S12as are not reported" 'rm "$W/a/Additional_file_14_Table_S14x.tsv"; [ "$(names "$W/a")" = 0 ]'

# ---- (b) the sources, as numbered tables -------------------------------------------------------------------------------
mkdir -p "$W/raw" "$W/out"
body $P/vfdb_b3_rule.tsv > "$W/raw/Additional_file_14_Table_S14z.tsv"
body $P/vfdb_category_groups.tsv > "$W/raw/Additional_file_14_Table_S14t.tsv"
body $P/vfdb_secretion_systems.tsv > "$W/raw/Additional_file_14_Table_S14x.tsv"
body $P/vfdb_surface_gene_review.tsv > "$W/raw/Additional_file_14_Table_S14ae.tsv"
body $P/pathogen_taxa_second_paper_extension.tsv > "$W/raw/Additional_file_12_Table_S12a.tsv"
cp config/megares_curation.tsv "$W/raw/Additional_file_18_Table_S18g.tsv"
cp config/csc/left_out_runs.tsv "$W/raw/Additional_file_14_Table_S14f.tsv"
# the scripts' own check-row strings
CHK=("vfdb_categories_38.py|Anbu's count of 17 December"
     "vfdb_secretion_38b.py|VF names of group B whose place in B2 Anbu has not decided (Table S14x)"
     "vfdb_effectors_38c.py|hits of the Effector delivery system category whose component is \`single_protein\` and whose virulence factor the rule does NOT name: the adhesins and enzymes Anbu left out on 17 December (Intimin, YadA, LigA, IgA1 protease, LasA, LasB)."
     "vfdb_effectors_38c.py|B3 hits taken in by a named row of the rule file: Anbu's twelve secreted toxins among the single proteins. Without those rows these hits would sit in \`other virulence\`"
     "vfdb_effectors_38c.py|how many of Anbu's labels actually occur; plant and generic cannot, see their rows"
     "vfdb_effectors_38c.py|b3_hits_on_those_bins_summed_per_host_group minus b3_hits_on_those_bins (Anbu's 387 - 311 = 76 in job 4090192), so \`agrees yes\` says"
     "vfdb_effectors_38c.py|Anbu's 19,779 of 17 December"
     "pathogen_per_animal_39.py|Anbu's count from Table S12bk: animals with at least one ")
miss=""
{ printf 'row_type\titem\tvalue\texpected\tagrees\tnote\n'
  for c in "${CHK[@]}"; do f=${c%%|*}; t=${c#*|}
    in_script scripts/csc/post/$f "$t" || miss="$miss [$f: $t]"
    printf 'check\tx\t387\t76\tyes\t%s\n' "$t"; done
} > "$W/raw/Additional_file_14_Table_S14y.tsv"
ok "the check-row strings are the scripts' own" '[ -z "$miss" ] || { echo "     not found:$miss"; false; }'
# the captions of every numbering file, as make_manuscript_folder.sh copies them
{ printf 'file\tlabel\ttitle\tsource\tversion\n'
  for f in $P/paper_numbering*.tsv; do awk -F'\t' '!/^#/ && $1!="item" && NF>=5 {print $4".tsv\t"$4"\t"$5"\t"$6"\tx"}' "$f"; done
} > "$W/raw/captions_ALL_all.tsv"
for f in "$W"/raw/*.tsv; do
  b=$(basename "$f"); n=$(names "$f")
  ok "$b: name hits before the copy ($n)" '[ "$n" -gt 0 ]'
  copy "$f" "$W/out/$b"
  ok "$b: no name hit after the copy" '[ "$(names "$W/out/$b")" = 0 ] || { cut -f2- "$W/names.tsv" | head -5; false; }'
done
ok "captions of every numbering file and S18g: no hit of any word after the copy" 'check "$W/out/captions_ALL_all.tsv" "$W/out/Additional_file_18_Table_S18g.tsv" || { cut -f2- "$W/hits.tsv" | head; false; }'

# ---- (c) what the cells say ---------------------------------------------------------------------------------------------
O="$W/out"
ok "decided_by: anbu -> author, resi -> derived, nothing else" '[ "$(cat <(col $O/Additional_file_14_Table_S14z.tsv decided_by) <(col $O/Additional_file_14_Table_S14t.tsv decided_by) <(col $O/Additional_file_14_Table_S14ae.tsv decided_by) | sort | uniq -c | awk "{print \$2\"=\"\$1}" | tr "\n" " ")" = "$(cat <(col "$W/raw/Additional_file_14_Table_S14z.tsv" decided_by) <(col "$W/raw/Additional_file_14_Table_S14t.tsv" decided_by) <(col "$W/raw/Additional_file_14_Table_S14ae.tsv" decided_by) | sed "s/^anbu$/author/; s/^resi$/derived/" | sort | uniq -c | awk "{print \$2\"=\"\$1}" | tr "\n" " ")" ]'
ok "S14z: Rule: ..., Not one of the two categories the rule names (with 46d), Decided on 17 December" 'col $O/Additional_file_14_Table_S14z.tsv reason | grep -qx "Rule: the category is Exotoxin, whatever the gene is" &&
  [ "$(col $O/Additional_file_14_Table_S14z.tsv reason | grep -c "^Not one of the two categories the rule names, and in .* of Table S14u$")" = 7 ] &&
  [ "$(col $O/Additional_file_14_Table_S14z.tsv reason | grep -c "^Decided on 17 December: ")" = 12 ]'
ok "S14t: Group definition and Neither by the rule" '[ "$(col $O/Additional_file_14_Table_S14t.tsv reason | grep -c "^Group definition: ")" = 10 ] && [ "$(col $O/Additional_file_14_Table_S14t.tsv reason | grep -c "^Neither by the rule\. ")" = 3 ] && col $O/Additional_file_14_Table_S14t.tsv reason | grep -q "^Under the rule \"a toxin\": "'
ok "check rows: hand counts and no name" '[ "$(col $O/Additional_file_14_Table_S14y.tsv note | tr "\n" "|")" = "hand count of 17 December|VF names of group B whose place in B2 is not yet decided (Table S14x)|hits of the Effector delivery system category whose component is \`single_protein\` and whose virulence factor the rule does NOT name: the adhesins and enzymes left out on 17 December (Intimin, YadA, LigA, IgA1 protease, LasA, LasB).|B3 hits taken in by a named row of the rule (Table S14z): the twelve secreted toxins among the single proteins. Without those rows these hits would sit in \`other virulence\`|how many of the lens labels actually occur; plant and generic cannot, see their rows|b3_hits_on_those_bins_summed_per_host_group minus b3_hits_on_those_bins (hand count: 387 - 311 = 76), so \`agrees yes\` says|hand count of 17 December, 19,779|hand count from Table S12bk: animals with at least one |" ]'
ok "S14f decided: the authors and the date" '[ "$(col $O/Additional_file_14_Table_S14f.tsv decided)" = "the authors, 2026-12-06" ]'
ok "S18g decision: manual review and the date" '[ "$(grep -c "(manual review 2026-11-2[12])" $O/Additional_file_18_Table_S18g.tsv)" = 2 ]'
ok "captions S14t, S14y, S14z, S12bm: hand counts, no name" 'c=$O/captions_ALL_all.tsv; grep -q "against the hand counts of 17 December (19,779 hits" $c && grep -q "to the hand count of 19,779, group B" $c && grep -q "single proteins decided one by one on 17 December" $c && grep -q "against the hand counts from Table S12bk (267" $c'
# The numbers 46e may touch: every file is also copied with the rules before the 46e section only (patches 44 to 46d,
# which drop patch and stage numbers of their own), and the two copies must hold the same numbers, line by line, as
# sorted lists (a rule may move a number within its sentence). The job number of the S14ad note and a reference to a
# numbered table are not data.
mkdir -p "$W/base"
"$PY" -I - "$S" "$W" <<'PYEOF'
import importlib.util, os, sys
spec = importlib.util.spec_from_file_location("wording_44", sys.argv[1]); w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)
start = next(n for n, l in enumerate(open(w.RULES, encoding="utf-8"), 1) if l.startswith("# ---- patch 46e"))
rules = [r for r in w.read_rules() if r["line"] < start]
for b in sorted(os.listdir(os.path.join(sys.argv[2], "raw"))):
    w.copy(os.path.join(sys.argv[2], "raw", b), os.path.join(sys.argv[2], "base", b), rules)
PYEOF
nums() { "$PY" -I -c 'import re,sys
for l in open(sys.argv[1], encoding="utf-8"):
    l = re.sub(r"\bTable S\d+[a-z]*", "", re.sub(r" in job \d+\)", ")", l))
    print(sorted(re.findall(r"\d+", l)))' "$1" | md5sum; }
same() { local bad="" f b
  for f in "$W"/base/*.tsv; do b=$(basename "$f")
    [ "$(nums "$f")" = "$(nums "$O/$b")" ] || bad="$bad $b"
    [ "$(awk -F"\t" "{print NF}" "$f" | md5sum)" = "$(awk -F"\t" "{print NF}" "$O/$b" | md5sum)" ] || bad="$bad $b(shape)"; done
  [ -z "$bad" ] || { echo "     differ:$bad"; return 1; }; }
ok "every number, line and column as without the 46e rules" same
ok "the 46e rules change something in every file" 'u=""; for f in "$W"/base/*.tsv; do cmp -s "$f" "$O/$(basename "$f")" && u="$u $(basename "$f")"; done; [ -z "$u" ] || { echo "     unchanged:$u"; false; }'

echo; [ $fail -eq 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }

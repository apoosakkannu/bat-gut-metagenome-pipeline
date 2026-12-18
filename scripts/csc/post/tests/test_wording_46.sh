#!/usr/bin/env bash
# Patch 46, wording part (Anbu, 18 December: the 334 hits of the first folder build): standard library, no CSC file.
#   (a) S18b: `decided` of the batch-check runs in words, `stage` renamed when_left_out, the caption names the columns;
#       the rows built by paper_tables_11.py methods have no hit after the copy and every other cell is unchanged
#   (b) S12as: `title` and `journal` are copied as PubMed returns them and never reported, even with a rule's words
#   (c) web addresses are not reported (S14j citations), a folder path outside one still is
#   (d) a real hit still fails the check
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/wording_44.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
check() { "$PY" -I "$S" check "$@" > "$W/hits.tsv" 2> /dev/null; }
copy() { "$PY" -I "$S" copy "$1" "$2"; }
col() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}{print $h[c]}' "$1"; }

ok "the rules file reads, keep rules included" '"$PY" -I "$S" rules | grep -qP "\tkeep\t"'

# ---- (a) S18b, as paper_tables_11.py methods writes it ------------------------------------------------------------------
mkdir -p "$W/a/src" "$W/a/raw" "$W/a/out"
printf 'sample\truns\tbatch\tstudy\tspecies\tdiet\tdiet_recorded\nX1\tSRR2\tD\tPRJNA1\tNyctalus noctula\tinsect\tx\n' > "$W/a/sheet.tsv"
printf 'sample\truns\tbatch\tstudy\tread_pairs\tbases\treason\tstep\tdecided\nE1\tERR1\tG\tPRJEB1\t15368\t3026195\ttoo few reads\tsample job, binning\tA. B., 2026-12-06\n' > "$W/a/left.tsv"
printf 'batch\tbioproject\trun\tsample_alias\thost_species_record\tread_pairs\treason\tinclude\nD\tPRJNA1\tSRR1\ta\tNyctalus noctula\t49108\t16S amplicon, not shotgun\texclude\nD\tPRJNA1\tSRR2\tb\tNyctalus noctula\t9\tok\tinclude\n' > "$W/a/dg.tsv"
printf 'h\n' > "$W/a/hosts.tsv"; printf '#\n' > "$W/a/tools.tsv"
printf 'tool\tversion\tsource\tdatabase\tused_for\tmodule\nfastp\t1\tx\t\tqc\t\n' > "$W/a/sw.tsv"
printf 'X1\n' > "$W/a/post.txt"
(cd scripts/csc/post && "$PY" -I paper_tables_11.py methods "$W/a/sheet.tsv" "$W/a/left.tsv" "$W/a/dg.tsv" "$W/a/hosts.tsv" \
  "$W/a/tools.tsv" "$W/a/sw.tsv" "$W/a/post.txt" "$W/a/src") > "$W/a/log.txt" 2>&1 || true
ok "paper_tables_11.py methods writes S18b" '[ -s "$W/a/src/left_out_runs.tsv" ] || { cat "$W/a/log.txt"; false; }'
cp "$W/a/src/left_out_runs.tsv" "$W/a/raw/Additional_file_18_Table_S18b.tsv"
# LC_ALL=C: in en_US.UTF-8 sort skips the bracket of "(header)" and puts decided first
ok "S18b as the pipeline writes it: the stage header and the folder in decided" 'rc=0; check "$W/a/raw" || rc=$?
  got=$(cut -f3 "$W/hits.tsv" | LC_ALL=C sort -u | tr "\n" " ")
  [ $rc -ne 0 ] && [ "$got" = "(header) decided " ] || {
    echo "     check exit $rc (want non-zero); hits columns found: [$got], want: [(header) decided ]"
    cut -f2- "$W/hits.tsv" | sed "s/^/     /"; false; }'
copy "$W/a/src/left_out_runs.tsv" "$W/a/out/Additional_file_18_Table_S18b.tsv"
ok "S18b: no hit after the copy" 'check "$W/a/out" || { cut -f2- "$W/hits.tsv"; false; }'
ok "S18b: stage is when_left_out, every other header as it was" '[ "$(head -1 "$W/a/out/Additional_file_18_Table_S18b.tsv")" = "$(head -1 "$W/a/src/left_out_runs.tsv" | sed "s/^stage\t/when_left_out\t/")" ]'
ok "S18b: decided of a batch-check run in words, of a later run as it was" '[ "$(col "$W/a/out/Additional_file_18_Table_S18b.tsv" decided | tr "\n" "|")" = "checked against the public run records of the study (ENA, SRA and BioSample) before the analysis started|A. B., 2026-12-06|" ]'
ok "S18b: every other cell unchanged" '[ "$(tail -n +2 "$W/a/src/left_out_runs.tsv" | cut -f1-8 | md5sum)" = "$(tail -n +2 "$W/a/out/Additional_file_18_Table_S18b.tsv" | cut -f1-8 | md5sum)" ]'
# the caption, as the numbering file of patch 11 writes it
mkdir -p "$W/a/cap"
{ printf 'file\tlabel\ttitle\tsource\tversion\n'
  awk -F'\t' '$1=="S18b" {print "Additional_file_18_Table_S18b.tsv\tAdditional file 18: Table S18b\t"$5"\t"$6"\tx"}' config/csc/post/paper_numbering_patch11.tsv
} > "$W/a/cap/in.tsv"
copy "$W/a/cap/in.tsv" "$W/a/cap/captions_ALL_paper_11.tsv"
ok "S18b caption: names when_left_out and decided" 'col "$W/a/cap/captions_ALL_paper_11.tsv" title | grep -q "Columns: when_left_out (before or after the start of the analysis), .*decided ("'
ok "S18b caption: no hit" 'check "$W/a/cap/captions_ALL_paper_11.tsv"'

# ---- (b) S12as literature titles ----------------------------------------------------------------------------------------
mkdir -p "$W/b"
printf 'ncbi_name\ttaxid\thost_group\trank_in_result\tpmid\tyear\tjournal\ttitle\tsearch_date\nA b\t1\thuman\t1\t123\t2020\tPapers in Physiology\tMicrobiota at different stages of gastric cancer\t2026-12-15\nA b\t1\thuman\t2\t124\t2021\tJ X\tPolymeric microneedle patches via bin_omes, and results/ of Stage 3c contig work\t2026-12-15\n' > "$W/b/s12as.tsv"
copy "$W/b/s12as.tsv" "$W/b/Additional_file_12_Table_S12as.tsv"
ok "S12as: titles and journals copied byte for byte, even with the words of a rule" 'cmp -s "$W/b/s12as.tsv" "$W/b/Additional_file_12_Table_S12as.tsv"'
ok "S12as: titles and journals are not reported" 'check "$W/b/Additional_file_12_Table_S12as.tsv"'
printf 'pmid\ttitle\tnote\n1\tStages of disease\tsee patch 8\n' > "$W/b/Additional_file_12_Table_S12as.tsv"
ok "S12as: another column is still checked" '! check "$W/b/Additional_file_12_Table_S12as.tsv" && [ "$(cut -f3,4 "$W/hits.tsv")" = "$(printf "note\tpatch")" ]'
printf 'pmid\ttitle\n1\tsee patch 8\n' > "$W/b/Additional_file_12_Table_S12at.tsv"
ok "a title column of another table is still checked" '! check "$W/b/Additional_file_12_Table_S12at.tsv"'

# ---- (c) web addresses --------------------------------------------------------------------------------------------------
mkdir -p "$W/c"
printf 'genus\tcitations\nBrucella\tCFSPH &lt;http://cfsph.iastate.edu/Products/resources/WallChart.pdf|cfsph.iastate.edu/Products/resources/WallChart.pdf&gt;; https://example.org/config/x?a=b; www.who.int/docs/a\n' > "$W/c/Additional_file_14_Table_S14j.tsv"
ok "S14j: resources/ inside a web address is not reported" 'check "$W/c"'
printf 'genus\tcitations\nX\tsee resources/x.tsv and results/y and config/z.yaml\n' > "$W/c/Additional_file_14_Table_S14j.tsv"
ok "a folder path outside a web address is still reported" '! check "$W/c" && [ "$(wc -l < "$W/hits.tsv")" = 3 ]'

# ---- (d) ---------------------------------------------------------------------------------------------------------------
mkdir -p "$W/d"; printf 'a\tb\nx\tsee the second paper\n' > "$W/d/Additional_file_18_Table_S18b.tsv"
ok "a real hit still fails the check" '! check "$W/d"'

echo; [ $fail -eq 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }

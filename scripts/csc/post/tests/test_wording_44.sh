#!/usr/bin/env bash
# Patch 44 (the wording of the manuscript folder): standard library, no CSC file, no network.
#   (a) the check fails on every word of the request - manuscript, paper, patch, Stage, set B, birds-bat, results/ -
#       and on the other internal folder names, in a header, a cell, a column description, a caption and a legend,
#       and passes on what is not one (the reworded S13d header of patch 48, PubMed papers, the build's own provenance columns)
#   (b) the copy changes words only: a file no rule touches is copied byte for byte, gzip included, and in a reworded
#       table every number and category stays as it was
#   (c) the five items of the request on the shipped sources: S15p, S18g, S5b, S12a and S1, then every caption of
#       every numbering file - each has hits as the pipeline writes it and none after the copy
#   (d) make_manuscript_folder.sh on a small results tree: the rules applied, S1's column descriptions from the
#       read-free S1, and exit 1 with wording_check.tsv when a word is left
#   (e) the read-free S1 carries `study` (the BioProject of config/csc/samples.tsv) after run_accession, and stops
#       on a run without one
#   (f) the patch writes new files only, apart from make_manuscript_folder.sh and the post_xe_s1 rule
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
S=$P/wording_44.py
C=config/csc/post
RULES=$C/wording_44.tsv
MMF=$P/make_manuscript_folder.sh
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
check() { "$PY" -I "$S" check "$@" > "$W/hits.tsv" 2> /dev/null; }   # exit status of the check
copy() { "$PY" -I "$S" copy "$1" "$2"; }

ok "the rules file reads" '"$PY" -I "$S" rules > "$W/rules.txt" && [ "$(wc -l < "$W/rules.txt")" -gt 90 ]'

# ---- (a) the check ---------------------------------------------------------------------------------------------------
mkdir -p "$W/a"
n=0
while IFS='|' read -r word file content; do
  n=$((n + 1)); d="$W/a/$n"; mkdir -p "$d"; printf '%b' "$content" > "$d/$file"
  ok "the check fails on '$word' in $file" '! check "$d" && grep -qi -- "$word" "$W/hits.tsv"'
done <<'EOF'
manuscript|Additional_file_15_Table_S15p.tsv|group\tdecision\nA\tkept the first manuscript category\n
paper|Additional_file_12_Table_S12a.tsv|label\tnote\nX\tsee the second paper\n
patch|Additional_file_12_Table_S12a.tsv|label\tnote\nX\tthe patch 8 row\n
patch|Additional_file_12_Table_S12a.tsv|label\tsource\nX\tpatch_8_list\n
Stage|Additional_file_18_Table_S18g.tsv|group\tsource\nX\tStage 3c contig Kraken2\n
stage3f|Additional_file_5_Table_S5b.tsv|f\tsource_tool\nX\tlens (stage3f_virulence_lens)\n
set_b|Additional_file_12_Table_S12ai.tsv|sample\trule\nX\t0.05pct_set_b\n
set_b|Additional_file_14_Table_S14k.tsv|sample\tset_b_mb\nX\t12.5\n
birds-bat|Additional_file_18_Table_S18g.tsv|group\tsource\nX\tbirds-bat ARG review\n
results/|Additional_file_5_columns.tsv|table\tcolumn\tdescription\tsource\nS5a\tbin_id\tBin.\tresults/x/y.tsv\n
<set>|Additional_file_1_Table_S1.columns.tsv|column\tdescription\tsource\nn50_bp\tN50.\tpost/<set>/a.tsv\n
config/|Additional_file_4_Table_S4.columns.tsv|column\tdescription\tsource\ngenus\tGenus.\tconfig/csc/x.tsv\n
first_ms|Additional_file_12_Table_S12a.tsv|label\tstudies_list\nX\tfirst_ms\n
paper|captions_paper_paper.tsv|file\tlabel\ttitle\tsource\tversion\nf.tsv\tTable S1\tTaxa of the second paper\tx\tx\n
patch|Figure_2_legend.txt|Figure 2. The screen of patch 26.\n
Stage|Table_3.tsv|Stage\tbins\nX\t3\n
EOF
mkdir -p "$W/a/neg/captions" "$W/a/neg/_old_copies"
printf 'sample\tbin_a_in_analysis_set\tbin_b_in_analysis_set\tn_supporting_papers\tother_papers_read\tnote\nX\tyes\tno\t3\t2\tthree supporting papers, two other papers read\n' \
  > "$W/a/neg/Additional_file_13_Table_S13d.tsv"
printf 'file\tlabel\ttitle\tsource\tversion\nf.tsv\tTable S1\tTaxa per animal\tresults/public_bats_csc/post/ALL/x.tsv\tnew in patch 10\n' \
  > "$W/a/neg/captions/captions_paper_paper.tsv"
printf 'file\tcopied_from\nx\tresults/public_bats_csc/post/ALL/paper/x.tsv\n' > "$W/a/neg/INDEX.tsv"
printf 'a\tb\nthe first manuscript\t1\n' > "$W/a/neg/_old_copies/Additional_file_15_Table_S15p.tsv"
printf 'not a table: Stage 3c, results/, patch 4\n' > "$W/a/neg/Figure_1.png"
ok "the check passes the reworded S13d header (patch 48), PubMed papers, captions' source/version, INDEX.tsv, _old_copies and figures" 'check "$W/a/neg"'
ok "the check reports file, line, column, word and context" 'check "$W/a/1" || true; awk -F"\t" "NF==5 && \$2==2 && \$3==\"decision\" && tolower(\$4)==\"manuscript\"" "$W/hits.tsv" | grep -q .'

# ---- (b) the copy changes words only ---------------------------------------------------------------------------------
mkdir -p "$W/b"
printf 'bin_id\tgenes\tshare\nB1\t12\t0.5\nB2\t7\t1e-5\n' > "$W/b/plain.tsv"
copy "$W/b/plain.tsv" "$W/b/Additional_file_5_Table_S5a.tsv"
ok "a table no rule touches is copied byte for byte" 'cmp -s "$W/b/plain.tsv" "$W/b/Additional_file_5_Table_S5a.tsv"'
"$PY" -c 'import gzip,sys; open(sys.argv[1],"wb").write(gzip.compress(b"bin_id\tK00001\nB1\t3\n", mtime=0))' "$W/b/m.tsv.gz"
copy "$W/b/m.tsv.gz" "$W/b/Additional_file_5_Table_S5c.tsv.gz"
ok "a gzip table no rule touches is copied byte for byte" 'cmp -s "$W/b/m.tsv.gz" "$W/b/Additional_file_5_Table_S5c.tsv.gz"'
printf 'sample\tset_b_mb\tin_set_b_20mb\trule\tbins\n"A 1"\t25.10\tyes\t0.05pct_set_b\t3\r\nA2\t4.0\tno\t0.1pct_set_b\t0\r\n' > "$W/b/r.tsv"
copy "$W/b/r.tsv" "$W/b/Additional_file_12_Table_S12ai.tsv"
ok "set B is renamed in the header and the rule labels" '[ "$(head -1 "$W/b/Additional_file_12_Table_S12ai.tsv" | tr -d "\r")" = "$(printf "sample\tscreened_mb\tin_screened_20mb\trule\tbins")" ] && cut -f4 "$W/b/Additional_file_12_Table_S12ai.tsv" | grep -q "^0.05pct_screened$"'
ok "every other cell, the quoting and the line ends stay as they were" '[ "$(cut -f1,2,3,5 "$W/b/r.tsv" | tail -n +2 | md5sum)" = "$(cut -f1,2,3,5 "$W/b/Additional_file_12_Table_S12ai.tsv" | tail -n +2 | md5sum)" ]'
printf 'bin_id\tset_b_mb\nB1\t2.5\n' | gzip -n > "$W/b/g.tsv.gz"
copy "$W/b/g.tsv.gz" "$W/b/Additional_file_14_Table_S14x.tsv.gz"
ok "a reworded gzip table is reworded and still gzip" '[ "$(zcat "$W/b/Additional_file_14_Table_S14x.tsv.gz")" = "$(printf "bin_id\tscreened_mb\nB1\t2.5")" ]'
printf 'Figure 3. Built on the Stage 3c contigs; set B contigs only.\n' > "$W/b/l.txt"
copy "$W/b/l.txt" "$W/b/Figure_3_legend.txt"
ok "a legend is reworded as a whole text" '[ "$(cat "$W/b/Figure_3_legend.txt")" = "Figure 3. Built on the assembled contigs; screened contigs only." ]'
ok "a named-column rule leaves other columns alone" 'printf "label\tsource\tnote\nX\tpatch_8_list\tpatch_8_list\n" > "$W/b/s.tsv"; copy "$W/b/s.tsv" "$W/b/Additional_file_12_Table_S12a.tsv"; [ "$(tail -1 "$W/b/Additional_file_12_Table_S12a.tsv")" = "$(printf "X\tpathogen_list\tpatch_8_list")" ]'

# ---- (c) the five items on the shipped sources ---------------------------------------------------------------------
mkdir -p "$W/c/src" "$W/c/out"
both() {  # <source> <numbered name>: hits as written, none after the copy
  local src=$1 name=$2
  mkdir -p "$W/c/raw"; cp "$src" "$W/c/raw/$name"
  ok "$name: the source as the pipeline writes it has hits" '! check "$W/c/raw/$name"'
  copy "$src" "$W/c/out/$name"
  ok "$name: no hit after the copy" 'check "$W/c/out/$name" || { cut -f2- "$W/hits.tsv" | head -5; false; }'
}
# 1. S15p: this set's curation = the first manuscript's rows + the review rows (config/csc/post/megares_curation_review.tsv)
grep -v '^#' $C/megares_curation_review.tsv > "$W/c/src/review.tsv"
both "$W/c/src/review.tsv" Additional_file_15_Table_S15p.tsv
col() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}{print $h[c]}' "$1"; }
ok "S15p: the 16 rows read 'kept the curated category' in decision" '[ "$(col "$W/c/out/Additional_file_15_Table_S15p.tsv" decision | grep -c "^kept the curated category (the draft for this set proposed")" = 16 ]'
ok "S15p: and the curated wording in category_reason" '[ "$(col "$W/c/out/Additional_file_15_Table_S15p.tsv" category_reason | grep -c "^curated category kept")" = 16 ]'
ok "S15p: no category, headline or group changes" 'for c in megares_group megares_accession category headline; do [ "$(col "$W/c/src/review.tsv" $c | md5sum)" = "$(col "$W/c/out/Additional_file_15_Table_S15p.tsv" $c | md5sum)" ] || exit 1; done'
printf 'megares_group\tdecision\nX\tkept [first manuscript row; group not hit in this set]\n' > "$W/c/src/added.tsv"
both "$W/c/src/added.tsv" Additional_file_15_Table_S15p_added.tsv
# 2. S18g: config/megares_curation.tsv, whose source column the first manuscript's draft and apply scripts wrote
grep -v '^#' config/megares_curation.tsv > "$W/c/src/curation.tsv"
both "$W/c/src/curation.tsv" Additional_file_18_Table_S18g.tsv
ok "S18g: only the source column changes (and decision, for the names of patch 46e)" '"$PY" -c "
import csv,sys
a=list(csv.reader(open(sys.argv[1]),delimiter=\"\t\")); b=list(csv.reader(open(sys.argv[2]),delimiter=\"\t\"))
ch={a[0][i] for x,y in zip(a,b) for i,(u,v) in enumerate(zip(x,y)) if u!=v}
sys.exit(0 if ch <= {\"source\", \"decision\"} and \"source\" in ch and len(a)==len(b) else 1)" "$W/c/src/curation.tsv" "$W/c/out/Additional_file_18_Table_S18g.tsv"'
ok "S18g: the evidence reads in words" 'grep -q "read hits in SRR31861013 and Kraken2 classification of the assembled contigs of SRR31861002" "$W/c/out/Additional_file_18_Table_S18g.tsv" && grep -q "Kraken2 classification of the assembled contigs carrying the gene (manual review)" "$W/c/out/Additional_file_18_Table_S18g.tsv"'
# 3. S5b: source_database and source_tool from config/config.yaml supplement_s5.catalogue_sources (read without yaml)
"$PY" - config/config.yaml "$W/c/src/s5b.tsv" <<'PYEOF'
import sys
lines = open(sys.argv[1]).read().split("\n")
i = next(n for n, l in enumerate(lines) if l.strip() == "catalogue_sources:")
ind = len(lines[i]) - len(lines[i].lstrip())
vals, n = [], i + 1
while n < len(lines) and (not lines[n].strip() or len(lines[n]) - len(lines[n].lstrip()) > ind):
    s = lines[n].strip()
    if s.startswith(("database:", "tool:")):
        k, v = s.split(":", 1)
        v = v.strip()
        if v.startswith(">"):
            own = len(lines[n]) - len(lines[n].lstrip())
            parts = []
            while n + 1 < len(lines) and len(lines[n + 1]) - len(lines[n + 1].lstrip()) > own:
                n += 1
                parts.append(lines[n].strip())
            v = " ".join(parts)
        vals.append((k, v))
    n += 1
db = [v for k, v in vals if k == "database"]
tool = [v for k, v in vals if k == "tool"]
assert len(db) == len(tool) >= 6, (len(db), len(tool))
with open(sys.argv[2], "w") as h:
    h.write("function_id\tsource_database\tsource_tool\n")
    for j, (d, t) in enumerate(zip(db, tool)):
        h.write(f"f{j}\t{d}\t{t}\n")
PYEOF
both "$W/c/src/s5b.tsv" Additional_file_5_Table_S5b.tsv
ok "S5b: the lens row names the analysis in words" 'grep -q "PHI-base host lens of the contig hits, summed per bin" "$W/c/out/Additional_file_5_Table_S5b.tsv"'
# 4. S12a: the source labels of scripts/csc/post/pathogen_extended.py and the notes of the extension list
{ printf 'label\tsource\tnote\n'
  awk -F'\t' '!/^#/ && $1!="action" {print $2"\tpatch_9_extension\t"$8}' $C/pathogen_taxa_second_paper_extension.tsv
  printf 'Brucella\tpatch_8_list\t\n'; } > "$W/c/src/s12a.tsv"
both "$W/c/src/s12a.tsv" Additional_file_12_Table_S12a.tsv
ok "S12a: the Clostridium perfringens note without the patch number" 'grep -q "Without this alias the pathogen-list row matches no bin" "$W/c/out/Additional_file_12_Table_S12a.tsv"'
# 5. S1: the column dictionary of scripts/csc/post/paper_inputs.py s1, the full one and the read-free one
"$PY" - $P/paper_inputs.py "$W/c/src" <<'PYEOF'
import ast, sys
t = ast.parse(open(sys.argv[1]).read())
D = next(ast.literal_eval(n.value) for n in ast.walk(t) if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "D")
for name, skip in (("s1_full.tsv", ()), ("s1_readfree.tsv", ("cell_equivalents", "kraken2_bacterial_share"))):
    with open(f"{sys.argv[2]}/{name}", "w") as h:
        h.write("column\tdescription\tsource\n")
        for k, (d, s) in D.items():
            if k not in skip:
                h.write(f"{k}\t{d}\t{s}\n")
PYEOF
both "$W/c/src/s1_full.tsv" Additional_file_1_Table_S1.columns.tsv
mkdir -p "$W/c/out/rf"; copy "$W/c/src/s1_readfree.tsv" "$W/c/out/rf/Additional_file_1_Table_S1.columns.tsv"
ok "S1 read-free: no hit after the copy" 'check "$W/c/out/rf"'
ok "S1: the Kraken2 share no longer waits for a patch" 'grep -P "^kraken2_bacterial_share\tShare of host-free read pairs Kraken2 assigns to Bacteria \(main confidence\)\.\t" "$W/c/out/Additional_file_1_Table_S1.columns.tsv" >/dev/null'
ok "S1: the assembly columns name their source in words" '[ "$(col "$W/c/out/Additional_file_1_Table_S1.columns.tsv" source | grep -c "^assembly statistics of the sample")" = 2 ]'
# every caption of every numbering file, as the numbering rules write captions.tsv
"$PY" - "$W/c/src/captions.tsv" $C/paper_numbering*.tsv <<'PYEOF'
import csv, sys
with open(sys.argv[1], "w") as h:
    h.write("file\tlabel\ttitle\tsource\tversion\n")
    for f in sys.argv[2:]:
        rows = csv.DictReader((l for l in open(f) if not l.startswith("#")), delimiter="\t")
        for r in rows:
            h.write(f"{r['number']}.tsv\t{r['number']}\t{r.get('title') or ''}\t{r.get('source') or ''}\tx\n")
PYEOF
both "$W/c/src/captions.tsv" captions_all_numbering.tsv
ok "captions: only titles change, and only where a rule says so" '[ "$(cut -f1,2,4,5 "$W/c/src/captions.tsv" | md5sum)" = "$(cut -f1,2,4,5 "$W/c/out/captions_all_numbering.tsv" | md5sum)" ]'

# ---- (d) make_manuscript_folder.sh on a small results tree ---------------------------------------------------------
D=$W/d; Pp=$D/results/public_bats_csc/post/ALL; mkdir -p "$Pp/paper" "$Pp/excluded_bins/contigs_only/paper/work"
cp "$W/c/src/review.tsv" "$Pp/paper/Additional_file_15_Table_S15p.tsv"
cp "$W/c/src/s1_full.tsv" "$Pp/paper/Additional_file_1_Table_S1.columns.tsv"
printf 'run_accession\tn50_bp\nR1\t900\n' > "$Pp/paper/Additional_file_1_Table_S1.tsv"
printf 'run_accession\tn50_bp\nR1\t900\n' > "$Pp/excluded_bins/contigs_only/paper/Additional_file_1_Table_S1.tsv"
cp "$W/c/src/s1_readfree.tsv" "$Pp/excluded_bins/contigs_only/paper/work/S1_samples.columns.tsv"
{ printf 'file\tlabel\ttitle\tsource\tversion\n'
  awk -F'\t' '$1=="S12a" {print "Additional_file_12_Table_S12a.tsv\tAdditional file 12: Table S12a\t"$5"\t"$6"\tunchanged"}' $C/paper_numbering_patch9.tsv
  printf 'Additional_file_15_Table_S15p.tsv\tAdditional file 15: Table S15p\tMEGARes gene groups\tx\tunchanged\n'
} > "$Pp/paper/captions.tsv"
printf 'label\tsource\nBrucella\tpatch_8_list\n' > "$Pp/paper/Additional_file_12_Table_S12a.tsv"
M=$D/results/public_bats_csc/manuscript
# patch 45: the folder is also checked against the numbering files; this small tree holds three of their tables, so the
# build reads a numbering file of those three (scripts/csc/post/tests/test_numbering_45.sh tests the check itself)
mkdir -p "$D/conf"; printf "item\tkind\tadditional_file\tnumber\ttitle\tsource\nS1\tadditional\t1\tS1\tSamples\tS1_samples.tsv\nS12a\tadditional\t12\tS12a\tTaxa\tx.tsv\nS15p\tadditional\t15\tS15p\tMEGARes gene groups\tx.tsv\n" > "$D/conf/paper_numbering.tsv"
export NUMBERING_CONF=$D/conf
ok "the folder builds and its check passes" '(cd "$D" && PYTHON="$PY" bash "$TOP/$MMF" > "$D/log.txt" 2>&1) || { tail -5 "$D/log.txt"; cat "$M/wording_check.tsv" 2>/dev/null | head; false; }'
ok "the S12a caption in the folder reads 'of this study'" 'grep -q "taxa of this study:" "$M/captions/captions_ALL_paper.tsv"'
ok "S15p in the folder carries the curated wording" 'grep -q "kept the curated category" "$M/supplementary_tables/Additional_file_15/Additional_file_15_Table_S15p.tsv"'
ok "S1's column descriptions are the read-free ones" '! grep -q "^cell_equivalents" "$M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1.columns.tsv" && grep -q "^n50_bp" "$M/supplementary_tables/Additional_file_1/Additional_file_1_Table_S1.columns.tsv"'
ok "INDEX.tsv still names the source of every copy" 'grep -q "Additional_file_15_Table_S15p.tsv	results/public_bats_csc/post/ALL/paper/Additional_file_15_Table_S15p.tsv" "$M/INDEX.tsv"'
ok "wording_check.tsv is written and empty" '[ -f "$M/wording_check.tsv" ] && [ ! -s "$M/wording_check.tsv" ]'
printf 'sample\tnote\nX\tsee patch 99 of the pipeline\n' > "$Pp/paper/Additional_file_12_Table_S12zz.tsv"
printf 'Additional_file_12_Table_S12zz.tsv\tAdditional file 12: Table S12zz\tA new table\tx\tnew\n' >> "$Pp/paper/captions.tsv"
ok "a word no rule covers stops the build with exit 1" '! (cd "$D" && PYTHON="$PY" bash "$TOP/$MMF" > "$D/log2.txt" 2>&1)'
ok "and wording_check.tsv names the file and the word" 'grep -q "Additional_file_12_Table_S12zz.tsv	2	note	patch" "$M/wording_check.tsv"'

# ---- (e) the study column of the read-free S1 -------------------------------------------------------------------------
E1=$W/e/O; mkdir -p "$E1/stage3c_assembly" "$E1/stage3m_binning/all"
printf 'run_accession\tsample_id\tgroup\thost\tspecies\tstudy\nR1\tA1\tsample\tfruit\tbat one\tPRJNA739024\nR2\tA2\tsample\tinsect\tbat two\tPRJNA977964\n' > "$E1/sheet.tsv"
printf 'run_accession\tassembly_bp\tN50\nR1\t2500000\t900\nR2\t1500000\t800\n' > "$E1/stage3c_assembly/assembly_stats.tsv"
printf 'run_accession\thigh_quality_bins\tmedium_quality_bins\tlow_quality_bins\nR1\t1\t2\t0\n' > "$E1/stage3m_binning/all/summary.tsv"
printf '{"samples": ["R1", "R2"], "labels": {"fruit": "Fruit", "insect": "Insect"}}' > "$W/e/context.json"
printf 'sample\tcountry\treads_in\treads_hostfree\thuman_nuclear\thuman_mito\tread_pairs_raw\tbases_raw\tcontigs_ge_1500\nR1\tFI\t1000\t800\t1\t1\t500\t300000000\t40\nR2\tFI\t1000\t900\t0\t0\t500\t300000000\t30\n' > "$W/e/samples.tsv"
ok "the read-free S1 builds and takes its study" '(cd $P && "$PY" -I readfree_view.py s1 "$E1" "$W/e/context.json" "$W/e/samples.tsv" "$W/e/S1.tsv" && "$PY" -I s1_study_44.py "$E1/sheet.tsv" "$W/e/S1.tsv" "$W/e/S1.columns.tsv") > "$W/e/log.txt" 2>&1'
ok "a second run of the study step stops instead of adding the column twice" '! "$PY" -I $P/s1_study_44.py "$E1/sheet.tsv" "$W/e/S1.tsv" "$W/e/S1.columns.tsv" > /dev/null 2>&1'
ok "study is the column after run_accession" '[ "$(head -1 "$W/e/S1.tsv" | cut -f1-3)" = "$(printf "run_accession\tstudy\tsample_id")" ]'
ok "study carries the BioProject of each run" '[ "$(cut -f2 "$W/e/S1.tsv" | tail -n +2 | tr "\n" " ")" = "PRJNA739024 PRJNA977964 " ]'
ok "every other column is as before, in its order" '[ "$(cut -f1,3- "$W/e/S1.tsv" | head -1)" = "$(printf "run_accession\tsample_id\tgroup\thost\thost_group\tspecies\tcountry\tsample_type\traw_read_pairs\traw_bases_gbp\thost_share\thuman_share\thost_free_pairs\tassembly_size_mb\tn50_bp\tcontigs_ge_1500bp\tbins_high_quality\tbins_medium_quality\tbins_low_quality\tbins_analysis_set\tbinned")" ]'
ok "the column description names it, after run_accession" '[ "$(sed -n 3p "$W/e/S1.columns.tsv" | cut -f1)" = study ] && grep -q "BioProject" "$W/e/S1.columns.tsv"'
ok "its description passes the wording check after the copy" 'mkdir -p "$W/e/m"; copy "$W/e/S1.columns.tsv" "$W/e/m/Additional_file_1_Table_S1.columns.tsv"; check "$W/e/m"'
sed -i 's/\tPRJNA977964$/\t/' "$E1/sheet.tsv"
ok "a run without a study stops the step" '! (cd $P && "$PY" -I readfree_view.py s1 "$E1" "$W/e/context.json" "$W/e/samples.tsv" "$W/e/S1b.tsv" && "$PY" -I s1_study_44.py "$E1/sheet.tsv" "$W/e/S1b.tsv" "$W/e/S1b.columns.tsv") > "$W/e/log2.txt" 2>&1 && grep -q "1 run(s) without a study" "$W/e/log2.txt"'
SMK10E=$P/rules/p10e_contigs_only.smk
ok "post_xe_s1 runs the study step after readfree_view.py s1, with the sheet and the script as inputs" 'grep -q "study_script=f\"{POST}/s1_study_44.py\"" $SMK10E && grep -q "sheet=f\"{O}/sheet.tsv\"" $SMK10E && grep -q "python -I {input.study_script} {input.sheet} {output.s1} {output.columns}" $SMK10E'
ok "the rule file changes in post_xe_s1 only" '[ -z "$(git diff -U0 HEAD -- $SMK10E | grep "^@@" | grep -v "@@ rule post_xe_s1:$")" ]'

# ---- (f) the patch ------------------------------------------------------------------------------------------------------
ok "the patch changes no file but make_manuscript_folder.sh and p10e_contigs_only.smk" '[ -z "$(git diff --name-only HEAD -- . ":(exclude)$MMF" ":(exclude)$SMK10E" ":(exclude)*wording_44*" ":(exclude)*_44.py" ":(exclude)docs/csc/post/p44*")" ]'
ok "the patch adds no rule and no Snakemake file" '[ -z "$(git status --porcelain -- "$P/rules" scripts/csc/Snakefile_post | grep -v "M $SMK10E")" ]'

echo; [ $fail -eq 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }

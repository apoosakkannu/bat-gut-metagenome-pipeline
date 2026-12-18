#!/usr/bin/env bash
# Patch 45 (the numbered tables of patches 37 to 43 in the manuscript folder): standard library, no CSC file, no network.
#   (a) numbering_45.py numbered: every row of every numbering file, less the replaced tables
#   (b) make_manuscript_folder.sh on a small results tree holding every table of patches 37 to 42 in its paper_NN/
#       folder: all of them copied with their captions, S17k (copied by a target of its own, no captions.tsv row)
#       included with the numbering file's caption, and the numbering check passes
#   (c) the numbering check fails, naming the table, when a numbered table is missing or has no caption
#   (d) the S5 host_group description: reported when it names the bird hosts, reworded by the copy
#   (e) the S12bk caption after patch 43 no longer describes a panel B
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
N=$P/numbering_45.py
S=$P/wording_44.py
C=config/csc/post
MMF=$P/make_manuscript_folder.sh
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

# ---- (a) the numbered tables ------------------------------------------------------------------------------------------
"$PY" -I $N numbered > "$W/numbered.txt"
rows=$(cat $C/paper_numbering*.tsv | grep -v '^#' | awk -F'\t' '$2=="table" || $2=="additional"' | wc -l)
repl=$(cat $C/replaced_tables_*.tsv | grep -v '^#' | awk -F'\t' 'NF>1 && $1!="additional_file"' | wc -l)
ok "one name per numbering row, less the $repl replaced tables" '[ "$(wc -l < "$W/numbered.txt")" -eq $((rows - repl)) ]'
ok "the tables of patches 37 to 42 are numbered" 'for t in S16d S16p S17f S17k S17l S17r S17s S17v S14s S14y S14z S14af S14ag S14ah S14ai S12bl S12bm; do grep -q "_Table_$t.tsv$" "$W/numbered.txt" || exit 1; done'
ok "a replaced table is not" '! grep -q "_Table_S12ao.tsv$\|_Table_S12be.tsv$" "$W/numbered.txt"'
ok "main tables and gzip tables keep their names" 'grep -qx Table_1.tsv "$W/numbered.txt" && grep -qx Additional_file_5_Table_S5c.tsv.gz "$W/numbered.txt"'

# ---- (b) the folder on a small results tree ----------------------------------------------------------------------------
D=$W/b; Pp=$D/results/public_bats_csc/post/ALL; M=$D/results/public_bats_csc/manuscript
mkdir -p "$D/conf" "$Pp/excluded_bins/contigs_only/paper/work"
cp $C/paper_numbering_patch3[7-9]*.tsv $C/paper_numbering_patch4[0-2].tsv "$D/conf/"
printf 'item\tkind\tadditional_file\tnumber\ttitle\tsource\nS1\tadditional\t1\tS1\tSamples\tS1_samples.tsv\n' > "$D/conf/paper_numbering.tsv"
printf 'run_accession\tstudy\nR1\tPRJNA1\n' > "$Pp/excluded_bins/contigs_only/paper/Additional_file_1_Table_S1.tsv"
printf 'column\tdescription\tsource\nrun_accession\tRun.\tsample sheet\n' > "$Pp/excluded_bins/contigs_only/paper/work/S1_samples.columns.tsv"
# every numbered table of patches 37 to 42 in its patch folder, with that folder's captions.tsv as the rules write it
"$PY" - "$Pp" "$D/conf" <<'PYEOF'
import csv, glob, os, sys
out, conf = sys.argv[1], sys.argv[2]
folder = {"37": "plant_check_37/paper_37", "38": "vfdb_categories_38/paper_38", "38b": "vfdb_secretion_38b/paper_38b",
          "38c": "vfdb_effectors_38c/paper_38c", "39": "pathogen_per_animal_39/paper_39",
          "40": "plant_combined_40/paper_40", "41": "ams_trees_41/paper_41", "42": "lens_flag_bins_42/paper_42"}
for f in sorted(glob.glob(f"{conf}/paper_numbering_patch*.tsv")):
    p = os.path.basename(f)[len("paper_numbering_patch"):-4]
    d = os.path.join(out, folder[p]); os.makedirs(d, exist_ok=True)
    rows = list(csv.DictReader((l for l in open(f) if not l.startswith("#")), delimiter="\t"))
    caps = []
    for r in rows:
        name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
        open(f"{d}/{name}", "w").write(f"animal\tvalue\nA1\t{r['number']}\n")
        if r.get("target", "") != "post_plant_aod_candidates_37":  # S17k: its own target, no captions.tsv row
            caps.append((name, f"Additional file {r['additional_file']}: Table {r['number']}", r["title"], "x", "x"))
    with open(f"{d}/captions.tsv", "w") as h:
        h.write("file\tlabel\ttitle\tsource\tversion\n")
        for c in caps:
            h.write("\t".join(c) + "\n")
PYEOF
build() { (cd "$D" && NUMBERING_CONF="$D/conf" PYTHON="$PY" bash "$TOP/$MMF" > "$D/log.txt" 2>&1); }
n37_42=$(cat "$D"/conf/paper_numbering_patch*.tsv | grep -v '^#' | awk -F'\t' '$2=="additional"' | wc -l)
ok "the folder builds and both checks pass" 'build || { tail -15 "$D/log.txt"; false; }'
ok "all $n37_42 tables of patches 37 to 42 are in the folder" '[ "$(find "$M/supplementary_tables" -name "Additional_file_1[2467]_Table_S1[2467]*.tsv" | wc -l)" -eq "$n37_42" ]'
ok "S14ag, S14ah, S14ai, S12bl and S12bm among them" 'for f in 14/Additional_file_14_Table_S14ag 14/Additional_file_14_Table_S14ah 14/Additional_file_14_Table_S14ai 12/Additional_file_12_Table_S12bl 12/Additional_file_12_Table_S12bm; do [ -f "$M/supplementary_tables/Additional_file_$f.tsv" ] || exit 1; done'
ok "each patch folder's captions are in the folder" 'for c in plant_check_37_paper_37 vfdb_categories_38_paper_38 vfdb_secretion_38b_paper_38b vfdb_effectors_38c_paper_38c pathogen_per_animal_39_paper_39 plant_combined_40_paper_40 ams_trees_41_paper_41 lens_flag_bins_42_paper_42; do [ -f "$M/captions/captions_$c.tsv" ] || exit 1; done'
ok "S17k is copied although its folder's captions.tsv does not list it" '[ -f "$M/supplementary_tables/Additional_file_17/Additional_file_17_Table_S17k.tsv" ] && ! grep -q "not numbered any more.*S17k" "$D/log.txt"'
# (S1 is there too only because this small tree has no patch 6 paper/captions.tsv, which lists it on CSC)
ok "and takes its caption from the numbering file" '[ "$(cut -f1 "$M/captions/captions_numbering_only.tsv" | tail -n +2 | grep -v Table_S1.tsv)" = Additional_file_17_Table_S17k.tsv ] && grep -qP "^Additional_file_17_Table_S17k.tsv\tAdditional file 17: Table S17k\tGibbsiella and Brenneria" "$M/captions/captions_numbering_only.tsv"'
ok "numbering_check.tsv lists every numbered table as present and captioned" '[ "$(tail -n +2 "$M/numbering_check.tsv" | awk -F"\t" "\$4==\"yes\" && \$5==\"yes\"" | wc -l)" -eq $((n37_42 + 1)) ] && ! grep -q MISSING "$M/numbering_check.tsv"'
ok "the captions of patches 37 to 42 pass the wording check" '[ ! -s "$M/wording_check.tsv" ]'
ok "a table no numbering file names and no captions.tsv lists is still left out" 'printf "a\n" > "$Pp/plant_combined_40/paper_40/Additional_file_16_Table_S16zz.tsv"; build; [ ! -e "$M/supplementary_tables/Additional_file_16/Additional_file_16_Table_S16zz.tsv" ] && grep -q "not numbered any more.*S16zz" "$D/log.txt"'
rm -f "$Pp/plant_combined_40/paper_40/Additional_file_16_Table_S16zz.tsv"

# ---- (c) the check fails on a missing table or caption -------------------------------------------------------------------
mv "$Pp/lens_flag_bins_42/paper_42/Additional_file_14_Table_S14ah.tsv" "$W/S14ah.tsv"
ok "a numbered table missing from the folder stops the build" '! build'
ok "numbering_check.tsv names it" 'grep -qP "^S14ah\tsupplementary_tables/Additional_file_14/Additional_file_14_Table_S14ah.tsv\tpaper_numbering_patch42.tsv\tMISSING\t" "$M/numbering_check.tsv"'
ok "the log names it too" 'grep -q "S14ah" "$D/log.txt" && grep -q "numbering check: 1 numbered table" "$D/log.txt"'
ok "the earlier copy went to _old_copies, not counted as present" '[ -f "$M/_old_copies/supplementary_tables/Additional_file_14/Additional_file_14_Table_S14ah.tsv" ]'
mv "$W/S14ah.tsv" "$Pp/lens_flag_bins_42/paper_42/Additional_file_14_Table_S14ah.tsv"
ok "back in place, the build passes again" 'build'
cp "$Pp/pathogen_per_animal_39/paper_39/captions.tsv" "$W/cap39.tsv"
grep -v "S12bm" "$W/cap39.tsv" > "$Pp/pathogen_per_animal_39/paper_39/captions.tsv"
ok "a table whose caption row is gone is still copied, with the numbering caption" 'build && grep -q "Additional_file_12_Table_S12bm.tsv" "$M/captions/captions_numbering_only.tsv"'
cp "$W/cap39.tsv" "$Pp/pathogen_per_animal_39/paper_39/captions.tsv"
ok "a later build with the caption row back drops captions_numbering_only.tsv's S12bm row" 'build && ! grep -q S12bm "$M/captions/captions_numbering_only.tsv"'
ok "check alone: a caption-less folder fails" 'mkdir -p "$W/c/supplementary_tables/Additional_file_12" "$W/c/captions"; printf "x\n" > "$W/c/supplementary_tables/Additional_file_12/Additional_file_12_Table_S12bl.tsv"; ! NUMBERING_CONF="$D/conf" "$PY" -I $N check "$W/c" > "$W/c.tsv" 2>/dev/null && grep -qP "^S12bl\t.*\tyes\tMISSING$" "$W/c.tsv"'

# ---- (d) S5 host_group ------------------------------------------------------------------------------------------------------
mkdir -p "$W/d/raw" "$W/d/out" "$W/d/out2"
grep -o '"host_group": ("Host group: [^"]*"' workflow/scripts/supplement_s5.py | sed 's/.*("//; s/"$//' > "$W/d/first.txt"
grep -P '^supplement_s5.py\t    "host_group"' $C/substitutions_6_tables.tsv | cut -f3 | grep -o '("Host group[^"]*"' | sed 's/^("//; s/"$//' > "$W/d/sub.txt"
ok "the two shipped host_group descriptions were found" '[ -s "$W/d/first.txt" ] && [ -s "$W/d/sub.txt" ]'
printf 'table\tcolumn\tdescription\tsource\nS5a_bin_function.tsv\thost_group\t%s\tbft\nS5a_bin_function.tsv\thost\tHost species as written on the sample sheet.\tbft\nS5c_ko_matrix.tsv.gz\thost_group\tHost group, as in S5a.\tbft\n' "$(cat "$W/d/first.txt")" > "$W/d/raw/Additional_file_5_columns.tsv"
ok "the check reports the bird hosts in S5's host_group description" '! "$PY" -I $S check "$W/d/raw" > "$W/d/hits.tsv" 2>/dev/null && grep -qiP "\tdescription\tmallard\t" "$W/d/hits.tsv"'
"$PY" -I $S copy "$W/d/raw/Additional_file_5_columns.tsv" "$W/d/out/Additional_file_5_columns.tsv"
ok "after the copy it reads the diet group and passes" 'grep -qP "^S5a_bin_function.tsv\thost_group\tHost group: the diet group of the animal, as in Table S1 \(column host_group\)\.\t" "$W/d/out/Additional_file_5_columns.tsv" && "$PY" -I $S check "$W/d/out" > /dev/null 2>&1'
ok "no other row changes" '[ "$(grep -v "^S5a_bin_function.tsv	host_group" "$W/d/raw/Additional_file_5_columns.tsv" | md5sum)" = "$(grep -v "^S5a_bin_function.tsv	host_group" "$W/d/out/Additional_file_5_columns.tsv" | md5sum)" ]'
printf 'table\tcolumn\tdescription\tsource\nS5a_bin_function.tsv\thost_group\t%s\tbft\n' "$(cat "$W/d/sub.txt")" > "$W/d/raw/sub_columns.tsv"
"$PY" -I $S copy "$W/d/raw/sub_columns.tsv" "$W/d/out2/Additional_file_5_columns.tsv"
ok "patch 6's substituted description becomes the same sentence" '[ "$(cut -f3 "$W/d/out2/Additional_file_5_columns.tsv" | tail -1)" = "Host group: the diet group of the animal, as in Table S1 (column host_group)." ]'
ok "the bird-host check reads host_group rows of column-description files only" 'mkdir -p "$W/d/neg"; printf "sample\tnote\nX\tmallard\n" > "$W/d/neg/Additional_file_12_Table_S12a.tsv"; printf "table\tcolumn\tdescription\tsource\nS\thost\tmallard host\tx\n" > "$W/d/neg/Additional_file_4_columns.tsv"; "$PY" -I $S check "$W/d/neg" > /dev/null 2>&1'

# ---- (e) the S12bk caption after patch 43 ---------------------------------------------------------------------------------
mkdir -p "$W/e"
{ printf 'file\tlabel\ttitle\tsource\tversion\n'; awk -F'\t' '$1=="S12bk" {print "Additional_file_12_Table_S12bk.tsv\tAdditional file 12: Table S12bk\t"$5"\tx\tx"}' $C/paper_numbering_patch33.tsv; } > "$W/e/raw.tsv"
"$PY" -I $S copy "$W/e/raw.tsv" "$W/e/captions_figures_32_paper_33.tsv"
ok "the S12bk caption as written describes a panel B" 'grep -q "Panel B" "$W/e/raw.tsv"'
ok "after the copy: no panel, the drawn rows and the rows kept for reference" '! grep -q "Panel" "$W/e/captions_figures_32_paper_33.tsv" && grep -q "Plotted in Figure 2 (row_type share)" "$W/e/captions_figures_32_paper_33.tsv" && grep -q "Not drawn in Figure 2, kept for reference: per diet and call" "$W/e/captions_figures_32_paper_33.tsv"'

# ---- the patch ----------------------------------------------------------------------------------------------------------------
ok "make_manuscript_folder.sh reads every paper folder of patches 37 to 42" 'for d in plant_check_37/paper_37 vfdb_categories_38/paper_38 vfdb_secretion_38b/paper_38b vfdb_effectors_38c/paper_38c pathogen_per_animal_39/paper_39 plant_combined_40/paper_40 ams_trees_41/paper_41 lens_flag_bins_42/paper_42; do grep -q "\$P/$d" $MMF || exit 1; done'
ok "those folders are the ones the rule files write" 'for d in plant_check_37:paper_37 vfdb_categories_38:paper_38 vfdb_secretion_38b:paper_38b vfdb_effectors_38c:paper_38c pathogen_per_animal_39:paper_39 plant_combined_40:paper_40 ams_trees_41:paper_41 lens_flag_bins_42:paper_42; do grep -rq "{O}/${d%%:*}\"" $P/rules/ && grep -rq "}/${d##*:}\"" $P/rules/ || exit 1; done'
ok "no rule, Snakefile or pipeline source changes" '[ -z "$(git status --porcelain -- $P/rules scripts/csc/Snakefile_post workflow config/config.yaml $C/paper_numbering* $C/megares_curation_review.tsv)" ]'

echo; [ $fail -eq 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }

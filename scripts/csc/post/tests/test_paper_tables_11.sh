#!/usr/bin/env bash
# scripts/csc/post/paper_tables_11.py on a small built tree (lens, flag_genera) and on the repository's own sheet and
# docs (methods). Standard library, nothing downloaded, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/paper_tables_11.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
val() { awk -F'\t' -v k="$2" -v c="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==k{print $h[c]}' "$1"; }
SET='{"lens_filter":{"plant":"all","human":"commensal","animal":"commensal","shared":"all"},"bin_flag":{"min_diagnostic_hits":3,"genera":{"plant":["Pantoea"],"human":["Escherichia"],"animal":["Escherichia"]}},"min_reference_length":{"vfdb":450,"victors":450,"ecoli_vf":450}}'

# Sheet: A1 fruit, A2 nectar (both plant), A3 insect. Runs keyed by sample (CSC post tables).
printf 'sample\truns\tstudy\tspecies\tdiet\nA1\tA1\tP1\tsp1\tfruit\nA2\tA2\tP1\tsp2\tnectar\nA3\tA3\tP2\tsp3\tinsect\n' > "$W"/samples.tsv
# S4: A1 bin.1 high bacterial, A1 bin.2 low (not analysis), A2 bin.1 analysis, A3 bin.1 analysis, A3 bin.2 not bacterial,
# A3 bin.3 analysis but left out.
{ printf 'bin_id\trun_accession\tbin\tquality\tgtdb_genus\tgtdb_species\teukaryotic_flag\tbacterial\tanalysis_set\n'
  printf 'A1__bin.1\tA1\tbin.1\thigh\tPantoea\tPantoea agglomerans\tno\tyes\tyes\n'
  printf 'A1__bin.2\tA1\tbin.2\tlow\tX\t\tnot_assessed\tyes\tno\n'
  printf 'A2__bin.1\tA2\tbin.1\tmedium\tEscherichia\tEscherichia coli\tno\tyes\tyes\n'
  printf 'A3__bin.1\tA3\tbin.1\thigh\tEscherichia\tEscherichia coli\tno\tyes\tyes\n'
  printf 'A3__bin.2\tA3\tbin.2\thigh\t\t\tno\tno\tyes\n'
  printf 'A3__bin.3\tA3\tbin.3\thigh\tBradyrhizobium\t\tno\tyes\tyes\n'
  printf 'A3__bin.4\tA3\tbin.4\tmedium\tPseudomonas\t\tyes\tno\tyes\n'; } > "$W"/S4.tsv
printf 'bin_id\ttaxon\nA3__bin.3\tBradyrhizobium\n' > "$W"/excluded.tsv
H='run_accession\tsample_id\thost_group\tbin\tkraken2_majority_genus\tquality'
for sc in "" bacterial_; do for l in human animal plant shared; do H="$H\t${sc}${l}_diagnostic_hits\t${sc}${l}_commensal_diagnostic_hits"; done; H="$H\t${sc}lens_flag"; done
H="$H\tvfdb_hits\tvictors_hits\tecoli_vf_hits"
row() { printf '%s\t%s\tall\t%s\t%s\thigh' "$1" "$1" "$2" "$3"; shift 3; printf '\t%s' "$@"; printf '\n'; }
{ printf "$H\n"
  #   run bin  genus        | all scope: hd hc ad ac pd pc sd sc flag | bacterial scope ... flag | vfdb victors ecoli
  row A1 bin.1 Pantoea      0 0 0 0 5 5 0 0 plant     0 0 0 0 4 4 0 0 plant     2 1 0
  row A1 bin.2 X            9 9 9 9 0 0 0 0 ""        0 0 0 0 0 0 0 0 ""        9 9 9
  row A2 bin.1 Escherichia  1 4 2 5 0 0 0 0 "animal;human" 1 3 2 3 0 0 0 0 "animal;human" 3 0 7
  row A3 bin.1 Escherichia  0 1 0 1 0 0 0 0 ""        0 1 0 1 0 0 0 0 ""        0 2 1
  row A3 bin.2 ""           0 0 0 0 0 0 0 0 ""        0 0 0 0 0 0 0 0 ""        5 0 0
  row A3 bin.3 Bradyrhizobium 0 0 0 0 0 0 0 0 ""      0 0 0 0 0 0 0 0 ""        4 0 0
  row A3 bin.4 Pseudomonas  0 0 0 0 9 9 0 0 plant     0 0 0 0 9 9 0 0 plant     6 0 0; } > "$W"/by_bin.tsv
{ printf 'run_accession\tcontig\tbin\tvfdb_genes\tvictors_genes\tecoli_vf_genes\n'
  printf 'A1\tc1\tbin.1\tgA;gB\t\t\n'
  printf 'A2\tc2\tbin.1\tgB;gC\t\tx1\n'
  printf 'A1\tc3\tbin.2\tgZ\t\t\n'
  printf 'A3\tc4\tbin.3\tgY\t\t\n'; } > "$W"/contigs.tsv
mkdir -p "$W"/out
$PY -I $S lens "$W"/by_bin.tsv "$W"/contigs.tsv "$W"/S4.tsv "$W"/excluded.tsv "$W"/samples.tsv "$SET" "$W"/out > "$W"/lens.log
D="$W"/out/lens_by_diet.tsv
ok "S14g keeps the 3 analysed bacterial bins, not low / not bacterial / eukaryotic / left out" "[ \$(tail -n +2 $W/out/lens_by_bin.tsv | wc -l) = 3 ]"
ok "fruit and nectar merged: plant has 2 bins" "[ \$(val $D plant bins) = 2 ]"
ok "plant VFDB hits 2+3" "[ \$(val $D plant vfdb_hits) = 5 ]"
ok "plant distinct VFDB genes gA gB gC" "[ \$(val $D plant vfdb_genes) = 3 ]"
ok "human diagnostic reads the commensal column (4)" "[ \$(val $D plant human_diagnostic_hits) = 4 ]"
ok "bacterial animal diagnostic (3)" "[ \$(val $D plant bacterial_animal_diagnostic_hits) = 3 ]"
ok "bins flagged plant 1, human 1" "[ \$(val $D plant bins_flagged_plant) = 1 ] && [ \$(val $D plant bins_flagged_human) = 1 ]"
ok "insect: 1 bin, 0 VFDB hits, 1 bin flagged any = 0" "[ \$(val $D insect bins) = 1 ] && [ \$(val $D insect vfdb_hits) = 0 ] && [ \$(val $D insect bins_flagged_any) = 0 ]"
ok "row all: 3 bins, 3 distinct VFDB genes" "[ \$(val $D all bins) = 3 ] && [ \$(val $D all vfdb_genes) = 3 ]"
ok "log counts per quality (2 high + 1 medium) and the flagged bin apart (flagged_non_bacterial: no GTDB-Tk Bacteria call in the fixture)" "grep -q '(2 high + 1 medium)' $W/lens.log && grep -q \"'flagged_non_bacterial': 1\" $W/lens.log"
# Distinct genes can never exceed hits: a contig list naming more genes than the bin's hits stops.
sed 's/^A1\tc1\tbin.1\tgA;gB/A1\tc1\tbin.1\tgA;gB;gD;gE;gF/' "$W"/contigs.tsv > "$W"/contigs_bad.tsv
ok "more distinct genes than hits stops" "! $PY -I $S lens $W/by_bin.tsv $W/contigs_bad.tsv $W/S4.tsv $W/excluded.tsv $W/samples.tsv '$SET' $W/out 2>/dev/null"
# Bacteria-only layer: every lens column with a _bacteria_only twin -> S14h gets the _bacteria_only columns.
$PY -I - "$W" <<'PYEOF'
import csv, sys
w = sys.argv[1]
def twin(src, dst, start, zero):
    rows = list(csv.reader(open(src), delimiter="\t"))
    h = rows[0]
    extra = h[start:]
    with open(dst, "w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(h + [c + "_bacteria_only" for c in extra])
        for r in rows[1:]:
            out.writerow(r + [("0" if v.isdigit() else v) if zero else "" for v in r[start:]])
twin(f"{w}/by_bin.tsv", f"{w}/by_bin_bo.tsv", 6, True)
twin(f"{w}/contigs.tsv", f"{w}/contigs_bo.tsv", 3, False)
PYEOF
mkdir -p "$W"/bo
$PY -I $S lens "$W"/by_bin_bo.tsv "$W"/contigs_bo.tsv "$W"/S4.tsv "$W"/excluded.tsv "$W"/samples.tsv "$SET" "$W"/bo > /dev/null
ok "bacteria-only layer: plant vfdb_hits_bacteria_only = 0, all-contig layer unchanged (5)" "[ \$(val $W/bo/lens_by_diet.tsv plant vfdb_hits_bacteria_only) = 0 ] && [ \$(val $W/bo/lens_by_diet.tsv plant vfdb_hits) = 5 ]"
# A missing analysed bin in the lens table stops.
grep -v "^A3	A3	all	bin.1" "$W"/by_bin.tsv > "$W"/by_bin_miss.tsv
ok "an analysed bin without a lens row stops" "! $PY -I $S lens $W/by_bin_miss.tsv $W/contigs.tsv $W/S4.tsv $W/excluded.tsv $W/samples.tsv '$SET' $W/out 2>/dev/null"

$PY -I $S flag_genera "$SET" "$W"/out/flag_genera.tsv > /dev/null
ok "S14i: 3 genus rows with min 3 and 450 bp" "[ \$(tail -n +2 $W/out/flag_genera.tsv | wc -l) = 3 ] && awk -F'\t' 'NR>1 && (\$4!=3 || \$6!=450){exit 1}' $W/out/flag_genera.tsv"

# Methods on the repository's own files; post set = every sheet sample except the left-out run.
awk -F'\t' 'NR>1 && $34!="yes"{print $1}' config/csc/samples.tsv > "$W"/post.txt
mkdir -p "$W"/m
$PY -I $S methods config/csc/samples.tsv config/csc/left_out_runs.tsv docs/csc/batches_DG_check/batches_DG_check.tsv \
  docs/csc/host_genomes.tsv config/csc/tool_modules.tsv config/csc/post/methods_software_11.tsv "$W"/post.txt "$W"/m > "$W"/m.log
ok "S18a: eight studies, 270 animals analysed" "[ \$(tail -n +2 $W/m/studies.tsv | wc -l) = 8 ] && [ \$(awk -F'\t' 'NR>1{s+=\$6}END{print s}' $W/m/studies.tsv) = 270 ]"
ok "S18b: the after-start run is listed" "grep -q 'ERR15951188' $W/m/left_out_runs.tsv"
ok "S18b: batch D runs listed" "grep -q 'PRJNA1012124' $W/m/left_out_runs.tsv"
ok "S18c: fastp 1.3.6, Kraken2 2.17.2 + PlusPF, geNomad 1.13.0 v1.9, skani, FastTree" "grep -q '^fastp	1.3.6' $W/m/software.tsv && grep -q '^Kraken2	2.17.2.*PlusPF 2026-02-26' $W/m/software.tsv && grep -q '^geNomad	1.13.0.*v1.9' $W/m/software.tsv && grep -q '^skani	0.4.0' $W/m/software.tsv && grep -q '^FastTree	2.1.11' $W/m/software.tsv"
ok "S18c: no KMA, no ARGs-OAP, no 'first manuscript'" "! grep -q -i -E '^(KMA|ARGs-OAP)	|first manuscript' $W/m/software.tsv"
ok "S18c: a module version that differs from tool_modules.tsv stops" "sed 's/^fastp	1.3.6/fastp	9.9/' config/csc/post/methods_software_11.tsv > $W/sw_bad.tsv; ! $PY -I $S methods config/csc/samples.tsv config/csc/left_out_runs.tsv docs/csc/batches_DG_check/batches_DG_check.tsv docs/csc/host_genomes.tsv config/csc/tool_modules.tsv $W/sw_bad.tsv $W/post.txt $W/m 2>/dev/null"
ok "S18e: 36 species" "[ \$(tail -n +2 $W/m/species_diet.tsv | wc -l) = 36 ]"
ok "S18d: host genome rows" "[ \$(tail -n +2 $W/m/host_genomes.tsv | wc -l) -ge 30 ]"
[ $fail = 0 ] && echo "all checks passed" || { echo "some checks FAILED"; exit 1; }

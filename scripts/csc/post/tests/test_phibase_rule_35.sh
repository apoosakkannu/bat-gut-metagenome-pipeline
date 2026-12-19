#!/usr/bin/env bash
# Patch 35 (the PHI-base hit rule of the lens) on built inputs: standard library, no CSC file, no network.
#   (a) the rule itself: virulence_lens.py's phibase_hit() and phibase_rule_35.py's passes() on designed DIAMOND rows,
#       and virulence_lens.py without the setting is the rule before patch 35
#   (b) phibase_rule_35.py counts on a built stage3f tree, binning folder, PHI-base FASTA, metadata, taxonomy and
#       gut-relative table: the rows under every rule, against expected numbers, and the plant-diagnostic genes
#   (c) phibase_rule_35.py diets on built lens tables: medians, quartiles, the Kruskal-Wallis rows and Anbu's check
#   (d) the shipped rule files, numbering, S18h row and manuscript folder
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
C=config/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- (a) the rule --------------------------------------------------------------------------------------------------
# DIAMOND columns: qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore
cat > "$W"/rule.py <<'PYR'
import ast, importlib.util, sys
src = open(sys.argv[1]).read()
fn = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "phibase_hit")
spec = importlib.util.spec_from_file_location("r35", sys.argv[2]); r35 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r35)
rows = {"exact70": "q_1 P1 80.0 70 300 100 1 70 1 70 0 1",      # alignment 70 of 100: main yes, check yes
        "gap": "q_1 P1 85.0 72 300 100 1 72 1 65 0 1",          # alignment 72 (gaps), span 65: main yes, span no
        "short": "q_1 P1 90.0 45 300 60 1 45 1 45 0 1",          # 45 of 60 aa: main yes, check no (< 60 aa)
        "long": "q_1 P1 90.0 65 300 200 1 65 1 65 0 1",         # 65 of 200: main no, check yes
        "id79": "q_1 P1 79.9 100 300 100 1 100 1 100 0 1"}      # identity below 80: neither
rules = {"new": {"min_identity": 80, "min_aln": 0, "min_reference_fraction": 0.7, "reference_fraction_of": "alignment"},
         "current": {"min_identity": 80, "min_aln": 60, "min_reference_fraction": 0, "reference_fraction_of": "alignment"},
         "span": {"min_identity": 80, "min_aln": 0, "min_reference_fraction": 0.7, "reference_fraction_of": "span"},
         "default": {}}
out = []
for name, r in rules.items():
    g = {"MIN_IDENTITY": float(r.get("min_identity", 80.0)), "MIN_ALN": int(r.get("min_aln", 60)),
         "MIN_REF_FRACTION": float(r.get("min_reference_fraction", 0)),
         "REF_FRACTION_OF": r.get("reference_fraction_of", "alignment")}
    exec(compile(ast.Module([fn], []), "phibase_hit", "exec"), g)
    for k, line in rows.items():
        f = line.split()
        lens = g["phibase_hit"](f)
        mine = r35.passes(f, {"min_identity": 80, "min_aln": 60, **r}) if name == "default" else r35.passes(f, r)
        out.append(f"{name} {k} {'yes' if lens else 'no'} {'same' if lens == mine else 'DIFFERENT'}")
print("\n".join(out))
PYR
$PY -I "$W"/rule.py $P/virulence_lens_35.py $P/phibase_rule_35.py > "$W"/rule.txt
r() { awk -v a="$1" -v b="$2" '$1==a && $2==b {print $3}' "$W"/rule.txt; }
ok "new rule: 70 % of the reference counts as the alignment length over slen, gaps included (Anbu's awk)" \
  '[ "$(r new exact70)" = yes ] && [ "$(r new gap)" = yes ] && [ "$(r new short)" = yes ] && [ "$(r new long)" = no ] && [ "$(r new id79)" = no ]'
ok "current rule: >= 60 aa at >= 80 %, whatever the reference length" \
  '[ "$(r current short)" = no ] && [ "$(r current long)" = yes ] && [ "$(r current exact70)" = yes ] && [ "$(r current id79)" = no ]'
ok "span variant: (send - sstart + 1) / slen, so a gapped alignment can pass on length and fail on span" \
  '[ "$(r span gap)" = no ] && [ "$(r new gap)" = yes ]'
ok "virulence_lens_35.py without phibase_hit_rule is the current rule" \
  '[ "$(r default short)" = no ] && [ "$(r default long)" = yes ] && [ "$(r default id79)" = no ]'
ok "virulence_lens_35.py and phibase_rule_35.py give the same answer on every row and rule" '! grep -q DIFFERENT "$W"/rule.txt'
ok "the first manuscript's virulence_lens.py is not touched, and the copy differs from it only by the rule and its notes" \
  '! grep -q phibase_hit_rule workflow/scripts/virulence_lens.py \
   && [ "$(diff workflow/scripts/virulence_lens.py $P/virulence_lens_35.py | grep "^<" | grep -vcE "MIN_IDENTITY, MIN_ALN = 80.0, 60|float\(f\[2\]\) < MIN_IDENTITY or int\(f\[3\]\) < MIN_ALN|sys.path.insert\(0, os.path.dirname|^< \"\"\"Stage 3f, host lens:|^< Thresholds are the Stage 3f")" = 0 ] \
   && grep -q "must be alignment or span" $P/virulence_lens_35.py'

# ---- (b) counts ----------------------------------------------------------------------------------------------------
mkdir -p "$W"/tax "$W"/s3f/runs/R1/phibase_genes "$W"/s3f/runs/R2/phibase_genes "$W"/bins/runs/R1/refined_bins "$W"/bins/runs/R2/refined_bins
nd() { printf '%s\t|\t%s\t|\t%s\t|\n' "$@"; }
{ nd 1 1 "no rank"; nd 2 1 superkingdom; nd 1224 2 phylum; nd 551 1224 genus; nd 552 551 species
  nd 4751 1 kingdom; nd 5506 4751 genus; nd 5518 5506 species; } > "$W"/tax/nodes.dmp
nm() { printf '%s\t|\t%s\t|\t\t|\tscientific name\t|\n' "$@"; }
{ nm 1 root; nm 2 Bacteria; nm 1224 Pseudomonadota; nm 551 Erwinia; nm 552 "Erwinia amylovora"
  nm 4751 Fungi; nm 5506 Fusarium; nm 5518 "Fusarium graminearum"; } > "$W"/tax/names.dmp
{ printf '>P1#PHI:1#hrpN#552#Erwinia amylovora#reduced_virulence\nMA\n'
  printf '>P2#PHI:2#dspE#552#Erwinia amylovora#reduced_virulence\nMA\n'
  printf '>P3#PHI:3#fgb1#5518#Fusarium graminearum#reduced_virulence\nMA\n'
  printf '>P4#PHI:4#eae#562#Escherichia coli#reduced_virulence\nMA\n'; } > "$W"/phi.faa
{ printf 'protein_id\thost_groups\thost_type\n'
  printf 'P1\teudicots\tplant\nP2\teudicots\tplant\nP3\tmonocots\tplant\nP4\tprimates\tanimal\n'; } > "$W"/phi_meta.tsv
printf 'P2#PHI:2#dspE#552#Erwinia amylovora#reduced_virulence\tecoli_k12|b0001\t90\n' > "$W"/gutrel.tsv
# R1: c1 is bin.1 (Pantoea), c2 is on no bin; R2: c9 is bin.1 (Erwinia)
printf '>c1\nACGT\n' > "$W"/bins/runs/R1/refined_bins/bin.1.fa
printf '>c9\nACGT\n' > "$W"/bins/runs/R2/refined_bins/bin.1.fa
{ printf 'bin_id\trun_accession\tbin\tgtdb_genus\n'; printf 'R1__bin.1\tR1\tbin.1\tPantoea\nR2__bin.1\tR2\tbin.1\tErwinia\n'; } > "$W"/lens_by_bin.tsv
h() { printf '%s\t%s\t%s\t%s\t300\t%s\t1\t%s\t%s\t%s\t1e-30\t200\n' "$@"; }
#      query  ref  pid  len slen qend sstart send
{ h c1_1 P1 90 100 120 100 1 100      # A  main yes, check yes, span yes, 80 % yes
  h c2_1 P1 85 45 60 45 1 45          # B  main yes (45 >= 42), check no (< 60 aa), span yes, 80 % no (45 < 48)
  h c1_2 P1 85 70 200 70 1 70         # C  main no, check yes
  h c1_3 P2 95 100 110 100 1 100      # D  both (P2 has a gut-relative homolog: not diagnostic)
  h c2_2 P3 82 90 100 90 1 60         # E  main yes (90 >= 70), span no (60 < 70), check yes, 80 % yes
  h c1_4 P1 75 100 100 100 1 100      # F  neither (identity 75)
  h c2_3 P4 90 100 100 100 1 100      # G  both (a human-lens protein)
} | gzip > "$W"/s3f/runs/R1/phibase_genes/hits.tsv.gz
h c9_1 P1 90 100 100 100 1 100 | gzip > "$W"/s3f/runs/R2/phibase_genes/hits.tsv.gz   # H  both, on an Erwinia bin
printf 'R1\nR2\n' > "$W"/runs
CSET='{"taxonomy_nodes":"'"$W"'/tax/nodes.dmp","taxonomy_names":"'"$W"'/tax/names.dmp","lens_filter":{"plant":"all"},"expected_counts":{"raw":8,"current":6,"new":6,"new_span":5,"new_reference_80":999}}'
$PY -I $P/phibase_rule_35.py counts "$W"/s3f "$W"/runs "$W"/bins "$W"/phi_meta.tsv "$W"/phi.faa "$W"/gutrel.tsv \
  "$W"/lens_by_bin.tsv none "$CSET" "$W"/c > "$W"/c.log 2>&1 || { cat "$W"/c.log; exit 1; }
N=$W/c/hit_rule_counts.tsv; G=$W/c/plant_diagnostic_genes.tsv
OUT=hits_all_contigs ok "rows per rule: raw 8, current 6, new 6, new on the span 5, 80 % of the reference 5" \
  '[ "$(row $N rule=raw)" = 8 ] && [ "$(row $N rule=current)" = 6 ] && [ "$(row $N rule=new)" = 6 ] \
   && [ "$(row $N rule=new_span)" = 5 ] && [ "$(row $N rule=new_reference_80)" = 5 ]'
OUT=hits_all_contigs ok "the rows one rule keeps and the other drops: B new only, C current only" \
  '[ "$(row $N rule=new_only)" = 1 ] && [ "$(row $N rule=current_only)" = 1 ]'
OUT=agrees ok "each count is set beside the expected one; a difference is written and printed, not fatal" \
  '[ "$(row $N rule=new)" = yes ] && [ "$(row $N rule=new_span)" = yes ] && [ "$(row $N rule=new_reference_80)" = no ] \
   && grep -q "WARNING: new_reference_80: 5 rows, expected 999" "$W"/c.log'
OUT=role ok "the table says which rule the paper's lens tables use (current, unless switched)" \
  '[ "$(row $N rule=current)" = "rule of the paper'"'"'s lens tables" ] && [ "$(row $N rule=new)" = "built beside the paper'"'"'s lens tables" ]'
OUT=hits ok "plant-diagnostic genes, new rule: hrpN 3 hits (A, B, H), fgb1 1; dspE has a gut homolog and is not there" \
  '[ "$(row $G rule=new gene=hrpN)" = 3 ] && [ "$(row $G rule=new gene=fgb1)" = 1 ] && [ -z "$(row $G gene=dspE)" ] && [ -z "$(row $G gene=eae)" ]'
OUT=bin_genera ok "with the GTDB-Tk genera of the analysed bins that carry them, and the hits on no analysed bin" \
  '[ "$(row $G rule=new gene=hrpN)" = "Erwinia (1);Pantoea (1)" ] && [ "$(OUT=hits_on_no_analysed_bin row $G rule=new gene=hrpN)" = 1 ] \
   && [ "$(OUT=animals row $G rule=new gene=hrpN)" = 2 ]'
OUT=hits ok "current rule: hrpN 3 hits (A, C, H) with no unbinned hit; a fungal reference is marked as not bacterial" \
  '[ "$(row $G rule=current gene=hrpN)" = 3 ] && [ "$(OUT=hits_on_no_analysed_bin row $G rule=current gene=hrpN)" = 0 ] \
   && [ "$(OUT=bacterial_reference row $G rule=new gene=fgb1)" = no ] && [ "$(OUT=bacterial_reference row $G rule=new gene=hrpN)" = yes ]'

# ---- (c) diets (S14o) ----------------------------------------------------------------------------------------------
{ printf 'sample\truns\tstudy\tspecies\tdiet\tgbp\n'
  for a in A1 A2 A3 A4 A5 A6; do printf '%s\t%s\tP1\tsp\tx\t6\n' $a $a; done; } > "$W"/samples.tsv
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp\tfruit\tplant\t100\tyes\tyes\tyes\nA2\tP1\tsp\tnectar\tplant\t50\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp\tinsect\tinsect\t100\tyes\tyes\tyes\nA4\tP1\tsp\tinsect\tinsect\t10\tyes\tno\tyes\n'
  printf 'A5\tP1\tsp\tblood\tblood\t100\tyes\tyes\tyes\nA6\tP1\tsp\tblood\tblood\t40\tyes\tyes\tyes\n'; } > "$W"/by_animal.tsv
for a in A1 A2 A3 A4 A5 A6; do mkdir -p "$W"/sd/$a; printf 'run\ttotal_bp\n%s\t200000000\n' $a > "$W"/sd/$a/summary.tsv; done
M='phibase_hits plant_hits plant_diagnostic_hits bacterial_plant_diagnostic_hits'
bs() { local out=$1; shift; { printf 'run_accession\tsample_id'; for m in $M; do printf '\t%s\t%s_bacteria_only' $m $m; done; printf '\n'
  while [ $# -gt 0 ]; do printf '%s\t%s' $1 $1; shift; for k in 1 2 3 4; do printf '\t%s\t%s' $1 $1; done; shift; printf '\n'; done; } > "$out"; }
# per animal, every measure the same count: new A1 50 A2 10 A3 20 A4 1 A5 5 A6 2; current doubles them
bs "$W"/main.tsv A1 50 A2 10 A3 20 A4 1 A5 5 A6 2
bs "$W"/check.tsv A1 100 A2 20 A3 40 A4 2 A5 10 A6 4
DSET='{"n_perm":200,"seed":7,"expected_check":{"rule":"current","measure":"bacterial_plant_diagnostic_hits","animal_set":"all","medians":{"plant":0.7,"insect":0.3,"blood":0.1},"H":4.318,"p":0.1154}}'
$PY -I $P/phibase_rule_35.py diets "$W"/check.tsv "$W"/main.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/sd "$DSET" "$W"/d \
  > "$W"/d.log 2>&1 || { cat "$W"/d.log; exit 1; }
D=$W/d/phibase_rule_diet_tests.tsv
OUT=plant_median ok "per Mb of screened contigs: new plant median 0.35 (A1 50/100, A2 10/50), current 0.7" \
  '[ "$(row $D rule=new contig_layer=all animal_set=all measure=phibase_hits)" = 0.35 ] \
   && [ "$(row $D rule=current contig_layer=all animal_set=all measure=phibase_hits)" = 0.7 ]'
OUT=insect_q1 ok "quartiles beside the median (insect: 0.1 and 0.2 per Mb -> q1 0.125)" \
  '[ "$(row $D rule=new contig_layer=all animal_set=all measure=plant_hits)" = 0.125 ]'
ok "two rules x two layers x four measures x three sets = 48 rows, each with H, p and q" \
  '[ "$(tail -n +2 $D | wc -l)" = 48 ] && [ -n "$(OUT=q_bh row $D rule=new contig_layer=bacteria_only animal_set=all measure=plant_diagnostic_hits)" ]'
OUT=animals ok "the 20 Mb set leaves A4 out" '[ "$(row $D rule=new contig_layer=all animal_set=set_b_20mb measure=phibase_hits)" = 5 ]'
OUT=H ok "the same ranks give the same H on both rules (a scale-free test)" \
  '[ "$(row $D rule=new contig_layer=all animal_set=all measure=plant_hits)" = "$(row $D rule=current contig_layer=all animal_set=all measure=plant_hits)" ]'
# current rule, bacterial plant-diagnostic per Mb: plant 1.0 and 0.4 (median 0.7), insect 0.4 and 0.2 (0.3), blood 0.1 and
# 0.1; ranks 6, 4.5 | 4.5, 3 | 1.5, 1.5 -> H = 4.071 / (1 - 12/210) = 4.318, p = exp(-4.318/2) = 0.1154 (df 2), by hand
OUT=agrees_with_expected_check ok "Anbu's check is compared with its row and the answer written (agrees with the hand calculation)" \
  '[ "$(row $D rule=current contig_layer=all animal_set=all measure=bacterial_plant_diagnostic_hits)" = yes ] \
   && [ "$(row $D rule=new contig_layer=all animal_set=all measure=bacterial_plant_diagnostic_hits)" = "" ] && grep -q "agrees" "$W"/d.log'
$PY -I $P/phibase_rule_35.py diets "$W"/check.tsv "$W"/main.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/sd \
  "${DSET/0.7,/0.9,}" "$W"/d2 > "$W"/d2.log 2>&1
OUT=agrees_with_expected_check ok "a check that does not agree is marked no and printed" \
  '[ "$(row $W/d2/phibase_rule_diet_tests.tsv rule=current contig_layer=all animal_set=all measure=bacterial_plant_diagnostic_hits)" = no ] && grep -q DIFFERS "$W"/d2.log'
sed 's/\tplant_hits\t/\tplant_hitz\t/' "$W"/main.tsv > "$W"/main_bad.tsv
ok "a lens table without a measure column stops the step and names it" \
  '! $PY -I $P/phibase_rule_35.py diets "$W"/main_bad.tsv "$W"/check.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/sd "$DSET" "$W"/d3 \
     > "$W"/d3.log 2>&1 && grep -q "has no column \[.plant_hits.\]" "$W"/d3.log'

# ---- (d) s14: S14h, S14k and S14l with the plant lens, through paper_tables_11.py and relative_14.py unchanged ----------
# Four analysed bins: A1 b1 (plant diet: plant lens 3, bacteria-only 2), A3 b1 (insect: 1 / 1), A5 b1 (blood: 0), and a
# bin of A1 that S4 leaves out (not analysis set). Human and animal lens columns are commensal-filtered, plant reads all.
mkdir -p "$W"/s14
LC=""; for sc in "" bacterial_; do for l in human animal; do LC="$LC ${sc}${l}_commensal_diagnostic_hits"; done
  LC="$LC ${sc}plant_diagnostic_hits"; done
BASE="vfdb_hits victors_hits ecoli_vf_hits lens_flag bacterial_lens_flag$LC"
{ printf 'run_accession\tsample_id\tbin\tquality\tkraken2_majority_genus'; for c in $BASE; do printf '\t%s\t%s_bacteria_only' $c $c; done; printf '\n'
  r() { printf '%s\t%s\t%s\thigh\tErwinia' $1 $1 $2; shift 2; for v in "$@"; do printf '\t%s' "$v"; done; printf '\n'; }
  #       vfdb  victors ecoli  flag      bflag     h_c   a_c   plant  bh_c  ba_c  bplant   (each: all, bacteria_only)
  r A1 b1 5 4   0 0   0 0   plant plant  plant plant  1 1  0 0  3 2   1 1  0 0  3 2
  r A3 b1 2 2   0 0   0 0   "" ""      "" ""      0 0  1 1  1 1   0 0  1 1  1 1
  r A5 b1 1 1   0 0   0 0   "" ""      "" ""      0 0  0 0  0 0   0 0  0 0  0 0
  r A1 b2 9 9   0 0   0 0   "" ""      "" ""      0 0  0 0  7 7   0 0  0 0  7 7; } > "$W"/s14/by_bin.tsv
printf 'run_accession\tcontig\tbin\tvfdb_genes\tvictors_genes\tecoli_vf_genes\tvfdb_genes_bacteria_only\tvictors_genes_bacteria_only\tecoli_vf_genes_bacteria_only\n' > "$W"/s14/contigs.tsv
printf 'A1\tc1\tb1\tg1;g2\t\t\tg1\t\t\n' >> "$W"/s14/contigs.tsv
{ printf 'bin_id\trun_accession\tbin\tanalysis_set\tbacterial\teukaryotic_flag\tquality\tgtdb_genus\tgtdb_species\n'
  printf 'A1__b1\tA1\tb1\tyes\tyes\tno\thigh\tErwinia\tErwinia sp\nA3__b1\tA3\tb1\tyes\tyes\tno\thigh\tPantoea\tPantoea sp\n'
  printf 'A5__b1\tA5\tb1\tyes\tyes\tno\thigh\tErwinia\tErwinia sp\nA1__b2\tA1\tb2\tno\tyes\tno\tlow\tX\tX y\n'; } > "$W"/s14/s4.tsv
: > "$W"/s14/excluded.tsv
{ printf 'sample\truns\tstudy\tspecies\tdiet\n'; printf 'A1\tA1\tP1\tsp\tfruit\nA2\tA2\tP1\tsp\tnectar\nA3\tA3\tP1\tsp\tinsect\n'
  printf 'A4\tA4\tP1\tsp\tinsect\nA5\tA5\tP1\tsp\tblood\nA6\tA6\tP1\tsp\tblood\n'; } > "$W"/s14/p11_samples.tsv
SSET='{"p11":{"lens_filter":{"plant":"all","human":"commensal","animal":"commensal","shared":"all","generic":"all"},"bin_flag":{"min_diagnostic_hits":3,"genera":{"plant":["Erwinia"]}},"min_reference_length":{}},"p14":{"min_mb":20,"n_perm":99,"seed":1,"lens_filter":{"plant":"all","human":"commensal","animal":"commensal"}},"lens_tests":[["vfdb_hits","per_mb"],["human_commensal_diagnostic_hits_bacteria_only","per_mb"],["animal_commensal_diagnostic_hits_bacteria_only","per_mb"],["plant_diagnostic_hits_bacteria_only","per_mb"]]}'
$PY -I $P/phibase_rule_35.py s14 new "$W"/s14/by_bin.tsv "$W"/s14/contigs.tsv "$W"/s14/s4.tsv "$W"/s14/excluded.tsv \
  "$W"/s14/p11_samples.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/sd "$SSET" "$W"/s14/out > "$W"/s14.log 2>&1 || { cat "$W"/s14.log; exit 1; }
H14=$W/s14/out/s14h.tsv; K14=$W/s14/out/s14k.tsv; L14=$W/s14/out/s14l.tsv
OUT=plant_diagnostic_hits ok "S14h + plant: the plant diet's analysed bins carry 3 plant-diagnostic hits (the left-out bin's 7 are not counted), all 4" \
  '[ "$(row $H14 diet=plant)" = 3 ] && [ "$(OUT=plant_diagnostic_hits_bacteria_only row $H14 diet=plant)" = 2 ] && [ "$(row $H14 diet=all)" = 4 ] \
   && [ "$(OUT=rule row $H14 diet=plant)" = new ]'
OUT=human_diagnostic_hits ok "S14h's own columns are paper_tables_11.py's (human lens: 1 in the plant diet)" '[ "$(row $H14 diet=plant)" = 1 ]'
OUT=sum ok "S14k + plant: the plant rows come out of relative_14.py with plant names (plant diet sum 3, bacteria-only 2)" \
  '[ "$(row $K14 diet=plant measure=plant_diagnostic_hits)" = 3 ] && [ "$(row $K14 diet=plant measure=plant_diagnostic_hits_bacteria_only)" = 2 ] \
   && [ "$(OUT=source_column row $K14 diet=plant measure=plant_diagnostic_hits)" = plant_diagnostic_hits ] \
   && [ "$(row $K14 diet=plant measure=human_diagnostic_hits)" = 1 ]'
OUT=measure ok "S14l + plant: the plant lens is a fifth test row of each animal set" \
  '[ "$(row $L14 animal_set=all source_column=plant_diagnostic_hits_bacteria_only)" = plant_diagnostic_hits_bacteria_only_per_mb ] \
   && [ "$(awk -F"\t" "NR>1 && \$2==\"all\"" $L14 | wc -l)" = 4 ]'

# ---- (e) the switch, and the paper's lens tables left alone ------------------------------------------------------------
R2=$P/rules/p2_virulence.smk; R35=$P/rules/p35_phibase_rule.smk; NUM=$C/paper_numbering_patch35.tsv
cat > "$W"/vlset.py <<'PYS'
import json, sys
def load(src, cfg):
    i = src.index("PHI_HIT_RULES = ") if "PHI_HIT_RULES = " in src else src.index("VL_SETTINGS_POST = lambda")
    j = src.index('separators=(",", ":"))', src.index("VL_SETTINGS_POST = lambda")) + len('separators=(",", ":"))')
    g = {"json": json, "config": cfg, "WorkflowError": RuntimeError, "FMS": "F", "POST": "P",
         "VL": {"commensal_gut_relatives": ["a"], "lens_filter": {"plant": "all"}, "bin_flag": {}, "min_reference_length": {}},
         "VLW_POST": "V", "TAX_DIR": "T", "VR_DB_FASTA": {"vfdb": "f"}}
    exec(src[i:j], g)
    return g
before, after = open(sys.argv[1]).read(), open(sys.argv[2]).read()
old, new, sw = load(before, {}), load(after, {}), load(after, {"phibase_lens_rule": "new"})
print("same" if old["VL_SETTINGS_POST"]() == new["VL_SETTINGS_POST"]() else "DIFFERENT")
print(new["PHI_LENS_RULE"], new["PHI_OTHER_RULE"], new["PHI_LENS_SCRIPT"][new["PHI_LENS_RULE"]],
      json.loads(new["VL_SETTINGS_POST"]("new"))["phibase_hit_rule"]["min_reference_fraction"])
print(sw["PHI_LENS_RULE"], sw["PHI_OTHER_RULE"], sw["PHI_LENS_SCRIPT"][sw["PHI_LENS_RULE"]],
      json.loads(sw["VL_SETTINGS_POST"]())["phibase_hit_rule"]["min_reference_fraction"], "phibase_hit_rule" in sw["VL_SETTINGS_POST"]("current"))
PYS
git show HEAD:$R2 > "$W"/p2_before.smk 2>/dev/null || cp $R2 "$W"/p2_before.smk
$PY -I "$W"/vlset.py "$W"/p2_before.smk $R2 > "$W"/vlset.txt 2>&1 || { cat "$W"/vlset.txt; exit 1; }
ok "with the switch off, the paper's lens settings are byte for byte what they were (nothing of the paper is rebuilt)" \
  '[ "$(sed -n 1p "$W"/vlset.txt)" = same ]'
ok "switch off: the paper is on current with the first manuscript's script, new is built beside it at 70 % of the reference" \
  '[ "$(sed -n 2p "$W"/vlset.txt)" = "current new F/virulence_lens.py 0.7" ]'
ok "switch on (phibase_lens_rule=new): the paper is on new with virulence_lens_35.py, current beside it without a rule key" \
  '[ "$(sed -n 3p "$W"/vlset.txt)" = "new current P/virulence_lens_35.py 0.7 False" ]'
ok "the paper's lens rule keeps its shell line and settings call; only its script input goes through PHI_LENS_SCRIPT" \
  'grep -q "        script=PHI_LENS_SCRIPT\[PHI_LENS_RULE\]," $R2 && grep -q "        settings=lambda wc: VL_SETTINGS_POST()," $R2 \
   && grep -q "\$L/\$layer {input.gutrel} '"'"'{params.settings}'"'"' {input.faa} \$cd" $R2'
ok "the paper's S14h, S14k and S14l scripts and settings are not touched (no plant lens there)" \
  '! grep -q "for l in (\"human\", \"animal\", \"plant\"):" $P/paper_tables_11.py && ! grep -q "lens_ in (\"human\", \"animal\", \"plant\")" $P/relative_14.py \
   && ! grep -q plant_diagnostic_hits_bacteria_only $P/rules/p15_paper_text.smk && ! grep -qP "^S14[n-r]\t" $C/statistical_tests_16.tsv'
ok "Anbu's counts and check are the expected values of the run" \
  'grep -q "\"raw\": 1889240, \"current\": 406342, \"new\": 231753, \"new_reference_80\": 214645" $R35 \
   && grep -q "\"plant\": 0.25, \"insect\": 0.19, \"meat\": 0.20, \"fish\": 0.11, \"blood\": 0.09" $R35'
ok "S14n-S14r are numbered once each, here and in no other numbering file, and every source is a table of the patch" \
  '[ "$(grep -v "^#" $NUM | tail -n +2 | cut -f4 | tr "\n" " ")" = "S14n S14o S14p S14q S14r " ] \
   && for n in S14n S14o S14p S14q S14r; do [ "$(grep -v "^#" $C/paper_numbering*.tsv | grep -cP "^[^:]+:$n\t")" = 1 ] || exit 1; done \
   && for s in $(grep -v "^#" $NUM | tail -n +2 | cut -f6); do grep -qF "\"$s\":" $R35 || exit 1; done'
ok "the manuscript folder copies phibase_rule_35/paper_35" 'grep -q "\$P/phibase_rule_35/paper_35; do" $P/make_manuscript_folder.sh'
ok "resources: post_phibase_rule_35 has a whole-hour row" 'grep -qP "^post_phibase_rule_35\t\d+\t\d+\t\d+$" $C/resources_35_phibase_rule.tsv'
ok "the rules of patch 35 pass their settings quoted by snakemake" \
  '! grep -q "'"'"'{params.settings}'"'"'" $R35 && [ "$(grep -c "{params.settings:q}" $R35)" = 4 ]'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

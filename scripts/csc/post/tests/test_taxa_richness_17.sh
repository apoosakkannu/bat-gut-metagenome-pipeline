#!/usr/bin/env bash
# Patch 17 (taxa_richness_17.py) on two small built animals, standard library, no CSC file read. The main rule is checked
# against a second implementation written here from Anbu's taxa_contigs_1214.py (Kraken2 report clade counts, threshold
# max(1, 0.0005 x (U + R))), not against the tested code.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# Animal A1 (CSC layout, Bacteria rank D): 3000 contigs = 2000 unclassified + 1000 classified; threshold 0.05 % = 2 contigs.
#   Pseudomonadota P: genus Escherichia (species E. coli 3 contigs, 1 short; strain of E. coli 1 contig), genus Klebsiella
#   1 contig (species K. pneumoniae 1); Bacillota P: genus Bacillus 2 contigs at genus rank (no species);
#   a family-level contig (Enterobacteriaceae) 1; a eukaryote (Homo sapiens) 993 contigs.
# Animal A2 (Bacteria rank R2 under cellular organisms): 1000 contigs: 990 unclassified, Escherichia coli 10.
mk() { mkdir -p "$W"/samples/$1/kraken2; }
mk A1; mk A2
{ printf ' 66.67\t2000\t2000\tU\t0\tunclassified\n 33.33\t1000\t0\tR\t1\troot\n'
  printf '  0.3\t9\t0\tD\t2\t  Bacteria\n  0.2\t6\t0\tP\t1224\t    Pseudomonadota\n'
  printf '  0.2\t6\t1\tF\t543\t      Enterobacteriaceae\n  0.1\t4\t0\tG\t561\t        Escherichia\n'
  printf '  0.1\t4\t3\tS\t562\t          Escherichia coli\n  0.0\t1\t1\tS1\t83333\t            Escherichia coli K-12\n'
  printf '  0.0\t1\t0\tG\t570\t        Klebsiella\n  0.0\t1\t1\tS\t573\t          Klebsiella pneumoniae\n'
  printf '  0.1\t3\t0\tP\t1239\t    Bacillota\n  0.1\t3\t2\tG\t1386\t      Bacillus\n'
  printf '  0.0\t1\t1\tS\t1396\t        Bacillus cereus\n'
  printf ' 33.1\t991\t0\tD\t2759\t  Eukaryota\n 33.1\t991\t991\tS\t9606\t    Homo sapiens\n'; } > "$W"/samples/A1/kraken2/report.txt
$PY -I - "$W"/samples/A1/contig_labels.tsv.gz <<'EOF'
import gzip, sys
rows = [("u", 0, 600)] * 2000 + [("ec", 562, 600)] * 2 + [("ecs", 562, 300)] + [("k12", 83333, 700)] \
     + [("kp", 573, 900)] + [("bac", 1386, 800)] * 2 + [("bc", 1396, 800)] + [("ent", 543, 900)] + [("hs", 9606, 900)] * 991
with gzip.open(sys.argv[1], "wt") as h:
    h.write("contig\tlength\tkraken2_taxid\n")
    for i, (n, t, L) in enumerate(rows):
        h.write(f"{n}{i}\t{L}\t{t}\n")
EOF
{ printf ' 99.0\t990\t990\tU\t0\tunclassified\n  1.0\t10\t0\tR\t1\troot\n  1.0\t10\t0\tR1\t131567\t  cellular organisms\n'
  printf '  1.0\t10\t0\tR2\t2\t    Bacteria\n  1.0\t10\t0\tP\t1224\t      Pseudomonadota\n  1.0\t10\t0\tG\t561\t        Escherichia\n'
  printf '  1.0\t10\t10\tS\t562\t          Escherichia coli\n'; } > "$W"/samples/A2/kraken2/report.txt
$PY -I - "$W"/samples/A2/contig_labels.tsv.gz <<'EOF'
import gzip, sys
with gzip.open(sys.argv[1], "wt") as h:
    h.write("contig\tlength\tkraken2_taxid\n")
    for i in range(990): h.write(f"u{i}\t400\t0\n")
    for i in range(10): h.write(f"e{i}\t600\t562\n")
EOF
{ printf 'sample\tstudy\tspecies\tdiet\tset_b_contigs\tlabelled_contigs_all_lengths\n'
  printf 'A1\tP1\tsp1\tplant\t2008\t3000\nA2\tP1\tsp2\tinsect\t10\t1000\n'; } > "$W"/by_animal.tsv
$PY -I $P/taxa_richness_17.py "$W"/by_animal.tsv "$W"/samples '{}' "$W"/out > "$W"/run.log
A="$W"/out/taxa_richness_by_animal.tsv

# Second implementation: Anbu's report-based rule (Bacteria at rank D, K or R2).
$PY -I - "$W"/samples "$W"/expected.tsv <<'EOF'
import sys
R = {"P": "phyla", "G": "genera", "S": "species"}
with open(sys.argv[2], "w") as o:
    for s in ("A1", "A2"):
        tot, rows, bd = 0, [], None
        for l in open(f"{sys.argv[1]}/{s}/kraken2/report.txt"):
            f = l.rstrip("\n").split("\t"); clade = int(f[1]); rank = f[3]; name = f[5]
            depth = len(name) - len(name.lstrip(" ")); name = name.strip()
            if rank in ("U", "R"): tot += clade
            if bd is not None and depth <= bd: bd = None
            if name == "Bacteria" and rank in ("D", "K", "R2"): bd = depth; continue
            if bd is not None and depth > bd and rank in R: rows.append((R[rank], clade))
        for mode, thr in (("any_contig", 1), ("0.05pct_all_labelled", max(1, 0.0005 * tot))):
            for w in ("phyla", "genera", "species"):
                o.write(f"{s}\t{mode}\t{w}\t{sum(1 for r, c in rows if r == w and c >= thr)}\n")
EOF
exp() { awk -F'\t' -v s="$1" -v m="$2" -v w="$3" '$1==s && $2==m && $3==w {print $4}' "$W"/expected.tsv; }
for s in A1 A2; do for m in 0.05pct_all_labelled any_contig; do for w in phyla genera species; do
  OUT=${w}_n_$m ok "S12ai $s $m $w = report-based second implementation ($(exp $s $m $w))" '[ "$(row $A sample=$s)" = "$(exp $s $m $w)" ]'
done; done; done
OUT=species_n_0.05pct_all_labelled ok "S12ai A1 main: E. coli (3 + K-12 strain = 4 >= 2) only; Bacillus genus-rank contigs give no species" '[ "$(row $A sample=A1)" = 1 ] && [ "$(OUT=genera_n_0.05pct_all_labelled row $A sample=A1)" = 2 ]'
OUT=species_n_0.05pct_set_b ok "S12ai A1 set_b: contigs >= 500 bp over 2008 (needs 2): E. coli 3 (the 300 bp one dropped) -> 1 species" '[ "$(row $A sample=A1)" = 1 ] && [ "$(OUT=contigs_needed_0.05pct_set_b row $A sample=A1)" = 2 ]'
OUT=phyla_n_any_contig ok "S12ai: the eukaryote is not counted (A1 any_contig 2 phyla)" '[ "$(row $A sample=A1)" = 2 ]'
OUT=phyla_n_0.05pct_all_labelled ok "S12ai A2: Bacteria at rank R2 under cellular organisms is found (1 phylum)" '[ "$(row $A sample=A2)" = 1 ]'
OUT=animals_0.05pct_all_labelled ok "S12aj: Pseudomonadota in 2 animals, Bacillota in 1" '[ "$(row $W/out/taxa_richness_phyla.tsv phylum=Pseudomonadota)" = 2 ] && [ "$(row $W/out/taxa_richness_phyla.tsv phylum=Bacillota)" = 1 ]'
OUT=species_distinct ok "S12ak: distinct species over both animals = 1 under the main rule, median genera per animal 1.5" '[ "$(row "$W/out/taxa_richness_summary.tsv" presence_rule=0.05pct_all_labelled "diet=all diets")" = 1 ] && [ "$(OUT=genera_per_animal_median row "$W/out/taxa_richness_summary.tsv" presence_rule=0.05pct_all_labelled "diet=all diets")" = 1.5 ]'

# Patch 20: set_b is the main rule (first in S12ak, S12aj per-diet columns), and S12al tests taxa per animal between diets.
# A1 (plant) set_b: phyla 2, genera 2 (Escherichia 3, Bacillus 3), species 1; A2 (insect): 1, 1, 1. Two animals, two
# diets, distinct values: H = 1, df 1, p = chi2 sf(1, 1) = 0.3173; every shuffle gives H = 1, so p_perm = 1.
S=$W/out/taxa_richness_summary.tsv; T=$W/out/taxa_richness_diet_tests.tsv
ok "S12ak: the first rows are the main rule 0.05pct_set_b" '[ "$(awk -F"\t" "NR==2{print \$1}" $S)" = 0.05pct_set_b ]'
ok "S12aj: per-diet columns follow 0.05pct_set_b" 'head -1 $W/out/taxa_richness_phyla.tsv | grep -q "plant_animals_0.05pct_set_b" && ! head -1 $W/out/taxa_richness_phyla.tsv | grep -q "_animals_0.05pct_all_labelled"'
OUT=genera_n_0.05pct_set_b ok "S12ai A1 set_b: 2 genera (Escherichia 3, Bacillus 3 contigs >= 500 bp)" '[ "$(row $A sample=A1)" = 2 ]'
OUT=H ok "S12al: no in_ columns -> one set all; phyla H = 1, df 1" '[ "$(row $T row_type=test animal_set=all rank=phyla)" = 1 ] && [ "$(OUT=df row $T row_type=test animal_set=all rank=phyla)" = 1 ]'
OUT=p_asymptotic ok "S12al: phyla p = 0.3173, p_perm = 1" '[ "$(row $T row_type=test animal_set=all rank=phyla)" = 0.3173 ] && [ "$(OUT=p_permutation row $T row_type=test animal_set=all rank=phyla)" = 1 ]'
OUT=H ok "S12al: species equal in both animals -> not tested (NA)" '[ "$(row $T row_type=test animal_set=all rank=species)" = NA ]'
OUT=q_bh ok "S12al: q over the two tested rows: 0.3173 x 2 / 2" '[ "$(row $T row_type=test animal_set=all rank=genera)" = 0.3173 ]'
OUT=median ok "S12al: plant genera median 2, presence_rule column = 0.05pct_set_b" '[ "$(row $T row_type=diet animal_set=all rank=genera diet=plant)" = 2 ] && [ "$(OUT=presence_rule row $T row_type=diet animal_set=all rank=genera diet=plant)" = 0.05pct_set_b ]'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

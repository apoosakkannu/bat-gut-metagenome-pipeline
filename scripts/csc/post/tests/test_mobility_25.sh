#!/usr/bin/env bash
# Patch 25 on a small built results tree, standard library, no CSC file read: scripts/csc/post/mobility_25.py joins
# the contigs of S15k to the geNomad plasmid and virus summaries of each animal and labels them plasmid, virus or
# `not listed`. The chi-square values are checked against a second implementation written here (the expected-count
# form sum((O-E)^2/E) over the 2 x k table), not against the tested code.
#
# Eight animals over the five diets; A2 and A8 carry no acquired gene. 11 gene-contig pairs on 10 distinct contigs:
# 5 plasmid, 3 virus, 3 not listed. A6's c6 is in both geNomad summaries (labelled virus), A7's c9 is a provirus row
# (`c9|provirus_1_900`), A7's c7 carries two gene units (one contig, two pairs), A1's c1 is in bin.1.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
# row FILE COL=VAL [COL=VAL ...] -> the $OUT column of the matching rows
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }
val() { awk -F'\t' -v k="$2" '$1==k{print $2}' "$1"; }

S3C="$W"/stage3c; PB="$W"/samples; OUT_DIR="$W"/out
mkdir -p "$S3C" "$PB" "$OUT_DIR"

# ---- animals: sample, study, species, diet, set flags ---------------------------------------------------------------
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tfruit\tplant\t100\tyes\tyes\tyes\nA2\tP1\tsp1\tnectar\tplant\t100\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp2\tinsect\tinsect\t100\tyes\tyes\tyes\nA4\tP2\tsp2\tinsect\tinsect\t100\tyes\tyes\tyes\n'
  printf 'A5\tP2\tsp3\tmeat\tmeat\t100\tyes\tyes\tyes\nA6\tP3\tsp4\tfish\tfish\t100\tyes\tyes\tno\n'
  printf 'A7\tP1\tsp5\tblood\tblood\t100\tyes\tyes\tyes\nA8\tP2\tsp5\tblood\tblood\t10\tyes\tno\tyes\n'; } > "$W"/by_animal.tsv

# ---- S15k: one row per animal and gene unit, contigs separated by ; ------------------------------------------------
{ printf 'host_group\trun_accession\tgene_unit\tdrug_class\tn_contigs\tcontigs\tn_bins\tbins\tbin_species\n'
  printf 'Fruit\tA1\tg1\ttetracycline\t2\tc1;c2\t1\tA1__bin.1\tEscherichia coli\n'
  printf 'Insect\tA3\tg1\ttetracycline\t1\tc3\t0\t\t\n'
  printf 'Insect\tA3\tg2\tbeta-lactam\t1\tc1\t0\t\t\n'
  printf 'Insect\tA4\tg2\tbeta-lactam\t1\tc4\t0\t\t\n'
  printf 'Meat\tA5\tg1\ttetracycline\t1\tc5\t0\t\t\n'
  printf 'Fish\tA6\tg3\tsulfonamide\t1\tc6\t0\t\t\n'
  printf 'Blood\tA7\tg1\ttetracycline\t2\tc7;c8\t0\t\t\n'
  printf 'Blood\tA7\tg4\tmacrolide\t2\tc7;c9\t0\t\t\n'; } > "$W"/s15k.tsv
printf 'bin_id\tgtdb_classification\nA1__bin.1\td__Bacteria;g__Escherichia;s__Escherichia coli\n' > "$W"/bins.tsv

# ---- per animal: geNomad summaries, contig lengths, refined bins ----------------------------------------------------
PH='seq_name\tlength\ttopology\tn_genes\tgenetic_code\tplasmid_score\tfdr\tn_hallmarks\tmarker_enrichment\tconjugation_genes\tamr_genes\n'
VH='seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\tfdr\tn_hallmarks\tmarker_enrichment\ttaxonomy\n'
for a in A1 A2 A3 A4 A5 A6 A7 A8; do
  d="$S3C"/runs/$a/genomad/gn/$a.contigs_summary; mkdir -p "$d" "$PB"/$a/bins/refined_bins
  printf "$PH" > "$d"/$a.contigs_plasmid_summary.tsv
  printf "$VH" > "$d"/$a.contigs_virus_summary.tsv
done
pl() { printf '%s\t%s\tDTR\t5\t11\t%s\tNA\t1\t5.3\t%s\tNA\n' "$2" "$3" "$4" "$5" \
  >> "$S3C"/runs/$1/genomad/gn/$1.contigs_summary/$1.contigs_plasmid_summary.tsv; }
vi() { printf '%s\t%s\tNo terminal repeats\tNA\t5\t11\t%s\tNA\t2\t6.8\t%s\n' "$2" "$3" "$4" "$5" \
  >> "$S3C"/runs/$1/genomad/gn/$1.contigs_summary/$1.contigs_virus_summary.tsv; }
pl A1 c1 5000 0.99 MOBQ          # A1: c1 plasmid (in bin.1), c2 not listed
pl A3 c1 2000 0.97 MOBP          # A3: c1 plasmid (same contig name, different animal), c3 virus
vi A3 c3 3000 0.95 'Viruses;Duplodnaviria;Caudoviricetes'
pl A5 c5 999 0.96 NA             # geNomad length 999 vs 1000 in contig_labels: one mismatch
pl A6 c6 4000 0.91 MOBQ          # A6: c6 in both summaries -> virus
vi A6 c6 4000 0.93 'Viruses;Duplodnaviria;Caudoviricetes'
pl A7 c7 1500 0.98 MOBF          # A7: c7 plasmid (two gene units), c8 not listed, c9 a provirus row
vi A7 'c9|provirus_1_900' 900 0.94 'Viruses;Monodnaviria'
for x in A1:c1:5000 A1:c2:1200 A3:c1:2000 A3:c3:3000 A4:c4:700 A5:c5:1000 A6:c6:4000 A7:c7:1500 A7:c8:800 A7:c9:2500; do
  a=${x%%:*}; rest=${x#*:}
  [ -f "$PB"/$a/contig_labels.tsv ] || printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\n' > "$PB"/$a/contig_labels.tsv
  printf '%s\t%s\t0\tno\n' "${rest%%:*}" "${rest#*:}" >> "$PB"/$a/contig_labels.tsv
done
for a in A1 A2 A3 A4 A5 A6 A7 A8; do
  [ -f "$PB"/$a/contig_labels.tsv ] || printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\n' > "$PB"/$a/contig_labels.tsv
  gzip -f "$PB"/$a/contig_labels.tsv; done
printf '>c1 flag=1\nACGT\n>cx\nACGT\n' > "$PB"/A1/bins/refined_bins/bin.1.fa

SET='{"n_perm":199,"seed":7}'
$PY -I scripts/csc/post/mobility_25.py "$W"/s15k.tsv "$W"/by_animal.tsv "$S3C" "$PB" "$W"/bins.tsv "$SET" "$OUT_DIR" > "$W"/run.log

D="$OUT_DIR"/mobility_by_gene_contig.tsv; S="$OUT_DIR"/mobility_summary.tsv
T="$OUT_DIR"/mobility_diet_tests.tsv; C="$OUT_DIR"/mobility_checks.tsv

# ---- 1. the join ----------------------------------------------------------------------------------------------------
ok "11 gene-contig pairs on 10 distinct contigs" '[ "$(val $C "gene-contig pairs")" = 11 ] && [ "$(val $C "distinct contigs")" = 10 ]'
ok "5 plasmid, 3 virus, 3 not listed" '[ "$(val $C "pairs labelled plasmid")" = 5 ] && [ "$(val $C "pairs labelled virus")" = 3 ] && [ "$(val $C "pairs labelled not listed")" = 3 ]'
OUT=label ok "a contig in neither summary is not listed (A4 c4)" '[ "$(row $D run_accession=A4 contig=c4)" = "not listed" ]'
OUT=label ok "a contig in both summaries is labelled virus (A6 c6) and counted" '[ "$(row $D run_accession=A6 contig=c6)" = virus ] && [ "$(val $C "contigs of these animals in both geNomad summaries (labelled virus)")" = 1 ]'
OUT=label ok "a provirus row labels its contig (A7 c9 from c9|provirus_1_900)" '[ "$(row $D run_accession=A7 contig=c9)" = virus ]'
OUT=label ok "the same contig name in two animals is joined per animal (A1 c1 and A3 c1 both plasmid)" '[ "$(row $D run_accession=A1 contig=c1)" = plasmid ] && [ "$(row $D run_accession=A3 contig=c1)" = plasmid ]'
OUT=gene_unit ok "one contig under two gene units is two rows (A7 c7)" '[ "$(row $D run_accession=A7 contig=c7 | sort | tr "\n" " ")" = "g1 g4 " ]'
OUT=conjugation_genes ok "plasmid columns: score and conjugation genes (A1 c1)" '[ "$(OUT=plasmid_score row $D run_accession=A1 contig=c1)" = 0.99 ] && [ "$(row $D run_accession=A1 contig=c1)" = MOBQ ]'
OUT=virus_taxonomy ok "virus columns: score and taxonomy (A3 c3)" '[ "$(OUT=virus_score row $D run_accession=A3 contig=c3)" = 0.95 ] && [ "$(row $D run_accession=A3 contig=c3)" = "Viruses;Duplodnaviria;Caudoviricetes" ]'
OUT=plasmid_score ok "a not listed contig has no score (A1 c2)" '[ -z "$(row $D run_accession=A1 contig=c2)" ]'
OUT=contig_length ok "length comes from contig_labels, not geNomad (A5 c5 1000 vs 999); the difference is counted, a provirus region is not" '[ "$(row $D run_accession=A5 contig=c5)" = 1000 ] && [ "$(OUT=genomad_length row $D run_accession=A5 contig=c5)" = 999 ] && [ "$(val $C "contigs whose geNomad length differs from contig_labels.tsv.gz")" = 1 ] && [ "$(val $C "pairs on a geNomad provirus region (length not compared)")" = 1 ]'
OUT=bin_species ok "bin and species of a binned contig (A1 c1 in bin.1)" '[ "$(OUT=bin row $D run_accession=A1 contig=c1)" = "A1__bin.1" ] && [ "$(row $D run_accession=A1 contig=c1)" = "Escherichia coli" ]'
OUT=bin ok "an unbinned contig has no bin (A1 c2)" '[ -z "$(row $D run_accession=A1 contig=c2)" ]'
OUT=diet ok "diet comes from by_animal (A1 fruit -> plant)" '[ "$(row $D run_accession=A1 contig=c2)" = plant ]'

# ---- 2. the summary -------------------------------------------------------------------------------------------------
OUT=animals ok "S15w by diet: insect, plasmid, all animals: A3 of 2 animals, 2 carriers" '[ "$(row $S animal_set=all grouping=diet name=insect label=plasmid)" = 1 ] && [ "$(OUT=animals_in_group row $S animal_set=all grouping=diet name=insect label=plasmid)" = 2 ] && [ "$(OUT=carrier_animals_in_group row $S animal_set=all grouping=diet name=insect label=plasmid)" = 2 ]'
OUT=gene_contig_pairs ok "S15w by diet: blood has 2 plasmid pairs on 1 contig (A7 c7 under g1 and g4)" '[ "$(row $S animal_set=all grouping=diet name=blood label=plasmid)" = 2 ] && [ "$(OUT=contigs row $S animal_set=all grouping=diet name=blood label=plasmid)" = 1 ]'
OUT=share_pct_of_carriers ok "S15w: plasmid_or_virus over the carriers of a diet (fish 1/1 = 100.0, plant 1/1)" '[ "$(row $S animal_set=all grouping=diet name=fish label=plasmid_or_virus)" = 100.0 ] && [ "$(row $S animal_set=all grouping=diet name=plant label=plasmid_or_virus)" = 100.0 ]'
OUT=share_pct_of_animals ok "S15w: the same over every animal of the diet (plant 1 of 2 = 50.0)" '[ "$(row $S animal_set=all grouping=diet name=plant label=plasmid_or_virus)" = 50.0 ]'
OUT=animals ok "S15w by gene unit: g1 on a plasmid in A1, A5 and A7" '[ "$(row $S animal_set=all grouping=gene_unit name=g1 label=plasmid)" = 3 ]'
OUT=animals_in_group ok "S15w: the 20 Mb set leaves A8 out (7 animals), two_studies leaves A6 out" '[ "$(row $S animal_set=set_b_20mb grouping=gene_unit name=g1 label=plasmid)" = 7 ] && [ "$(OUT=animals row $S animal_set=two_studies grouping=diet name=fish label=plasmid_or_virus 2>/dev/null)" = "" ]'

# ---- 3. the diet tests ----------------------------------------------------------------------------------------------
ok "S15x: 18 rows (3 animal sets x 3 measures x 2 denominators)" '[ "$(awk "NR>1" $T | wc -l)" = 18 ]'
OUT=plant_carriers_of_n ok "S15x: carriers of n per diet over all animals (plant 1/2) and over the carriers (plant 1/1)" '[ "$(row $T animal_set=all measure=plasmid denominator="all animals of the set")" = 1/2 ] && [ "$(row $T animal_set=all measure=plasmid denominator="animals of the set with an acquired gene")" = 1/1 ]'
OUT=animals ok "S15x: 8 animals over all, 6 over the carriers" '[ "$(row $T animal_set=all measure=plasmid denominator="all animals of the set")" = 8 ] && [ "$(row $T animal_set=all measure=plasmid denominator="animals of the set with an acquired gene")" = 6 ]'
OUT=diets ok "S15x: two_studies has no fish animal left" '[ "$(row $T animal_set=two_studies measure=plasmid denominator="all animals of the set")" = "plant;insect;blood;meat" ]'
$PY -I - "$T" > "$W"/chi.txt <<'EOF'
import csv, math, sys
# Second implementation: Pearson chi-square of the 2 x k table from the expected counts, and BH over an animal set.
diets = ["plant", "insect", "blood", "meat", "fish"]
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
def sf(x, df):
    if x <= 0: return 1.0
    h = x / 2
    if df % 2 == 0:
        t = s = 1.0
        for i in range(1, df // 2): t *= h / i; s += t
        return min(1.0, math.exp(-h) * s)
    s = math.erfc(math.sqrt(h))
    for i in range(1, (df - 1) // 2 + 1): s += math.exp((i - 0.5) * math.log(h) - h - math.lgamma(i + 0.5))
    return min(1.0, s)
out = {}
for r in rows:
    cells = [tuple(int(x) for x in r[f"{d}_carriers_of_n"].split("/")) for d in diets if r[f"{d}_carriers_of_n"] != "NA"]
    n = sum(m for _, m in cells); c = sum(k for k, _ in cells)
    x2 = 0.0
    for k, m in cells:
        for o, e in ((k, m * c / n), (m - k, m * (n - c) / n)):
            if e: x2 += (o - e) ** 2 / e
    out[(r["animal_set"], r["denominator"], r["measure"])] = (x2, sf(x2, len(cells) - 1))
for s in dict.fromkeys(r["animal_set"] for r in rows):
    fam = [r for r in rows if r["animal_set"] == s]
    ps = sorted((out[(r["animal_set"], r["denominator"], r["measure"])][1], i) for i, r in enumerate(fam))
    q = [None] * len(fam); run = 1.0
    for rank in range(len(ps), 0, -1):
        p, i = ps[rank - 1]; run = min(run, p * len(ps) / rank); q[i] = run
    for r, qq in zip(fam, q):
        x2, p = out[(r["animal_set"], r["denominator"], r["measure"])]
        print(r["animal_set"], r["denominator"], r["measure"], f"{x2:.4g}", f"{p:.4g}", f"{qq:.4g}", sep="\t")
EOF
cmp_chi() { awk -F'\t' -v s="$1" -v d="$2" -v m="$3" -v c="$4" '$1==s&&$2==d&&$3==m{print $c}' "$W"/chi.txt; }
ok "S15x: chi_square, p_asymptotic and q_bh_asymptotic equal the second implementation (all 18 rows)" '
  n=0; for s in all set_b_20mb two_studies; do for d in "all animals of the set" "animals of the set with an acquired gene"; do
    for m in plasmid virus plasmid_or_virus; do
      [ "$(OUT=chi_square row $T animal_set=$s denominator="$d" measure=$m)" = "$(cmp_chi $s "$d" $m 4)" ] || exit 1
      [ "$(OUT=p_asymptotic row $T animal_set=$s denominator="$d" measure=$m)" = "$(cmp_chi $s "$d" $m 5)" ] || exit 1
      [ "$(OUT=q_bh_asymptotic row $T animal_set=$s denominator="$d" measure=$m)" = "$(cmp_chi $s "$d" $m 6)" ] || exit 1
      n=$((n+1)); done; done; done; [ $n = 18 ]'
OUT=bh_family ok "S15x: the BH family is the six rows of an animal set" '[ "$(row $T animal_set=all measure=plasmid denominator="all animals of the set")" = "the six rows of the animal set (three measures x two denominators)" ]'
OUT=p_permutation ok "S15x: the permutation p is beside the asymptotic one" '[ -n "$(row $T animal_set=all measure=plasmid denominator="all animals of the set")" ]'

# ---- 4. the checks and the stops --------------------------------------------------------------------------------------
ok "checks: 4 animals with a plasmid contig, 3 with a virus contig, 6 carriers of 8" '[ "$(val $C "animals with an acquired gene on a plasmid contig")" = 4 ] && [ "$(val $C "animals with an acquired gene on a virus contig")" = 3 ] && [ "$(val $C "animals with an acquired gene")" = 6 ]'
ok "checks: animals with a plasmid contig per diet, over the carriers of the diet" '[ "$(val $C "animals with an acquired gene on a plasmid contig, insect")" = 1/2 ] && [ "$(val $C "animals with an acquired gene on a plasmid contig, fish")" = 0/1 ]'
mv "$S3C"/runs/A3/genomad/gn/A3.contigs_summary/A3.contigs_virus_summary.tsv "$W"/held
ok "the step stops when an animal has no geNomad virus summary" '! $PY -I scripts/csc/post/mobility_25.py "$W"/s15k.tsv "$W"/by_animal.tsv "$S3C" "$PB" "$W"/bins.tsv "$SET" "$W"/out2 > "$W"/stop1.log 2>&1 && grep -q "no geNomad virus summary for A3" "$W"/stop1.log'
mv "$W"/held "$S3C"/runs/A3/genomad/gn/A3.contigs_summary/A3.contigs_virus_summary.tsv
grep -v '^A3' "$W"/by_animal.tsv > "$W"/by_animal_short.tsv
ok "the step stops when an animal of S15k is not in by_animal.tsv" '! $PY -I scripts/csc/post/mobility_25.py "$W"/s15k.tsv "$W"/by_animal_short.tsv "$S3C" "$PB" "$W"/bins.tsv "$SET" "$W"/out3 > "$W"/stop2.log 2>&1 && grep -q "A3" "$W"/stop2.log'

[ $fail = 0 ] && echo "all patch 25 checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

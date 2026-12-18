#!/usr/bin/env bash
# Patch 15 on small built trees, standard library, no CSC file read:
#   relative_14.py lens_tests (S14l), pathogen_contigs_12.py acquired on version 3 (S12ac / S12ad),
#   resistance_by_diet_15.py (S15j version 3) and taxon_families_15.py (S12o columns).
# The Kruskal-Wallis values are checked against a second implementation written here (the gamma-series form of
# resistance_v3_tables.py), not against the tested code.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
# row FILE COL=VAL [COL=VAL ...] (a value may hold spaces: one argument per COL=VAL)
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- shared animals: six animals, three diets, two studies ----------------------------------------------------------
{ printf 'sample\truns\tstudy\tspecies\tdiet\tgbp\n'
  printf 'A1\tSRR1\tP1\tsp1\tfruit\t6\nA2\tA2\tP1\tsp2\tnectar\t6\nA3\tA3\tP1\tsp3\tinsect\t6\n'
  printf 'A4\tA4\tP2\tsp3\tinsect\t6\nA5\tA5\tP1\tsp4\tblood\t6\nA6\tA6\tP2\tsp4\tblood\t6\n'; } > "$W"/samples.tsv
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tfruit\tplant\t200\tyes\tyes\tyes\nA2\tP1\tsp2\tnectar\tplant\t100\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tinsect\t150\tyes\tyes\tyes\nA4\tP2\tsp3\tinsect\tinsect\t50\tyes\tyes\tno\n'
  printf 'A5\tP1\tsp4\tblood\tblood\t21\tyes\tyes\tyes\nA6\tP2\tsp4\tblood\tblood\t10\tyes\tno\tno\n'; } > "$W"/by_animal.tsv
for x in A1 A2 A3 A4 A5 A6; do mkdir -p "$W"/samples/$x; printf 'run\ttotal_bp\tcontigs\n%s\t100000000\t1\n' $x > "$W"/samples/$x/summary.tsv; done

# ---- 1. S14l: lens diet tests ---------------------------------------------------------------------------------------
# Kept bins: A1 x2, A3, A4, A5; A2 and A6 none (0). vfdb per animal: 30 0 4 6 5 0.
{ printf 'bin_id\trun_accession\tsample_id\tbin\tvfdb_hits\thuman_commensal_diagnostic_hits_bacteria_only\tanimal_commensal_diagnostic_hits_bacteria_only\n'
  printf 'SRR1__b1\tSRR1\tA1\tb1\t10\t2\t0\nSRR1__b2\tSRR1\tA1\tb2\t20\t0\t1\nA3__b1\tA3\tA3\tb1\t4\t1\t1\n'
  printf 'A4__b1\tA4\tA4\tb1\t6\t0\t3\nA5__b1\tA5\tA5\tb1\t5\t0\t0\n'; } > "$W"/lens.tsv
SET='{"min_mb":20,"n_perm":999,"seed":1,"lens_filter":{}}'
$PY -I $P/relative_14.py lens_tests "$W"/lens.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples "$SET" "$W"/o1 > "$W"/o1.log
T="$W"/o1/lens_diet_tests.tsv
# The second implementation: average ranks, tie-corrected H, chi-square upper tail by the gamma series.
$PY -I - "$W"/expected.tsv <<'EOF'
import math, sys
def sf(x, k):
    a, x2 = k / 2, x / 2; t = 1.0 / a; s = t
    for n in range(1, 400):
        t *= x2 / (a + n); s += t
        if t < 1e-15: break
    return max(0.0, 1 - math.exp(-x2 + a * math.log(x2) - math.lgamma(a)) * s)
def kw(groups):
    v = sorted((x, g) for g, xs in enumerate(groups) for x in xs); n = len(v); rk = {}; i = 0; tie = 0
    while i < n:
        j = i
        while j + 1 < n and v[j + 1][0] == v[i][0]: j += 1
        for k in range(i, j + 1): rk[k] = (i + j) / 2 + 1
        tie += (j - i + 1) ** 3 - (j - i + 1); i = j + 1
    rs = [0.0] * len(groups)
    for k, (x, g) in enumerate(v): rs[g] += rk[k]
    h = (12 / (n * (n + 1)) * sum(rs[g] ** 2 / len(groups[g]) for g in range(len(groups))) - 3 * (n + 1)) / (1 - tie / (n ** 3 - n))
    return h, sf(h, len(groups) - 1)
vf = {"A1": 30, "A2": 0, "A3": 4, "A4": 6, "A5": 5, "A6": 0}
mb = {"A1": 200, "A2": 100, "A3": 150, "A4": 50, "A5": 21, "A6": 10}
diet = {"A1": "p", "A2": "p", "A3": "i", "A4": "i", "A5": "b", "A6": "b"}
def groups(val, members):
    return [[val[a] for a in members if diet[a] == d] for d in "pib" if any(diet[a] == d for a in members)]
with open(sys.argv[1], "w") as h:
    for name, members in (("all", list(vf)), ("two_studies", ["A1", "A2", "A3", "A5"])):
        for m, val in (("vfdb_hits_per_animal", vf), ("vfdb_hits_per_mb", {a: vf[a] / mb[a] for a in vf})):
            H, p = kw(groups(val, members))
            h.write(f"{name}\t{m}\t{H:.4g}\t{p:.4g}\n")
EOF
exp() { awk -F'\t' -v s="$1" -v m="$2" -v c="$3" '$1==s && $2==m {print $c}' "$W"/expected.tsv; }
OUT=animals ok "S14l: all 6 animals counted, A2 and A6 with 0 (no kept bin); 4 animals with a kept bin" '[ "$(row $T animal_set=all measure=vfdb_hits_per_animal)" = 6 ] && [ "$(OUT=animals_with_a_kept_bin row $T animal_set=all measure=vfdb_hits_per_animal)" = 4 ]'
OUT=H ok "S14l: H per animal and per Mb = the second implementation ($(exp all vfdb_hits_per_animal 3), $(exp all vfdb_hits_per_mb 3))" '[ "$(row $T animal_set=all measure=vfdb_hits_per_animal)" = "$(exp all vfdb_hits_per_animal 3)" ] && [ "$(row $T animal_set=all measure=vfdb_hits_per_mb)" = "$(exp all vfdb_hits_per_mb 3)" ]'
OUT=p_asymptotic ok "S14l: asymptotic p = the second implementation ($(exp all vfdb_hits_per_mb 4)), df 2" '[ "$(row $T animal_set=all measure=vfdb_hits_per_mb)" = "$(exp all vfdb_hits_per_mb 4)" ] && [ "$(OUT=df row $T animal_set=all measure=vfdb_hits_per_mb)" = 2 ]'
OUT=p_asymptotic ok "S14l: two_studies = A1 A2 A3 A5 ($(exp two_studies vfdb_hits_per_animal 4))" '[ "$(row $T animal_set=two_studies measure=vfdb_hits_per_animal)" = "$(exp two_studies vfdb_hits_per_animal 4)" ] && [ "$(OUT=animals row $T animal_set=two_studies measure=vfdb_hits_per_animal)" = 4 ]'
OUT=animals ok "S14l: set_b_20mb leaves A6 out (5 animals)" '[ "$(row $T animal_set=set_b_20mb measure=vfdb_hits_per_mb)" = 5 ]'
OUT=plant_median ok "S14l: plant (fruit + nectar) median per animal 15 = (30 + 0) / 2" '[ "$(row $T animal_set=all measure=vfdb_hits_per_animal)" = 15 ]'
ok "S14l: q_bh = BH over the 4 measures of a set (min over ranks of p x 4 / rank)" "$PY -I - '$T' <<'EOF'
import csv, sys
r = [x for x in csv.DictReader(open(sys.argv[1]), delimiter='\t') if x['animal_set'] == 'all']
p = sorted((float(x['p_asymptotic']), i) for i, x in enumerate(r)); q = [0] * 4; m = 1.0
for k in range(4, 0, -1):
    m = min(m, p[k - 1][0] * 4 / k); q[p[k - 1][1]] = m
sys.exit(0 if len(r) == 4 and all(abs(float(x['q_bh']) - q[i]) <= 1e-3 * q[i] for i, x in enumerate(r)) else 1)
EOF"
ok "S14l: 12 rows (3 sets x 4 measures), q_bh_all_sets present" '[ $(($(wc -l < $T) - 1)) = 12 ] && head -1 $T | grep -q q_bh_all_sets'

# ---- 2. S12ac / S12ad on version 3 ----------------------------------------------------------------------------------
# acquired_v3_animal_genes: A1 two units in bins + one without bin; A3 one unit in a bin but acquired_v3 0 (not counted);
# A4 one unit with no bin; A2, A5, A6 no row at all (0).
{ printf 'host_group\trun_accession\tsample_id\tgene_unit\tclass\tacquired_v3\trule\tcontigs\tbins_509\n'
  printf 'fruit\tSRR1\tA1\ttetm\ttetracycline\t1\tr\tk1\tSRR1__b1\nfruit\tSRR1\tA1\tsul1\tsulfonamide\t1\tr\tk2\tSRR1__b1;SRR1__b2\n'
  printf 'fruit\tSRR1\tA1\tblatem\tbeta-lactam\t1\tr\tk3\t\n'
  printf 'insect\tA3\tA3\tmphb\tmacrolide\t0\texcluded\tk1\tA3__b1\ninsect\tA4\tA4\tterm\ttetracycline\t1\tr\tk1\t\n'; } > "$W"/acq_v3.tsv
{ printf 'bin_id\trun_accession\tsample_id\tanalysis_set\tbacterial\teukaryotic_flag\n'
  printf 'SRR1__b1\tSRR1\tA1\tyes\tyes\tno\nSRR1__b2\tSRR1\tA1\tyes\tyes\tno\nA3__b1\tA3\tA3\tyes\tyes\tno\nA4__b1\tA4\tA4\tyes\tyes\tno\n'; } > "$W"/s4.tsv
: > "$W"/excluded.tsv
S12='{"min_mb":20,"n_perm":99,"seed":1}'
$PY -I $P/pathogen_contigs_12.py acquired "$W"/acq_v3.tsv "$W"/s4.tsv "$W"/excluded.tsv "$W"/samples.tsv "$W"/by_animal.tsv "$S12" "$W"/o2 P1 > "$W"/o2.log
A="$W"/o2/acquired_bins_by_animal.tsv
OUT=acquired_genes_bin_n ok "S12ac: A1 2 units in bins (blatem has no bin), A3 0 (acquired_v3 0), A4 0 (no bin)" '[ "$(row $A sample=A1)" = 2 ] && [ "$(row $A sample=A3)" = 0 ] && [ "$(row $A sample=A4)" = 0 ]'
OUT=acquired_genes_bin_n ok "S12ac: animals without a row are animals with 0 (A2, A5, A6); 6 animals" '[ "$(row $A sample=A6)" = 0 ] && [ $(($(wc -l < $A) - 1)) = 6 ]'
OUT=carrier_animals ok "S12ad: 1 carrier of 6 in the all-animals row" '[ "$(row $W/o2/acquired_bins_tests.tsv animal_set=all)" = "1
1" ] || [ "$(row $W/o2/acquired_bins_tests.tsv animal_set=all | head -1)" = 1 ]'
OUT=animals ok "S12ac: plant = fruit + nectar (2 animals)" '[ "$(row $W/o2/acquired_bins_by_diet.tsv animal_set=all diet=plant | head -1)" = 2 ]'

# ---- 3. S15j version 3 ----------------------------------------------------------------------------------------------
B="$W"/s15j; mkdir -p "$B"/bina/runs/SRR1/refined_bins "$B"/bina/runs/A4/refined_bins
printf '>k1\nACGT\n>k2\nACGT\n' > "$B"/bina/runs/SRR1/refined_bins/b1.fa
printf '>k9\nACGT\n' > "$B"/bina/runs/A4/refined_bins/b1.fa
{ printf 'bin_id\tgtdb_domain\n'; printf 'SRR1__b1\tBacteria\nA4__b1\tBacteria\n'; } > "$B"/bft.tsv
{ printf 'run_accession\tsample_id\thost_group\n'
  printf 'SRR1\tA1\tfruit\nA2\tA2\tnectar\nA3\tA3\tinsect\nA4\tA4\tinsect\nA5\tA5\tblood\nA6\tA6\tblood\nBL\tBL\tblank\n'; } > "$B"/animals.tsv
{ printf 'host_group\trun_accession\tsample_id\tcarrier_v3\tacquired_genes_contig_n\n'
  printf 'fruit\tSRR1\tA1\t1\t3\nnectar\tA2\tA2\t0\t0\ninsect\tA3\tA3\t0\t0\ninsect\tA4\tA4\t1\t1\nblood\tA5\tA5\t0\t0\nblood\tA6\tA6\t0\t0\n'; } > "$B"/by_animal.tsv
# Units: tetm, sul1 (class with biocide), blatem; A4 term. Curation: blaoxa85-like native on mobile = sul1 here.
{ printf 'host_group\trun_accession\tsample_id\tgene_unit\tclass\tacquired_v3\trule\tcontigs\tbins_509\n'
  printf 'fruit\tSRR1\tA1\ttetm\ttetracycline\t1\tr\tk1\tSRR1__b1\nfruit\tSRR1\tA1\tsul1\tbiocide;sulfonamide\t1\tr\tk2\tSRR1__b1\n'
  printf 'fruit\tSRR1\tA1\tblatem\tbeta-lactam\t1\tr\tk3\t\ninsect\tA3\tA3\tmphb\tmacrolide\t0\texcluded\tk1\t\n'
  printf 'insect\tA4\tA4\tterm\ttetracycline\t1\tr\tk9\tA4__b1\n'; } > "$B"/genes.tsv
{ printf 'megares_group\tgene_key\tnative_on_mobile_element\n'; printf 'SUL1\tsul1\t1\nTETM\ttetm\t0\n'; } > "$B"/curation.tsv
{ printf 'host_group\trun_accession\tgene_set\tgene\tcontigs_bacteria_only\tbin_list_bacteria_only\n'
  printf 'fruit\tSRR1\tresistome_intrinsic\tacrb\t1\tb1\nnectar\tA2\tresistome_intrinsic\tacrb\t1\t\n'
  printf 'insect\tA3\tresistome_intrinsic\tmdtk\t1\t\ninsect\tA4\tresistome_species_intrinsic\tcgb1\t1\tb1\n'
  printf 'blank\tBL\tresistome_intrinsic\tzzz\t1\t\n'; } > "$B"/level.tsv
{ printf 'route\thost_group\trun_accession\tcontig\tbacteria_only\tcurated_category\tgene_unit\n'
  printf 'contigs\tfruit\tSRR1\tk1\t1\tbiocide_metal\tqaca\ncontigs\tinsect\tA3\tk5\t1\tbiocide_metal\tcopa\n'
  printf 'contigs\tinsect\tA4\tk9\t1\trequires_mutation\tgyra\ncontigs\tblood\tA5\tk1\t1\trequires_mutation\tparc\n'
  printf 'contigs\tblood\tA5\tk2\t0\tbiocide_metal\tdropped\nreads\tblood\tA5\t\t1\tbiocide_metal\treadonly\n'; } > "$B"/hits.tsv
{ printf 'host_group\tanimals_n\tintrinsic_genes_contig\tintrinsic_genes_bin_509\tspecies_intrinsic_genes_contig\tspecies_intrinsic_genes_bin_509\tbiocide_metal_genes_contig\tbiocide_metal_genes_bin_509\n'
  printf 'All animals\t6\t2\t1\t1\t1\t2\t1\n'; } > "$B"/t4.tsv
run15() { $PY -I $P/resistance_by_diet_15.py "$W"/samples.tsv "$B"/animals.tsv "$B"/by_animal.tsv "$B"/genes.tsv "$B"/level.tsv "$B"/hits.tsv "$B"/bft.tsv "$B"/bina "$B"/curation.tsv "$1" "$B"/out.tsv; }
run15 "$B"/t4.tsv > "$B"/run.log
J="$B"/out.tsv
OUT=animals_with_acquired_gene_of_n ok "S15j: plant = fruit + nectar 1/2, insect 1/2, all 2/6 (blank left out)" '[ "$(row $J diet=plant)" = 1/2 ] && [ "$(row $J diet=insect)" = 1/2 ] && [ "$(row "$J" "diet=All animals")" = 2/6 ]'
OUT=acquired_genes_contig ok "S15j: acquired 4 in all (tetm sul1 blatem term; mphb acquired_v3 0 not counted)" '[ "$(row "$J" "diet=All animals")" = 4 ]'
OUT=acquired_genes_bin ok "S15j: acquired in bins 3 (blatem has none)" '[ "$(row "$J" "diet=All animals")" = 3 ]'
OUT=acquired_native_on_mobile_genes_contig ok "S15j: native on mobile 1 (sul1, curation flag)" '[ "$(row "$J" "diet=All animals")" = 1 ]'
OUT=acquired_biocide_class_genes_contig ok "S15j: acquired with the biocide class 1 (sul1)" '[ "$(row "$J" "diet=All animals")" = 1 ]'
OUT=requires_mutation_genes_contig ok "S15j: needs a mutation: all 2 (gyra, parc), insect bin 1 (gyra on A4__b1)" '[ "$(row "$J" "diet=All animals")" = 2 ] && [ "$(OUT=requires_mutation_genes_bin row $J diet=insect)" = 1 ]'
OUT=biocide_metal_genes_contig ok "S15j: biocide-metal 2 (not the eukaryotic-contig or read hits), 1 in a bin" '[ "$(row "$J" "diet=All animals")" = 2 ] && [ "$(OUT=biocide_metal_genes_bin row "$J" "diet=All animals")" = 1 ]'
OUT=intrinsic_genes_contig ok "S15j: intrinsic plant 1 (acrb in fruit and nectar counted once), blank left out" '[ "$(row $J diet=plant)" = 1 ] && [ "$(row "$J" "diet=All animals")" = 2 ]'
sed 's/^All animals\t6\t2/All animals\t6\t3/' "$B"/t4.tsv > "$B"/t4_bad.tsv
ok "S15j: stops when the All animals row disagrees with table4_v2" '! run15 "$B"/t4_bad.tsv > "$B"/bad.log 2>&1 && grep -q "differs from" "$B"/bad.log'

# ---- 4. S12o family columns -----------------------------------------------------------------------------------------
F="$W"/fam; mkdir -p "$F"/samples/A1/kraken2
{ printf '100\t10\t0\tR\t1\troot\n50\t5\t0\tD\t2\t  Bacteria\n40\t4\t0\tF\t1903409\t    Erwiniaceae\n'
  printf '30\t3\t0\tG\t551\t      Erwinia\n20\t2\t2\tS\t3065\t        Erwinia aphidicola\n'
  printf '10\t1\t0\tF\t32033\t    Xanthomonadaceae\n5\t1\t1\tG\t2370\t      Xylella\n'; } > "$F"/samples/A1/kraken2/report.txt
printf 'A1\n' > "$F"/post.txt
{ printf 'label\tgroup\trank\tncbi_name\n'
  printf 'Erwinia aphidicola\tplant_associated\tspecies\tErwinia aphidicola\nXylella\tplant_pathogen\tgenus\tXylella\nPantoea_A\tplant_associated\tgenus\t\n'; } > "$F"/taxa.tsv
{ printf 'label\tbin_id\tleft_out\n'; printf 'Erwinia aphidicola\tA1__b1\tno\nXylella\tA1__b2\tyes\n'; } > "$F"/bins.tsv
{ printf 'bin_id\tgtdb_genus\tgtdb_family\n'
  printf 'A1__b1\tg__Erwinia\tf__Enterobacteriaceae\nA1__b2\tg__Xylella\tf__Xanthomonadaceae\nA1__b3\tg__Pantoea\tf__Enterobacteriaceae\n'; } > "$F"/s4.tsv
$PY -I $P/taxon_families_15.py targets "$F"/taxa.tsv "$F"/bins.tsv "$F"/s4.tsv "$F"/samples "$F"/post.txt "$F"/fam.tsv > "$F"/run.log
OUT=gtdb_family ok "S12o: Erwinia aphidicola GTDB Enterobacteriaceae (kept bin), NCBI Erwiniaceae" '[ "$(row $F/fam.tsv "label=Erwinia aphidicola")" = Enterobacteriaceae ] && [ "$(OUT=ncbi_family row $F/fam.tsv "label=Erwinia aphidicola")" = Erwiniaceae ]'
OUT=gtdb_family_source ok "S12o: Xylella from its left-out bin row (any bin row), NCBI Xanthomonadaceae" '[ "$(row $F/fam.tsv label=Xylella)" = "any bin row" ] && [ "$(OUT=ncbi_family row $F/fam.tsv label=Xylella)" = Xanthomonadaceae ]'
OUT=gtdb_family ok "S12o: Pantoea_A with no bin: GTDB family of the genus bins, NCBI NA (not in the report)" '[ "$(row $F/fam.tsv label=Pantoea_A)" = Enterobacteriaceae ] && [ "$(OUT=ncbi_family row $F/fam.tsv label=Pantoea_A)" = NA ]'
{ printf 'taxon\tbins\n'; printf 'Xylella\t1\nUnknown\t0\n'; } > "$F"/s12o.tsv
$PY -I $P/taxon_families_15.py add "$F"/s12o.tsv taxon "$F"/fam.tsv "$F"/s12o_fam.tsv > /dev/null
ok "S12o add: the four columns after the key column, NA for an unknown key" '[ "$(head -1 $F/s12o_fam.tsv)" = "$(printf "taxon\tgtdb_family\tgtdb_family_source\tncbi_family\tncbi_family_source\tbins")" ] && [ "$(OUT=gtdb_family row $F/s12o_fam.tsv taxon=Unknown)" = NA ]'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }

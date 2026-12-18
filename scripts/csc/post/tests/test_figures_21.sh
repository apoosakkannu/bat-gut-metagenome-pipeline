#!/usr/bin/env bash
# Patch 21 (figures_21.py, figure_s1_21.py) on small built tables, no CSC file read. Needs matplotlib, numpy and pandas
# (PY, default treeplot_python on PATH, else python3); skani is a stub written here, so no genome is compared.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-$(command -v treeplot_python || command -v python3)}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
F="$PY -I $P/figures_21.py"
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
T=$'\t'
col() { awk -F'\t' -v a="$2" -v b="$3" -v c="$4" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $1==a && $2==b {print $h[c]}' "$1"; }

# ---- 1. S12am: pairs of four bins -----------------------------------------------------------------------------------
# Bins 96__bin.10 and F_1368__bin.4 under samples/<run>/bins/refined_bins, F_1381__bin.7 and 17_19__bin.2 (low quality)
# only under the stage 3m analysis folder. The stub skani reports 5 of the 6 pairs (17_19 x F_1381 missing) with
# 96 as the query of the F_1368 pair, so its aligned fractions must be swapped.
mkdir -p "$W"/s/96/bins/refined_bins "$W"/s/F_1368/bins/refined_bins "$W"/a/runs/F_1381/refined_bins "$W"/a/runs/17_19/refined_bins "$W"/bin
for f in s/96/bins/refined_bins/bin.10 s/F_1368/bins/refined_bins/bin.4 a/runs/F_1381/refined_bins/bin.7 a/runs/17_19/refined_bins/bin.2; do
  echo ">c1" > "$W"/$f.fa; echo ACGT >> "$W"/$f.fa; done
{ echo "bin_id${T}quality${T}diet${T}study${T}gtdb_closest_ani"
  echo "96__bin.10${T}high${T}insect${T}P1${T}98.2"; echo "F_1368__bin.4${T}medium${T}blood${T}P2${T}97.9"
  echo "F_1381__bin.7${T}high${T}blood${T}P2${T}98.0"; echo "17_19__bin.2${T}low${T}insect${T}P3${T}96.5"; } > "$W"/s12ah.tsv
cat > "$W"/bin/skani <<EOF
#!/bin/bash
[ "\$1" = --version ] && { echo "skani 0.4.0"; exit 0; }
out=""; prev=""; for a in "\$@"; do [ "\$prev" = -o ] && out=\$a; prev=\$a; done
echo "\$@" > "$W"/skani_args.txt
S=$W/s; A=$W/a
{ printf 'Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n'
  printf '%s\t%s\t96.87\t70.1\t65.2\tx\ty\n' \$S/F_1368/bins/refined_bins/bin.4.fa \$S/96/bins/refined_bins/bin.10.fa
  printf '%s\t%s\t97.02\t71.0\t66.0\tx\ty\n' \$S/96/bins/refined_bins/bin.10.fa \$A/runs/F_1381/refined_bins/bin.7.fa
  printf '%s\t%s\t95.10\t40.0\t30.0\tx\ty\n' \$S/96/bins/refined_bins/bin.10.fa \$A/runs/17_19/refined_bins/bin.2.fa
  printf '%s\t%s\t99.10\t80.0\t81.0\tx\ty\n' \$S/F_1368/bins/refined_bins/bin.4.fa \$A/runs/F_1381/refined_bins/bin.7.fa
  printf '%s\t%s\t94.00\t20.0\t25.0\tx\ty\n' \$S/F_1368/bins/refined_bins/bin.4.fa \$A/runs/17_19/refined_bins/bin.2.fa; } > "\$out"
EOF
chmod +x "$W"/bin/skani
PATH="$W/bin:$PATH" $F pairs "$W"/s12ah.tsv "$W"/s "$W"/a "--min-af 0" "$W"/pairs.tsv > "$W"/pairs.log 2>&1
ok "S12am: 6 pairs of 4 bins" '[ $(($(wc -l < "$W"/pairs.tsv) - 1)) = 6 ]'
ok "S12am: 96 x F_1368 ANI 96.87, af_a = share of 96 (the query) 65.2, af_b 70.1" '[ "$(col "$W"/pairs.tsv 96__bin.10 F_1368__bin.4 ani)" = 96.87 ] && [ "$(col "$W"/pairs.tsv 96__bin.10 F_1368__bin.4 af_a)" = 65.2 ] && [ "$(col "$W"/pairs.tsv 96__bin.10 F_1368__bin.4 af_b)" = 70.1 ]'
ok "S12am: 96 x F_1381 ANI 97.02, af_a 71.0 (96 is the reference)" '[ "$(col "$W"/pairs.tsv 96__bin.10 F_1381__bin.7 ani)" = 97.02 ] && [ "$(col "$W"/pairs.tsv 96__bin.10 F_1381__bin.7 af_a)" = 71.0 ]'
ok "S12am: pairs with 17_19 are low_quality_pair = yes, the others no" '[ "$(col "$W"/pairs.tsv 96__bin.10 17_19__bin.2 low_quality_pair)" = yes ] && [ "$(col "$W"/pairs.tsv F_1368__bin.4 F_1381__bin.7 low_quality_pair)" = no ]'
ok "S12am: a pair skani does not report is NA with a note" '[ "$(col "$W"/pairs.tsv F_1381__bin.7 17_19__bin.2 ani)" = NA ] && [ -n "$(col "$W"/pairs.tsv F_1381__bin.7 17_19__bin.2 note)" ]'
ok "S12am: skani triangle -E with --min-af 0 on the four FASTA files (both folders)" 'grep -q -- "triangle -E --min-af 0" "$W"/skani_args.txt && grep -q "a/runs/17_19/refined_bins/bin.2.fa" "$W"/skani_args.txt'
ok "S12am: skani version recorded" '[ "$(col "$W"/pairs.tsv 96__bin.10 F_1368__bin.4 skani_version)" = "skani 0.4.0" ]'
ok "S12am: a bin without a FASTA stops" '! PATH="$W/bin:$PATH" $F pairs <(sed "s/^96__bin.10/96__bin.99/" "$W"/s12ah.tsv) "$W"/s "$W"/a "--min-af 0" "$W"/x.tsv >/dev/null 2>&1'

# ---- 2. figure tables: eight animals, plant 2 (fruit + nectar), insect 3, blood 3 -------------------------------------
$PY -I - "$W" <<'EOF'
import csv, sys
W = sys.argv[1]
def wr(name, cols, rows):
    with open(f"{W}/{name}", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
A = [("A1", "plant", 100), ("A2", "plant", 50), ("A3", "insect", 200), ("A4", "insect", 20), ("A5", "insect", 40),
     ("A6", "blood", 10), ("A7", "blood", 80), ("A8", "blood", 25)]
present = {"A1": "Escherichia coli;Klebsiella", "A2": "Escherichia coli", "A3": "Klebsiella", "A4": "",
           "A5": "Escherichia coli;Bartonella", "A6": "Bartonella", "A7": "Bartonella;Escherichia coli", "A8": ""}
hl = {"A1": 2, "A2": 1, "A3": 1, "A4": 0, "A5": 1, "A6": 0, "A7": 1, "A8": 0}
al = {"A1": 0, "A2": 0, "A3": 0, "A4": 0, "A5": 1, "A6": 1, "A7": 1, "A8": 0}
wr("by_animal.tsv", ["sample", "study", "diet", "set_b_mb", "in_all", "taxa_present_0.05pct", "human_list_taxa_n_0.05pct",
                     "animal_list_taxa_n_0.05pct"],
   [{"sample": s, "study": "P1", "diet": d, "set_b_mb": mb, "in_all": "yes", "taxa_present_0.05pct": present[s],
     "human_list_taxa_n_0.05pct": hl[s], "animal_list_taxa_n_0.05pct": al[s]} for s, d, mb in A])
wr("samples.tsv", ["sample", "runs", "study", "diet"], [{"sample": s, "runs": f"R{s}", "study": "P1", "diet": d} for s, d, _ in A])
wr("s12x.tsv", ["label", "contig_animals", "list"], [{"label": "Escherichia coli", "contig_animals": 4, "list": "human_list"},
   {"label": "Bartonella", "contig_animals": 3, "list": "animal_list"}, {"label": "Klebsiella", "contig_animals": 2, "list": "human_list"}])
med = {("human_list", "plant"): 1.5, ("human_list", "insect"): 1, ("human_list", "blood"): 0,
       ("animal_list", "plant"): 0, ("animal_list", "insect"): 0, ("animal_list", "blood"): 1}
wr("s12ae.tsv", ["presence_rule", "animal_set", "level", "name", "diet", "median"],
   [{"presence_rule": "0.05pct", "animal_set": "all", "level": "list", "name": n, "diet": d, "median": m} for (n, d), m in med.items()])
# q_bh = permutation q, q_bh_asymptotic = asymptotic q (the one Figure 2 B draws, patch 24): different values on purpose
wr("s12af.tsv", ["presence_rule", "animal_set", "level", "name", "q_bh_asymptotic", "q_bh"],
   [{"presence_rule": "0.05pct", "animal_set": "all", "level": "list", "name": n, "q_bh_asymptotic": qa, "q_bh": q}
    for n, qa, q in (("human_list", 0.0039, 0.0038), ("animal_list", 3e-05, 0.0002))])
# VFDB hits: A1 2 (in RA1, ; and , split), A3 4, A7 2; RZ is no animal
wr("contigs.tsv", ["run_accession", "vfdb_genes_bacteria_only"], [{"run_accession": "RA1", "vfdb_genes_bacteria_only": "a;b"},
   {"run_accession": "RA3", "vfdb_genes_bacteria_only": "a,b;c;d"}, {"run_accession": "RA7", "vfdb_genes_bacteria_only": "x;y"},
   {"run_accession": "RZ", "vfdb_genes_bacteria_only": "q"}])
# per Mb medians: plant (0.02, 0) -> 0.01; insect (0.02, 0, 0) -> 0; blood (0, 0.025, 0) -> 0
s14m = [{"row_type": "diet", "animal_set": "all", "scale": "per_mb", "diet": d, "median": m, "total_hits": ""} for d, m in
        (("plant", 0.01), ("insect", 0), ("blood", 0))]
s14m += [{"row_type": "diet", "animal_set": "all", "scale": "per_mb", "diet": "all", "median": 0, "total_hits": 8},
         {"row_type": "test", "animal_set": "all", "scale": "per_mb", "diet": "plant;insect;blood", "median": 0, "q_bh": 0.2}]
wr("s14m.tsv", ["row_type", "animal_set", "scale", "diet", "median", "total_hits", "q_bh"], s14m)
wr("s14k.tsv", ["diet", "source_column", "per_mb_median", "per_mb_q1", "per_mb_q3"],
   [{"diet": d, "source_column": f"{l}_commensal_diagnostic_hits_bacteria_only", "per_mb_median": 0.5, "per_mb_q1": 0, "per_mb_q3": 1}
    for d in ("plant", "insect", "blood") for l in ("human", "animal")])
wr("s14l.tsv", ["animal_set", "measure", "q_bh", "plant_median", "insect_median", "blood_median"],
   [{"animal_set": "all", "measure": f"{l}_commensal_diagnostic_hits_bacteria_only_per_mb", "q_bh": 0.7, "plant_median": 0.5,
     "insect_median": 0.5, "blood_median": 0.5} for l in ("human", "animal")])
# Figure 4: genes per animal; S15k classes; multidrug and biocide on the same two animals
genes = {"A1": 2, "A2": 0, "A3": 1, "A4": 3, "A5": 0, "A6": 1, "A7": 4, "A8": 0}
wr("per_animal.tsv", ["run_accession", "diet", "genes_on_contigs", "genes_per_mb"],
   [{"run_accession": s, "diet": d, "genes_on_contigs": genes[s], "genes_per_mb": genes[s] / mb} for s, d, mb in A])
k = [("A1", "tetracycline"), ("A1", "multidrug;biocide"), ("A3", "macrolide-lincosamide-streptogramin"), ("A4", "unclassified"),
     ("A4", "tetracycline"), ("A6", "tetracycline"), ("A7", "multidrug;biocide"), ("A7", "unclassified")]
wr("s15k.tsv", ["run_accession", "gene_unit", "drug_class"], [{"run_accession": s, "gene_unit": f"g{i}", "drug_class": c} for i, (s, c) in enumerate(k)])
wr("s15m.tsv", ["drug_class", "gene_units", "pct_of_gene_units", "animals"],
   [{"drug_class": c, "gene_units": 1, "pct_of_gene_units": "12.5", "animals": n} for c, n in
    (("tetracycline", 3), ("multidrug", 2), ("biocide", 2), ("unclassified", 2), ("macrolide-lincosamide-streptogramin", 1))])
wr("s15n.tsv", ["diet", "median_genes_on_contigs", "median_genes_per_mb", "animal_set"],
   [{"diet": d, "median_genes_on_contigs": g, "median_genes_per_mb": m, "animal_set": "all animals"} for d, g, m in
    (("plant", 1, 0.01), ("insect", 1, 0.005), ("blood", 1, 0.05))])
wr("s15o.tsv", ["comparison", "measure", "q_bh"], [{"comparison": "all animals", "measure": m, "q_bh": 0.3} for m in ("genes_on_contigs", "genes_per_mb")])
# Figure 5: two families, every animal
wr("s5e.tsv", ["sample", "study", "diet", "family_id", "genes_per_mb"],
   [{"sample": s, "study": "P1", "diet": d, "family_id": f, "genes_per_mb": i + j} for j, f in enumerate(("cellulose", "chitin"))
    for i, (s, d, _) in enumerate(A)])
wr("s5g.tsv", ["family_id", "scope", "q_BH"], [{"family_id": f, "scope": "all_animals", "q_BH": 0.04} for f in ("cellulose", "chitin")])
EOF
D='"diets":[["plant","Plant-eating","#009E73"],["insect","Insect-eating","#0072B2"],["meat","Meat-eating","#D55E00"],["fish","Fish-eating","#332288"],["blood","Blood-feeding","#AA4499"]]'
S2="{$D,\"numbers\":{\"S12x\":\"S12x\",\"S12ae\":\"S12ae\",\"S12af\":\"S12af\",\"S14k\":\"S14k\",\"S14l\":\"S14l\",\"S14m\":\"S14m\"}}"
f2() { $F figure2 "$W"/${1:-s12x}.tsv "$W"/by_animal.tsv "$W"/s12ae.tsv "$W"/s12af.tsv "$W"/contigs.tsv "$W"/samples.tsv "$W"/s14k.tsv "$W"/s14l.tsv "$W"/s14m.tsv "$S2" "$W"/${2:-f}; }
f2 > "$W"/f2.log 2>&1 || cat "$W"/f2.log
ok "Figure 2: PNG, PDF, legend and check written, all checks agree" '[ -s "$W"/f/figure_2.png ] && [ -s "$W"/f/figure_2.pdf ] && ! grep -q "	NO$" "$W"/f/figure_2_check.tsv'
ok "Figure 2: A per-diet sums equal S12x (E. coli 4, Bartonella 3, Klebsiella 2)" '[ $(grep -c "^A: animals with .*	yes$" "$W"/f/figure_2_check.tsv) = 3 ]'
ok "Figure 2: C hits on the animals = 8 (RZ left out)" 'grep -q "^C: VFDB hits on the animals (vs S14m total_hits)	8	8	yes" "$W"/f/figure_2_check.tsv'
ok "Figure 2: PNG is 170 mm wide at 600 dpi (4015 px)" '$PY -c "import matplotlib.image as m; import sys; sys.exit(0 if m.imread(\"$W/f/figure_2.png\").shape[1] == 4015 else 1)"'
ok "Figure 2: the C table fits, 3 decimals everywhere, quartiles on a second line" 'grep -q "^every cell of the table fits" "$W"/f/figure_2_check.tsv'
ok "Figure 2 legend calls the brackets the interquartile range" 'grep -q "median above and the interquartile range (first to third quartile over the animals of the diet) in brackets below" "$W"/f/figure_2_legend.txt'
ok "Figure 2 legend names S12x, S12ae, S12af, S14m, S14k, S14l and the n per diet" 'for t in S12x S12ae S12af S14m S14k S14l; do grep -q "$t" "$W"/f/figure_2_legend.txt || exit 1; done; grep -q "2 plant-eating, 3 insect-eating, 3 blood-feeding animals (8)" "$W"/f/figure_2_legend.txt'
ok "Figure 2 B: q drawn from S12af q_bh_asymptotic (0.0039 and < 0.001), not the permutation q_bh (0.0038)" 'grep -q "^B: human_list q drawn = S12af q_bh_asymptotic (permutation q_bh 0.0038 not used)	q = 0.0039	0.0039	yes" "$W"/f/figure_2_check.tsv && grep -q "^B: animal_list q drawn = S12af q_bh_asymptotic (permutation q_bh 0.0002 not used)	q < 0.001	3e-05	yes" "$W"/f/figure_2_check.tsv'
ok "Figure 2 legend: B q is the BH q of the asymptotic p, column q_bh_asymptotic of S12af" 'grep -q "q is the Benjamini-Hochberg q of the asymptotic p, column q_bh_asymptotic of Supplementary Table S12af" "$W"/f/figure_2_legend.txt'
cut -f1-4,6 "$W"/s12af.tsv > "$W"/s12af_perm_only.tsv; cp "$W"/s12af.tsv "$W"/s12af_keep.tsv; cp "$W"/s12af_perm_only.tsv "$W"/s12af.tsv
ok "Figure 2 stops when S12af has no q_bh_asymptotic column" '! f2 s12x fnoasym >/dev/null 2>&1'
cp "$W"/s12af_keep.tsv "$W"/s12af.tsv
sed 's/^Escherichia coli\t4/Escherichia coli\t5/' "$W"/s12x.tsv > "$W"/s12x_bad.tsv
ok "Figure 2 stops when the per-diet sum differs from S12x" '! f2 s12x_bad fbad >/dev/null 2>&1'

S4="{$D,\"numbers\":{\"S15k\":\"S15k\",\"S15m\":\"S15m\",\"S15n\":\"S15n\",\"S15o\":\"S15o\"},\"merge\":[[[\"multidrug\",\"biocide\"],\"multidrug and biocide\"]],\"abbreviations\":{\"macrolide-lincosamide-streptogramin\":\"MLS\"}}"
f4() { $F figure4 "$W"/per_animal.tsv "$W"/${1:-s15k}.tsv "$W"/s15m.tsv "$W"/s15n.tsv "$W"/s15o.tsv "${2:-$S4}" "$W"/${3:-f}; }
f4 > "$W"/f4.log 2>&1 || cat "$W"/f4.log
ok "Figure 4: written, all checks agree" '[ -s "$W"/f/figure_4.pdf ] && ! grep -q "	NO$" "$W"/f/figure_4_check.tsv'
ok "Figure 4: multidrug and biocide on the same animals, one row in the legend" 'grep -q "multidrug and biocide genes are carried by the same 2 animals" "$W"/f/figure_4_legend.txt'
ok "Figure 4 legend: unclassified explained with S15m's numbers" 'grep -q "Unclassified: the database names no drug class for the gene (1 gene units, 12.5 %, in 2 animals; Supplementary Table S15m)" "$W"/f/figure_4_legend.txt'
awk -F'\t' 'BEGIN{OFS="\t"} $1=="A7" && $3=="multidrug;biocide"{$3="multidrug"} 1' "$W"/s15k.tsv > "$W"/s15k_bad.tsv
ok "Figure 4 stops when multidrug and biocide carriers differ" '! f4 s15k_bad "$S4" fbad >/dev/null 2>&1'
ok "Figure 4 stops when a class to merge is missing" '! f4 s15k "${S4/biocide\"]/disinfectant\"]}" fbad >/dev/null 2>&1'

S5="{$D,\"numbers\":{\"S5e\":\"S5e\",\"S5g\":\"S5g\"}}"
$F figure5 "$W"/s5e.tsv "$W"/s5g.tsv "$S5" "$W"/f > "$W"/f5.log 2>&1 || cat "$W"/f5.log
ok "Figure 5: written, legend with 2 families, S5e to S5g and the n per diet" '[ -s "$W"/f/figure_5.png ] && grep -q "Marker genes of the 2 substrate families per Mb of screened contigs" "$W"/f/figure_5_legend.txt && grep -q "S5e to S5g" "$W"/f/figure_5_legend.txt && grep -q "2 plant-eating, 3 insect-eating, 3 blood-feeding" "$W"/f/figure_5_legend.txt'
ok "Figure 5: no overlapping tick labels" '! grep -q "	NO$" "$W"/f/figure_5_check.tsv'

# ---- 3. Supplementary Figure S1: six sheet diets (fruit 10 + nectar 3 -> plant-eating 13), patch 22 caption ---------------
$PY -I - "$W" <<'EOF'
import csv, json, random, sys
W = sys.argv[1]; r = random.Random(1)
n = {"Insect": 137, "Blood": 96, "Fruit": 10, "Nectar": 3, "Meat": 11, "Fish": 13}
cols = ["run_accession", "sample_id", "group", "host", "raw_bases_gbp", "host_share", "human_share", "bins_analysis_set",
        "blank_like", "low_load", "raw_read_pairs", "host_free_pairs", "assembly_size_mb", "n50_bp", "contigs_ge_1500bp",
        "bins_high_quality", "bins_medium_quality", "bins_low_quality", "binned", "country", "sample_type", "species", "host_group"]
rows, k = [], 0
for h, m in n.items():
    for _ in range(m):
        k += 1
        rows.append({"run_accession": f"R{k}", "sample_id": f"S{k}", "group": "sample", "host": h, "raw_bases_gbp": r.uniform(5, 20),
                     "host_share": r.random(), "human_share": r.random() / 10, "bins_analysis_set": r.randint(0, 40),
                     "raw_read_pairs": 1e7, "host_free_pairs": 5e6, "assembly_size_mb": 100, "n50_bp": 1000, "contigs_ge_1500bp": 10,
                     "bins_high_quality": 1, "bins_medium_quality": 1, "bins_low_quality": 1, "binned": 0.5, "country": "X",
                     "sample_type": "faeces", "species": "sp", "host_group": h.lower()})
for b in ("Blank2", "Blank3"):
    rows.append({**rows[0], "run_accession": b, "sample_id": f"{b}_shotgun", "group": "control", "host": "control"})
with open(f"{W}/s1.tsv", "w", newline="") as h:
    w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore"); w.writeheader(); w.writerows(rows)
hues = ["#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7", "#e8a33d", "#d6457d"]
json.dump({"expected_animals": k, "expected_blanks": ["Blank2", "Blank3"], "jitter_seed": 1,
           "hosts": [{"host": h, "label": h, "colour": c} for h, c in zip(n, hues)]}, open(f"{W}/s1_settings.json", "w"))
open(f"{W}/no_blank_like.tsv", "w").write("run_accession\n")
EOF
DJ='[["plant","Plant-eating","#009E73"],["insect","Insect-eating","#0072B2"],["meat","Meat-eating","#D55E00"],["fish","Fish-eating","#332288"],["blood","Blood-feeding","#AA4499"]]'
if $PY -I $P/figure_s1_21.py "$W"/s1_settings.json "$W"/s1.tsv "$W"/no_blank_like.tsv "$DJ" "$W"/s1.png "$W"/s1.pdf "$W"/s1.txt "$W"/s1_check.tsv > "$W"/s1.log 2>&1; then
  ok "S1: no overlapping tick labels, 270 animals over the diets" '! grep -q "	NO$" "$W"/s1_check.tsv && grep -q "^animals over the diets.*	270	270	yes" "$W"/s1_check.tsv'
  ok "S1: fruit (10) and nectar (3) drawn as plant-eating 13, diet order plant, insect, meat, fish, blood" 'grep -q "S1 by diet: plant 13, insect 137, meat 11, fish 13, blood 96" "$W"/s1.log'
  ok "S1 caption: paper-ready first line with the n per diet" 'head -1 "$W"/s1.txt | grep -qx "Supplementary Figure S1. Sequencing yield, host and human read share and analysed bins of the 270 animals, by diet (plant-eating 13, insect-eating 137, meat-eating 11, fish-eating 13, blood-feeding 96)."'
  ok "S1 caption: panels A to C as patch 10e, no host group, script, rule or table-building text" 'grep -q "^(A) Raw yield per sample in Gbp. (B) Share of QC-passed reads" "$W"/s1.txt && grep -q "not compared between diets" "$W"/s1.txt && ! grep -qiE "host group|built from|table1_fig1|\\brule\\b|patch" "$W"/s1.txt'
  ok "S1 caption: panel C says analysed bins, never analysis-set" 'grep -q "(C) Analysed bins per sample on a symmetric log axis" "$W"/s1.txt && grep -q "and analysed bins of the 270 animals" "$W"/s1.txt && ! grep -qi "analysis-set" "$W"/s1.txt'
  ok "S1: the S1 table itself is not changed (fruit and nectar still there)" 'grep -q "	Nectar	" "$W"/s1.tsv'
else
  sed -n '1,20p' "$W"/s1.log; ok "S1 wrapper ran" false
fi
awk -F'\t' 'BEGIN{OFS="\t"} NR==2{$4="Grass"} 1' "$W"/s1.tsv > "$W"/s1_bad.tsv
ok "S1 stops on a host that is not a diet" '! $PY -I $P/figure_s1_21.py "$W"/s1_settings.json "$W"/s1_bad.tsv "$W"/no_blank_like.tsv "$DJ" "$W"/x.png "$W"/x.pdf "$W"/x.txt "$W"/x.tsv >/dev/null 2>&1'

[ $fail = 0 ] && echo "all patch 21 checks passed" || { echo "SOME CHECKS FAILED"; exit 1; }

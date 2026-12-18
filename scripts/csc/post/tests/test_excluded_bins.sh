#!/usr/bin/env bash
# scripts/csc/post/excluded_bins.py on a small built tree, downstream of the real patch 9 script: the excluded list
# comes from patch 9's tables, an excluded bin is gone from every filtered table while the unfiltered table still
# has it, S. chromogenes / Enterobacter / E. coli are not removed, contigs of excluded bins leave the contig tables,
# unbinned contigs of an excluded taxon stay (and are counted), identical bins of one animal are counted once, and
# the Kraken2 contig profile is recounted. Standard library, nothing downloaded, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"

# Sheet: five diet groups, four studies, samples on both sides of the 5 Gbp floor.
{ printf 'sample\truns\tstudy\tdiet\tgbp\n'
  printf 'A1\tRUN_A1\tPRJ1\tinsect\t12.0\n'
  printf 'A2\tRUN_A2\tPRJ1\tinsect\t11.0\n'
  printf 'A3\tRUN_A3\tPRJ1\tinsect\t2.0\n'
  printf 'A4\tRUN_A4\tPRJ2\tfruit\t9.0\n'
  printf 'A5\tRUN_A5\tPRJ2\tnectar\t1.5\n'
  printf 'A6\tRUN_A6\tPRJ2\tblood\t3.0\n'
  printf 'A7\tRUN_A7\tPRJ3\tfish\t8.0\n'
  printf 'A8\tRUN_A8\tPRJ3\tmeat\t7.0\n'
  printf 'A9\tRUN_A9\tPRJ4\tblood\t1.0\n'
  printf 'A10\tRUN_A10\tPRJ4\tblood\t2.0\n'
  printf 'A11\tRUN_A11\tPRJ4\tblood\t3.0\n'
  printf 'A12\tRUN_A12\tPRJ4\tblood\t4.0\n'
  printf 'A13\tRUN_A13\tPRJ4\tblood\t2.5\n'; } > "$W"/samples.tsv

# S4 + one FASTA per refined bin (samples/<sheet sample>/bins/refined_bins/<bin>.fa). Every bin has 2 contigs of
# 1,000 and 2,000 bp named after the bin, except where a duplicate shares the contig names of its twin.
s4=$W/S4_bins.tsv
printf 'bin_id\trun_accession\tsample_id\thost\tbin\tquality\tcheckm2_completeness\tcheckm2_contamination\tsize_bp\tcontigs\tmean_depth\tgtdb_classification\tgtdb_genus\tgtdb_species\thas_gtdb_species\tbacterial\tanalysis_set\n' > "$s4"
b() {  # run bin genus species [analysis_set] [contig prefix]
  local s=${1#RUN_} pre=${6:-${1}_${2}}
  printf '%s__%s\t%s\t%s\thost\t%s\thigh\t95\t1\t3000\t2\t20\td__Bacteria;g__%s;s__%s\tg__%s\ts__%s\t%s\tyes\t%s\n' \
    "$1" "$2" "$1" "$s" "$2" "$3" "$4" "$3" "$4" "$([ -n "$4" ] && echo yes || echo no)" "${5:-yes}" >> "$s4"
  mkdir -p "$W/samples/$s/bins/refined_bins"
  printf '>%s_c1\n%s\n>%s_c2\n%s\n' "$pre" "$(head -c 1000 /dev/zero | tr '\0' A)" \
    "$pre" "$(head -c 2000 /dev/zero | tr '\0' C)" > "$W/samples/$s/bins/refined_bins/$2.fa"; }
#  run      bin    genus           species
b RUN_A1  bin.3  Bradyrhizobium  ""                                # target since patch 9c: 3 animals, 1 study (rule A a)
b RUN_A1  bin.9  Bradyrhizobium  ""   yes RUN_A1_bin.3              # identical twin of bin.3 (same contigs)
b RUN_A2  bin.2  Bradyrhizobium  ""
b RUN_A2  bin.7  Bradyrhizobium  ""   no                            # outside the analysis set: still left out
b RUN_A3  bin.4  Bradyrhizobium  ""
b RUN_A3  bin.3  Escherichia     "Escherichia fergusonii"         # rule A b: one animal, 2.0 Gbp
b RUN_A4  bin.5  Streptococcus   "Streptococcus pasteurianus"     # rule A a: 2 animals, one study
b RUN_A5  bin.5  Streptococcus   "Streptococcus pasteurianus"
b RUN_A6  bin.5  Pseudomonas_E   "Pseudomonas_E aeruginosa"       # rule A c: 2 animals, 2 studies, all shallow
b RUN_A10 bin.5  Pseudomonas_E   "Pseudomonas_E aeruginosa"
b RUN_A1  bin.2  Escherichia     "Escherichia coli"               # kept: 3 animals, 2 studies
b RUN_A3  bin.2  Escherichia     "Escherichia coli"
b RUN_A7  bin.1  Escherichia     "Escherichia coli"
b RUN_A7  bin.4  Escherichia     "Escherichia coli" yes RUN_A7_bin.1  # identical twin, kept
b RUN_A9  bin.1  Staphylococcus  "Staphylococcus chromogenes"     # rule A a + c shape, genus not in Salter: kept
b RUN_A10 bin.1  Staphylococcus  "Staphylococcus chromogenes"
b RUN_A11 bin.1  Staphylococcus  "Staphylococcus chromogenes"
b RUN_A12 bin.1  Staphylococcus  "Staphylococcus chromogenes"
b RUN_A13 bin.1  Staphylococcus  "Staphylococcus chromogenes"
b RUN_A7  bin.3  Enterobacter    ""                                # Salter genus target over 2 studies: kept
b RUN_A9  bin.2  Enterobacter    ""
b RUN_A8  bin.1  Rosenbergiella  ""
b RUN_A4  bin.1  Edwardsiella    "Edwardsiella tarda"

# Patch 9, for real, on the fixture: its excluded table and audit are this patch's inputs.
$PY -I scripts/csc/post/pathogen_extended.py config/csc/post/pathogen_taxa_second_paper.tsv \
  config/csc/post/pathogen_taxa_second_paper_extension.tsv config/csc/post/reagent_contaminants_salter_2014.tsv \
  config/csc/post/rule_b_non_pathogen_species.tsv config/csc/post/group_genus_pathogen_side_only.tsv \
  "$s4" "$W"/samples.tsv '{}' "$W"/p9 > "$W"/p9.log

# The screens job's Kraken2 contig labels (stage3c runs/<sample>/kraken2/contigs.tsv.gz) with unbinned contigs, and
# the Kraken2 contig reports, for three animals.
mkdir -p "$W"/s3c/A1/kraken2 "$W"/s3c/A2/kraken2 "$W"/s3c/A4/kraken2
{ printf 'C\tRUN_A1_bin.3_c1\tBradyrhizobium sp. X (taxid 9001)\t1000\t9001:5\n'          # binned
  printf 'C\tfree_1\tBradyrhizobium sp. X (taxid 9001)\t2500\t9001:5\n'                    # counted
  printf 'C\tfree_2\tPseudomonas (taxid 286)\t800\t286:5\n'                                # genus only: not P. aeruginosa
  printf 'C\tfree_3\tEscherichia coli (taxid 562)\t1200\t562:5\n'                          # kept taxon
  printf 'U\tfree_5\tunclassified (taxid 0)\t900\t0:5\n'; } | gzip > "$W"/s3c/A1/kraken2/contigs.tsv.gz
printf 'C\tRUN_A2_bin.7_c1\tBradyrhizobium (taxid 374)\t1000\t374:5\n' | gzip > "$W"/s3c/A2/kraken2/contigs.tsv.gz   # in a low-quality bin
printf 'C\tfree_4\tStreptococcus gallolyticus subsp. pasteurianus (taxid 197614)\t600\t197614:5\n' \
  | gzip > "$W"/s3c/A4/kraken2/contigs.tsv.gz
printf 'A%s\n' 1 2 3 4 5 6 7 8 9 10 11 12 13 > "$W"/samples.txt
kr() { printf '1.0\t1\t1\t%s\t%s\t%s\n' "$1" "$2" "$3"; }
{ kr R 1 "root"; kr G 374 "    Bradyrhizobium"; kr S 9001 "      Bradyrhizobium sp. X"
  kr G 286 "    Pseudomonas"; kr G 561 "    Escherichia"; kr S 562 "      Escherichia coli"; } > "$W"/s3c/A1/kraken2/report.txt
cp "$W"/s3c/A1/kraken2/report.txt "$W"/s3c/A2/kraken2/report.txt
{ kr R 1 "root"; kr G 1301 "    Streptococcus"; kr S 315405 "      Streptococcus gallolyticus"
  kr S 197614 "        Streptococcus gallolyticus subsp. pasteurianus"; } > "$W"/s3c/A4/kraken2/report.txt

build() { $PY -I scripts/csc/post/excluded_bins.py build config/csc/post/pathogen_taxa_second_paper.tsv \
  config/csc/post/pathogen_taxa_second_paper_extension.tsv config/csc/post/group_genus_pathogen_side_only.tsv \
  config/csc/post/rule_b_non_pathogen_species.tsv "$W"/p9/pathogen_taxa_excluded.tsv \
  "$W"/p9/reagent_contaminant_genera.tsv "$s4" "$W"/samples.tsv "$1" "$W"/samples "$W"/samples.txt \
  "$W"/s3c "$2"; }
build '{"audit_genera":true}' "$W"/xb > "$W"/xb.log      # with the audit genus, the shape of the request
build '{}' "$W"/xb_noaudit > /dev/null                      # the default: target rows only

# Tables to filter: S4 (bin_id), an S11b-style table keyed by the SHEET sample (A1__bin.3), a run+bin table, a
# contig hit table, patch 9's tables, and a tables-job contig tier table keyed by `sample`.
cut -f1-6 "$s4" | awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print "sample","bin_id","bin";next}{s=$2; sub("RUN_","",s); print s, s"__"$5, $5}' > "$W"/s11b.tsv
awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print "run_accession","bin","quality";next}{print $2,$5,"high"}' "$s4" > "$W"/runbin.tsv
{ printf 'run_accession\tsample_id\tcontig\tgene\n'
  for f in "$W"/samples/*/bins/refined_bins/*.fa; do s=$(basename "$(dirname "$(dirname "$(dirname "$f")")")")
    grep '^>' "$f" | sed 's/^>//' | while read -r c; do printf 'RUN_%s\t%s\t%s\tgeneX\n' "$s" "$s" "$c"; done; done
  printf 'RUN_A1\tA1\tfree_1\tgeneY\n'; } | awk '!seen[$0]++' > "$W"/contig_hits.tsv
{ printf 'sample\tbatch\ttier\tcontig\tbin\n'
  printf 'A1\tALL\tge500\tRUN_A1_bin.3_c2\tbin.3\n'; printf 'A1\tALL\tge500\tfree_1\t\n'
  printf 'A7\tALL\tge500\tRUN_A7_bin.1_c1\tbin.1\n'; } > "$W"/contig_screens_ge500.tsv
F() { $PY -I scripts/csc/post/excluded_bins.py filter "$1" "$2" "$3" "$W"/xb "$W"/samples.tsv "$4" >> "$W"/filter.log; }
mkdir -p "$W"/f
F bin bin_id=bin_id "$s4" "$W"/f/S4.tsv
F bin bin_id=bin_id "$W"/s11b.tsv "$W"/f/s11b.tsv
F bin 'run=run_accession;bin=bin' "$W"/runbin.tsv "$W"/f/runbin.tsv
F bin bin_id=bin_id "$W"/p9/pathogen_bins_extended.tsv "$W"/f/pathogen_bins_extended.tsv
F target label=label "$W"/p9/pathogen_taxa_extended.tsv "$W"/f/pathogen_taxa_extended.tsv
F contig 'run=run_accession;contig=contig' "$W"/contig_hits.tsv "$W"/f/contig_hits.tsv
F contig 'run=sample;contig=contig' "$W"/contig_screens_ge500.tsv "$W"/f/contig_screens_ge500.tsv

# Kraken2 contig profile of the tables job, recounted for A1 (contig_labels.tsv.gz + report), A7 copied.
printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\nRUN_A1_bin.3_c1\t1000\t9001\tno\nRUN_A1_bin.3_c2\t2000\t9001\tno\nfree_1\t2500\t9001\tno\nRUN_A1_bin.2_c1\t1000\t562\tno\n' \
  | gzip > "$W"/samples/A1/contig_labels.tsv.gz
cp "$W"/s3c/A1/kraken2 -r "$W"/samples/A1/
{ printf 'sample\tbatch\tstudy\tspecies\tncbi_species\tdiet\twild_captive\tcountry\ttier\ttaxid\trank\tname\thost_eukaryote\tcontigs\tbp\treads\tcontigs_share_pct\tbp_share_pct\treads_share_pct\n'
  printf 'A1\tALL\tPRJ1\tx\tx\tinsect\twild\tFI\tall contigs (>= 200 bp)\t9001\tS\tBradyrhizobium sp. X\tno\t3\t5500\t0\t75.0\t84.6154\t0\n'
  printf 'A1\tALL\tPRJ1\tx\tx\tinsect\twild\tFI\tall contigs (>= 200 bp)\t562\tS\tEscherichia coli\tno\t1\t1000\t0\t25.0\t15.3846\t0\n'
  printf 'A7\tALL\tPRJ3\tx\tx\tfish\twild\tFI\tall contigs (>= 200 bp)\t562\tS\tEscherichia coli\tno\t4\t6000\t0\t100.0\t100.0\t0\n'; } > "$W"/profile_all.tsv
$PY -I scripts/csc/post/excluded_bins.py kraken_profile "$W"/profile_all.tsv "$W"/xb "$W"/samples.tsv "$W"/samples \
  "$W"/f/profile_all.tsv >> "$W"/filter.log
cat "$W"/xb.log "$W"/filter.log

$PY - "$W" <<'PY' | tee "$W"/checks.txt
import csv, gzip, sys
W = sys.argv[1]
def rd(path):
    op = gzip.open if path.endswith(".gz") else open
    return list(csv.DictReader(op(path, "rt"), delimiter="\t"))
ok = True
def check(label, got, want):
    global ok
    if str(got) != str(want):
        print(f"FAIL {label}: got {got!r}, want {want!r}"); ok = False
    else:
        print(f"ok   {label}: {got}")

xb = rd(f"{W}/xb/excluded_bins.tsv")
taxa = {(r["taxon"], r["rule"]): r for r in rd(f"{W}/xb/excluded_taxa.tsv")}
# 1. The list comes from patch 9's tables: four target rows (rule A; Bradyrhizobium since patch 9c).
check("excluded taxa", sorted(t for t, _r in taxa),
      ["Bradyrhizobium", "Escherichia fergusonii", "Pseudomonas aeruginosa", "Streptococcus pasteurianus"])
check("Bradyrhizobium decided in", taxa[("Bradyrhizobium", "A")]["decided_in"], "pathogen_taxa_excluded.tsv")
check("E. fergusonii decided in", taxa[("Escherichia fergusonii", "A")]["decided_in"], "pathogen_taxa_excluded.tsv")
check("E. fergusonii condition", taxa[("Escherichia fergusonii", "A")]["condition"], "b_single_shallow_animal")
check("P. aeruginosa condition", taxa[("Pseudomonas aeruginosa", "A")]["condition"], "c_all_animals_shallow")
check("S. pasteurianus condition", taxa[("Streptococcus pasteurianus", "A")]["condition"], "a_one_study")
# 2. Every refined bin of the taxon, the low-quality one included; contigs and bases from the FASTA.
check("Bradyrhizobium bins (all refined)", taxa[("Bradyrhizobium", "A")]["bins"], 5)
check("Bradyrhizobium bins (analysis set)", taxa[("Bradyrhizobium", "A")]["analysis_bins"], 4)
check("Bradyrhizobium animals", taxa[("Bradyrhizobium", "A")]["animals"], 3)
check("excluded bins", len(xb), 10)
check("bases of one bin", xb[0]["bases"], 3000)
check("contigs of one bin", xb[0]["contigs"], 2)
ids = {r["bin_id"] for r in xb}
check("A1 bin.9 twin is left out with bin.3", "RUN_A1__bin.9" in ids, True)
# 3. Contigs: every contig of a left-out bin, once (bin.3 and bin.9 share theirs).
ec = rd(f"{W}/xb/excluded_contigs.tsv.gz")
check("left-out contigs (rows)", len(ec), 20)
check("left-out contigs (distinct)", len({(r["sample"], r["contig"]) for r in ec}), 18)

# 4. Gone from every filtered table, still in every unfiltered one; the three named taxa stay.
def bins_of(path, kind):
    out = set()
    for r in rd(path):
        if kind == "bin_id":
            run, _, b = r["bin_id"].rpartition("__")
        else:
            run, b = r["run_accession"], r["bin"]
        out.add(("RUN_" + run if not run.startswith("RUN_") else run) + "__" + b)
    return out
tables = [("S4", f"{W}/S4_bins.tsv", f"{W}/f/S4.tsv", "bin_id"),
          ("S11b by sheet sample", f"{W}/s11b.tsv", f"{W}/f/s11b.tsv", "bin_id"),
          ("run+bin table", f"{W}/runbin.tsv", f"{W}/f/runbin.tsv", "runbin")]
for label, src, dst, kind in tables:
    before, after = bins_of(src, kind), bins_of(dst, kind)
    check(f"{label}: unfiltered has every excluded bin", ids <= before, True)
    check(f"{label}: filtered has none", ids & after, set())
    check(f"{label}: nothing else removed", before - after == ids, True)
s4 = {r["bin_id"]: r for r in rd(f"{W}/f/S4.tsv")}
for name in ("Staphylococcus chromogenes", "Escherichia coli"):
    check(f"{name} bins kept in filtered S4",
          sum(1 for r in s4.values() if r["gtdb_species"] == f"s__{name}"),
          sum(1 for r in rd(f"{W}/S4_bins.tsv") if r["gtdb_species"] == f"s__{name}"))
check("Enterobacter bins kept in filtered S4", sum(1 for r in s4.values() if r["gtdb_genus"] == "g__Enterobacter"), 2)
pb = rd(f"{W}/f/pathogen_bins_extended.tsv")
check("patch 9 bins: excluded gone", {r["bin_id"] for r in pb} & ids, set())
check("patch 9 bins: S. chromogenes kept", sum(1 for r in pb if r["label"] == "Staphylococcus chromogenes"), 5)
pt = {r["label"] for r in rd(f"{W}/f/pathogen_taxa_extended.tsv")}
check("patch 9 taxa: left-out targets gone", pt & {"Escherichia fergusonii", "Pseudomonas aeruginosa",
                                                   "Streptococcus pasteurianus"}, set())
check("patch 9 taxa: kept targets stay", {"Staphylococcus chromogenes", "Enterobacter", "Escherichia coli"} <= pt, True)
check("patch 9 taxa unfiltered: still has E. fergusonii",
      "Escherichia fergusonii" in {r["label"] for r in rd(f"{W}/p9/pathogen_taxa_extended.tsv")}, True)

# 5. Contig tables: contigs of excluded bins gone, the unbinned Bradyrhizobium contig stays.
ch = {(r["run_accession"], r["contig"]) for r in rd(f"{W}/f/contig_hits.tsv")}
check("contig table: no contig of an excluded bin", any(("RUN_" + r["sample"], r["contig"]) in ch for r in ec), False)
check("contig table: unbinned free_1 kept", ("RUN_A1", "free_1") in ch, True)
check("contig table: E. coli contigs kept", ("RUN_A7", "RUN_A7_bin.1_c1") in ch, True)
cs = [r["contig"] for r in rd(f"{W}/f/contig_screens_ge500.tsv")]
check("tier table (sample column)", cs, ["free_1", "RUN_A7_bin.1_c1"])

# 6. Unbinned contigs of an excluded taxon: counted, not removed. Genus-only Pseudomonas is not P. aeruginosa; a
#    contig of the low-quality bin is binned; the NCBI subspecies spelling of S. pasteurianus counts.
un = {(r["taxon"], r["sample"]): r for r in rd(f"{W}/xb/unbinned_excluded_taxa.tsv")}
check("unbinned Bradyrhizobium contigs", un[("Bradyrhizobium", "all")]["contigs"], 1)
check("unbinned Bradyrhizobium bp", un[("Bradyrhizobium", "all")]["bp"], 2500)
check("unbinned S. pasteurianus (subsp. spelling)", un[("Streptococcus pasteurianus", "all")]["contigs"], 1)
check("unbinned P. aeruginosa", un[("Pseudomonas aeruginosa", "all")]["contigs"], 0)

# 7. Identical bins of one animal: two pairs, one of them in the excluded set; each counted once.
dup = rd(f"{W}/xb/duplicate_bins.tsv")
check("duplicate pairs", len(dup), 2)
check("duplicate pairs left out", sorted(r["left_out"] for r in dup), ["both", "no"])
ba = {(r["scope"], r["diet_group"]): r for r in rd(f"{W}/xb/bins_before_after.tsv")}
t = ba[("all_refined_bins", "total")]
check("all bins before (twins once)", t["bins_before"], 21)
check("all bins after", t["bins_after"], 12)
check("animals before / after", (t["animals_before"], t["animals_after"]), ("13", "10"))
check("contigs before / after", (t["contigs_before"], t["contigs_after"]), ("42", "24"))
a = ba[("analysis_bins", "total")]
check("analysis bins before / after", (a["bins_before"], a["bins_after"]), ("20", "12"))
check("plant diet (fruit+nectar) before / after", (ba[("all_refined_bins", "plant")]["bins_before"],
                                                   ba[("all_refined_bins", "plant")]["bins_after"]), ("3", "1"))
check("blood diet animals left without bins", ba[("all_refined_bins", "blood")]["animals_left_without_bins"], 1)

# 8. The default (audit_genera off): target rows only; Bradyrhizobium is a target row since patch 9c.
nt = {r["taxon"] for r in rd(f"{W}/xb_noaudit/excluded_taxa.tsv")}
check("audit_genera off", sorted(nt), ["Bradyrhizobium", "Escherichia fergusonii", "Pseudomonas aeruginosa", "Streptococcus pasteurianus"])

# 9. Kraken2 contig profile: A1 recounted without bin.3's contigs, A7 unchanged.
kp = {(r["sample"], r["taxid"]): r for r in rd(f"{W}/f/profile_all.tsv")}
check("A1 Bradyrhizobium contigs after", kp[("A1", "9001")]["contigs"], 1)
check("A1 Bradyrhizobium bp share after", kp[("A1", "9001")]["bp_share_pct"], 71.4286)
check("A7 row unchanged", kp[("A7", "562")]["contigs_share_pct"], "100.0")
sys.exit(0 if ok else 1)
PY
echo "PASS: test_excluded_bins.sh"

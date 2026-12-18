"""Supplementary Table S6, resistance genes: curated gene calls by sample at read, contig and bin level, the
read-supported acquired layer, the CARD intrinsic gene table and its aliases, the bat culture-panel origin calls,
the database comparison, the curation table, the thresholds of every step and one column dictionary.

- S6a_gene_calls_by_sample.tsv: one row per run, category and curated gene unit (config/megares_curation.tsv), for
  the four categories shown separately: `acquired` (headline acquired), `intrinsic`, `species_intrinsic` and
  `biocide_metal`. The first three rows are results/level_comparison/genes.tsv (the bacteria-only contig and bin
  columns). level_comparison does not carry biocide / metal genes, so this script computes all four categories
  with the same rules: reads from the Stage 3b ResFinder / MEGARes hit tables under the `level_comparison.reads`
  rule (MEGARes v4 first, the larger database sum for copies per cell), contigs from the contig route of
  results/resistome_curated/hits.tsv (Stage 3c `main`), bins from the Stage 3m refined bin FASTAs. It stops unless
  its own calls of the first three categories equal level_comparison's, so the biocide / metal rows rest on the
  same call set. All 62 runs (60 animals, 2 blanks) are kept.
- S6b_read_supported_acquired.tsv: results/read_supported_acquired/genes.tsv, unchanged.
- S6c_intrinsic_genes_card.tsv / S6d_card_aliases.tsv: docs/intrinsic_genes_card.tsv and config/card_aliases.tsv.
- S6e_bat_panel_origin.tsv: results/bat_panel_origin/bat_panel_origin.tsv (13 Nathusius bat culture-panel calls).
- S6f_database_comparison.tsv: docs/database_comparison.tsv (commit 2f75c09; method in the column dictionary).
- S6g_megares_curation.tsv: config/megares_curation.tsv, the curation table every curated count reads.
- S6h_thresholds.tsv: every cut-off, with the config key or the script line it comes from. A value written in a
  script is checked against that script's text, so the table cannot drift from the code silently.
- S6_columns.tsv: column dictionary of S6a-h. The script stops when a column has no description.

usage: supplement_s6.py @<settings json> <out dir>
"""
import csv
import glob
import gzip
import json
import os
import shutil
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resistome_curation_common import Curation, megares_fields  # noqa: E402

S = json.load(open(sys.argv[1].lstrip("@")))
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
csv.field_size_limit(10**9)
R = S["reads"]
MIN_READS, MIN_COV, MIN_AA, KMA_ID = int(R["min_reads"]), float(R["min_coverage"]), int(R["min_reference_aa"]), \
    float(R["kma_min_identity"])
HOSTS = ["mallard", "blackbird", "nathusius_bat", "wood_pigeon", "blank"]
CATS = ["acquired", "intrinsic", "species_intrinsic", "biocide_metal"]
LC_SET = {"resistome_acquired": "acquired", "resistome_intrinsic": "intrinsic",
          "resistome_species_intrinsic": "species_intrinsic"}


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def fnum(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def write(name, fields, rows):
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# ---------- samples, bins, contig depth
samples = {r["run_accession"]: r for r in rd(S["resistome_samples"])}
runs = sorted(samples)
cells = {}  # exact Stage 3b cells (resistome_curated rounds them); the first host set wins, as in level_comparison
for _host, path in S["stage3b_hits"]:
    for r in rd(os.path.join(os.path.dirname(path), "samples.tsv")):
        cells.setdefault(r["run_accession"], float(r["cells"]))
bins509 = {r["bin_id"] for r in rd(S["bin_function_table"]) if r["gtdb_domain"] == "Bacteria"}
if len(bins509) != S["expected_bacterial_bins"]:
    sys.exit(f"expected {S['expected_bacterial_bins']} bacterial analysis bins, found {len(bins509)}")
quality, bin_of = {}, {}
for run in runs:  # the analysis set (high- and medium-quality bins), as level_comparison reads it
    p = f"{S['binning_dir']}/runs/{run}/bins.tsv"
    if not os.path.exists(p):
        continue  # the blanks are not binned
    for r in rd(p):
        quality[(run, r["bin"])] = r["quality"]
    for fa in sorted(glob.glob(f"{S['binning_dir']}/runs/{run}/refined_bins/*.fa")):
        label = os.path.basename(fa)[:-3]
        with open(fa) as h:
            for line in h:
                if line.startswith(">"):
                    bin_of[(run, line[1:].split()[0])] = label
depth = {}
for run in runs:
    with gzip.open(f"{S['assembly_dir']}/{run}/map/coverage.tsv.gz", "rt") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            depth[(run, r["#rname"])] = float(r["meandepth"])


def category(cf):
    if cf["curated_headline"]:
        return "acquired"
    return cf["curated_category"] if cf["curated_category"] in CATS[1:] else None


# ---------- contigs: the contig route of resistome_curated (Stage 3c `main`, curated)
contigs = defaultdict(set)      # (run, cat, gene) -> contigs, all
contigs_bo = defaultdict(set)   # bacteria-only contigs
classes = defaultdict(set)
nom = defaultdict(int)
v4_groups = set()
for x in rd(S["resistome_hits"]):
    if x["route"] != "contigs":
        continue
    if x["database"] == "megares4":
        v4_groups.add(x["megares_group"])
    cat = "acquired" if x["curated_headline"] == "1" else (
        x["curated_category"] if x["curated_category"] in CATS[1:] else None)
    if cat is None:
        continue
    key = (x["run_accession"], cat, x["gene_unit"])
    contigs[key].add(x["contig"])
    if x["bacteria_only"] == "1":
        contigs_bo[key].add(x["contig"])
    classes[key].add(x["class"])
    nom[key] |= int(x["native_on_mobile_element"])

# ---------- reads: Stage 3b ResFinder / MEGARes, the level_comparison read rule
curation = Curation(S["curation"])
raw, seen = [], {}
for host, path in S["stage3b_hits"]:
    for x in rd(path):
        run = x["run_accession"]
        if run not in samples or seen.setdefault(run, host) != host:
            continue
        db = x["database"]
        if not (db == "resfinder" or db.startswith("megares")):
            continue
        if not (fnum(x["aligned_identity"]) >= KMA_ID and int(x["reads"]) >= 1):
            continue
        raw.append(x)
        if db == "megares4":
            v4_groups.add(megares_fields(x["template"])[1])
reads_f = defaultdict(lambda: defaultdict(lambda: [0, 0.0, 0.0]))
reads_u = defaultdict(lambda: defaultdict(lambda: [0, 0.0, 0.0]))
for x in raw:
    db = x["database"]
    if db.startswith("megares"):
        meg, grp, snp = megares_fields(x["template"])
        if (db == "megares4") != (grp in v4_groups):
            continue
        cf = curation.megares(meg, grp, snp)
        if cf is None:
            continue
    else:
        cf = curation.resfinder(x["gene_key"], x["gene"])
    cat = category(cf)
    if cat is None:
        continue
    key = (x["run_accession"], cat, cf["gene_unit"])
    n, cov, cpc = int(x["reads"]), fnum(x["gene_coverage"]), fnum(x["copies_per_cell"])
    ok = n >= MIN_READS and cov >= MIN_COV and int(x["template_length"]) / 3 >= MIN_AA
    dbk = "megares" if db.startswith("megares") else db
    for d, keep in ((reads_u, True), (reads_f, ok)):
        if keep:
            v = d[key][dbk]
            v[0] += n
            v[1] = max(v[1], cov)
            v[2] += cpc
    classes[key].add(x["class"])
    nom[key] |= cf["native_on_mobile_element"]


def best(d, key):
    v = d.get(key)
    return max(v.values(), key=lambda t: t[2]) if v else None


rows = []
for key in set(reads_u) | set(contigs):
    run, cat, gene = key
    s = samples[run]
    fu, ff = best(reads_u, key), best(reads_f, key)
    cs, cb = contigs.get(key, set()), contigs_bo.get(key, set())
    bins = sorted({bin_of[(run, c)] for c in cb if (run, c) in bin_of})
    b509 = [b for b in bins if f"{run}__{b}" in bins509]
    rows.append({
        "host_group": s["host_group"], "run_accession": run, "sample_id": s["sample_id"], "cells": f"{cells[run]:.6g}",
        "adequate": s["adequate"], "category": cat, "gene": gene,
        "native_on_mobile_element": nom[key] if cat == "acquired" else "",
        "classes": ";".join(sorted(c for c in classes[key] if c)),
        "reads_unfiltered": int(fu is not None), "reads": int(ff is not None),
        "read_count_unfiltered": fu[0] if fu else 0, "read_count": ff[0] if ff else 0,
        "read_max_reference_coverage": f"{fu[1]:.2f}" if fu else "",
        "read_copies_per_cell": f"{ff[2]:.6g}" if ff else "",
        "contigs": int(bool(cs)), "n_contigs": len(cs), "contig_list": ";".join(sorted(cs)),
        "contigs_bacteria_only": int(bool(cb)), "n_contigs_bacteria_only": len(cb),
        "contig_coverage_per_cell_bacteria_only":
            f"{sum(depth[(run, c)] for c in cb) / cells[run]:.6g}" if cb else "",
        "contig_list_bacteria_only": ";".join(sorted(cb)),
        "bins": int(bool(bins)), "bins_hq": int(any(quality[(run, b)] == "high" for b in bins)),
        "bin_list": ";".join(bins), "bins_509": int(bool(b509)), "bin_list_509": ";".join(b509),
    })
rows.sort(key=lambda r: (HOSTS.index(r["host_group"]), r["sample_id"], CATS.index(r["category"]), r["gene"]))

# ---------- check against level_comparison (the three categories it carries)
CHECK = {"reads_unfiltered": "reads_unfiltered", "reads": "reads", "read_count_unfiltered": "read_count_unfiltered",
         "read_count": "read_count", "read_max_reference_coverage": "read_max_reference_coverage",
         "read_copies_per_cell": "read_copies_per_cell", "contigs": "contigs", "contig_list": "contig_list",
         "contigs_bacteria_only": "contigs_bacteria_only", "n_contigs_bacteria_only": "n_contigs_bacteria_only",
         "contig_list_bacteria_only": "contig_list_bacteria_only",
         "contig_coverage_per_cell_bacteria_only": "contig_coverage_per_cell_bacteria_only",
         "bins": "bins_bacteria_only", "bins_hq": "bins_hq_bacteria_only", "bin_list": "bin_list_bacteria_only"}
# Gene units whose curation changed after level_comparison was last built are left out of the check (config
# `lc_check_skip_genes`); their S6a rows follow the current curation table.
SKIP = set(S["lc_check_skip_genes"])
lc = {(r["run_accession"], LC_SET[r["gene_set"]], r["gene"]): r for r in rd(S["level_comparison"])
      if r["gene_set"] in LC_SET and r["gene"] not in SKIP}
mine = {(r["run_accession"], r["category"], r["gene"]): r for r in rows
        if r["category"] in LC_SET.values() and r["gene"] not in SKIP}
if set(lc) != set(mine):
    sys.exit(f"rows differ from level_comparison: only here {sorted(set(mine) - set(lc))[:10]}, "
             f"only there {sorted(set(lc) - set(mine))[:10]}")
bad = [(k, c) for k, r in mine.items() for c, lcc in CHECK.items() if str(r[c]) != lc[k][lcc]]
if bad:
    k, c = bad[0]
    sys.exit(f"{len(bad)} values differ from level_comparison, first {k} {c}: {mine[k][c]} vs {lc[k][CHECK[c]]}")
print(f"S6a: {len(rows)} rows; {len(mine)} of them equal level_comparison on {len(CHECK)} columns "
      f"(skipped gene units: {', '.join(sorted(SKIP)) or 'none'})")

S6A = ["host_group", "run_accession", "sample_id", "cells", "adequate", "category", "gene", "native_on_mobile_element",
       "classes", "reads_unfiltered", "reads", "read_count_unfiltered", "read_count", "read_max_reference_coverage",
       "read_copies_per_cell", "contigs", "n_contigs", "contig_list", "contigs_bacteria_only", "n_contigs_bacteria_only",
       "contig_coverage_per_cell_bacteria_only", "contig_list_bacteria_only", "bins", "bins_hq", "bin_list",
       "bins_509", "bin_list_509"]
write("S6a_gene_calls_by_sample.tsv", S6A, rows)
for cat in CATS:
    sub = [r for r in rows if r["category"] == cat and r["host_group"] != "blank"]
    print(f"  {cat}: genes reads {len({r['gene'] for r in sub if r['reads'] == 1})}, contigs (bacteria-only) "
          f"{len({r['gene'] for r in sub if r['contigs_bacteria_only'] == 1})}, 509 bins "
          f"{len({r['gene'] for r in sub if r['bins_509'] == 1})} (60 animals)")

# ---------- copied tables
COPIES = [("S6b_read_supported_acquired.tsv", "read_supported"), ("S6c_intrinsic_genes_card.tsv", "intrinsic_genes"),
          ("S6d_card_aliases.tsv", "card_aliases"), ("S6e_bat_panel_origin.tsv", "bat_panel_origin"),
          ("S6f_database_comparison.tsv", "database_comparison"), ("S6g_megares_curation.tsv", "curation")]
for name, key in COPIES:
    shutil.copyfile(S[key], os.path.join(OUT, name))

# ---------- thresholds
for t in S["thresholds"]:
    if "source_text" in t:
        text = open(os.path.join(S["repo_root"], t["source"])).read()
        if t["source_text"] not in text:
            sys.exit(f"threshold '{t['parameter']}': text not found in {t['source']}: {t['source_text']}")
S6H = ["step", "parameter", "value", "used_for", "source"]
write("S6h_thresholds.tsv", S6H, [{k: t.get(k, "") for k in S6H} for t in S["thresholds"]])

# ---------- column dictionary
LC_SRC = "results/level_comparison/genes.tsv (acquired, intrinsic, species_intrinsic); this script (biocide_metal)"
D_S6A = {
    "host_group": ("Host group: mallard, blackbird, nathusius_bat, wood_pigeon, or blank (the two extraction blanks).",
                   S["resistome_samples"]),
    "run_accession": ("SRA run accession of the sample.", S["resistome_samples"]),
    "sample_id": ("Sample name of the run.", S["resistome_samples"]),
    "cells": ("Estimated bacterial cells in the run (ARGs-OAP ko30 marker genes, Stage 3b); the denominator of copies "
              "per cell.", S["resistome_samples"]),
    "adequate": ("1 when cells >= 80 (adequate bacterial load), else 0.", S["resistome_samples"]),
    "category": ("Curated category of the gene unit (config/megares_curation.tsv): acquired = category acquired with "
                 "headline 1 (single-database acquired groups are left out); intrinsic; species_intrinsic; "
                 "biocide_metal.", "config/megares_curation.tsv"),
    "gene": ("Curated gene unit: a ResFinder gene and the MEGARes group it maps to count as one gene (the group's "
             "gene key).", "config/megares_curation.tsv"),
    "native_on_mobile_element": ("Acquired rows only: 1 when a native (species-intrinsic) gene is counted acquired "
                                 "because its own contig carries replication or mobilisation genes (blaOXA-85).",
                                 "config/megares_curation.tsv"),
    "classes": ("Antimicrobial classes of the database hits behind the row (harmonised class names), ';'-separated.",
                "Stage 3b/3c hit tables"),
    "reads_unfiltered": ("1 when any host-free read hit of the gene reaches the read identity (KMA aligned identity "
                         ">= 90 %), with no read, coverage or reference-length minimum.", LC_SRC),
    "reads": ("1 when the gene passes the read rule: aligned identity >= 90 %, >= 5 reads, >= 50 % of the reference "
              "covered, reference >= 150 aa (level_comparison.reads; per reference hit).", LC_SRC),
    "read_count_unfiltered": ("Reads behind reads_unfiltered, for the database with the larger copies-per-cell sum.",
                              LC_SRC),
    "read_count": ("Reads of the passing reference hits, for the database with the larger copies-per-cell sum.", LC_SRC),
    "read_max_reference_coverage": ("Highest % reference coverage of any read hit of the gene (unfiltered level).",
                                    LC_SRC),
    "read_copies_per_cell": ("KMA depth / cells summed over the passing references of the gene within one database; "
                             "the larger of the ResFinder and MEGARes sums (they count the same reads). Empty when "
                             "reads = 0.", LC_SRC),
    "contigs": ("1 when a Stage 3c contig carries the gene at the `main` rule (blastn identity >= 90 %, reference "
                "coverage >= 80 %), any contig domain.", LC_SRC),
    "n_contigs": ("Contigs carrying the gene (contigs column).", LC_SRC),
    "contig_list": ("Those contigs, ';'-separated (MEGAHIT names, per run).", LC_SRC),
    "contigs_bacteria_only": ("contigs, counting only contigs the bacteria-only filter keeps (Kraken2 bacterial or "
                              "unclassified; eukaryotic, archaeal and viral contigs dropped).", LC_SRC),
    "n_contigs_bacteria_only": ("Bacteria-only contigs carrying the gene.", LC_SRC),
    "contig_coverage_per_cell_bacteria_only": ("Mean read depth of each bacteria-only contig carrying the gene "
                                               "(samtools coverage) / cells, summed over its contigs.", LC_SRC),
    "contig_list_bacteria_only": ("Those bacteria-only contigs, ';'-separated.", LC_SRC),
    "bins": ("1 when a bacteria-only contig carrying the gene is in one of the 517 analysis-set bins (Stage 3m "
             "refined bins of high or medium quality: CheckM2 completeness >= 50 %, contamination <= 10 %).", LC_SRC),
    "bins_hq": ("The same, high-quality bins only (CheckM2 completeness >= 70 %, contamination <= 10 %).", LC_SRC),
    "bin_list": ("Those analysis-set bins, ';'-separated, as <bin> within the run.", LC_SRC),
    "bins_509": ("1 when one of those bins is one of the 509 bacterial analysis bins (high- or medium-quality bins "
                 "minus the 8 non-bacterial ones), the bin set of Table 4.", S["bin_function_table"]),
    "bin_list_509": ("Those analysis bins, ';'-separated.", S["bin_function_table"]),
}
RS = S["read_supported"]
D_S6B = {
    "host_group": ("Host group (as in S6a).", RS), "run_accession": ("SRA run accession.", RS),
    "sample_id": ("Sample name.", RS),
    "gene": ("Curated headline acquired gene unit.", RS),
    "databases": ("Databases whose reads pass the read rule for the gene (resfinder, megares), ';'-separated.", RS),
    "n_databases": ("Number of those databases.", RS),
    "read_supported": ("1 when both ResFinder and MEGARes see the gene under the read rule (n_databases >= 2): the "
                       "read-supported acquired layer. All rows here are 1; single-database calls are in "
                       "results/read_supported_acquired/single_database.tsv.", RS),
    "reads_resfinder": ("Passing ResFinder reads.", RS), "reads_megares": ("Passing MEGARes reads.", RS),
    "max_reference_coverage": ("Highest % reference coverage among the passing read hits.", RS),
    "copies_per_cell": ("Larger of the two database copies-per-cell sums.", RS),
    "copies_per_cell_resfinder": ("ResFinder copies per cell (KMA depth / cells, summed over references).", RS),
    "copies_per_cell_megares": ("MEGARes copies per cell.", RS),
    "closest_reference": ("Passing read reference with the highest aligned identity.", RS),
    "closest_reference_identity": ("Its KMA aligned identity (%).", RS),
    "closest_reference_database": ("Its database.", RS),
    "contig_call": ("1 when the same sample also has a Stage 3c `main` contig call of the gene unit.", RS),
}
IG = S["intrinsic_genes"]
D_S6C = {
    "host_group": ("Host group.", IG),
    "category": ("Curated category of the CARD model: intrinsic or species_intrinsic.", IG),
    "card_model_name": ("CARD model name of the RGI hit (RGI 6.0.3, CARD 4.0.2, protein mode, Perfect or Strict, "
                        "protein homolog model).", IG),
    "gene_key": ("Curation gene key the model maps to.", IG),
    "megares_group": ("MEGARes group of that curation row.", IG),
    "class": ("Antimicrobial classes of the model, ';'-separated.", IG),
    "samples": ("Samples of the host group with a hit of the model in an analysis-set bin.", IG),
    "hits": ("RGI hits of the model on bacteria-only contigs of analysis-set bins.", IG),
    "bins": ("Analysis-set bins (high- or medium-quality) carrying the model.", IG),
    "bin_list": ("Those bins as <sample_id>:<bin>, ';'-separated.", IG),
    "gtdb_genera": ("Distinct GTDB genera of those bins.", IG),
    "gtdb_genus_list": ("Those genera, ';'-separated (results/funcgen/funcgen_bins.tsv).", IG),
    "mapped_by": ("curation = the CARD name maps to a curation gene key directly; card_alias = through "
                  "config/card_aliases.tsv (S6d).", IG),
}
CA = S["card_aliases"]
D_S6D = {
    "card_model_name": ("CARD model name that does not map to a curation gene key by the gene-key rule.", CA),
    "aro_accession": ("CARD ARO accession of the model.", CA),
    "alias_type": ("species prefix stripped (e.g. 'Escherichia coli acrA' -> acrA), descriptive van cluster gene "
                   "(e.g. 'vanY gene in vanB cluster'), or plain gene, no curation row.", CA),
    "gene_key": ("Curation gene key assigned to the model.", CA),
    "megares_group": ("MEGARes group of that gene key; empty when there is no curation row.", CA),
    "category": ("Category given to the model (copied from the curation row when one exists).", CA),
    "reason": ("Why the alias and category were assigned.", CA),
}
BP = S["bat_panel_origin"]
D_S6E = {
    "run_accession": ("SRA run accession.", BP), "sample_id": ("Sample name.", BP), "host": ("Host species.", BP),
    "panel_gene": ("Culture-panel gene (blaOXA-48-like, blaACC, blaDHA, qnrB).", BP),
    "status": ("Culture-panel call: present (main rule) or present_relaxed (80 % identity / 50 % coverage / 5 reads).",
               BP),
    "evidence": ("Level:database:rule of the call (reads_3b, contigs_3c or search).", BP),
    "copies_per_cell": ("Copies per cell of the call (empty for contig-only or search calls).", BP),
    "reference_route": ("Evidence route the closest reference was taken from.", BP),
    "closest_reference": ("Closest database reference of the call.", BP),
    "closest_reference_gene": ("Gene name of that reference.", BP),
    "closest_reference_database": ("Its database.", BP),
    "closest_reference_accession": ("Its NCBI accession.", BP),
    "closest_reference_species": ("Source organism of that accession (NCBI nuccore summary).", BP),
    "reference_record_plasmid": ("1 when that NCBI record is a plasmid record.", BP),
    "identity": ("Identity (%) of the call to the closest reference.", BP),
    "coverage": ("Reference coverage (%) of the call.", BP),
    "full_identity_to_named_allele": ("1 at identity >= 98 % and coverage >= 95 %: indistinguishable from the named "
                                      "allele.", BP),
    "reference_genus_contigs": ("Contigs of the sample's assembly that Kraken2 labels in the genus of the reference "
                                "species.", BP),
    "reference_genus_bp": ("Their total length (bp).", BP),
    "contig": ("Stage 3c contig of the call when the contig route passes the panel's main rule.", BP),
    "contig_window": ("Gene coordinates on that contig.", BP),
    "contig_identity": ("Identity (%) of the contig hit.", BP), "contig_coverage": ("Reference coverage (%) of it.", BP),
    "contig_length_bp": ("Contig length (bp).", BP),
    "contig_species": ("Kraken2 species of the contig.", BP), "contig_genus": ("Kraken2 genus of the contig.", BP),
    "chromosome_score": ("geNomad chromosome score of the contig.", BP),
    "plasmid_score": ("geNomad plasmid score.", BP), "virus_score": ("geNomad virus score.", BP),
    "mobile_element_genes": ("geNomad mobile-element gene annotations within 10 kb of the gene on the contig.", BP),
    "mobile_element_genes_n": ("Their number.", BP),
    "nearest_mobile_element_bp": ("Distance (bp) from the gene to the nearest of them.", BP),
    "panel_mobile_flag": ("Mobile-element flag of the culture panel's own reference annotation.", BP),
    "origin_call": ("native, acquired or uncertain (rule in docs/bat_panel_origin.README.md).", BP),
    "origin_reason": ("The rule branch that produced the call.", BP),
}
DC = S["database_comparison"]
DC_M = ("Distinct antibiotic-resistance gene keys per host group and level. Reads = Stage 3b hits_card_internal "
        "strict_v1 (identity >= 90 %, coverage >= 60 %); contigs = Stage 3c `main`; bins = those contig calls on a "
        "contig of a high- or medium-quality bin. Hits with no antibiotic class (metal, biocide, stress) and the "
        "blanks are left out. ")
D_S6F = {
    "host_group": ("Host group, or all (the 60 animals).", DC),
    "level": ("reads, contigs or bins.", DC), "samples": ("Animals in the group.", DC),
    "genes_card": (DC_M + "CARD (database `card` of the hit tables; used internally only, licence).", DC),
    "genes_resfinder": (DC_M + "ResFinder.", DC),
    "genes_amrfinderplus": (DC_M + "AMRFinderPlus (the uniform blast route on its nucleotide catalog).", DC),
    "genes_megares": (DC_M + "MEGARes 4.", DC),
    "genes_sarg": (DC_M + "SARG (ARGs-OAP at reads, SARG DIAMOND at contigs).", DC),
    "genes_union": ("Distinct gene keys over the five databases.", DC),
    "card_only": ("Gene keys only CARD reports.", DC),
    "card_and_resfinder": ("Gene keys both CARD and ResFinder report.", DC),
    "card_and_amrfinderplus": ("Gene keys both CARD and AMRFinderPlus report.", DC),
    "card_only_genes": ("The CARD-only gene keys, ';'-separated.", DC),
}
CU = S["curation"]
HG = "per host group (mallard, blackbird, nathusius_bat, wood_pigeon, blank)"
D_S6G = {
    "megares_group": ("MEGARes group (one row per group hit in any run).", CU),
    "megares_accession": ("Empty for a group row; a MEGARes accession for an accession override row, which takes "
                          "precedence over its group.", CU),
    "category": ("Final category: acquired, intrinsic, species_intrinsic, biocide_metal, requires_mutation or "
                 "not_resistance.", CU),
    "headline": ("1 when an acquired row counts in the headline acquired numbers (0 for single-database groups).", CU),
    "mutation_confirmed": ("1 when a mutation-requiring hit was confirmed (none are); otherwise such hits are "
                           "requires_mutation.", CU),
    "decision": ("Review decision (2026-11-20/21) that set the category, or 'draft proposal' when the draft rule "
                 "stands.", CU),
    "category_reason": ("Evidence behind the final category.", CU),
    "other_database_name": ("ResFinder gene name an accession override row claims.", CU),
    "draft_category": ("Category the draft rule proposed before review.", CU),
    "native_on_mobile_element": ("1 for a native gene counted acquired because its contig carries replication or "
                                 "mobilisation genes.", CU),
    "gene_key": ("Gene key of the group: the gene unit of all counts.", CU),
    "megares_versions": ("MEGARes releases (3, 4) that hit the group; counts come from 4 when it hit.", CU),
    "megares_type": ("MEGARes header type of the hit accessions.", CU),
    "megares_class": ("MEGARes header class.", CU), "megares_mechanism": ("MEGARes header mechanism.", CU),
    "n_megares_accessions_hit": ("Accessions of the group hit anywhere.", CU),
    "flag_mobile_element": ("1 when most hits are accessions whose NCBI product is a transposase, integrase or IS "
                            "element.", CU),
    "flag_regulator": ("1 when MEGARes v4 Gene_role = regulator, or a regulator mechanism.", CU),
    "flag_requires_snp": ("yes when every hit accession carries RequiresSNPConfirmation, some when some do, no "
                          "otherwise.", CU),
    "flag_biocide_metal_only": ("1 when the MEGARes type is Metals or Biocides, or the class is biocide and metal "
                                "resistance.", CU),
    "flag_single_database": ("1 when no ResFinder, AMRFinderPlus or CARD hit of the same gene exists in any run at "
                             "any threshold.", CU),
    "supporting_databases_strict": ("Core databases (ResFinder, AMRFinderPlus, CARD) hitting the same gene at the "
                                    "main rule.", CU),
    "supporting_databases_any": ("The same at any threshold.", CU),
    "other_databases_any": ("Other databases hitting the same gene (ARGs-OAP/SARG, DeepARG, BacMet, ResFinderFG, "
                            "ARG-ANNOT).", CU),
    "samples_with_core_support": ("Samples with a main-rule MEGARes hit and a core-database hit of the same gene.", CU),
    "hits_any": ("Every hit row of the group, any threshold.", CU), "samples_any": ("Samples of those hits.", CU),
    "megares_origin": ("MEGARes v4 extended-annotation Origin of the hit accessions, weighted by hits.", CU),
    "megares_gene_role": ("MEGARes v4 Gene_role.", CU),
    "ncbi_top_genera": ("Genera of the NCBI records identical to the hit accessions.", CU),
    "ncbi_plasmid_chromosome": ("Plasmid / chromosome records among them.", CU),
    "megares_cluster_other_groups": ("Other MEGARes groups sharing an 80 % cluster.", CU),
    "matched_gene_keys": ("Gene names compared across databases (group name plus ResFinder, CARD and NCBI names), "
                          "normalised to gene keys.", CU),
    "contig_top_genera": ("Kraken2 genera of the main-rule contig hits.", CU),
    "contig_plasmid_virus_chromosome": ("geNomad plasmid / virus / chromosome calls of those contigs.", CU),
    "in_resfinder_db": ("1 when some accession of the group comes from or is identical to a ResFinder sequence.", CU),
    "confidence": ("Confidence of the draft call: high, medium or low.", CU),
    "reason": ("Reason of the draft call.", CU), "source": ("Evidence source of the draft call.", CU),
    "review_note": ("Note for the reviewer.", CU),
}
for pfx, lvl, rule in (("reads", "Stage 3b reads", "strict_v1"), ("contigs", "Stage 3c contigs", "main")):
    for h in HOSTS:
        D_S6G[f"{pfx}_hits_{h}"] = (f"{lvl} hits of the group at the {rule} rule, {h}.", CU)
        D_S6G[f"{pfx}_samples_{h}"] = (f"Samples with such hits, {h}.", CU)
TH = "config/config.yaml supplement_s6.thresholds"
D_S6H = {
    "step": ("Pipeline step the threshold belongs to.", TH),
    "parameter": ("What is thresholded.", TH), "value": ("Value used.", TH),
    "used_for": ("Which tables or counts it decides.", TH),
    "source": ("Config key (config/config.yaml) or script it is set in; a script value is checked against that "
               "script's text at build time.", TH),
}
DICTS = [("S6a_gene_calls_by_sample.tsv", D_S6A), ("S6b_read_supported_acquired.tsv", D_S6B),
         ("S6c_intrinsic_genes_card.tsv", D_S6C), ("S6d_card_aliases.tsv", D_S6D),
         ("S6e_bat_panel_origin.tsv", D_S6E), ("S6f_database_comparison.tsv", D_S6F),
         ("S6g_megares_curation.tsv", D_S6G), ("S6h_thresholds.tsv", D_S6H)]
out = []
for name, desc in DICTS:
    with open(os.path.join(OUT, name), newline="") as fh:
        header = next(csv.reader(fh, delimiter="\t"))
    missing = [c for c in header if c not in desc]
    extra = [c for c in desc if c not in header]
    if missing or extra:
        sys.exit(f"{name}: columns without a description {missing}, descriptions without a column {extra}")
    out += [{"table": name, "column": c, "description": desc[c][0], "source": desc[c][1]} for c in header]
write("S6_columns.tsv", ["table", "column", "description", "source"], out)
print(f"S6_columns: {len(out)} columns over {len(DICTS)} tables")

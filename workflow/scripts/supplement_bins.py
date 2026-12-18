"""Supplementary Table S4 (all 538 metagenome-assembled bins) and docs/bin_counts.tsv.

Joins tables that already exist; nothing is recomputed:
- results/stage3m_binning/all/bins.tsv: every bin with its run, sample, host, CheckM2 quality, size and depth;
- results/stage3m_binning/analysis/all/bins.tsv: the analysis set (high + medium quality);
- results/funcgen/gtdbtk/gtdbtk.summary.tsv: GTDB-Tk r220 classification and the closest reference with its ANI;
- results/bin_domain_check/bin_domain_check.tsv: the eukaryotic-contig flag and `domain_call` (analysis set only);
- results/bin_phylogeny/selected_bins.tsv and bin_tips.tsv: the bins that entered the tree and became tips.

usage: supplement_bins.py <settings json> <out S4.tsv> <out S4.columns.tsv> <out bin_counts.tsv>
"""
import csv
import json
import os
import re
import sys

settings_json, out_s4, out_cols, out_counts = sys.argv[1:5]
S = json.loads(settings_json)
MIN_COMPLETENESS = float(S["min_completeness"])
EXPECTED_BINS = int(S["expected_bins"])

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
RANK_BY_PREFIX = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus",
                  "s": "species"}


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def bin_id(row):
    return f"{row['run_accession']}__{row['bin']}"


def placeholder(name):
    """GTDB placeholder names are alphanumeric (UBA4372, CAG-217, sp900541915); Latin names carry no digit."""
    return "yes" if re.search(r"[0-9]", name) else "no"


def na(value):
    """GTDB-Tk writes `N/A`; the table carries an empty cell instead."""
    value = (value or "").strip()
    return "" if value == "N/A" else value


bins = {bin_id(r): r for r in rd(S["bins"])}
analysis = {bin_id(r) for r in rd(S["analysis_bins"])}
gtdb = {r["user_genome"]: r for r in rd(S["gtdbtk"])}
domain = {r["bin_id"]: r for r in rd(S["bin_domain_check"])}
selected = {r["bin_id"] for r in rd(S["selected_bins"])}
tips = {r["bin_id"] for r in rd(S["bin_tips"])}

if len(bins) != EXPECTED_BINS:
    sys.exit(f"expected {EXPECTED_BINS} bins, found {len(bins)}")
for name, ids in (("GTDB-Tk", set(gtdb)), ("analysis set", analysis), ("bin domain check", set(domain)),
                  ("tree selection", selected), ("tree tips", tips)):
    if not ids <= set(bins):
        sys.exit(f"{name} covers bins that are not in {S['bins']}")
if set(domain) != analysis:
    sys.exit("the bin domain check and the analysis set cover different bins")
if set(gtdb) != set(bins):
    sys.exit("GTDB-Tk and the bin table cover different bins")

rows = []
for key in sorted(bins):
    b, g = bins[key], gtdb[key]
    d = domain.get(key)
    lineage = {rank: "" for rank in RANKS}
    classification = na(g["classification"])
    if not classification.startswith("d__"):
        sys.exit(f"{key} has no GTDB classification: {g['classification']!r}")
    for field in classification.split(";"):
        prefix, _, value = field.strip().partition("__")
        rank = RANK_BY_PREFIX.get(prefix)
        if rank is None:
            sys.exit(f"unknown GTDB rank prefix {prefix!r} for {key}")
        lineage[rank] = value.strip()
    # GTDB-Tk reports an ANI to the closest reference genome only when the bin was placed by ANI; otherwise the
    # closest genome in the placement tree is the best available neighbour. Which one is in `gtdb_ani_source`.
    if na(g["closest_genome_ani"]):
        reference, ani, af, source = (na(g["closest_genome_reference"]), na(g["closest_genome_ani"]),
                                      na(g["closest_genome_af"]), "closest_genome")
    elif na(g["closest_placement_ani"]):
        reference, ani, af, source = (na(g["closest_placement_reference"]), na(g["closest_placement_ani"]),
                                      na(g["closest_placement_af"]), "closest_placement")
    else:
        reference, ani, af, source = "", "", "", "none"

    lowest_rank = next((rank for rank in reversed(RANKS) if lineage[rank]), "")
    # GTDB-Tk assigns a species only by ANI to the closest reference genome (>= 95 %, with enough aligned fraction).
    species_at_95ani = ("yes" if lineage["species"] and source == "closest_genome" and float(ani or 0) >= 95
                        else "no")
    if lineage["species"] and species_at_95ani == "no":
        sys.exit(f"{key} has species {lineage['species']!r} without an ANI of at least 95 % to its reference")
    epithet = lineage["species"].partition(" ")[2]

    in_analysis = key in analysis
    archaeal = lineage["domain"] == "Archaea"
    eukaryotic = d["eukaryotic_flag"] == "yes" or d["domain_call"] == "not_bacterial" if d else False
    bacterial = lineage["domain"] == "Bacteria" and not eukaryotic
    rows.append({
        "bin_id": key,
        "run_accession": b["run_accession"],
        "sample_id": b["sample_id"],
        "host": b["host"],
        "host_group": b["batch"],
        "bin": b["bin"],
        "quality": b["quality"],
        "checkm2_completeness": b["checkm2_completeness"],
        "checkm2_contamination": b["checkm2_contamination"],
        "size_bp": b["size_bp"],
        "contigs": b["contigs"],
        "mean_depth": b["mean_depth"],
        "gtdb_classification": na(g["classification"]),
        **{f"gtdb_{rank}": lineage[rank] for rank in RANKS},
        "gtdb_closest_reference": reference,
        "gtdb_closest_ani": ani,
        "gtdb_closest_af": af,
        "gtdb_ani_source": source,
        "lowest_rank": lowest_rank,
        "species_at_95ani": species_at_95ani,
        "placeholder_species": placeholder(epithet),
        "placeholder_genus": placeholder(lineage["genus"]),
        "has_gtdb_species": "yes" if lineage["species"] else "no",
        "low_quality_flag": "yes" if b["quality"] == "low" else "no",
        # The eukaryotic and domain calls were only made for the analysis set; low-quality bins are not assessed.
        "eukaryotic_flag": ("yes" if eukaryotic else "no") if d else "not_assessed",
        "archaeal_flag": "yes" if archaeal else "no",
        "bacterial": "yes" if bacterial else "no",
        "analysis_set": "yes" if in_analysis else "no",
        "in_tree": "yes" if key in tips else "no",
    })

FIELDS = ["bin_id", "run_accession", "sample_id", "host", "host_group", "bin", "quality",
          "checkm2_completeness", "checkm2_contamination", "size_bp", "contigs", "mean_depth",
          "gtdb_classification", *[f"gtdb_{rank}" for rank in RANKS],
          "gtdb_closest_reference", "gtdb_closest_ani", "gtdb_closest_af", "gtdb_ani_source",
          "lowest_rank", "species_at_95ani", "placeholder_species", "placeholder_genus",
          "has_gtdb_species", "low_quality_flag", "eukaryotic_flag", "archaeal_flag", "bacterial",
          "analysis_set", "in_tree"]
write(out_s4, rows, FIELDS)

COLUMNS = [
    ("bin_id", "Bin identifier, `<run accession>__<bin>`.", "results/stage3m_binning/all/bins.tsv"),
    ("run_accession", "SRA run accession the bin was assembled and binned from (PRJNA1204523).",
     "results/stage3m_binning/all/bins.tsv"),
    ("sample_id", "Sample name of that run.", "results/stage3m_binning/all/bins.tsv"),
    ("host", "Host species as written on the sample sheet.", "results/stage3m_binning/all/bins.tsv"),
    ("host_group", "Host group used throughout the analysis (sample-sheet batch).",
     "results/stage3m_binning/all/bins.tsv"),
    ("bin", "metaWRAP bin name within the run.", "results/stage3m_binning/all/bins.tsv"),
    ("quality", "CheckM2 quality tier: high, medium or low (MIMAG-style thresholds of the binning stage).",
     "results/stage3m_binning/all/bins.tsv"),
    ("checkm2_completeness", "CheckM2 completeness, per cent.", "results/stage3m_binning/all/bins.tsv"),
    ("checkm2_contamination", "CheckM2 contamination, per cent.", "results/stage3m_binning/all/bins.tsv"),
    ("size_bp", "Total length of the bin in base pairs.", "results/stage3m_binning/all/bins.tsv"),
    ("contigs", "Number of contigs in the bin.", "results/stage3m_binning/all/bins.tsv"),
    ("mean_depth", "Mean read depth of the bin in its own sample.", "results/stage3m_binning/all/bins.tsv"),
    ("gtdb_classification", "Full GTDB-Tk r220 classification string.",
     "results/funcgen/gtdbtk/gtdbtk.summary.tsv"),
    *[(f"gtdb_{rank}", f"GTDB {rank} of that classification, without the rank prefix; empty when unassigned.",
       "results/funcgen/gtdbtk/gtdbtk.summary.tsv") for rank in RANKS],
    ("gtdb_closest_reference", "Accession of the closest GTDB r220 reference genome.",
     "results/funcgen/gtdbtk/gtdbtk.summary.tsv"),
    ("gtdb_closest_ani", "ANI to that reference, per cent; empty when GTDB-Tk reported none.",
     "results/funcgen/gtdbtk/gtdbtk.summary.tsv"),
    ("gtdb_closest_af", "Aligned fraction of that ANI comparison.", "results/funcgen/gtdbtk/gtdbtk.summary.tsv"),
    ("gtdb_ani_source", "Which GTDB-Tk column the reference and ANI come from: `closest_genome` (the ANI-based "
     "species assignment), `closest_placement` (nearest genome in the placement tree) or `none`.",
     "results/funcgen/gtdbtk/gtdbtk.summary.tsv"),
    ("lowest_rank", "Lowest GTDB rank with a name in `gtdb_classification` (domain, phylum, class, order, family, "
     "genus or species).", "this table"),
    ("species_at_95ani", "yes when the GTDB species was assigned by an ANI of at least 95 % to the closest reference "
     "genome (`gtdb_ani_source` is `closest_genome`); no when no species was assigned.", "this table"),
    ("placeholder_species", "yes when the GTDB species epithet is an alphanumeric placeholder (for example "
     "`sp900541915`) rather than a Latin name; no for Latin names and when no species was assigned.", "this table"),
    ("placeholder_genus", "yes when the GTDB genus is an alphanumeric placeholder (for example `UBA4372`, `CAG-217`) "
     "rather than a Latin name; no for Latin names, including suffixed ones such as `Blautia_A`, and when no genus "
     "was assigned.", "this table"),
    ("has_gtdb_species", "yes when GTDB-Tk assigned a species.", "this table"),
    ("low_quality_flag", "yes when `quality` is low; these bins are left out of every analysis.", "this table"),
    ("eukaryotic_flag", "yes when the bin domain check flagged eukaryotic contigs or called the bin "
     "`not_bacterial`; `not_assessed` for low-quality bins, which the check did not cover.",
     "results/bin_domain_check/bin_domain_check.tsv"),
    ("archaeal_flag", "yes when the GTDB domain is Archaea.", "this table"),
    ("bacterial", "yes when the GTDB domain is Bacteria and the bin is not flagged as eukaryotic.", "this table"),
    ("analysis_set", "yes when the bin is in the analysis set (high or medium quality).",
     "results/stage3m_binning/analysis/all/bins.tsv"),
    ("in_tree", "yes when the bin is a tip of the bin phylogeny (one tip per 95 % ANI species cluster, plus every "
     "bin without a GTDB species).", "results/bin_phylogeny/bin_tips.tsv"),
]
if [c for c, _, _ in COLUMNS] != FIELDS:
    sys.exit("the column dictionary and the table columns disagree")
write(out_cols, [{"column": c, "description": d, "source": s} for c, d, s in COLUMNS],
      ["column", "description", "source"])

STEPS = [
    ("bins_all", lambda r: True),
    ("low_quality", lambda r: r["low_quality_flag"] == "yes"),
    ("analysis_set", lambda r: r["analysis_set"] == "yes"),
    ("non_bacterial", lambda r: r["analysis_set"] == "yes" and r["bacterial"] == "no"),
    ("bacterial_analysis_set", lambda r: r["analysis_set"] == "yes" and r["bacterial"] == "yes"),
    ("complete_ge_min", lambda r: r["analysis_set"] == "yes" and r["bacterial"] == "yes"
     and float(r["checkm2_completeness"]) >= MIN_COMPLETENESS),
    ("with_gtdb_species", lambda r: r["analysis_set"] == "yes" and r["bacterial"] == "yes"
     and float(r["checkm2_completeness"]) >= MIN_COMPLETENESS and r["has_gtdb_species"] == "yes"),
    ("in_tree", lambda r: r["in_tree"] == "yes"),
]

counts = []
for host_group in sorted({r["host_group"] for r in rows}) + ["all_hosts"]:
    subset = rows if host_group == "all_hosts" else [r for r in rows if r["host_group"] == host_group]
    counts.append({"host_group": host_group, **{name: sum(1 for r in subset if keep(r)) for name, keep in STEPS}})
write(out_counts, counts, ["host_group", *[name for name, _ in STEPS]])

total = counts[-1]
# The cascade must reproduce the two tables the tree rule wrote for itself.
if total["complete_ge_min"] != len(selected):
    sys.exit(f"bins at >= {MIN_COMPLETENESS:g} % completeness: {total['complete_ge_min']}, "
             f"but {S['selected_bins']} has {len(selected)}")
if total["in_tree"] != len(tips):
    sys.exit(f"bins in the tree: {total['in_tree']}, but {S['bin_tips']} has {len(tips)}")

print(f"bins: {len(rows)}")
bacterial_set = [r for r in rows if r["analysis_set"] == "yes" and r["bacterial"] == "yes"]
print(f"bacterial analysis bins: {len(bacterial_set)}; with species {sum(r['gtdb_species'] != '' for r in bacterial_set)}"
      f", placeholder species {sum(r['placeholder_species'] == 'yes' for r in bacterial_set)}"
      f", with genus {sum(r['gtdb_genus'] != '' for r in bacterial_set)}"
      f", with family {sum(r['gtdb_family'] != '' for r in bacterial_set)}")
for name, _ in STEPS:
    print(f"{name}: {total[name]}")

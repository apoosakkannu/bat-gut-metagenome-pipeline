"""Bin phylogeny, step 5: one annotation row per tree tip.

Everything is read from tables that already exist. Bin tips carry the host group, sample, GTDB taxonomy, CheckM2
completeness, the specialist function calls and acquired resistance genes of the bin function table, the Stage 3f
lens flag, the plant-associated tag of the plant-taxa bin screen when that table is available, and how many bins the
tip's 95 % ANI cluster holds. Reference and outgroup tips carry only their GTDB taxonomy and what they are.

The plant screen table is optional: `plant_screen_table` may be empty, or name a file that has not been written yet,
and the tag is then left blank for every tip rather than failing the tree.

usage: bin_phylogeny_annotation.py <tips.tsv> <tip_sources.tsv> <rooted.nwk> <bin_function_table.tsv>
                                   <settings json> <out annotation.tsv>
"""
import csv
import json
import os
import sys

from Bio import Phylo

tips_path, sources_path, tree_path, bft_path, settings_json, out_path = sys.argv[1:7]
S = json.loads(settings_json)
PLANT_TABLE = S.get("plant_screen_table", "")
PLANT_BIN_COLUMN = S.get("plant_screen_bin_column", "bin_id")
PLANT_TAG_COLUMNS = S.get("plant_screen_tag_columns", [])
PLANT_FLAG_COLUMN = S.get("plant_screen_flag_column", "")

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


tips = {r["bin_id"]: r for r in rd(tips_path)}
sources = {r["tip"]: r for r in rd(sources_path)}
bft = {r["bin_id"]: r for r in rd(bft_path)}

plant, plant_flagged = {}, set()
plant_note = "no plant-taxa screen table configured"
if PLANT_TABLE:
    if os.path.exists(PLANT_TABLE):
        rows = rd(PLANT_TABLE)
        missing = [c for c in PLANT_TAG_COLUMNS if rows and c not in rows[0]]
        if missing:
            sys.exit(f"{PLANT_TABLE} has no column(s) {missing}; fix plant_screen_tag_columns")
        for row in rows:
            # The screen table keys bins by run and bin name, not by bin_id; build the id when the configured
            # column is not there, so the table does not have to be rewritten for this tree.
            bin_id = row.get(PLANT_BIN_COLUMN, "") or f"{row.get('run_accession', '')}__{row.get('bin', '')}"
            tags = [f"{c}={row[c]}" for c in PLANT_TAG_COLUMNS if row.get(c, "") not in ("", "no", "0")]
            if not bin_id.strip("_"):
                continue
            if tags:
                plant[bin_id] = ";".join(tags)
            # The descriptive tag carries skani's best hit whatever its ANI; only the screen's own flag column
            # says the bin actually reached the screen's threshold. The figure ring uses the flag, not the tag.
            if PLANT_FLAG_COLUMN and row.get(PLANT_FLAG_COLUMN, "") not in ("", "no", "0"):
                plant_flagged.add(bin_id)
        plant_note = (f"{PLANT_TABLE}: {len(plant)} of {len(rows)} screened bins tagged, "
                      f"{len(plant_flagged)} flagged by {PLANT_FLAG_COLUMN or '(no flag column)'}")
    else:
        plant_note = f"{PLANT_TABLE} not written yet; the tag is blank"

tree = Phylo.read(tree_path, "newick")
order = [t.name for t in tree.get_terminals()]
if set(order) != set(sources):
    sys.exit("the tree tips and the tip sources table disagree")

FIELDS = ["tip", "tip_order", "tip_kind", "label", "host_group", "sample_id", "run_accession", "bin",
          "gtdb_classification", *[f"gtdb_{rank}" for rank in RANKS], "checkm2_completeness",
          "checkm2_contamination", "quality", "size_bp", "cluster", "cluster_size", "tip_reason",
          "specialist_calls", "specialist_classes", "acquired_resistance", "acquired_genes", "acquired_gene_list",
          "acquired_classes", "lens_flag", "lens_flag_hits", "bacterial_lens_flag", "plant_associated",
          "plant_associated_tag", "reference_for_lineage"]


def taxon(classification, rank):
    prefix = rank[0] + "__"
    for field in classification.split(";"):
        if field.startswith(prefix):
            return field
    return ""


def prefixed(value, rank):
    """One spelling per rank. funcgen_bins stores bare names ("Bacillota_A"), GTDB-Tk the prefixed form
    ("p__Bacillota_A"); mixing them splits one phylum into two colours and eats three characters off every
    species label."""
    value = value.strip()
    prefix = rank[0] + "__"
    if not value or value == prefix:
        return ""
    return value if value.startswith(prefix) else prefix + value


def name_of(value, rank):
    return value.removeprefix(rank[0] + "__")


rows = []
for n, tip in enumerate(order, start=1):
    src = sources[tip]
    row = {f: "" for f in FIELDS}
    row.update({"tip": tip, "tip_order": n, "tip_kind": src["tip_kind"],
                "gtdb_classification": src["gtdb_classification"],
                "reference_for_lineage": src["lineage"]})
    classification = src["gtdb_classification"]
    for rank in RANKS:
        row[f"gtdb_{rank}"] = taxon(classification, rank)

    if src["tip_kind"] == "bin":
        t = tips[tip]
        row.update({k: t.get(k, "") for k in ("host_group", "sample_id", "run_accession", "bin", "quality",
                                              "checkm2_completeness", "checkm2_contamination", "size_bp",
                                              "cluster", "cluster_size", "tip_reason")})
        row["gtdb_classification"] = t["gtdb_classification"]
        for rank in RANKS:
            row[f"gtdb_{rank}"] = (prefixed(t.get(f"gtdb_{rank}", ""), rank)
                                   or taxon(t["gtdb_classification"], rank))
        f = bft.get(tip, {})
        row.update({
            "specialist_calls": f.get("specialist_calls", ""),
            "specialist_classes": f.get("specialist_classes", ""),
            "acquired_resistance": f.get("acquired_resistance", ""),
            "acquired_gene_list": f.get("acquired_gene_list", ""),
            "lens_flag": f.get("lens_flag", ""),
            "lens_flag_hits": f.get("lens_flag_hits", ""),
        })
        genes = [g for g in f.get("acquired_gene_list", "").split(";") if g]
        row["acquired_genes"] = len(genes)
        row["plant_associated_tag"] = plant.get(tip, "")
        row["plant_associated"] = "1" if tip in plant_flagged else "0"
        species = name_of(row["gtdb_species"], "species")
        genus = name_of(row["gtdb_genus"], "genus")
        name = species or (f"{genus} sp." if genus else "")
        row["label"] = f"{t['sample_id']} {t['bin']} | {name or 'unclassified'}"
    else:
        species = name_of(taxon(classification, "species"), "species")
        genus = name_of(taxon(classification, "genus"), "genus")
        row["label"] = f"{tip} | {species or genus or 'unclassified'}"
    rows.append(row)

os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
with open(out_path, "w", newline="") as handle:
    w = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

kinds = {}
for row in rows:
    kinds[row["tip_kind"]] = kinds.get(row["tip_kind"], 0) + 1
print("tips: " + ", ".join(f"{k} {v}" for k, v in sorted(kinds.items())))
print(f"plant-associated tag: {plant_note}")
missing = sorted(t for t in tips if t not in bft)
if missing:
    print(f"bin tips with no bin_function_table row: {len(missing)} (first: {missing[0]})")

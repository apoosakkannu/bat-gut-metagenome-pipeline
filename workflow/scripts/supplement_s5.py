"""Supplementary Table S5, bin function: the 509 bacterial analysis bins.

Outputs (all under supplement/):
- S5a_bin_function.tsv: one row per bin of results/bin_function_table/bin_function_table.tsv (unfiltered columns,
  not the `_bacteria_only` twins): identity and quality, the eight function-group presence calls, the three
  specialist calls, genes and genes per megabase of chitinase, plant cell wall, mucin-foraging and starch CAZymes,
  complete KEGG modules, genes with a KEGG ortholog and genes of unknown function.
- S5b_function_catalogue.tsv: config/function_catalogue.tsv unchanged plus the database and tool each row's
  evidence comes from (`supplement_s5.catalogue_sources`).
- S5c_ko_matrix.tsv.gz: genes per KEGG ortholog, one row per bin, one column per KO present in any of the bins.
- S5d_cazy_matrix.tsv: genes per CAZy family, one row per bin, one column per family present in any of the bins.
- S5_columns.tsv: column dictionary of all four.

Densities are genes / size_bp * 1e6. Starch CAZymes are the bin_roles starch families (config
bin_roles.starch_families); the function table has no starch function, so they are counted here from
results/funcgen/cazy_families.tsv. Genes of unknown function are counted per gene from the eggNOG-mapper annotations:
no eggNOG hit, or a hit whose COG category is one of `unknown_cog_categories` (or empty) and that has no KEGG
ortholog. Nothing else is recomputed.

usage: supplement_s5.py '<settings json>'|@<settings file> <s5a> <s5b> <s5c.gz> <s5d> <columns>
"""
import csv
import gzip
import io
import json
import sys
from collections import defaultdict

arg = sys.argv[1]
settings = json.load(open(arg[1:])) if arg.startswith("@") else json.loads(arg)
OUT_A, OUT_B, OUT_C, OUT_D, OUT_COLS = sys.argv[2:7]
S = settings
HOST_ORDER = ["mallard", "nathusius_bat", "blackbird", "wood_pigeon"]
GROUPS = ["carbohydrate_use", "fermentation_scfa", "vitamin_cofactor_supply", "plant_growth_benefit",
          "host_interface", "virulence_related", "defence_and_resistance", "mobile_genetic_elements"]
SPECIALISTS = ["chitinase", "plant_polymer", "mucin"]


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, fields, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def per_mb(n, size):
    return f"{n / size * 1e6:.2f}"


# ---- bins --------------------------------------------------------------------------------------------------------
bft = read(S["function_table"])
if len(bft) != S["expected_bins"]:
    sys.exit(f"{len(bft)} bins in {S['function_table']}, expected {S['expected_bins']}")
if {r["gtdb_domain"] for r in bft} != {"Bacteria"}:
    sys.exit("non-bacterial bin in the function table")
bft.sort(key=lambda r: (HOST_ORDER.index(r["host_group"]), r["bin_id"]))
bins = [r["bin_id"] for r in bft]
bin_set = set(bins)
if len(bin_set) != len(bins):
    sys.exit("duplicate bin_id in the function table")

# ---- KO and CAZy long tables -> per-bin dicts -------------------------------------------------------------------
ko = defaultdict(dict)
for r in read(S["ko_counts"]):
    if r["bin_id"] in bin_set:
        ko[r["bin_id"]][r["ko"]] = int(r["genes"])
cazy = defaultdict(dict)
for r in read(S["cazy_families"]):
    if r["bin_id"] in bin_set:
        cazy[r["bin_id"]][r["cazy_family"]] = int(r["genes"])

# ---- per-gene eggNOG annotations: hits, KO genes, unknown function ----------------------------------------------
unknown_cog = set(S["unknown_cog_categories"])
annotated = defaultdict(int)
with_ko = defaultdict(int)
unknown_hit = defaultdict(int)
with open(S["eggnog"]) as fh:
    header = None
    for line in fh:
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#query"):
            header = {c: i for i, c in enumerate(f)}
            continue
        bid = f[0].rsplit("__", 1)[0]
        if bid not in bin_set:
            continue
        cog = f[header["COG_category"]]
        has_ko = f[header["KEGG_ko"]] not in ("", "-")
        annotated[bid] += 1
        with_ko[bid] += has_ko
        if not has_ko and (cog in ("", "-") or set(cog) <= unknown_cog):
            unknown_hit[bid] += 1
if header is None:
    sys.exit(f"no header line in {S['eggnog']}")

# ---- S5a ---------------------------------------------------------------------------------------------------------
starch = S["starch_families"]
rows_a = []
for r in bft:
    bid = r["bin_id"]
    size, genes = int(r["size_bp"]), int(r["genes"])
    if size <= 0 or genes <= 0:
        sys.exit(f"{bid}: size_bp {size}, genes {genes}")
    # Cross-checks against the function table / funcgen counts this table reports.
    if annotated[bid] != int(r["genes_eggnog"]):
        sys.exit(f"{bid}: {annotated[bid]} eggNOG genes, function table says {r['genes_eggnog']}")
    if with_ko[bid] != int(r["genes_ko"]):
        sys.exit(f"{bid}: {with_ko[bid]} genes with a KO, function table says {r['genes_ko']}")
    if len(ko[bid]) != int(r["distinct_kos"]):
        sys.exit(f"{bid}: {len(ko[bid])} KOs in ko_counts, function table says {r['distinct_kos']}")
    if sum(cazy[bid].values()) != int(r["cazyme_genes"]):
        sys.exit(f"{bid}: CAZy family sum differs from cazyme_genes")
    sets = {
        "chitinase": int(r["chitinase_genes"]),
        "plant_cell_wall": int(r["plant_polymer_genes"]),
        "mucin": int(r["mucin_genes"]),
        "starch": sum(cazy[bid].get(fam, 0) for fam in starch),
    }
    if sets["chitinase"] != int(r["fn_chitin_cazy_count"]):
        sys.exit(f"{bid}: chitinase_genes != fn_chitin_cazy_count")
    if sets["plant_cell_wall"] != sum(int(r[f"fn_{x}_cazy_count"]) for x in ("cellulose", "hemicellulose", "pectin")):
        sys.exit(f"{bid}: plant_polymer_genes != cellulose + hemicellulose + pectin")
    if sets["mucin"] != int(r["fn_host_glycan_mucin_cazy_count"]):
        sys.exit(f"{bid}: mucin_genes != fn_host_glycan_mucin_cazy_count")
    no_hit = genes - annotated[bid]
    unknown = no_hit + unknown_hit[bid]
    out = {
        "bin_id": bid, "host_group": r["host_group"], "host": r["host"], "sample_id": r["sample_id"],
        "run_accession": r["run_accession"], "bin": r["bin"], "quality": r["quality"],
        "checkm2_completeness": r["checkm2_completeness"], "checkm2_contamination": r["checkm2_contamination"],
        "size_bp": size, "gtdb_phylum": r["gtdb_phylum"], "gtdb_family": r["gtdb_family"],
        "gtdb_genus": r["gtdb_genus"], "gtdb_species": r["gtdb_species"],
        "insufficient_evidence": r["insufficient_evidence"],
    }
    for g in GROUPS:
        out[f"{g}_present"] = r[f"{g}_present"]
    out["groups_present"] = r["groups_present"]
    for s in SPECIALISTS:
        out[f"{s}_specialist"] = r[f"{s}_specialist"]
    out["specialist_classes"] = r["specialist_classes"]
    for name, n in sets.items():
        out[f"{name}_genes"] = n
        out[f"{name}_genes_per_mb"] = per_mb(n, size)
    out["starch_families_found"] = ";".join(f"{f}:{cazy[bid][f]}" for f in starch if cazy[bid].get(f)) or "none"
    out["complete_modules"] = r["complete_modules"]
    out["complete_modules_list"] = r["complete_modules_list"]
    out["genes"] = genes
    out["genes_with_ko"] = with_ko[bid]
    out["genes_with_ko_pct"] = f"{100 * with_ko[bid] / genes:.1f}"
    out["distinct_kos"] = len(ko[bid])
    out["genes_no_eggnog_hit"] = no_hit
    out["genes_eggnog_unknown_function"] = unknown_hit[bid]
    out["genes_unknown_function"] = unknown
    out["genes_unknown_function_pct"] = f"{100 * unknown / genes:.1f}"
    rows_a.append(out)
fields_a = list(rows_a[0])
write(OUT_A, fields_a, rows_a)

# ---- S5b ---------------------------------------------------------------------------------------------------------
cat = read(S["catalogue"])
src = S["catalogue_sources"]
rows_b = []
for r in cat:
    entry = src["by_function"].get(r["function_id"]) or src["by_evidence"].get(r["evidence"])
    if not entry:
        sys.exit(f"no source for catalogue row {r['function_id']} (evidence {r['evidence']})")
    rows_b.append({**r, "source_database": entry["database"], "source_tool": entry["tool"]})
unused = set(src["by_function"]) - {r["function_id"] for r in cat}
if unused:
    sys.exit(f"catalogue_sources.by_function names unknown functions: {sorted(unused)}")
cat_fields = list(cat[0])
write(OUT_B, cat_fields + ["source_database", "source_tool"], rows_b)


# ---- S5c / S5d matrices ------------------------------------------------------------------------------------------
def matrix(per_bin):
    cols = sorted({k for d in per_bin.values() for k in d})
    head = ["bin_id", "host_group"] + cols
    host = {r["bin_id"]: r["host_group"] for r in bft}
    lines = ["\t".join(head)]
    for b in bins:
        d = per_bin.get(b, {})
        lines.append("\t".join([b, host[b]] + [str(d.get(c, 0)) for c in cols]))
    return cols, "\n".join(lines) + "\n"


ko_cols, ko_text = matrix(ko)
# mtime=0 and no file name so the gzip is byte-identical on rerun.
with open(OUT_C, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as gz:
    gz.write(ko_text.encode())
cazy_cols, cazy_text = matrix(cazy)
with open(OUT_D, "w") as fh:
    fh.write(cazy_text)

# ---- column dictionary -------------------------------------------------------------------------------------------
BFT_SRC = S["function_table"]
CAZ_SRC = S["cazy_families"]
EGG_SRC = S["eggnog"]
dens = "Genes per megabase of bin sequence: {0}_genes / size_bp * 1e6, 2 decimals."
desc_a = {
    "bin_id": ("Bin identifier, `<run accession>__<bin>`; the key of every S5 table and of S4.", BFT_SRC),
    "host_group": ("Host group: mallard, nathusius_bat, blackbird or wood_pigeon.", BFT_SRC),
    "host": ("Host species as written on the sample sheet.", BFT_SRC),
    "sample_id": ("Sample name of the run.", BFT_SRC),
    "run_accession": ("SRA run accession the bin was assembled and binned from.", BFT_SRC),
    "bin": ("metaWRAP refined bin name within the run.", BFT_SRC),
    "quality": ("CheckM2 quality class of the analysis set: high or medium (low-quality bins are not in S5).",
                BFT_SRC),
    "checkm2_completeness": ("CheckM2 completeness, %.", BFT_SRC),
    "checkm2_contamination": ("CheckM2 contamination, %.", BFT_SRC),
    "size_bp": ("Bin size, bp; the denominator of every per-megabase column.", BFT_SRC),
    "gtdb_phylum": ("GTDB-Tk r220 phylum.", BFT_SRC),
    "gtdb_family": ("GTDB-Tk r220 family.", BFT_SRC),
    "gtdb_genus": ("GTDB-Tk r220 genus (empty when not assigned).", BFT_SRC),
    "gtdb_species": ("GTDB-Tk r220 species (empty when not assigned).", BFT_SRC),
    "insufficient_evidence": ("1 when the bin_roles rule finds too little evidence for a role call: completeness "
                              "below bin_roles.min_completeness, no GTDB genus, or too few annotated genes; the "
                              "bin's calls are still reported here.", BFT_SRC),
    "groups_present": ("Semicolon-separated function groups with `<group>_present` = 1.", BFT_SRC),
    "specialist_classes": ("Semicolon-separated specialist calls the bin meets (chitinase, plant_polymer, mucin); "
                           "`none` when it meets none.", BFT_SRC),
    "starch_families_found": ("Starch CAZy families present with their gene counts, `family:genes`; `none` when "
                              "there are none.", CAZ_SRC),
    "complete_modules": ("Number of KEGG modules complete in the bin (kegg-pathways-completeness 1.4.4 on the "
                         "eggNOG-mapper KOs).", BFT_SRC),
    "complete_modules_list": ("Comma-separated complete KEGG module identifiers.", BFT_SRC),
    "genes": ("Predicted protein-coding genes (Prodigal).", BFT_SRC),
    "genes_with_ko": ("Genes with at least one KEGG ortholog in their eggNOG-mapper annotation (KEGG_ko not empty).",
                      EGG_SRC),
    "genes_with_ko_pct": ("genes_with_ko / genes * 100, 1 decimal.", EGG_SRC),
    "distinct_kos": ("Distinct KEGG orthologs in the bin; the non-zero cells of its S5c row.", S["ko_counts"]),
    "genes_no_eggnog_hit": ("Genes with no eggNOG-mapper hit at all.", EGG_SRC),
    "genes_eggnog_unknown_function": (
        "Genes with an eggNOG-mapper hit but no KEGG ortholog and a COG category that is empty or only "
        f"{'/'.join(sorted(unknown_cog))} (function unknown).", EGG_SRC),
    "genes_unknown_function": ("Genes of unknown function: genes_no_eggnog_hit + genes_eggnog_unknown_function.",
                               EGG_SRC),
    "genes_unknown_function_pct": ("genes_unknown_function / genes * 100, 1 decimal.", EGG_SRC),
}
cat_desc = {r["function_id"]: r for r in cat}
group_text = {
    "carbohydrate_use": "carbohydrate use (cellulose, hemicellulose, pectin, chitin, host glycan / mucin CAZymes)",
    "fermentation_scfa": "fermentation to short-chain fatty acids (butyrate, propionate routes)",
    "vitamin_cofactor_supply": "vitamin and cofactor supply (complete B-vitamin and menaquinone KEGG modules)",
    "plant_growth_benefit": "plant growth benefit (nitrogen fixation, or >= 2 of PQQ, acdS, siderophore NRPS, ipdC)",
    "host_interface": "host interface (flagella)",
    "virulence_related": "virulence related (T2SS/T3SS/T4SS, host-lens PHI-base hits, KEGG pathogenicity modules)",
    "defence_and_resistance": "defence and resistance (T6SS, acquired resistance genes)",
    "mobile_genetic_elements": "mobile genetic elements (plasmid and virus contigs, acquired genes on them)",
}
for g in GROUPS:
    desc_a[f"{g}_present"] = (f"1 when the function group {group_text[g]} is present in the bin, by the presence "
                              "rule of S5b (any function of the group, or the group rule in "
                              "bin_function_table.group_presence); 0 otherwise.", BFT_SRC)
spec_text = {
    "chitinase": ">= 2 GH18/GH19 genes, or 1 with a CBM5/CBM12 family in the same bin",
    "plant_polymer": ">= 3 cellulose + hemicellulose + pectin CAZyme genes",
    "mucin": ">= 3 GH20/GH29/GH33/GH95 genes",
}
for s in SPECIALISTS:
    desc_a[f"{s}_specialist"] = (f"1 when the bin meets the {s} specialist call ({spec_text[s]}; "
                                 "config bin_function_table.specialist); 0 otherwise. Independent of the other "
                                 "calls.", BFT_SRC)
set_text = {
    "chitinase": ("Chitinase CAZyme genes, GH18 + GH19 (function chitin_cazy).", BFT_SRC),
    "plant_cell_wall": ("Plant cell wall CAZyme genes: cellulose (GH5/6/8/9/12/44/45/48) + hemicellulose "
                        "(GH10/11/43/51) + pectin (GH28, PL1/2/3/9/10/11, CE8) families (function table "
                        "plant_polymer_genes).", BFT_SRC),
    "mucin": ("Host glycan and mucin-foraging CAZyme genes, GH20/GH29/GH33/GH95 (function "
              "host_glycan_mucin_cazy).", BFT_SRC),
    "starch": (f"Starch CAZyme genes, families {'/'.join(starch)} (config bin_roles.starch_families); not a "
               "function of the catalogue.", CAZ_SRC),
}
for name, (text, source) in set_text.items():
    desc_a[f"{name}_genes"] = (text + " A gene in two listed families counts in each.", source)
    desc_a[f"{name}_genes_per_mb"] = (dens.format(name), source)
missing = [c for c in fields_a if c not in desc_a]
if missing:
    sys.exit(f"no description for S5a columns {missing}")

desc_b = {
    "group": "Function group (eight, never combined into one score).",
    "group_valence": "Valence label of the group: beneficial, neutral, concerning or context.",
    "function_id": "Function identifier; `fn_<function_id>_count` in results/bin_function_table.",
    "function_name": "Function name.",
    "evidence": "Evidence type: ko (KEGG orthologs), cazy_family (CAZy families), kegg_module (complete KEGG "
                "modules) or table_column (a column of an existing results table).",
    "identifiers": "Semicolon-separated KOs, CAZy families, KEGG modules or column names the function counts.",
    "unit": "What the function counts in a bin (genes, modules, hits or contigs).",
    "presence_rule": "How the function is called present in a bin.",
    "min_count": "Minimum count for the function to be present.",
    "counts_in_group_total": "yes when the function's count enters its group gene total.",
    "source_table": "Pipeline table the bin counts are read from.",
    "notes": "Curation notes.",
    "source_database": "Database the evidence comes from, with its version (S12 lists md5 and download source).",
    "source_tool": "Tool and version that produced the evidence.",
}
missing = [c for c in cat_fields if c not in desc_b]
if missing:
    sys.exit(f"no description for catalogue columns {missing}")

cols = [{"table": "S5a_bin_function.tsv", "column": c, "description": desc_a[c][0], "source": desc_a[c][1]}
        for c in fields_a]
cols += [{"table": "S5b_function_catalogue.tsv", "column": c, "description": desc_b[c],
          "source": S["catalogue"]} for c in cat_fields + ["source_database", "source_tool"]]
for table, source, what, n in [
        ("S5c_ko_matrix.tsv.gz", S["ko_counts"], "KEGG ortholog (Kxxxxx, eggNOG-mapper KEGG_ko)", len(ko_cols)),
        ("S5d_cazy_matrix.tsv", CAZ_SRC, "CAZy family (eggNOG-mapper CAZy column)", len(cazy_cols))]:
    cols.append({"table": table, "column": "bin_id", "description": "Bin identifier, as in S5a; one row per bin, "
                 "same order.", "source": BFT_SRC})
    cols.append({"table": table, "column": "host_group", "description": "Host group, as in S5a.",
                 "source": BFT_SRC})
    cols.append({"table": table, "column": "<identifier> (one column each)",
                 "description": f"Genes of the bin assigned to this {what}; {n} columns, every identifier found "
                 f"in at least one of the {len(bins)} bins, sorted. A gene with several identifiers counts in "
                 "each, so a row can sum to more than the bin's genes.", "source": source})
write(OUT_COLS, ["table", "column", "description", "source"], cols)

print(f"S5a {len(rows_a)} bins x {len(fields_a)} columns; S5b {len(rows_b)} functions; "
      f"S5c {len(ko_cols)} KOs; S5d {len(cazy_cols)} CAZy families", file=sys.stderr)

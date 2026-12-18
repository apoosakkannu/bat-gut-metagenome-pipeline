"""Functional genomics tables of the Stage 3m bins (funcgen): one row per bin joined to the bin table, long KO /
KEGG module / COG / CAZy tables, a bin x module completeness matrix and a per-host-group module summary.
README: docs/funcgen/README.md.
usage: python -I funcgen_tables.py <bins.tsv> <gtdbtk.summary.tsv> <module_completeness.tsv> <settings json>
       <funcgen dir> <out bins> <out kos> <out modules> <out matrix> <out cog> <out cazy> <out groups>
"""
import collections
import csv
import json
import statistics
import sys

(bins_tsv, gtdbtk_tsv, modules_tsv, settings, fgw, out_bins, out_kos, out_modules, out_matrix, out_cog, out_cazy,
 out_groups) = sys.argv[1:]
settings = json.loads(settings)
complete_min = float(settings["module_complete_min"])
group_qualities = set(settings["group_qualities"])

COG = {
    "J": "Translation, ribosomal structure and biogenesis", "A": "RNA processing and modification",
    "K": "Transcription", "L": "Replication, recombination and repair",
    "B": "Chromatin structure and dynamics", "D": "Cell cycle control, cell division, chromosome partitioning",
    "Y": "Nuclear structure", "V": "Defense mechanisms", "T": "Signal transduction mechanisms",
    "M": "Cell wall/membrane/envelope biogenesis", "N": "Cell motility", "Z": "Cytoskeleton",
    "W": "Extracellular structures", "U": "Intracellular trafficking, secretion, and vesicular transport",
    "O": "Posttranslational modification, protein turnover, chaperones", "X": "Mobilome: prophages, transposons",
    "C": "Energy production and conversion", "G": "Carbohydrate transport and metabolism",
    "E": "Amino acid transport and metabolism", "F": "Nucleotide transport and metabolism",
    "H": "Coenzyme transport and metabolism", "I": "Lipid transport and metabolism",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism", "R": "General function prediction only",
    "S": "Function unknown",
}
CAZY_CLASSES = ["GH", "GT", "PL", "CE", "AA", "CBM"]
RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]


def read_tsv(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


bins = read_tsv(bins_tsv)
for b in bins:
    b["bin_id"] = f"{b['run_accession']}__{b['bin']}"
    b["host_group"] = b["batch"]
by_id = {b["bin_id"]: b for b in bins}
if len(by_id) != len(bins):
    sys.exit("duplicate bin ids")

# Genes: one table per run.
genes = collections.Counter()
table = {}
called = set()  # every gene-called bin, analysis set or not
for run in sorted({b["run_accession"] for b in bins}):
    for g in read_tsv(f"{fgw}/runs/{run}/genes.tsv"):
        bid = f"{g['run_accession']}__{g['bin']}"
        called.add(bid)
        if bid not in by_id:
            continue  # a bin outside the analysis set (low quality)
        genes[bid] += 1
        table[bid] = g["translation_table"]
if set(genes) != set(by_id):
    sys.exit(f"bins with no gene calls: {sorted(set(by_id) - set(genes))[:5]}")

# eggNOG annotations.
annotated = collections.Counter()
with_ko = collections.Counter()
kos = collections.defaultdict(collections.Counter)
cog = collections.defaultdict(collections.Counter)
cazy = collections.defaultdict(collections.Counter)
pfam_genes = collections.Counter()
with open(f"{fgw}/eggnog/eggnog.annotations.tsv") as h:
    header = None
    for line in h:
        if line.startswith("##"):
            continue
        row = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            header = row
            continue
        r = dict(zip(header, row))
        run, bin_name, _ = r["#query"].split("__", 2)
        bid = f"{run}__{bin_name}"
        if bid not in by_id:
            if bid in called:
                continue  # annotated, but outside the analysis set
            sys.exit(f"annotation of an unknown bin: {r['#query']}")
        annotated[bid] += 1
        if r["KEGG_ko"] not in ("", "-"):
            with_ko[bid] += 1
            for ko in {k.removeprefix("ko:") for k in r["KEGG_ko"].split(",")}:
                kos[bid][ko] += 1
        for letter in r["COG_category"] if r["COG_category"] not in ("", "-") else "":
            cog[bid][letter] += 1
        if r["CAZy"] not in ("", "-"):
            for fam in set(r["CAZy"].split(",")):
                cazy[bid][fam] += 1
        if r["PFAMs"] not in ("", "-"):
            pfam_genes[bid] += 1

# GTDB-Tk.
gtdb = {}
for r in read_tsv(gtdbtk_tsv):
    gtdb[r["user_genome"]] = r
missing_gtdb = set(by_id) - set(gtdb)

# KEGG modules.
modules = [m for m in read_tsv(modules_tsv) if m["bin_id"] in by_id]  # analysis set only
module_info = {}
complete = collections.defaultdict(list)
for m in modules:
    module_info[m["module"]] = (m["module_name"], m["module_class"])
    if float(m["completeness"]) >= complete_min:
        complete[m["bin_id"]].append(m["module"])


def cazy_class(fam):
    for c in sorted(CAZY_CLASSES, key=len, reverse=True):
        if fam.startswith(c):
            return c
    return "other"


rows = []
for b in bins:
    bid = b["bin_id"]
    g = gtdb.get(bid, {})
    cls = g.get("classification", "")
    ranks = dict(zip(RANKS, [x.split("__", 1)[1] if "__" in x else "" for x in cls.split(";")])) if cls else {}
    row = dict(b)
    row.update({
        "gtdb_classification": cls,
        **{f"gtdb_{k}": ranks.get(k, "") for k in RANKS},
        "gtdb_classification_method": g.get("classification_method", ""),
        "gtdb_closest_reference": g.get("closest_genome_reference", g.get("fastani_reference", "")),
        "gtdb_closest_ani": g.get("closest_genome_ani", g.get("fastani_ani", "")),
        "gtdb_closest_af": g.get("closest_genome_af", g.get("fastani_af", "")),
        "gtdb_red_value": g.get("red_value", ""),
        "gtdb_note": g.get("note", ""),
        "gtdb_warnings": g.get("warnings", ""),
        "translation_table": table[bid],
        "genes": genes[bid],
        "genes_eggnog": annotated[bid],
        "genes_eggnog_pct": f"{100 * annotated[bid] / genes[bid]:.1f}",
        "genes_ko": with_ko[bid],
        "genes_ko_pct": f"{100 * with_ko[bid] / genes[bid]:.1f}",
        "distinct_kos": len(kos[bid]),
        "genes_pfam": pfam_genes[bid],
        "cazy_genes": sum(cazy[bid].values()),
        **{f"cazy_{c}": sum(n for f, n in cazy[bid].items() if cazy_class(f) == c) for c in CAZY_CLASSES},
        "cazy_families": len(cazy[bid]),
        "kegg_modules_complete": len(complete[bid]),
        "kegg_modules_complete_list": ",".join(sorted(complete[bid])),
        **{f"cog_{k}": cog[bid][k] for k in COG},
    })
    rows.append(row)

bin_cols = list(bins[0].keys())
bin_cols = ["bin_id", "host_group"] + [c for c in bin_cols if c not in ("bin_id", "host_group", "contigs_md5", "bam_md5")]
fcols = (["gtdb_classification"] + [f"gtdb_{k}" for k in RANKS]
         + ["gtdb_classification_method", "gtdb_closest_reference", "gtdb_closest_ani", "gtdb_closest_af",
            "gtdb_red_value", "gtdb_note", "gtdb_warnings", "translation_table", "genes", "genes_eggnog",
            "genes_eggnog_pct", "genes_ko", "genes_ko_pct", "distinct_kos", "genes_pfam", "cazy_genes"]
         + [f"cazy_{c}" for c in CAZY_CLASSES] + ["cazy_families", "kegg_modules_complete",
                                                   "kegg_modules_complete_list"] + [f"cog_{k}" for k in COG])
write_tsv(out_bins, bin_cols + fcols, rows)

meta = ["bin_id", "host_group", "quality", "gtdb_genus", "gtdb_species"]
row_by = {r["bin_id"]: r for r in rows}


def lead(bid):
    return {k: row_by[bid][k] for k in meta}


write_tsv(out_kos, meta + ["ko", "genes"],
          [{**lead(b), "ko": k, "genes": n} for b in sorted(kos) for k, n in sorted(kos[b].items())])
write_tsv(out_cog, meta + ["cog_category", "description", "genes"],
          [{**lead(b), "cog_category": k, "description": COG.get(k, ""), "genes": n}
           for b in sorted(cog) for k, n in sorted(cog[b].items())])
write_tsv(out_cazy, meta + ["cazy_family", "cazy_class", "genes"],
          [{**lead(b), "cazy_family": f, "cazy_class": cazy_class(f), "genes": n}
           for b in sorted(cazy) for f, n in sorted(cazy[b].items())])
write_tsv(out_modules, meta + ["module", "module_name", "module_class", "completeness", "complete", "matching_ko",
                               "missing_ko"],
          [{**lead(m["bin_id"]), **m, "complete": int(float(m["completeness"]) >= complete_min)} for m in modules])

# Matrix: bins x modules, completeness (0 when the tool wrote no row: no matching KO).
mods = sorted(module_info)
comp = {(m["bin_id"], m["module"]): m["completeness"] for m in modules}
with open(out_matrix, "w") as h:
    h.write("\t".join(meta + mods) + "\n")
    for r in rows:
        h.write("\t".join([r[k] for k in meta] + [comp.get((r["bin_id"], m), "0") for m in mods]) + "\n")

# Per host group: bins of the chosen qualities; share of bins with the module complete and median completeness.
groups = sorted({r["host_group"] for r in rows})
sel = {g: [r["bin_id"] for r in rows if r["host_group"] == g and r["quality"] in group_qualities] for g in groups}
sel["all"] = [b for g in groups for b in sel[g]]
gcols = ["module", "module_name", "module_class"]
for g in groups + ["all"]:
    gcols += [f"{g}_bins", f"{g}_bins_complete", f"{g}_pct_complete", f"{g}_median_completeness"]
grows = []
for m in mods:
    row = {"module": m, "module_name": module_info[m][0], "module_class": module_info[m][1]}
    for g in groups + ["all"]:
        vals = [float(comp.get((b, m), 0)) for b in sel[g]]
        n_complete = sum(v >= complete_min for v in vals)
        row.update({f"{g}_bins": len(vals), f"{g}_bins_complete": n_complete,
                    f"{g}_pct_complete": f"{100 * n_complete / len(vals):.1f}" if vals else "",
                    f"{g}_median_completeness": f"{statistics.median(vals):.1f}" if vals else ""})
    grows.append(row)
write_tsv(out_groups, gcols, grows)

print(f"{len(rows)} bins, {sum(genes.values())} genes, {sum(annotated.values())} eggNOG-annotated, "
      f"{sum(with_ko.values())} with KO; {len(mods)} modules; GTDB-Tk missing for {len(missing_gtdb)} bins",
      file=sys.stderr)
for b in sorted(missing_gtdb):
    print(f"no GTDB-Tk row: {b}", file=sys.stderr)

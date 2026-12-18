"""Plant-interaction profile per genome (rule `plant_interaction_profile`).

usage: plant_interaction_profile.py erwiniaceae-proteins @<settings json> <databases yaml> <cache dir> <out faa> <out tsv> <threads>
       plant_interaction_profile.py reference-proteins  @<settings json> <erw faa> <erw tsv> <out faa> <out tsv>
       plant_interaction_profile.py tables              @<settings json> <reference annotations> <reference tsv> <out dir>

Distinct plant-interaction gene FAMILIES present per genome, in three groups (colonisation and surface life,
plant-polymer degradation, and the plant growth-promotion functions rule `plant_association` already counts).
The family list, its KEGG orthologues / CAZy families and the reason for each are the `families` block of
`plant_interaction_profile:` in config/config.yaml; nothing here invents an identifier.

The PLaBAse PGPT ontology page could not be opened from the session that wrote this stage (2026-11-24), so every
family is defined directly from KEGG and CAZy and the definitions table says so on every row. PLaBAse is not
cited for the list.

A family is present when at least one protein of the genome carries one of its identifiers: `ko` matches the
gene's KEGG KOs, `cazy_family` its eggNOG CAZy families (a family matches its subfamilies, GH30_3 for GH30),
`mixed` either. Genes are reported beside the family counts but the headline number is families, so one
multi-copy family cannot stand in for breadth.

Genomes:
  bins        the 509 bacterial analysis bins of the 60 animals, from the existing `funcgen` eggNOG annotations
  erwiniaceae the 11 pinned plant-associated references - the CEILING - pyrodigal single-genome proteins
  escherichia the 62 references of the Escherichia pathotype panel - the FLOOR - proteins reused from that stage

Bins are incomplete draft genomes and both panels are isolate assemblies, so `families_total` is biased against
the bins; `families_total_adjusted` = families_total / (CheckM2 completeness / 100) is reported beside it and
the two are never pooled. A bin is flagged when it reaches the reference statistic named by
`flag_reference_statistic` over the Erwiniaceae panel, on either the raw or the adjusted total, and the table
says which.
"""
import collections
import csv
import gzip
import hashlib
import json
import os
import statistics
import sys

HOST_ORDER = ("Mallard", "Nathusius bat", "Black bird", "Wood pigeon")
GROUP_ORDER = ("mallard", "nathusius_bat", "blackbird", "wood_pigeon")
HOST_OF_GROUP = dict(zip(GROUP_ORDER, HOST_ORDER))
FAMILY_GROUPS = ("colonisation", "polymer", "growth_promotion")
GROUP_LABEL = {
    "colonisation": "colonisation and surface life",
    "polymer": "plant-polymer degradation",
    "growth_promotion": "plant growth promotion (as in plant_association)",
}
SOURCE_NOTE = ("KEGG orthologue / CAZy family, chosen directly from KEGG and CAZy. The PLaBAse PGPT ontology "
               "page could not be opened from this session (2026-11-24), so no PLaBAse list is used and PLaBAse "
               "is not cited for it.")

COLUMNS = [
    ("plant_interaction_families.tsv", "group / group_label", "colonisation = colonisation and surface life, polymer = plant-polymer degradation, growth_promotion = the functions rule plant_association already counts."),
    ("plant_interaction_families.tsv", "family_id / family", "The gene family and its short name; one row is one family and one unit of every families_* count."),
    ("plant_interaction_families.tsv", "evidence / identifiers", "ko = the gene's KEGG KOs, cazy_family = its eggNOG CAZy families (a family matches its subfamilies), mixed = either."),
    ("plant_interaction_families.tsv", "source", "Where the identifiers come from. The same sentence on every row: KEGG and CAZy directly, because the PLaBAse ontology page could not be opened."),
    ("plant_interaction_families.tsv", "reason", "Why the family and these identifiers were chosen, and what was deliberately left out."),
    ("plant_interaction_families.tsv", "genes_bins / genes_erwiniaceae / genes_escherichia", "Genes carrying the family in the 509 bins, the 11 Erwiniaceae references and the 62 Escherichia references."),
    ("plant_interaction_families.tsv", "genomes_* / pct_*", "Genomes of each set with at least one gene of the family, and the percentage."),
    ("plant_interaction_families.tsv", "identifiers_never_annotated", "Identifiers carried by no protein of any genome here: they cannot contribute to any count."),
    ("plant_interaction_families.tsv", "eggnog_names", "Up to five eggNOG preferred names actually seen on genes of the family, the check that the KOs mean what the row says."),
    ("plant_interaction_bins.tsv", "bin_id / run_accession / host / host_group", "The bin and the animal it came from (bin_function_table.tsv)."),
    ("plant_interaction_bins.tsv", "gtdb_genus / gtdb_species / quality", "GTDB call and CheckM2 quality tier of the bin."),
    ("plant_interaction_bins.tsv", "checkm2_completeness / checkm2_contamination / size_bp", "CheckM2 values and bin size; completeness drives families_total_adjusted."),
    ("plant_interaction_bins.tsv", "colonisation_families / polymer_families / growth_promotion_families", "Distinct families of each group present in the bin."),
    ("plant_interaction_bins.tsv", "families_total", "Distinct families present over all three groups (the headline number)."),
    ("plant_interaction_bins.tsv", "families_total_adjusted", "families_total / (checkm2_completeness / 100), the only form comparable with the complete reference genomes. Never pooled with families_total."),
    ("plant_interaction_bins.tsv", "genes_total", "Genes matching any family; a gene counts once per family it matches."),
    ("plant_interaction_bins.tsv", "reaches_reference_raw / reaches_reference_adjusted", "yes = the bin reaches the Erwiniaceae reference statistic (see plant_interaction_reference_summary.tsv) on that total."),
    ("plant_interaction_bins.tsv", "fam_<family_id>", "Genes of that family in the bin; 0 = family absent."),
    ("plant_interaction_references.tsv", "genome_id / panel / organism", "The reference and its panel: erwiniaceae = plant-associated ceiling, escherichia = enteric floor."),
    ("plant_interaction_references.tsv", "panel_group / pathotype", "Escherichia panel group and published pathotype; `na` for the Erwiniaceae rows."),
    ("plant_interaction_references.tsv", "contigs / bp / proteins", "Assembly size and the protein count annotated here."),
    ("plant_interaction_references.tsv", "(the family and count columns)", "As in plant_interaction_bins.tsv. These genomes are complete isolates, so no completeness adjustment applies."),
    ("plant_interaction_reference_summary.tsv", "panel / statistic", "min, median and max of each count over the panel; the `min` row of the erwiniaceae panel is the flag threshold."),
    ("plant_interaction_by_animal.tsv", "run_accession / host / bins", "The animal and how many of its bins are in the 509."),
    ("plant_interaction_by_animal.tsv", "median_* / max_*", "Median and maximum over that animal's bins of each group count and of both totals. Animals are the unit of the by-host medians."),
    ("plant_interaction_by_animal.tsv", "bins_reaching_reference_*", "Bins of the animal that reach the Erwiniaceae threshold, raw and adjusted."),
    ("plant_interaction_by_host.tsv", "host / animals / bins", "The host group, its animals and their bins."),
    ("plant_interaction_by_host.tsv", "median_of_animal_medians_* / range", "Median over the animals of each animal's median (the animal is the unit), with the min-max of the animal medians."),
    ("plant_interaction_by_host.tsv", "median_over_bins_*", "The same measure with the bin as the unit, for reference; the two are not interchangeable."),
    ("plant_interaction_flagged_bins.tsv", "(bins reaching the reference level)", "The rows of plant_interaction_bins.tsv with reaches_reference_raw or reaches_reference_adjusted = yes, highest total first, with the reference values beside them."),
    ("plant_interaction_reference_proteins.tsv", "genome_id / panel / source / proteins", "Where each reference proteome came from: pyrodigal single-genome calls made here (Erwiniaceae) or the escherichia_pathotype proteins reused unchanged."),
    ("plant_interaction_reference_proteins.tsv", "sha256_source", "sha256 of the cached source file, verified against config/databases.yaml where that file pins one."),
]


def die(msg):
    sys.exit(f"plant_interaction_profile: {msg}")


def rd(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def settings(arg):
    if not arg.startswith("@"):
        die("settings must be given as @<json file>")
    return json.load(open(arg[1:]))


def split_ids(field):
    return [x.removeprefix("ko:") for x in field.replace(";", ",").split(",") if x and x != "-"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


class Matcher:
    """Which identifiers of each family a gene carries."""

    def __init__(self, families):
        self.families = families
        self.exact = collections.defaultdict(set)
        self.cazy = collections.defaultdict(set)
        for f in families:
            if f["group"] not in FAMILY_GROUPS:
                die(f"{f['family_id']}: group {f['group']} outside {FAMILY_GROUPS}")
            if not f["identifiers"]:
                die(f"{f['family_id']}: no identifiers")
            for i in f["identifiers"]:
                if i.startswith("K") and i[1:].isdigit():
                    self.exact[i].add(f["family_id"])
                else:
                    self.cazy[i].add(f["family_id"])

    def __call__(self, kos, cazys):
        out = collections.defaultdict(set)
        for k in kos:
            for fid in self.exact.get(k, ()):
                out[fid].add(k)
        for c in cazys:
            fam = c if c in self.cazy else c.split("_")[0]
            for fid in self.cazy.get(fam, ()):
                out[fid].add(fam)
        return out


# --------------------------------------------------------------------------- reference proteins
def _read_fasta(path):
    name, seq = None, []
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with op as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def cmd_erwiniaceae_proteins(argv):
    """The rule reads config/databases.yaml and passes the 11 entries in the settings, so this step needs only
    pyrodigal and the standard library (envs/pyrodigal.yaml carries no PyYAML)."""
    import pyrodigal

    if len(argv) != 4:
        die("erwiniaceae-proteins needs @<settings> <cache dir> <out faa> <out tsv>")
    S = settings(argv[0])
    refs = S["erwiniaceae_entries"]
    cache, out_faa, out_tsv = argv[1].rstrip("/"), argv[2], argv[3]
    names = S["erwiniaceae_references"]
    if len(names) != S["expected_erwiniaceae"]:
        die(f"{len(names)} Erwiniaceae references listed, expected {S['expected_erwiniaceae']}")
    rows = []
    with open(out_faa, "w") as faa:
        for name in names:
            if name not in refs:
                die(f"{name} is not an erwiniaceae_references entry of the databases file")
            entry = refs[name]
            path = f"{cache}/{name}.genomic.gz"
            if not os.path.exists(path):
                die(f"{path} missing; the pinned genomic FASTA has to be in the cache")
            digest = sha256(path)
            pinned = entry.get("genomic_sha256") or ""
            if pinned and digest != pinned:
                die(f"{name}: sha256 {digest} does not match the pinned {pinned}")
            seqs = [(c, s) for c, s in _read_fasta(path)]
            if not seqs:
                die(f"{name}: no sequence in {path}")
            finder = pyrodigal.GeneFinder(meta=False)
            finder.train(*[s for _, s in seqs])
            n = 0
            for contig, seq in seqs:
                for gene in finder.find_genes(seq):
                    n += 1
                    faa.write(f">{name}|{n} {contig} {gene.begin}..{gene.end}\n{gene.translate()}\n")
            rows.append([name, "erwiniaceae", entry.get("organism", name), entry.get("accession", ""),
                         len(seqs), sum(len(s) for _, s in seqs), n,
                         "pyrodigal single-genome calls made by this rule", digest,
                         "verified" if pinned else "no sha256 pinned for this file"])
    write(out_tsv, ["genome_id", "panel", "organism", "accession", "contigs", "bp", "proteins", "source",
                    "sha256_source", "sha256_check"], rows)


def cmd_reference_proteins(argv):
    """One FASTA and one table for both panels: the Erwiniaceae calls made here plus the Escherichia panel
    proteins of rule escherichia_pathotype_proteins, reused unchanged."""
    if len(argv) != 5:
        die("reference-proteins needs @<settings> <erw faa> <erw tsv> <out faa> <out tsv>")
    S = settings(argv[0])
    erw_faa, erw_tsv, out_faa, out_tsv = argv[1], argv[2], argv[3], argv[4]
    panel = {r["refseq_accession"]: r for r in rd(S["escherichia_references"])}
    if len(panel) != S["expected_escherichia"]:
        die(f"{len(panel)} Escherichia references in {S['escherichia_references']}, "
            f"expected {S['expected_escherichia']}")
    rows = list(rd(erw_tsv))
    out = [[r["genome_id"], r["panel"], r["organism"], r["accession"], r["contigs"], r["bp"], r["proteins"],
            r["source"], r["sha256_source"], r["sha256_check"], "na", "na"] for r in rows]
    with open(out_faa, "w") as faa:
        with open(erw_faa) as fh:
            for line in fh:
                faa.write(line)
        seen = set()
        for r in rd(S["escherichia_proteins"]):
            if r["kind"] != "reference":
                continue
            gid = r["genome_id"]
            if gid not in panel:
                die(f"{gid} has proteins but is not in {S['escherichia_references']}")
            seen.add(gid)
            # The table's `faa` path is relative to the checkout that wrote it, so the proteins are read from
            # the configured directory and the file name is checked against the table.
            faa_path = f"{S['escherichia_protein_dir'].rstrip('/')}/{os.path.basename(r['faa'])}"
            if os.path.basename(r["faa"]) != f"{gid}.faa":
                die(f"{gid}: proteins file {r['faa']} is not named {gid}.faa")
            n = 0
            for name, seq in _read_fasta(faa_path):
                if not name.startswith(f"{gid}|"):
                    die(f"{faa_path}: protein {name} does not start with {gid}|")
                n += 1
                faa.write(f">{name}\n{seq}\n")
            if n != int(r["proteins"]):
                die(f"{gid}: {n} proteins in {faa_path}, table says {r['proteins']}")
            p = panel[gid]
            out.append([gid, "escherichia", f"{p['species']} {p['strain']}".strip(), gid, r["contigs"], r["bp"],
                        n, "escherichia_pathotype proteins (pyrodigal single-genome mode), reused unchanged",
                        "na", "not re-verified here; pinned by rule escherichia_pathotype_refs",
                        p["panel_group"], p["pathotype"]])
        if seen != set(panel):
            die(f"proteins for {len(seen)} of the {len(panel)} Escherichia references")
    write(out_tsv, ["genome_id", "panel", "organism", "accession", "contigs", "bp", "proteins", "source",
                    "sha256_source", "sha256_check", "panel_group", "pathotype"], out)


# --------------------------------------------------------------------------- tables
def counts(fams, per_genome, gid):
    """(per-group family counts, total families, total genes) of one genome."""
    got = per_genome.get(gid, {})
    by_group = {g: sum(1 for f in fams if f["group"] == g and got.get(f["family_id"], 0)) for g in FAMILY_GROUPS}
    return by_group, sum(by_group.values()), sum(got.values())


def median(values):
    return statistics.median(values) if values else 0.0


def fmt(x):
    return f"{x:.2f}" if isinstance(x, float) else str(x)


def cmd_tables(argv):
    if len(argv) != 4:
        die("tables needs @<settings> <reference annotations> <reference tsv> <out dir>")
    S = settings(argv[0])
    ref_ann, ref_tsv, out = argv[1], argv[2], argv[3].rstrip("/")
    fams = S["families"]
    if len({f["family_id"] for f in fams}) != len(fams):
        die("duplicate family_id")
    match = Matcher(fams)
    fam_ids = [f["family_id"] for f in fams]

    # --- bins
    bins = {}
    for r in rd(S["bin_table"]):
        if r.get("bin_id"):
            bins[r["bin_id"]] = r
    if len(bins) != S["expected_bins"]:
        die(f"{len(bins)} bins in {S['bin_table']}, expected {S['expected_bins']}")

    per_genome = collections.defaultdict(collections.Counter)
    id_genes = collections.Counter()
    fam_names = collections.defaultdict(collections.Counter)
    seen_bins = set()
    with open(S["bin_annotations"]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            bid = "__".join(f[0].split("__")[:2])
            if bid not in bins:
                continue
            seen_bins.add(bid)
            for fid, ids in match(split_ids(f[11]), split_ids(f[18])).items():
                per_genome[bid][fid] += 1
                fam_names[fid][f[8] or "-"] += 1
                for i in ids:
                    id_genes[i] += 1
    if len(seen_bins) != len(bins):
        die(f"eggNOG annotations cover {len(seen_bins)} of the {len(bins)} bins")

    # --- references
    refs = {r["genome_id"]: r for r in rd(ref_tsv)}
    n_erw = sum(1 for r in refs.values() if r["panel"] == "erwiniaceae")
    n_esc = sum(1 for r in refs.values() if r["panel"] == "escherichia")
    if n_erw != S["expected_erwiniaceae"] or n_esc != S["expected_escherichia"]:
        die(f"{n_erw} Erwiniaceae and {n_esc} Escherichia references, "
            f"expected {S['expected_erwiniaceae']} and {S['expected_escherichia']}")
    seen_refs = set()
    with open(ref_ann) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            gid = f[0].split("|")[0]
            if gid not in refs:
                die(f"reference annotation query {f[0]} is not one of the panel genomes")
            seen_refs.add(gid)
            for fid, ids in match(split_ids(f[11]), split_ids(f[18])).items():
                per_genome[gid][fid] += 1
                fam_names[fid][f[8] or "-"] += 1
                for i in ids:
                    id_genes[i] += 1
    missing = set(refs) - seen_refs
    if missing:
        die(f"{len(missing)} reference genomes have no annotated protein at all: {sorted(missing)[:5]}")

    # --- reference panel statistics and the flag threshold
    panel_stats = {}
    for panel in ("erwiniaceae", "escherichia"):
        ids = [g for g, r in refs.items() if r["panel"] == panel]
        vals = {g: counts(fams, per_genome, g) for g in ids}
        panel_stats[panel] = {
            "min": {**{g: min(v[0][g] for v in vals.values()) for g in FAMILY_GROUPS},
                    "total": min(v[1] for v in vals.values()), "genes": min(v[2] for v in vals.values())},
            "median": {**{g: median([v[0][g] for v in vals.values()]) for g in FAMILY_GROUPS},
                       "total": median([v[1] for v in vals.values()]),
                       "genes": median([v[2] for v in vals.values()])},
            "max": {**{g: max(v[0][g] for v in vals.values()) for g in FAMILY_GROUPS},
                    "total": max(v[1] for v in vals.values()), "genes": max(v[2] for v in vals.values())},
        }
    stat = S["flag_reference_statistic"]
    if stat not in ("min", "median", "max"):
        die(f"flag_reference_statistic {stat} is not min, median or max")
    threshold = panel_stats["erwiniaceae"][stat]["total"]

    write(f"{out}/plant_interaction_reference_summary.tsv",
          ["panel", "panel_role", "genomes", "statistic", *[f"{g}_families" for g in FAMILY_GROUPS],
           "families_total", "genes_total"],
          [[panel, "ceiling (plant-associated)" if panel == "erwiniaceae" else "floor (enteric)",
            sum(1 for r in refs.values() if r["panel"] == panel), name,
            *[fmt(panel_stats[panel][name][g]) for g in FAMILY_GROUPS],
            fmt(panel_stats[panel][name]["total"]), fmt(panel_stats[panel][name]["genes"])]
           for panel in ("erwiniaceae", "escherichia") for name in ("min", "median", "max")])

    # --- per reference
    ref_rows = []
    for gid in sorted(refs, key=lambda g: (refs[g]["panel"] != "erwiniaceae", g)):
        r = refs[gid]
        by_group, total, genes = counts(fams, per_genome, gid)
        ref_rows.append([gid, r["panel"], "ceiling" if r["panel"] == "erwiniaceae" else "floor", r["organism"],
                         r["panel_group"], r["pathotype"], r["contigs"], r["bp"], r["proteins"],
                         *[by_group[g] for g in FAMILY_GROUPS], total, genes,
                         *[per_genome[gid].get(f, 0) for f in fam_ids]])
    write(f"{out}/plant_interaction_references.tsv",
          ["genome_id", "panel", "panel_role", "organism", "panel_group", "pathotype", "contigs", "bp",
           "proteins", *[f"{g}_families" for g in FAMILY_GROUPS], "families_total", "genes_total",
           *[f"fam_{f}" for f in fam_ids]], ref_rows)

    # --- per bin
    bin_order = sorted(bins, key=lambda b: (GROUP_ORDER.index(bins[b]["host_group"]), b))
    bin_vals = {}
    bin_rows = []
    for b in bin_order:
        r = bins[b]
        by_group, total, genes = counts(fams, per_genome, b)
        comp = float(r["checkm2_completeness"])
        adj = total / (comp / 100) if comp > 0 else 0.0
        raw_ok = total >= threshold
        adj_ok = adj >= threshold
        bin_vals[b] = (by_group, total, adj, genes, raw_ok, adj_ok)
        bin_rows.append([b, r["run_accession"], r["host"], r["host_group"], r["gtdb_genus"] or "NA",
                         r["gtdb_species"] or "NA", r["quality"], f"{comp:.2f}",
                         f"{float(r['checkm2_contamination']):.2f}", r["size_bp"],
                         *[by_group[g] for g in FAMILY_GROUPS], total, f"{adj:.1f}", genes,
                         "yes" if raw_ok else "no", "yes" if adj_ok else "no",
                         *[per_genome[b].get(f, 0) for f in fam_ids]])
    bin_header = ["bin_id", "run_accession", "host", "host_group", "gtdb_genus", "gtdb_species", "quality",
                  "checkm2_completeness", "checkm2_contamination", "size_bp",
                  *[f"{g}_families" for g in FAMILY_GROUPS], "families_total", "families_total_adjusted",
                  "genes_total", "reaches_reference_raw", "reaches_reference_adjusted",
                  *[f"fam_{f}" for f in fam_ids]]
    write(f"{out}/plant_interaction_bins.tsv", bin_header, bin_rows)

    # --- flagged bins
    flagged = [row for b, row in zip(bin_order, bin_rows) if bin_vals[b][4] or bin_vals[b][5]]
    flagged.sort(key=lambda row: (-int(row[bin_header.index("families_total")]), row[0]))
    write(f"{out}/plant_interaction_flagged_bins.tsv",
          [*bin_header[:bin_header.index("fam_" + fam_ids[0])], "erwiniaceae_threshold", "threshold_statistic",
           "erwiniaceae_median_total", "escherichia_median_total"],
          [[*row[:bin_header.index("fam_" + fam_ids[0])], threshold, stat,
            fmt(panel_stats["erwiniaceae"]["median"]["total"]),
            fmt(panel_stats["escherichia"]["median"]["total"])] for row in flagged])

    # --- animals
    animals = {r["run_accession"]: r for r in rd(S["samples"]) if r["group"] == "sample"}
    for h, n in S["expected_animals"].items():
        got = sum(1 for a in animals.values() if a["host"] == h)
        if got != n:
            die(f"{h}: {got} animals in {S['samples']}, expected {n}")
    bins_of = collections.defaultdict(list)
    for b in bin_order:
        run = bins[b]["run_accession"]
        if run not in animals:
            die(f"bin {b} has run {run}, which is not an S1 animal")
        bins_of[run].append(b)

    measures = [*[(f"{g}_families", lambda v, g=g: v[0][g]) for g in FAMILY_GROUPS],
                ("families_total", lambda v: v[1]), ("families_total_adjusted", lambda v: v[2]),
                ("genes_total", lambda v: v[3])]
    animal_rows, animal_median = [], {}
    for run in sorted(animals, key=lambda r: (HOST_ORDER.index(animals[r]["host"]), r)):
        vals = [bin_vals[b] for b in bins_of.get(run, [])]
        meds = {name: median([fn(v) for v in vals]) for name, fn in measures}
        animal_median[run] = meds
        animal_rows.append([run, animals[run]["host"], len(vals),
                            *[fmt(meds[name]) for name, _ in measures],
                            *[fmt(max([fn(v) for v in vals], default=0)) for _, fn in measures],
                            sum(1 for v in vals if v[4]), sum(1 for v in vals if v[5])])
    write(f"{out}/plant_interaction_by_animal.tsv",
          ["run_accession", "host", "bins", *[f"median_{n}" for n, _ in measures],
           *[f"max_{n}" for n, _ in measures], "bins_reaching_reference_raw",
           "bins_reaching_reference_adjusted"], animal_rows)

    host_rows = []
    for host in HOST_ORDER:
        runs = [r for r in animals if animals[r]["host"] == host]
        bs = [b for r in runs for b in bins_of.get(r, [])]
        row = [host, len(runs), len(bs)]
        for name, fn in measures:
            per_animal = [animal_median[r][name] for r in runs]
            row += [fmt(median(per_animal)),
                    f"{fmt(min(per_animal, default=0))}-{fmt(max(per_animal, default=0))}",
                    fmt(median([fn(bin_vals[b]) for b in bs]))]
        row += [sum(1 for b in bs if bin_vals[b][4]), sum(1 for b in bs if bin_vals[b][5])]
        host_rows.append(row)
    write(f"{out}/plant_interaction_by_host.tsv",
          ["host", "animals", "bins",
           *[c for n, _ in measures for c in (f"median_of_animal_medians_{n}", f"animal_median_range_{n}",
                                              f"median_over_bins_{n}")],
           "bins_reaching_reference_raw", "bins_reaching_reference_adjusted"], host_rows)

    # --- definitions
    erw_ids = [g for g, r in refs.items() if r["panel"] == "erwiniaceae"]
    esc_ids = [g for g, r in refs.items() if r["panel"] == "escherichia"]
    def_rows = []
    for f in fams:
        fid = f["family_id"]
        never = [i for i in f["identifiers"] if not id_genes[i]]
        names = [f"{n} ({c})" for n, c in fam_names[fid].most_common(6) if n != "-"][:5]
        sets = (("bins", bin_order), ("erwiniaceae", erw_ids), ("escherichia", esc_ids))
        cells = []
        for _, ids in sets:
            genes = sum(per_genome[g].get(fid, 0) for g in ids)
            carriers = sum(1 for g in ids if per_genome[g].get(fid, 0))
            cells += [genes, carriers, f"{100 * carriers / len(ids):.1f}" if ids else "NA"]
        def_rows.append([f["group"], GROUP_LABEL[f["group"]], fid, f["name"], f["evidence"],
                         "; ".join(f["identifiers"]), len(f["identifiers"]), SOURCE_NOTE,
                         " ".join(f["reason"].split()), *cells,
                         "; ".join(never) or "none", "; ".join(names) or "no named gene"])
    write(f"{out}/plant_interaction_families.tsv",
          ["group", "group_label", "family_id", "family", "evidence", "identifiers", "n_identifiers", "source",
           "reason", *[c for s in ("bins", "erwiniaceae", "escherichia")
                       for c in (f"genes_{s}", f"genomes_{s}", f"pct_{s}")],
           "identifiers_never_annotated", "eggnog_names"], def_rows)

    write(f"{out}/plant_interaction_columns.tsv", ["file", "column", "meaning"], COLUMNS)

    summary = {
        "families": len(fams),
        "families_by_group": {g: sum(1 for f in fams if f["group"] == g) for g in FAMILY_GROUPS},
        "bins": len(bins),
        "erwiniaceae_references": len(erw_ids),
        "escherichia_references": len(esc_ids),
        "flag_threshold_families_total": threshold,
        "flag_reference_statistic": stat,
        "erwiniaceae_median_total": panel_stats["erwiniaceae"]["median"]["total"],
        "escherichia_median_total": panel_stats["escherichia"]["median"]["total"],
        "bins_reaching_reference_raw": sum(1 for b in bin_order if bin_vals[b][4]),
        "bins_reaching_reference_adjusted": sum(1 for b in bin_order if bin_vals[b][5]),
        "plabase_ontology": "not reachable 2026-11-24; list defined from KEGG and CAZy directly",
    }
    with open(f"{out}/plant_interaction_profile.json", "w") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps(summary, indent=2, sort_keys=True))


def main():
    argv = sys.argv[1:]
    if not argv:
        sys.exit(__doc__)
    cmd, rest = argv[0], argv[1:]
    if cmd == "erwiniaceae-proteins":
        cmd_erwiniaceae_proteins(rest)
    elif cmd == "reference-proteins":
        cmd_reference_proteins(rest)
    elif cmd == "tables":
        cmd_tables(rest)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()

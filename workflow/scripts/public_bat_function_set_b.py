"""eggNOG / CAZyme function annotation of the public bat samples on SET B, with the S5e marker-family counts and
the plant-association KEGG and CAZy functions per megabase (target `public_bat_function_set_b`).

usage:
  public_bat_function_set_b.py genes  SETTINGS SAMPLE long|short OUT_FAA THREADS
  public_bat_function_set_b.py select SETTINGS OUT_DIR
  public_bat_function_set_b.py genetable SETTINGS TIER SELECTED EMAPPER_ANNOTATIONS OUT_GENES
  public_bat_function_set_b.py tables SETTINGS TIER GENES DENOM OUT_DIR

The 60-animal counterpart is the version-B side of function_b_clean_density (06ec7e0): S5e marker-family counts
and plant-association functions per animal on set B, every per-megabase denominator taken on the same contig set
as the count beside it. This script writes the same tables, with the same column names, for the public bats.

Set B (`contig_rules.contig_set`): the contigs Kraken2 labels Bacteria or leaves unclassified; eukaryotic, archaeal
and viral contigs are dropped. The public bats have no extraction blanks of their own, so set B is used unfiltered:
the `_B_clean_density` columns are kept for stacking and are `NA`. Kraken2 domains are read exactly as the plant
marker runs read them (the public_bats Kraken2 runs without `--use-names`, so the domain comes off each sample's own
report tree, plant_association_markers.public_domains).

Tiers (`contig_rules.length_tiers`, applied as ContigRules.length_tier does): `primary` >= 1,500 bp, the main result; `short` 500-1,499 bp, partial genes,
written to its own tables and never pooled with the primary tier.

Proteins: pyrodigal meta mode as the plant marker runs called them, reused where they are kept and never recalled:
  primary  results/plant_pathogen_markers_public/genes/<s>.faa for that run's samples, else
           results/plant_association_markers/work/long/<s>.faa for its `public_extra_samples`;
  short    results/plant_association_markers/work/short/<s>.faa;
  and, for the samples neither run covered (`new_gene_samples`), this rule calls both classes itself with the same
  function (plant_association_markers.public_genes) into its own folder. Every protein's contig is checked to be a
  set B contig of the tier it is used for.

Annotation: eggNOG-mapper 2.1.13, DIAMOND mode, eggNOG 5.0.2, with the data directory, sensitivity, block size and
index chunks of contig_function_annotation (config funcgen); one job per tier. KOs and CAZy families are parsed by
contig_function_annotation.split_field; families are matched by function_b_clean_density.family_matcher (=
contig_function_counts.matcher, a gene counts once per family, CAZy subfamilies count for their family) and plant
functions by function_b_clean_density.PlantMatcher (= plant_association.Matcher); the family and plant-function
definitions are read from results/contig_function_counts/counts_by_sample.tsv and
results/plant_association/plant_association_definitions.tsv, never restated.

Per-sample columns differing from the 60 animals: run_accession = the SRA run(s), comma-separated; sample_id = the
sample name; host = host species; host_group = `host_group` of the config; depth from the public_bats samtools
coverage (`meandepth`); depth_weighted_per_cell and cell_equivalents `NA` (no cell-equivalent estimate); bins = the
metaWRAP refined bins in the analysis qualities (CheckM2 high + medium of config binning). Appended last: cohort,
host_species, diet_group, study.
"""
import collections
import csv
import gzip
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from contig_function_annotation import cazy_class, split_field  # noqa: E402
from contig_rules_common import PRIMARY_TIER, SET_B_DOMAINS, SHORT_TIER  # noqa: E402
from function_b_clean_density import PlantMatcher, family_matcher, split_ids, split_ids_plant  # noqa: E402
from public_bat_function import analysis_bin_contigs  # noqa: E402

csv.field_size_limit(10 ** 9)
SEP = "__"
NA = "NA"
TIERS = (PRIMARY_TIER, SHORT_TIER)
VERSIONS = ("B", "B_clean_density")
EXTRA_COLS = ["cohort", "host_species", "diet_group", "study"]
DIET_GROUP = {"test": "fruit/nectar", "control": "insect"}


def die(msg):
    sys.exit(f"public_bat_function_set_b: {msg}")


def rd(path):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])
    print(f"wrote {path} ({len(rows)} rows)", file=sys.stderr)


def num(x, digits=3):
    return f"{x:.{digits}f}"


class SetB:
    """contig_rules set B and length tiers, as ContigRules.in_set_b / length_tier / set_label apply them."""

    def __init__(self, cfg):
        if tuple(cfg["domains"]) != SET_B_DOMAINS:
            die(f"set B must be {SET_B_DOMAINS}, got {cfg['domains']}")
        self.tiers, self.label = cfg["length_tiers"], cfg["set_label"]

    @staticmethod
    def in_set_b(domain):
        return domain in SET_B_DOMAINS

    def length_tier(self, contig_bp):
        for tier_id in (PRIMARY_TIER, SHORT_TIER):
            t = self.tiers[tier_id]
            if contig_bp >= t["min_bp"] and (t["max_bp"] is None or contig_bp <= t["max_bp"]):
                return tier_id
        return None

    def set_label(self):
        return self.label


def pam_module(cfg):
    spec = importlib.util.spec_from_file_location("plant_association_markers",
                                                  f"{cfg['script_dir']}/plant_association_markers.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def pam_cfg(cfg):
    """The settings plant_association_markers.public_genes / public_domains read, with the same values."""
    return {"public_dir": cfg["public_dir"], "script_dir": cfg["script_dir"],
            "short_contig_bp": cfg["short_contig_bp"], "domains": cfg["domains"]}


def protein_source(cfg, sample, tier):
    """The FASTA a sample's proteins of one tier are read from, and the run that called them."""
    if tier == PRIMARY_TIER:
        if sample in cfg["ppm_samples"]:
            return f"{cfg['ppm_genes_dir']}/{sample}.faa", "plant_pathogen_markers_public"
        if sample in cfg["pam_extra_samples"]:
            return f"{cfg['pam_work']}/long/{sample}.faa", "plant_association_markers"
    elif sample in cfg["ppm_samples"] or sample in cfg["pam_extra_samples"]:
        return f"{cfg['pam_work']}/short/{sample}.faa", "plant_association_markers"
    if sample in cfg["new_gene_samples"]:
        which = "long" if tier == PRIMARY_TIER else "short"
        return f"{cfg['own_genes_dir']}/{which}/{sample}.faa", "public_bat_function_set_b"
    die(f"{sample}: no protein source for the {tier} tier")


# ---------------------------------------------------------------- genes


def genes(cfg, sample, which, out_faa, threads):
    if sample not in cfg["new_gene_samples"]:
        die(f"{sample} is not in new_gene_samples: its proteins already exist and are reused")
    pam_module(cfg).public_genes(pam_cfg(cfg), sample, which, out_faa, int(threads))


# ---------------------------------------------------------------- select


def select(cfg, out_dir):
    """One query FASTA and one selected-gene table per tier, and the set B denominators per sample and tier."""
    cr = SetB(cfg)
    pam = pam_module(cfg)
    pcfg = pam_cfg(cfg)
    denom = collections.Counter()      # (sample, tier, domain, 'contigs'|'bp') -> n
    sources = []
    outs = {t: (open(f"{out_dir}/{t}.faa", "w"), open(f"{out_dir}/{t}.selected.tsv", "w", newline=""))
            for t in TIERS}
    writers = {}
    for t, (_faa, sel) in outs.items():
        writers[t] = csv.writer(sel, delimiter="\t", lineterminator="\n")
        writers[t].writerow(["sample", "contig", "contig_bp", "domain", "gene", "query"])
    for s in cfg["samples"]:
        labels = pam.public_domains(pcfg, s)
        lengths = {}
        for r in rd(f"{cfg['public_dir']}/{s}/contig_labels.tsv.gz"):
            n, dom = int(r["length"]), labels[r["contig"]]
            lengths[r["contig"]] = n
            tier = cr.length_tier(n)
            if tier and cr.in_set_b(dom):
                denom[(s, tier, dom, "contigs")] += 1
                denom[(s, tier, dom, "bp")] += n
        for t in TIERS:
            path, origin = protein_source(cfg, s, t)
            faa, _sel = outs[t]
            n_genes, contigs = 0, set()
            with open(path) as fh:
                for line in fh:
                    if line.startswith(">"):
                        q = line[1:].split()[0]
                        smp, gene = q.split(SEP, 1)
                        contig = gene.rsplit("_", 1)[0]
                        if smp != s or contig not in lengths:
                            die(f"{path}: query {q} is not a contig of {s}")
                        bp, dom = lengths[contig], labels[contig]
                        if cr.length_tier(bp) != t or not cr.in_set_b(dom):
                            die(f"{path}: {contig} ({bp} bp, {dom}) is not a set B contig of the {t} tier")
                        writers[t].writerow([s, contig, bp, dom, gene, q])
                        n_genes += 1
                        contigs.add(contig)
                    faa.write(line)
            n_set_b = denom[(s, t, "bacteria", "contigs")] + denom[(s, t, "unclassified", "contigs")]
            sources.append([s, t, origin, path, n_genes, len(contigs), n_set_b])
            print(f"{s}\t{t}\t{origin}\t{n_genes} genes on {len(contigs)} of {n_set_b} set B contigs",
                  file=sys.stderr)
    for faa, sel in outs.values():
        faa.close()
        sel.close()
    rows = []
    for s in cfg["samples"]:
        for t in TIERS:
            for dom in ("bacteria", "unclassified"):
                rows.append({"sample": s, "length_tier": t, "domain": dom,
                             "contigs": denom[(s, t, dom, "contigs")], "contig_bp": denom[(s, t, dom, "bp")]})
    write_tsv(f"{out_dir}/denominators.tsv", ["sample", "length_tier", "domain", "contigs", "contig_bp"], rows)
    write_tsv(f"{out_dir}/protein_sources.tsv",
              ["sample", "length_tier", "called_by", "fasta", "genes", "contigs_with_genes", "set_b_contigs"],
              [dict(zip(["sample", "length_tier", "called_by", "fasta", "genes", "contigs_with_genes",
                         "set_b_contigs"], r)) for r in sources])


# ---------------------------------------------------------------- gene table


def genetable(cfg, tier, selected_path, ann_path, out_genes):
    """eggNOG-mapper rows joined back to the selected genes, in the columns of contig_function/contig_genes."""
    ann, header = {}, None
    with open(ann_path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#query"):
                header = line[1:].rstrip("\n").split("\t")
                continue
            r = dict(zip(header, line.rstrip("\n").split("\t")))
            ann[r["query"]] = r
    runs = {s: ",".join(cfg["runs"][s]) for s in cfg["samples"]}
    seen, n = set(), 0
    with gzip.open(out_genes, "wt", newline="") as og:
        w = csv.writer(og, delimiter="\t", lineterminator="\n")
        w.writerow(["run_accession", "sample_id", "length_tier", "contig", "contig_bp", "domain", "gene",
                    "eggnog_hit", "seed_ortholog", "max_annot_lvl", "preferred_name", "description", "kegg_ko",
                    "cazy_families", "cazy_classes"])
        for r in rd(selected_path):
            a = ann.get(r["query"])
            seen.add(r["query"])
            fams = split_field(a["CAZy"]) if a else []
            kos = split_field(a["KEGG_ko"], "ko:") if a else []
            w.writerow([runs[r["sample"]], r["sample"], tier, r["contig"], r["contig_bp"], r["domain"], r["gene"],
                        int(a is not None), a["seed_ortholog"] if a else "", a["max_annot_lvl"] if a else "",
                        a["Preferred_name"] if a else "", a["Description"] if a else "", ",".join(kos),
                        ",".join(fams), ",".join(sorted({cazy_class(f) for f in fams}))])
            n += 1
    stray = set(ann) - seen
    if stray:
        die(f"{len(stray)} annotated queries were not selected, e.g. {sorted(stray)[0]}")
    print(f"{tier}: {n} genes, {len(ann)} with an eggNOG hit", file=sys.stderr)


# ---------------------------------------------------------------- tables


def tables(cfg, tier, genes_path, denom_path, out_dir):
    cr = SetB(cfg)
    samples = cfg["samples"]
    diet = {r["sample_alias"]: r for r in rd(cfg["diet_table"])}
    missing = [s for s in samples if s not in diet]
    if missing:
        die(f"no diet-table row for {missing}")
    runs = {s: ",".join(cfg["runs"][s]) for s in samples}

    def lead(s):
        return {"run_accession": runs[s], "sample_id": s, "host": diet[s]["host_species"],
                "host_group": cfg["host_group"]}

    def extra(s):
        d = diet[s]
        return {"cohort": cfg["cohort"], "host_species": d["host_species"], "diet_group": DIET_GROUP[d["group"]],
                "study": d["project"]}

    # definitions, as function_b_clean_density reads them
    families, fam_info = [], {}
    for r in rd(cfg["family_definitions"]):
        if r["family_id"] not in fam_info:
            fam_info[r["family_id"]] = {"family": r["family"], "evidence": r["evidence"],
                                        "identifiers": r["identifiers"]}
            families.append(r["family_id"])
    if len(families) != cfg["expected_families"]:
        die(f"{len(families)} marker families, expected {cfg['expected_families']}")
    fam_tests = [(f, family_matcher(fam_info[f]["evidence"], fam_info[f]["identifiers"].split(";")),
                  fam_info[f]["evidence"]) for f in families]
    plant_funcs = [{"function_id": r["function_id"], "function": r["function"], "category": r["category"],
                    "evidence": r["evidence"],
                    "identifiers": [] if r["evidence"] == "none" else r["identifiers"].split(";")}
                   for r in rd(cfg["plant_definitions"])]
    pmatch = PlantMatcher(plant_funcs)
    plant_counted = [f["function_id"] for f in pmatch.functions]
    plant_info = {f["function_id"]: f for f in plant_funcs}

    # denominators: every set B contig of the tier, with or without a gene
    kept_bp, kept_contigs = collections.Counter(), collections.Counter()
    other_bp, other_contigs = collections.Counter(), collections.Counter()
    for r in rd(denom_path):
        if r["length_tier"] == tier:
            kept_bp[r["sample"]] += int(r["contig_bp"])
            kept_contigs[r["sample"]] += int(r["contigs"])
        else:
            other_bp[r["sample"]] += int(r["contig_bp"])
            other_contigs[r["sample"]] += int(r["contigs"])

    # one pass over the gene table
    fam_hits = collections.defaultdict(collections.Counter)
    plant_hits = collections.defaultdict(collections.Counter)
    gene_count = collections.Counter()
    for r in rd(genes_path):
        if r["length_tier"] != tier:
            die(f"gene table row of tier {r['length_tier']}, expected {tier}")
        key = (r["sample_id"], r["contig"])
        gene_count[key] += 1
        toks = {"ko": split_ids(r["kegg_ko"]), "cazy_family": split_ids(r["cazy_families"])}
        for fid, test, evidence in fam_tests:
            if test(toks[evidence]):
                fam_hits[key][fid] += 1
        for fid in pmatch(split_ids_plant(r["kegg_ko"]), split_ids_plant(r["cazy_families"])):
            plant_hits[key][fid] += 1
    if {k[0] for k in gene_count} != set(samples):
        die(f"gene table covers {len({k[0] for k in gene_count})} of the {len(samples)} samples")

    depth, binned = {}, set()
    for s in samples:
        want = {c for (x, c) in gene_count if x == s}
        for r in rd(f"{cfg['public_dir']}/{s}/coverage.tsv.gz"):
            if r["#rname"] in want:
                depth[(s, r["#rname"])] = float(r["meandepth"])
        absent = [c for c in want if (s, c) not in depth]
        if absent:
            die(f"{s}: {len(absent)} annotated contigs have no coverage row, e.g. {absent[0]}")
        bin_contigs, _n = analysis_bin_contigs(cfg, s, cfg["public_dir"])
        binned |= {(s, c) for c in bin_contigs if (s, c) in gene_count}

    zero = {"genes": 0, "depth": 0.0, "binned": 0}
    fam_acc = collections.defaultdict(lambda: dict(zero))
    plant_genes, plant_contigs = collections.Counter(), collections.defaultdict(set)
    tot = collections.defaultdict(collections.Counter)
    tot_depth = collections.defaultdict(float)
    for key, n in gene_count.items():
        s, contig = key
        d, in_bin = depth[key], key in binned
        tot[s]["contigs_with_genes"] += 1
        tot[s]["genes"] += n
        tot_depth[s] += d
        tot[s]["binned_contigs"] += in_bin
        for fid, k in fam_hits.get(key, {}).items():
            acc = fam_acc[(s, fid)]
            acc["genes"] += k
            acc["depth"] += k * d
            acc["binned"] += k if in_bin else 0
        for fid, k in plant_hits.get(key, {}).items():
            plant_genes[(s, fid)] += k
            plant_contigs[(s, fid)].add(contig)

    def per_mb(s, n):
        return num(n / kept_bp[s] * 1e6) if kept_bp[s] else NA

    clean = VERSIONS[1]
    note = ("per-megabase denominator recomputed on the same contig set as the count beside it; public bats: set B "
            "unfiltered (no blanks of their own), so the B_clean_density columns are NA")
    if tier == SHORT_TIER:
        note += "; short tier: 500-1,499 bp contigs, partial genes, never pooled with the primary tier"

    s5e_cols = ["run_accession", "sample_id", "host", "host_group", "family_id", "family", "evidence",
                "identifiers", "length_tier", "contig_set"]
    for q in ["kept_contigs", "kept_mb", "genes", "genes_per_mb", "depth_weighted", "depth_weighted_per_cell",
              "genes_in_bins", "pct_genes_in_bins"]:
        s5e_cols += [f"{q}_{v}" for v in VERSIONS]
    s5e_cols += ["note"] + EXTRA_COLS
    rows = []
    for s in samples:
        for fid in families:
            acc = fam_acc.get((s, fid), zero)
            row = {**lead(s), "family_id": fid, **fam_info[fid], "length_tier": tier,
                   "contig_set": cr.set_label(), "note": note, **extra(s),
                   "kept_contigs_B": kept_contigs[s], "kept_mb_B": num(kept_bp[s] / 1e6),
                   "genes_B": acc["genes"], "genes_per_mb_B": per_mb(s, acc["genes"]),
                   "depth_weighted_B": num(acc["depth"]), "depth_weighted_per_cell_B": NA,
                   "genes_in_bins_B": acc["binned"],
                   "pct_genes_in_bins_B": f"{100 * acc['binned'] / acc['genes']:.2f}" if acc["genes"] else NA}
            for q in ["kept_contigs", "kept_mb", "genes", "genes_per_mb", "depth_weighted",
                      "depth_weighted_per_cell", "genes_in_bins", "pct_genes_in_bins"]:
                row[f"{q}_{clean}"] = NA
            rows.append(row)
    write_tsv(f"{out_dir}/s5e_marker_counts_by_animal.tsv", s5e_cols, rows)

    pl_cols = ["run_accession", "sample_id", "host", "host_group", "function_id", "function", "category",
               "evidence", "length_tier", "contig_set"]
    for q in ["kept_mb", "genes", "genes_per_mb", "contigs", "contigs_per_mb"]:
        pl_cols += [f"{q}_{v}" for v in VERSIONS]
    pl_cols += EXTRA_COLS
    rows = []
    for s in samples:
        for fid in plant_counted:
            g, c = plant_genes[(s, fid)], len(plant_contigs.get((s, fid), ()))
            row = {**lead(s), "function_id": fid, "function": plant_info[fid]["function"],
                   "category": plant_info[fid]["category"], "evidence": plant_info[fid]["evidence"],
                   "length_tier": tier, "contig_set": cr.set_label(), **extra(s),
                   "kept_mb_B": num(kept_bp[s] / 1e6), "genes_B": g, "genes_per_mb_B": per_mb(s, g),
                   "contigs_B": c, "contigs_per_mb_B": per_mb(s, c)}
            for q in ["kept_mb", "genes", "genes_per_mb", "contigs", "contigs_per_mb"]:
                row[f"{q}_{clean}"] = NA
            rows.append(row)
    write_tsv(f"{out_dir}/plant_functions_by_animal.tsv", pl_cols, rows)

    other = SHORT_TIER if tier == PRIMARY_TIER else PRIMARY_TIER
    tot_cols = ["run_accession", "sample_id", "host", "host_group", "cell_equivalents", "length_tier",
                "contig_set"]
    for q in ["kept_contigs", "kept_mb", "contigs_with_genes", "genes", "depth_sum", "binned_contigs"]:
        tot_cols += [f"{q}_{v}" for v in VERSIONS]
    tot_cols += ["contigs_removed_by_the_contig_filter", "mb_removed_by_the_contig_filter",
                 "mb_removed_by_the_bin_rule_alone", "short_tier_contigs", "short_tier_mb",
                 "short_tier_annotated"] + EXTRA_COLS
    rows = []
    for s in samples:
        row = {**lead(s), "cell_equivalents": NA, "length_tier": tier, "contig_set": cr.set_label(), **extra(s),
               "kept_contigs_B": kept_contigs[s], "kept_mb_B": num(kept_bp[s] / 1e6),
               "contigs_with_genes_B": tot[s]["contigs_with_genes"], "genes_B": tot[s]["genes"],
               "depth_sum_B": num(tot_depth[s]), "binned_contigs_B": tot[s]["binned_contigs"],
               "contigs_removed_by_the_contig_filter": NA, "mb_removed_by_the_contig_filter": NA,
               "mb_removed_by_the_bin_rule_alone": NA,
               "short_tier_contigs": kept_contigs[s] if tier == SHORT_TIER else other_contigs[s],
               "short_tier_mb": num((kept_bp[s] if tier == SHORT_TIER else other_bp[s]) / 1e6),
               "short_tier_annotated": "no (proteins predicted and kept, not annotated)"}
        for q in ["kept_contigs", "kept_mb", "contigs_with_genes", "genes", "depth_sum", "binned_contigs"]:
            row[f"{q}_{clean}"] = NA
        rows.append(row)
    write_tsv(f"{out_dir}/totals_by_animal.tsv", tot_cols, rows)
    print(f"{tier}: {len(samples)} samples, {len(families)} families, {len(plant_counted)} plant functions, "
          f"{sum(gene_count.values())} genes on {len(gene_count)} contigs, {len(binned)} of them binned",
          file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    mode, cfg, args = sys.argv[1], json.loads(sys.argv[2]), sys.argv[3:]
    if mode == "genes" and len(args) == 4:
        genes(cfg, *args)
    elif mode == "select" and len(args) == 1:
        select(cfg, *args)
    elif mode == "genetable" and len(args) == 4:
        genetable(cfg, *args)
    elif mode == "tables" and len(args) == 4:
        tables(cfg, *args)
    else:
        sys.exit(__doc__)

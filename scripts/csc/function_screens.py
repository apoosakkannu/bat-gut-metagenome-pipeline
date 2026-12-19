"""Function annotation of the CSC route (second paper): the first manuscript's function steps on every sample's set B
contigs of at least 500 bp and on its refined bins (rules: scripts/csc/rules/function_screens.smk).

usage:
  function_screens.py select    SETTINGS SAMPLE LONG_FAA SHORT_FAA OUT_DIR
  function_screens.py contigs   SETTINGS SAMPLE OUT_DIR EMAPPER_ANNOTATIONS
  function_screens.py bintable  SETTINGS SAMPLE OUT_BINS_TSV
  function_screens.py setinputs SETTINGS OUT_DIR
  function_screens.py bintables SETTINGS SET_DIR

Every step calls the first manuscript's own functions, imported unchanged from workflow/scripts/ (the CSC copies are
the same files):
  select    public_bat_function_set_b.select, for one sample and one length class: set B (Kraken2 bacteria +
            unclassified, plant_association_markers.public_domains) and contigs >= min_contig_bp (500; Anbu
            2026-12-04, instead of the first manuscript's primary tier >= 1,500 bp and its separate short tier).
            Proteins are those the plant screens called (pyrodigal meta mode, plant_association_markers.public_genes,
            long >= 1,500 bp + short 500-1,499 bp), reused as public_bat_function_set_b reused the plant marker runs'.
  contigs   public_bat_function_set_b.genetable and .tables (S5e marker-family counts: genes, genes per Mb,
            depth-weighted; plant-association KEGG / CAZy functions; totals), and contig_function_annotation.tables
            (per-sample CAZy family and KEGG KO counts and summary, the 60 animals' tables).
  bintable  the bin list funcgen_genes.py reads (column `bin`): every refined bin of the sample (CheckM2 rows).
  setinputs the inputs of funcgen_kegg_modules.py / funcgen_tables.py / bin_function_table.py for one job set, in the
            layout those scripts read: runs/<s>/genes.tsv, bins.faa (all bins' proteins, one eggNOG job as funcgen_eggnog),
            the analysis-set bin table (CheckM2 high + medium, config binning) and the set's GTDB-Tk table.
  bintables after funcgen_tables.py and bin_function_table.py: the columns of bin_function_table.tsv that need tables the
            CSC route does not have yet (bin_omes: per-bin resistance, PHI-base host lens, geNomad; bin_roles;
            bin_domain_check's eukaryotic-contig call) are set to NA, never 0, and listed in csc_not_computed.tsv.
Writes TSV with LF line ends. Standard library only.
"""
import csv
import glob
import gzip
import json
import os
import shutil
import sys

csv.field_size_limit(10 ** 9)
SEP = "__"
NA = "NA"


def die(msg):
    sys.exit(f"function_screens: {msg}")


def first_ms(script_dir):
    """The first manuscript's modules, imported from workflow/scripts."""
    if script_dir not in sys.path:
        sys.path.insert(0, script_dir)
    import contig_function_annotation as cfa  # noqa: E402
    import public_bat_function_set_b as pbfb  # noqa: E402
    return pbfb, cfa


def rd(path):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", restval="", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def sheet_row(cfg, sample):
    for r in rd(cfg["sample_sheet"]):
        if r["sample"] == sample:
            return r
    die(f"{sample} is not in {cfg['sample_sheet']}")


def pbfb_cfg(cfg, sample, work):
    """The settings public_bat_function_set_b reads, for one sample: one length tier (TIER, >= min_contig_bp)."""
    m = sheet_row(cfg, sample)
    return {
        "samples": [sample],
        "runs": {sample: m["runs"].split(",")},
        "cohort": cfg["cohort"],
        "host_group": cfg["host_group"],
        "new_gene_samples": [sample],
        "ppm_samples": [],
        "pam_extra_samples": [],
        "own_genes_dir": f"{work}/genes",
        "public_dir": cfg["public_dir"],
        "script_dir": cfg["script_dir"],
        "short_contig_bp": cfg["short_contig_bp"],
        "domains": cfg["domains"],
        "set_label": cfg["set_label"],
        # The tier names are the first manuscript's (contig_rules_common); `primary` = every contig >= min_contig_bp
        # here, and `short` (below it) is never searched or annotated.
        "length_tiers": {"primary": {"min_bp": cfg["min_contig_bp"], "max_bp": None},
                         "short": {"min_bp": 1, "max_bp": cfg["min_contig_bp"] - 1}},
        "diet_table": f"{work}/diet_table.tsv",
        "family_definitions": cfg["family_definitions"],
        "expected_families": cfg["expected_families"],
        "plant_definitions": cfg["plant_definitions"],
        "quality": cfg["quality"],
        "analysis_qualities": cfg["analysis_qualities"],
    }


# ---------------------------------------------------------------- select


def select(cfg, sample, long_faa, short_faa, out_dir):
    pbfb, _cfa = first_ms(cfg["script_dir"])
    work = f"{out_dir}/work"
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(f"{work}/genes/long")
    os.makedirs(f"{work}/genes/short")
    # All set B proteins >= min_contig_bp in one file (the plant screens' two length classes together), and an empty
    # file for the tier below it.
    lo = int(cfg["short_contig_bp"][0])
    if lo != cfg["min_contig_bp"]:
        die(f"plant screens call genes from {lo} bp, the function step needs {cfg['min_contig_bp']}")
    with open(f"{work}/genes/long/{sample}.faa", "w") as out:
        for path in (long_faa, short_faa):
            with open(path) as fh:
                shutil.copyfileobj(fh, out)
    open(f"{work}/genes/short/{sample}.faa", "w").close()
    pbfb.select(pbfb_cfg(cfg, sample, work), work)
    for name in ("primary.faa", "primary.selected.tsv"):
        os.replace(f"{work}/{name}", f"{out_dir}/{name}")
    # One tier here: `primary` = set B contigs >= min_contig_bp; the `short` rows of the first manuscript's layout are
    # the set B contigs below it (never annotated), written as such.
    below = f"below_{cfg['min_contig_bp']}_bp_not_annotated"
    rows = list(rd(f"{work}/denominators.tsv"))
    for r in rows:
        r["length_tier"] = "primary" if r["length_tier"] == "primary" else below
    write_tsv(f"{out_dir}/denominators.tsv", ["sample", "length_tier", "domain", "contigs", "contig_bp"], rows)
    rows = [r for r in rd(f"{work}/protein_sources.tsv") if r["length_tier"] == "primary"]
    for r in rows:
        r["called_by"] = "plant screens (public_bat_plant_genes: plant_association_markers.public_genes, long + short)"
        r["fasta"] = f"{long_faa} + {short_faa}"
    write_tsv(f"{out_dir}/protein_sources.tsv",
              ["sample", "length_tier", "called_by", "fasta", "genes", "contigs_with_genes", "set_b_contigs"], rows)
    # contig_function_annotation's selected-gene layout (run_accession = sample) for its per-sample tables.
    rows = [{"run_accession": r["sample"], "contig": r["contig"], "contig_bp": r["contig_bp"], "domain": r["domain"],
             "gene": r["gene"], "query": r["query"]} for r in rd(f"{out_dir}/primary.selected.tsv")]
    write_tsv(f"{out_dir}/primary.selected_cfa.tsv", ["run_accession", "contig", "contig_bp", "domain", "gene", "query"],
              rows)
    shutil.rmtree(work)


# ---------------------------------------------------------------- contig tables


def contigs(cfg, sample, out_dir, annotations):
    pbfb, cfa = first_ms(cfg["script_dir"])
    m = sheet_row(cfg, sample)
    work = f"{out_dir}/work"
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    # Stand-in of the first manuscript's diet table (S11): sample_alias, host_species, group, project. The diet is
    # written as it is in config/csc/samples.tsv; public_bat_function_set_b maps it through DIET_GROUP, which knows only
    # the first manuscript's two labels, so the CSC labels map to themselves.
    write_tsv(f"{work}/diet_table.tsv", ["sample_alias", "host_species", "group", "project"],
              [{"sample_alias": sample, "host_species": m["species"], "group": m["diet"], "project": m["study"]}])
    pbfb.DIET_GROUP = {**pbfb.DIET_GROUP, m["diet"]: m["diet"]}
    pcfg = pbfb_cfg(cfg, sample, work)
    genes = f"{out_dir}/contig_genes.tsv.gz"
    pbfb.genetable(pcfg, "primary", f"{out_dir}/primary.selected.tsv", annotations, genes)
    pbfb.tables(pcfg, "primary", genes, f"{out_dir}/denominators.tsv", out_dir)
    # One tier on CSC: the first manuscript's short-tier columns of the totals table do not apply.
    path = f"{out_dir}/totals_by_animal.tsv"
    rows = list(rd(path))
    cols = list(rows[0].keys())
    for r in rows:
        for c in ("short_tier_contigs", "short_tier_mb"):
            r[c] = NA
        r["short_tier_annotated"] = f"NA (CSC: one tier, set B contigs >= {cfg['min_contig_bp']} bp)"
    write_tsv(path, cols, rows)
    # The 60 animals' per-sample CAZy family / KEGG KO tables and summary (contig_function_annotation.tables).
    write_tsv(f"{work}/s1.tsv", ["run_accession", "sample_id", "host"],
              [{"run_accession": sample, "sample_id": sample, "host": m["species"]}])
    cfa.tables({"runs": [sample]}, f"{work}/s1.tsv", f"{out_dir}/primary.selected_cfa.tsv", annotations,
               f"{work}/contig_genes_cfa.tsv.gz", f"{out_dir}/cazy_families_by_sample.tsv",
               f"{out_dir}/kegg_ko_by_sample.tsv", f"{out_dir}/summary_by_sample.tsv")
    shutil.rmtree(work)


# ---------------------------------------------------------------- bins


def bintable(cfg, sample, out):
    rows = [{"bin": r["Name"]} for r in rd(f"{cfg['public_dir']}/{sample}/bins/refined_bins.checkm2.tsv")]
    write_tsv(out, ["bin"], rows)


def quality_of(cfg, comp, cont):
    q = cfg["quality"]
    return next((t for t in ("high", "medium") if comp >= q[t]["completeness"] and cont <= q[t]["contamination"]), "low")


def fasta_stats(path):
    n, bp = 0, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
            else:
                bp += len(line.strip())
    return n, bp


def setinputs(cfg, out_dir):
    """funcgen layout for one job set: runs/<s>/genes.tsv, bins.faa, bins.tsv (analysis set), gtdbtk.summary.tsv."""
    samples = cfg["set_samples"]
    fn = cfg["function_dir"]
    os.makedirs(f"{out_dir}/runs", exist_ok=True)
    bins, gt_rows, gt_cols = [], [], ["user_genome", "classification"]
    with open(f"{out_dir}/bins.faa", "w") as faa:
        for s in samples:
            m = sheet_row(cfg, s)
            os.makedirs(f"{out_dir}/runs/{s}", exist_ok=True)
            shutil.copyfile(f"{fn}/runs/{s}/bins/genes.tsv", f"{out_dir}/runs/{s}/genes.tsv")
            with open(f"{fn}/runs/{s}/bins/proteins.faa") as fh:
                shutil.copyfileobj(fh, faa)
            for r in rd(f"{cfg['public_dir']}/{s}/bins/refined_bins.checkm2.tsv"):
                comp, cont = float(r["Completeness"]), float(r["Contamination"])
                q = quality_of(cfg, comp, cont)
                if q not in cfg["analysis_qualities"]:
                    continue
                n, bp = fasta_stats(f"{cfg['public_dir']}/{s}/bins/refined_bins/{r['Name']}.fa")
                # The first manuscript's Stage 3m analysis-set columns that exist here; `batch` = host group.
                bins.append({"run_accession": s, "sample_id": s, "host": m["species"], "batch": cfg["host_group_key"],
                             "bin": r["Name"], "contigs": n, "size_bp": bp, "mean_depth": "",
                             "checkm2_completeness": r["Completeness"], "checkm2_contamination": r["Contamination"],
                             "quality": q, "study": m["study"], "diet": m["diet"], "csc_batch": m["batch"]})
            gpath = f"{cfg['public_dir']}/{s}/gtdbtk/gtdbtk.summary.tsv"
            if not os.path.exists(gpath):
                die(f"{s}: no GTDB-Tk table {gpath} (run the set's GTDB-Tk job first)")
            for r in rd(gpath):
                gt_cols += [c for c in r if c not in gt_cols]
                gt_rows.append(r)
    write_tsv(f"{out_dir}/bins.tsv", ["run_accession", "sample_id", "host", "batch", "bin", "contigs", "size_bp",
                                      "mean_depth", "checkm2_completeness", "checkm2_contamination", "quality",
                                      "study", "diet", "csc_batch"], bins)
    write_tsv(f"{out_dir}/gtdbtk.summary.tsv", gt_cols, gt_rows)
    # Stand-ins for bin_function_table.py's bin_omes / bin_roles / bin_domain_check inputs: headers only, except the
    # GTDB domain (from the set's GTDB-Tk table), so Archaea bins are excluded as in the first manuscript.
    write_tsv(f"{out_dir}/bin_omes_not_available.tsv", ["run_accession", "bin"], [])
    write_tsv(f"{out_dir}/bin_roles_not_available.tsv", ["bin_id"], [])
    dom = []
    for r in gt_rows:
        cls = r.get("classification", "")
        dom.append({"bin_id": r["user_genome"], "gtdb_domain": cls.split(";")[0].replace("d__", "") if cls else "",
                    "gtdb_classification": cls})
    write_tsv(f"{out_dir}/bin_domain_gtdb_only.tsv", ["bin_id", "gtdb_domain", "gtdb_classification"], dom)
    print(f"{len(samples)} samples, {len(bins)} analysis-set bins, {len(gt_rows)} GTDB-Tk rows", file=sys.stderr)


def bintables(cfg, set_dir):
    """NA (not 0) for every bin_function_table column that needs bin_omes, bin_roles or bin_domain_check."""
    cat = list(rd(cfg["catalogue"]))
    table_fns = [r["function_id"] for r in cat if r["evidence"] == "table_column"]
    groups = sorted({r["group"] for r in cat if r["evidence"] == "table_column"})
    path = f"{set_dir}/bin_function_table.tsv"
    rows = list(rd(path))
    if not rows:
        return
    cols = list(rows[0].keys())
    na_cols = [f"fn_{f}_{x}" for f in table_fns for x in ("count", "evidence")]
    for g in groups:
        na_cols += [c for c in cols if c.startswith(f"{g}_") and not c.endswith("_valence")]
    na_cols += ["eukaryotic_contigs_flag", "eukaryotic_contig_share", "domain_call", "insufficient_evidence",
                "insufficient_evidence_reasons", "lens_flag", "lens_flag_hits", "acquired_resistance",
                "acquired_gene_list", "flags"]
    lists = ["groups_present", "beneficial_groups_present", "neutral_groups_present", "concerning_groups_present",
             "context_groups_present"]
    for r in rows:
        for c in na_cols:
            r[c] = NA
        for c in lists:
            r[c] = ";".join(x for x in r[c].split(";") if x and x not in groups)
        labels = []  # "<valence>: g1, g2 | ..." of bin_function_table.py, without the groups not computed
        for part in (p for p in r["valence_labels"].split(" | ") if p):
            v, gs = part.split(": ", 1)
            keep = [g for g in gs.split(", ") if g not in groups]
            if keep:
                labels.append(f"{v}: {', '.join(keep)}")
        r["valence_labels"] = " | ".join(labels)
        r["groups_not_computed"] = ";".join(groups)
    write_tsv(path, cols + ["groups_not_computed"], rows)
    write_tsv(f"{set_dir}/csc_not_computed.tsv", ["column", "reason"],
              [{"column": c, "reason": "needs bin_omes / bin_roles / bin_domain_check (per-set resistance, PHI-base "
                                       "lens and geNomad joins; not in the CSC route yet)"} for c in na_cols])


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    mode, cfg, args = sys.argv[1], json.loads(sys.argv[2]), sys.argv[3:]
    if mode == "select" and len(args) == 4:
        select(cfg, *args)
    elif mode == "contigs" and len(args) == 3:
        contigs(cfg, *args)
    elif mode == "bintable" and len(args) == 2:
        bintable(cfg, *args)
    elif mode == "setinputs" and len(args) == 1:
        setinputs(cfg, *args)
    elif mode == "bintables" and len(args) == 1:
        bintables(cfg, *args)
    else:
        sys.exit(__doc__)

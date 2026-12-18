"""Supplementary Table S10f: S10c over all kept contigs, and the marker families in the extraction blanks.

S10f_contig_marker_comparisons_all_kept.tsv repeats S10c (mallards against Nathusius' bats, animal as the unit,
13 marker families x genes/Mb and depth-weighted copies per cell x 3 load subsets, Mann-Whitney U, Holm, Cliff's
delta, share of genes in analysis-set bins) on every kept contig >= 1.5 kb (Kraken2 Bacteria + unclassified; the
unsuffixed columns of counts_by_sample.tsv) instead of the Kraken2-Bacteria contigs. The rows are built by
supplement_s10c.build_rows with scope `all`, so the two tables differ in contig scope only. Holm runs over the
S10f rows on their own.

S10f_blank_marker_density.tsv gives, for each extraction blank and marker family, the family genes and genes per
megabase on the blank's kept contigs and on its Kraken2-Bacteria contigs, counted with the matcher of
contig_function_counts.py on the blank annotation of rule contig_function_blanks (same selection, proteins and
eggNOG settings as the animals). The median per-animal genes/Mb of the mallards and the bats (all animals, same
scope) stand beside it for scale. Descriptive, no test.

Sources (existing tables only):
  supplement/S1_samples.tsv                                animals, blanks, cell equivalents
  results/contig_function_counts/counts_by_sample.tsv      per animal and family (both scopes)
  results/contig_function_blanks/contig_genes.tsv.gz       blank genes with KO / CAZy calls
  results/contig_function_blanks/summary_by_sample.tsv     blank contig and base totals (per-Mb denominator)
  config contig_function_counts.families                   the 13 families (checked against the counts table)

usage: supplement_s10f.py @<settings json> <supplement_s10.py> <supplement_s10c.py> <contig_function_counts.py>
                          <supplement dir>
"""
import csv
import gzip
import importlib.util
import json
import statistics
import sys
from collections import Counter, defaultdict


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def die(msg):
    sys.exit(f"S10f: {msg}")


def rd(path):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    args = sys.argv[1:]
    if len(args) != 5 or not args[0].startswith("@"):
        sys.exit(__doc__)
    settings = json.load(open(args[0][1:]))
    st = load("supplement_s10", args[1])
    s10c = load("supplement_s10c", args[2])
    cfc = load("contig_function_counts", args[3])
    out_dir = args[4].rstrip("/")
    M, B = s10c.M, s10c.B

    # --- comparison table: S10c on all kept contigs
    rows, families = s10c.build_rows(settings, st, "all", table="S10f")
    s10c.write_rows(f"{out_dir}/S10f_contig_marker_comparisons_all_kept.tsv", rows, st)

    # --- blanks
    fam_cfg = settings["families"]
    if [f["family_id"] for f in fam_cfg] != families:
        die("config families differ from the families of the counts table (or their order)")
    counts = rd(settings["counts"])
    for f in fam_cfg:
        ids = {r["identifiers"] for r in counts if r["family_id"] == f["family_id"]}
        if ids != {";".join(f["identifiers"])}:
            die(f"{f['family_id']}: identifiers {ids} in the counts table, {f['identifiers']} in config")

    s1 = {r["run_accession"]: r for r in rd(settings["samples"])}
    blanks = settings["blank_runs"]
    for run in blanks:
        if run not in s1 or s1[run]["group"] != "control":
            die(f"{run}: not a control in the sample sheet")

    bact = settings["bacteria_domain"]
    tests = [(f["family_id"], cfc.matcher(f["evidence"], f["identifiers"]), f["evidence"]) for f in fam_cfg]
    hits = defaultdict(Counter)  # (run, scope) -> family_id -> genes
    genes_total = Counter()
    for r in rd(settings["blank_genes"]):
        if r["domain"] not in settings["domains"]:
            die(f"{r['run_accession']} {r['contig']}: domain {r['domain']} outside the kept set")
        if not r["gene"]:
            continue
        scopes = ("all", "bacteria") if r["domain"] == bact else ("all",)
        toks = {"ko": cfc.split_ids(r["kegg_ko"]), "cazy_family": cfc.split_ids(r["cazy_families"])}
        for s in scopes:
            genes_total[(r["run_accession"], s)] += 1
        for fid, test, evidence in tests:
            if test(toks[evidence]):
                for s in scopes:
                    hits[(r["run_accession"], s)][fid] += 1

    denom = {}
    for r in rd(settings["blank_summary"]):
        for s, sfx in (("all", ""), ("bacteria", "_bacteria")):
            denom[(r["run_accession"], s)] = (int(r[f"contigs{sfx}"]), int(r[f"contig_bp{sfx}"]),
                                              int(r[f"genes{sfx}"]))
    for run in blanks:
        for s in ("all", "bacteria"):
            if (run, s) not in denom:
                die(f"{run}: no row in {settings['blank_summary']}")
            if denom[(run, s)][2] != genes_total[(run, s)]:
                die(f"{run} {s}: {genes_total[(run, s)]} genes in the gene table, {denom[(run, s)][2]} in the summary")

    # host medians (all animals) of genes/Mb per family and scope, for scale
    host_med = {}
    for fid in families:
        for s, col in (("all", "genes_per_mb"), ("bacteria", "genes_per_mb_bacteria")):
            for h in (M, B):
                vals = [float(r[col]) for r in counts
                        if r["family_id"] == fid and r["host"] == h and r["run_accession"] in s1
                        and s1[r["run_accession"]]["group"] == "sample"]
                if len(vals) != settings["expected_animals"][h]:
                    die(f"{fid} {h}: {len(vals)} animals in the counts table")
                host_med[(fid, s, h)] = f"{statistics.median(vals):.3f}"

    def per_mb(n, bp):
        return f"{n / bp * 1e6:.3f}" if bp else "NA"

    blank_cols = ["run_accession", "sample_id", "family_id", "family", "evidence", "identifiers",
                  "cell_equivalents", "contigs", "contig_mb", "genes_all", "family_genes", "family_genes_per_mb",
                  "mallard_median_genes_per_mb", "bat_median_genes_per_mb", "contigs_bacteria",
                  "contig_mb_bacteria", "genes_all_bacteria", "family_genes_bacteria",
                  "family_genes_per_mb_bacteria", "mallard_median_genes_per_mb_bacteria",
                  "bat_median_genes_per_mb_bacteria"]
    with open(f"{out_dir}/S10f_blank_marker_density.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(blank_cols)
        for run in blanks:
            for f in fam_cfg:
                fid = f["family_id"]
                vals = []
                for s in ("all", "bacteria"):
                    nc, bp, ng = denom[(run, s)]
                    n = hits[(run, s)][fid]
                    vals += [nc, f"{bp / 1e6:.4f}", ng, n, per_mb(n, bp), host_med[(fid, s, M)],
                             host_med[(fid, s, B)]]
                w.writerow([run, s1[run]["sample_id"], fid, f["name"], f["evidence"], ";".join(f["identifiers"]),
                            s1[run]["cell_equivalents"], *vals])

    # --- column dictionary of both tables
    dictionary = [("comparisons", c, d) for c, d in s10c.column_dictionary(
        settings, "all", "S10f_contig_marker_comparisons_all_kept (13 families x 2 measures x 3 subsets corrected "
                         "together; S10c, on the Kraken2-Bacteria contigs, is corrected separately)")]
    blank_desc = {
        "run_accession": "SRA run of the extraction blank.",
        "sample_id": "Sample name of the blank (S1_samples.tsv).",
        "family_id": "Marker family identifier (contig_function_counts).",
        "family": "Marker family name.",
        "evidence": "How genes are matched: `ko` = KEGG KO of the gene, `cazy_family` = its CAZy families "
                    "(subfamilies count for their family).",
        "identifiers": "The KOs or CAZy families of the family; a gene counts once per family.",
        "cell_equivalents": "Bacterial cell equivalents of the blank (S1_samples.tsv), for scale.",
        "contigs": "Kept contigs >= 1.5 kb of the blank (Kraken2 Bacteria + unclassified).",
        "contig_mb": "Megabases of those contigs: the per-Mb denominator.",
        "genes_all": "Predicted proteins on those contigs (any function).",
        "family_genes": "Genes of the family on the kept contigs.",
        "family_genes_per_mb": "family_genes per megabase of kept contig sequence; NA when the blank has no kept "
                               "contig.",
        "mallard_median_genes_per_mb": "Median of the per-animal genes/Mb of the family over all 13 mallards, "
                                       "same scope (S10f comparison rows, `all animals`), for scale.",
        "bat_median_genes_per_mb": "The same over all 18 Nathusius' bats.",
        "contigs_bacteria": "Kraken2-Bacteria contigs >= 1.5 kb of the blank.",
        "contig_mb_bacteria": "Megabases of those contigs: the per-Mb denominator of the bacteria columns.",
        "genes_all_bacteria": "Predicted proteins on those contigs (any function).",
        "family_genes_bacteria": "Genes of the family on the Kraken2-Bacteria contigs.",
        "family_genes_per_mb_bacteria": "family_genes_bacteria per megabase of Kraken2-Bacteria contig sequence; "
                                        "NA when the blank has no Kraken2-Bacteria contig.",
        "mallard_median_genes_per_mb_bacteria": "Median per-animal genes/Mb of the family on the Kraken2-Bacteria "
                                                "contigs over all 13 mallards (S10c, `all animals`), for scale.",
        "bat_median_genes_per_mb_bacteria": "The same over all 18 Nathusius' bats.",
    }
    if set(blank_desc) != set(blank_cols):
        die(f"dictionary mismatch: {sorted(set(blank_desc) ^ set(blank_cols))}")
    dictionary += [("blanks", c, blank_desc[c]) for c in blank_cols]
    with open(f"{out_dir}/S10f_columns.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["table", "column", "description"])
        w.writerows(dictionary)

    print(f"S10f: {len(rows)} comparison rows, {len(families)} families; {len(blanks)} blanks x "
          f"{len(fam_cfg)} families")


if __name__ == "__main__":
    main()

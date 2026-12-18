"""Per-sample marker-family gene counts on the assembled contigs (rule `contig_function_counts`).

usage: contig_function_counts.py SETTINGS_JSON S1 GENES_TSV_GZ SUMMARY ASM_DIR BINA_RUNS OUT_COUNTS OUT_TOTALS

Input is the gene table of `contig_function_annotation` (one row per predicted protein of the contigs >= 1.5 kb
kept by the bacteria-only filter, with its contig, contig length, Kraken2 domain, KO list and CAZy families).
Every family is a plain gene count here: the presence rules of config/function_catalogue.tsv are bin-level calls
and do not apply to a contig set.

Two scopes side by side, the same pair as the annotation rule: `all` = every kept contig (Kraken2 bacteria +
unclassified) and `bacteria` = the Kraken2-Bacteria contigs only. Per sample and family:

- genes: genes carrying at least one identifier of the family (a gene counts once per family, never twice);
- genes_per_mb: genes / contig megabases of the same scope;
- depth_weighted: the sum of the mean read depth (Stage 3c samtools coverage `meandepth`) of the contig carrying
  each of those genes, i.e. the gene count weighted by how abundant its contig is in the sample;
- depth_weighted_per_cell: the same sum / the bacterial load of the sample in cell equivalents (S1), the
  normalisation of the level_comparison rule, so samples with different bacterial loads are comparable;
- genes_in_bins / pct_genes_in_bins: the family genes that sit on a contig of an analysis-set bin (high + medium
  quality) and their share of the family genes of the scope.

Contig counts and bases come from summary_by_sample.tsv of the same annotation rule, not from the gene table:
a kept contig on which pyrodigal called no gene has no row in the gene table (3,546 of the 505,190 contigs,
0.25 % of the bases). Gene counts and shares are unaffected; the per-megabase denominator would be.

The totals table carries the denominators (contigs, bases, genes, depth sum, cell equivalents, binned contigs) so
every rate can be recomputed, and records bin contigs with no row in the gene table
(`bin_contigs_without_gene_rows`): a bin contig labelled archaea or eukaryota by contig_domain, or one on which
no gene was called. They carry no counted gene either way, so they cannot change a gene share.
"""

import collections
import csv
import glob
import gzip
import json
import os
import sys


def read_tsv(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def split_ids(field):
    return [x for x in field.replace(";", ",").split(",") if x]


def matcher(evidence, identifiers):
    """A gene matches a KO family when one of its KOs is listed; a CAZy family also matches its subfamilies
    (eggNOG writes GH13_31 beside GH13)."""
    ids = set(identifiers)
    if evidence == "ko":
        return lambda toks: any(t in ids for t in toks)
    pref = tuple(f"{i}_" for i in identifiers)
    return lambda toks: any(t in ids or t.startswith(pref) for t in toks)


def contig_names(path):
    names = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
    return names


def main(settings, s1_path, genes_path, summary_path, asm_dir, bina_runs, out_counts, out_totals):
    cfg = json.loads(settings)
    runs = list(cfg["runs"])
    run_set = set(runs)
    families = cfg["families"]
    bacteria_domain = cfg["bacteria_domain"]
    domains = set(cfg["domains"])

    with open(s1_path) as fh:
        s1 = {r["run_accession"]: r for r in csv.DictReader(fh, delimiter="\t") if r["run_accession"] in run_set}
    missing = run_set - set(s1)
    if missing:
        sys.exit(f"S1 is missing {len(missing)} of the binned runs: {sorted(missing)[:3]}")

    tests = [(f["family_id"], matcher(f["evidence"], f["identifiers"]), f["evidence"]) for f in families]
    if len(set(f["family_id"] for f in families)) != len(families):
        sys.exit("duplicate family_id in the family list")

    # ---------- one pass over the gene table: per contig, the genes of each family
    contigs = {}  # (run, contig) -> [bp, domain]
    hits = collections.defaultdict(collections.Counter)  # (run, contig) -> family_id -> genes
    genes_total = collections.Counter()  # (run, scope) -> genes
    for r in read_tsv(genes_path):
        run = r["run_accession"]
        if run not in run_set:
            continue
        domain = r["domain"]
        if domain not in domains:
            sys.exit(f"{run} {r['contig']}: domain {domain} outside the kept set {sorted(domains)}")
        key = (run, r["contig"])
        if key not in contigs:
            contigs[key] = (int(r["contig_bp"]), domain)
        if not r["gene"]:
            continue
        scopes = ("all", "bacteria") if domain == bacteria_domain else ("all",)
        for s in scopes:
            genes_total[(run, s)] += 1
        toks = {"ko": split_ids(r["kegg_ko"]), "cazy_family": split_ids(r["cazy_families"])}
        for fid, test, evidence in tests:
            if test(toks[evidence]):
                hits[key][fid] += 1

    seen_runs = {k[0] for k in contigs}
    if seen_runs != run_set:
        sys.exit(f"gene table covers {len(seen_runs)} runs, expected {len(run_set)}")

    # ---------- contig denominators of the annotation rule (gene-less contigs included)
    scope_cols = {"all": ("contigs", "contig_bp"), "bacteria": ("contigs_bacteria", "contig_bp_bacteria")}
    denom = {}
    for r in read_tsv(summary_path):
        if r["run_accession"] in run_set:
            for scope, (nc, nbp) in scope_cols.items():
                denom[(r["run_accession"], scope)] = (int(r[nc]), int(r[nbp]))
    if len(denom) != 2 * len(runs):
        sys.exit(f"{summary_path} covers {len(denom) // 2} of the {len(runs)} runs")

    # ---------- depth of every kept contig (Stage 3c samtools coverage) and analysis-set bin membership
    depth = {}
    for run in runs:
        want = {c for (r, c) in contigs if r == run}
        for r in read_tsv(f"{asm_dir}/{run}/map/coverage.tsv.gz"):
            if r["#rname"] in want:
                depth[(run, r["#rname"])] = float(r["meandepth"])
        absent = [c for c in want if (run, c) not in depth]
        if absent:
            sys.exit(f"{run}: {len(absent)} kept contigs have no coverage row, e.g. {absent[0]}")

    binned = set()
    outside = collections.Counter()
    for run in runs:
        fastas = sorted(glob.glob(f"{bina_runs}/{run}/refined_bins/*.fa"))
        # A run can legitimately have no analysis-set bin (15 of the 60 animals); its bins.tsv is then header only.
        expected = sum(1 for _ in read_tsv(f"{bina_runs}/{run}/bins.tsv"))
        if len(fastas) != expected:
            sys.exit(f"{run}: {len(fastas)} bin FASTAs vs {expected} rows in {bina_runs}/{run}/bins.tsv")
        for fa in fastas:
            for c in contig_names(fa):
                if (run, c) in contigs:
                    binned.add((run, c))
                else:
                    outside[run] += 1

    # ---------- aggregate per sample and family
    zero = {"genes": 0, "depth": 0.0, "binned": 0}
    per = collections.defaultdict(lambda: collections.defaultdict(lambda: dict(zero)))  # (run, fid) -> scope -> acc
    totals = collections.defaultdict(collections.Counter)  # (run, scope) -> denominators
    for key, (bp, domain) in contigs.items():
        run = key[0]
        scopes = ("all", "bacteria") if domain == bacteria_domain else ("all",)
        d = depth[key]
        in_bin = key in binned
        for s in scopes:
            t = totals[(run, s)]
            t["contigs_with_genes"] += 1
            t["depth_sum"] += d
            if in_bin:
                t["binned_contigs"] += 1
                t["binned_contig_bp"] += bp
        for fid, n in hits.get(key, {}).items():
            for s in scopes:
                acc = per[(run, fid)][s]
                acc["genes"] += n
                acc["depth"] += n * d
                if in_bin:
                    acc["binned"] += n

    def num(x, digits=3):
        return f"{x:.{digits}f}"

    def rate(n, bp):
        return num(n / bp * 1e6) if bp else "NA"

    def share(n, total):
        return f"{100 * n / total:.2f}" if total else "NA"

    cells = {run: float(s1[run]["cell_equivalents"]) for run in runs}
    cols = ["genes", "genes_per_mb", "depth_weighted", "depth_weighted_per_cell", "genes_in_bins",
            "pct_genes_in_bins"]
    with open(out_counts, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["run_accession", "sample_id", "host", "family_id", "family", "evidence", "identifiers",
                    *cols, *[f"{c}_bacteria" for c in cols]])
        for run in runs:
            s = s1[run]
            for f in families:
                vals = []
                for scope in ("all", "bacteria"):
                    acc = per[(run, f["family_id"])][scope]
                    vals += [acc["genes"], rate(acc["genes"], denom[(run, scope)][1]), num(acc["depth"]),
                             num(acc["depth"] / cells[run], 6) if cells[run] else "NA",
                             acc["binned"], share(acc["binned"], acc["genes"])]
                w.writerow([run, s["sample_id"], s["host"], f["family_id"], f["name"], f["evidence"],
                            ";".join(f["identifiers"]), *vals])

    tcols = ["contigs", "contig_bp", "contigs_with_genes", "genes", "depth_sum", "binned_contigs",
             "binned_contig_bp"]
    with open(out_totals, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["run_accession", "sample_id", "host", "cell_equivalents", "bin_contigs_without_gene_rows",
                    *tcols, *[f"{c}_bacteria" for c in tcols]])
        for run in runs:
            s = s1[run]
            vals = []
            for scope in ("all", "bacteria"):
                t = totals[(run, scope)]
                vals += [*denom[(run, scope)], t["contigs_with_genes"], genes_total[(run, scope)],
                         num(t["depth_sum"]), t["binned_contigs"], t["binned_contig_bp"]]
            w.writerow([run, s["sample_id"], s["host"], cells[run], outside[run], *vals])

    kept_genes = sum(genes_total[(r, "all")] for r in runs)
    bact_genes = sum(genes_total[(r, "bacteria")] for r in runs)
    print(f"{len(contigs)} contigs, {kept_genes} genes ({bact_genes} bacteria), {len(families)} families, "
          f"{len(runs)} samples; bin contigs with no gene row: {sum(outside.values())}", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 9:
        sys.exit(__doc__)
    main(*sys.argv[1:])

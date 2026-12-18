"""Reductive uric acid degradation gene clusters on the assembled contigs (rule `uric_acid_cluster`).

Usage:
  uric_acid_cluster.py select SETTINGS_JSON LABELS ASM_DIR OUT_FAA OUT_GENES
  uric_acid_cluster.py tables SETTINGS_JSON S1 GENES SUMMARY HITS BINA_RUNS BIN_FUNCTION
                              OUT_CLUSTERS OUT_ANIMAL OUT_BINS OUT_GENERA

select: per run, the MEGAHIT contigs of at least `min_contig_bp` whose results/contig_domain label is in
`domains`, and the Stage 3c pyrodigal proteins called on them. Writes one combined FASTA with ids
`<run>__<gene>` for the DIAMOND search and a gene table that keeps the pyrodigal coordinates (`# start # end #
strand` of the FASTA header), which the cluster call needs and the eggNOG gene table of
`contig_function_annotation` does not carry.

tables: assigns each gene its reference family from the DIAMOND hits and calls the clusters.

  Family call   One family per gene: the accepted hit with the lowest e-value, ties broken by bitscore and then
                by the family order of the config, so the call does not depend on the DIAMOND output order. A hit
                is accepted by the rule's own thresholds (e-value, identity, query and subject coverage); DIAMOND
                is asked for more than it keeps, so the thresholds live in one place and the hit table records
                what was rejected.

  Cluster call  On one contig, hit genes sorted by start. A window is `min_genes` consecutive hit genes whose
                span (first start to last end) is at most `window_bp`; overlapping windows are merged, and the
                merged block is a cluster when it carries at least one family outside `xdh_families`. Xanthine
                dehydrogenase on its own is therefore never a cluster: its three subunits are the most widespread
                part of the locus and a contig can carry a complete xdhABC operon with none of the reductive
                chemistry around it. `specific_families` counts the families the config marks `specific: true`
                (the broad superfamilies - permeases, the sigma-54 regulator, molybdenum cofactor biosynthesis,
                carbamate kinase, the M20 peptidase - are excluded there but still count for the cluster call).

Four tables:

  clusters.tsv                  one row per called cluster, with its contig, span, genes, families and whether
                                the contig is in a Stage 3m analysis bin;
  clusters_per_mb_by_animal.tsv per animal: clusters, cluster genes and all family-hit genes, each per megabase
                                of kept contig sequence;
  cluster_by_bin.tsv            per Stage 3m analysis bin: whether it carries a cluster, with the genes and
                                families behind the call;
  top_genera_by_host_group.tsv  per host group the `top_genera` commonest GTDB genera among the bins carrying a
                                cluster.

Every per-animal metric is given over all kept contigs (Kraken2 bacteria + unclassified) and over the
Kraken2-Bacteria contigs only, side by side in `_bacteria` columns, as in the other contig tables. The
per-megabase denominators come from summary_by_sample.tsv of `contig_function_annotation`, not from the gene
table, so a kept contig on which pyrodigal called no gene still counts its bases.
"""

import collections
import csv
import glob
import gzip
import json
import sys

SEP = "__"
csv.field_size_limit(10 ** 7)


def read_tsv(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def contig_lengths(path):
    lengths = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                fields = line[1:].split()
                lengths[fields[0]] = int(next(f for f in fields if f.startswith("len=")).split("=")[1])
    return lengths


# ---------------------------------------------------------------- select


def select(cfg, labels_path, asm_dir, out_faa, out_genes):
    runs = cfg["runs"]
    min_bp, domains = cfg["min_contig_bp"], set(cfg["domains"])
    labels = collections.defaultdict(dict)
    for r in read_tsv(labels_path):
        if r["run_accession"] in set(runs):
            labels[r["run_accession"]][r["contig"]] = r["domain"]

    with open(out_faa, "w") as faa, gzip.open(out_genes, "wt", newline="") as gz:
        w = csv.writer(gz, delimiter="\t", lineterminator="\n")
        w.writerow(["run_accession", "contig", "contig_bp", "domain", "gene", "query", "start", "end", "strand"])
        for run in runs:
            lengths = contig_lengths(f"{asm_dir}/{run}/megahit/asm/{run}.contigs.fa")
            missing = set(lengths) - set(labels[run])
            if missing:
                sys.exit(f"{run}: {len(missing)} contigs without a domain label, e.g. {sorted(missing)[0]}")
            keep = {c for c, n in lengths.items() if n >= min_bp and labels[run][c] in domains}
            n_genes, write = 0, False
            with open(f"{asm_dir}/{run}/genes/{run}.faa") as fh:
                for line in fh:
                    if line.startswith(">"):
                        fields = [f.strip() for f in line[1:].split("#")]
                        gene = fields[0].split()[0]
                        contig = gene.rsplit("_", 1)[0]
                        if contig not in lengths:
                            sys.exit(f"{run}: gene {gene} on contig {contig} missing from the assembly")
                        write = contig in keep
                        if write:
                            if len(fields) < 4:
                                sys.exit(f"{run}: no pyrodigal coordinates in header {line.strip()!r}")
                            query = f"{run}{SEP}{gene}"
                            faa.write(f">{query}\n")
                            w.writerow([run, contig, lengths[contig], labels[run][contig], gene, query,
                                        fields[1], fields[2], fields[3]])
                            n_genes += 1
                    elif write:
                        faa.write(line)
            print(f"{run}\t{len(keep)} contigs\t{n_genes} genes", file=sys.stderr)


# ---------------------------------------------------------------- cluster call


def best_families(hits_path, cfg, family_rank):
    """gene query -> (family_id, accession, pident, evalue, bitscore) of its accepted best hit."""
    max_e = float(cfg["max_evalue"])
    min_id = float(cfg["min_identity"])
    min_qc = float(cfg["min_query_cover"])
    min_sc = float(cfg["min_subject_cover"])
    best, rejected = {}, 0
    for r in read_tsv(hits_path):
        evalue, pident = float(r["evalue"]), float(r["pident"])
        qcov, scov = float(r["qcovhsp"]), float(r["scovhsp"])
        if evalue > max_e or pident < min_id or qcov < min_qc or scov < min_sc:
            rejected += 1
            continue
        family, accession = r["sseqid"].split("|", 1)
        key = (evalue, -float(r["bitscore"]), family_rank[family])
        if r["qseqid"] not in best or key < best[r["qseqid"]][0]:
            best[r["qseqid"]] = (key, (family, accession, pident, evalue, float(r["bitscore"])))
    print(f"{len(best)} genes with an accepted family hit, {rejected} hits rejected by the thresholds",
          file=sys.stderr)
    return {q: v for q, (_, v) in best.items()}


def call_clusters(genes, cfg, xdh):
    """genes: contig-sorted [(start, end, gene, family)] -> list of (i0, i1) index ranges of the clusters."""
    min_genes, window = int(cfg["min_genes"]), int(cfg["window_bp"])
    blocks = []
    for i in range(len(genes) - min_genes + 1):
        j = i + min_genes - 1
        if genes[j][1] - genes[i][0] + 1 <= window:
            if blocks and i <= blocks[-1][1]:          # windows that overlap belong to one cluster
                blocks[-1][1] = max(blocks[-1][1], j)
            else:
                blocks.append([i, j])
    return [(a, b) for a, b in blocks if any(genes[k][3] not in xdh for k in range(a, b + 1))]


# ---------------------------------------------------------------- tables


def main_tables(settings, s1_path, genes_path, summary_path, hits_path, bina_runs, bin_function_path,
                out_clusters, out_animal, out_bins, out_genera):
    cfg = json.loads(settings)
    runs = list(cfg["runs"])
    run_set = set(runs)
    bacteria = cfg["bacteria_domain"]
    xdh = set(cfg["xdh_families"])
    top_n = int(cfg["top_genera"])
    no_genus = cfg["unclassified_genus"]
    families = cfg["families"]
    family_rank = {f["family_id"]: i for i, f in enumerate(families)}
    specific = {f["family_id"] for f in families if f["specific"]}
    unknown = xdh - set(family_rank)
    if unknown:
        sys.exit(f"xdh_families not in families: {sorted(unknown)}")

    s1 = {r["run_accession"]: r for r in read_tsv(s1_path) if r["run_accession"] in run_set}
    if len(s1) != len(runs):
        sys.exit(f"{s1_path} covers {len(s1)} of the {len(runs)} runs")

    best = best_families(hits_path, cfg, family_rank)

    # ---------- genes of the hit contigs, with their coordinates
    per_contig = collections.defaultdict(list)     # (run, contig) -> [(start, end, gene, family, accession)]
    contig_bp, contig_domain = {}, {}
    hit_genes = collections.Counter()              # (run, scope) -> family-hit genes
    for r in read_tsv(genes_path):
        run, contig = r["run_accession"], r["contig"]
        if run not in run_set:
            continue
        key = (run, contig)
        contig_bp[key], contig_domain[key] = int(r["contig_bp"]), r["domain"]
        call = best.get(r["query"])
        if call is None:
            continue
        per_contig[key].append((int(r["start"]), int(r["end"]), r["gene"], call[0], call[1]))
        for scope in scopes_of(r["domain"], bacteria):
            hit_genes[(run, scope)] += 1

    # ---------- contig -> analysis-set bin
    contig_bin = {}
    for run in runs:
        fastas = sorted(glob.glob(f"{bina_runs}/{run}/refined_bins/*.fa"))
        expected = sum(1 for _ in read_tsv(f"{bina_runs}/{run}/bins.tsv"))
        if len(fastas) != expected:
            sys.exit(f"{run}: {len(fastas)} bin FASTAs vs {expected} rows in {bina_runs}/{run}/bins.tsv")
        for fa in fastas:
            name = fa.rsplit("/", 1)[1][: -len(".fa")]
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        contig_bin[(run, line[1:].split()[0])] = name

    # ---------- the clusters
    cluster_rows = []
    per_animal = collections.defaultdict(collections.Counter)   # (run, scope) -> clusters / cluster_genes
    bin_hits = collections.defaultdict(lambda: {"clusters": 0, "genes": 0, "families": set()})
    for key in sorted(per_contig):
        run, contig = key
        genes = sorted(per_contig[key])
        domain = contig_domain[key]
        in_bin = contig_bin.get(key, "")
        for n, (a, b) in enumerate(call_clusters(genes, cfg, xdh), start=1):
            block = genes[a : b + 1]
            fams = [g[3] for g in block]
            ordered = sorted(set(fams), key=lambda f: family_rank[f])
            cluster_rows.append([
                run, s1[run]["sample_id"], s1[run]["host"], contig, contig_bp[key], domain,
                f"{contig}_cluster{n}", block[0][0], block[-1][1], block[-1][1] - block[0][0] + 1,
                len(block), len(ordered), sum(1 for f in ordered if f in specific),
                ",".join(ordered), ",".join(f"{g[2]}:{g[3]}" for g in block),
                in_bin or "NA", "yes" if in_bin else "no",
            ])
            for scope in scopes_of(domain, bacteria):
                per_animal[(run, scope)]["clusters"] += 1
                per_animal[(run, scope)]["cluster_genes"] += len(block)
            if in_bin:
                acc = bin_hits[(run, in_bin)]
                acc["clusters"] += 1
                acc["genes"] += len(block)
                acc["families"].update(ordered)
    write_tsv(out_clusters,
              ["run_accession", "sample_id", "host", "contig", "contig_bp", "domain", "cluster_id",
               "start", "end", "span_bp", "genes", "families", "specific_families", "family_ids",
               "gene_calls", "bin", "in_analysis_bin"],
              cluster_rows)

    # ---------- per animal
    denom = {}
    cols = {"all": ("contigs", "contig_bp"), "bacteria": ("contigs_bacteria", "contig_bp_bacteria")}
    for r in read_tsv(summary_path):
        if r["run_accession"] in run_set:
            for scope, (_, nbp) in cols.items():
                denom[(r["run_accession"], scope)] = int(r[nbp])
    if len(denom) != 2 * len(runs):
        sys.exit(f"{summary_path} covers {len(denom) // 2} of the {len(runs)} runs")

    def rate(n, bp):
        return f"{n / bp * 1e6:.3f}" if bp else "NA"

    metrics = ["contig_mb", "clusters", "clusters_per_mb", "cluster_genes", "cluster_genes_per_mb",
               "family_hit_genes", "family_hit_genes_per_mb"]
    animal_rows = []
    for run in runs:
        vals = []
        for scope in ("all", "bacteria"):
            bp = denom[(run, scope)]
            acc = per_animal[(run, scope)]
            vals += [f"{bp / 1e6:.3f}", acc["clusters"], rate(acc["clusters"], bp),
                     acc["cluster_genes"], rate(acc["cluster_genes"], bp),
                     hit_genes[(run, scope)], rate(hit_genes[(run, scope)], bp)]
        animal_rows.append([run, s1[run]["sample_id"], s1[run]["host"], *vals])
    write_tsv(out_animal,
              ["run_accession", "sample_id", "host", *metrics, *[f"{m}_bacteria" for m in metrics]],
              animal_rows)

    # ---------- per bin
    meta = {}
    for r in read_tsv(bin_function_path):
        meta[(r["run_accession"], r["bin"])] = r
    bin_rows, carriers = [], collections.defaultdict(collections.Counter)
    for run in runs:
        for r in read_tsv(f"{bina_runs}/{run}/bins.tsv"):
            key = (run, r["bin"])
            acc = bin_hits.get(key, {"clusters": 0, "genes": 0, "families": set()})
            m = meta.get(key)
            genus = (m["gtdb_genus"] if m and m["gtdb_genus"] else "") or no_genus
            group = m["host_group"] if m else ""
            fams = sorted(acc["families"], key=lambda f: family_rank[f])
            bin_rows.append([
                f"{run}{SEP}{r['bin']}", group, run, r["sample_id"], r["host"], r["bin"], r["quality"],
                m["gtdb_phylum"] if m else "NA", genus, "yes" if acc["clusters"] else "no",
                acc["clusters"], acc["genes"], len(fams), sum(1 for f in fams if f in specific),
                ",".join(fams), "yes" if m else "no",
            ])
            if acc["clusters"] and group:
                carriers[group][genus] += 1
                carriers["all_hosts"][genus] += 1
    write_tsv(out_bins,
              ["bin_id", "host_group", "run_accession", "sample_id", "host", "bin", "quality", "gtdb_phylum",
               "gtdb_genus", "carries_cluster", "clusters", "cluster_genes", "families", "specific_families",
               "family_ids", "in_bin_function_table"],
              bin_rows)

    # ---------- top genera per host group
    groups = sorted(g for g in carriers if g != "all_hosts") + ["all_hosts"]
    genera_rows = []
    for group in groups:
        counts = carriers[group]
        total = sum(counts.values())
        ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:top_n]
        for rank, (genus, n) in enumerate(ranked, start=1):
            genera_rows.append([group, rank, genus, n, total, f"{100 * n / total:.2f}"])
    write_tsv(out_genera, ["host_group", "rank", "gtdb_genus", "bins_with_cluster", "bins_with_cluster_total",
                           "pct_of_bins_with_cluster"], genera_rows)

    print(f"{len(cluster_rows)} clusters, {sum(1 for r in bin_rows if r[9] == 'yes')} of {len(bin_rows)} bins",
          file=sys.stderr)


def scopes_of(domain, bacteria):
    return ("all", "bacteria") if domain == bacteria else ("all",)


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    if mode == "select":
        select(json.loads(args[0]), *args[1:])
    elif mode == "tables":
        main_tables(*args)
    else:
        sys.exit(f"unknown mode {mode}")

"""Coverage tables for `pananatis_mapping`.

Reads `samtools depth -a` output (every reference position, so absent positions are a bug, not a zero) and
the reference GFF, and writes three tables:

* genome: one row per run per replicon plus an `ALL` row - length, breadth at `min_depth`, mean depth over
  all positions, mean depth over covered positions only, and the mapped-read count from flagstat;
* gene: one row per annotated CDS - its locus tag, gene name, product, the cluster it belongs to, and the
  same breadth/depth pair;
* cluster: one row per configured cluster. A cluster whose status is `not_annotated_in_reference` gets a row
  with empty coverage columns and its note, so the absence is recorded rather than implied by a missing row.

Breadth is the fraction of positions at depth >= min_depth, as a percentage. Mean depth counts every
position of the feature, zeros included; `mean_depth_covered` counts only positions at or above min_depth,
and is blank when nothing is covered.
"""

import argparse
import gzip
import json
import re
import sys
from pathlib import Path

ATTR = re.compile(r"([^=;]+)=([^;]*)")


def open_maybe_gz(path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def parse_attrs(field):
    return {m.group(1): m.group(2) for m in ATTR.finditer(field)}


def read_fai(path):
    """Replicon lengths, in file order."""
    lengths = {}
    with open(path) as handle:
        for line in handle:
            name, length = line.split("\t")[:2]
            lengths[name] = int(length)
    if not lengths:
        sys.exit(f"empty fai: {path}")
    return lengths


def read_genes(path):
    """Every CDS of the GFF as (seqid, start, end, locus_tag, gene, product), 1-based inclusive."""
    genes = []
    seen = set()
    with open_maybe_gz(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            attrs = parse_attrs(parts[8])
            locus = attrs.get("locus_tag", "")
            if not locus or locus in seen:
                # Only the first CDS line of a multi-exon or repeated locus; bacterial CDS are single-exon.
                continue
            seen.add(locus)
            genes.append(
                {
                    "seqid": parts[0],
                    "start": int(parts[3]),
                    "end": int(parts[4]),
                    "strand": parts[6],
                    "locus_tag": locus,
                    "gene": attrs.get("gene", ""),
                    "product": attrs.get("product", "").replace("%2C", ","),
                }
            )
    if not genes:
        sys.exit(f"no CDS in {path}")
    return genes


def read_depth(path, lengths):
    """{seqid: [depth per 1-based position]} from `samtools depth -a`."""
    depth = {name: [0] * (length + 1) for name, length in lengths.items()}
    with open_maybe_gz(path) as handle:
        for line in handle:
            seqid, pos, value = line.rstrip("\n").split("\t")
            row = depth.get(seqid)
            if row is None:
                sys.exit(f"{path}: depth for unknown reference sequence {seqid!r}")
            row[int(pos)] = int(value)
    return depth


def stats(values, min_depth):
    """(length, breadth %, mean depth, mean depth over covered positions or '')."""
    n = len(values)
    if n == 0:
        return 0, "", "", ""
    covered = sum(1 for v in values if v >= min_depth)
    total = sum(values)
    covered_total = sum(v for v in values if v >= min_depth)
    return (
        n,
        round(100.0 * covered / n, 4),
        round(total / n, 4),
        round(covered_total / covered, 4) if covered else "",
    )


def mapped_reads(path):
    """The primary mapped count from samtools flagstat."""
    with open(path) as handle:
        for line in handle:
            if " primary mapped (" in line:
                return line.split(" ")[0]
    return ""


def write_tsv(path, header, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join("" if v is None else str(v) for v in row) + "\n")


def table(args):
    settings = json.loads(args.settings)
    min_depth = settings["min_depth"]
    lengths = read_fai(args.fai)
    genes = read_genes(args.gff)
    by_locus = {g["locus_tag"]: g for g in genes}

    for cluster in settings["clusters"]:
        if cluster["status"] != "annotated":
            continue
        missing = [t for t in cluster["locus_tags"] if t not in by_locus]
        if missing:
            sys.exit(f"cluster {cluster['name']}: locus tags not in the GFF: {missing}")

    genome_rows, gene_rows, cluster_rows = [], [], []
    for run in settings["runs"]:
        acc = run["run"]
        depth = read_depth(Path(args.depth_dir) / f"{acc}.depth.tsv.gz", lengths)
        reads = mapped_reads(Path(args.bam_dir) / f"{acc}.flagstat.txt")

        every = []
        for seqid, length in lengths.items():
            values = depth[seqid][1 : length + 1]
            every.extend(values)
            n, breadth, mean, mean_cov = stats(values, min_depth)
            genome_rows.append(
                [acc, run["sample_id"], run["host"], settings["reference"], settings["accession"],
                 seqid, n, min_depth, breadth, mean, mean_cov, reads]
            )
        n, breadth, mean, mean_cov = stats(every, min_depth)
        genome_rows.append(
            [acc, run["sample_id"], run["host"], settings["reference"], settings["accession"],
             "ALL", n, min_depth, breadth, mean, mean_cov, reads]
        )

        in_cluster = {}
        for cluster in settings["clusters"]:
            for tag in cluster.get("locus_tags", []):
                in_cluster[tag] = cluster["name"]

        for gene in genes:
            values = depth[gene["seqid"]][gene["start"] : gene["end"] + 1]
            n, breadth, mean, mean_cov = stats(values, min_depth)
            gene_rows.append(
                [acc, run["sample_id"], gene["seqid"], gene["locus_tag"], gene["gene"], gene["product"],
                 gene["start"], gene["end"], gene["strand"], n, min_depth, breadth, mean, mean_cov,
                 in_cluster.get(gene["locus_tag"], "")]
            )

        for cluster in settings["clusters"]:
            if cluster["status"] != "annotated":
                cluster_rows.append(
                    [acc, run["sample_id"], cluster["name"], cluster["status"], "", "", "", "", "", "", "", "",
                     cluster.get("note", "")]
                )
                continue
            tags = cluster["locus_tags"]
            members = [by_locus[t] for t in tags]
            seqids = sorted({g["seqid"] for g in members})
            if len(seqids) != 1:
                sys.exit(f"cluster {cluster['name']} spans {seqids}")
            values = []
            for gene in members:
                values.extend(depth[gene["seqid"]][gene["start"] : gene["end"] + 1])
            n, breadth, mean, mean_cov = stats(values, min_depth)
            cluster_rows.append(
                [acc, run["sample_id"], cluster["name"], cluster["status"], seqids[0], len(tags),
                 min(g["start"] for g in members), max(g["end"] for g in members), n, breadth, mean,
                 mean_cov, cluster.get("note", "")]
            )

    write_tsv(
        args.genome,
        ["run_accession", "sample_id", "host", "reference", "accession", "sequence", "length_bp",
         "min_depth", "breadth_pct", "mean_depth", "mean_depth_covered", "primary_mapped_reads"],
        genome_rows,
    )
    write_tsv(
        args.genes,
        ["run_accession", "sample_id", "sequence", "locus_tag", "gene", "product", "start", "end", "strand",
         "length_bp", "min_depth", "breadth_pct", "mean_depth", "mean_depth_covered", "cluster"],
        gene_rows,
    )
    write_tsv(
        args.clusters,
        ["run_accession", "sample_id", "cluster", "status", "sequence", "genes_n", "start", "end",
         "length_bp", "breadth_pct", "mean_depth", "mean_depth_covered", "note"],
        cluster_rows,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    t = sub.add_parser("table")
    t.add_argument("gff")
    t.add_argument("fai")
    t.add_argument("depth_dir")
    t.add_argument("bam_dir")
    t.add_argument("settings")
    t.add_argument("genome")
    t.add_argument("genes")
    t.add_argument("clusters")
    t.set_defaults(func=table)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()

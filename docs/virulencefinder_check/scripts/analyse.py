"""Build the VirulenceFinder-database check tables for the 23 public bats.

Reads the BLAST hit files written by run_contigs.sh / run_bins.sh, applies the
VirulenceFinder default call (>= 90 % identity over >= 60 % of the database
sequence) and writes the tables of docs/virulencefinder_check/.
"""
import collections
import csv
import glob
import os
import sys

W = "WORKDIR/vfcheck-1204"
REPO = "WORKDIR/birds-bat-s3b-1117/repo"
MIN_ID = 90.0
MIN_COV = 60.0

COLS = "qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore".split()


def read_hits(path):
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != len(COLS):
                continue
            r = dict(zip(COLS, f))
            for k in ("pident", "evalue", "bitscore"):
                r[k] = float(r[k])
            for k in ("length", "qlen", "slen", "qstart", "qend", "sstart", "send"):
                r[k] = int(r[k])
            yield r


def merge(ivals):
    """Total length covered by a list of (start, end) intervals, 1-based inclusive."""
    out, cur_s, cur_e = 0, None, None
    for s, e in sorted((min(a, b), max(a, b)) for a, b in ivals):
        if cur_s is None:
            cur_s, cur_e = s, e
        elif s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            out += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    if cur_s is not None:
        out += cur_e - cur_s + 1
    return out


def call(hits):
    """(query, subject) pairs passing the VirulenceFinder default call.

    Identity filter is per HSP (BLAST was already run at -perc_identity 90);
    coverage is the merged span on the database sequence.
    """
    byp = collections.defaultdict(list)
    for r in hits:
        if r["pident"] >= MIN_ID:
            byp[(r["qseqid"], r["sseqid"])].append(r)
    out = []
    for (q, s), rs in byp.items():
        slen = rs[0]["slen"]
        cov = 100.0 * merge([(r["sstart"], r["send"]) for r in rs]) / slen
        if cov < MIN_COV:
            continue
        best = max(rs, key=lambda r: r["bitscore"])
        out.append({"query": q, "subject": s, "coverage": cov, "identity": best["pident"],
                    "bitscore": best["bitscore"], "slen": slen, "qlen": best["qlen"]})
    return out


def gene_of(subject):
    """`<db>|<gene>:<allele>:<accession>` -> (db, gene)."""
    db, rest = subject.split("|", 1)
    return db, rest.split(":")[0]


def main():
    samples = sorted(d for d in os.listdir(f"{REPO}/results/public_bats")
                     if os.path.isdir(f"{REPO}/results/public_bats/{d}"))
    meta = {}
    with open(f"{REPO}/supplement/S11a_public_bat_samples.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            meta[row["sample"]] = row

    os.makedirs(f"{W}/out", exist_ok=True)
    per_bat = []
    gene_rows = []
    for s in samples:
        calls = call(read_hits(f"{W}/work/{s}.blast.tsv"))
        genes = collections.defaultdict(list)
        for c in calls:
            db, g = gene_of(c["subject"])
            genes[(db, g)].append(c)
        for (db, g), cs in sorted(genes.items()):
            best = max(cs, key=lambda c: (c["coverage"], c["identity"]))
            gene_rows.append({
                "sample": s, "diet": meta[s]["diet"], "host_species": meta[s]["host_species"],
                "database": db, "gene": g, "contigs_with_gene": len({c["query"] for c in cs}),
                "db_sequences_matched": len(cs),
                "best_identity": f"{best['identity']:.2f}", "best_db_coverage": f"{best['coverage']:.2f}",
                "contig_example": best["query"], "contig_example_bp": best["qlen"],
            })
        per_bat.append({"sample": s, "diet": meta[s]["diet"], "host_species": meta[s]["host_species"],
                        "genes": len(genes), "calls": len(calls)})

    with open(f"{W}/out/genes_by_bat.tsv", "w", newline="") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(gene_rows[0].keys()), delimiter="\t")
        wtr.writeheader()
        wtr.writerows(gene_rows)
    with open(f"{W}/out/per_bat_summary.tsv", "w", newline="") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(per_bat[0].keys()), delimiter="\t")
        wtr.writeheader()
        wtr.writerows(per_bat)

    # bins
    bin_calls = call(read_hits(f"{W}/work/bins.blast.tsv"))
    bin_rows = []
    for c in bin_calls:
        sample, binid, contig = c["query"].split("__", 2)
        db, g = gene_of(c["subject"])
        bin_rows.append({"sample": sample, "bin": binid, "bin_id": f"{sample}__{binid}",
                         "contig": contig, "database": db, "gene": g,
                         "identity": f"{c['identity']:.2f}", "db_coverage": f"{c['coverage']:.2f}"})
    bin_rows.sort(key=lambda r: (r["sample"], r["bin"], r["gene"]))
    with open(f"{W}/out/genes_by_bin.tsv", "w", newline="") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(bin_rows[0].keys()), delimiter="\t")
        wtr.writeheader()
        wtr.writerows(bin_rows)
    print("samples", len(samples), "gene rows", len(gene_rows),
          "bins with hits", len({r["bin_id"] for r in bin_rows}), "bin rows", len(bin_rows))


main()

"""Host reads by genome: one row per run of the sample sheet, from the Stage 2b per-run host_shares.tsv.

host_shares.tsv (rule host_stats) holds, over primary alignments of the trimmed reads to the combined host index, the
read count, the host (mapped) read count, each genome's mapped reads as a share of all reads (awk %.6g) and the
host-free pair count. Per genome here: reads = round(share x reads), and that count as a share of the host reads and
of all reads. Host-free reads = 2 x host-free pairs; reads that did not map themselves but leave with a mapped mate
are counted apart.

Checks: every sheet run has a host_shares.tsv, every copy of a run agrees, genome reads sum to the host reads (within
the %.6g rounding), reads equal S2 `reads_after_qc`, host-free pairs equal S1 `host_free_pairs`, host share matches S1.

Usage: host_reads_by_genome.py '<settings json>' <table.tsv> <columns.tsv>
"""

import csv
import json
import os
import sys


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    settings = json.loads(sys.argv[1])
    out_table, out_columns = sys.argv[2], sys.argv[3]
    genomes = settings["genomes"]
    prefixes = [g["prefix"] for g in genomes]

    sheet = read_tsv(settings["samples"])
    s1 = {r["run_accession"]: r for r in read_tsv(settings["s1"])}
    s2 = {r["run_accession"]: r for r in read_tsv(settings["s2"])}

    rows, errors = [], []
    for sample in sheet:
        run = sample["run_accession"]
        copies = []
        for d in settings["run_dirs"]:
            path = os.path.join(d, run, "host_shares.tsv")
            if os.path.exists(path):
                with open(path) as handle:
                    copies.append((path, handle.read()))
        if not copies:
            errors.append(f"{run}: no host_shares.tsv in any run dir")
            continue
        if len({text for _, text in copies}) > 1:
            errors.append(f"{run}: host_shares.tsv copies differ: {[p for p, _ in copies]}")
            continue
        recs = list(csv.DictReader(copies[0][1].splitlines(), delimiter="\t"))
        if len(recs) != 1 or recs[0]["run"] != run:
            errors.append(f"{run}: unexpected host_shares.tsv content in {copies[0][0]}")
            continue
        h = recs[0]
        reads = int(h["reads"])
        host = int(h["mapped_reads"])
        pairs = int(h["hostfree_pairs"])
        hostfree = 2 * pairs
        mate_removed = reads - host - hostfree
        per = {p: round(float(h[f"{p}_share"]) * reads) for p in prefixes}

        # %.6g shares: each genome count is off by at most 5e-6 x its count (+0.5).
        tolerance = sum(5e-6 * c + 0.5 for c in per.values()) + 1
        if abs(sum(per.values()) - host) > tolerance:
            errors.append(f"{run}: genome reads sum {sum(per.values())} vs host reads {host} (tolerance {tolerance:.0f})")
        if mate_removed < 0:
            errors.append(f"{run}: host + host-free reads exceed all reads")
        if run not in s1 or run not in s2:
            errors.append(f"{run}: missing from supplement S1 or S2")
        else:
            if int(s2[run]["reads_after_qc"]) != reads:
                errors.append(f"{run}: reads {reads} != S2 reads_after_qc {s2[run]['reads_after_qc']}")
            if int(s1[run]["host_free_pairs"]) != pairs:
                errors.append(f"{run}: host-free pairs {pairs} != S1 {s1[run]['host_free_pairs']}")
            if abs(float(s1[run]["host_share"]) - host / reads) > 6e-5:
                errors.append(f"{run}: host share {host / reads:.6f} != S1 {s1[run]['host_share']}")

        dominant = max(prefixes, key=lambda p: per[p]) if host else "none"
        row = {
            "run_accession": run,
            "sample_id": sample["sample_id"],
            "host": sample["host"] if sample["host"] != "missing" else "none (extraction blank)",
            "batch": sample["batch"],
            "reads": reads,
            "host_reads": host,
            "host_share_of_reads": f"{host / reads:.6f}",
        }
        for p in prefixes:
            row[f"{p}_reads"] = per[p]
        for p in prefixes:
            row[f"{p}_share_of_host_reads"] = f"{per[p] / host:.6f}" if host else "NA"
        for p in prefixes:
            row[f"{p}_share_of_reads"] = f"{per[p] / reads:.6f}"
        row.update({
            "dominant_genome": dominant,
            "mate_removed_reads": mate_removed,
            "hostfree_pairs": pairs,
            "hostfree_reads": hostfree,
            "hostfree_share_of_reads": f"{hostfree / reads:.6f}",
            "source_copies": len(copies),
        })
        rows.append(row)

    if errors:
        sys.exit("ERROR\n" + "\n".join(errors))
    if len(rows) != len(sheet):
        sys.exit(f"ERROR: {len(rows)} rows for {len(sheet)} sheet runs")

    with open(out_table, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    label = {g["prefix"]: f"{g['species']} {g['accession']}" for g in genomes}
    src = "Stage 2b results/sample_path/runs/<run>/host_shares.tsv"
    cols = [
        ("run_accession", "SRA run.", "resources/samples.tsv"),
        ("sample_id", "Sample name.", "resources/samples.tsv"),
        ("host", "Host animal of the sample; the two extraction blanks have none.", "resources/samples.tsv"),
        ("batch", "Sample batch.", "resources/samples.tsv"),
        ("reads", "QC-passed (fastp-trimmed) reads given to bowtie2, both mates counted; equals S2 `reads_after_qc`.",
         f"{src} `reads`"),
        ("host_reads", "Reads with a primary alignment to the combined host index (any of the five genomes; "
         "bowtie2 --sensitive, no MAPQ cut).", f"{src} `mapped_reads`"),
        ("host_share_of_reads", "host_reads / reads; equals S1 `host_share`.", "derived"),
    ]
    for p in prefixes:
        cols.append((f"{p}_reads", f"Host reads whose primary alignment is on the {p} genome ({label[p]}); round({p}_share x reads), "
                     "so exact to about 6 significant digits.", f"{src} `{p}_share`"))
    for p in prefixes:
        cols.append((f"{p}_share_of_host_reads", f"{p}_reads / host_reads; the five sum to 1 (NA when no host reads).",
                     "derived"))
    for p in prefixes:
        cols.append((f"{p}_share_of_reads", f"{p}_reads / reads.", "derived"))
    cols += [
        ("dominant_genome", "Genome with the most host reads.", "derived"),
        ("mate_removed_reads", "Reads that did not align but were removed with an aligned mate: "
         "reads - host_reads - hostfree_reads.", "derived"),
        ("hostfree_pairs", "Read pairs left after host removal (neither mate aligned); equals S1 `host_free_pairs`.",
         f"{src} `hostfree_pairs`"),
        ("hostfree_reads", "Reads left after host removal: 2 x hostfree_pairs.", "derived"),
        ("hostfree_share_of_reads", "hostfree_reads / reads.", "derived"),
        ("source_copies", "Identical copies of the run's host_shares.tsv found across the run directories.", "derived"),
    ]
    with open(out_columns, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["column", "description", "source"])
        writer.writerows(cols)
    print(f"{len(rows)} runs written to {out_table}")


if __name__ == "__main__":
    main()

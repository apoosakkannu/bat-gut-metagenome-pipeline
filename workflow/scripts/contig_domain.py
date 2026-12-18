"""Kraken2 domain label of every contig of every assembly, and the bacteria-only contig list.

For each run in the runs file: the Stage 3c Kraken2 contig labels (`<assembly>/<run>/kraken2/contigs.tsv.gz`)
resolved to a domain through the run's own report tree (contig_domain_common.py).

Three outputs:
  contig_domain.tsv            one row per contig labelled eukaryotic, archaeal or viral - the contigs the
                               bacteria-only filter drops - with its taxon, length, bin membership and, for
                               eukaryotic contigs, the eukaryotic group.
  contig_domain_summary.tsv    one row per run: contigs and bp per domain, including bacterial and the kept
                               but flagged unclassified ones, plus one row per host group and one `all` row.
  contig_domain_labels.tsv.gz  run, contig, domain for every contig, so the rebuilt tables all apply the same
                               filter without re-reading the Kraken2 output.

Unclassified contigs are kept: Kraken2 leaves a contig unclassified when no database k-mer matches, which a
bacterial contig from an under-represented lineage does. They are flagged instead, here and in every rebuilt
table, so their weight in any result is visible.

usage: contig_domain.py <sample sheet> <assembly dir> <binning dir> <runs file> <out dir>
"""
import csv
import glob
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_domain_common import EXCLUDED_DOMAINS, contig_domains  # noqa: E402

sheet, asm, binw, runs_file, out_dir = sys.argv[1:6]
LABELS = ("bacteria", "unclassified", "eukaryota", "archaea", "viruses")

with open(runs_file) as handle:
    runs = [line.strip() for line in handle if line.strip()]
with open(sheet, newline="") as handle:
    meta = {r["run_accession"]: r for r in csv.DictReader(handle, delimiter="\t")}

os.makedirs(out_dir, exist_ok=True)
rows_out = open(f"{out_dir}/contig_domain.tsv", "w", newline="")
excluded_w = csv.writer(rows_out, delimiter="\t", lineterminator="\n")
excluded_w.writerow([
    "run_accession", "sample_id", "host_group", "contig", "contig_length", "domain", "eukaryotic_group",
    "kraken2_taxon", "taxid", "in_bin", "bin",
])
labels_out = gzip.open(f"{out_dir}/contig_domain_labels.tsv.gz", "wt", newline="")
labels_w = csv.writer(labels_out, delimiter="\t", lineterminator="\n")
labels_w.writerow(["run_accession", "contig", "domain"])

summary = []
for run in runs:
    row = meta[run]
    # Blanks carry no host; the lens tables name them by their blank, so do the same here.
    host = row["sample_id"].split("_")[0] if row["group"] == "control" else row["host"]
    bin_of = {}
    for fa in sorted(glob.glob(f"{binw}/runs/{run}/refined_bins/*.fa")):
        label = os.path.basename(fa)[:-3]
        with open(fa) as handle:
            for line in handle:
                if line.startswith(">"):
                    bin_of[line[1:].split()[0]] = label
    domains = contig_domains(asm, run)
    counts = {label: [0, 0] for label in LABELS}
    for contig, (dom, group, taxon, taxid, length) in sorted(domains.items()):
        counts[dom][0] += 1
        counts[dom][1] += length
        labels_w.writerow([run, contig, dom])
        if dom in EXCLUDED_DOMAINS:
            excluded_w.writerow([
                run, row["sample_id"], host, contig, length, dom, group, taxon, taxid,
                "yes" if contig in bin_of else "no", bin_of.get(contig, ""),
            ])
    summary.append({"run_accession": run, "sample_id": row["sample_id"], "host_group": host, "counts": counts})
    print(f"{run}\t" + "\t".join(f"{label}={counts[label][0]}" for label in LABELS), flush=True)
rows_out.close()
labels_out.close()


def summary_row(level, name, runs_in, entries):
    counts = {label: [0, 0] for label in LABELS}
    for entry in entries:
        for label in LABELS:
            counts[label][0] += entry["counts"][label][0]
            counts[label][1] += entry["counts"][label][1]
    total = sum(counts[label][0] for label in LABELS)
    total_bp = sum(counts[label][1] for label in LABELS)
    dropped = sum(counts[label][0] for label in EXCLUDED_DOMAINS)
    dropped_bp = sum(counts[label][1] for label in EXCLUDED_DOMAINS)
    out = {
        "level": level, "name": name, "runs": runs_in, "contigs": total, "contigs_bp": total_bp,
        "contigs_dropped": dropped, "contigs_dropped_pct": round(100 * dropped / total, 4) if total else "",
        "bp_dropped": dropped_bp, "bp_dropped_pct": round(100 * dropped_bp / total_bp, 4) if total_bp else "",
        "contigs_kept": total - dropped, "bp_kept": total_bp - dropped_bp,
    }
    for label in LABELS:
        out[f"contigs_{label}"] = counts[label][0]
        out[f"bp_{label}"] = counts[label][1]
        out[f"contigs_{label}_pct"] = round(100 * counts[label][0] / total, 4) if total else ""
    return out


rows = [summary_row("run", e["run_accession"], 1, [e]) for e in summary]
for host in sorted({e["host_group"] for e in summary}):
    entries = [e for e in summary if e["host_group"] == host]
    rows.append(summary_row("host_group", host, len(entries), entries))
rows.append(summary_row("all", "all", len(summary), summary))
for row, entry in zip(rows, summary):
    row["sample_id"] = entry["sample_id"]
    row["host_group"] = entry["host_group"]

fields = ["level", "name", "sample_id", "host_group", "runs", "contigs", "contigs_bp", "contigs_kept", "bp_kept",
          "contigs_dropped", "contigs_dropped_pct", "bp_dropped", "bp_dropped_pct"]
fields += [f"contigs_{label}" for label in LABELS] + [f"contigs_{label}_pct" for label in LABELS]
fields += [f"bp_{label}" for label in LABELS]
with open(f"{out_dir}/contig_domain_summary.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({**{f: "" for f in fields}, **row})
print("done", flush=True)

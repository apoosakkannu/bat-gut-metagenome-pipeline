"""bat_lonsdalea_secretion.tsv: the secretion systems of the focus bin.

Long format - section, record_id, record_label, field, value.

  bin             the bin, with its ANIb to the two published L. populi genomes
  secretion_gene  one secretion CDS of one reference and its best hit in the bin
  system_synteny  one system of one reference: contig spread and order agreement
  blank_mapping   one blank extraction control mapped against the bin

`query_coverage` is the union of all HSPs of that protein on the same bin
contig over the protein length, so a CDS split by a contig feature is not
undercounted.

Two reference paralogs can share one best hit in the bin. Neither is then a
1:1 anchor: both are recorded in `bin_hit_shared_with` and both are left out of
the order check, instead of being read as a rearrangement. The collision is
itself the result - the bin carries one copy where the reference has two.
"""

import collections
import csv
import re
from pathlib import Path

params = snakemake.params
refs = list(params.references)
ref_labels = dict(params.reference_labels)
ref_accession = dict(params.reference_accessions)
min_identity = float(params.min_identity)
min_coverage = float(params.min_coverage)
run = params.run
bin_name = params.bin_name

rows = []


def put(section, record_id, label, field, value):
    rows.append((section, record_id, label, field, str(value)))


# --- bin context ----------------------------------------------------------
with open(snakemake.input.bins, newline="") as handle:
    sel = {
        (r["run_accession"], r["bin"]): r
        for r in csv.DictReader(handle, delimiter="\t")
    }[(run, bin_name)]

ani = {}
with open(snakemake.input.anib, newline="") as handle:
    for r in csv.DictReader(handle, delimiter="\t"):
        ani[r["subject"]] = float(r["anib_percent"])

record_id = f"{run}:{bin_name}"
record_label = f"{run} {bin_name}"
context = [
    ("run_accession", run),
    ("sample_id", sel["sample_id"]),
    ("host", sel["host"]),
    ("bin", bin_name),
    ("contigs", sel["contigs"]),
    ("size_bp", sel["size_bp"]),
    ("mean_depth", sel["mean_depth"]),
    ("checkm2_completeness", sel["checkm2_completeness"]),
    ("checkm2_contamination", sel["checkm2_contamination"]),
    ("quality", sel["quality"]),
    ("kraken2_majority_genus", sel["kraken2_majority_genus"]),
]
for ref in refs:
    context.append((f"anib_to_{ref_accession[ref]}", f"{ani[ref_accession[ref]]:.2f}"))
context.append(("contigs_md5", sel["contigs_md5"]))
for field, value in context:
    put("bin", record_id, record_label, field, value)


def best_hits(path):
    """Best HSP per query protein by bitscore, with merged query coverage over
    all HSPs of that protein on the same subject contig."""
    per_query = collections.defaultdict(list)
    with open(path) as handle:
        for line in handle:
            q, s, pid, aln, qlen, slen, qs, qe, ss, se, ev, bits = line.rstrip(
                "\n"
            ).split("\t")
            per_query[q].append(
                dict(
                    q=q,
                    s=s,
                    pid=float(pid),
                    aln=int(aln),
                    qlen=int(qlen),
                    qs=int(qs),
                    qe=int(qe),
                    ss=int(ss),
                    se=int(se),
                    ev=float(ev),
                    bits=float(bits),
                )
            )
    out = {}
    for q, hsps in per_query.items():
        top = max(hsps, key=lambda h: h["bits"])
        same = [h for h in hsps if h["s"] == top["s"]]
        merged = []
        for a, b in sorted((h["qs"], h["qe"]) for h in same):
            if merged and a <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        top["qcov"] = sum(b - a + 1 for a, b in merged) / top["qlen"]
        top["n_hsp"] = len(same)
        out[q] = top
    return out


selected = {Path(p).name[: -len("_secretion.tsv")]: p for p in snakemake.input.selected}
blast = {Path(p).name[: -len("_vs_bin.tsv")]: p for p in snakemake.input.blast}

gene_present = {}
for ref in refs:
    with open(selected[ref]) as handle:
        cds = [line.rstrip("\n").split("\t") for line in handle]
    hits = best_hits(blast[ref])
    present = []
    for contig, start, end, strand, locus, gene, protein, product, system in cds:
        rid = f"{ref_accession[ref]}:{protein}"
        label = gene or locus
        h = hits.get(protein)
        ok = bool(h) and h["pid"] >= min_identity and h["qcov"] >= min_coverage
        for field, value in [
            ("reference", ref_accession[ref]),
            ("reference_label", ref_labels[ref]),
            ("system", system),
            ("gene", gene),
            ("locus_tag", locus),
            ("protein_id", protein),
            ("product", product),
            ("ref_contig", contig),
            ("ref_start", start),
            ("ref_end", end),
            ("ref_strand", strand),
            ("present_in_bin", "yes" if ok else "no"),
            ("percent_identity", f"{h['pid']:.1f}" if h else ""),
            ("query_coverage", f"{h['qcov']:.3f}" if h else ""),
            ("evalue", f"{h['ev']:.2g}" if h else ""),
            ("bitscore", f"{h['bits']:.0f}" if h else ""),
            ("hsps_on_bin_contig", h["n_hsp"] if h else ""),
            ("bin_contig", h["s"] if h else ""),
            ("bin_start", min(h["ss"], h["se"]) if h else ""),
            ("bin_end", max(h["ss"], h["se"]) if h else ""),
            ("bin_strand", ("+" if h["ss"] <= h["se"] else "-") if h else ""),
        ]:
            put("secretion_gene", rid, label, field, value)
        if ok:
            present.append([contig, int(start), int(strand == "+"), label, system, h, ""])

    by_contig = collections.defaultdict(list)
    for item in present:
        by_contig[item[5]["s"]].append(item)
    for items in by_contig.values():
        for i, x in enumerate(items):
            a, b = sorted((x[5]["ss"], x[5]["se"]))
            for y in items[i + 1:]:
                ya, yb = sorted((y[5]["ss"], y[5]["se"]))
                overlap = min(b, yb) - max(a, ya) + 1
                if overlap > 0 and overlap >= 0.5 * min(b - a + 1, yb - ya + 1):
                    x[6] = ";".join(filter(None, [x[6], y[3]]))
                    y[6] = ";".join(filter(None, [y[6], x[3]]))
    gene_present[ref] = present

for ref in refs:
    for x in gene_present[ref]:
        put("secretion_gene", f"{ref_accession[ref]}:{x[5]['q']}", x[3],
            "bin_hit_shared_with", x[6])


def order_sequence(items, key):
    return [x[3] for x in sorted(items, key=key)]


for ref in refs:
    present = gene_present[ref]
    with open(selected[ref]) as handle:
        totals = collections.Counter(
            line.rstrip("\n").split("\t")[8] for line in handle
        )
    for system in sorted({x[4] for x in present}):
        group = [x for x in present if x[4] == system]
        rid = f"{ref_accession[ref]}:{system}"
        bin_contigs = sorted({x[5]["s"] for x in group})
        ref_contigs = sorted({x[0] for x in group})
        ref_order = order_sequence(group, key=lambda x: (x[0], x[1]))
        bin_order = order_sequence(
            group, key=lambda x: (x[5]["s"], min(x[5]["ss"], x[5]["se"]))
        )
        if len(bin_contigs) == 1 and len(ref_contigs) == 1:
            if bin_order == ref_order:
                verdict = "same_order"
            elif bin_order == ref_order[::-1]:
                verdict = "same_order_reversed"
            else:
                verdict = "different_order"
        elif len(bin_contigs) == 1:
            verdict = "one_bin_contig_reference_split"
        else:
            verdict = "split_over_several_bin_contigs"

        blocks, kept = [], True
        for contig in bin_contigs:
            on_contig = [x for x in group if x[5]["s"] == contig and not x[6]]
            observed = order_sequence(
                on_contig, key=lambda x: min(x[5]["ss"], x[5]["se"])
            )
            expected = order_sequence(on_contig, key=lambda x: (x[0], x[1]))
            if not observed:
                state = "only_shared_paralog_hits"
            elif len(observed) == 1:
                state = "single_gene"
            elif observed == expected:
                state = "collinear"
            elif observed == expected[::-1]:
                state = "collinear_reversed"
            else:
                state = "rearranged"
                kept = False
            blocks.append(f"{contig}[{len(observed)}]={state}")

        put("system_synteny", rid, system, "per_bin_contig_order", ";".join(blocks))
        put("system_synteny", rid, system, "all_bin_contigs_collinear",
            "yes" if kept else "no")
        for field, value in [
            ("reference", ref_accession[ref]),
            ("reference_label", ref_labels[ref]),
            ("system", system),
            ("genes_in_reference", totals[system]),
            ("genes_present_in_bin", len(group)),
            ("bin_contigs", len(bin_contigs)),
            ("bin_contig_list", ";".join(bin_contigs)),
            ("reference_contigs", len(ref_contigs)),
            ("reference_contig_list", ";".join(ref_contigs)),
            ("order_in_reference", ";".join(ref_order)),
            ("order_in_bin", ";".join(bin_order)),
            ("order_verdict", verdict),
        ]:
            put("system_synteny", rid, system, field, value)

# --- blank controls -------------------------------------------------------
blanks = {b["label"]: b["run"] for b in params.blanks}
summaries = {Path(p).name[: -len(".summary.tsv")]: p for p in snakemake.input.blanks}
for label in blanks:
    run_accession = blanks[label]
    rid = f"{label}:{run_accession}"
    with open(summaries[label], newline="") as handle:
        summary = next(csv.DictReader(handle, delimiter="\t"))
    for field, value in [
        ("sample_id", f"{label}_shotgun"),
        ("run_accession", run_accession),
        ("reads_screened", int(summary["read_pairs_screened"]) * 2),
        ("read_pairs_screened", summary["read_pairs_screened"]),
        ("reads_mapped_to_bin", summary["reads_mapped"]),
        ("reads_mapped_mapq_ge10", summary["reads_mapped_mapq_ge10"]),
        ("overall_alignment_rate_pct", summary["overall_alignment_rate_pct"]),
        ("bin_contigs_with_reads", summary["bin_contigs_with_reads"]),
        ("bin_contigs_with_reads_list", summary["bin_contigs_with_reads_list"]),
    ]:
        put("blank_mapping", rid, label, field, value)

with open(snakemake.output.table, "w") as out:
    out.write("section\trecord_id\trecord_label\tfield\tvalue\n")
    for row in rows:
        out.write("\t".join(row) + "\n")

with open(snakemake.log[0], "w") as out:
    counts = collections.Counter(r[0] for r in rows)
    out.write(f"rows {len(rows)}\n")
    for section, n in counts.items():
        out.write(f"{section}\t{n}\n")

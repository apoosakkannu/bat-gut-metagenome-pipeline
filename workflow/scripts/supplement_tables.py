#!/usr/bin/env python3
"""Supplementary Tables S1 (samples) and S2 (raw-read QC), one row per run, joined from existing tables only.

Nothing is recomputed from reads, contigs or bins: every value is copied from an input table, or is a ratio or
unit change of input columns (stated in the column dictionary). Each table is written with a column dictionary
(`<table>.columns.tsv`: column, description, source).

Usage: supplement_tables.py '<settings json>' <S1.tsv> <S1.columns.tsv> <S2.tsv> <S2.columns.tsv>
The settings hold the input paths (`supplement:` in config/config.yaml).
"""
import csv
import json
import re
import sys

RAW = "docs/raw_data_summary.tsv"
ASM = "docs/assembly_bins_per_sample.tsv"
SAMPLES = "resources/samples.tsv"
BIOSAMPLE = "metadata/prjna1204523_biosample_metadata.tsv"
QC = "results/sample_qc*/sample_qc.tsv"
K2 = "Stage 3d summary.tsv (Kraken2 on host-free reads)"

# (column, description, source); the order is the column order of the table.
S1_COLUMNS = [
    ("run_accession", "SRA run accession (PRJNA1204523).", RAW),
    ("sample_id", "Sample name of the SRA run.", RAW),
    ("biosample_accession", "NCBI BioSample accession.", SAMPLES),
    ("group", "`sample` or `control` (the two extraction blanks).", SAMPLES),
    ("host", "Host animal as in the sample sheet; `missing` for the blanks.", SAMPLES),
    ("country", "Country of collection; `missing` for the blanks.", SAMPLES),
    ("site", "Collection site from the 16S sample sheet; empty where not recorded.", f"{SAMPLES} `site_16S`"),
    ("collection_date", "Collection date.", SAMPLES),
    ("sex", "Sex of the animal from the 16S sample sheet; empty where not recorded.", SAMPLES),
    ("age", "Age class of the animal from the 16S sample sheet; empty where not recorded.", SAMPLES),
    ("sample_type", "BioSample `env_medium` without its running number (`bat feces`, `bird cloacal swab`); "
     "`blank control` for the blanks. Every bat sample is faeces and every bird sample a cloacal swab, so sample "
     "type is the same split as bat vs bird.", f"{BIOSAMPLE} `env_medium`"),
    ("hunted", "Whether the bird was hunted (Hunter column of bird_samples_08092022.xlsx). Mallards and wood "
     "pigeons: `yes` for every Finnish and `no` for every French bird, so it equals country within each of these "
     "hosts. Blackbirds: `no` for all. `not_recorded` for the bats (not in the bird sample sheet), "
     "`not_applicable` for the blanks.",
     "config `supplement.hunted` (Hunter column)"),
    ("raw_read_pairs", "Read pairs sequenced (before QC).", f"{RAW} `reads_before_qc` / 2"),
    ("raw_bases_gbp", "Bases sequenced, both mates, in Gbp (equals the ENA base count).",
     f"{RAW} `total_bases_before_qc_gbp`"),
    ("host_share", "Share of QC-passed reads that align (bowtie2) to the combined host reference: the four animal "
     "genomes plus human.", f"{QC} `host_share`"),
    ("human_share", "Share of QC-passed reads that align best to the human genome (part of `host_share`).",
     f"{QC} `human_share`"),
    ("host_free_pairs", "Read pairs left after host removal (neither mate aligned); the input of every read-level "
     "analysis and of the assembly.", f"{QC} `host_free_pairs`"),
    ("cell_equivalents", "Bacterial cell equivalents in the host-free reads, from single-copy marker genes "
     "(Stage 2).", f"{QC} `cell_equivalents`"),
    ("detection_limit_cpc", "Lowest gene abundance detectable in the sample, copies per cell (1.5 / cell "
     "equivalents).", f"{QC} `detection_limit_cpc`"),
    ("load_tier", "Bacterial load tier from cell equivalents: `adequate_high` >= 350, `adequate_low` >= 80, "
     "`near_blank` >= 42 (Blank2 level), `below_blank` < 42.", f"{QC} `load_tier`"),
    ("kraken2_bacterial_share", "Share of host-free read pairs Kraken2 assigns to Bacteria (main confidence).",
     f"{K2} `bacterial_share`"),
    ("kraken2_classified_share", "Share of host-free read pairs Kraken2 classifies at all (main confidence).",
     f"{K2} `classified_share`"),
    ("assembly_size_mb", "Total length of the MEGAHIT assembly (contigs >= 500 bp), Mb.",
     f"{ASM} `assembly_size_mb`"),
    ("n50_bp", "Assembly N50, bp.", f"{ASM} `n50_bp`"),
    ("contigs", "Number of contigs in the assembly.", f"{ASM} `contigs`"),
    ("contigs_ge_1500bp", "Contigs of 1,500 bp or more, the binning input.", f"{ASM} `contigs_ge_1500bp`"),
    ("binned", "`no` for the two blanks, which were not binned; their bin columns are empty.", f"{ASM} `binned`"),
    ("bins_high_quality", "metaWRAP bins with CheckM2 completeness >= 70% and contamination <= 10%.",
     f"{ASM} `bins_high_quality`"),
    ("bins_medium_quality", "metaWRAP bins with completeness >= 50% (below 70%) and contamination <= 10%.",
     f"{ASM} `bins_medium_quality`"),
    ("bins_low_quality", "The remaining metaWRAP bins (left out of every bin analysis).", f"{ASM} `bins_low_quality`"),
    ("bins_analysis_set", "High + medium bins: the analysis set every bin analysis uses.",
     f"{ASM} `bins_analysis_set`"),
]

S2_COLUMNS = [
    ("run_accession", "SRA run accession (PRJNA1204523).", RAW),
    ("sample_id", "Sample name of the SRA run.", RAW),
    ("host", "Host animal as in the sample sheet; `missing` for the blanks.", RAW),
    ("read_length", "Sequencing cycles per mate.", f"{RAW} `read_length` (fastp `total_cycles`)"),
    ("raw_read_pairs", "Read pairs sequenced (before QC).", f"{RAW} `reads_before_qc` / 2"),
    ("raw_bases_gbp", "Bases sequenced, both mates, in Gbp.", f"{RAW} `total_bases_before_qc_gbp`"),
    ("q30_share_before_qc", "Share of bases with quality >= 30 before trimming.",
     f"{RAW} `q30_base_share_before_qc` (fastp)"),
    ("q30_share_after_qc", "Share of bases with quality >= 30 after trimming.",
     f"{RAW} `q30_base_share_after_qc` (fastp)"),
    ("gc_content_before_qc", "GC content before trimming.", f"{RAW} `gc_content_before_qc` (fastp)"),
    ("gc_content_after_qc", "GC content after trimming.", f"{RAW} `gc_content_after_qc` (fastp)"),
    ("duplication_rate", "Duplication rate fastp estimates on its input (raw reads). fastp gives no duplication "
     "rate after trimming and Stage 2 has no post-trimming QC report, so there is no after-QC value.",
     f"{RAW} `duplication_rate_before_qc` (fastp `duplication.rate`)"),
    ("adapter_trimmed_read_share", "Share of raw reads in which fastp found and trimmed adapter sequence. Adapter "
     "content after trimming is not measured (no post-trimming QC report).",
     f"{RAW} `adapter_trimmed_read_share_before_qc` (fastp `adapter_trimmed_reads` / reads)"),
    ("reads_before_qc", "Reads before QC, both mates counted.", f"{RAW} `reads_before_qc`"),
    ("reads_after_qc", "Reads passing fastp, both mates counted.", f"{RAW} `reads_after_qc`"),
    ("reads_removed_by_qc", "Reads removed by fastp (trimming and filtering).", f"{RAW} `reads_removed_by_qc`"),
    ("trimming_loss_share", "Share of reads removed by fastp.", f"{RAW} `reads_removed_by_qc` / `reads_before_qc`"),
]


def read(path, key="run_accession"):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = {}
    for r in rows:
        if r[key] in out:
            sys.exit(f"{path}: duplicate {key} {r[key]}")
        out[r[key]] = r
    return rows, out


def merge(paths, label):
    """Union of per-batch tables; a run present in several (the blanks, three wood pigeons) must agree on every
    shared column except run time."""
    merged = {}
    for p in paths:
        for run, row in read(p)[1].items():
            if run in merged:
                diff = [c for c in row if c in merged[run] and c != "seconds" and row[c] != merged[run][c]]
                if diff:
                    sys.exit(f"{label}: {run} differs between tables in {diff}")
                merged[run] = {**merged[run], **row}
            else:
                merged[run] = row
    return merged


def write(path, columns, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([c[0] for c in columns])
        for r in rows:
            w.writerow([r[c[0]] for c in columns])


def write_dictionary(path, columns):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "description", "source"])
        w.writerows(columns)


def main():
    settings = json.loads(sys.argv[1])
    s1_out, s1_dict, s2_out, s2_dict = sys.argv[2:6]

    raw_rows, raw = read(settings["raw_data_summary"])
    runs = [r["run_accession"] for r in raw_rows]
    asm = read(settings["assembly_bins"])[1]
    samples = read(settings["samples"])[1]
    biosample = read(settings["biosample"], key="sra_run_accession")[1]
    qc = merge(settings["sample_qc"], "sample_qc")
    k2 = merge(settings["kraken2_summaries"], "kraken2 summaries")
    hunted = settings["hunted"]

    expected = settings["expected_runs"]
    for label, table in (("assembly_bins", asm), ("samples", samples), ("biosample", biosample), ("sample_qc", qc),
                         ("kraken2 summaries", k2)):
        missing = [r for r in runs if r not in table]
        if missing:
            sys.exit(f"{label}: no row for {missing}")
    if len(runs) != expected:
        sys.exit(f"{len(runs)} runs in {settings['raw_data_summary']}, expected {expected}")

    s1, s2 = [], []
    for run in runs:
        r, a, s, b, q, k = raw[run], asm[run], samples[run], biosample[run], qc[run], k2[run]
        reads_before = int(r["reads_before_qc"])
        # Sample, host and batch must agree across the joined tables.
        for label, table, col in (("assembly_bins", a, "sample_id"), ("samples", s, "sample_id"),
                                  ("sample_qc", q, "sample_id"), ("kraken2", k, "sample"),
                                  ("biosample", b, "sample_name"), ("samples", s, "host"),
                                  ("sample_qc", q, "host")):
            ref = r["host"] if col == "host" else r["sample_id"]
            if table[col] != ref:
                sys.exit(f"{run}: {label} {col} {table[col]!r} != {ref!r}")
        if int(q["host_free_pairs"]) * 2 != int(r["reads_after_host_removal"]):
            sys.exit(f"{run}: sample_qc host_free_pairs {q['host_free_pairs']} != raw_data_summary "
                     f"reads_after_host_removal / 2")
        if int(k["hostfree_read_pairs"]) != int(q["host_free_pairs"]):
            sys.exit(f"{run}: Kraken2 hostfree_read_pairs {k['hostfree_read_pairs']} != {q['host_free_pairs']}")

        if s["group"] == "control":
            sample_type, hunt = "blank control", "not_applicable"
        else:
            sample_type = re.sub(r"\s+\d+$", "", b["env_medium"])
            hunt = hunted.get(s["host"], {}).get(s["country"], "not_recorded")
        s1.append({
            "run_accession": run, "sample_id": r["sample_id"], "biosample_accession": s["biosample_accession"],
            "group": s["group"], "host": s["host"], "country": s["country"], "site": s["site_16S"],
            "collection_date": s["collection_date"], "sex": s["sex"], "age": s["age"],
            "sample_type": sample_type, "hunted": hunt,
            "raw_read_pairs": reads_before // 2, "raw_bases_gbp": r["total_bases_before_qc_gbp"],
            "host_share": q["host_share"], "human_share": q["human_share"],
            "host_free_pairs": q["host_free_pairs"], "cell_equivalents": q["cell_equivalents"],
            "detection_limit_cpc": q["detection_limit_cpc"], "load_tier": q["load_tier"],
            "kraken2_bacterial_share": k["bacterial_share"], "kraken2_classified_share": k["classified_share"],
            **{c: a[c] for c in ("assembly_size_mb", "n50_bp", "contigs", "contigs_ge_1500bp", "binned",
                                 "bins_high_quality", "bins_medium_quality", "bins_low_quality",
                                 "bins_analysis_set")},
        })
        s2.append({
            "run_accession": run, "sample_id": r["sample_id"], "host": r["host"], "read_length": r["read_length"],
            "raw_read_pairs": reads_before // 2, "raw_bases_gbp": r["total_bases_before_qc_gbp"],
            "q30_share_before_qc": r["q30_base_share_before_qc"], "q30_share_after_qc": r["q30_base_share_after_qc"],
            "gc_content_before_qc": r["gc_content_before_qc"], "gc_content_after_qc": r["gc_content_after_qc"],
            "duplication_rate": r["duplication_rate_before_qc"],
            "adapter_trimmed_read_share": r["adapter_trimmed_read_share_before_qc"],
            "reads_before_qc": r["reads_before_qc"], "reads_after_qc": r["reads_after_qc"],
            "reads_removed_by_qc": r["reads_removed_by_qc"],
            "trimming_loss_share": f"{int(r['reads_removed_by_qc']) / reads_before:.6f}",
        })

    write(s1_out, S1_COLUMNS, s1)
    write_dictionary(s1_dict, S1_COLUMNS)
    write(s2_out, S2_COLUMNS, s2)
    write_dictionary(s2_dict, S2_COLUMNS)
    print(f"{len(s1)} runs written to {s1_out} and {s2_out}")


if __name__ == "__main__":
    main()

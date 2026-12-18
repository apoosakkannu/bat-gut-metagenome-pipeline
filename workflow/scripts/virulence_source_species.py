"""Stage 3f: source species (and genus) of the VFDB, Victors and E. coli virulence-set references that were hit.

Hits use the Stage 3f table rules (virulence_tables.py): reads route = KMA template identity >= 90 % and template
coverage >= 60 %; contig route = blastn identity >= 90 % and reference coverage >= 80 %. A reads hit is one
(sample, reference sequence) pair; a contig hit is one (sample, contig, reference sequence) triple.

The source organism comes from each reference's FASTA header: VFDB = the last [...] field, Victors = the
description after the last `~~~`. The E. coli virulence set mostly names no organism; those entries are given
Escherichia coli with species_basis `database_scope` (the set is E. coli-specific), the rest `header`.

Beside the unfiltered counts, every hit column is repeated for the hits on references at least the minimum
reference length of their database (default 450 bp for VFDB, Victors and the E. coli set; the same values as
`virulence_lens.min_reference_length`). Reference length is KMA's Template_length on the reads route and blastn's
slen on the contig route.

The header parsing (`source`) is imported by virulence_lens.py, so the two tables give a hit the same species.

usage: virulence_source_species.py <stage3f dir> <sample sheet> <runs file> <out tsv> [db=len,db=len]
"""
import csv
import gzip
import os
import re
import sys
from collections import defaultdict

DBS = ("vfdb", "victors", "ecoli_vf")
DEFAULT_MIN_REF_LEN = {"vfdb": 450, "victors": 450, "ecoli_vf": 450}

# Abbreviated or non-binomial organism labels seen in the headers.
ALIASES = {
    "C.albicans": "Candida albicans",
    "E.faecalis": "Enterococcus faecalis",
    "E.coli": "Escherichia coli",
    "E. coli": "Escherichia coli",
}


def binomial(text):
    """Genus and species from a free-text organism / strain label; ('', '') when there is none."""
    text = re.sub(r"^(TPA_\w+:|COORDS:\S*?_)", "", text.strip()).replace("[", "").replace("]", "")
    for short, full in ALIASES.items():
        if text.startswith(short + " ") or text == short:
            text = full + text[len(short):]
    words = text.replace(",", " ").split()
    if not words or not re.match(r"^[A-Z][a-z]+$", words[0]):
        return "", ""
    if words[0] == "Candidatus" and len(words) > 2:
        return words[1], " ".join(words[:3])
    if len(words) > 1 and re.match(r"^([a-z][a-z-]+|sp\.)$", words[1]):
        return words[0], f"{words[0]} {words[1]}"
    return words[0], ""


def source(db, header):
    """(genus, species, basis) of one reference header (the full title: id plus description)."""
    if db == "vfdb":
        found = re.findall(r"\[([^\[\]]+)\]", header)
        genus, species = binomial(found[-1]) if found else ("", "")
        return genus, species, "header"
    desc = header.split("~~~")[-1].strip()
    if db == "victors":
        if "_C_albicans_" in header:
            return "Candida", "Candida albicans", "header"
        genus, species = binomial(desc)
        return genus, species, "header"
    m = re.search(r"\b(Escherichia|Shigella) ([a-z]+)\b", desc) or re.search(r"\bE\. ?coli\b", desc)
    if m and m.group(0).startswith(("Escherichia", "Shigella")):
        return m.group(1), m.group(0), "header"
    if m:
        return "Escherichia", "Escherichia coli", "header"
    return "Escherichia", "Escherichia coli", "database_scope"


def ref_id(header):
    return header.strip().split()[0]


def main(work, sheet, runs_file, out, min_ref_len):
    samples = {r["run_accession"]: r for r in csv.DictReader(open(sheet), delimiter="\t")}
    runs = [l.strip() for l in open(runs_file) if l.strip()]
    reads_hits, contig_hits = defaultdict(set), defaultdict(set)  # (db, ref id) -> {(run,)} / {(run, contig)}
    titles, ref_len = {}, {}
    for run in runs:
        for db in DBS:
            res = f"{work}/runs/{run}/kma_{db}/{run}.kma_{db}.res"
            if os.path.exists(res):
                for row in csv.DictReader(open(res), delimiter="\t"):
                    try:
                        if float(row["Template_Identity"]) >= 90 and float(row["Template_Coverage"]) >= 60:
                            ref = ref_id(row["#Template"])
                            titles[(db, ref)] = row["#Template"]
                            ref_len[(db, ref)] = int(row["Template_length"])
                            reads_hits[(db, ref)].add(run)
                    except ValueError:
                        pass
            hits = f"{work}/runs/{run}/blastn_{db}/hits.tsv.gz"
            if os.path.exists(hits):
                with gzip.open(hits, "rt") as handle:
                    for line in handle:
                        f = line.rstrip("\n").split("\t")
                        if len(f) < 12:
                            continue
                        length, slen = int(f[3]), int(f[5])
                        if float(f[2]) >= 90 and slen and length / slen >= 0.80:
                            ref = ref_id(f[1])
                            titles.setdefault((db, ref), f[12] if len(f) > 12 else f[1])
                            ref_len.setdefault((db, ref), slen)
                            contig_hits[(db, ref)].add((run, f[0]))

    def empty():
        return {"refs": set(), "reads": set(), "contigs": set(), "basis": set(),
                "long_refs": set(), "long_reads": set(), "long_contigs": set()}

    rows = defaultdict(empty)
    for key, title in titles.items():
        db = key[0]
        genus, species, basis = source(db, title)
        row = rows[(db, genus or "unassigned", species or (f"{genus} (species not stated)" if genus else "unassigned"))]
        reads = {(r, key[1]) for r in reads_hits.get(key, ())}
        contigs = {(r, c, key[1]) for r, c in contig_hits.get(key, ())}
        row["refs"].add(key[1])
        row["basis"].add(basis)
        row["reads"] |= reads
        row["contigs"] |= contigs
        if ref_len[key] >= min_ref_len.get(db, 0):
            row["long_refs"].add(key[1])
            row["long_reads"] |= reads
            row["long_contigs"] |= contigs

    def counts(refs, reads, contigs):
        r_samples = {x[0] for x in reads}
        c_samples = {x[0] for x in contigs}
        return [len(refs), len(reads), len(r_samples), len(contigs), len(c_samples), len(r_samples | c_samples)]

    cols = ["database", "genus", "species", "species_basis", "n_reference_seqs",
            "reads_hits", "reads_samples", "contig_hits", "contig_samples", "samples_any_route",
            "control_samples_any_route", "samples_by_host", "min_ref_len"]
    cols += [f"{c}_min_ref_len" for c in ("n_reference_seqs", "reads_hits", "reads_samples", "contig_hits",
                                          "contig_samples", "samples_any_route")]
    with open(out, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(cols)
        order = sorted(rows.items(), key=lambda kv: (DBS.index(kv[0][0]),
                                                    -len({x[0] for x in kv[1]["reads"]} | {x[0] for x in kv[1]["contigs"]}),
                                                    kv[0][2]))
        for (db, genus, species), row in order:
            refs, reads, r_samples, contigs, c_samples, any_samples = counts(row["refs"], row["reads"], row["contigs"])
            samples_any = {x[0] for x in row["reads"]} | {x[0] for x in row["contigs"]}
            controls = {r for r in samples_any if samples.get(r, {}).get("group") == "control"}
            by_host = defaultdict(int)
            for r in samples_any:
                by_host[samples.get(r, {}).get("batch", "unknown")] += 1
            writer.writerow([db, genus, species, ",".join(sorted(row["basis"])), refs, reads, r_samples, contigs,
                             c_samples, any_samples, len(controls),
                             ";".join(f"{h}:{n}" for h, n in sorted(by_host.items())), min_ref_len.get(db, 0)]
                            + counts(row["long_refs"], row["long_reads"], row["long_contigs"]))
    print(f"{len(runs)} runs; {len(rows)} database x species rows -> {out}")


if __name__ == "__main__":
    min_len = dict(DEFAULT_MIN_REF_LEN)
    if len(sys.argv) > 5:
        min_len = {k: int(v) for k, v in (x.split("=") for x in sys.argv[5].split(",") if x)}
    main(*sys.argv[1:5], min_len)

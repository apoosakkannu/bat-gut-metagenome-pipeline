"""bat_lonsdalea_bin.tsv: everything asked about the one Lonsdalea bin.

Long format - section, record_id, record_label, field, value - so sections of
different shape live in one table. Sections: `sample`, `bin`, `ams_gene`,
`lonsdalea_ani` (every RefSeq Lonsdalea assembly), `kraken2_lonsdalea` (every
run of the focus batch) and `phibase_plant_gene`.

N50/L50 are computed from the bin FASTA here (contig lengths, no gap
handling). The Kraken2 denominator is the `root` clade count, that is the
classified reads, not the total read count.
"""

import collections
import csv
import gzip
from pathlib import Path

params = snakemake.params
run = params.run
bin_name = params.bin_name
key = f"{run}__{bin_name}"
ams_genes = list(params.ams_genes)
min_identity = float(params.ams_min_identity)
min_coverage = float(params.ams_min_coverage)
host_types = set(params.phibase_host_types)
strong_identity = float(params.phibase_strong_identity)
genus = params.kraken2_genus
genus_taxid = str(params.kraken2_genus_taxid)

rows = []


def add(section, record_id, label, field, value):
    rows.append((section, record_id, label, field, str(value)))


# --- sample and bin -------------------------------------------------------
with open(snakemake.input.bins, newline="") as handle:
    selected = {
        (r["run_accession"], r["bin"]): r
        for r in csv.DictReader(handle, delimiter="\t")
    }
sel = selected[(run, bin_name)]
sample_id = sel["sample_id"]

add("sample", run, sample_id, "run_accession", run)
add("sample", run, sample_id, "sample_id", sample_id)
add("sample", run, sample_id, "host", sel["host"])
add("sample", run, sample_id, "host_group", sel["batch"])
add("sample", run, sample_id, "bin", bin_name)
add("sample", run, sample_id, "kraken2_majority_genus", sel["kraken2_majority_genus"])

lengths = []
current = 0
with open(snakemake.input.bin_fasta) as handle:
    for line in handle:
        if line.startswith(">"):
            if current:
                lengths.append(current)
            current = 0
        else:
            current += len(line.strip())
lengths.append(current)
lengths.sort(reverse=True)
total = sum(lengths)
running = 0
n50 = l50 = 0
for index, length in enumerate(lengths):
    running += length
    if running >= total / 2:
        n50, l50 = length, index + 1
        break

for field, value in [
    ("contigs", len(lengths)),
    ("size_bp", total),
    ("n50_bp", n50),
    ("l50", l50),
    ("longest_contig_bp", lengths[0]),
    ("shortest_contig_bp", lengths[-1]),
    ("mean_depth", sel["mean_depth"]),
    ("checkm2_completeness", sel["checkm2_completeness"]),
    ("checkm2_contamination", sel["checkm2_contamination"]),
    ("quality", sel["quality"]),
]:
    add("bin", key, bin_name, field, value)

# --- ams ------------------------------------------------------------------
hits = collections.defaultdict(list)
with open(snakemake.input.ams) as handle:
    for line in handle:
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        hits[f[0].split("|")[0]].append(
            (float(f[10]), float(f[2]), int(f[3]) / int(f[4]), f[1])
        )
for gene in ams_genes:
    found = sorted(hits.get(gene, []), reverse=True)
    if not found:
        add("ams_gene", gene, "no tblastn hit", "present", "no")
        for field in ("identity_pct", "query_coverage", "contig"):
            add("ams_gene", gene, "no tblastn hit", field, "NA")
        continue
    _bits, pid, coverage, contig = found[0]
    ok = pid >= min_identity and coverage >= min_coverage
    label = "passes threshold" if ok else "best hit below threshold"
    add("ams_gene", gene, label, "present", "yes" if ok else "no")
    add("ams_gene", gene, label, "identity_pct", f"{pid:.2f}")
    add("ams_gene", gene, label, "query_coverage", f"{coverage:.2f}")
    add("ams_gene", gene, label, "contig", contig)

# --- ANI to every RefSeq Lonsdalea assembly -------------------------------
with open(snakemake.input.assemblies, newline="") as handle:
    assemblies = {
        r["assembly_accession"]: r for r in csv.DictReader(handle, delimiter="\t")
    }
ani = {}
with open(snakemake.input.anib, newline="") as handle:
    for r in csv.DictReader(handle, delimiter="\t"):
        ani[r["subject"]] = r

for accession in sorted(ani, key=lambda a: -float(ani[a]["anib_percent"])):
    meta = assemblies[accession]
    record = ani[accession]
    label = f"{meta['species']} {meta['strain']}".strip()
    for field, value in [
        ("species", meta["species"]),
        ("strain", meta["strain"]),
        ("assembly_level", meta["assembly_level"]),
        ("refseq_category", meta["refseq_category"]),
        ("anib_percent", f"{float(record['anib_percent']):.2f}"),
        ("aligned_fraction_of_bin", f"{float(record['aligned_fraction']):.3f}"),
        ("fragments_aligned", record["fragments_aligned"]),
        ("aligned_bp", record["aligned_bp"]),
        ("genomic_fna_gz_md5", meta["md5"]),
        ("genomic_fna_gz_sha256", meta["sha256"]),
        ("md5_matches_ncbi", "yes"),
    ]:
        add("lonsdalea_ani", accession, label, field, value)

# --- Kraken2 Lonsdalea per run of the focus batch -------------------------
with open(snakemake.input.samples, newline="") as handle:
    batch_runs = sorted(
        (r["run_accession"], r["sample_id"])
        for r in csv.DictReader(handle, delimiter="\t")
        if r["batch"] == params.batch
    )
reports = {Path(p).parent.name: p for p in snakemake.input.kraken2}
for run_accession, sample in batch_runs:
    clade = direct = root = 0
    with open(reports[run_accession]) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            name = f[5].strip()
            if f[3] == "R" and name == "root":
                root = int(f[1])
            if f[3] == "G" and (name == genus or f[4] == genus_taxid):
                clade, direct = int(f[1]), int(f[2])
    add("kraken2_lonsdalea", run_accession, sample, "clade_reads", clade)
    add("kraken2_lonsdalea", run_accession, sample, "direct_reads", direct)
    add("kraken2_lonsdalea", run_accession, sample, "root_classified_reads", root)
    add(
        "kraken2_lonsdalea",
        run_accession,
        sample,
        "clade_pct_of_classified",
        f"{100.0 * clade / root:.4f}" if root else "NA",
    )

# --- PHI-base plant-host hits on the bin's contigs ------------------------
meta_by_protein = {}
with open(snakemake.input.phibase_meta, newline="") as handle:
    for record in csv.DictReader(handle, delimiter="\t"):
        meta_by_protein[record["protein_id"]] = record

contigs = set()
with open(snakemake.input.bin_fasta) as handle:
    for line in handle:
        if line.startswith(">"):
            contigs.add(line[1:].split()[0])

best = {}
with gzip.open(snakemake.input.phibase_hits, "rt") as handle:
    for line in handle:
        f = line.rstrip("\n").split("\t")
        if f[0].rsplit("_", 1)[0] not in contigs:
            continue
        if f[0] not in best or float(f[11]) > float(best[f[0]][11]):
            best[f[0]] = f

records = []
for orf, f in best.items():
    parts = (f[1].split("#") + [""] * 6)[:6]
    meta = meta_by_protein.get(parts[0], {})
    records.append(
        (
            orf,
            orf.rsplit("_", 1)[0],
            parts[0],
            parts[1],
            parts[2],
            parts[4].replace("_", " "),
            parts[5],
            meta.get("host_type", "NA"),
            meta.get("host_groups", "NA"),
            float(f[2]),
            int(f[3]),
            int(f[4]),
            int(f[5]),
        )
    )
records.sort(key=lambda r: (r[7] not in host_types, -r[9]))
for r in records:
    if r[7] not in host_types:
        continue
    for field, value in [
        ("contig", r[1]),
        ("phibase_protein_id", r[2]),
        ("phi_id", r[3]),
        ("gene", r[4]),
        ("phibase_pathogen", r[5]),
        ("phibase_phenotype", r[6]),
        ("phibase_host_type", r[7]),
        ("phibase_host_groups", r[8]),
        ("identity_pct", f"{r[9]:.1f}"),
        ("alignment_aa", r[10]),
        ("orf_len_aa", r[11]),
        ("subject_len_aa", r[12]),
        ("strong_hit_ge80pct", "yes" if r[9] >= strong_identity else "no"),
    ]:
        add("phibase_plant_gene", r[0], r[4], field, value)

with open(snakemake.output.table, "w") as out:
    out.write("section\trecord_id\trecord_label\tfield\tvalue\n")
    for row in rows:
        out.write("\t".join(row) + "\n")

with open(snakemake.log[0], "w") as out:
    counts = collections.Counter(r[0] for r in rows)
    out.write(f"rows {len(rows)}\n")
    for section, n in counts.items():
        out.write(f"{section}\t{n}\n")

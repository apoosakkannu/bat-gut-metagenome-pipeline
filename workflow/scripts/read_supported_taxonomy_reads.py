"""The supporting reads of one run's read-supported acquired gene calls, from the KMA fragment files.

KMA writes one fragment-file line per aligned read: its sequence (in template orientation), the template it was
assigned to (`-1t1`: one template per read) and the read name. Both mates of a pair carry the same name, so a read
is identified by its pair name plus its sequence, reverse-complemented to one canonical orientation so that the same
read found in two databases is one read. When a pair's insert is no longer than a read, its two mates are reverse
complements and share one canonical sequence; they are told apart by their number of lines in one database (the
largest over the databases). Keeping the lines whose template is one of the call's templates gives
exactly the reads that the layer counted (its `reads_resfinder` / `reads_megares`). Mates are numbered `/1`, `/2`
within a pair by sorted canonical sequence, which only makes the identifiers unique. A read is written once per
gene it supports in reads.tsv and once overall in the FASTA that goes to Kraken2.

usage: read_supported_taxonomy_reads.py <templates tsv> <run> <out reads tsv> <out fasta> <db>=<frag.gz> ...
"""
import csv
import gzip
import sys
from collections import defaultdict

TEMPLATES, RUN, OUT_READS, OUT_FASTA = sys.argv[1:5]
FRAGS = [a.split("=", 1) for a in sys.argv[5:]]
csv.field_size_limit(10**9)

# templates of this run, per database
by_db = defaultdict(dict)  # database -> template -> gene
for t in csv.DictReader(open(TEMPLATES, newline=""), delimiter="\t"):
    if t["run_accession"] == RUN:
        by_db[t["database"]][t["template"]] = t["gene"]

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def canonical(seq):
    rc = seq.translate(COMP)[::-1]
    return min(seq, rc)


hits = defaultdict(set)  # (pair name, canonical sequence) -> {(gene, db, template)}
lines = defaultdict(lambda: defaultdict(int))  # (pair name, canonical sequence) -> database -> lines
for db, path in FRAGS:
    want = by_db.get(db, {})
    if not want:
        continue
    with gzip.open(path, "rt") as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            gene = want.get(f[5])
            if gene is None:
                continue
            key = (f[6].split()[0], canonical(f[0]))
            hits[key].add((gene, db, f[5]))
            lines[key][db] += 1

reads = {}  # read id -> {"pair": pair name, "seq": str, "hits": set}
by_pair = defaultdict(list)
for pair, seq in hits:
    by_pair[pair].extend([seq] * max(lines[(pair, seq)].values()))
for pair, seqs in by_pair.items():
    for i, seq in enumerate(sorted(seqs), 1):
        reads[f"{pair}/{i}"] = {"pair": pair, "seq": seq, "hits": hits[(pair, seq)]}

rows = defaultdict(lambda: {"pair": "", "databases": set(), "templates": set()})
for rid, r in reads.items():
    for gene, db, template in r["hits"]:
        v = rows[(gene, rid)]
        v["pair"] = r["pair"]
        v["databases"].add(db)
        v["templates"].add(template)

FIELDS = ["run_accession", "gene", "read_id", "pair_id", "databases", "templates"]
with open(OUT_READS, "w", newline="") as h:
    w = csv.DictWriter(h, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for (gene, rid), v in sorted(rows.items()):
        w.writerow({"run_accession": RUN, "gene": gene, "read_id": rid, "pair_id": v["pair"],
                    "databases": ";".join(sorted(v["databases"])), "templates": ";".join(sorted(v["templates"]))})

with open(OUT_FASTA, "w") as h:
    for rid in sorted(reads):
        h.write(f">{rid}\n{reads[rid]['seq']}\n")

print(f"{RUN}: genes {len({g for g, _ in rows})}, supporting reads {len(reads)}, pairs {len(by_pair)}, "
      f"gene-read rows {len(rows)}")

"""Bin phylogeny, step 3: the alignment the tree is built from.

No alignment is computed. GTDB-Tk already wrote the bac120 marker alignment of every user bin together with every
GTDB r220 reference genome (`align/gtdbtk.bac120.msa.fasta.gz`, same columns for all of them); this script takes the
rows it needs out of that file:

- one row per bin tip (step 2);
- the nearest GTDB reference genome GTDB-Tk named for each lineage of those tips. "Nearest" is the summary's
  `closest_genome_reference`, falling back to `closest_placement_reference`; "lineage" is the GTDB rank
  `reference_rank`. One reference per lineage, the one named for most bins of that lineage (ties by the higher ANI,
  then the accession), so the tree carries a named anchor beside each group of bins;
- `outgroup_max_genomes` reference genomes of `outgroup_phylum`, a phylum none of the bins belongs to, to root on.
  Genomes with a binomial species name are preferred over `sp<digits>` placeholders.

usage: bin_phylogeny_msa.py <tips.tsv> <gtdbtk.summary.tsv> <bac120 msa.fasta.gz> <settings json>
                            <out msa.fasta> <out tip_sources.tsv>
"""
import csv
import gzip
import json
import os
import re
import sys
from collections import defaultdict

tips_path, summary_path, msa_path, settings_json, out_msa, out_sources = sys.argv[1:7]
S = json.loads(settings_json)
REF_RANK = S["reference_rank"]
OUTGROUP_PHYLUM = S["outgroup_phylum"]
OUTGROUP_N = int(S["outgroup_max_genomes"])

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
PLACEHOLDER = re.compile(r"\bsp\d{5,}$")


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def accession(value):
    """GTDB-Tk reports bare GCF_/GCA_ accessions; the MSA prefixes them with RS_ or GB_."""
    return value.split()[0].removeprefix("RS_").removeprefix("GB_")


def taxon(classification, rank):
    prefix = rank[0] + "__"
    for field in classification.split(";"):
        if field.startswith(prefix):
            return field
    return ""


tips = rd(tips_path)
summary = {r["user_genome"]: r for r in rd(summary_path)}

# --- the nearest reference GTDB-Tk named for each lineage --------------------------
by_lineage = defaultdict(list)
for tip in tips:
    row = summary.get(tip["bin_id"])
    if row is None:
        sys.exit(f"{tip['bin_id']} is not in the GTDB-Tk summary")
    for column, ani_column in (("closest_genome_reference", "closest_genome_ani"),
                               ("closest_placement_reference", "closest_placement_ani")):
        value = row.get(column, "N/A")
        if value and value != "N/A":
            try:
                ani = float(row.get(ani_column, "") or 0)
            except ValueError:
                ani = 0.0
            by_lineage[taxon(tip["gtdb_classification"], REF_RANK)].append((accession(value), ani))
            break

wanted_refs = {}
for lineage, candidates in sorted(by_lineage.items()):
    if not lineage:
        continue
    counts, best_ani = defaultdict(int), defaultdict(float)
    for acc, ani in candidates:
        counts[acc] += 1
        best_ani[acc] = max(best_ani[acc], ani)
    acc = sorted(counts, key=lambda a: (-counts[a], -best_ani[a], a))[0]
    wanted_refs[acc] = lineage

wanted_bins = {t["bin_id"]: t for t in tips}

# --- read the alignment ------------------------------------------------------------
sequences, headers = {}, {}
outgroup_candidates = []


def store(header, chunks):
    if not header:
        return
    name = header.split()[0]
    acc = accession(name)
    classification = header.split(maxsplit=1)[1] if " " in header else ""
    if name in wanted_bins or acc in wanted_refs:
        sequences[acc if acc in wanted_refs else name] = "".join(chunks)
        headers[acc if acc in wanted_refs else name] = classification
    elif taxon(classification, "phylum") == "p__" + OUTGROUP_PHYLUM:
        outgroup_candidates.append((acc, classification, "".join(chunks)))


header, chunks = None, []
with gzip.open(msa_path, "rt") as handle:
    for line in handle:
        if line.startswith(">"):
            store(header, chunks)
            header, chunks = line[1:].strip(), []
        else:
            chunks.append(line.strip())
store(header, chunks)

missing_bins = sorted(set(wanted_bins) - set(sequences))
if missing_bins:
    sys.exit(f"{len(missing_bins)} bin tips are not in the bac120 MSA, first: {missing_bins[0]}")
missing_refs = sorted(set(wanted_refs) - set(sequences))

if not outgroup_candidates:
    sys.exit(f"no {OUTGROUP_PHYLUM} genome in the MSA to root on")
outgroup_candidates.sort(key=lambda c: (1 if PLACEHOLDER.search(taxon(c[1], "species")) else 0, c[0]))
outgroup = outgroup_candidates[:OUTGROUP_N]

lengths = {len(s) for s in sequences.values()} | {len(c[2]) for c in outgroup}
if len(lengths) != 1:
    sys.exit(f"the MSA rows are not all the same length: {sorted(lengths)}")

# --- write ------------------------------------------------------------------------
os.makedirs(os.path.dirname(out_msa) or ".", exist_ok=True)
rows = []
with open(out_msa, "w") as handle:
    for bin_id in sorted(wanted_bins):
        handle.write(f">{bin_id}\n{sequences[bin_id]}\n")
        tip = wanted_bins[bin_id]
        rows.append({"tip": bin_id, "tip_kind": "bin", "gtdb_classification": tip["gtdb_classification"],
                     "gtdb_phylum": tip.get("gtdb_phylum", ""), "lineage": "", "source": "bin"})
    for acc in sorted(set(wanted_refs) & set(sequences)):
        handle.write(f">{acc}\n{sequences[acc]}\n")
        rows.append({"tip": acc, "tip_kind": "reference", "gtdb_classification": headers[acc],
                     "gtdb_phylum": taxon(headers[acc], "phylum"), "lineage": wanted_refs[acc],
                     "source": "gtdbtk_nearest_reference"})
    for acc, classification, seq in outgroup:
        handle.write(f">{acc}\n{seq}\n")
        rows.append({"tip": acc, "tip_kind": "outgroup", "gtdb_classification": classification,
                     "gtdb_phylum": taxon(classification, "phylum"), "lineage": "p__" + OUTGROUP_PHYLUM,
                     "source": "outgroup_phylum"})

with open(out_sources, "w", newline="") as handle:
    w = csv.DictWriter(handle, fieldnames=["tip", "tip_kind", "gtdb_classification", "gtdb_phylum", "lineage",
                                           "source"], delimiter="\t")
    w.writeheader()
    w.writerows(rows)

print(f"alignment columns: {lengths.pop()}")
print(f"bin tips: {len(wanted_bins)}")
print(f"reference tips: {len(set(wanted_refs) & set(sequences))} for {len(wanted_refs)} {REF_RANK} lineages"
      f" ({len(missing_refs)} named references were not in the MSA)")
print(f"outgroup tips ({OUTGROUP_PHYLUM}): {len(outgroup)}")

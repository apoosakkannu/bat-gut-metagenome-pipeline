"""Table 6 version 2: the host lens by host group, the 60 animals only (the two blanks are left out), on
bacteria-only contigs and the 509 bacterial analysis bins.

Rows are mallard, Nathusius' bat, blackbird, wood pigeon and all animals.

What version 2 changes against Table 6:
1. **One filter for the three shares, so they sum to 100 %.** Version 1 gave each lens the filter
   `virulence_lens.lens_filter` names (`plant` the `all` filter, `human` and `animal` the `commensal` one), which
   put the three columns on two different denominators. Here all three read the same filter (SINGLE_FILTER below,
   the `commensal` one: the three commensal gut relatives only, because three of the six proteomes of the `all`
   set are themselves enteric pathogens and that filter deletes the very genes the human and animal lenses exist
   to show). The denominator is the group's human + animal + plant diagnostic hits under that one filter, not the
   PHI-base diagnostic total, which also carries `shared` and `generic` hits; so the three shares are parts of one
   whole and the script checks each row sums to 100.0.
2. **509 bacterial bins, not 517.** The lens bin table holds the 517 high- and medium-quality analysis bins; the
   bin columns here keep only the 509 whose GTDB domain is Bacteria (results/bin_function_table).

Everything is read off existing results; no hit is re-called and no label is re-derived.

Column -> existing result it is read from:
- host_group: the four lens host groups of virulence_lens_by_sample/_by_bin, plus the all-animals union row;
- animals_n: samples_bacteria_only of virulence_lens_by_host_group.tsv;
- bins_509: rows of virulence_lens_by_bin.tsv whose <run>__<bin> is one of the 509 bacterial bins of
  results/bin_function_table/bin_function_table.tsv (gtdb_domain Bacteria);
- human_share_pct / animal_share_pct / plant_share_pct: <lens>_commensal_diagnostic_hits_bacteria_only of
  virulence_lens_by_host_group.tsv over the sum of the three, all under SINGLE_FILTER;
- distinct_genes_contig: union of phibase_bacterial_diagnostic_gene_names_bacteria_only over
  virulence_lens_contigs.tsv rows of the group;
- distinct_genes_bin_509: the same union over contig rows whose bin_bacteria_only is one of the 509 bins;
- bins_flagged_human / _animal / _plant: lens_flag_bacteria_only of virulence_lens_by_bin.tsv, counted over the
  509 bins only.

Two scope notes that version 2 does not remove:
- the gene columns are the PHI-base **bacterial** source scope and exist only under the **`all`** filter: the
  contig table carries one diagnostic gene-name set and that is the one, so the gene columns and the share columns
  still rest on different filters. The share columns are over all PHI-base source organisms;
- a lens label describes the PHI-base reference entry, not the sample. A plant-lens hit means the matched protein
  was characterised in a plant pathogen; the bin flag is a shortlist, not a presence call
  (results/stage3f_virulence_lens/README.md).

A gene is a PHI-base gene name, counted once per host group however many contigs or bins carry it; the all-animals
row is the union of the four groups' genes and the pooled hit counts, never a sum of the four shares.

usage: make_table6_v2.py <by_host_group.tsv> <by_sample.tsv> <by_bin.tsv> <contigs.tsv> <bin_function_table.tsv>
                         <single lens filter> <out tsv>
"""
import csv
import sys
from collections import defaultdict

GROUPS, SAMPLES, BINS, CONTIGS, BIN_FUNCTION, SINGLE_FILTER, OUT = sys.argv[1:8]
LENSES = ["human", "animal", "plant"]
# Host group as the lens tables spell it -> the manuscript label, in Table 4's order.
HOSTS = [("Mallard", "Mallard"), ("Nathusius bat", "Nathusius' bat"), ("Black bird", "Blackbird"),
         ("Wood pigeon", "Wood pigeon")]
ALL = "All animals"
N_BINS = 509


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def pct(hits, total):
    return f"{100 * hits / total:.1f}" if total else "0.0"


if SINGLE_FILTER not in ("all", "commensal"):
    sys.exit(f"the single lens filter must be all or commensal, not {SINGLE_FILTER}")
# The column infix of the filter: the `all` filter is the bare `diagnostic`, the commensal one its own prefix.
infix = "" if SINGLE_FILTER == "all" else "commensal_"

bins509 = set()  # bin_id = <run>__<bin>
for r in rd(BIN_FUNCTION):
    if r["gtdb_domain"] != "Bacteria":
        sys.exit(f"non-bacterial bin in the function table: {r['bin_id']}")
    bins509.add(r["bin_id"])
if len(bins509) != N_BINS:
    sys.exit(f"expected {N_BINS} bacterial analysis bins, found {len(bins509)}")

group_rows = {r["host_group"]: r for r in rd(GROUPS)}
missing = [h for h, _ in HOSTS if h not in group_rows]
if missing:
    sys.exit(f"host groups missing from the lens table: {missing}")

# Diagnostic hits per group and lens, all three under the one filter.
hits = defaultdict(int)
for host, _ in HOSTS:
    r = group_rows[host]
    for lens in LENSES:
        hits[(host, lens)] = int(r[f"{lens}_{infix}diagnostic_hits_bacteria_only"])

host_of = {r["run_accession"]: r["host_group_bacteria_only"] for r in rd(SAMPLES)}

# Distinct diagnostic gene names per group, over all bacteria-only contigs and over the 509-bin ones.
genes = defaultdict(set)
for r in rd(CONTIGS):
    host = host_of[r["run_accession"]]
    names = {g for g in r["phibase_bacterial_diagnostic_gene_names_bacteria_only"].split(";") if g}
    genes[(host, "contigs")] |= names
    if r["bin_bacteria_only"] and f"{r['run_accession']}__{r['bin_bacteria_only']}" in bins509:
        genes[(host, "bins")] |= names
for host, _ in HOSTS:
    want = int(group_rows[host]["phibase_bacterial_diagnostic_gene_names_bacteria_only"])
    if len(genes[(host, "contigs")]) != want:
        sys.exit(f"{host}: contig gene union {len(genes[(host, 'contigs')])} != host-group column {want}")

# The 509 bacterial bins per group, and how many of them the flag names for each lens.
n_bins = defaultdict(int)
flagged = defaultdict(int)
for r in rd(BINS):
    if f"{r['run_accession']}__{r['bin']}" not in bins509:
        continue
    host = r["host_group_bacteria_only"]
    n_bins[host] += 1
    for lens in r["lens_flag_bacteria_only"].split(";"):
        if lens:
            flagged[(host, lens)] += 1
if sum(n_bins.values()) != N_BINS:
    sys.exit(f"expected the {N_BINS} bacterial analysis bins, found {sum(n_bins.values())}")

n_animals = {host: int(group_rows[host]["samples_bacteria_only"]) for host, _ in HOSTS}
if sum(n_animals.values()) != 60:
    sys.exit(f"expected 60 animals, found {sum(n_animals.values())}")

header = ["host_group", "animals_n", "bins_509"] + [f"{lens}_share_pct" for lens in LENSES] + [
    "distinct_genes_contig", "distinct_genes_bin_509"] + [f"bins_flagged_{lens}" for lens in LENSES]

with open(OUT, "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    for key, label in HOSTS + [(None, ALL)]:
        keys = [key] if key else [k for k, _ in HOSTS]
        total = sum(hits[(k, lens)] for k in keys for lens in LENSES)
        shares = [pct(sum(hits[(k, lens)] for k in keys), total) for lens in LENSES]
        if total and abs(sum(float(s) for s in shares) - 100.0) > 0.11:
            sys.exit(f"{label}: the three shares do not sum to 100 %: {shares}")
        w.writerow([label, sum(n_animals[k] for k in keys), sum(n_bins[k] for k in keys)] + shares + [
            len(set().union(*(genes[(k, "contigs")] for k in keys))),
            len(set().union(*(genes[(k, "bins")] for k in keys))),
        ] + [f"{sum(flagged[(k, lens)] for k in keys)}" for lens in LENSES])

print(f"filter {SINGLE_FILTER}, animals {n_animals}, bins {dict(n_bins)}")
print(open(OUT).read())

"""Table 6 version 3: the host lens by host group under both diagnostic filters, the 60 animals only (the two
blanks are left out), on bacteria-only contigs and the 509 bacterial analysis bins.

Rows are mallard, Nathusius' bat, blackbird, wood pigeon and all animals.

What version 3 changes against version 2: instead of picking one filter for all three lenses, every lens is
reported under **both** filters side by side, with its hit count and its share of that filter's own three-lens
total. The two filters are the two homolog sets of `virulence_lens.lens_filter` (config.yaml):

- **strict** = the `all` filter: a PHI-base protein is diagnostic when none of the six gut-relative proteomes
  reaches the identity cut-off. Three of those six are themselves enteric pathogens (EPEC E2348/69,
  S. Typhimurium LT2, C. rodentium ICC168), so this filter also removes enteric virulence genes - the very genes
  the human and animal lenses exist to show. It is the stricter of the two: its hit counts are a subset of the
  commensal ones. Columns `*_diagnostic_hits_bacteria_only`.
- **commensal** = the three commensal gut relatives only (E. coli K-12 MG1655, K. pneumoniae HS11286,
  E. cloacae ATCC 13047): keeps enteric virulence genes, still drops the conserved enterobacterial core.
  Columns `*_commensal_diagnostic_hits_bacteria_only`.

Within one filter the three shares are parts of one whole (the group's human + animal + plant diagnostic hits
under that filter, not the PHI-base diagnostic total, which also carries `shared` and `generic` hits), so each
filter's three shares sum to 100 % and the script checks it. Shares of different filters are not comparable as a
sum. Version 1 mixed the two filters inside one share triple (plant on `all`, human and animal on `commensal`);
version 3 keeps them apart and labelled.

Everything is read off existing results; no hit is re-called and no label is re-derived.

Column -> existing result it is read from:
- host_group: the four lens host groups of virulence_lens_by_sample/_by_bin, plus the all-animals union row;
- animals_n: samples_bacteria_only of virulence_lens_by_host_group.tsv;
- bins_509: rows of virulence_lens_by_bin.tsv whose <run>__<bin> is one of the 509 bacterial bins of
  results/bin_function_table/bin_function_table.tsv (gtdb_domain Bacteria);
- <lens>_hits_strict / <lens>_hits_commensal: <lens>_diagnostic_hits_bacteria_only and
  <lens>_commensal_diagnostic_hits_bacteria_only of virulence_lens_by_host_group.tsv;
- <lens>_share_strict_pct / <lens>_share_commensal_pct: that hit count over the sum of the three lenses' hits
  under the same filter;
- distinct_genes_contig: union of phibase_bacterial_diagnostic_gene_names_bacteria_only over
  virulence_lens_contigs.tsv rows of the group;
- distinct_genes_bin_509: the same union over contig rows whose bin_bacteria_only is one of the 509 bins;
- bins_flagged_human / _animal / _plant: lens_flag_bacteria_only of virulence_lens_by_bin.tsv, counted over the
  509 bins only.

Two scope notes that version 3 does not remove:
- the gene columns are the PHI-base **bacterial** source scope and exist only under the **strict** (`all`) filter:
  the contig table carries one diagnostic gene-name set and that is the one, so there is no commensal-filter gene
  column to put beside it. The hit and share columns are over all PHI-base source organisms;
- a lens label describes the PHI-base reference entry, not the sample. A plant-lens hit means the matched protein
  was characterised in a plant pathogen; the bin flag is a shortlist, not a presence call
  (results/stage3f_virulence_lens/README.md). The flag follows each lens's configured filter, so it is not a
  per-filter column.

A gene is a PHI-base gene name, counted once per host group however many contigs or bins carry it; the all-animals
row is the union of the four groups' genes and the pooled hit counts, never a sum of the four shares.

usage: make_table6_v3.py <by_host_group.tsv> <by_sample.tsv> <by_bin.tsv> <contigs.tsv> <bin_function_table.tsv>
                         <out tsv>
"""
import csv
import sys
from collections import defaultdict

GROUPS, SAMPLES, BINS, CONTIGS, BIN_FUNCTION, OUT = sys.argv[1:7]
LENSES = ["human", "animal", "plant"]
# Filter label in this table -> the column infix of the lens tables. The `all` filter is the bare `diagnostic`.
FILTERS = [("strict", ""), ("commensal", "commensal_")]
# Host group as the lens tables spell it -> the manuscript label, in Table 4's order.
HOSTS = [("Mallard", "Mallard"), ("Nathusius bat", "Nathusius' bat"), ("Black bird", "Blackbird"),
         ("Wood pigeon", "Wood pigeon")]
ALL = "All animals"
N_BINS = 509


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def pct(hits, total):
    return f"{100 * hits / total:.1f}" if total else "0.0"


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

# Diagnostic hits per group, lens and filter.
hits = defaultdict(int)
for host, _ in HOSTS:
    r = group_rows[host]
    for lens in LENSES:
        for name, infix in FILTERS:
            hits[(host, lens, name)] = int(r[f"{lens}_{infix}diagnostic_hits_bacteria_only"])
        # The strict filter removes a superset of what the commensal one removes.
        if hits[(host, lens, "strict")] > hits[(host, lens, "commensal")]:
            sys.exit(f"{host} {lens}: strict hits exceed commensal hits, the filters are not nested")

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

header = ["host_group", "animals_n", "bins_509"]
for lens in LENSES:
    for name, _ in FILTERS:
        header += [f"{lens}_hits_{name}", f"{lens}_share_{name}_pct"]
header += ["distinct_genes_contig", "distinct_genes_bin_509"] + [f"bins_flagged_{lens}" for lens in LENSES]

with open(OUT, "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    for key, label in HOSTS + [(None, ALL)]:
        keys = [key] if key else [k for k, _ in HOSTS]
        row = [label, sum(n_animals[k] for k in keys), sum(n_bins[k] for k in keys)]
        cells = {}
        for name, _ in FILTERS:
            total = sum(hits[(k, lens, name)] for k in keys for lens in LENSES)
            shares = []
            for lens in LENSES:
                n = sum(hits[(k, lens, name)] for k in keys)
                cells[(lens, name)] = (n, pct(n, total))
                shares.append(float(pct(n, total)))
            if total and abs(sum(shares) - 100.0) > 0.11:
                sys.exit(f"{label} {name}: the three shares do not sum to 100 %: {shares}")
        for lens in LENSES:
            for name, _ in FILTERS:
                row += list(cells[(lens, name)])
        row += [len(set().union(*(genes[(k, "contigs")] for k in keys))),
                len(set().union(*(genes[(k, "bins")] for k in keys)))]
        row += [f"{sum(flagged[(k, lens)] for k in keys)}" for lens in LENSES]
        w.writerow(row)

print(f"animals {n_animals}, bins {dict(n_bins)}")
print(open(OUT).read())

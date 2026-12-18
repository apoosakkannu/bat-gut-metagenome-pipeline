"""Table 6: the host lens by host group, the 60 animals only (the two blanks are left out).

Rows: mallard, Nathusius' bat, blackbird, wood pigeon, all animals. Columns:
- the human, animal and plant lens shares among the diagnostic PHI-base contig hits;
- distinct diagnostic PHI-base genes at contig and at bin level;
- how many bins are flagged for each of the three lenses.

Everything is read off the Stage 3f host-lens tables (`results/stage3f_virulence_lens`, target `virulence_lens`);
no hit is re-called and no label is re-derived. Two scopes apply throughout and both are the ones the request asked
for: the **bacteria-only** contig filter (every `<column>_bacteria_only` twin, Kraken2-eukaryotic / archaeal / viral
contigs dropped) and the **analysis-set bins** (the 517 high- and medium-quality refined bins, which is what the
lens bin table holds).

Three things to read carefully, all of them documented in `results/stage3f_virulence_lens/README.md`:

1. **Each lens brings its own filter, so the three shares do not sum to 100 %.** A PHI-base protein is diagnostic
   when it has no gut-relative homolog at >= 70 % identity, but the reference set differs per lens
   (`virulence_lens.lens_filter`): `plant` reads the `all` filter (six proteomes), `human` and `animal` the
   `commensal` one (the three commensal gut relatives only), because three of the six are themselves enteric
   pathogens and would delete exactly the genes the human and animal lenses exist to show. Each share is therefore
   that lens's hits over its own filter's diagnostic total, and the two denominators are different. They are not
   parts of one whole and must never be added.
2. **The gene columns are over bacterial source organisms only**; the share columns are over all PHI-base source
   organisms. PHI-base also holds fungal and oomycete pathogens' genes, and the distinct-gene counts exist only in
   the `bacterial_` scope. The headers say so.
3. **The label describes the PHI-base reference entry, not the sample.** A plant-lens hit means the matched protein
   was characterised in a plant pathogen; it is not evidence that a plant pathogen is in that bird or bat. The bin
   flag is a shortlist of bins that both look like an organism of a lens (Kraken2 majority genus) and carry at
   least `bin_flag.min_diagnostic_hits` diagnostic hits of it — still a shortlist, not a presence call.

A gene is a PHI-base gene name, counted once per host group however many contigs or bins carry it; a gene at bin
level is one whose hit sits on a contig an analysis-set bin took up. The all-animals row is the union of the four
groups' genes and the pooled hit counts, never a sum of the four shares.

The script checks its contig-level gene union against `phibase_bacterial_diagnostic_gene_names_bacteria_only` of the
host-group table and its per-lens shares against the table's own `_pct` columns, so the row-level and the aggregate
source agree before anything is written.

usage: make_table6.py <by_host_group.tsv> <by_sample.tsv> <by_bin.tsv> <contigs.tsv> <lens_filter json> <out tsv>
"""
import csv
import json
import sys
from collections import defaultdict

GROUPS, SAMPLES, BINS, CONTIGS, LENS_FILTER, OUT = sys.argv[1:7]
# Lens -> display label, in the order the table shows them.
LENSES = [("human", "Human"), ("animal", "Animal"), ("plant", "Plant")]
# Host group as the lens tables spell it -> the manuscript label, in Table 4's order.
HOSTS = [("Mallard", "Mallard"), ("Nathusius bat", "Nathusius' bat"), ("Black bird", "Blackbird"),
         ("Wood pigeon", "Wood pigeon")]
ALL = "All animals"


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def pct(hits, total):
    return f"{100 * hits / total:.1f}" if total else "0.0"


lens_filter = json.loads(LENS_FILTER)
unknown = {lens: lens_filter.get(lens) for lens, _ in LENSES if lens_filter.get(lens) not in ("all", "commensal")}
if unknown:
    sys.exit(f"lens_filter must be all|commensal per lens: {unknown}")
# The column infix of each filter: the `all` filter is the bare `diagnostic`, the commensal one its own prefix.
infix = {lens: "" if lens_filter[lens] == "all" else "commensal_" for lens, _ in LENSES}

group_rows = {r["host_group"]: r for r in rd(GROUPS)}
missing = [h for h, _ in HOSTS if h not in group_rows]
if missing:
    sys.exit(f"host groups missing from the lens table: {missing}")

# Diagnostic hits and their denominators per group, each lens under its own filter.
hits = defaultdict(int)
total = defaultdict(int)
for host, _ in HOSTS:
    r = group_rows[host]
    for lens, _ in LENSES:
        hits[(host, lens)] = int(r[f"{lens}_{infix[lens]}diagnostic_hits_bacteria_only"])
        total[(host, lens)] = int(r[f"phibase_{infix[lens]}diagnostic_hits_bacteria_only"])
        want = r[f"{lens}_{infix[lens]}diagnostic_pct_bacteria_only"]
        got = pct(hits[(host, lens)], total[(host, lens)])
        if got != want:
            sys.exit(f"{host} {lens}: recomputed share {got} != table column {want}")

host_of = {r["run_accession"]: r["host_group_bacteria_only"] for r in rd(SAMPLES)}

# Distinct diagnostic gene names per group, over all contigs and over the binned ones.
genes = defaultdict(set)
for r in rd(CONTIGS):
    host = host_of[r["run_accession"]]
    names = {g for g in r["phibase_bacterial_diagnostic_gene_names_bacteria_only"].split(";") if g}
    genes[(host, "contigs")] |= names
    if r["bin_bacteria_only"]:
        genes[(host, "bins")] |= names
for host, _ in HOSTS:
    want = int(group_rows[host]["phibase_bacterial_diagnostic_gene_names_bacteria_only"])
    if len(genes[(host, "contigs")]) != want:
        sys.exit(f"{host}: contig gene union {len(genes[(host, 'contigs')])} != host-group column {want}")

# Bins per group, and how many of them the flag names for each lens.
n_bins = defaultdict(int)
flagged = defaultdict(int)
for r in rd(BINS):
    host = r["host_group_bacteria_only"]
    n_bins[host] += 1
    for lens in r["lens_flag_bacteria_only"].split(";"):
        if lens:
            flagged[(host, lens)] += 1
if sum(n_bins.values()) != 517:
    sys.exit(f"expected the 517 analysis-set bins, found {sum(n_bins.values())}")

n_animals = {host: int(group_rows[host]["samples_bacteria_only"]) for host, _ in HOSTS}
if sum(n_animals.values()) != 60:
    sys.exit(f"expected 60 animals, found {sum(n_animals.values())}")

C = "contigs of the 60 assemblies, bacteria-only"
B = f"{sum(n_bins.values())} high- and medium-quality bins of the 60 animals"
FILT = {lens: f"% of the group's {lens_filter[lens]}-filter diagnostic hits" for lens, _ in LENSES}
cols = [(f"{label} lens share of diagnostic hits, contigs ({FILT[lens]})", "share", lens) for lens, label in LENSES]
cols += [
    (f"Distinct diagnostic genes, contigs ({C}; PHI-base bacterial source)", "genes", "contigs"),
    (f"Distinct diagnostic genes, bins ({B}; PHI-base bacterial source)", "genes", "bins"),
]
cols += [(f"Bins flagged {label.lower()} lens (n of the group's bins)", "flag", lens) for lens, label in LENSES]

with open(OUT, "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["Host group", "Animals (n)", "Bins (n)"] + [c[0] for c in cols])
    for key, label in HOSTS + [(None, ALL)]:
        keys = [key] if key else [k for k, _ in HOSTS]
        row = [label, sum(n_animals[k] for k in keys), sum(n_bins[k] for k in keys)]
        for _, kind, what in cols:
            if kind == "share":
                row.append(pct(sum(hits[(k, what)] for k in keys), sum(total[(k, what)] for k in keys)))
            elif kind == "genes":
                row.append(len(set().union(*(genes[(k, what)] for k in keys))))
            else:
                row.append(f"{sum(flagged[(k, what)] for k in keys)}/{row[2]}")
        w.writerow(row)

print(f"animals {n_animals}, bins {dict(n_bins)}")
print("filter per lens:", {lens: lens_filter[lens] for lens, _ in LENSES})
print("flagged bins:", {f"{h}:{lens}": n for (h, lens), n in sorted(flagged.items())})
print(open(OUT).read())

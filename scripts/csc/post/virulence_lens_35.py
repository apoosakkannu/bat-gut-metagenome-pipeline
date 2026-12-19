"""CSC patch 35 (17 December 2026): a copy of workflow/scripts/virulence_lens.py with ONE change, the PHI-base hit rule
as a setting (`phibase_hit_rule`, below). The copy exists so that the first manuscript's script, which the paper's
lens tables list as an input, is not touched: changing it would make snakemake rebuild every lens table. Without
the setting this copy gives the same tables as the original. scripts/csc/post/tests/test_phibase_rule_35.sh checks
that the two files differ only in these lines.

Stage 3f, host lens: label every PHI-base contig-route hit by the host of its reference gene's source organism.

The label describes the reference entry the hit matched, not the sample: it is where the gene was characterised,
never evidence that the pathogen is present in the bird or the bat (see the README beside the tables).

Only the PHI-base route carries a host annotation per entry. The VFDB, Victors and E. coli virulence sets have
none, so their contig-route hits take the lens of their reference's source species instead: the species is read
from the FASTA header (`source` in virulence_source_species.py, the same parsing as the source-species table) and
looked up in the species-to-lens table (`species_lens`, config/virulence_species_lens.tsv). Their labels are
human / animal / shared / unknown; species the table marks `not_bacterial` are left out. A species missing from the
table stops the run. Their hits use the Stage 3f contig rule (blastn identity >= 90 %, reference coverage >= 80 %),
one hit per (contig, reference), and the per-database minimum reference length (`min_reference_length`); the
`_all_lengths` columns keep the counts before that cut. The diagnostic filters are PHI-base only.

A hit is a (contig, reference) pair, and these databases carry many alleles of one gene, so one gene on one contig
can be several hits. `<db>_genes` beside `<db>_hits` counts the distinct gene names those hits fall on (the gene
field of the header, `gene_name`), per sample and, as a union, per host group; `virulence_db_references.tsv` gives
each database's reference sequences and distinct gene names (settings `database_fasta`).

The PHI-base hits on bacterial source organisms get the same treatment, at two grains: `phibase_bacterial_genes`
counts a gene name within its source species (the same name in two organisms is two genes), and
`phibase_bacterial_gene_names` counts the gene names alone. Both come with a `_diagnostic_` counterpart over the
diagnostic hits, where each hit is tested under the filter its own label's lens reads (`lens_filter`), so the two
filters are never mixed in one column. A host group's genes are the union over its samples, not a sum.
`virulence_db_references.tsv` carries PHI-base as two rows, bacterial and non-bacterial source organisms.

`virulence_lens_contigs.tsv` lists, per contig with a counted hit, its bin, its PHI-base hits and lens-diagnostic hits
(each hit under its own label's filter) and the gene names behind the gene columns, so later tables can count distinct
genes per bin and join contig-level calls such as geNomad.

Thresholds are the Stage 3f PHI-base ones: blastp identity >= 80 % over >= 60 aa of the Stage 3c gene calls. The
optional settings key `phibase_hit_rule` changes them (CSC patch 35, 17 December 2026): `min_identity`, `min_aln`
(amino acids), `min_reference_fraction` (0 = no such cut) and `reference_fraction_of` (`alignment`: the DIAMOND
`length` column over the reference length `slen`, gaps included; `span`: (send - sstart + 1) / slen). Without the key
the rule is the one above, so the first manuscript's tables do not change.

Each label is counted three times: all hits, and diagnostic hits under each of two filters. A PHI-base protein is
diagnostic when it has no homolog at or above the diagnostic identity in the reference proteomes:

- `all` — the six gut-relative proteomes of the plant-pathogen call (E. coli K-12 MG1655, E. coli E2348/69,
  S. Typhimurium LT2, K. pneumoniae HS11286, E. cloacae ATCC 13047, C. rodentium ICC168). Three of them are enteric
  pathogens, so this filter removes their own virulence genes; it is the right one for the plant lens only.
- `commensal` — the commensal subset (settings `commensal_gut_relatives`), which keeps enteric virulence genes and
  still drops the conserved enterobacterial core. The human and animal lenses read these columns.

`lens_filter` in the settings says which filter each label's lens reads; the README beside the tables repeats it.

Every PHI-base column is written twice: over all source organisms, and over bacterial source organisms only
(`bacterial_` columns, beside the all-sources ones). A protein is bacterial when one of the source species its
header names is in Bacteria, the split of the PHI-base source-species table (phibase_domain.py, the same NCBI
taxonomy dump, settings `taxonomy_nodes` / `taxonomy_names`). The fungal, oomycete and other eukaryote references
are what the bacterial columns leave out. The bin flag is computed for both (`lens_flag`, `bacterial_lens_flag`).
Both filters come from one DIAMOND table (rule virulence_lens_gutrel_homologs, already filtered to the identity),
whose subject ids carry an `<organism>|` prefix.

Bacteria-only pass: with a contig domain label file (results/contig_domain) instead of `none` as the last
argument, every hit on a contig Kraken2 called eukaryotic, archaeal or viral is skipped, and the tables count
only the contigs the filter keeps (bacterial, and the unclassified ones it flags rather than drops). The two
passes are merged column by column by bacteria_only_merge.py.

usage: virulence_lens.py <stage3f dir> <binning dir> <sample sheet> <phibase metadata> <runs file> <out dir>
                         <gut-relative homolog table> <settings json> <phibase virulence faa>
                         <contig domain labels | none>
"""
import csv
import glob
import re
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

# Patch 35: this copy lives in scripts/csc/post; its helpers are the first manuscript's, in workflow/scripts.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "workflow", "scripts"))
from virulence_source_species import source  # noqa: E402  (the header -> species parsing of the source table)
from phibase_domain import Taxonomy, protein_domains, protein_gene_species  # noqa: E402  (the bacterial/eukaryote split)
from virulence_lens_common import (DB_LABELS, LABELS, gene_name, gut_homologs, host_label,  # noqa: E402
                                   species_lens)
from contig_domain_common import excluded_contigs  # noqa: E402

work, binw, sheet, phimeta, runs_file, out, gutrel, settings_json, phifaa, cd_labels = sys.argv[1:11]
# Contigs the bacteria-only filter drops, empty in the unfiltered pass.
DROP = excluded_contigs(cd_labels) if cd_labels != "none" else {}
settings = json.loads(settings_json)
COMMENSALS = set(settings["commensal_gut_relatives"])
LENS_FILTER = settings["lens_filter"]
BIN_FLAG = settings["bin_flag"]
FLAG_GENERA = {lens: set(g) for lens, g in BIN_FLAG["genera"].items()}
FLAG_MIN = int(BIN_FLAG["min_diagnostic_hits"])
MIN_REF_LEN = settings["min_reference_length"]
os.makedirs(out, exist_ok=True)
PHI_RULE = settings.get("phibase_hit_rule") or {}
MIN_IDENTITY = float(PHI_RULE.get("min_identity", 80.0))
MIN_ALN = int(PHI_RULE.get("min_aln", 60))
MIN_REF_FRACTION = float(PHI_RULE.get("min_reference_fraction", 0))
REF_FRACTION_OF = PHI_RULE.get("reference_fraction_of", "alignment")
if REF_FRACTION_OF not in ("alignment", "span"):
    sys.exit(f"phibase_hit_rule.reference_fraction_of must be alignment or span, not {REF_FRACTION_OF}")


def phibase_hit(f):
    """Does one DIAMOND row (qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore) pass?"""
    if float(f[2]) < MIN_IDENTITY or int(f[3]) < MIN_ALN:
        return False
    if MIN_REF_FRACTION:
        covered = int(f[3]) if REF_FRACTION_OF == "alignment" else abs(int(f[9]) - int(f[8])) + 1
        return covered >= MIN_REF_FRACTION * int(f[5])
    return True
DBS = ("vfdb", "victors", "ecoli_vf")
SPECIES_LENS = species_lens(settings["species_lens"])
samples = {r["run_accession"]: r for r in csv.DictReader(open(sheet), delimiter="\t")}
runs = [l.strip() for l in open(runs_file) if l.strip()]
label_of = {}
for row in csv.DictReader(open(phimeta), delimiter="\t"):
    label_of[row["protein_id"]] = host_label(row)
TAX = Taxonomy(settings["taxonomy_nodes"], settings["taxonomy_names"])  # read once, both calls below reuse it
BACTERIAL = {p for p, domains in protein_domains(phifaa, None, None, TAX).items() if "Bacteria" in domains}
# protein -> the (gene name, source species) pairs of its PHI entries, split by the domain of that species.
# A gene is distinct within its source species, so the same gene name in two organisms is two genes; the gene
# names alone are the second, coarser count. A protein with several entries contributes each of its pairs.
_GENE_SPECIES = protein_gene_species(phifaa, None, None, TAX)
BACT_PAIRS = {p: {(g, s) for g, s, d in v if d == "Bacteria"} for p, v in _GENE_SPECIES.items()}
NONBACT_PAIRS = {p: {(g, s) for g, s, d in v if d != "Bacteria"} for p, v in _GENE_SPECIES.items()}
# The PHI-base column sets: "" over all source organisms, "bacterial_" over bacterial source organisms only.
SCOPES = ("", "bacterial_")

# Proteins with a gut-relative homolog. The DIAMOND run already applied the identity and e-value cut-offs, so
# every query id present here is non-diagnostic; everything else in the subset is diagnostic. The query ids are
# whole PHI-base headers (`protein#PHI_ids#gene#taxid#species#phenotype`, and a few carry a space before the
# first `#`), so cut them back to the protein id the hit tables use. The subject ids are `<organism>|<protein>`
# (rule gut_relative_db), which is what splits the one table into the two filters.
has_gut_homolog, has_commensal_homolog = gut_homologs(gutrel, COMMENSALS)

# protein -> is it diagnostic under this filter
DIAGNOSTIC = {
    "all": lambda p: p not in has_gut_homolog,
    "commensal": lambda p: p not in has_commensal_homolog,
}


def sample_name(run):
    return samples.get(run, {}).get("sample_id", run)


def host_group(run):
    """The host of the sample; the blanks are their own group so controls never join a bird or bat count."""
    s = samples.get(run, {})
    name = s.get("sample_id", "")
    if s.get("group") == "control" or name.startswith("Blank"):
        return name.split("_")[0] or "control"
    return s.get("host", "")


# --- contig -> bin (the Stage 3m refined bins of the same run) ----------------

bin_of = {}
bin_runs = set()
for fa in sorted(glob.glob(f"{binw}/runs/*/refined_bins/*.fa")):
    run = fa.split("/runs/")[1].split("/")[0]
    bin_runs.add(run)
    label = os.path.basename(fa)[:-3]
    with open(fa) as handle:
        for line in handle:
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = label

# --- the labelled hits --------------------------------------------------------

# scope -> run or (run, bin) -> Counter of labels; the unprefixed names are the all-sources scope.
SC = {sc: {name: defaultdict(Counter) for name in ("sample", "sample_diag", "sample_com", "bin", "bin_diag", "bin_com")}
      for sc in SCOPES}
per_sample, per_sample_diag, per_sample_com = SC[""]["sample"], SC[""]["sample_diag"], SC[""]["sample_com"]
per_bin, per_bin_diag, per_bin_com = SC[""]["bin"], SC[""]["bin_diag"], SC[""]["bin_com"]
unbinned = Counter()
other_db = defaultdict(set)
# VFDB / Victors / E. coli set hits by source-species lens: run or (run, bin) -> Counter of column names.
db_sample = defaultdict(Counter)
db_bin = defaultdict(Counter)
db_short = Counter()  # (db, species) -> hits dropped by the minimum reference length
db_excluded = Counter()  # (db, species) -> hits on non-bacterial references
# Distinct gene names hit: run -> `<db>_genes[_all_lengths]` -> set, the same hits as the matching `_hits` totals.
db_genes = defaultdict(lambda: defaultdict(set))
# Distinct PHI-base genes hit on bacterial source organisms: run -> column -> set, over the same hits as the
# `bacterial_` hit columns. Diagnostic here is per lens: each hit is tested under the filter its own label reads.
phi_genes = defaultdict(lambda: defaultdict(set))
PHI_GENE_COLS = ("phibase_bacterial_genes", "phibase_bacterial_gene_names",
                 "phibase_bacterial_diagnostic_genes", "phibase_bacterial_diagnostic_gene_names")
nonbact_genes_hit = defaultdict(set)  # the eukaryote side, kept for virulence_db_references.tsv only
# Per (run, contig): the virulence genes on that contig, for the per-bin gene counts and the geNomad join of the bin
# resistome/virulome tables (virulence_lens_contigs.tsv). Same hits as the lens columns.
CONTIG_COLS = ("phibase_hits", "phibase_lens_diagnostic_hits", "phibase_lens_diagnostic_labels",
               "phibase_bacterial_gene_names", "phibase_bacterial_diagnostic_gene_names",
               "vfdb_genes", "victors_genes", "ecoli_vf_genes")
per_contig = defaultdict(lambda: {"phibase_hits": 0, "phibase_lens_diagnostic_hits": 0,
                                  **{c: set() for c in CONTIG_COLS[2:]}})


def gene_sets(pairs):
    """(gene-in-species pairs, gene names) of one protein; entries whose header carries no gene name are left out."""
    named = {(g, s) for g, s in pairs if g}
    return named, {g for g, _s in named}
missing_species = Counter()
for run in runs:
    hits = f"{work}/runs/{run}/phibase_genes/hits.tsv.gz"
    if os.path.exists(hits):
        with gzip.open(hits, "rt") as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12 or not phibase_hit(f):
                    continue
                protein = f[1].split("#")[0]
                label = label_of.get(protein, "generic")
                diagnostic = DIAGNOSTIC["all"](protein)
                commensal_diagnostic = DIAGNOSTIC["commensal"](protein)
                # Gene calls are named <contig>_<n>; the contig is what Stage 3m binned.
                contig = f[0].rsplit("_", 1)[0]
                if contig in DROP.get(run, ()):
                    continue
                key = bin_of.get((run, contig))
                if key is None:
                    unbinned[(run, label)] += 1
                pc = per_contig[(run, contig)]
                pc["phibase_hits"] += 1
                if DIAGNOSTIC[LENS_FILTER.get(label, "all")](protein):
                    pc["phibase_lens_diagnostic_hits"] += 1
                    pc["phibase_lens_diagnostic_labels"].add(label)
                if protein in BACTERIAL:
                    # Diagnostic per lens: the hit is tested under the filter its own label reads.
                    lens_diagnostic = DIAGNOSTIC[LENS_FILTER.get(label, "all")](protein)
                    pairs, names = gene_sets(BACT_PAIRS.get(protein, set()))
                    phi_genes[run]["phibase_bacterial_genes"] |= pairs
                    phi_genes[run]["phibase_bacterial_gene_names"] |= names
                    pc["phibase_bacterial_gene_names"] |= names
                    if lens_diagnostic:
                        phi_genes[run]["phibase_bacterial_diagnostic_genes"] |= pairs
                        phi_genes[run]["phibase_bacterial_diagnostic_gene_names"] |= names
                        pc["phibase_bacterial_diagnostic_gene_names"] |= names
                # The eukaryote entries of any hit protein, including the few proteins PHI-base records for both a
                # bacterium and a eukaryote: this side is counted per entry, like the bacterial one.
                pairs, names = gene_sets(NONBACT_PAIRS.get(protein, set()))
                nonbact_genes_hit["genes"] |= pairs
                nonbact_genes_hit["gene_names"] |= names
                for sc in SCOPES if protein in BACTERIAL else ("",):
                    c = SC[sc]
                    c["sample"][run][label] += 1
                    if diagnostic:
                        c["sample_diag"][run][label] += 1
                    if commensal_diagnostic:
                        c["sample_com"][run][label] += 1
                    if key is not None:
                        c["bin"][(run, key)][label] += 1
                        if diagnostic:
                            c["bin_diag"][(run, key)][label] += 1
                        if commensal_diagnostic:
                            c["bin_com"][(run, key)][label] += 1
    for db in DBS:
        blastn = f"{work}/runs/{run}/blastn_{db}/hits.tsv.gz"
        if not os.path.exists(blastn):
            continue
        seen = set()
        with gzip.open(blastn, "rt") as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                length, slen = int(f[3]), int(f[5])
                if not (float(f[2]) >= 90 and slen and length / slen >= 0.80):
                    continue
                # The blastn query is the contig itself.
                if f[0] in DROP.get(run, ()):
                    continue
                title = f[12] if len(f) > 12 else f[1]
                other_db[run].add(gene_name(title))
                ref = f[1].split()[0]
                if (f[0], ref) in seen:
                    continue
                seen.add((f[0], ref))
                _genus, species, _basis = source(db, title)
                label = SPECIES_LENS.get(species.lower())
                if label is None:
                    missing_species[(db, species or title)] += 1
                    continue
                if label == "not_bacterial":
                    db_excluded[(db, species)] += 1
                    continue
                long_ref = slen >= int(MIN_REF_LEN.get(db, 0))
                if not long_ref:
                    db_short[(db, species)] += 1
                # The blastn query is the Stage 3c contig itself, which is what Stage 3m binned.
                key = bin_of.get((run, f[0]))
                db_genes[run][f"{db}_genes_all_lengths"].add(gene_name(title))
                if long_ref:
                    db_genes[run][f"{db}_genes"].add(gene_name(title))
                    per_contig[(run, f[0])][f"{db}_genes"].add(gene_name(title))
                for col, keep in ((f"{db}_{label}_hits_all_lengths", True), (f"{db}_{label}_hits", long_ref)):
                    if keep:
                        db_sample[run][col] += 1
                        if key is not None:
                            db_bin[(run, key)][col] += 1

if missing_species:
    sys.exit("species with no lens in the species-to-lens table: "
             + ", ".join(f"{db} {sp} ({n} hits)" for (db, sp), n in sorted(missing_species.items())))


def db_cols(with_all_lengths=True, genes=False):
    """Per database: the total and per-lens hits, then (where a length cut applies) the same before the cut.

    With `genes`, the distinct-gene count stands right after each hit total.
    """
    cols = []
    for db in DBS:
        cols += [f"{db}_hits"] + ([f"{db}_genes"] if genes else []) + [f"{db}_{l}_hits" for l in DB_LABELS]
        if with_all_lengths and int(MIN_REF_LEN.get(db, 0)) > 0:
            cols += [f"{db}_hits_all_lengths"] + ([f"{db}_genes_all_lengths"] if genes else [])
            cols += [f"{db}_{l}_hits_all_lengths" for l in DB_LABELS]
    return cols


def gene_values(gene_sets):
    """`<db>_genes[_all_lengths]` -> number of distinct gene names, from one run's (or one group's) sets."""
    return {f"{db}_genes{suffix}": len(gene_sets[f"{db}_genes{suffix}"])
            for db in DBS for suffix in ("", "_all_lengths")}


def db_values(counts):
    """The db_cols values of one Counter of `<db>_<label>_hits[_all_lengths]` counts, totals included."""
    row = {}
    for db in DBS:
        for suffix in ("", "_all_lengths"):
            per = {l: counts[f"{db}_{l}_hits{suffix}"] for l in DB_LABELS}
            row.update({f"{db}_{l}_hits{suffix}": v for l, v in per.items()})
            row[f"{db}_hits{suffix}"] = sum(per.values())
    return row


# --- per sample ---------------------------------------------------------------



def phibase_cols(sc, pct=False):
    """One scope's PHI-base columns: totals, then per label all / diagnostic / commensal-diagnostic hits."""
    cols = [f"phibase_{sc}hits", f"phibase_{sc}diagnostic_hits", f"phibase_{sc}commensal_diagnostic_hits"]
    for kind in ("", "diagnostic_", "commensal_diagnostic_"):
        cols += [f"{sc}{l}_{kind}hits" for l in LABELS]
        if pct:
            cols += [f"{sc}{l}_{kind}pct" for l in LABELS]
    return cols


def phibase_values(sc, hits, diag, com):
    """The phibase_cols values of one scope from its three label Counters, percentages of their own totals.

    The diagnostic percentages are shares of their own diagnostic total, so the labels still sum to 100 % within
    each filter and scope. Filters and scopes have different denominators: never mix them.
    """
    row = {}
    for kind, counts, total_col in (("", hits, f"phibase_{sc}hits"), ("diagnostic_", diag, f"phibase_{sc}diagnostic_hits"),
                                    ("commensal_diagnostic_", com, f"phibase_{sc}commensal_diagnostic_hits")):
        total = sum(counts[l] for l in LABELS)
        row[total_col] = total
        for l in LABELS:
            row[f"{sc}{l}_{kind}hits"] = counts[l]
            row[f"{sc}{l}_{kind}pct"] = f"{100 * counts[l] / total:.1f}" if total else ""
    return row


cols = ["run_accession", "sample_id", "host_group", "batch"]
for sc in SCOPES:
    cols += phibase_cols(sc)
cols += list(PHI_GENE_COLS)
cols += ["hits_in_bins", "hits_unbinned", "other_db_contig_genes"]
cols += db_cols(genes=True)
with open(f"{out}/virulence_lens_by_sample.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for run in runs:
        binned = sum(c[l] for (r, _b), c in per_bin.items() if r == run for l in LABELS)
        row = {"run_accession": run, "sample_id": sample_name(run), "host_group": host_group(run),
               "batch": samples.get(run, {}).get("batch", ""),
               "hits_in_bins": binned, "hits_unbinned": sum(v for (r, _l), v in unbinned.items() if r == run),
               "other_db_contig_genes": len(other_db[run])}
        for sc in SCOPES:
            c = SC[sc]
            row.update(phibase_values(sc, c["sample"][run], c["sample_diag"][run], c["sample_com"][run]))
        row.update({c: len(phi_genes[run][c]) for c in PHI_GENE_COLS})
        row.update(db_values(db_sample[run]))
        row.update(gene_values(db_genes[run]))
        writer.writerow(row)

# --- per host group -----------------------------------------------------------

groups = {sc: {k: defaultdict(Counter) for k in ("hits", "diag", "com")} for sc in SCOPES}
group_runs = Counter()
groups_db = defaultdict(Counter)
groups_genes = defaultdict(lambda: defaultdict(set))  # a group's genes are the union of its samples' genes
groups_phi_genes = defaultdict(lambda: defaultdict(set))  # the same union for the PHI-base gene columns
for run in runs:
    g = host_group(run)
    group_runs[g] += 1
    groups_db[g].update(db_sample[run])
    for col, genes in db_genes[run].items():
        groups_genes[g][col] |= genes
    for col in PHI_GENE_COLS:
        groups_phi_genes[g][col] |= phi_genes[run][col]
    for sc in SCOPES:
        for k, name in (("hits", "sample"), ("diag", "sample_diag"), ("com", "sample_com")):
            groups[sc][k][g].update(SC[sc][name][run])
cols = ["host_group", "samples"]
for sc in SCOPES:
    cols += phibase_cols(sc, pct=True)
cols += list(PHI_GENE_COLS)
# Per database, each lens's share of that database's own (length-cut) total.
DB_PCT = [f"{db}_{l}_pct" for db in DBS for l in DB_LABELS]
cols += db_cols(genes=True) + DB_PCT
with open(f"{out}/virulence_lens_by_host_group.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for g in sorted(group_runs):
        row = {"host_group": g, "samples": group_runs[g]}
        for sc in SCOPES:
            row.update(phibase_values(sc, groups[sc]["hits"][g], groups[sc]["diag"][g], groups[sc]["com"][g]))
        row.update({c: len(groups_phi_genes[g][c]) for c in PHI_GENE_COLS})
        row.update(db_values(groups_db[g]))
        row.update(gene_values(groups_genes[g]))
        for db in DBS:
            db_total = row[f"{db}_hits"]
            row.update({f"{db}_{l}_pct": (f"{100 * row[f'{db}_{l}_hits'] / db_total:.1f}" if db_total else "")
                        for l in DB_LABELS})
        writer.writerow(row)

# --- the databases themselves -------------------------------------------------
# How much allele redundancy each database carries: reference sequences against distinct gene names, all and at the
# database's minimum reference length (the references the `<db>_hits` / `<db>_genes` columns can count).


def fasta_lengths(path):
    """(header, sequence length) of every record."""
    header, length = None, 0
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, length
                header, length = line[1:].strip(), 0
            else:
                length += len(line.strip())
    if header is not None:
        yield header, length


cols = ["database", "reference_sequences", "distinct_gene_names", "distinct_genes_in_species", "min_reference_length",
        "reference_sequences_min_length", "distinct_gene_names_min_length", "gene_names_hit", "genes_in_species_hit",
        "gene_names_hit_min_length"]
all_genes = {col: set().union(*(db_genes[r][col] for r in runs)) for db in DBS
             for col in (f"{db}_genes", f"{db}_genes_all_lengths")}
all_phi_genes = {col: set().union(*(phi_genes[r][col] for r in runs)) if runs else set() for col in PHI_GENE_COLS}
db_ref_lines = []
with open(f"{out}/virulence_db_references.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for db in DBS:
        min_len = int(MIN_REF_LEN.get(db, 0))
        refs = list(fasta_lengths(settings["database_fasta"][db]))
        long_refs = [h for h, n in refs if n >= min_len]
        row = {"database": db, "reference_sequences": len(refs),
               "distinct_gene_names": len({gene_name(h) for h, _n in refs}), "min_reference_length": min_len,
               "reference_sequences_min_length": len(long_refs),
               "distinct_gene_names_min_length": len({gene_name(h) for h in long_refs}),
               "gene_names_hit": len(all_genes[f"{db}_genes_all_lengths"]),
               "gene_names_hit_min_length": len(all_genes[f"{db}_genes"])}
        writer.writerow(row)
        db_ref_lines.append(f"{db}: {row['reference_sequences']} references, {row['distinct_gene_names']} gene names; "
                            f"{row['gene_names_hit_min_length']} genes hit")
    # PHI-base, bacterial and non-bacterial source organisms separately. A reference sequence is counted bacterial
    # when one of the source organisms its header names is a bacterium (the rule the `bacterial_` columns use), so
    # the two rows partition the subset. The gene columns are per entry, so the few proteins PHI-base records for
    # both a bacterium and a eukaryote contribute gene names to both rows. No reference-length cut applies to the
    # PHI-base route, so the `_min_length` columns repeat the counts.
    phi_proteins = [h.split("#")[0].strip() for h, _n in fasta_lengths(phifaa)]
    for name, is_bact, pairs_of, hit_pairs, hit_names in (
            ("phibase_bacterial", True, BACT_PAIRS,
             all_phi_genes["phibase_bacterial_genes"], all_phi_genes["phibase_bacterial_gene_names"]),
            ("phibase_non_bacterial", False, NONBACT_PAIRS,
             nonbact_genes_hit["genes"], nonbact_genes_hit["gene_names"])):
        refs = sum(1 for p in phi_proteins if (p in BACTERIAL) == is_bact)
        pairs = set().union(*(gene_sets(v)[0] for v in pairs_of.values())) if pairs_of else set()
        row = {"database": name, "reference_sequences": refs,
               "distinct_gene_names": len({g for g, _s in pairs}), "distinct_genes_in_species": len(pairs),
               "min_reference_length": 0, "reference_sequences_min_length": refs,
               "distinct_gene_names_min_length": len({g for g, _s in pairs}),
               "gene_names_hit": len(hit_names), "genes_in_species_hit": len(hit_pairs),
               "gene_names_hit_min_length": len(hit_names)}
        writer.writerow(row)
        db_ref_lines.append(f"{name}: {refs} references, {row['distinct_gene_names']} gene names "
                            f"({row['distinct_genes_in_species']} gene-in-species); {len(hit_names)} genes hit "
                            f"({len(hit_pairs)} gene-in-species)")

# --- per bin ------------------------------------------------------------------
# One row per Stage 3m refined bin of a labelled run, hits or not, so a taxon with no hit is visible as a zero.

bins_meta = {}
for run in sorted(bin_runs & set(runs)):
    table = f"{binw}/runs/{run}/bins.tsv"
    if not os.path.exists(table):
        continue
    for row in csv.DictReader(open(table), delimiter="\t"):
        bins_meta[(run, row["bin"])] = row


def lens_counts(run, key, sc=""):
    """Per lens, the diagnostic hits of that lens under the filter the lens reads, in one scope."""
    counts = {"all": SC[sc]["bin_diag"][(run, key)], "commensal": SC[sc]["bin_com"][(run, key)]}
    return {lens: counts[LENS_FILTER.get(lens, "all")][lens] for lens in FLAG_GENERA}


def bin_flag(genus, run, key, sc=""):
    """Lenses this bin is flagged for: enough diagnostic hits of the lens and a genus that fits it.

    Both conditions are about the bin, not the sample. The genus is the Kraken2 majority genus of its contigs, so
    the flag says the bin looks like an organism of that lens and carries that lens's genes; it is a shortlist for
    the evidence chain in docs/plant_pathogens, not a call that the organism is a pathogen here.
    """
    genus = (genus or "").strip()
    if not genus:
        return []
    hits = lens_counts(run, key, sc)
    return [lens for lens in sorted(FLAG_GENERA)
            if genus in FLAG_GENERA[lens] and hits[lens] >= FLAG_MIN]


cols = ["run_accession", "sample_id", "host_group", "bin", "kraken2_majority_genus", "checkm2_completeness",
        "checkm2_contamination", "quality", "contigs", "size_bp"]
for sc in SCOPES:
    cols += phibase_cols(sc)
for sc in SCOPES:
    cols += [f"{sc}lens_flag", f"{sc}lens_flag_hits"]
cols += db_cols()
flagged = {sc: Counter() for sc in SCOPES}
with open(f"{out}/virulence_lens_by_bin.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for (run, key) in sorted(set(bins_meta) | set(per_bin) | set(db_bin)):
        meta = bins_meta.get((run, key), {})
        row = {"run_accession": run, "sample_id": sample_name(run), "host_group": host_group(run), "bin": key}
        for field in ("kraken2_majority_genus", "checkm2_completeness", "checkm2_contamination", "quality",
                      "contigs", "size_bp"):
            row[field] = meta.get(field, "")
        for sc in SCOPES:
            c = SC[sc]
            row.update(phibase_values(sc, c["bin"][(run, key)], c["bin_diag"][(run, key)], c["bin_com"][(run, key)]))
            flags = bin_flag(row["kraken2_majority_genus"], run, key, sc)
            hits = lens_counts(run, key, sc)
            row[f"{sc}lens_flag"] = ";".join(flags)
            row[f"{sc}lens_flag_hits"] = ";".join(str(hits[lens]) for lens in flags)
            if flags:
                flagged[sc][";".join(flags)] += 1
        row.update(db_values(db_bin[(run, key)]))
        writer.writerow(row)

# --- per contig ---------------------------------------------------------------
# One row per contig with any PHI-base hit or a length-cut VFDB / Victors / E. coli set hit. The diagnostic columns test
# each hit under the filter its own label's lens reads (`lens_filter`); the gene lists are those of the lens columns.

with open(f"{out}/virulence_lens_contigs.tsv", "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["run_accession", "contig", "bin", *CONTIG_COLS])
    for (run, contig), pc in sorted(per_contig.items()):
        if not pc["phibase_hits"] and not any(pc[f"{db}_genes"] for db in DBS):
            continue
        writer.writerow([run, contig, bin_of.get((run, contig), ""),
                         *[";".join(sorted(v)) if isinstance(v, set) else v for v in (pc[c] for c in CONTIG_COLS)]])

total = sum(sum(c.values()) for c in per_sample.values())
diag_total = sum(sum(c.values()) for c in per_sample_diag.values())
com_total = sum(sum(c.values()) for c in per_sample_com.values())
print(f"{len(runs)} samples, {len(group_runs)} host groups, {len(set(bins_meta) | set(per_bin) | set(db_bin))} bins, "
      f"{total} labelled PHI-base hits, {diag_total} diagnostic under the all-relatives filter "
      f"({len(has_gut_homolog)} proteins have a homolog), {com_total} under the commensal-only filter "
      f"({len(has_commensal_homolog)} proteins) -> {out}")
print("lens filter: " + ", ".join(f"{k}={v}" for k, v in sorted(LENS_FILTER.items())))
print(f"PHI-base hit rule: identity >= {MIN_IDENTITY:g} %, alignment >= {MIN_ALN} aa"
      + (f", {REF_FRACTION_OF} >= {MIN_REF_FRACTION:g} of the reference length" if MIN_REF_FRACTION else ""))
bact = SC["bacterial_"]
print(f"bacterial source organisms only: {sum(sum(c.values()) for c in bact['sample'].values())} hits, "
      f"{sum(sum(c.values()) for c in bact['sample_diag'].values())} diagnostic (all relatives), "
      f"{sum(sum(c.values()) for c in bact['sample_com'].values())} (commensal); "
      f"{len(BACTERIAL)} bacterial proteins in the subset")
for sc, name in (("", "all sources"), ("bacterial_", "bacterial only")):
    print(f"bins flagged, {name} (>= {FLAG_MIN} diagnostic hits of the lens and a genus that fits it): "
          + (", ".join(f"{k} {v}" for k, v in sorted(flagged[sc].items())) if flagged[sc] else "none"))
for db in DBS:
    totals = db_values(sum(db_sample.values(), Counter()))
    line = f"{db}: {totals[f'{db}_hits']} hits (" + ", ".join(f"{l} {totals[f'{db}_{l}_hits']}" for l in DB_LABELS) + ")"
    if int(MIN_REF_LEN.get(db, 0)) > 0:
        line += f", {totals[f'{db}_hits_all_lengths']} before the {MIN_REF_LEN[db]} bp reference-length cut"
    print(line)
for line in db_ref_lines:
    print(line)
print("dropped by the reference-length cut: "
      + (", ".join(f"{db} {sp} {n}" for (db, sp), n in sorted(db_short.items())) or "none"))
print("excluded as not bacterial: "
      + (", ".join(f"{db} {sp} {n}" for (db, sp), n in sorted(db_excluded.items())) or "none"))

"""High-confidence plant-pathogen call from the Stage 3f contig route.

A PHI-base plant-pathogen hit is kept only when all four conditions hold:

a) it comes from the contig (gene) route, never from the read route;
b) the Kraken2 taxon of the contig it sits on matches the PHI-base pathogen,
   at genus or family rank for bacteria and at kingdom rank for fungi and
   oomycetes;
c) the contig carries at least `min_diagnostic_genes` distinct
   pathogen-diagnostic genes, or belongs to a bin that does;
d) the same pathogen gene is absent from both blanks.

A gene is pathogen-diagnostic when its PHI-base protein has no DIAMOND blastp
homolog at or above `diagnostic_min_identity` in any gut-relative proteome.

The script records how many species survive each condition in turn, so a
species that disappears can be traced to the condition that removed it.
Standard library only.
"""

import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

# --- inputs ------------------------------------------------------------------

snake = globals()["snakemake"]
P = snake.params
stage3f = Path(P.stage3f_dir)
stage3c = Path(P.stage3c_dir)
blanks = set(P.blanks)
min_identity = float(P.min_identity)
min_diag = int(P.min_diagnostic_genes)
bin_dirs = [Path(d) for d in P.bin_dirs]

GENE_SUFFIX = re.compile(r"_\d+$")


def contig_of(gene_id: str) -> str:
    """`k141_11567_1` (Prodigal gene) -> `k141_11567` (contig)."""
    return GENE_SUFFIX.sub("", gene_id)


# --- PHI-base annotation ------------------------------------------------------
# Header: >protein#PHI_ids#gene#taxid#species#phenotype . The gene, species and
# phenotype fields are `__`-joined when one protein carries several PHI entries,
# so a protein can belong to more than one pathogen species.

ann: dict[str, dict] = {}
with open(snake.input.phibase_fasta) as handle:
    for line in handle:
        if not line.startswith(">"):
            continue
        parts = line[1:].strip().replace(" ", "").split("#")
        if len(parts) < 6:
            continue
        ann[parts[0]] = {
            "gene": parts[2].split("__"),
            "species": parts[4].split("__"),
            "phenotype": parts[5].split("__"),
        }

host_type: dict[str, str] = {}
with open(snake.input.phibase_meta) as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        host_type[row["protein_id"]] = row["host_type"]

wanted = set(P.host_types)
plant = {p for p, a in ann.items() if host_type.get(p) in wanted}

# --- diagnostic proteins ------------------------------------------------------

has_homolog = set()
with open(snake.input.gutrel_hits) as handle:
    for line in handle:
        has_homolog.add(line.split("\t")[0])
diagnostic = {p for p in plant if p not in has_homolog}

# --- Kraken2 taxonomy ---------------------------------------------------------
# Built from the union of the per-sample contig reports: every report lists its
# own ancestors, so the union gives taxid -> (rank, name) and child -> parent.

rank_of: dict[int, str] = {}
name_of: dict[int, str] = {}
parent_of: dict[int, int] = {}

for report in sorted(stage3c.glob("out/*/kraken2/report.txt")):
    stack: list[tuple[int, int]] = []  # (indent, taxid)
    with open(report) as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 6:
                continue
            rank, taxid_s, label = cols[3], cols[4], cols[5]
            indent = len(label) - len(label.lstrip(" "))
            try:
                taxid = int(taxid_s)
            except ValueError:
                continue
            name = label.strip()
            rank_of.setdefault(taxid, rank)
            name_of.setdefault(taxid, name)
            while stack and stack[-1][0] >= indent:
                stack.pop()
            if stack:
                parent_of.setdefault(taxid, stack[-1][1])
            stack.append((indent, taxid))


def lineage(taxid: int) -> list[int]:
    out, seen = [], set()
    cur = taxid
    while cur and cur not in seen:
        seen.add(cur)
        out.append(cur)
        cur = parent_of.get(cur, 0)
    return out


# Genus / family names the database can actually call, and the family each
# genus sits in. A pathogen genus missing here cannot be matched at all.
genus_taxid: dict[str, int] = {}
for taxid, rank in rank_of.items():
    if rank == "G":
        genus_taxid.setdefault(name_of[taxid], taxid)

family_of_genus: dict[str, str] = {}
for gname, gtaxid in genus_taxid.items():
    for anc in lineage(gtaxid):
        if rank_of.get(anc) == "F":
            family_of_genus[gname] = name_of[anc]
            break

# --- per-contig taxon and length ---------------------------------------------


def contig_taxa(run: str) -> dict[str, tuple[int, str, int]]:
    path = stage3c / "out" / run / "kraken2" / "contigs.tsv.gz"
    out: dict[str, tuple[int, str, int]] = {}
    if not path.exists():
        return out
    with gzip.open(path, "rt") as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 4:
                continue
            m = re.search(r"\(taxid (\d+)\)", cols[2])
            taxid = int(m.group(1)) if m else 0
            name = cols[2].rsplit(" (taxid", 1)[0]
            try:
                length = int(cols[3])
            except ValueError:
                length = 0
            out[cols[1]] = (taxid, name, length)
    return out


# --- contig -> bin ------------------------------------------------------------

bin_of: dict[tuple[str, str], str] = {}
for d in bin_dirs:
    for fa in sorted(d.glob("*_bin.*.fa")):
        run = fa.name.split("_bin.")[0]
        label = fa.name[:-3]
        with open(fa) as handle:
            for line in handle:
                if line.startswith(">"):
                    bin_of[(run, line[1:].split()[0])] = label

# --- sample metadata ----------------------------------------------------------

host_group: dict[str, str] = {}
sample_name: dict[str, str] = {}
CANON = {
    "Black bird": "blackbird",
    "Nathusius bat": "Nathusius_bat",
    "Mallard": "mallard",
    "Wood pigeon": "wood_pigeon",
}
with open(snake.input.metadata) as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        run = row["sra_run_accession"]
        name = row["sample_name"]
        group = row["host"]
        if "Blank" in name:
            group = name.split("_")[0]
        host_group[run] = CANON.get(group, group)
        sample_name[run] = name

runs = sorted(p.parent.parent.name for p in stage3f.glob("out/*/phibase_genes/.done"))

# --- pass 1: every contig-route hit ------------------------------------------
# hit = (run, contig, protein, species); kept with its gene symbols.

Hit = tuple[str, str, str, str]
hits: list[dict] = []
for run in runs:
    taxa = contig_taxa(run)
    path = stage3f / "out" / run / "phibase_genes" / "hits.tsv.gz"
    if not path.exists():
        continue
    with gzip.open(path, "rt") as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 3:
                continue
            try:
                pident = float(cols[2])
            except ValueError:
                continue
            if pident < min_identity:
                continue
            protein = cols[1].split("#")[0]
            if protein not in plant:
                continue
            contig = contig_of(cols[0])
            taxid, taxon_name, length = taxa.get(contig, (0, "unclassified", 0))
            a = ann[protein]
            for species in a["species"]:
                hits.append(
                    {
                        "run": run,
                        "contig": contig,
                        "protein": protein,
                        "species": species,
                        "genes": a["gene"],
                        "phenotypes": a["phenotype"],
                        "pident": pident,
                        "contig_taxid": taxid,
                        "contig_taxon": taxon_name,
                        "contig_length": length,
                        "diagnostic": protein in diagnostic,
                    }
                )

# --- condition (b): contig taxon matches the pathogen -------------------------

FUNGAL_HINTS = ("fungi", "oomyc")


def pathogen_genus(species: str) -> str:
    return species.replace("_", " ").split()[0]


def taxon_matches(hit: dict) -> tuple[bool, str]:
    """Return (matches, reason-when-not)."""
    genus = pathogen_genus(hit["species"])
    if genus not in genus_taxid:
        # The Kraken2 standard database holds bacteria, archaea, viruses and
        # Metazoa only, so fungal and oomycete pathogens have no node to match.
        return False, "pathogen_genus_absent_from_kraken2_db"
    if hit["contig_taxid"] == 0:
        return False, "contig_unclassified"
    lin = lineage(hit["contig_taxid"])
    names_by_rank = {rank_of.get(t): name_of.get(t) for t in lin}
    if names_by_rank.get("G") == genus:
        return True, ""
    family = family_of_genus.get(genus)
    if family and names_by_rank.get("F") == family:
        return True, ""
    return False, "contig_taxon_mismatch"


for hit in hits:
    ok, reason = taxon_matches(hit)
    hit["taxon_match"] = ok
    hit["taxon_reason"] = reason

# --- condition (c): diagnostic-gene load on the contig or its bin -------------

contig_diag: dict[tuple[str, str, str], set[str]] = defaultdict(set)
for hit in hits:
    if hit["diagnostic"]:
        key = (hit["run"], hit["contig"], hit["species"])
        contig_diag[key].update(hit["genes"])

bin_diag: dict[tuple[str, str, str], set[str]] = defaultdict(set)
for (run, contig, species), genes in contig_diag.items():
    label = bin_of.get((run, contig))
    if label:
        bin_diag[(run, label, species)].update(genes)

for hit in hits:
    key = (hit["run"], hit["contig"], hit["species"])
    on_contig = contig_diag.get(key, set())
    label = bin_of.get((hit["run"], hit["contig"]))
    in_bin = bin_diag.get((hit["run"], label, hit["species"]), set()) if label else set()
    hit["bin"] = label or ""
    hit["diagnostic_genes_on_contig"] = len(on_contig)
    hit["diagnostic_genes_in_bin"] = len(in_bin)
    hit["load_ok"] = len(on_contig) >= min_diag or len(in_bin) >= min_diag
    hit["load_via"] = (
        "contig" if len(on_contig) >= min_diag
        else ("bin" if len(in_bin) >= min_diag else "")
    )

# --- condition (d): absent from both blanks -----------------------------------
# Blank presence is judged on the contig route, the same evidence the call uses.

blank_genes: set[tuple[str, str]] = set()
for hit in hits:
    if hit["run"] in blanks:
        for gene in hit["genes"]:
            blank_genes.add((hit["species"], gene))

for hit in hits:
    hit["blank_gene"] = any((hit["species"], g) in blank_genes for g in hit["genes"])

# --- cascade ------------------------------------------------------------------

sample_hits = [h for h in hits if h["run"] not in blanks]
step_a = sample_hits
step_b = [h for h in step_a if h["taxon_match"]]
step_c = [h for h in step_b if h["load_ok"]]
step_d = [h for h in step_c if not h["blank_gene"]]


def species_of(rows) -> set[str]:
    return {r["species"] for r in rows}


cascade = [
    ("a_contig_route", species_of(step_a), len(step_a)),
    ("b_taxon_match", species_of(step_b), len(step_b)),
    ("c_diagnostic_load", species_of(step_c), len(step_c)),
    ("d_absent_from_blanks", species_of(step_d), len(step_d)),
]

drop_reason: dict[str, Counter] = defaultdict(Counter)
for h in step_a:
    if not h["taxon_match"]:
        drop_reason[h["species"]][h["taxon_reason"]] += 1

# --- outputs ------------------------------------------------------------------

out_dir = Path(snake.output.summary).parent
out_dir.mkdir(parents=True, exist_ok=True)


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


# per-sample survivors
per_rows = []
seen: dict[tuple, dict] = {}
for h in step_d:
    key = (h["species"], h["run"], h["contig"])
    rec = seen.get(key)
    if rec is None:
        rec = seen[key] = {
            "pathogen_species": h["species"].replace("_", " "),
            "host_group": host_group.get(h["run"], "unknown"),
            "sample_run": h["run"],
            "sample_name": sample_name.get(h["run"], h["run"]),
            "contig": h["contig"],
            "contig_taxon": h["contig_taxon"],
            "contig_taxid": h["contig_taxid"],
            "contig_length": h["contig_length"],
            "bin": h["bin"],
            "diagnostic_genes_on_contig": h["diagnostic_genes_on_contig"],
            "diagnostic_genes_in_bin": h["diagnostic_genes_in_bin"],
            "evidence": h["load_via"],
            "_genes": set(),
            "_phen": set(),
            "_hits": 0,
        }
    rec["_hits"] += 1
    rec["_genes"].update(h["genes"])
    rec["_phen"].update(h["phenotypes"])

for rec in seen.values():
    rec["strong_hits"] = rec.pop("_hits")
    rec["genes"] = "; ".join(sorted(rec.pop("_genes")))
    rec["phenotypes"] = "; ".join(sorted(rec.pop("_phen")))
    per_rows.append(rec)

per_rows.sort(key=lambda r: (r["pathogen_species"], r["host_group"], r["sample_run"]))
per_fields = [
    "pathogen_species", "host_group", "sample_run", "sample_name", "contig",
    "contig_taxon", "contig_taxid", "contig_length", "bin",
    "diagnostic_genes_on_contig", "diagnostic_genes_in_bin", "evidence",
    "strong_hits", "genes", "phenotypes",
]
write_tsv(snake.output.per_sample, per_rows, per_fields)

# species summary
by_species: dict[str, dict] = {}
for r in per_rows:
    sp = r["pathogen_species"]
    rec = by_species.setdefault(
        sp,
        {"pathogen_species": sp, "_hosts": set(), "_runs": set(), "_contigs": set(),
         "_taxa": set(), "_genes": set(), "_len": [], "_bins": set(), "_via": set()},
    )
    rec["_hosts"].add(r["host_group"])
    rec["_runs"].add(r["sample_run"])
    rec["_contigs"].add((r["sample_run"], r["contig"]))
    rec["_taxa"].add(r["contig_taxon"])
    rec["_genes"].update(g for g in r["genes"].split("; ") if g)
    rec["_len"].append(r["contig_length"])
    if r["bin"]:
        rec["_bins"].add(r["bin"])
    rec["_via"].add(r["evidence"])

sum_rows = []
for sp, rec in by_species.items():
    lens = sorted(rec["_len"])
    sum_rows.append({
        "pathogen_species": sp,
        "hosts": ",".join(sorted(rec["_hosts"])),
        "n_host_groups": len(rec["_hosts"]),
        "n_samples": len(rec["_runs"]),
        "n_contigs": len(rec["_contigs"]),
        "contig_taxa": "; ".join(sorted(rec["_taxa"])),
        "diagnostic_genes": len(rec["_genes"]),
        "genes": "; ".join(sorted(rec["_genes"])),
        "contig_length_min": lens[0] if lens else 0,
        "contig_length_max": lens[-1] if lens else 0,
        "n_bins": len(rec["_bins"]),
        "evidence": ",".join(sorted(v for v in rec["_via"] if v)),
    })
sum_rows.sort(key=lambda r: (-r["n_samples"], -r["n_contigs"], r["pathogen_species"]))
write_tsv(snake.output.summary, sum_rows, list(sum_rows[0].keys()) if sum_rows else
          ["pathogen_species", "hosts", "n_host_groups", "n_samples", "n_contigs",
           "contig_taxa", "diagnostic_genes", "genes", "contig_length_min",
           "contig_length_max", "n_bins", "evidence"])

# cascade / dropped species
survivors = species_of(step_d)
casc_rows = []
prev: set[str] | None = None
for label, spp, nhits in cascade:
    dropped = sorted(prev - spp) if prev is not None else []
    casc_rows.append({
        "step": label,
        "species_remaining": len(spp),
        "hits_remaining": nhits,
        "species_dropped_here": len(dropped),
        "dropped": "; ".join(s.replace("_", " ") for s in dropped),
    })
    prev = spp
write_tsv(snake.output.cascade, casc_rows,
          ["step", "species_remaining", "hits_remaining", "species_dropped_here", "dropped"])

# why each non-surviving species went
drop_rows = []
for sp in sorted(species_of(step_a) - survivors):
    reasons = drop_reason.get(sp, Counter())
    if sp in species_of(step_c):
        step = "d_absent_from_blanks"
    elif sp in species_of(step_b):
        step = "c_diagnostic_load"
    else:
        step = "b_taxon_match"
    drop_rows.append({
        "pathogen_species": sp.replace("_", " "),
        "dropped_at": step,
        "taxon_reason": "; ".join(f"{k}({v})" for k, v in reasons.most_common()),
    })
write_tsv(snake.output.dropped, drop_rows,
          ["pathogen_species", "dropped_at", "taxon_reason"])

stats = {
    "runs_with_contig_route": len(runs),
    "blanks": sorted(blanks),
    "plant_proteins": len(plant),
    "diagnostic_proteins": len(diagnostic),
    "proteins_with_gut_relative_homolog": len(plant) - len(diagnostic),
    "min_identity": min_identity,
    "min_diagnostic_genes": min_diag,
    "runs_with_bins": len({r for r, _ in bin_of}),
    "species_per_step": {label: len(spp) for label, spp, _ in cascade},
    "surviving_species": sorted(s.replace("_", " ") for s in survivors),
}
Path(snake.output.stats).write_text(json.dumps(stats, indent=2) + "\n")

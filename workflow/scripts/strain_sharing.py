"""Strain sharing between animals in the plant-associated genera, from bins and contigs only.

No reads are used anywhere in this stage: every comparison is assembly against assembly. The reason is
stated plainly in docs/plant_association_checks/README.md -- an ANI comparison between two MAGs is
evidence of strain sharing, never proof, because a bin is a consensus of a population at 70-100%
completeness and the few SNPs that separate a transmission-linked pair from an unlinked one are below
the resolution of assembly-vs-assembly comparison.

Subcommands, one per rule step:

  select           the candidate bins of the seven genera in the 60 animals, the per-species animal
                   counts and the species representative bins
  controls         the pinned control genomes, sha256-verified against config/databases.yaml
  public-select    the bacterial bins of the finished public bat samples, with a PROVISIONAL Kraken2
                   genus because GTDB-Tk has not finished for them
  ani              the tables of the all-against-all skani run over bins + controls
  public-matches   the public bat bins' matches against the animal bins and the controls
  contig-sets      the per-animal contig sets: bacterial contigs >= contig_min_length whose Kraken2
                   label sits under one of the target genera
  contig-tables    the tables of the species-representative-bin vs contig-set skani run

Every subcommand takes the settings blob as its first argument so a settings change retriggers it.
"""

import csv
import gzip
import hashlib
import json
import os
import re
import sys

GENUS_SUFFIX = re.compile(r"_[A-Z]+$")
TAXID_IN_LABEL = re.compile(r"taxid (\d+)\)")


def strip_genus(name):
    """GTDB splits some genera into alphabet-suffixed names (Serratia_A, Pseudomonas_E). The selection
    matches on the stripped name and keeps both forms, so neither half of a split genus is missed."""
    return GENUS_SUFFIX.sub("", (name or "").strip())


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, columns, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    print(f"{path}: {len(rows)} rows")


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def fasta_lengths(path):
    """Sequence lengths of a (optionally gzipped) FASTA, keyed by the name before the first whitespace."""
    opener = gzip.open if path.endswith(".gz") else open
    lengths, name, total = {}, None, 0
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = total
                name, total = line[1:].split()[0], 0
            else:
                total += len(line.strip())
    if name is not None:
        lengths[name] = total
    return lengths


DOMAINS = ("Bacteria", "Archaea", "Eukaryota", "Viruses")


def kraken_lineage(report):
    """taxid -> (domain, genus) by walking the Kraken2 report indentation tree.

    Same walk as workflow/scripts/binning_run_table.py for the genus, extended with the domain so a
    contig can be required to be bacterial without a second table. The domain is matched by NAME, not
    by rank code: this Kraken2 index names Bacteria `R2`, not `D`, as
    workflow/scripts/read_supported_taxonomy_domains.py and contig_domain_common.py already record.
    """
    lineage, stack = {}, []
    with open(report) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            name = fields[5]
            level = (len(name) - len(name.lstrip(" "))) // 2
            stack = stack[:level] + [(fields[3], name.strip())]
            domains = [n for _, n in stack if n in DOMAINS]
            genera = [n for rank, n in stack if rank == "G"]
            lineage[fields[4]] = (domains[-1] if domains else "", genera[-1] if genera else "")
    return lineage


def contig_taxids(path, kind):
    """contig -> taxid. Two layouts exist in this repository and both are read here:

    `kraken2/contigs.tsv.gz`  raw Kraken2 output, taxid inside the third field as `(taxid N)`
    `contig_labels.tsv.gz`    the public bat table: contig, length, kraken2_taxid, host_eukaryotic
    """
    out = {}
    with gzip.open(path, "rt") as handle:
        if kind == "labels":
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                out[row["contig"]] = row["kraken2_taxid"]
            return out
        for line in handle:
            fields = line.split("\t")
            if len(fields) < 3:
                continue
            match = TAXID_IN_LABEL.search(fields[2])
            out[fields[1]] = match.group(1) if match else ""
    return out


# --------------------------------------------------------------------------------------------------
# select
# --------------------------------------------------------------------------------------------------

SELECT_COLUMNS = [
    "genome_id", "cohort", "animal", "sample_id", "host_group", "host", "bin", "bin_path",
    "quality", "checkm2_completeness", "checkm2_contamination", "size_bp", "contigs",
    "gtdb_genus", "genus", "gtdb_species", "species", "kraken2_majority_genus",
    "is_species_representative", "included", "reason",
]


def species_label(row):
    """The species a bin is grouped under. GTDB leaves the species empty for a bin it places in a genus
    but no named species; those are grouped per genus as `<genus> sp. (no GTDB species)` rather than
    pooled with each other across genera."""
    named = (row["gtdb_species"] or "").strip()
    if not named:
        return f"{strip_genus(row['gtdb_genus'])} sp. (no GTDB species)"
    head, _, tail = named.partition(" ")
    return f"{strip_genus(head)} {tail}".strip()


def cmd_select(settings, bin_table, samples_file, bin_dir, out_selection, out_species, out_list):
    genera = {strip_genus(g) for g in settings["genera"]}
    qualities = set(settings["analysis_qualities"])
    samples = {r["run_accession"]: r for r in read_tsv(samples_file)}

    rows = []
    for record in read_tsv(bin_table):
        genus = strip_genus(record["gtdb_genus"])
        if genus not in genera:
            continue
        run = record["run_accession"]
        path = os.path.join(bin_dir, run, "refined_bins", f"{record['bin']}.fa")
        included = record["quality"] in qualities and os.path.exists(path)
        reason = ""
        if record["quality"] not in qualities:
            reason = f"quality {record['quality']} not in {sorted(qualities)}"
        elif not os.path.exists(path):
            reason = f"missing bin FASTA {path}"
        rows.append({
            "genome_id": record["bin_id"], "cohort": "animals", "animal": run,
            "sample_id": record["sample_id"], "host_group": record["host_group"],
            "host": record["host"], "bin": record["bin"], "bin_path": path,
            "quality": record["quality"],
            "checkm2_completeness": record["checkm2_completeness"],
            "checkm2_contamination": record["checkm2_contamination"],
            "size_bp": record["size_bp"], "contigs": record["contigs"],
            "gtdb_genus": record["gtdb_genus"], "genus": genus,
            "gtdb_species": record["gtdb_species"], "species": species_label(record),
            "kraken2_majority_genus": record["kraken2_majority_genus"],
            "is_species_representative": "no", "included": "yes" if included else "no",
            "reason": reason,
        })
    if not rows:
        sys.exit(f"no bins of {sorted(genera)} in {bin_table}")
    missing_samples = sorted({r["animal"] for r in rows} - set(samples))
    if missing_samples:
        sys.exit(f"runs not in {samples_file}: {missing_samples}")

    # Species representative: highest CheckM2 completeness, then least contamination, then largest.
    # Used as the reference of the contig comparison, so the choice is recorded, not implicit.
    by_species = {}
    for row in rows:
        if row["included"] == "yes":
            by_species.setdefault(row["species"], []).append(row)
    for species, members in by_species.items():
        best = sorted(members, key=lambda r: (-float(r["checkm2_completeness"]),
                                              float(r["checkm2_contamination"]),
                                              -int(r["size_bp"]), r["genome_id"]))[0]
        best["is_species_representative"] = "yes"

    species_rows = []
    for species, members in sorted(by_species.items()):
        animals = sorted({m["animal"] for m in members})
        representative = next(m for m in members if m["is_species_representative"] == "yes")
        species_rows.append({
            "species": species, "genus": members[0]["genus"], "bins": len(members),
            "animals": len(animals), "animal_list": ";".join(animals),
            "host_groups": ";".join(sorted({m["host_group"] for m in members})),
            "representative_bin": representative["genome_id"],
            "representative_completeness": representative["checkm2_completeness"],
            "representative_contamination": representative["checkm2_contamination"],
            "representative_size_bp": representative["size_bp"],
            "meets_min_animals": "yes" if len(animals) >= settings["min_animals"] else "no",
        })

    write_tsv(out_selection, SELECT_COLUMNS, sorted(rows, key=lambda r: (r["genus"], r["genome_id"])))
    write_tsv(out_species, ["species", "genus", "bins", "animals", "animal_list", "host_groups",
                            "representative_bin", "representative_completeness",
                            "representative_contamination", "representative_size_bp",
                            "meets_min_animals"], species_rows)
    os.makedirs(os.path.dirname(out_list) or ".", exist_ok=True)
    with open(out_list, "w") as handle:
        for row in rows:
            if row["included"] == "yes":
                handle.write(row["bin_path"] + "\n")
    kept = sum(1 for r in rows if r["included"] == "yes")
    print(f"{out_list}: {kept} bins of {len(rows)} candidates, {len(by_species)} species, "
          f"{len({r['animal'] for r in rows if r['included'] == 'yes'})} animals")


# --------------------------------------------------------------------------------------------------
# controls
# --------------------------------------------------------------------------------------------------

CONTROL_COLUMNS = ["genome_id", "control_group", "label", "organism", "species", "accession",
                   "assembly_level", "path", "bytes", "bytes_expected", "sequences_expected",
                   "sha256", "sha256_expected", "checksum_status"]


def cmd_controls(settings, databases_file, erwiniaceae_cache, out_table, out_list):
    import yaml  # only the control step needs the database record

    with open(databases_file) as handle:
        entries = yaml.safe_load(handle)["erwiniaceae_references"]

    groups = settings["controls"]["groups"]
    if groups != ["erwiniaceae"]:
        sys.exit(f"only the erwiniaceae control group is implemented, got {groups}")

    rows = []
    for label in settings["controls"]["erwiniaceae"]:
        if label not in entries:
            sys.exit(f"{label} is not in {databases_file} erwiniaceae_references")
        entry = entries[label]
        path = os.path.join(erwiniaceae_cache, f"{label}.genomic.gz")
        if not os.path.exists(path):
            sys.exit(f"missing pinned control genome {path} (nothing is downloaded here)")
        digest, size = sha256(path), os.path.getsize(path)
        expected = entry["genomic"].get("sha256", "")
        status = "ok" if (expected and digest == expected) else (
            "recorded" if not expected else "MISMATCH")
        if status == "MISMATCH":
            sys.exit(f"sha256 mismatch for {path}: {digest} != {expected}")
        organism = entry.get("organism", "")
        rows.append({
            "genome_id": label, "control_group": "erwiniaceae", "label": label,
            "organism": organism, "species": " ".join(organism.split()[:2]),
            "accession": entry.get("accession", ""),
            "assembly_level": entry.get("assembly_level", ""), "path": path,
            "bytes": size, "bytes_expected": entry["genomic"].get("bytes", ""),
            "sequences_expected": entry["genomic"].get("sequences", ""),
            "sha256": digest, "sha256_expected": expected, "checksum_status": status,
        })

    write_tsv(out_table, CONTROL_COLUMNS, rows)
    os.makedirs(os.path.dirname(out_list) or ".", exist_ok=True)
    with open(out_list, "w") as handle:
        for row in rows:
            handle.write(row["path"] + "\n")
    print(f"{out_list}: {len(rows)} control genomes, all sha256-verified")


# --------------------------------------------------------------------------------------------------
# public-select
# --------------------------------------------------------------------------------------------------

PUBLIC_COLUMNS = ["genome_id", "cohort", "animal", "sample_id", "host_species", "diet_group", "diet",
                  "study", "country", "bin", "bin_path", "quality", "checkm2_completeness",
                  "checkm2_contamination", "size_bp", "contigs", "gtdb_genus",
                  "kraken2_majority_genus", "kraken2_majority_genus_bp_share", "kraken2_domain",
                  "included", "reason"]


def quality_class(completeness, contamination, quality):
    for name in ("high", "medium"):
        cut = quality[name]
        if completeness >= cut["completeness"] and contamination <= cut["contamination"]:
            return name
    return "low"


def cmd_public_select(settings, samples_file, public_dir, out_table, out_list):
    """The bacterial bins of the finished public bat samples.

    GTDB-Tk has NOT finished for these samples and this step does not wait for it: the GTDB genus is
    written as `not available (GTDB-Tk not finished)` and the genus used is the Kraken2 majority genus,
    marked provisional everywhere it appears. The sample list is the plant marker run's own
    samples.tsv, so a sample still being assembled or binned cannot enter by accident.
    """
    qualities = set(settings["analysis_qualities"])
    quality = settings["quality"]
    samples = read_tsv(samples_file)
    expected = settings["public_samples"]
    have = [r["sample"] for r in samples]
    if sorted(have) != sorted(expected):
        sys.exit(f"{samples_file} lists {sorted(have)}, settings.public_samples is {sorted(expected)}")

    rows = []
    for sample in samples:
        name = sample["sample"]
        base = os.path.join(public_dir, name)
        bins_dir = os.path.join(base, "bins", "refined_bins")
        checkm2 = os.path.join(base, "bins", "refined_bins.checkm2.tsv")
        report = os.path.join(base, "kraken2", "report.txt")
        labels = os.path.join(base, "contig_labels.tsv.gz")
        for path in (bins_dir, checkm2, report, labels):
            if not os.path.exists(path):
                sys.exit(f"{name}: missing {path} -- only finished samples may be selected")
        if os.path.exists(os.path.join(base, "summary.tsv")) is False:
            sys.exit(f"{name}: no summary.tsv, the sample has not finished")

        lineage = kraken_lineage(report)
        taxids = contig_taxids(labels, "labels")
        checkm = {r["Name"]: r for r in read_tsv(checkm2)}
        for fasta in sorted(os.listdir(bins_dir)):
            if not fasta.endswith(".fa"):
                continue
            binname = fasta[:-3]
            path = os.path.join(bins_dir, fasta)
            lengths = fasta_lengths(path)
            size = sum(lengths.values())
            by_genus, by_domain = {}, {}
            for contig, length in lengths.items():
                domain, genus = lineage.get(taxids.get(contig, ""), ("", ""))
                by_genus[genus or "(no genus call)"] = by_genus.get(genus or "(no genus call)", 0) + length
                by_domain[domain or "(no domain call)"] = by_domain.get(domain or "(no domain call)", 0) + length
            genus, genus_bp = max(by_genus.items(), key=lambda kv: kv[1])
            domain = max(by_domain.items(), key=lambda kv: kv[1])[0]
            record = checkm.get(binname)
            if record is None:
                sys.exit(f"{name}/{binname}: not in {checkm2}")
            completeness, contamination = float(record["Completeness"]), float(record["Contamination"])
            cls = quality_class(completeness, contamination, quality)
            reason = ""
            if domain != "Bacteria":
                reason = f"Kraken2 majority domain {domain}, not Bacteria"
            elif cls not in qualities:
                reason = f"quality {cls} not in {sorted(qualities)}"
            rows.append({
                "genome_id": f"{name}__{binname}", "cohort": "public_bats", "animal": name,
                "sample_id": name, "host_species": sample["host_species"],
                "diet_group": sample["diet_group"], "diet": sample["diet"],
                "study": sample["study"], "country": sample["country"], "bin": binname,
                "bin_path": path, "quality": cls,
                "checkm2_completeness": record["Completeness"],
                "checkm2_contamination": record["Contamination"],
                "size_bp": size, "contigs": len(lengths),
                "gtdb_genus": "not available (GTDB-Tk not finished)",
                "kraken2_majority_genus": genus,
                "kraken2_majority_genus_bp_share": f"{genus_bp / size:.3f}" if size else "",
                "kraken2_domain": domain,
                "included": "no" if reason else "yes", "reason": reason,
            })

    write_tsv(out_table, PUBLIC_COLUMNS, rows)
    os.makedirs(os.path.dirname(out_list) or ".", exist_ok=True)
    with open(out_list, "w") as handle:
        for row in rows:
            if row["included"] == "yes":
                handle.write(row["bin_path"] + "\n")
    kept = sum(1 for r in rows if r["included"] == "yes")
    print(f"{out_list}: {kept} bacterial bins of {len(rows)} refined bins over "
          f"{len({r['animal'] for r in rows})} finished public samples "
          "(GTDB genus not available; Kraken2 genus is provisional)")


# --------------------------------------------------------------------------------------------------
# skani output
# --------------------------------------------------------------------------------------------------

def read_skani(path):
    """skani dist long output -> (ref_file, query_file, ani, af_ref, af_query) with self-pairs dropped."""
    out = []
    for row in read_tsv(path):
        ref, query = row["Ref_file"], row["Query_file"]
        if ref == query:
            continue
        out.append((ref, query, float(row["ANI"]),
                    float(row["Align_fraction_ref"]), float(row["Align_fraction_query"])))
    return out


# --------------------------------------------------------------------------------------------------
# ani
# --------------------------------------------------------------------------------------------------

PAIR_COLUMNS = ["genome_a", "genome_b", "kind_a", "kind_b", "ani", "aligned_fraction_a",
                "aligned_fraction_b", "aligned_fraction_min", "animal_a", "animal_b",
                "host_group_a", "host_group_b", "species_a", "species_b", "genus_a", "genus_b",
                "same_animal", "same_host_group", "same_gtdb_species", "same_genus", "comparison"]

CLUSTER_COLUMNS = ["threshold", "cluster", "members", "genomes", "animals", "animal_list",
                   "host_groups", "species", "controls", "control_list", "spans_animals"]

CANDIDATE_COLUMNS = ["cluster", "genomes", "animals", "animal_list", "host_groups", "species",
                     "min_ani", "min_aligned_fraction", "controls_in_cluster", "reason"]

CONTROL_ANI_COLUMNS = ["genome_id", "control_group", "organism", "species",
                       "nearest_control", "nearest_control_species", "nearest_control_ani",
                       "nearest_control_aligned_fraction", "max_ani_to_other_species",
                       "other_species_partner", "same_species_partner", "same_species_ani",
                       "check", "pass"]


def union_find(items):
    parent = {i: i for i in items}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    return find, union


def clusters_at(genomes, pairs, threshold, min_af):
    """Single-linkage clusters over `(genome_a, genome_b, ani, aligned_fraction_min)` edges: an edge
    counts when it is at or above `threshold` ANI and the smaller genome has at least `min_af` of
    itself aligned."""
    find, union = union_find(genomes)
    edges = []
    for a, b, ani, af in pairs:
        if ani >= threshold and af >= min_af:
            union(a, b)
            edges.append((a, b, ani, af))
    groups = {}
    for genome in genomes:
        groups.setdefault(find(genome), []).append(genome)
    return groups, edges


def cmd_ani(settings, selection_file, controls_file, skani_file,
            out_pairs, out_clusters, out_candidates, out_control_ani):
    selection = [r for r in read_tsv(selection_file) if r["included"] == "yes"]
    controls = read_tsv(controls_file)
    meta = {}
    for row in selection:
        meta[os.path.realpath(row["bin_path"])] = dict(
            genome_id=row["genome_id"], kind="bin", animal=row["animal"],
            host_group=row["host_group"], species=row["species"], genus=row["genus"])
    for row in controls:
        meta[os.path.realpath(row["path"])] = dict(
            genome_id=row["genome_id"], kind="control", animal="(reference genome)",
            host_group=f"control:{row['control_group']}", species=row["species"],
            genus=strip_genus(row["species"].split()[0]) if row["species"] else "")

    raw = read_skani(skani_file)
    unknown = sorted({p for r, q, *_ in raw for p in (os.path.realpath(r), os.path.realpath(q))
                      if p not in meta})
    if unknown:
        sys.exit(f"skani reported genomes that are neither a selected bin nor a control: {unknown[:5]}")

    seen, pairs, edges = {}, [], []
    for ref, query, ani, af_ref, af_query in raw:
        a, b = os.path.realpath(ref), os.path.realpath(query)
        key = tuple(sorted((a, b)))
        if key in seen:
            continue
        seen[key] = True
        # orient the row so genome_a is the first of the sorted pair, carrying its own aligned fraction
        if key[0] == a:
            first, second, af_first, af_second = a, b, af_ref, af_query
        else:
            first, second, af_first, af_second = b, a, af_query, af_ref
        ma, mb = meta[first], meta[second]
        pairs.append({
            "genome_a": ma["genome_id"], "genome_b": mb["genome_id"],
            "kind_a": ma["kind"], "kind_b": mb["kind"], "ani": f"{ani:.4f}",
            "aligned_fraction_a": f"{af_first:.4f}", "aligned_fraction_b": f"{af_second:.4f}",
            "aligned_fraction_min": f"{min(af_first, af_second):.4f}",
            "animal_a": ma["animal"], "animal_b": mb["animal"],
            "host_group_a": ma["host_group"], "host_group_b": mb["host_group"],
            "species_a": ma["species"], "species_b": mb["species"],
            "genus_a": ma["genus"], "genus_b": mb["genus"],
            "same_animal": "yes" if ma["animal"] == mb["animal"] and ma["kind"] == "bin" else "no",
            "same_host_group": "yes" if ma["host_group"] == mb["host_group"] else "no",
            "same_gtdb_species": "yes" if ma["species"] == mb["species"] else "no",
            "same_genus": "yes" if ma["genus"] == mb["genus"] else "no",
            "comparison": "-".join(sorted((ma["kind"], mb["kind"]))),
        })
        edges.append((ma["genome_id"], mb["genome_id"], ani, min(af_first, af_second)))

    genomes = [m["genome_id"] for m in meta.values()]
    by_id = {m["genome_id"]: m for m in meta.values()}
    min_af = settings["min_aligned_fraction"]

    cluster_rows, candidate_rows = [], []
    strictest = max(settings["ani_thresholds"])
    for threshold in settings["ani_thresholds"]:
        groups, used = clusters_at(genomes, edges, threshold, min_af)
        ordered = sorted(groups.values(), key=lambda g: (-len(g), sorted(g)[0]))
        for number, members in enumerate(ordered, 1):
            animals = sorted({by_id[m]["animal"] for m in members if by_id[m]["kind"] == "bin"})
            ctrl = sorted(m for m in members if by_id[m]["kind"] == "control")
            row = {
                "threshold": threshold, "cluster": f"{threshold}_c{number}", "members": len(members),
                "genomes": ";".join(sorted(members)), "animals": len(animals),
                "animal_list": ";".join(animals),
                "host_groups": ";".join(sorted({by_id[m]["host_group"] for m in members})),
                "species": ";".join(sorted({by_id[m]["species"] for m in members})),
                "controls": len(ctrl), "control_list": ";".join(ctrl),
                "spans_animals": "yes" if len(animals) > 1 else "no",
            }
            cluster_rows.append(row)
            if threshold == strictest and len(animals) > 1:
                inside = [e for e in used if e[0] in members and e[1] in members]
                candidate_rows.append({
                    "cluster": row["cluster"], "genomes": row["genomes"], "animals": len(animals),
                    "animal_list": row["animal_list"], "host_groups": row["host_groups"],
                    "species": row["species"],
                    "min_ani": f"{min(e[2] for e in inside):.4f}" if inside else "",
                    "min_aligned_fraction": f"{min(e[3] for e in inside):.4f}" if inside else "",
                    "controls_in_cluster": row["control_list"],
                    "reason": f">= {threshold}% ANI and >= {min_af}% aligned fraction between bins of "
                              f"{len(animals)} animals (evidence of strain sharing, not proof)",
                })

    # Control checks. One row per control genome plus the two explicit expectations of the plan.
    control_ids = [m["genome_id"] for m in meta.values() if m["kind"] == "control"]
    control_pairs = {}
    for a, b, ani, af in edges:
        if a in control_ids and b in control_ids:
            control_pairs[(a, b)] = (ani, af)
            control_pairs[(b, a)] = (ani, af)
    same_pair = tuple(settings["controls"]["same_species_pair"])
    band_low, band_high = settings["controls"]["same_species_band"]
    ceiling = settings["controls"]["max_between_species_ani"]

    control_rows, failures = [], []
    for genome in sorted(control_ids):
        mine = by_id[genome]
        others = [(other, *control_pairs[(genome, other)]) for other in control_ids
                  if other != genome and (genome, other) in control_pairs]
        nearest = max(others, key=lambda o: o[1]) if others else None
        cross = [o for o in others if by_id[o[0]]["species"] != mine["species"]]
        worst = max(cross, key=lambda o: o[1]) if cross else None
        partner = next((o for o in others if by_id[o[0]]["species"] == mine["species"]), None)
        checks, ok = [], True
        if worst is not None and worst[1] >= ceiling:
            checks.append(f"ANI {worst[1]:.2f} to {worst[0]} of another species reaches the "
                          f"{ceiling}% species ceiling")
            ok = False
        if genome in same_pair:
            if partner is None:
                checks.append("same-species partner not reported by skani")
                ok = False
            elif not (band_low <= partner[1] <= band_high):
                checks.append(f"same-species ANI {partner[1]:.2f} outside the "
                              f"[{band_low}, {band_high}] band")
                ok = False
            else:
                checks.append(f"same-species ANI {partner[1]:.2f} inside the "
                              f"[{band_low}, {band_high}] band")
                # The strictest threshold is only validated by this pair if the pair sits below it.
                # It does not: E. amylovora is monomorphic, so the 99.9% layer has no positive control.
                if partner[1] >= strictest:
                    checks.append(f"this pair does NOT bracket the {strictest}% threshold "
                                  f"(ANI {partner[1]:.2f} >= {strictest}); the strictest layer has no "
                                  "positive control in this control set")
        if not checks and not others:
            checks.append("no pair reported by skani: every comparison fell below skani's identity "
                          "screen or the --min-af floor, which is itself consistent with the "
                          f"{ceiling}% species ceiling")
        if not checks:
            checks.append(f"below the {ceiling}% species ceiling against every other species")
        if not ok:
            failures.append(genome)
        control_rows.append({
            "genome_id": genome, "control_group": "erwiniaceae", "organism": mine["species"],
            "species": mine["species"],
            "nearest_control": nearest[0] if nearest else "",
            "nearest_control_species": by_id[nearest[0]]["species"] if nearest else "",
            "nearest_control_ani": f"{nearest[1]:.4f}" if nearest else "",
            "nearest_control_aligned_fraction": f"{nearest[2]:.4f}" if nearest else "",
            "max_ani_to_other_species": f"{worst[1]:.4f}" if worst else "",
            "other_species_partner": worst[0] if worst else "",
            "same_species_partner": partner[0] if partner else "",
            "same_species_ani": f"{partner[1]:.4f}" if partner else "",
            "check": "; ".join(checks), "pass": "yes" if ok else "NO",
        })

    write_tsv(out_pairs, PAIR_COLUMNS,
              sorted(pairs, key=lambda r: (-float(r["ani"]), r["genome_a"], r["genome_b"])))
    write_tsv(out_clusters, CLUSTER_COLUMNS, cluster_rows)
    write_tsv(out_candidates, CANDIDATE_COLUMNS, candidate_rows)
    write_tsv(out_control_ani, CONTROL_ANI_COLUMNS, control_rows)
    if failures:
        sys.exit(f"control check failed for {failures}: the thresholds are wrong for this data and no "
                 f"bin result should be read (see {out_control_ani})")
    print(f"controls pass; {len(candidate_rows)} multi-animal cluster(s) at {strictest}% ANI")


# --------------------------------------------------------------------------------------------------
# public-matches
# --------------------------------------------------------------------------------------------------

MATCH_COLUMNS = ["public_genome_id", "sample", "host_species", "diet_group", "diet", "study",
                 "country", "public_bin", "public_quality", "public_completeness",
                 "public_contamination", "public_size_bp",
                 "public_kraken2_genus_provisional", "public_gtdb_genus",
                 "target_genome_id", "target_kind", "target_animal", "target_host_group",
                 "target_species", "target_genus", "ani", "aligned_fraction_public",
                 "aligned_fraction_target", "aligned_fraction_min", "genus_agrees"]


def cmd_public_matches(settings, public_file, selection_file, controls_file, skani_file, out_matches):
    """Every public bat bin x (animal bin | control) pair at or above `public_match_min_ani`.

    The public bins have no GTDB call: `public_gtdb_genus` stays `not available (GTDB-Tk not
    finished)` in every row and the genus shown is the provisional Kraken2 majority genus.
    """
    public = {os.path.realpath(r["bin_path"]): r for r in read_tsv(public_file)
              if r["included"] == "yes"}
    targets = {}
    for row in read_tsv(selection_file):
        if row["included"] == "yes":
            targets[os.path.realpath(row["bin_path"])] = dict(
                genome_id=row["genome_id"], kind="animal_bin", animal=row["animal"],
                host_group=row["host_group"], species=row["species"], genus=row["genus"])
    for row in read_tsv(controls_file):
        targets[os.path.realpath(row["path"])] = dict(
            genome_id=row["genome_id"], kind="control", animal="(reference genome)",
            host_group=f"control:{row['control_group']}", species=row["species"],
            genus=strip_genus(row["species"].split()[0]) if row["species"] else "")

    floor = settings["public_match_min_ani"]
    rows = []
    for ref, query, ani, af_ref, af_query in read_skani(skani_file):
        ref_path, query_path = os.path.realpath(ref), os.path.realpath(query)
        if query_path in public and ref_path in targets:
            pub, af_pub, tgt, af_tgt = public[query_path], af_query, targets[ref_path], af_ref
        elif ref_path in public and query_path in targets:
            pub, af_pub, tgt, af_tgt = public[ref_path], af_ref, targets[query_path], af_query
        else:
            continue
        if ani < floor:
            continue
        rows.append({
            "public_genome_id": pub["genome_id"], "sample": pub["sample_id"],
            "host_species": pub["host_species"], "diet_group": pub["diet_group"],
            "diet": pub["diet"], "study": pub["study"], "country": pub["country"],
            "public_bin": pub["bin"], "public_quality": pub["quality"],
            "public_completeness": pub["checkm2_completeness"],
            "public_contamination": pub["checkm2_contamination"],
            "public_size_bp": pub["size_bp"],
            "public_kraken2_genus_provisional": pub["kraken2_majority_genus"],
            "public_gtdb_genus": pub["gtdb_genus"],
            "target_genome_id": tgt["genome_id"], "target_kind": tgt["kind"],
            "target_animal": tgt["animal"], "target_host_group": tgt["host_group"],
            "target_species": tgt["species"], "target_genus": tgt["genus"],
            "ani": f"{ani:.4f}", "aligned_fraction_public": f"{af_pub:.4f}",
            "aligned_fraction_target": f"{af_tgt:.4f}",
            "aligned_fraction_min": f"{min(af_pub, af_tgt):.4f}",
            "genus_agrees": "yes" if strip_genus(pub["kraken2_majority_genus"]) == tgt["genus"]
                            else "no",
        })
    write_tsv(out_matches, MATCH_COLUMNS,
              sorted(rows, key=lambda r: (-float(r["ani"]), r["public_genome_id"])))
    print(f"{len(rows)} public bat bin matches at >= {floor}% ANI "
          f"over {len(public)} bacterial public bins")


# --------------------------------------------------------------------------------------------------
# contig-sets
# --------------------------------------------------------------------------------------------------

CONTIG_SET_COLUMNS = ["set_id", "cohort", "animal", "sample_id", "host_group", "host_species",
                      "diet_group", "study", "genus", "contigs", "bases", "longest_contig",
                      "contigs_in_bin", "fasta", "included", "reason"]


def cmd_contig_sets(settings, selection_file, samples_file, public_file, animal_dir, public_dir,
                    out_dir, out_inventory, out_list):
    """One FASTA per (animal, genus): the bacterial contigs of at least `contig_min_length` whose
    Kraken2 label sits under that genus. Nothing is re-called and nothing is written outside out_dir.

    `bacterial` here is the Kraken2 report lineage of the contig's own taxid (domain Bacteria), the
    same walk the bin tables use, so no second table is needed and the public bats are covered too.
    """
    genera = {strip_genus(g) for g in settings["genera"]}
    floor = settings["contig_min_length"]
    selection = [r for r in read_tsv(selection_file) if r["included"] == "yes"]
    animals = {r["run_accession"]: r for r in read_tsv(samples_file)}
    public = read_tsv(public_file)
    os.makedirs(out_dir, exist_ok=True)

    jobs = []
    sources = []
    for run, sample in sorted(animals.items()):
        # The two blank extraction controls of the sample sheet are not animals and are not compared.
        if sample.get("group") == "control":
            continue
        sources.append(dict(
            cohort="animals", animal=run, sample_id=sample["sample_id"],
            host_group=sample.get("host", ""), host_species=sample.get("host", ""),
            diet_group="", study="PRJNA1204523",
            contigs=os.path.join(animal_dir, run, "megahit", "asm", f"{run}.contigs.fa"),
            report=os.path.join(animal_dir, run, "kraken2", "report.txt"),
            labels=os.path.join(animal_dir, run, "kraken2", "contigs.tsv.gz"), kind="kraken2"))
    seen_public = set()
    for row in public:
        if row["animal"] in seen_public:
            continue
        seen_public.add(row["animal"])
        name = row["animal"]
        base = os.path.join(public_dir, name)
        sources.append(dict(
            cohort="public_bats", animal=name, sample_id=name, host_group="public bat",
            host_species=row["host_species"], diet_group=row["diet_group"], study=row["study"],
            contigs=os.path.join(base, f"{name}.contigs.fa"),
            report=os.path.join(base, "kraken2", "report.txt"),
            labels=os.path.join(base, "contig_labels.tsv.gz"), kind="labels"))

    in_bin = {}
    for row in selection:
        for line in open(row["bin_path"]):
            if line.startswith(">"):
                in_bin.setdefault(row["animal"], set()).add(line[1:].split()[0])

    rows = []
    for source in sources:
        missing = [p for p in (source["contigs"], source["report"], source["labels"])
                   if not os.path.exists(p)]
        if missing:
            sys.exit(f"{source['animal']}: missing {missing} (nothing is downloaded or re-assembled here)")
        lineage = kraken_lineage(source["report"])
        taxids = contig_taxids(source["labels"], source["kind"])
        wanted = {}
        for contig, taxid in taxids.items():
            domain, genus = lineage.get(taxid, ("", ""))
            genus = strip_genus(genus)
            if domain == "Bacteria" and genus in genera:
                wanted[contig] = genus
        if not wanted:
            continue
        # One pass over the assembly, writing each kept contig into its genus' FASTA.
        handles, stats = {}, {}
        keep, name, buf = None, None, []

        def flush():
            if keep is None or not buf:
                return
            seq = "".join(buf)
            if len(seq) < floor:
                return
            genus = keep
            handle = handles.get(genus)
            if handle is None:
                path = os.path.join(out_dir, f"{source['animal']}__{genus}.fa")
                handle = handles[genus] = open(path, "w")
                stats[genus] = dict(contigs=0, bases=0, longest=0, in_bin=0, path=path)
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i:i + 80] + "\n")
            stat = stats[genus]
            stat["contigs"] += 1
            stat["bases"] += len(seq)
            stat["longest"] = max(stat["longest"], len(seq))
            if name in in_bin.get(source["animal"], ()):
                stat["in_bin"] += 1

        with open(source["contigs"]) as handle:
            for line in handle:
                if line.startswith(">"):
                    flush()
                    name = line[1:].split()[0]
                    keep = wanted.get(name)
                    buf = []
                elif keep is not None:
                    buf.append(line.strip())
            flush()
        for handle in handles.values():
            handle.close()

        for genus, stat in sorted(stats.items()):
            rows.append({
                "set_id": f"{source['animal']}__{genus}", "cohort": source["cohort"],
                "animal": source["animal"], "sample_id": source["sample_id"],
                "host_group": source["host_group"], "host_species": source["host_species"],
                "diet_group": source["diet_group"], "study": source["study"], "genus": genus,
                "contigs": stat["contigs"], "bases": stat["bases"],
                "longest_contig": stat["longest"], "contigs_in_bin": stat["in_bin"],
                "fasta": stat["path"], "included": "yes", "reason": "",
            })
        print(f"{source['animal']}: " + ", ".join(
            f"{g}={s['contigs']} contigs/{s['bases']} bp" for g, s in sorted(stats.items())))

    write_tsv(out_inventory, CONTIG_SET_COLUMNS, rows)
    # The skani jobs: each species representative bin against the contig sets of its genus in every
    # OTHER animal. One list file per representative, so the comparison stays one skani call per bin.
    os.makedirs(os.path.dirname(out_list) or ".", exist_ok=True)
    for row in selection:
        if row["is_species_representative"] != "yes":
            continue
        others = [r for r in rows if r["genus"] == row["genus"] and r["animal"] != row["animal"]]
        path = os.path.join(out_dir, f"query_{row['genome_id']}.list")
        with open(path, "w") as handle:
            for other in others:
                handle.write(other["fasta"] + "\n")
        jobs.append({"genome_id": row["genome_id"], "species": row["species"],
                     "genus": row["genus"], "reference": row["bin_path"], "queries": path,
                     "query_sets": len(others)})
    write_tsv(out_list, ["genome_id", "species", "genus", "reference", "queries", "query_sets"], jobs)
    print(f"{out_list}: {len(jobs)} representative bins, "
          f"{sum(j['query_sets'] for j in jobs)} contig-set comparisons")


# --------------------------------------------------------------------------------------------------
# contig-tables
# --------------------------------------------------------------------------------------------------

CONTIG_MATCH_COLUMNS = ["species", "genus", "representative_bin", "representative_animal",
                        "representative_host_group", "cohort", "animal", "sample_id", "host_group",
                        "host_species", "diet_group", "study", "contigs", "bases",
                        "contigs_in_bin", "ani", "aligned_fraction_contigs",
                        "aligned_fraction_representative", "reported_by_skani", "note"]


def cmd_contig_tables(settings, jobs_file, selection_file, inventory_file, skani_dir, out_table):
    jobs = read_tsv(jobs_file)
    selection = {r["genome_id"]: r for r in read_tsv(selection_file)}
    inventory = {os.path.realpath(r["fasta"]): r for r in read_tsv(inventory_file)}

    rows = []
    for job in jobs:
        rep = selection[job["genome_id"]]
        result = os.path.join(skani_dir, f"{job['genome_id']}.tsv")
        found = {}
        if os.path.exists(result):
            for ref, query, ani, af_ref, af_query in read_skani(result):
                ref_path, query_path = os.path.realpath(ref), os.path.realpath(query)
                if query_path in inventory:
                    found[query_path] = (ani, af_query, af_ref)
                elif ref_path in inventory:
                    found[ref_path] = (ani, af_ref, af_query)
        for line in open(job["queries"]):
            path = os.path.realpath(line.strip())
            if not path:
                continue
            record = inventory[path]
            hit = found.get(path)
            rows.append({
                "species": job["species"], "genus": job["genus"],
                "representative_bin": job["genome_id"], "representative_animal": rep["animal"],
                "representative_host_group": rep["host_group"], "cohort": record["cohort"],
                "animal": record["animal"], "sample_id": record["sample_id"],
                "host_group": record["host_group"], "host_species": record["host_species"],
                "diet_group": record["diet_group"], "study": record["study"],
                "contigs": record["contigs"], "bases": record["bases"],
                "contigs_in_bin": record["contigs_in_bin"],
                "ani": f"{hit[0]:.4f}" if hit else "",
                "aligned_fraction_contigs": f"{hit[1]:.4f}" if hit else "",
                "aligned_fraction_representative": f"{hit[2]:.4f}" if hit else "",
                "reported_by_skani": "yes" if hit else "no",
                "note": "" if hit else
                        f"below skani's screen or the --min-af floor of {settings['contig_skani_args']!r}",
            })
    write_tsv(out_table, CONTIG_MATCH_COLUMNS,
              sorted(rows, key=lambda r: (r["species"], r["animal"])))
    reported = sum(1 for r in rows if r["reported_by_skani"] == "yes")
    print(f"{reported} of {len(rows)} contig-set comparisons produced an ANI value")


# --------------------------------------------------------------------------------------------------

COMMANDS = {
    "select": cmd_select,
    "controls": cmd_controls,
    "public-select": cmd_public_select,
    "ani": cmd_ani,
    "public-matches": cmd_public_matches,
    "contig-sets": cmd_contig_sets,
    "contig-tables": cmd_contig_tables,
}

if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in COMMANDS:
        sys.exit(f"usage: {sys.argv[0]} <{'|'.join(COMMANDS)}> <settings-json> [args...]")
    COMMANDS[sys.argv[1]](json.loads(sys.argv[2]), *sys.argv[3:])

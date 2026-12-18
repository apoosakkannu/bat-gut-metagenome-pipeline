"""Genome size, gene count and GC content for every genome of the Escherichia pathotype comparison.

The six Escherichia bins of the Stage 3m analysis set and the panel of pinned reference genomes go
through one measurement each, so a bin's size can be read against the pathotype group it sits nearest.
Nothing is re-assembled, re-binned or re-called: the genome list and the pyrodigal gene calls of
`escherichia_pathotype` are read as they stand, and the only new measurement here is base composition.

Subcommands (one per rule in workflow/rules/escherichia_genome_sizes.smk):

  sizes   <genomes.tsv> <proteins.tsv> <ref_meta.tsv> <genome_sizes.tsv>
          One row per genome: contigs, bases, size in Mb, contig N50, gene count, genes per Mb, GC
          content, ambiguous bases and coding density.
  ranges  <genome_sizes.tsv> '<settings json>' <genome_size_ranges.tsv>
          The range of each measurement per group, at two grains: the pathotype of the panel row and
          the panel group it was pinned into. The bins are a group of their own at both grains.
  join    <genome_sizes.tsv> <escherichia_pathotype.tsv> <out.tsv>
          The pathotype comparison table with the size, gene-count and GC columns inserted after its
          identity columns, so the measurements travel with the calls they explain.

A size measured here is the size of the assembly that was fetched or binned, not the size of the
organism's genome: a draft bin is a lower bound on its lineage's genome, and the gap fraction in
`supermatrix_taxa.tsv` of the pathotype run is the companion number that says how incomplete it is.
"""

import csv
import json
import statistics
import sys

SIZE_COLS = ["genome_id", "kind", "label", "panel_group", "pathotype", "species", "strain",
             "assembly_level", "contigs", "bp", "size_mb", "contig_n50_bp", "longest_contig_bp",
             "genes", "genes_per_mb", "gc_percent", "ambiguous_bp", "ambiguous_percent",
             "coding_density_percent"]
RANGE_COLS = ["grouping", "group", "n", "size_mb_min", "size_mb_median", "size_mb_max",
              "genes_min", "genes_median", "genes_max", "gc_percent_min", "gc_percent_median",
              "gc_percent_max", "contigs_min", "contigs_median", "contigs_max", "members"]
# The three measurements the comparison is about; everything else in the range table is context.
MEASURES = [("size_mb", "size_mb", 2), ("genes", "genes", 0), ("gc_percent", "gc_percent", 2),
            ("contigs", "contigs", 0)]


# ---------------------------------------------------------------- small helpers

def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=cols, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def iter_fasta(path):
    """Sequences of a FASTA file, header and sequence, without holding the whole file."""
    name, chunks = None, []
    with open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def n50(lengths):
    """The contig N50: the length at which half the assembly sits on contigs that long or longer."""
    if not lengths:
        return 0
    ordered = sorted(lengths, reverse=True)
    half, running = sum(ordered) / 2.0, 0
    for length in ordered:
        running += length
        if running >= half:
            return length
    return ordered[-1]


def composition(fasta):
    """Base composition of one assembly.

    GC is counted over the unambiguous bases only, so an assembly with many Ns is not reported as
    GC-poor for that reason alone; the ambiguous bases are counted and reported beside it.
    """
    counts = {base: 0 for base in "ACGT"}
    lengths, total, ambiguous = [], 0, 0
    for _header, seq in iter_fasta(fasta):
        seq = seq.upper()
        lengths.append(len(seq))
        total += len(seq)
        for base in "ACGT":
            counts[base] += seq.count(base)
        ambiguous += len(seq) - sum(seq.count(base) for base in "ACGT")
    unambiguous = sum(counts.values())
    gc = 100.0 * (counts["G"] + counts["C"]) / unambiguous if unambiguous else None
    return {"contigs": len(lengths), "bp": total, "ambiguous_bp": ambiguous, "gc_percent": gc,
            "contig_n50_bp": n50(lengths), "longest_contig_bp": max(lengths) if lengths else 0}


def coding_bp(faa):
    """Coding bases from the protein FASTA: each residue is a codon, plus the stop codon pyrodigal
    strips from the sequence it writes."""
    return sum((len(seq) + 1) * 3 for _header, seq in iter_fasta(faa))


def rounded(value, digits):
    if value is None:
        return ""
    return round(value, digits) if digits else int(round(value))


# ---------------------------------------------------------------- sizes

def cmd_sizes(genomes_tsv, proteins_tsv, ref_meta_tsv, out_tsv):
    """One row per genome of the comparison: size, gene count and base composition."""
    proteins = {r["genome_id"]: r for r in read_tsv(proteins_tsv)}
    meta = {r["refseq_accession"]: r for r in read_tsv(ref_meta_tsv)}
    rows = []
    for g in read_tsv(genomes_tsv):
        gid = g["genome_id"]
        p = proteins.get(gid)
        if p is None:
            sys.exit(f"no pyrodigal gene calls for {gid}: rerun escherichia_pathotype_proteins")
        comp = composition(g["fasta"])
        if comp["bp"] != int(p["bp"]):
            # The gene calls and the measurement must be of the same FASTA, or the two halves of a row
            # describe different assemblies.
            sys.exit(f"{gid}: {comp['bp']} bp measured but the gene calls were made on {p['bp']} bp")
        genes = int(p["proteins"])
        m = meta.get(gid, {})
        size_mb = comp["bp"] / 1e6
        rows.append({
            "genome_id": gid, "kind": g["kind"], "label": g["label"],
            "panel_group": g["panel_group"], "pathotype": g["pathotype"],
            "species": m.get("species", ""), "strain": m.get("strain", ""),
            "assembly_level": m.get("assembly_level", ""),
            "contigs": comp["contigs"], "bp": comp["bp"], "size_mb": rounded(size_mb, 2),
            "contig_n50_bp": comp["contig_n50_bp"], "longest_contig_bp": comp["longest_contig_bp"],
            "genes": genes, "genes_per_mb": rounded(genes / size_mb, 1) if size_mb else "",
            "gc_percent": rounded(comp["gc_percent"], 2),
            "ambiguous_bp": comp["ambiguous_bp"],
            "ambiguous_percent": rounded(100.0 * comp["ambiguous_bp"] / comp["bp"], 4)
            if comp["bp"] else "",
            "coding_density_percent": rounded(100.0 * coding_bp(p["faa"]) / comp["bp"], 2)
            if comp["bp"] else "",
        })
        print(f"{gid}\t{rows[-1]['size_mb']} Mb\t{genes} genes\t{rows[-1]['gc_percent']}% GC")
    write_tsv(out_tsv, rows, SIZE_COLS)
    print("genomes:", len(rows), "bins:", sum(1 for r in rows if r["kind"] == "bin"))


# ---------------------------------------------------------------- ranges

def summarise(label, grouping, members):
    row = {"grouping": grouping, "group": label, "n": len(members),
           "members": ";".join(m["label"] for m in members)}
    for name, column, digits in MEASURES:
        values = [float(m[column]) for m in members if m[column] != ""]
        if not values:
            row[f"{name}_min"] = row[f"{name}_median"] = row[f"{name}_max"] = ""
            continue
        row[f"{name}_min"] = rounded(min(values), digits)
        row[f"{name}_median"] = rounded(statistics.median(values), digits)
        row[f"{name}_max"] = rounded(max(values), digits)
    return row


def cmd_ranges(sizes_tsv, settings, out_tsv):
    """The range of each measurement per group, at the pathotype grain and the panel-group grain.

    The two grains answer different questions and are kept in one table with a `grouping` column rather
    than two files: `pathotype` puts every uropathogenic reference together whatever list it came from,
    while `panel_group` keeps the ECOR collection, the Shigella species and the marmotae genomes apart.
    A bin has no pathotype and no panel group, so the bins form the group `bin` at both grains and are
    never pooled into a reference group.
    """
    s = json.loads(settings)
    rows = read_tsv(sizes_tsv)
    out = []
    for grouping in s.get("groupings", ["pathotype", "panel_group"]):
        groups = {}
        for r in rows:
            key = r["kind"] if r["kind"] == "bin" else (r[grouping] or "na")
            groups.setdefault(key, []).append(r)
        for key in sorted(groups, key=lambda k: (k == "bin", k)):
            out.append(summarise(key, grouping, groups[key]))
        out.append(summarise("all genomes", grouping, rows))
    write_tsv(out_tsv, out, RANGE_COLS)
    for r in out:
        print(f"{r['grouping']}\t{r['group']}\tn={r['n']}\t"
              f"{r['size_mb_min']}-{r['size_mb_max']} Mb\t{r['genes_min']}-{r['genes_max']} genes\t"
              f"{r['gc_percent_min']}-{r['gc_percent_max']}% GC")


# ---------------------------------------------------------------- join

def cmd_join(sizes_tsv, pathotype_tsv, out_tsv):
    """The pathotype comparison table with the measurements inserted after its identity columns."""
    sizes = {r["genome_id"]: r for r in read_tsv(sizes_tsv)}
    added = ["contigs", "bp", "size_mb", "contig_n50_bp", "genes", "genes_per_mb", "gc_percent",
             "ambiguous_bp", "coding_density_percent"]
    rows = read_tsv(pathotype_tsv)
    if not rows:
        sys.exit(f"{pathotype_tsv} has no rows")
    cols = list(rows[0].keys())
    # After the identity block (genome_id, kind, label, panel_group, pathotype, serotype_published),
    # which is where a reader looks for what a row is before reading what was called on it.
    at = cols.index("serotype_published") + 1 if "serotype_published" in cols else 5
    out_cols = cols[:at] + added + cols[at:]
    missing = [r["genome_id"] for r in rows if r["genome_id"] not in sizes]
    if missing:
        sys.exit(f"no size measurement for {len(missing)} genomes, first {missing[0]}")
    for r in rows:
        r.update({c: sizes[r["genome_id"]][c] for c in added})
    write_tsv(out_tsv, rows, out_cols)
    print("rows:", len(rows), "columns:", len(out_cols), f"(+{len(added)})")


# ---------------------------------------------------------------- entry point

COMMANDS = {"sizes": cmd_sizes, "ranges": cmd_ranges, "join": cmd_join}


def main(argv):
    if len(argv) < 2 or argv[1] not in COMMANDS:
        sys.exit(__doc__)
    COMMANDS[argv[1]](*argv[2:])


if __name__ == "__main__":
    main(sys.argv)

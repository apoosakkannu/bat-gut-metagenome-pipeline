#!/usr/bin/env python3
"""Table 5 of the birds-bat manuscript: every culture-panel resistance-gene call of the Nathusius bat batch,
with where it came from.

Usage: python3 make_table5.py results/bat_panel_origin/bat_panel_origin.tsv out.tsv

One row per call of the origin table, unfiltered: no row is dropped and no column is recomputed. The gene, the
sample, the evidence level, the closest reference allele and the species that reference comes from, the identity
to it, the Kraken2 species of the Stage 3c contig carrying the call, that contig's geNomad plasmid score and the
native / acquired call all come from `docs/bat_panel_origin.tsv` (rule `bat_panel_origin`). The only derived
column is the allele name, parsed out of the reference identifier so that the ResFinder and AMRFinderPlus routes
read the same way: `blaACC-3_1_AF180958` and `WP_...|NG_067167.1|1|1|qnrB96|qnrB|...` both give the allele.

Rows are sorted by gene, then by sample, with digit runs in the sample name compared as numbers.
"""
import re
import sys

import pandas as pd

LEVELS = {"reads_3b": "reads", "contigs_3c": "contigs", "search": "reads (targeted search)"}
# ResFinder reference identifiers are <allele>_<variant>_<accession>, e.g. blaACC-3_1_AF180958.
RESFINDER = re.compile(r"^(.+)_\d+_[A-Z]{1,4}[0-9._]+$")


def allele(reference, gene):
    """Allele name of a reference identifier; falls back to the panel's gene name."""
    if "|" in reference:  # AMRFinderPlus: protein|accession|...|allele|gene|product [coords]
        parts = reference.split(" ")[0].split("|")
        return parts[4] if len(parts) > 5 and parts[4] else gene
    m = RESFINDER.match(reference)
    return m.group(1) if m else (reference or gene)


def sample_key(name):
    """Natural sort key: digit runs compare as numbers, text as lowercase; a number sorts before text."""
    return tuple((0, int(p), "") if p.isdigit() else (1, 0, p.lower()) for p in re.split(r"(\d+)", name) if p)


def main(origin, out):
    o = pd.read_csv(origin, sep="\t", dtype=str, keep_default_na=False)
    if o.empty:
        sys.exit("origin table is empty")
    unknown = set(o.reference_route) - set(LEVELS)
    if unknown:
        sys.exit(f"unknown evidence levels: {sorted(unknown)}")

    t = pd.DataFrame({
        "Gene": o.panel_gene,
        "Sample": o.sample_id,
        "Level": o.reference_route.map(LEVELS),
        "Closest reference allele": [allele(r, g) for r, g in zip(o.closest_reference, o.panel_gene)],
        "Reference species": o.closest_reference_species,
        "Identity (%)": o.identity,
        "Contig species": o.contig_species,
        "Plasmid score": o.plasmid_score,
        "Origin call": o.origin_call,
    })
    t = t.sort_values(["Gene", "Sample"], key=lambda c: c.map(sample_key) if c.name == "Sample" else c.str.lower())
    t.to_csv(out, sep="\t", index=False)

    print(f"{len(t)} calls, {t.Sample.nunique()} samples, {t.Gene.nunique()} genes")
    print("origin calls:", t["Origin call"].value_counts().to_dict())
    print("with a contig call:", int((t["Contig species"] != "").sum()))
    print()
    print(t.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])

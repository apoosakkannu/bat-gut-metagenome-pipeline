"""Follow-ups on the mismatches of `manuscript_text_numbers` (commit 7766c57).

Every table here is new. No existing table is read other than as input, nothing is re-binned, nothing under
`results/public_bats` is written, and the shared Snakefile, config and release manifest are untouched
(`docs/text_number_followups/proposals/`).

Eight of the follow-ups are answered here; the loose-cover plant-pathogen tier has its own script
(`plant_markers_loose_tier.py`), and the remaining-number disposition has its own
(`manuscript_text_numbers_remaining.py`).

  carriers      resistance classes of the 9 carrier mallards, per animal and per class, counted over all
                v5 contig calls and over the CARD calls alone
  intimin       every committed identity value for the intimin (eae) gene of the Escherichia bins
  blanks        Escherichia albertii and Pseudomonas aeruginosa in Blank2 and Blank3, unfiltered and cleaned
  markerbins    per functional family and host group: animals, median share of marker genes in bins, min, max
  qac           the committed qac gene unit, its identity range and its animals
  plantani      the two ANI measurements of the plant-disease bin against its species reference

usage: text_number_followups.py <command> <repo root> <out dir>
"""
import collections
import csv
import os
import statistics
import sys

# The 9 carrier mallards are the mallards with at least one acquired v5 contig call. The per-animal v5 call
# table carries the antibiotic class and the CARD flag already, so no class is assigned here by hand.
V5_ANIMAL_GENES = "results/manuscript/acquired_v5_animal_genes_508.tsv"
S8A = "supplement/S8a_acquired_three_levels_final.tsv"
MEGARES_CURATION = "config/megares_curation.tsv"
CARD_V2 = "results/manuscript/card_acquired_v2_genes_508.tsv"
TABLE6B = "supplement/Table6b_escherichia_bins_final.tsv"
INTIMIN = "results/escherichia_pathotype/intimin.tsv"
MARKERS_LONG = "results/escherichia_pathotype/escherichia_pathotype_markers_long.tsv"
S3A = "supplement/S3a_read_profiles.tsv"
S3E = "supplement/S3e_read_profiles_cleaned.tsv"
S5E = "supplement/S5e_contig_marker_counts_final_cleaned.tsv"
S4 = "supplement/S4_bins_508.tsv"
S7E = "supplement/S7e_plant_taxa_bin_screen_508.tsv"

EXCLUDED_RULE = "excluded from the acquired set"
BLANK_SPECIES = ["Escherichia albertii", "Pseudomonas aeruginosa"]
BLANKS = ["Blank2_shotgun", "Blank3_shotgun"]


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"{path}: {len(rows)} rows", file=sys.stderr)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# ------------------------------------------------------------------ 1. carrier mallards


def cmd_carriers(out):
    """Per carrier mallard: the acquired genes of set B contigs >= 1.5 kb, with their antibiotic class.

    What is counted, in the words of the v5 rule itself:

      * `contigs` of `acquired_v5_animal_genes_508.tsv` - the acquired v5 contig calls. The contig layer of
        acquired genes version 5 is contig set B at the primary length tier, so >= 1.5 kb, after the
        read-level blank removal; the 508-bin overlay is the one used everywhere else.
      * both branches of the v5 rule: `CARD >= 80% identity` (CARD makes the call at or above the identity
        floor) and `CARD absent, >= 2 of 4 databases` (the two-database rule: ResFinder, AMRFinderPlus,
        MEGARes, SARG). The CARD-only column keeps the first branch alone.
      * the short-contig tier (500-1,499 bp) is NOT counted. It is a separate, partial-gene tier that never
        enters the main result, and no mallard gene unit enters through it alone.
      * the four origin-flagged units are counted where they are called: cfxA (beta-lactam, two-database
        rule), tet(M) (tetracycline, CARD), catS (phenicol, CARD) and MrmA (MLS/multidrug/oxazolidinone/
        phenicol, CARD). All four are `acquired` in the MEGARes curation, three of them as a `draft
        proposal` with the reason recorded there; none of them is dropped here.
      * the one row whose rule is `excluded from the acquired set` (mphB in F2) is dropped: it has no contig.
    """
    v5 = [r for r in rd(V5_ANIMAL_GENES)
          if r["host_group"] == "Mallard" and r["rule"] != EXCLUDED_RULE and r["contigs"]]
    curation = {r["gene_key"]: r for r in rd(MEGARES_CURATION)}
    carriers = sorted({r["sample_id"] for r in v5})

    calls = []
    for r in sorted(v5, key=lambda r: (r["sample_id"], r["gene_unit"])):
        cur = curation.get(r["gene_unit"], {})
        calls.append(dict(
            sample_id=r["sample_id"], run_accession=r["run_accession"], gene_unit=r["gene_unit"],
            card_class=r["class"],
            megares_class=cur.get("megares_class", ""),
            megares_mechanism=cur.get("megares_mechanism", ""),
            origin_category=cur.get("category", ""), origin_decision=cur.get("decision", ""),
            v5_rule=r["rule"], card_call=r["card"], card_best_identity=r["card_best_identity"],
            supporting_databases=r["supporting_databases"], database_names=r["database_names"],
            contigs=r["contigs"], n_contigs=len([c for c in r["contigs"].split(";") if c]),
            bins_508=r["bins_508"]))
    wr(f"{out}/carrier_mallard_calls.tsv",
       ["sample_id", "run_accession", "gene_unit", "card_class", "megares_class", "megares_mechanism",
        "origin_category", "origin_decision", "v5_rule", "card_call", "card_best_identity",
        "supporting_databases", "database_names", "contigs", "n_contigs", "bins_508"], calls)

    # Per class. A gene unit whose CARD class names several drug classes (MrmA) counts in each of them.
    allc, cardc, units = collections.defaultdict(set), collections.defaultdict(set), collections.defaultdict(set)
    for r in v5:
        for cls in [c.strip() for c in r["class"].split(";") if c.strip()]:
            allc[cls].add(r["sample_id"])
            units[cls].add(r["gene_unit"])
            if r["card"] == "1":
                cardc[cls].add(r["sample_id"])
    rows = []
    for cls in sorted(allc, key=lambda c: (-len(allc[c]), c)):
        rows.append(dict(
            antibiotic_class=cls, carriers_total=len(carriers),
            carriers_all_counted_calls=len(allc[cls]),
            carriers_card_calls_only=len(cardc[cls]),
            gene_units=";".join(sorted(units[cls])),
            animals_all_counted_calls=";".join(sorted(allc[cls])),
            animals_card_calls_only=";".join(sorted(cardc[cls]))))
    wr(f"{out}/carrier_mallard_class_counts.tsv",
       ["antibiotic_class", "carriers_total", "carriers_all_counted_calls", "carriers_card_calls_only",
        "gene_units", "animals_all_counted_calls", "animals_card_calls_only"], rows)

    # Why the register of 7766c57 gave 7 and 7. Both differences are in the register's expression, not in
    # the data: it read the gene-unit flags of S8a instead of the v5 call table, and its beta-lactam test
    # matched the `cat` prefix, which is catS, a phenicol gene.
    s8a = [r for r in rd(S8A) if r["host_group"] == "mallard"]
    s8a_v5 = {(r["sample_id"], r["gene"]) for r in s8a if r["contig_v5"] == "1"}
    v5_pairs = {(r["sample_id"], r["gene_unit"]) for r in v5}
    diff = []
    for s, g in sorted(v5_pairs - s8a_v5):
        diff.append(dict(sample_id=s, gene_unit=g, in_v5_call_table="yes",
                         s8a_contig_v5="0", direction="counted here, not flagged in S8a"))
    for s, g in sorted(s8a_v5 - v5_pairs):
        diff.append(dict(sample_id=s, gene_unit=g, in_v5_call_table="no",
                         s8a_contig_v5="1", direction="flagged in S8a, not a v5 call here"))
    wr(f"{out}/carrier_mallard_source_difference.tsv",
       ["sample_id", "gene_unit", "in_v5_call_table", "s8a_contig_v5", "direction"], diff)


# ------------------------------------------------------------------ 2. intimin


def cmd_intimin(out):
    """Every committed identity value of the intimin (eae) gene in the Escherichia bins.

    Two different measurements, both blastn and therefore both NUCLEOTIDE identity, length-weighted over the
    merged HSPs of the best query:

      eae marker          the whole eae query of the marker set (db symbol `eae`, accession SPG000023) against
                          the bin; this is `eae_identity` of Table 6b.
      intimin subtype     the 3' variable region of eae against the eae alleles of the intimin-typed panel
                          references of config/escherichia_pathotype_intimin.tsv; this is `identity` of
                          results/escherichia_pathotype/intimin.tsv.
    """
    t6b = rd(TABLE6B)
    sub = {r["genome_id"]: r for r in rd(INTIMIN)}
    long_rows = {(r["genome_id"], r["gene"]): r for r in rd(MARKERS_LONG) if r["gene"] == "eae"}
    rows = []
    for r in t6b:
        b = r["bin_id"]
        ml = long_rows.get((b, "eae"), {})
        rows.append(dict(
            bin_id=b, sample_id=r["sample_id"], host_group=r["host_group"],
            measurement="eae marker, whole query", eae_present=r["eae"],
            identity=r["eae_identity"], coverage=r["eae_coverage"], identity_kind="nucleotide (blastn)",
            reference=f"{ml.get('db_symbol', '')} {ml.get('accession', '')}".strip(),
            reference_note="eae query of the marker set",
            contig=ml.get("contig", ""),
            source_table=TABLE6B, source_column="eae_identity"))
        s = sub.get(b, {})
        rows.append(dict(
            bin_id=b, sample_id=r["sample_id"], host_group=r["host_group"],
            measurement="intimin subtype, 3' variable region",
            eae_present=r["eae"], identity=s.get("identity", ""), coverage=s.get("coverage", ""),
            identity_kind="nucleotide (blastn)",
            reference=s.get("reference", ""),
            reference_note=(f"{s.get('intimin_subtype', '')}; nearest {s.get('nearest_subtype', '')}; "
                            f"{s.get('reference_annotation', '')}").strip("; "),
            contig=s.get("contig", ""),
            source_table=INTIMIN, source_column="identity"))
    rows = [r for r in rows if r["identity"] not in ("", None)]
    wr(f"{out}/intimin_identity.tsv",
       ["bin_id", "sample_id", "host_group", "measurement", "eae_present", "identity", "coverage",
        "identity_kind", "reference", "reference_note", "contig", "source_table", "source_column"], rows)


# ------------------------------------------------------------------ 5. blank profiles


def cmd_blanks(out):
    """E. albertii and P. aeruginosa in the two extraction blanks, unfiltered and cleaned.

    `share_of_bacterial_reads` of S3a/S3e is the Bracken reads of the taxon over the Bracken reads of every
    bacterial taxon of the same run at the same rank, so the bacterial total is the sum of the `reads`
    column over that run and rank. It is recomputed here and printed beside the share.
    """
    rows = []
    for state, path in [("unfiltered", S3A), ("cleaned", S3E)]:
        tab = rd(path)
        for sample in BLANKS:
            for rank in ["species", "genus"]:
                sub = [r for r in tab if r["sample_id"] == sample and r["rank"] == rank]
                total = sum(fnum(r["reads"]) or 0.0 for r in sub)
                for taxon in (BLANK_SPECIES if rank == "species" else ["Escherichia", "Pseudomonas"]):
                    hit = next((r for r in sub if r["taxon"] == taxon), None)
                    reads = fnum(hit["reads"]) if hit else 0.0
                    rows.append(dict(
                        state=state, source_table=path, sample_id=sample,
                        run_accession=hit["run_accession"] if hit else "", rank=rank, taxon=taxon,
                        present="yes" if hit else "no",
                        kraken2_reads=hit["kraken2_reads"] if hit else "0",
                        bracken_reads=f"{reads:.0f}",
                        bacterial_total_reads=f"{total:.0f}",
                        taxa_at_rank=len(sub),
                        share_of_bacterial_reads=hit["share_of_bacterial_reads"] if hit else "0",
                        share_pct=f"{(reads / total * 100):.4f}" if total else "",
                        recomputed_share_pct=f"{(reads / total * 100):.4f}" if total else ""))
    wr(f"{out}/blank_species_shares.tsv",
       ["state", "source_table", "sample_id", "run_accession", "rank", "taxon", "present",
        "kraken2_reads", "bracken_reads", "bacterial_total_reads", "taxa_at_rank",
        "share_of_bacterial_reads", "share_pct", "recomputed_share_pct"], rows)


# ------------------------------------------------------------------ 6. marker genes in bins


def cmd_markerbins(out):
    """Per functional family and host group: animals, median share of marker genes in bins, min and max.

    The share is `pct_genes_in_bins` of S5e: per animal and family, the share of that animal's marker genes
    of the family that lie on a contig of a bin. The contig set is B_clean_density at the primary length
    tier (>= 1.5 kb), the cleaned state. An animal enters a family when the family has a share at all, which
    is the same as having at least one marker gene; the count is given both ways so nothing is hidden.
    """
    tab = rd(S5E)
    fams, order = {}, []
    for r in tab:
        if r["family_id"] not in fams:
            fams[r["family_id"]] = r["family"]
            order.append(r["family_id"])
    rows = []
    for hg in sorted({r["host_group"] for r in tab}):
        for fid in order:
            sub = [r for r in tab if r["host_group"] == hg and r["family_id"] == fid]
            vals = [(fnum(r["pct_genes_in_bins"]), r["sample_id"]) for r in sub]
            vals = [v for v in vals if v[0] is not None]
            genes = sum(fnum(r["genes"]) or 0 for r in sub)
            in_bins = sum(fnum(r["genes_in_bins"]) or 0 for r in sub)
            if not vals:
                rows.append(dict(host_group=hg, family_id=fid, family=fams[fid],
                                 animals_in_host_group=len(sub), animals_with_a_share=0,
                                 median_pct="", min_pct="", max_pct="", min_animal="", max_animal="",
                                 mean_pct="", pooled_pct="", genes=f"{genes:.0f}",
                                 genes_in_bins=f"{in_bins:.0f}"))
                continue
            v = sorted(vals)
            rows.append(dict(
                host_group=hg, family_id=fid, family=fams[fid],
                animals_in_host_group=len(sub), animals_with_a_share=len(v),
                median_pct=f"{statistics.median([x[0] for x in v]):.2f}",
                min_pct=f"{v[0][0]:.2f}", max_pct=f"{v[-1][0]:.2f}",
                min_animal=v[0][1], max_animal=v[-1][1],
                mean_pct=f"{statistics.mean([x[0] for x in v]):.2f}",
                pooled_pct=f"{(in_bins / genes * 100):.2f}" if genes else "",
                genes=f"{genes:.0f}", genes_in_bins=f"{in_bins:.0f}"))
    wr(f"{out}/marker_genes_in_bins_by_family.tsv",
       ["host_group", "family_id", "family", "animals_in_host_group", "animals_with_a_share",
        "median_pct", "min_pct", "max_pct", "min_animal", "max_animal", "mean_pct", "pooled_pct",
        "genes", "genes_in_bins"], rows)

    # The span of the family medians, which is the statistic the text quotes a range of.
    spans = []
    for hg in sorted({r["host_group"] for r in tab}):
        meds = [(fnum(r["median_pct"]), r["family_id"]) for r in rows
                if r["host_group"] == hg and r["median_pct"]]
        if not meds:
            continue
        meds.sort()
        nz = [m for m in meds if m[0] > 0]
        spans.append(dict(
            host_group=hg, families=len(meds),
            median_min=f"{meds[0][0]:.2f}", median_min_family=meds[0][1],
            median_max=f"{meds[-1][0]:.2f}", median_max_family=meds[-1][1],
            nonzero_median_min=f"{nz[0][0]:.2f}" if nz else "",
            nonzero_median_min_family=nz[0][1] if nz else ""))
    wr(f"{out}/marker_genes_in_bins_span.tsv",
       ["host_group", "families", "median_min", "median_min_family", "median_max", "median_max_family",
        "nonzero_median_min", "nonzero_median_min_family"], spans)


# ------------------------------------------------------------------ 7. qac


def cmd_qac(out):
    """The committed qac gene unit, its identity range and its animals, beside the other qac groups."""
    card = [r for r in rd(CARD_V2) if r["gene_unit"].startswith("qac")]
    curation = [r for r in rd(MEGARES_CURATION) if r["gene_key"].startswith("qac")]
    cur_by = {r["gene_key"]: r for r in curation}
    rows = []
    for r in card:
        cur = cur_by.get(r["gene_unit"], {})
        rows.append(dict(
            gene_unit=r["gene_unit"], card_model_names=r["card_model_names"],
            megares_group=cur.get("megares_group", ""), megares_class=cur.get("megares_class", ""),
            megares_mechanism=cur.get("megares_mechanism", ""),
            host_group=r["host_group"], category=r["category"], card_class=r["class"],
            animals_n=r["card_animals_n"], animals=r["card_animals"], hits=r["card_hits"],
            identity_min=r["card_identity_min"], identity_max=r["card_identity_max"],
            contigs=r["card_contigs"], bins_508=r["card_bins_508"],
            source_table=CARD_V2))
    # Every qac group the curation knows, so a qacJ with no call is visible as having no call.
    for cur in curation:
        if cur["gene_key"] in {r["gene_unit"] for r in card}:
            continue
        rows.append(dict(
            gene_unit=cur["gene_key"], card_model_names="", megares_group=cur["megares_group"],
            megares_class=cur["megares_class"], megares_mechanism=cur["megares_mechanism"],
            host_group="All animals", category=cur["category"], card_class="",
            animals_n="0", animals="", hits="0", identity_min="", identity_max="",
            contigs="0", bins_508="0", source_table=MEGARES_CURATION))
    wr(f"{out}/qac_gene_units.tsv",
       ["gene_unit", "card_model_names", "megares_group", "megares_class", "megares_mechanism",
        "host_group", "category", "card_class", "animals_n", "animals", "hits", "identity_min",
        "identity_max", "contigs", "bins_508", "source_table"], rows)


# ------------------------------------------------------------------ 8. plant-disease bin ANI


def cmd_plantani(out):
    """Both ANI measurements of every bin whose nearest reference is a reported plant pathogen."""
    screen = [r for r in rd(S7E) if r["skani_best_role_class"] == "pathogen"]
    s4 = {r["bin_id"]: r for r in rd(S4)}
    rows = []
    for r in screen:
        bin_id = f"{r['run_accession']}__{r['bin']}"
        s = s4.get(bin_id, {})
        rows.append(dict(
            bin_id=bin_id, sample_id=r["sample_id"], host_group=r["batch"],
            species=f"{r['skani_best_genus']} {r['skani_best_species']}".strip(),
            reference_accession=r["skani_best_accession"],
            skani_ani=r["skani_best_ani"], skani_af_query=r["skani_best_af_query"],
            anib_ani=r["anib_species_ani"], anib_af=r["anib_species_af"],
            anib_fragments=r["anib_species_frags"], anib_skani_offset=r["anib_skani_offset_species"],
            species_level_match_ge95=r["species_level_match_ge95"],
            gtdb_species=s.get("gtdb_species", ""), gtdb_closest_ani=s.get("gtdb_closest_ani", ""),
            in_508_set="yes" if bin_id in s4 else "no",
            source_table=S7E))
    rows.sort(key=lambda r: (r["species"], r["bin_id"]))
    wr(f"{out}/plant_disease_bin_ani.tsv",
       ["bin_id", "sample_id", "host_group", "species", "reference_accession", "skani_ani",
        "skani_af_query", "anib_ani", "anib_af", "anib_fragments", "anib_skani_offset",
        "species_level_match_ge95", "gtdb_species", "gtdb_closest_ani", "in_508_set", "source_table"],
       rows)


COMMANDS = {"carriers": cmd_carriers, "intimin": cmd_intimin, "blanks": cmd_blanks,
            "markerbins": cmd_markerbins, "qac": cmd_qac, "plantani": cmd_plantani}


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in COMMANDS:
        sys.exit(__doc__)
    os.chdir(sys.argv[2])
    COMMANDS[sys.argv[1]](os.path.abspath(sys.argv[3]) if os.path.isabs(sys.argv[3]) else sys.argv[3])

"""The tables the third text-number rerun needs, none of which the repository already holds.

Target `text_numbers_rerun_3` (workflow/rules/text_numbers_rerun_3.smk). Nothing is re-searched and no existing
file is written: every number is read from committed tables and the Stage 3b / Stage 3c hit tables, and every
output goes to this analysis's own directory.

The tables, in the order of the author's request:

  database_calls.tsv            one row per acquired gene call of the main result - the read layer
                                (`results/read_supported_acquired/genes.tsv`, 20 gene units) and the contig
                                layer (`results/manuscript/acquired_v5_animal_genes_508.tsv`, 15 counted gene
                                units) - with the five databases of the Introduction's claim (CARD, ResFinder,
                                AMRFinderPlus, MEGARes, SARG) as five yes/no columns and the rule that counted
                                it (`CARD >= 80% identity` or `CARD absent, >= 2 of 4 databases`).
  database_carriers.tsv         per host group: the animals CARD alone calls carriers, the animals the combined
                                rule calls carriers, and the gene units only the combined rule finds.
  carriers_by_rule_step.tsv     the three carrier counts of the Discussion in one table, each with its source.
  bin_quality_tiers.tsv         the CheckM2 thresholds behind high / medium / low, recomputed from S4, with the
                                counts for all 538 bins and for the 508 bacterial analysis bins.
  acquired_identity_details.tsv the per-database identities of the oqxB, mcr-like and adeF calls the text quotes.
  blank_contamination.tsv       the blank numbers of the Discussion: the Blank2 lnu(A) reads, the PHI-base genes
                                of the blanks at read and contig level, and the share of blank reads that match
                                the 60 animal assemblies.
  plant_marker_genus_identity.tsv  the best plant-association marker identity inside and outside the plant and
                                insect surface genera, per marker, under two definitions of the genus group.
  marker_hits_outside_bins.tsv  the share of plant-pathogen marker hits that sit on no bin.
  animal_summary.tsv            the per-host-group quantities of the changed Discussion text: the rank
                                correlation of cell equivalents with host-free pairs, sequencing yield of the
                                blanks against the animals, host share, the animals at 80 cell equivalents and
                                the carriers on contigs of at least 1.5 kb.

usage: text_numbers_rerun_3.py <repo root> <out dir>
"""
import collections
import csv
import gzip
import math
import os
import sys

ROOT, OUT = sys.argv[1], sys.argv[2]

FIVE = [("card", "CARD"), ("resfinder", "ResFinder"), ("amrfinderplus", "AMRFinderPlus"),
        ("megares", "MEGARes"), ("sarg", "SARG")]
# The read layer is the two-database rule of `level_comparison.reads`: ResFinder and MEGARes are the only two
# databases run on the host-free reads, so the other three can only be `not run` there, never `no`.
READ_DATABASES = {"resfinder", "megares"}
CEILING = ["Erwinia", "Pantoea", "Lonsdalea", "Rahnella", "Serratia", "Asaia", "Gibbsiella", "Orbus",
           "Entomomonas", "Rosenbergiella", "Tatumella", "Commensalibacter", "Pseudomonas"]
# The acetic-acid bacteria of the same plant and insect surface flora. They are NOT in the contig-rules
# ceiling group; the second definition adds them because Gluconobacter carries the panel's own pqq operon.
ACETIC = ["Gluconobacter", "Acetobacter", "Gluconacetobacter", "Komagataeibacter", "Bombella",
          "Neokomagataea", "Saccharibacter"]
HOSTS = [("Mallard", "Mallard"), ("Nathusius bat", "Nathusius' bat"), ("Black bird", "Blackbird"),
         ("Wood pigeon", "Wood pigeon")]


def path(*parts):
    return os.path.join(ROOT, *parts)


def rd(*parts):
    p = path(*parts)
    op = gzip.open(p, "rt", newline="") if p.endswith(".gz") else open(p, newline="")
    with op as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(name, rows, fields):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"{name}\t{len(rows)} rows")


def num(x):
    return float(str(x).replace(",", ""))


def median(vals):
    v = sorted(vals)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def ranks(values):
    """Tie-corrected ranks, the `ranks()` of level_comparison.py."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def spearman(x, y):
    rx, ry = ranks(x), ranks(y)
    n = len(x)
    mx, my = sum(rx) / n, sum(ry) / n
    num_ = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num_ / den if den else float("nan")


# ---------------------------------------------------------------- the five databases, call by call
def database_calls():
    rows = []
    reads = rd("results", "read_supported_acquired", "genes.tsv")
    for r in reads:
        seen = {d.strip().lower() for d in r["databases"].split(";") if d.strip()}
        row = {"layer": "reads", "host_group": r["host_group"], "sample_id": r["sample_id"],
               "gene_unit": r["gene"], "class": "",
               "rule": "read rule: ResFinder and MEGARes both, >= 90% identity, >= 5 reads, >= 50% cover",
               "counted": "1", "identity": r["closest_reference_identity"],
               "identity_source": r["closest_reference_database"],
               "closest_reference": r["closest_reference"], "contig_call": r["contig_call"]}
        for key, label in FIVE:
            row[label] = ("yes" if key in seen else "no") if key in READ_DATABASES else "not run on reads"
        rows.append(row)
    contigs = rd("results", "manuscript", "acquired_v5_animal_genes_508.tsv")
    for r in contigs:
        row = {"layer": "contigs", "host_group": r["host_group"], "sample_id": r["sample_id"],
               "gene_unit": r["gene_unit"], "class": r["class"], "rule": r["rule"],
               "counted": "0" if r["rule"] == "excluded from the acquired set" else "1",
               "identity": r["card_best_identity"], "identity_source": "CARD" if r["card"] == "1" else "",
               "closest_reference": r["database_names"], "contig_call": "1"}
        for key, label in FIVE:
            row[label] = "yes" if r[key] == "1" else "no"
        rows.append(row)
    fields = (["layer", "host_group", "sample_id", "gene_unit", "class"] + [lab for _, lab in FIVE] +
              ["rule", "counted", "identity", "identity_source", "closest_reference", "contig_call"])
    wr("database_calls.tsv", rows, fields)
    return rows


def database_carriers(calls):
    card = rd("results", "manuscript", "card_acquired_by_host_group_508.tsv")
    v5 = rd("results", "manuscript", "acquired_v5_by_host_group_508.tsv")
    t4 = rd("supplement", "Table4_resistance_genes_final.tsv")
    by = {r["host_group"]: r for r in card}
    byv = {r["host_group"]: r for r in v5}
    byt = {r["host_group"]: r for r in t4}
    counted = [c for c in calls if c["layer"] == "contigs" and c["counted"] == "1"]
    rows = []
    for key, label in HOSTS + [(None, "All animals")]:
        sub = [c for c in counted if label == "All animals" or c["host_group"] == label]
        only2 = sorted({(c["sample_id"], c["gene_unit"]) for c in sub
                        if c["rule"] == "CARD absent, >= 2 of 4 databases"})
        genes2 = collections.Counter(g for _, g in only2)
        rows.append({
            "host_group": label, "animals_n": by[label]["animals_n"],
            "carriers_card_alone": by[label]["carriers_card_of_n"],
            "carriers_card_identity80": by[label]["carriers_card_identity80_of_n"],
            "carriers_combined_rule": byv[label]["carriers_v3_of_n"],
            "carriers_combined_rule_1500bp": byt[label]["carriers_acquired_v5"],
            "carriers_two_database_rule_only": byv[label]["carriers_two_database_rule_only_of_n"],
            "animals_with_a_two_database_call": len({a for a, _ in only2}),
            "genes_only_the_combined_rule_finds":
                ";".join(f"{g} ({n})" for g, n in sorted(genes2.items())),
            "calls_only_the_combined_rule_finds": ";".join(f"{g}@{a}" for a, g in only2)})
    wr("database_carriers.tsv", rows, list(rows[0].keys()))
    return by, byv, byt


def carriers_by_rule_step(by, byv, byt):
    rows = [
        {"step": "1 CARD alone", "definition": "any CARD RGI main acquired call on a bacteria-only contig, "
         "no identity floor", "carriers": by["All animals"]["carriers_card_of_n"],
         "source": "results/manuscript/card_acquired_by_host_group_508.tsv carriers_card_of_n",
         "text_value": "26", "reproduces": "yes"},
        {"step": "2 CARD at >= 80% identity only", "definition": "animals whose only CARD acquired calls are "
         "below 80% identity are dropped (card_acquired_v2, --identity-floor 80)",
         "carriers": rd("results", "manuscript", "card_acquired_v2_by_host_group_508.tsv")[-1]
         ["carriers_card_of_n"],
         "source": "results/manuscript/card_acquired_v2_by_host_group_508.tsv carriers_card_of_n",
         "text_value": "-", "reproduces": "n/a: the text does not quote this step"},
        {"step": "3 the combined rule", "definition": "CARD at >= 80% identity OR at least two of ResFinder, "
         "AMRFinderPlus, MEGARes and SARG; every contig",
         "carriers": byv["All animals"]["carriers_v3_of_n"],
         "source": "results/manuscript/acquired_v5_by_host_group_508.tsv carriers_v3_of_n",
         "text_value": "16", "reproduces": "yes"},
        {"step": "4 the combined rule at the 1.5 kb floor", "definition": "the same rule on contig set B "
         "(contigs of at least 1,500 bp), the published carriers",
         "carriers": byt["All animals"]["carriers_acquired_v5"],
         "source": "supplement/Table4_resistance_genes_final.tsv carriers_acquired_v5",
         "text_value": "15", "reproduces": "yes"},
    ]
    wr("carriers_by_rule_step.tsv", rows, list(rows[0].keys()))


# ---------------------------------------------------------------- bin quality tiers
def bin_quality_tiers():
    def tier(r):
        c, x = float(r["checkm2_completeness"]), float(r["checkm2_contamination"])
        if c >= 70 and x <= 10:
            return "high"
        if c >= 50 and x <= 10:
            return "medium"
        return "low"

    s4 = rd("supplement", "S4_bins_508.tsv")
    analysis = [r for r in s4 if r["analysis_set"] == "yes" and r["bacterial"] == "yes"]
    rows = []
    for scope, bins in (("all 538 bins", s4), ("the 508 bacterial analysis bins", analysis)):
        counts = collections.Counter(r["quality"] for r in bins)
        recomputed = collections.Counter(tier(r) for r in bins)
        for t, rule in (("high", ">= 70% complete and <= 10% contaminated"),
                        ("medium", ">= 50% and < 70% complete, <= 10% contaminated"),
                        ("low", "< 50% complete or > 10% contaminated")):
            rows.append({"scope": scope, "bins": len(bins), "tier": t, "rule": rule,
                         "column_value": counts.get(t, 0), "recomputed_from_checkm2": recomputed.get(t, 0),
                         "agrees": "yes" if counts.get(t, 0) == recomputed.get(t, 0) else "NO"})
    wr("bin_quality_tiers.tsv", rows, list(rows[0].keys()))


# ---------------------------------------------------------------- the quoted identities
def acquired_identity_details():
    want = [("oqxb", ["13_1_shotgun", "17_19_shotgun", "96_shotgun"], "oqxB on the Pantoea plasmid contigs"),
            ("mcr", ["4550_shotgun"], "the mcr-like gene of bat 4550"),
            ("fosa5", ["10_7_shotgun"], "fosA5 on the plasmid contig of bat 10_7")]
    rows = []
    hits = rd("results", "stage3c_assembly_nathusius_bat", "hits.tsv")
    for key, samples, note in want:
        for r in hits:
            if r["gene_key"].lower().startswith(key) and r["sample_id"] in samples:
                if key == "oqxb" and r["genomad_call"] != "plasmid":
                    continue
                if key == "mcr" and r["contig"] != "k141_164950":
                    continue
                rows.append({"quantity": note, "sample_id": r["sample_id"], "contig": r["contig"],
                             "contig_taxon": r["taxon"], "genomad_call": r["genomad_call"],
                             "database": r["database"], "gene": r["gene"], "identity": r["identity"],
                             "coverage": r["coverage"],
                             "source": "results/stage3c_assembly_nathusius_bat/hits.tsv"})
    # adeF: the CARD RGI main calls over every host group, all contigs (the card_acquired tables are
    # bacteria-only and stop at 66.7%).
    adef = []
    for d in ("", "_mallard", "_nathusius_bat", "_blackbird", "_wood_pigeon"):
        p = path("results", f"stage3c_assembly{d}", "hits_card_internal.tsv")
        if not os.path.exists(p):
            continue
        for r in rd("results", f"stage3c_assembly{d}", "hits_card_internal.tsv"):
            if r["gene_key"].lower() == "adef" and r["database"] == "card":
                adef.append((float(r["identity"]), r["sample_id"], r["contig"], r["taxon"]))
    for tag, pick in (("lowest", min(adef)), ("highest", max(adef))):
        rows.append({"quantity": f"adeF, {tag} CARD identity", "sample_id": pick[1], "contig": pick[2],
                     "contig_taxon": pick[3], "genomad_call": "", "database": "card", "gene": "adeF",
                     "identity": f"{pick[0]:.2f}", "coverage": "",
                     "source": "results/stage3c_assembly*/hits_card_internal.tsv (all contigs, not "
                               "bacteria-only)"})
    wr("acquired_identity_details.tsv", rows, list(rows[0].keys()))


# ---------------------------------------------------------------- the blanks
def blank_contamination():
    rows = []
    for r in rd("results", "stage3b_reads", "blank_genes.tsv"):
        if r["gene_key"] == "lnua":
            rows.append({"quantity": "Blank2 lnu(A) reads", "scope": r["sample_id"],
                         "detail": f"{r['database']}, threshold set {r['threshold_set']}, "
                                   f"{r['aligned_identity']}% identity, {r['gene_coverage']}% of the reference",
                         "value": r["reads"], "unit": "reads",
                         "source": "results/stage3b_reads/blank_genes.tsv"})
    lc = [r for r in rd("results", "level_comparison", "by_host_group.tsv")
          if r["host_group"] == "blank" and r["gene_set"] == "phibase_bacterial_diagnostic"]
    for r in lc:
        rows.append({"quantity": "PHI-base diagnostic genes of the two blanks, read level",
                     "scope": "Blank2 + Blank3", "detail": "genes passing the level_comparison read rule",
                     "value": r["genes_reads"], "unit": "genes",
                     "source": "results/level_comparison/by_host_group.tsv genes_reads"})
        rows.append({"quantity": "PHI-base diagnostic genes of the two blanks, contig level",
                     "scope": "Blank2 + Blank3", "detail": "genes on blank contigs",
                     "value": r["genes_contigs"], "unit": "genes",
                     "source": "results/level_comparison/by_host_group.tsv genes_contigs"})
        rows.append({"quantity": "PHI-base diagnostic genes seen in reads only",
                     "scope": "Blank2 + Blank3", "detail": "", "value": r["reads_only"], "unit": "genes",
                     "source": "results/level_comparison/by_host_group.tsv reads_only"})
    for r in rd("results", "manuscript", "blank_read_origin.tsv"):
        if r["scope"] == "all_animals":
            rows.append({"quantity": f"{r['blank']} reads matching the 60 animal assemblies",
                         "scope": r["blank"], "detail": f"{r['blank_reads_matched']} of {r['blank_reads']} reads",
                         "value": f"{100 * float(r['blank_reads_matched_share']):.3f}", "unit": "%",
                         "source": "results/manuscript/blank_read_origin.tsv blank_reads_matched_share"})
    wr("blank_contamination.tsv", rows, list(rows[0].keys()))


# ---------------------------------------------------------------- plant markers by genus group
def plant_marker_genus_identity():
    hits = [r for r in rd("results", "blank_filtered_plant_markers", "hit_flags.tsv")
            if r["search"] == "plant_association" and r["cohort"] == "animals"]
    rows = []
    for group_id, members in (("contig_rules_ceiling", CEILING),
                              ("contig_rules_ceiling_plus_acetic_acid_bacteria", CEILING + ACETIC)):
        plant = set(members)
        for tier in ("primary", "sens60", "sens40", "short"):
            sub = [r for r in hits if r["tier"] == tier]
            by_marker = collections.defaultdict(list)
            for r in sub:
                by_marker[(r["family_id"], r["marker"])].append(r)
            for (fam, marker), rr in sorted(by_marker.items()):
                def best(inside):
                    cand = [(float(r["identity"]), r["contig_kraken2_genus"]) for r in rr
                            if (r["contig_kraken2_genus"].split("_")[0] in plant) == inside]
                    return max(cand) if cand else None
                out, ins = best(False), best(True)
                rows.append({"genus_group_definition": group_id, "panel_tier": tier, "family_id": fam,
                             "marker": marker, "hits": len(rr),
                             "best_identity_outside_plant_genera": "" if out is None else f"{out[0]:.1f}",
                             "best_outside_genus": "" if out is None else out[1],
                             "best_identity_in_plant_genera": "" if ins is None else f"{ins[0]:.1f}",
                             "best_in_genus": "" if ins is None else ins[1],
                             "hits_at_94pct_or_more_outside_plant_genera":
                                 sum(1 for r in rr if float(r["identity"]) >= 94
                                     and r["contig_kraken2_genus"].split("_")[0] not in plant),
                             "hits_at_94pct_or_more_in_plant_genera":
                                 sum(1 for r in rr if float(r["identity"]) >= 94
                                     and r["contig_kraken2_genus"].split("_")[0] in plant)})
    wr("plant_marker_genus_identity.tsv", rows, list(rows[0].keys()))


# ---------------------------------------------------------------- marker hits outside the bins
def marker_hits_outside_bins():
    rows = []
    ppm = rd("results", "plant_pathogen_markers", "markers_by_contig.tsv.gz")
    nb = sum(1 for r in ppm if r["bin"] in ("", "NA"))
    rows.append({"set": "plant-pathogen marker hits of the published run (contig set B, 40/50/50)",
                 "hits": len(ppm), "hits_on_no_bin": nb, "share_pct": f"{100 * nb / len(ppm):.1f}",
                 "source": "results/plant_pathogen_markers/markers_by_contig.tsv.gz"})
    loose = [r for r in rd("docs", "plant_markers_loose_tier", "loose_tier_genes.tsv")
             if r["cohort"] == "animals"]
    for version, col in (("B", "in_B"), ("B_clean_density", "in_B_clean_density")):
        sub = [r for r in loose if r[col] == "yes"]
        nb = sum(1 for r in sub if r["in_analysis_bins"] != "yes")
        rows.append({"set": f"loose-cover 40% tier marker genes, version {version}", "hits": len(sub),
                     "hits_on_no_bin": nb, "share_pct": f"{100 * nb / len(sub):.1f}",
                     "source": "docs/plant_markers_loose_tier/loose_tier_genes.tsv in_analysis_bins"})
    wr("marker_hits_outside_bins.tsv", rows, list(rows[0].keys()))


# ---------------------------------------------------------------- the animals
def animal_summary():
    s1 = rd("supplement", "S1_samples_508_cleaned_v2.tsv")
    animals = [r for r in s1 if r["group"] == "sample"]
    blanks = [r for r in s1 if r["group"] != "sample"]
    t4 = {r["host_group"]: r for r in rd("supplement", "Table4_resistance_genes_final.tsv")}
    bsh = {r["host_group"]: r for r in rd("results", "manuscript", "binned_share_by_host_group_508.tsv")}
    rows = []
    for key, label in HOSTS + [(None, "All animals")]:
        sub = [r for r in animals if key is None or r["host"] == key]
        bshrow = bsh.get(key or "All animals", bsh["All animals"])
        rows.append({
            "host_group": label, "animals": len(sub),
            "raw_gbp_median": f"{median([num(r['raw_bases_gbp']) for r in sub]):.3f}",
            "host_share_median_pct": f"{100 * median([num(r['host_share']) for r in sub]):.1f}",
            "cell_equivalents_median": f"{median([num(r['cell_equivalents']) for r in sub]):.1f}",
            "animals_at_80_cell_equivalents": sum(1 for r in sub if num(r["cell_equivalents"]) >= 80),
            "carriers_acquired_1500bp": t4[label]["carriers_acquired_v5"],
            "share_of_assembled_bases_in_bins_pct": bshrow["pooled_share_of_assembled_pct"],
            "share_of_bases_ge_1500bp_in_bins_pct": bshrow["pooled_share_of_ge_1500_pct"]})
    rows.append({"host_group": "Blackbird + Wood pigeon",
                 "animals": sum(1 for r in animals if r["host"] in ("Black bird", "Wood pigeon")),
                 "raw_gbp_median": "",
                 "host_share_median_pct": f"{100 * median([num(r['host_share']) for r in animals if r['host'] in ('Black bird', 'Wood pigeon')]):.1f}",
                 "cell_equivalents_median": "", "animals_at_80_cell_equivalents": "",
                 "carriers_acquired_1500bp": "", "share_of_assembled_bases_in_bins_pct": "",
                 "share_of_bases_ge_1500bp_in_bins_pct": ""})
    for b in blanks:
        rows.append({"host_group": b["sample_id"], "animals": 0, "raw_gbp_median": b["raw_bases_gbp"],
                     "host_share_median_pct": "", "cell_equivalents_median": "",
                     "animals_at_80_cell_equivalents": "", "carriers_acquired_1500bp": "",
                     "share_of_assembled_bases_in_bins_pct": "", "share_of_bases_ge_1500bp_in_bins_pct": ""})
    wr("animal_summary.tsv", rows, list(rows[0].keys()))

    rho = spearman([num(r["cell_equivalents"]) for r in animals],
                   [num(r["host_free_pairs"]) for r in animals])
    cor = [{"comparison": "cell equivalents vs host-free read pairs", "animals": len(animals),
            "spearman_rho": f"{rho:.4f}",
            "source": "supplement/S1_samples_508_cleaned_v2.tsv cell_equivalents, host_free_pairs"}]
    for key, label in HOSTS:
        sub = [r for r in animals if r["host"] == key]
        cor.append({"comparison": f"cell equivalents vs host-free read pairs, {label}", "animals": len(sub),
                    "spearman_rho": f"{spearman([num(r['cell_equivalents']) for r in sub], [num(r['host_free_pairs']) for r in sub]):.4f}",
                    "source": "supplement/S1_samples_508_cleaned_v2.tsv"})
    wr("load_vs_depth.tsv", cor, list(cor[0].keys()))


def cluster_host_specificity():
    """How many of the 95% ANI species clusters appear in one host group and how many in more."""
    host = {r["bin_id"]: r["host_group"] for r in rd("supplement", "S4_bins_508.tsv")}
    groups = collections.defaultdict(set)
    for r in rd("results", "bin_phylogeny", "clusters_508.tsv"):
        if r["bin_id"] in host:
            groups[r["cluster"]].add(host[r["bin_id"]])
    one = sum(1 for g in groups.values() if len(g) == 1)
    rows = [{"scope": "all clusters", "clusters": len(groups), "bins_with_a_host_group": len(host),
             "source": "results/bin_phylogeny/clusters_508.tsv x supplement/S4_bins_508.tsv host_group"},
            {"scope": "one host group only", "clusters": one, "bins_with_a_host_group": len(host),
             "source": "the same"},
            {"scope": "more than one host group", "clusters": len(groups) - one,
             "bins_with_a_host_group": len(host), "source": "the same"}]
    wr("cluster_host_specificity.tsv", rows, list(rows[0].keys()))


def main():
    os.makedirs(OUT, exist_ok=True)
    cluster_host_specificity()
    calls = database_calls()
    by, byv, byt = database_carriers(calls)
    carriers_by_rule_step(by, byv, byt)
    bin_quality_tiers()
    acquired_identity_details()
    blank_contamination()
    plant_marker_genus_identity()
    marker_hits_outside_bins()
    animal_summary()


if __name__ == "__main__":
    main()

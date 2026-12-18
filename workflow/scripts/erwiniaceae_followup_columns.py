"""The column dictionary for docs/erwiniaceae_followup, checked against the tables themselves.

Reads the header of every table in the directory and joins the descriptions below. A column with no
description, or a description for a column no table has, is fatal, so the dictionary cannot drift from the
tables it documents.

usage: erwiniaceae_followup_columns.py <tables dir> <out tsv> [<out tsv> ...]
"""
import csv
import os
import sys

DESC = {
    # identity of a bin and of the row's grouping
    "bin_group": "Which set the bin belongs to: the 34 T1a Erwiniaceae-related bins, or the 27 other "
                 "Enterobacterales bins of the bats used as the comparison set.",
    "group": "The set the summary row covers.",
    "bin_id": "<run accession>__<bin>, the identifier used throughout the repository.",
    "run_accession": "SRA run accession of the shotgun sample.",
    "sample_id": "Sample identifier used in this study.",
    "host": "Host animal as recorded in S4.",
    "host_group": "Host group: nathusius_bat, mallard, blackbird or wood_pigeon.",
    "gtdb_genus": "GTDB r220 genus of the bin. Empty where GTDB gives no genus.",
    "gtdb_species": "GTDB r220 species of the bin. Empty where GTDB gives no species.",
    "gtdb_family": "GTDB r220 family of the bin.",
    "gtdb_order": "GTDB r220 order of the bin.",
    "ncbi_family_of_genus": "NCBI family of the GTDB genus, from the cross-check table T1a. GTDB r220 carries "
                            "no Erwiniaceae family label, so NCBI supplies it.",
    # contig
    "contig": "MEGAHIT contig name within the run.",
    "contig_length_bp": "Contig length in base pairs, from the assembly.",
    "length_tier": "Contig rules v5 tier: primary (>= 1,500 bp) or short (500-1,499 bp).",
    "kept_in_B_clean_density": "Does version B_clean_density keep this contig in the primary tier? This is "
                               "the published final contig set: set B, without the density-graded "
                               "blank-similar contigs and without the contigs of a bin the bin rule drops.",
    "contig_taxon": "Kraken2 taxon of the contig, as recorded in the Stage 3c hit table.",
    "genomad_call": "geNomad's call for the contig: chromosome, plasmid or virus. Empty where geNomad made "
                    "no call.",
    "plasmid_score": "geNomad plasmid score of the contig, 0-1.",
    "chromosome_score": "geNomad chromosome score of the contig, 0-1.",
    "plasmid_or_chromosome": "The geNomad call where there is one; otherwise the higher of the plasmid and "
                             "chromosome scores; 'not called' where neither is available.",
    "bin_status": "binned, or unbinned (no refined bin): whether the contig ended up in any of the 538 "
                  "refined bins.",
    "in_508_analysis_set": "Is the bin one of the 508 analysis bins (S4 analysis_set = yes AND bacterial = "
                           "yes)? Empty when the contig is unbinned.",
    "bin_contigs": "Contigs of the bin.",
    "bin_contigs_kept_primary": "Contigs of the bin that B_clean_density keeps in the primary tier.",
    # the call
    "database": "Which of the five databases made the call: CARD, ResFinder, AMRFinderPlus, MEGARes or SARG. "
                "ResFinder here is the ResFinder-family route of resistome_curated (ResFinder, ResFinderFG, "
                "abricate NCBI and ARG-ANNOT), and MEGARes is megares4, exactly as the published rule groups "
                "them.",
    "source_database": "The underlying search the call came from, before that grouping.",
    "gene": "Gene name as the database reports it.",
    "gene_key": "Normalised gene key.",
    "gene_unit": "The curated gene unit the call belongs to. The acquired rule is applied per unit, not per "
                 "gene name.",
    "curation_category": "Curation category of the unit: acquired, intrinsic, species_intrinsic, "
                         "biocide_metal or requires_mutation. Only acquired units can be counted as "
                         "acquired; this is the origin check.",
    "curated_headline": "1 where the call sits on a headline curation row. A CARD call on a non-headline row "
                        "disqualifies the unit (reason card_nonheadline).",
    "class": "Resistance class or classes of the call, semicolon separated.",
    "identity_pct": "Per cent identity the database reported for this call. Empty for the ResFinder/MEGARes "
                    "route rows, which the curated hit table carries without identity.",
    "coverage_pct": "Per cent of the reference the alignment covers. Empty where not recorded.",
    "start": "Start of the alignment on the contig.",
    "end": "End of the alignment on the contig.",
    "strand": "Strand of the alignment on the contig.",
    "reference": "Reference sequence the call matched.",
    # the verdict
    "acquired_rule": "Which arm of the version 5 rule the unit took: 'CARD >= 80% identity', 'CARD absent, "
                     ">= 2 of 4 databases', or a note that the unit is not of the acquired category.",
    "counted_as_acquired": "Does the published rule count this unit as acquired for this animal at "
                           "(B_clean_density, primary)? The verdict is a property of the animal and gene "
                           "unit, computed over the animal's whole kept contig set, then attached to the "
                           "call row.",
    "not_counted_reason": "Why an acquired-category unit was not counted: card_below80 with the best CARD "
                          "identity, card_nonheadline, single_database, excluded, or no kept contig.",
    "supporting_databases_of_unit": "The databases supporting the unit for this animal, in rule order.",
    "supporting_databases": "The same, in the summary tables.",
    "unit_is_card_alone": "yes where CARD is the only supporting database of the counted unit - a CARD-alone "
                          "call as opposed to a combined-rule call.",
    # mobile elements
    "mobile_element_genes_n": "Number of geNomad mobile-element genes recorded near the gene in the committed "
                              "origin table. Empty where no committed table covers the contig.",
    "nearest_mobile_element_bp": "Distance in base pairs to the nearest such gene, from the same table.",
    "mobile_element_within_5kb": "yes/no from that distance against a 5 kb flank. Empty where no committed "
                                 "table covers the contig.",
    "mobile_element_source": "The committed table the mobile-element columns came from, or a note that none "
                             "covers this contig. S6e_bat_panel_origin_final.tsv is the only committed table "
                             "with flank evidence and it covers the bat panel genes only.",
    # per-bin and per-genus counts
    "calls_total": "Rows of T6a for this bin.",
    "calls_on_kept_contigs": "Rows on contigs B_clean_density keeps in the primary tier.",
    "gene_units_total": "Distinct gene units on those contigs.",
    "gene_units_acquired_category": "Distinct units of the acquired category on those contigs, counted or "
                                    "not.",
    "acquired_units_counted": "Units the published rule counts as acquired.",
    "acquired_units_card_alone": "Counted units whose only supporting database is CARD.",
    "acquired_units_card_plus_support": "Counted units that took the CARD arm and also have another database.",
    "acquired_units_two_database_rule": "Counted units that took the 'CARD absent, >= 2 of 4' arm.",
    "acquired_gene_units": "The counted units, semicolon separated.",
    "acquired_classes": "Classes of the counted units.",
    "acquired_not_counted_units": "Acquired-category units present but not counted.",
    "acquired_not_counted_reasons": "Those units with their reason.",
    "intrinsic_units": "Intrinsic units on the kept contigs.",
    "species_intrinsic_units": "Species-intrinsic units on the kept contigs.",
    "biocide_metal_units": "Number of biocide/metal units on the kept contigs.",
    "all_classes": "All classes on the kept contigs, any category.",
    "has_acquired_gene": "yes where the bin carries at least one counted acquired unit.",
    "bins": "Bins in the group.",
    "bins_with_acquired_gene": "Bins carrying at least one counted acquired unit.",
    "bins_without_acquired_gene": "Bins carrying none.",
    "bins_with_an_acquired_gene": "Bins carrying at least one counted acquired unit.",
    "bins_without_an_acquired_gene": "Bins carrying none.",
    "share_with_acquired_pct": "The first as a percentage of the group.",
    "bins_with_list": "The carrying bins.",
    "gene_units": "Distinct gene units on the group's kept contigs.",
    "acquired_category_units": "Distinct acquired-category units, counted or not.",
    "distinct_acquired_gene_units": "The counted units of the group.",
    "contigs": "The contigs carrying the unit.",
    "contig_lengths_bp": "Their lengths.",
    "identities_pct": "Per-database identity, as database:value.",
    "coverages_pct": "Per-database coverage, as database:value.",
    "plasmid_scores": "geNomad plasmid scores of those contigs.",
    "note": "A note on how the row was produced.",
    # PRJNA977964 bookkeeping
    "biosample": "BioSample accession of the deposited run.",
    "sample_name": "SRA SampleName of the deposited run; this is the key the shotgun samples link on.",
    "scientific_name": "SRA ScientificName: bird metagenome, bat gut metagenome, or metagenome.",
    "sample_class": "bird, bat or sequenced control (blank), derived from ScientificName and SampleName.",
    "library_name": "SRA LibraryName.",
    "spots": "Reads deposited for the run.",
    "bases": "Bases deposited for the run.",
    "category": "The sample category of the paper's census.",
    "in_the_paper": "How many samples of this category the paper states.",
    "deposited_in_PRJNA977964": "How many runs of this category the project holds.",
    "no_sequences_obtained": "Samples of the paper for which no sequences were obtained, so they have no run in PRJNA977964 (in_the_paper - deposited_in_PRJNA977964).",
    "deposited_sample_names": "SampleNames of the deposited runs, where few enough to list.",
    "how_the_deposited_runs_were_classified": "The exact rule used to assign deposited runs to the category.",
    "what_is_missing": "Which samples have no run: samples for which no sequences were obtained.",
    "shotgun_sample_id": "Sample identifier of this study's shotgun sample.",
    "shotgun_run_accession": "Its SRA run accession.",
    "shotgun_biosample": "Its BioSample accession.",
    "survey_run_accession": "The matching run of PRJNA977964.",
    "survey_sample_name": "Its SampleName.",
    "survey_biosample": "Its BioSample accession.",
    "survey_scientific_name": "Its ScientificName.",
    "expected_biosample": "The BioSample the request names for this blank.",
    "biosample_matches_expected": "Does the linked BioSample equal it?",
    "link_rule": "The rule that linked the two records.",
    "verdict": "What the match does and does not establish.",
    # the numbering proposal
    "cited_in_the_text_as": "The label the manuscript text uses.",
    "proposed_number": "The supplement number proposed for it. A proposal only: nothing is renamed.",
    "file": "The committed file that holds the content.",
    "file_exists": "Does that path exist in this checkout?",
    "tracked_in_git_at_HEAD": "Is it tracked in git at HEAD?",
    "rows": "Data rows in the file, header excluded.",
    "what_it_holds": "What the file contains.",
    "number": "An existing supplement number.",
    "files": "How many files in supplement/ carry it.",
    "example_file": "One of them.",
    "status": "taken or free.",
}


def main():
    tables_dir, outs = sys.argv[1], sys.argv[2:]
    rows, used = [], set()
    for name in sorted(os.listdir(tables_dir)):
        if not name.endswith(".tsv") or name.startswith("columns"):
            continue
        with open(os.path.join(tables_dir, name), newline="") as fh:
            header = next(csv.reader(fh, delimiter="\t"))
        for col in header:
            if col not in DESC:
                sys.exit(f"{name}: column '{col}' has no description")
            used.add(col)
            rows.append({"table": name, "column": col, "description": DESC[col]})
    unused = sorted(set(DESC) - used)
    if unused:
        sys.exit(f"described columns no table has: {unused}")
    for target in outs:
        with open(target, "w", newline="") as fh:
            w = csv.DictWriter(fh, ["table", "column", "description"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {target} ({len(rows)} rows)")


if __name__ == "__main__":
    main()

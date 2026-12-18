"""Follow-ups on the mismatches of `manuscript_text_numbers`, target `text_number_followups`.

New files only. No existing file is changed, nothing is re-binned, the 23-sample public bat run is only read,
and the shared `workflow/Snakefile`, `config/config.yaml` and the release manifest get a proposal
(`docs/text_number_followups/proposals/`) rather than an edit. Entry point
`workflow/Snakefile_text_number_followups`.

  carrier_mallard_calls.tsv               the acquired genes of the 9 carrier mallards on set B contigs
  carrier_mallard_class_counts.tsv        carriers per antibiotic class, all counted calls and CARD only
  carrier_mallard_source_difference.tsv   why S8a's gene-unit flags give a different count
  intimin_identity.tsv                    every committed identity value of eae in the Escherichia bins
  blank_species_shares.tsv                E. albertii and P. aeruginosa in Blank2 and Blank3, both states
  marker_genes_in_bins_by_family.tsv      per family and host group: animals, median, min and max
  marker_genes_in_bins_span.tsv           the span of those family medians, the statistic the text ranges
  qac_gene_units.tsv                      the committed qac gene unit, its identity range and its animals
  plant_disease_bin_ani.tsv               skani and ANIb of every bin whose nearest reference is a plant pathogen
"""

TNF_OUT = f"{RESULTS}/text_number_followups"
TNF_DOCS = f"{workflow.basedir}/../docs/text_number_followups"
TNF_SCRIPT = f"{workflow.basedir}/scripts/text_number_followups.py"
TNF_NICE = "nice -n 19 ionice -c 3"
TNF_COMMANDS = ["carriers", "intimin", "blanks", "markerbins", "qac", "plantani"]

# Read by path, never by rule, so no producer of an upstream table is pulled into this DAG and nothing
# upstream is rebuilt.
TNF_SOURCES = [
    "results/manuscript/acquired_v5_animal_genes_508.tsv",
    "results/manuscript/card_acquired_v2_genes_508.tsv",
    "results/escherichia_pathotype/intimin.tsv",
    "results/escherichia_pathotype/escherichia_pathotype_markers_long.tsv",
    "supplement/S8a_acquired_three_levels_final.tsv",
    "supplement/Table6b_escherichia_bins_final.tsv",
    "supplement/S3a_read_profiles.tsv",
    "supplement/S3e_read_profiles_cleaned.tsv",
    "supplement/S5e_contig_marker_counts_final_cleaned.tsv",
    "supplement/S7e_plant_taxa_bin_screen_508.tsv",
    "supplement/S4_bins_508.tsv",
    "config/megares_curation.tsv",
]
TNF_TABLES = [
    "carrier_mallard_calls.tsv", "carrier_mallard_class_counts.tsv",
    "carrier_mallard_source_difference.tsv", "intimin_identity.tsv", "blank_species_shares.tsv",
    "marker_genes_in_bins_by_family.tsv", "marker_genes_in_bins_span.tsv", "qac_gene_units.tsv",
    "plant_disease_bin_ani.tsv",
]


rule text_number_followup_tables:
    """The six follow-ups that read committed tables only."""
    input:
        script=TNF_SCRIPT,
        sources=TNF_SOURCES,
    output:
        tables=expand(f"{TNF_OUT}/{{table}}", table=TNF_TABLES),
    params:
        nice=TNF_NICE,
        out=TNF_OUT,
        root=f"{workflow.basedir}/..",
        commands=" ".join(TNF_COMMANDS),
    log:
        f"{LOGS}/text_number_followups/tables.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "(set -e; for c in {params.commands}; do {params.nice} python -I {input.script} $c "
        "{params.root} {params.out}; done) > {log} 2>&1"


rule text_number_followups_docs:
    """The committed copy of every follow-up table: results/ is git-ignored, docs/ is not."""
    input:
        tables=rules.text_number_followup_tables.output.tables,
    output:
        tables=expand(f"{TNF_DOCS}/{{table}}", table=TNF_TABLES),
    params:
        docs=TNF_DOCS,
    log:
        f"{LOGS}/text_number_followups/docs.log",
    shell:
        "(set -e; mkdir -p {params.docs}; cp {input.tables} {params.docs}/) > {log} 2>&1"


rule text_number_followups_remaining:
    """What became of every number the register could not reproduce: a rule, a reference, or the missing input."""
    input:
        registry=f"{RESULTS}/manuscript_text_numbers/manuscript_text_numbers.tsv",
        rows="config/manuscript_text_numbers_rows.tsv",
        disposition="config/manuscript_text_numbers_remaining.tsv",
        script=f"{workflow.basedir}/scripts/manuscript_text_numbers_remaining.py",
    output:
        quantities=f"{TNF_OUT}/remaining_numbers.tsv",
        rows=f"{TNF_OUT}/remaining_numbers_by_text_row.tsv",
        docs_quantities=f"{TNF_DOCS}/remaining_numbers.tsv",
        docs_rows=f"{TNF_DOCS}/remaining_numbers_by_text_row.tsv",
    params:
        nice=TNF_NICE,
        docs=TNF_DOCS,
    log:
        f"{LOGS}/text_number_followups/remaining.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "(set -e; {params.nice} python -I {input.script} {input.registry} {input.rows} "
        "{input.disposition} {output.quantities} {output.rows}; mkdir -p {params.docs}; "
        "cp {output.quantities} {output.rows} {params.docs}/) > {log} 2>&1"


rule text_number_followups:
    """Target: every follow-up table, the loose-cover tier and the remaining-number disposition."""
    input:
        rules.text_number_followups_docs.output,
        rules.text_number_followups_remaining.output,
        f"{RESULTS}/plant_markers_loose_tier/loose_tier_summary.tsv",

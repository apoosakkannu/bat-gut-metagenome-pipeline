"""Tables the manuscript needs that no rule wrote: the cleaned Table 2.

Table 2 (domain composition of the assemblies, rule table2) exists only unfiltered. The cleaned version takes the
B_clean_density columns of docs/taxonomy_b_clean_density/table2_numbers.tsv (step taxonomy_b_clean_density) for the
length tier `params.table2_length_tier`, in the printed layout, after checking that the version B columns reproduce
the existing Table 2 cell by cell.
"""


rule manuscript_table2_final:
    input:
        numbers=ms_target("docs/taxonomy_b_clean_density/table2_numbers.tsv"),
        table2="results/manuscript/table2_domain_composition.tsv",
        script=f"{workflow.basedir}/scripts/manuscript_table2_final.py",
    output:
        "results/manuscript/table2_domain_composition_final.tsv",
    params:
        tier=MS["params"]["table2_length_tier"],
    log:
        f"{MS_LOGS}/manuscript_table2_final.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.numbers} {input.table2} {params.tier} {output} > {log} 2>&1"


rule manuscript_table4_unfiltered:
    """The unfiltered twin of the cleaned Table 4: the same columns, version B (contigs >= 1.5 kb, no blank cleaning)."""
    input:
        source=ms_target("docs/resistome_b_clean_density/table4_b_clean_density.tsv"),
        cleaned=ms_target("supplement/Table4_resistance_genes_final.tsv"),
        script=f"{workflow.basedir}/scripts/manuscript_table4_unfiltered.py",
    output:
        "results/manuscript/table4_resistance_genes_unfiltered.tsv",
    params:
        tier=MS["params"]["table4_length_tier"],
    log:
        f"{MS_LOGS}/manuscript_table4_unfiltered.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.source} {input.cleaned} {params.tier} {output} > {log} 2>&1"


rule manuscript_table6c_lineages:
    """The lineage grouping of the twelve Campylobacter bins of S7l: skani at the species line or core-tree sisters."""
    input:
        table=ms_target("supplement/Table6c_campylobacter_bins_final.tsv"),
        skani="results/campylobacter_check/bin_skani.tsv",
        tree="results/campylobacter_check/tree_summary.tsv",
        script=f"{workflow.basedir}/scripts/manuscript_table6c_lineages.py",
    output:
        "results/manuscript/table6c_campylobacter_lineages.tsv",
    params:
        settings=json.dumps({"lineage_min_ani": MS["params"]["campylobacter_lineage_min_ani"],
                             "lineage_min_support": MS["params"]["campylobacter_lineage_min_support"],
                             "expected_bins": 12}, separators=(",", ":")),
    log:
        f"{MS_LOGS}/manuscript_table6c_lineages.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.table} {input.skani} {input.tree} '{params.settings}' {output} > {log} 2>&1"

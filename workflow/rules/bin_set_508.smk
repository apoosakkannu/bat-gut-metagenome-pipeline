"""The 508-bin analysis set (option B: the project-wide bacterial analysis set), target `bin_set_508`.

The 509 bacterial analysis bins minus the bin the contig-rules bin rule drops (v5, `contig_rules.bins.drop_rule`):
SRR31861027__bin.2. Every output is a `_508` version written beside the 509-bin one, which stays as it is:

- bin_set_508: supplement S1, S4, S5a and S14 `_508` versions, the 508-row bin function table and bin counts
  (bin_set_508.py);
- table3_508: Table 3 on S4_bins_508 (make_table3.py);
- function_summary_508: the function summary table (Table 9) on the 508-row bin function table
  (make_function_summary.py);
- binned_share_508: the share of assembled bases and of bases in contigs >= 1.5 kb in the 508 bins
  (binned_share.py);
- fig1_508: Figure 1 with panel D counting the 508 bins per animal; panels A-C read the same S1 columns as
  before (table1_fig1.py, Table 1 not written).

Settings live in this file because they define the bin set; the bin rule itself is read from `contig_rules`.
"""

BS508_DIR = f"{RESULTS}/bin_set_508"
BS508_SUPP = f"{workflow.basedir}/../supplement"
BS508_SETTINGS = json.dumps(
    {
        "expected_bins": 508,
        "expected_dropped": ["SRR31861027__bin.2"],
        "s1": "supplement/S1_samples.tsv",
        "s1_columns": "supplement/S1_samples.columns.tsv",
        "s4": "supplement/S4_bins.tsv",
        "s4_columns": "supplement/S4_bins.columns.tsv",
        "s5a": "supplement/S5a_bin_function.tsv",
        "s14": "supplement/S14_pathogen_species_bins_draft.tsv",
        "bin_function_table": f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        "bin_counts": "docs/bin_counts.tsv",
        "blank_by_animal": f"{RESULTS}/blank_similar_contigs/by_animal.tsv",
        "blank_by_animal_contig_set": "B_bacterial_plus_unclassified",
        "contig_rules": config["contig_rules"],
    },
    separators=(",", ":"),
)


rule bin_set_508:
    """S1/S4/S5a/S14 `_508` versions, the 508-row bin function table and bin counts (bin_set_508.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules bin_set_508` builds from the existing tables.
        s1="supplement/S1_samples.tsv",
        s4="supplement/S4_bins.tsv",
        s5a="supplement/S5a_bin_function.tsv",
        s14="supplement/S14_pathogen_species_bins_draft.tsv",
        bft=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        blank_by_animal=f"{RESULTS}/blank_similar_contigs/by_animal.tsv",
        blank_contigs=config["contig_rules"]["blank_similar"]["table"],
        bin_evidence=config["contig_rules"]["bins"]["drop_rule"]["reads_per_mb_table"],
        script=f"{workflow.basedir}/scripts/bin_set_508.py",
        helper=f"{workflow.basedir}/scripts/contig_rules_common.py",
    output:
        s4=f"{BS508_SUPP}/S4_bins_508.tsv",
        s4_columns=f"{BS508_SUPP}/S4_bins_508.columns.tsv",
        s1=f"{BS508_SUPP}/S1_samples_508.tsv",
        s1_columns=f"{BS508_SUPP}/S1_samples_508.columns.tsv",
        s5a=f"{BS508_SUPP}/S5a_bin_function_508.tsv",
        s14=f"{BS508_SUPP}/S14_pathogen_species_bins_508.tsv",
        bft=f"{BS508_DIR}/bin_function_table_508.tsv",
        counts=f"{workflow.basedir}/../docs/bin_set_508/bin_counts_508.tsv",
    params:
        # Through a file, never the shell: the contig_rules descriptions carry apostrophes.
        settings=lambda wildcards: BS508_SETTINGS,
        settings_json=f"{LOGS}/bin_set_508/settings.json",
    log:
        f"{LOGS}/bin_set_508/bin_set_508.log",
    benchmark:
        f"{LOGS}/bin_set_508/bin_set_508.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell(
            "python -I {input.script} {params.settings_json} {output.s4} {output.s4_columns} {output.s1} "
            "{output.s1_columns} {output.s5a} {output.s14} {output.bft} {output.counts} > {log} 2>&1"
        )


rule table3_508:
    """table3_bin_taxonomy_508.tsv: Table 3 on the 508 bins."""
    input:
        s4=rules.bin_set_508.output.s4,
        s3c=f"{workflow.basedir}/../supplement/S3c_bin_gtdb.tsv",
        script=f"{workflow.basedir}/scripts/make_table3.py",
    output:
        table=f"{T1F1_DIR}/table3_bin_taxonomy_508.tsv",
    log:
        f"{LOGS}/bin_set_508/table3_508.log",
    benchmark:
        f"{LOGS}/bin_set_508/table3_508.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} {input.s4} {input.s3c} {output.table} 508 > {log} 2>&1"


rule function_summary_508:
    """function_summary_by_host_group_508.tsv: the function summary table (Table 9) on the 508 bins."""
    input:
        function=rules.bin_set_508.output.bft,
        script=f"{workflow.basedir}/scripts/make_function_summary.py",
    output:
        table=f"{T1F1_DIR}/function_summary_by_host_group_508.tsv",
    log:
        f"{LOGS}/bin_set_508/function_summary_508.log",
    benchmark:
        f"{LOGS}/bin_set_508/function_summary_508.benchmark.tsv"
    shell:
        "python -I {input.script} {input.function} {output.table} 508 > {log} 2>&1"


rule binned_share_508:
    """binned_share_by_sample_508.tsv and binned_share_by_host_group_508.tsv: bases in the 508 bins."""
    input:
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        s4=rules.bin_set_508.output.s4,
        bins=f"{BINA}/{BIN['tag']}/bins.tsv",
        run_tables=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        contigs=expand(f"{ASM}/{{run}}/megahit/asm/{{run}}.contigs.fa", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/binned_share.py",
    output:
        samples=f"{T1F1_DIR}/binned_share_by_sample_508.tsv",
        groups=f"{T1F1_DIR}/binned_share_by_host_group_508.tsv",
    params:
        settings=BSH_SETTINGS,
        asm=ASM,
        bina_runs=f"{BINA}/runs",
    log:
        f"{LOGS}/bin_set_508/binned_share_508.log",
    benchmark:
        f"{LOGS}/bin_set_508/binned_share_508.benchmark.tsv"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.bins} {params.asm} {params.bina_runs} "
        "{output.samples} {output.groups} {input.s4} > {log} 2>&1"


FIG1_508_SETTINGS = json.dumps(
    {
        **json.loads(T1F1_SETTINGS),
        "panel_d": {
            "column": "bins_bacterial_analysis_set",
            "ylabel": "Bacterial analysis bins per sample",
            "caption_term": "bacterial analysis bins",
        },
        "caption_source": "Built from supplement/S1_samples_508.tsv and "
        "results/manuscript/blank_audit_part2_blank_like_animals.tsv by the rule fig1_508. Panel D counts the 508 "
        "bacterial analysis bins (supplement/S4_bins_508.tsv); panels A-C are those of rule table1_fig1.",
    },
    separators=(",", ":"),
    ensure_ascii=True,
)


rule fig1_508:
    """fig1_sequencing_load_bins_508.png/.pdf/_caption.txt: Figure 1 with panel D on the 508 bins."""
    input:
        s1=rules.bin_set_508.output.s1,
        blank_like=f"{T1F1_DIR}/blank_audit_part2_blank_like_animals.tsv",
        script=f"{workflow.basedir}/scripts/table1_fig1.py",
    output:
        png=f"{T1F1_DIR}/fig1_sequencing_load_bins_508.png",
        pdf=f"{T1F1_DIR}/fig1_sequencing_load_bins_508.pdf",
        caption=f"{T1F1_DIR}/fig1_sequencing_load_bins_508_caption.txt",
    params:
        settings=lambda wildcards: FIG1_508_SETTINGS,
    log:
        f"{LOGS}/bin_set_508/fig1_508.log",
    benchmark:
        f"{LOGS}/bin_set_508/fig1_508.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.blank_like} - - "
        "{output.png} {output.pdf} {output.caption} > {log} 2>&1"


rule bin_set_508_all:
    input:
        rules.bin_set_508.output,
        rules.table3_508.output,
        rules.function_summary_508.output,
        rules.binned_share_508.output,
        rules.fig1_508.output,

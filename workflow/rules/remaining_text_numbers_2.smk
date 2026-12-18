"""The remaining manuscript text numbers that have a verified source, target `remaining_text_numbers_2`.

New files only. Two rules, both reading committed tables:

  erwinia_pantoea_anib        the one new measurement of this task. `plant_taxa_screen` measured ANIb
                              only inside each flagged bin's own best-matching genus, so the
                              Erwinia-vs-P. ananatis and Pantoea-vs-E. amylovora cells never existed.
                              This fills the 11 x 2 grid with the ANIb implementation imported
                              unchanged from workflow/scripts/plant_taxa_screen.py, and writes a
                              regression table comparing the 11 cells that run already measured.
  remaining_text_numbers_2    every other table, read-only on committed outputs.

Nothing under results/public_bats is read or written, no binning runs, no database search runs, and
no existing file is an output of either rule.
"""

RTN2_OUT = f"{RESULTS}/remaining_text_numbers_2"
RTN2_DOCS = f"{workflow.basedir}/../docs/remaining_text_numbers_2"
RTN2_SCRIPT = f"{workflow.basedir}/scripts/remaining_text_numbers_2.py"
RTN2_ANIB_SCRIPT = f"{workflow.basedir}/scripts/erwinia_pantoea_anib.py"
RTN2_ANIB = f"{RTN2_OUT}/erwinia_pantoea_anib.tsv"
RTN2_PTS = f"{RESULTS}/plant_taxa_screen"

RTN2_TABLES = ["s7k_s7l_s7m_mapping.tsv", "rae6_ams_contig_values.tsv", "marker_closeness_values.tsv",
               "bin_specialists.tsv", "bin_specialist_genus_rollup.tsv",
               "public_bat_rickettsia_ani.tsv", "ams_marker_scope.tsv",
               "marker_identity_by_genus_group.tsv", "blank_read_origin_shares.tsv",
               "erwinia_pantoea_anib.tsv", "erwinia_pantoea_anib_regression.tsv",
               "register_rows.tsv"]


rule erwinia_pantoea_anib:
    """ANIb of the flagged Erwinia and Pantoea bins against E. amylovora and P. ananatis."""
    input:
        script=RTN2_ANIB_SCRIPT,
        module=f"{workflow.basedir}/scripts/plant_taxa_screen.py",
        screen=f"{workflow.basedir}/../docs/plant_taxa_bin_screen.tsv",
        meta=f"{RTN2_PTS}/ref_meta.tsv",
        bins=f"{RTN2_PTS}/bins.list",
        previous=f"{RTN2_PTS}/anib.tsv",
    output:
        anib=RTN2_ANIB,
        check=f"{RTN2_OUT}/erwinia_pantoea_anib_regression.tsv",
    params:
        refs=f"{RTN2_PTS}/refs",
        tmp=f"{RTN2_OUT}/anib_tmp",
        nice="nice -n 19 ionice -c 3",
    log:
        f"{LOGS}/remaining_text_numbers_2/erwinia_pantoea_anib.log",
    benchmark:
        f"{BENCH}/remaining_text_numbers_2/erwinia_pantoea_anib.tsv"
    threads: 8
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; mkdir -p {params.tmp}; {params.nice} python -I {input.script} {input.screen} "
        "{input.meta} {params.refs} {input.bins} . $(command -v blastn) {threads} {params.tmp} "
        "{output.anib} {output.check}) > {log} 2>&1"


rule remaining_text_numbers_2_tables:
    """Every other table of the task, read-only on committed outputs, one core at the lowest priority."""
    input:
        script=RTN2_SCRIPT,
        anib=RTN2_ANIB,
        t6b="supplement/Table6b_escherichia_bins_final.tsv",
        t6d="supplement/Table6d_vibrio_bin_final.tsv",
        rae6=f"{RESULTS}/rae6_ams_contigs/table1_ams_contigs.tsv",
        t3ss=f"{RESULTS}/rae6_ams_contigs/table2_t3ss_contigs.tsv",
        closeness=f"{workflow.basedir}/../docs/marker_copy_closeness/diet_contrast_by_reference.tsv",
        bft=f"{RESULTS}/bin_function_table/bin_function_table_508.tsv",
        rickettsia=(f"{workflow.basedir}/../docs/public_bat_chlamydia_rickettsia_check/"
                    "public_bat_chlamydia_rickettsia_ani.tsv"),
        loose=f"{workflow.basedir}/../docs/plant_markers_loose_tier/loose_tier_by_bin_marker.tsv",
        blanks=f"{RESULTS}/manuscript/blank_read_origin.tsv",
    output:
        tables=expand(f"{RTN2_OUT}/{{table}}", table=RTN2_TABLES),
        docs=expand(f"{RTN2_DOCS}/{{table}}", table=RTN2_TABLES),
    params:
        out=RTN2_OUT,
        docs=RTN2_DOCS,
        nice="nice -n 19 ionice -c 3",
    log:
        f"{LOGS}/remaining_text_numbers_2/tables.log",
    threads: 1
    conda:
        "../../envs/refpy.yaml"
    shell:
        "(set -e; mkdir -p {params.out} {params.docs}; {params.nice} python -I {input.script} . "
        "{params.out} {params.docs} {input.anib}) > {log} 2>&1"


rule remaining_text_numbers_2:
    """Target: the remaining text numbers with a verified source."""
    input:
        rules.remaining_text_numbers_2_tables.output,

"""Every number quoted in the manuscript text, target `manuscript_text_numbers`.

Inputs are the author's list of quoted numbers (docs/manuscript_text_numbers/), three new config files and the
tables they name; no existing file is changed and nothing is rebinned.

  config/manuscript_text_tables.tsv        the source table of every quantity, its state and the rule that writes it
  config/manuscript_text_numbers.tsv       one row per quantity: how it is computed from those tables
  config/manuscript_text_numbers_rows.tsv  one row per number in the text, pointing at its quantity
  config/manuscript_text_parameters.yaml   the numbers that are not data values (thresholds, labels, names, years)

Outputs (results/manuscript_text_numbers/):
  hunted_vs_live_caught.tsv   the 6 hunted against the 7 live-caught mallards (Fisher's exact test and Mann-Whitney)
  supplementary_note_1.tsv    every number of Supplementary Note 1
  derived_quantities.tsv      every quantity no existing table holds as a cell, with its expression and inputs
  manuscript_text_numbers.tsv the registry, one row per quantity
  manuscript_text_numbers_to_register_filled.tsv   the author's list with the three columns filled
  status_summary.tsv          counts by status
  report.md                   the written report

`manuscript_numbers_all` joins this registry to the table registry of rule `manuscript_numbers`.
"""

MTN_OUT = "results/manuscript_text_numbers"
MTN_TABLES = "config/manuscript_text_tables.tsv"
MTN_QUANT = "config/manuscript_text_numbers.tsv"
MTN_ROWS = "config/manuscript_text_numbers_rows.tsv"
MTN_PARAMS = "config/manuscript_text_parameters.yaml"
MTN_TEXT = "docs/manuscript_text_numbers/manuscript_text_numbers_to_register.tsv"
MTN_LIB = f"{workflow.basedir}/scripts/manuscript_text_numbers_lib.py"


def mtn_sources():
    """Every table the quantities read, so the registry is rebuilt when one of them changes."""
    paths = []
    with open(MTN_TABLES) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            p = row["path"]
            if p and not p.startswith(MTN_OUT) and os.path.exists(p):
                paths.append(p)
    return paths


rule manuscript_text_numbers_extra_tables:
    """The two tables the text quotes that no rule produced: the hunted test and Supplementary Note 1."""
    input:
        tables=MTN_TABLES,
        lib=MTN_LIB,
        script=f"{workflow.basedir}/scripts/manuscript_text_extra_tables.py",
        sources=mtn_sources(),
    output:
        hunted=f"{MTN_OUT}/hunted_vs_live_caught.tsv",
        note1=f"{MTN_OUT}/supplementary_note_1.tsv",
    log:
        "logs/manuscript_text_numbers/extra_tables.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.tables} {output.hunted} {output.note1} > {log} 2>&1"


rule manuscript_text_numbers_derived:
    """Every quoted quantity that no existing table holds as a cell: value, expression and input tables."""
    input:
        tables=MTN_TABLES,
        quant=MTN_QUANT,
        lib=MTN_LIB,
        script=f"{workflow.basedir}/scripts/manuscript_text_numbers.py",
        extra=[f"{MTN_OUT}/hunted_vs_live_caught.tsv", f"{MTN_OUT}/supplementary_note_1.tsv"],
        sources=mtn_sources(),
    output:
        f"{MTN_OUT}/derived_quantities.tsv",
    log:
        "logs/manuscript_text_numbers/derived.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} derived {output} > {log} 2>&1"


rule manuscript_text_numbers:
    """The registry of the quoted numbers, the filled author list and the counts by status."""
    input:
        tables=MTN_TABLES,
        quant=MTN_QUANT,
        rows=MTN_ROWS,
        params=MTN_PARAMS,
        text=MTN_TEXT,
        derived=f"{MTN_OUT}/derived_quantities.tsv",
        lib=MTN_LIB,
        script=f"{workflow.basedir}/scripts/manuscript_text_numbers.py",
        sources=mtn_sources(),
    output:
        registry=f"{MTN_OUT}/manuscript_text_numbers.tsv",
        filled=f"{MTN_OUT}/manuscript_text_numbers_to_register_filled.tsv",
        summary=f"{MTN_OUT}/status_summary.tsv",
    log:
        "logs/manuscript_text_numbers/register.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} register {input.derived} {output.registry} {output.filled} {output.summary}"
        " > {log} 2>&1"


rule manuscript_text_numbers_report:
    """The written report: counts by status, every mismatch, and what cannot be reproduced and why."""
    input:
        registry=f"{MTN_OUT}/manuscript_text_numbers.tsv",
        filled=f"{MTN_OUT}/manuscript_text_numbers_to_register_filled.tsv",
        summary=f"{MTN_OUT}/status_summary.tsv",
        tables=MTN_TABLES,
        script=f"{workflow.basedir}/scripts/manuscript_text_numbers_report.py",
    output:
        f"{MTN_OUT}/report.md",
    log:
        "logs/manuscript_text_numbers/report.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.summary} {input.filled} {input.registry} {input.tables} {output}"
        " > {log} 2>&1"


rule manuscript_level_comparison_users:
    """Every table, figure and number built from results/level_comparison, and what the rebuild at HEAD moves."""
    input:
        committed="results/level_comparison/by_host_group.tsv",
        rebuilt="results/level_comparison_head/tables/by_host_group.tsv",
        changes="results/level_comparison_head/level_comparison_head_changes.tsv",
        script=f"{workflow.basedir}/scripts/manuscript_level_comparison_users.py",
    output:
        consumers=f"{MTN_OUT}/level_comparison/consumers.tsv",
        quantities=f"{MTN_OUT}/level_comparison/quantities.tsv",
    log:
        "logs/manuscript_text_numbers/level_comparison_users.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} . results/level_comparison results/level_comparison_head/tables"
        " {input.changes} %s/level_comparison > {log} 2>&1" % MTN_OUT


rule manuscript_numbers_all:
    """One registry for the table cells and the text numbers together."""
    input:
        tables="docs/pipeline_coverage/verification/manuscript_numbers.tsv",
        text=f"{MTN_OUT}/manuscript_text_numbers.tsv",
        script=f"{workflow.basedir}/scripts/manuscript_numbers_all.py",
    output:
        f"{MTN_OUT}/manuscript_numbers_all.tsv",
    log:
        "logs/manuscript_text_numbers/numbers_all.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.tables} {input.text} {output} > {log} 2>&1"


rule manuscript_text_numbers_all:
    input:
        f"{MTN_OUT}/report.md",
        f"{MTN_OUT}/manuscript_numbers_all.tsv",
        f"{MTN_OUT}/level_comparison/consumers.tsv",
        f"{MTN_OUT}/level_comparison/quantities.tsv",

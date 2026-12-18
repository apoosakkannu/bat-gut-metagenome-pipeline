"""The text-number register on the updated list (v2), target `manuscript_text_numbers_v2`.

The register of 7766c57 (`workflow/scripts/manuscript_text_numbers.py`) run through the configurable wrapper
of dc51738 (`manuscript_text_numbers_configurable.py`) on new v2 config files, plus the side tables and checks
of `workflow/scripts/manuscript_text_numbers_v2.py`. Nothing here writes into an existing output directory.

    snakemake -s workflow/Snakefile_text_numbers_v2 manuscript_text_numbers_v2 --nolock --use-conda --cores 8

Inputs (all new files):
  docs/manuscript_text_numbers_v2/manuscript_text_numbers_to_register_v2.tsv   the author's updated list (811)
  docs/manuscript_text_numbers_v2/manuscript_text_numbers_removed_since_7766c57.tsv   the 40 rows gone
  docs/manuscript_text_numbers_v2/supplementary_notes_to_register.tsv   the edited Supplementary Notes 1 and 6
  docs/manuscript_text_numbers_v2/expected_values.tsv   the values the author expects for the changed rows
  config/manuscript_text_numbers_v2.tsv          the quantities of 7766c57, corrected and extended
  config/manuscript_text_numbers_rows_v2.tsv     text row -> quantity for the 811 rows
  config/manuscript_text_numbers_notes_rows_v2.tsv   the same for the Supplementary Note rows
  config/manuscript_text_tables_v2.tsv           table aliases (7766c57 plus 11)
  config/manuscript_text_parameters_v2.yaml      parameters (7766c57 plus one label)

Outputs in results/manuscript_text_numbers_v2/.
"""

MTN2_OUT = f"{RESULTS}/manuscript_text_numbers_v2"
MTN2_DOCS = "docs/manuscript_text_numbers_v2"
MTN2 = {
    "quantities": "config/manuscript_text_numbers_v2.tsv",
    "rows": "config/manuscript_text_numbers_rows_v2.tsv",
    "notes_rows": "config/manuscript_text_numbers_notes_rows_v2.tsv",
    "tables": "config/manuscript_text_tables_v2.tsv",
    "parameters": "config/manuscript_text_parameters_v2.yaml",
    "text": f"{MTN2_DOCS}/manuscript_text_numbers_to_register_v2.tsv",
    "notes": f"{MTN2_DOCS}/supplementary_notes_to_register.tsv",
    "removed": f"{MTN2_DOCS}/manuscript_text_numbers_removed_since_7766c57.tsv",
    "expected": f"{MTN2_DOCS}/expected_values.tsv",
}
MTN2_WRAP = f"{workflow.basedir}/scripts/manuscript_text_numbers_configurable.py"
MTN2_SCRIPT = f"{workflow.basedir}/scripts/manuscript_text_numbers_v2.py"
MTN2_CODE = [f"{workflow.basedir}/scripts/manuscript_text_numbers.py",
             f"{workflow.basedir}/scripts/manuscript_text_numbers_lib.py", MTN2_WRAP]


def mtn2_sources():
    """Every table the v2 quantities read, so the register is rebuilt when one of them changes."""
    paths = []
    with open(MTN2["tables"]) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = dict(zip(header, line.rstrip("\n").split("\t")))["path"]
            if p and not p.startswith(MTN2_OUT) and os.path.exists(p):
                paths.append(p)
    return paths


def mtn2_args(text, rows):
    return (f"{MTN2['quantities']} {rows} {MTN2['tables']} {MTN2['parameters']} {text} {MTN2_OUT}/")


rule manuscript_text_numbers_v2_derived:
    """Every v2 quantity that is not one cell of an existing table, with its value."""
    input:
        **{k: MTN2[k] for k in ("quantities", "rows", "tables", "parameters", "text")},
        code=MTN2_CODE,
        sources=mtn2_sources(),
    output:
        f"{MTN2_OUT}/derived_quantities.tsv",
    params:
        args=mtn2_args(MTN2["text"], MTN2["rows"]),
    log:
        f"{LOGS}/manuscript_text_numbers_v2/derived.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {MTN2_WRAP} derived {params.args} {output} > {log} 2>&1"


rule manuscript_text_numbers_v2_register:
    """The registry, the filled list and the status counts of the 811 rows."""
    input:
        **{k: MTN2[k] for k in ("quantities", "rows", "tables", "parameters", "text")},
        derived=rules.manuscript_text_numbers_v2_derived.output[0],
        code=MTN2_CODE,
        sources=mtn2_sources(),
    output:
        registry=f"{MTN2_OUT}/manuscript_text_numbers.tsv",
        filled=f"{MTN2_OUT}/manuscript_text_numbers_to_register_v2_filled.tsv",
        summary=f"{MTN2_OUT}/status_summary.tsv",
    params:
        args=mtn2_args(MTN2["text"], MTN2["rows"]),
    log:
        f"{LOGS}/manuscript_text_numbers_v2/register.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {MTN2_WRAP} register {params.args} {input.derived} "
        "{output.registry} {output.filled} {output.summary} > {log} 2>&1"


rule manuscript_text_numbers_v2_notes:
    """The numbers of the edited Supplementary Notes 1 and 6, registered on the same quantities."""
    input:
        **{k: MTN2[k] for k in ("quantities", "notes_rows", "tables", "parameters", "notes")},
        derived=rules.manuscript_text_numbers_v2_derived.output[0],
        code=MTN2_CODE,
        sources=mtn2_sources(),
    output:
        registry=f"{MTN2_OUT}/supplementary_notes/manuscript_text_numbers.tsv",
        filled=f"{MTN2_OUT}/supplementary_notes/supplementary_notes_filled.tsv",
        summary=f"{MTN2_OUT}/supplementary_notes/status_summary.tsv",
    params:
        args=mtn2_args(MTN2["notes"], MTN2["notes_rows"]),
    log:
        f"{LOGS}/manuscript_text_numbers_v2/notes.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {MTN2_WRAP} register {params.args} {input.derived} "
        "{output.registry} {output.filled} {output.summary} > {log} 2>&1"


rule manuscript_text_numbers_v2_tables:
    """Bin accounting from the S4 flags and the Bracken / Kraken2 genus agreement on the cleaned profiles."""
    input:
        s4="supplement/S4_bins_508.tsv",
        bdc=f"{RESULTS}/bin_domain_check/bin_domain_check.tsv",
        s3e="supplement/S3e_read_profiles_cleaned.tsv",
        script=MTN2_SCRIPT,
    output:
        f"{MTN2_OUT}/bin_set_accounting.tsv",
        f"{MTN2_OUT}/bin_domain_reconciliation.tsv",
        f"{MTN2_OUT}/bracken_kraken2_genus_spearman.tsv",
        f"{MTN2_OUT}/bracken_kraken2_genus_spearman_by_animal.tsv",
    log:
        f"{LOGS}/manuscript_text_numbers_v2/tables.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {input.script} tables {input.s4} {input.bdc} {input.s3e} {MTN2_OUT} > {log} 2>&1"


rule manuscript_text_numbers_v2_checks:
    """Expected values, rows gone since 7766c57, status changes, the changed rows and every mismatch."""
    input:
        quantities=MTN2["quantities"],
        tables=MTN2["tables"],
        filled=rules.manuscript_text_numbers_v2_register.output.filled,
        notes=rules.manuscript_text_numbers_v2_notes.output.filled,
        old_rows="config/manuscript_text_numbers_rows.tsv",
        old_filled=f"{RESULTS}/manuscript_text_numbers/manuscript_text_numbers_to_register_filled.tsv",
        removed=MTN2["removed"],
        expected=MTN2["expected"],
        script=MTN2_SCRIPT,
        sources=mtn2_sources(),
    output:
        f"{MTN2_OUT}/expected_values_check.tsv",
        f"{MTN2_OUT}/removed_rows.tsv",
        f"{MTN2_OUT}/status_changes.tsv",
        f"{MTN2_OUT}/changed_rows.tsv",
        f"{MTN2_OUT}/mismatches.tsv",
    log:
        f"{LOGS}/manuscript_text_numbers_v2/checks.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {input.script} checks {input.quantities} {input.tables} {input.filled} "
        "{input.notes} {input.old_rows} {input.old_filled} {input.removed} {input.expected} {MTN2_OUT} > {log} 2>&1"


rule manuscript_text_numbers_v2:
    """The written report of the v2 register."""
    input:
        rules.manuscript_text_numbers_v2_tables.output,
        rules.manuscript_text_numbers_v2_checks.output,
        summary=rules.manuscript_text_numbers_v2_register.output.summary,
        summary_notes=rules.manuscript_text_numbers_v2_notes.output.summary,
        summary_old=f"{RESULTS}/manuscript_text_numbers/status_summary.tsv",
        filled=rules.manuscript_text_numbers_v2_register.output.filled,
        filled_notes=rules.manuscript_text_numbers_v2_notes.output.filled,
        changed=f"{MTN2_DOCS}/changed_quantities.tsv",
        remaining="config/manuscript_text_numbers_remaining.tsv",
        script=MTN2_SCRIPT,
    output:
        f"{MTN2_OUT}/report.md",
    log:
        f"{LOGS}/manuscript_text_numbers_v2/report.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} report {MTN2_OUT} {input.summary} {input.summary_notes} {input.summary_old} "
        "{input.filled} {input.filled_notes} {input.changed} {input.remaining} {output} > {log} 2>&1"

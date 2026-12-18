"""The text-number register over a text-number file named by config, target `manuscript_text_numbers_from_config`.

Rule `manuscript_text_numbers` (commit 7766c57) reads the author's list from one fixed path. This file adds
a second entry into the same register whose five inputs come from config, so an updated list can be
registered with one command and without touching anything. The register itself is unchanged: both rules run
`workflow/scripts/manuscript_text_numbers.py`, this one through a wrapper that only points its input
constants somewhere else.

    snakemake manuscript_text_numbers_from_config --nolock --use-conda --cores 1 \\
      --config manuscript_text_numbers_text=<path to the updated list>

Every input has the committed file as its default, so with no `--config` the rule registers exactly the
list of 7766c57 and must reproduce its status counts. The five keys, under `manuscript_text_numbers:` in
config or as flat `--config` overrides:

  text        the author's list of quoted numbers        docs/manuscript_text_numbers/manuscript_text_numbers_to_register.tsv
  quantities  one row per quantity and its expression    config/manuscript_text_numbers.tsv
  rows        one row per number in the text             config/manuscript_text_numbers_rows.tsv
  tables      the source table of every quantity         config/manuscript_text_tables.tsv
  parameters  the numbers that are not data values       config/manuscript_text_parameters.yaml

Outputs go to `results/manuscript_text_numbers_from_config/`, beside the committed registry and never over
it, so a rerun on a new list can be compared with the committed one rather than replacing it.
"""

import os

MTNC_OUT = f"{RESULTS}/manuscript_text_numbers_from_config"
MTNC_SCRIPT = f"{workflow.basedir}/scripts/manuscript_text_numbers_configurable.py"
MTNC_DEFAULTS = {
    "text": "docs/manuscript_text_numbers/manuscript_text_numbers_to_register.tsv",
    "quantities": "config/manuscript_text_numbers.tsv",
    "rows": "config/manuscript_text_numbers_rows.tsv",
    "tables": "config/manuscript_text_tables.tsv",
    "parameters": "config/manuscript_text_parameters.yaml",
}


def mtnc(key):
    """The configured path of one input: a flat --config override, then the block, then the default."""
    flat = config.get(f"manuscript_text_numbers_{key}")
    if flat:
        return flat
    return config.get("manuscript_text_numbers", {}).get(key, MTNC_DEFAULTS[key])


MTNC = {key: mtnc(key) for key in MTNC_DEFAULTS}


def mtnc_sources():
    """Every table the configured quantities read, so the registry is rebuilt when one of them changes."""
    paths = []
    with open(MTNC["tables"]) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            p = row["path"]
            if p and not p.startswith(MTNC_OUT) and os.path.exists(p):
                paths.append(p)
    return paths


MTNC_ARGS = (f"{MTNC['quantities']} {MTNC['rows']} {MTNC['tables']} {MTNC['parameters']} "
             f"{MTNC['text']} {MTNC_OUT}/")


rule manuscript_text_numbers_from_config_derived:
    """Every quoted quantity no existing table holds as a cell, for the configured list."""
    input:
        quantities=MTNC["quantities"],
        rows=MTNC["rows"],
        tables=MTNC["tables"],
        parameters=MTNC["parameters"],
        text=MTNC["text"],
        register=f"{workflow.basedir}/scripts/manuscript_text_numbers.py",
        lib=f"{workflow.basedir}/scripts/manuscript_text_numbers_lib.py",
        script=MTNC_SCRIPT,
        # The two tables the register needs beside the quantities; built by rule
        # manuscript_text_numbers_extra_tables and read as they stand.
        extra=[f"{RESULTS}/manuscript_text_numbers/hunted_vs_live_caught.tsv",
               f"{RESULTS}/manuscript_text_numbers/supplementary_note_1.tsv"],
        sources=mtnc_sources(),
    output:
        derived=f"{MTNC_OUT}/derived_quantities.tsv",
    params:
        args=MTNC_ARGS,
    log:
        f"{LOGS}/manuscript_text_numbers_from_config/derived.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {input.script} derived {params.args} {output.derived}"
        " > {log} 2>&1"


rule manuscript_text_numbers_from_config:
    """The registry, the filled list and the counts by status, for the configured list."""
    input:
        quantities=MTNC["quantities"],
        rows=MTNC["rows"],
        tables=MTNC["tables"],
        parameters=MTNC["parameters"],
        text=MTNC["text"],
        derived=rules.manuscript_text_numbers_from_config_derived.output.derived,
        register=f"{workflow.basedir}/scripts/manuscript_text_numbers.py",
        lib=f"{workflow.basedir}/scripts/manuscript_text_numbers_lib.py",
        script=MTNC_SCRIPT,
        sources=mtnc_sources(),
    output:
        registry=f"{MTNC_OUT}/manuscript_text_numbers.tsv",
        filled=f"{MTNC_OUT}/manuscript_text_numbers_to_register_filled.tsv",
        summary=f"{MTNC_OUT}/status_summary.tsv",
    params:
        args=MTNC_ARGS,
    log:
        f"{LOGS}/manuscript_text_numbers_from_config/register.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {input.script} register {params.args} {input.derived} "
        "{output.registry} {output.filled} {output.summary} > {log} 2>&1"


rule manuscript_text_numbers_from_config_report:
    """The written report for the configured list."""
    input:
        registry=rules.manuscript_text_numbers_from_config.output.registry,
        filled=rules.manuscript_text_numbers_from_config.output.filled,
        summary=rules.manuscript_text_numbers_from_config.output.summary,
        tables=MTNC["tables"],
        script=f"{workflow.basedir}/scripts/manuscript_text_numbers_report.py",
    output:
        f"{MTNC_OUT}/report.md",
    log:
        f"{LOGS}/manuscript_text_numbers_from_config/report.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.summary} {input.filled} {input.registry} {input.tables} "
        "{output} > {log} 2>&1"

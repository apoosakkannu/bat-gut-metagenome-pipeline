"""The numbers registry (results/manuscript/manuscript_numbers.tsv) and the spec it is built from.

`manuscript_spec` writes one json with everything the numbers, release and checksum scripts need from
config/manuscript.yaml and the numbering file: labels, every deliverable path as the rules name it, the rule that
writes each file (looked up in this workflow, `none` when no rule does), the numbers list and the heavy globs.
"""

MS_SPEC = f"{MS_WORK}/spec.json"


rule manuscript_spec:
    input:
        MS_CONFIG,
        MS_NUMBERING_FILE,
    output:
        MS_SPEC,
    params:
        spec=ms_spec(),
    log:
        f"{MS_LOGS}/manuscript_spec.log",
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/manuscript_spec.py"


rule manuscript_numbers:
    """One row per quoted number: every numeric main-table cell (cleaned and unfiltered) plus config `numbers:`."""
    input:
        spec=MS_SPEC,
        tables=[ms_target(p) for p in ms_files(["main_table"])] + [ms_target(n["file"]) for n in MS["numbers"]],
        script=f"{workflow.basedir}/scripts/manuscript_numbers.py",
    output:
        "results/manuscript/manuscript_numbers.tsv",
    log:
        f"{MS_LOGS}/manuscript_numbers.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.spec} {output} > {log} 2>&1"

"""The release folder and the checksums of the heavy steps.

`manuscript_release` copies every numbered deliverable (cleaned, plus the unfiltered twin where it differs) into
results/manuscript/release/ under its label from the numbering file, with release_manifest.tsv (sha256 per file),
release_environments.tsv (pinning of every conda environment) and SHA256SUMS. `manuscript_heavy_checksums` hashes the
existing assembly, binning and Kraken2 outputs listed in config/manuscript.yaml `heavy:` (they are covered by the dry
run, not rerun here).
"""


rule manuscript_release:
    input:
        spec=MS_SPEC,
        files=[ms_target(p) for p in ms_files(MS_KINDS)],
        script=f"{workflow.basedir}/scripts/manuscript_release.py",
    output:
        directory(MS_RELEASE),
    log:
        f"{MS_LOGS}/manuscript_release.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.spec} {output} > {log} 2>&1"


rule manuscript_heavy_checksums:
    input:
        spec=MS_SPEC,
        script=f"{workflow.basedir}/scripts/manuscript_heavy_checksums.py",
    output:
        f"{MS_WORK}/heavy_checksums.tsv",
    log:
        f"{MS_LOGS}/manuscript_heavy_checksums.log",
    threads: 4
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.spec} {threads} {output} > {log} 2>&1"


rule manuscript_light:
    """Every rule that rebuilds from tables only (no search, assembly, binning or Kraken2): the final-rule steps
    that are not heavy, the new tables, the numbers, the release and the heavy checksums."""
    input:
        rules.manuscript_steps.input,
        rules.manuscript_table2_final.output,
        rules.manuscript_numbers.output,
        rules.manuscript_release.output,
        rules.manuscript_heavy_checksums.output,

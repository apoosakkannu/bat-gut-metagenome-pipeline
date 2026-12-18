"""Read-supported acquired genes: the second layer of docs/acquired_layers_decision.md, as a table.

A curated headline acquired gene unit seen at the read level by both ResFinder and MEGARes under the
`level_comparison` read rule, reported per sample and host group in copies per cell, never as carriage. The carriage
headline stays the contig route of `resistome_curated`. Single-database read calls are written beside the layer so
they stay inspectable. No new tool runs: everything is read from the committed Stage 3b and 3c tables and
config/megares_curation.tsv. README: docs/read_supported_acquired/README.md, copied beside the tables.
Target: `read_supported_acquired`.
"""

RSA = f"{RESULTS}/read_supported_acquired"
RSA_README = f"{workflow.basedir}/../docs/read_supported_acquired/README.md"
RSA_SETTINGS = json.dumps(config["level_comparison"]["reads"], separators=(",", ":"))


rule read_supported_acquired_tables:
    """Per sample, per host group and summary tables of the read-supported layer (read_supported_acquired.py)."""
    input:
        curation="config/megares_curation.tsv",
        reads=[f"{RESULTS}/stage3b_reads{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        contigs=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        samples=[f"{RESULTS}/stage3b_reads{s}/samples.tsv" for s in MC_SETS.values()],
        script=f"{workflow.basedir}/scripts/read_supported_acquired.py",
        helper=f"{workflow.basedir}/scripts/resistome_curation_common.py",
        readme=RSA_README,
    output:
        genes=f"{RSA}/genes.tsv",
        single=f"{RSA}/single_database.tsv",
        groups=f"{RSA}/by_host_group.tsv",
        summary=f"{RSA}/summary.tsv",
        readme=f"{RSA}/README.md",
    params:
        settings=RSA_SETTINGS,
    log:
        f"{LOGS}/read_supported_acquired/tables.log",
    benchmark:
        f"{BENCH}/read_supported_acquired/tables.tsv"
    shell:
        "(set -e; python -I {input.script} {RESULTS} {input.curation} '{params.settings}' {RSA}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule read_supported_acquired:
    input:
        rules.read_supported_acquired_tables.output,

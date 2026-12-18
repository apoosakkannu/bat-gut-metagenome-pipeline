"""Bin role profiles: one row per Stage 3m refined bin with the manuscript-plan role tags (host-beneficial,
lens-flagged, acquired resistance, plant benefit, insufficient evidence) and the evidence behind each, joined from the
funcgen tables (GTDB taxonomy, KOs, KEGG modules, CAZy families) and the bin_omes table (acquired resistance with the
`native_on_mobile_element` mark, host-lens flags); plus a per-host-group summary. Nothing is recomputed. Settings
`bin_roles:` in config/config.yaml. README: docs/bin_roles/README.md, copied beside the tables. Target: `bin_roles`.
"""

BR = f"{RESULTS}/bin_roles"
BR_README = f"{workflow.basedir}/../docs/bin_roles/README.md"
BR_SETTINGS = json.dumps({**config["bin_roles"]}, separators=(",", ":"))


rule bin_roles_tables:
    """Per-bin role tags with evidence, and the per-host-group summary (bin_roles.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules bin_roles_tables` builds from the existing tables
        # without pulling their producers into the DAG.
        bins=f"{FGW}/funcgen_bins.tsv",
        kos=f"{FGW}/ko_counts.tsv",
        modules=f"{FGW}/kegg_modules.tsv",
        cazy=f"{FGW}/cazy_families.tsv",
        omes=f"{BO}/bin_omes.tsv",
        script=f"{workflow.basedir}/scripts/bin_roles.py",
        readme=BR_README,
    output:
        bins=f"{BR}/bin_roles.tsv",
        groups=f"{BR}/bin_roles_by_host_group.tsv",
        readme=f"{BR}/README.md",
    params:
        settings=BR_SETTINGS,
    log:
        f"{LOGS}/bin_roles/tables.log",
    benchmark:
        f"{BENCH}/bin_roles/tables.tsv"
    shell:
        "(set -e; mkdir -p {BR}; python -I {input.script} {input.bins} {input.kos} {input.modules} {input.cazy} "
        "{input.omes} '{params.settings}' {output.bins} {output.groups}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule bin_roles:
    input:
        rules.bin_roles_tables.output,

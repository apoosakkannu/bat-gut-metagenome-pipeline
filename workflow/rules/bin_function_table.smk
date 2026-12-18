"""Per-bin function table: one row per retained Stage 3m refined bin with identity, quality, COG category counts and
the eight curated function groups of config/function_catalogue.tsv, raw and per 1,000 predicted genes, each with its
own valence label and flags; the per-substrate carbohydrate functions, the overall CAZyme density and the three
per-bin specialist calls (catalogue v2a); plus the excluded bins, a per-host-group summary and a shortlist of key bins. Joined
from the existing funcgen, bin_omes, bin_roles and bin_domain_check tables; nothing is recomputed and no input
changes. Groups are never combined into one score. Settings `bin_function_table:` in config/config.yaml, catalogue
config/function_catalogue.tsv. README: docs/bin_function_table/README.md, copied beside the tables.
Target: `bin_function_table`.
"""

BFT = f"{RESULTS}/bin_function_table"
BFT_LAYERS = f"{BFT}/.layers"
# The two passes of the bacteria-only contig filter. Only the per-bin and per-host-group tables are merged
# column by column; the excluded-bin list and the shortlist can hold different bins in the two passes, so the
# filtered pass writes those beside the unfiltered ones instead.
BFT_MERGE_SPECS = " ".join([
    "bin_function_table.tsv:bin_id",
    "bin_function_table_by_host_group.tsv:host_group",
])
BFT_README = f"{workflow.basedir}/../docs/bin_function_table/README.md"
BFT_SETTINGS = json.dumps({**config["bin_function_table"]}, separators=(",", ":"))


rule bin_function_table_tables:
    """Per-bin function groups, the excluded bins, the host-group summary and the shortlist (bin_function_table.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules bin_function_table_tables` builds from the existing
        # tables without pulling their producers into the DAG.
        catalogue=config["bin_function_table"]["catalogue"],
        bins=f"{FGW}/funcgen_bins.tsv",
        kos=f"{FGW}/ko_counts.tsv",
        modules=f"{FGW}/kegg_modules.tsv",
        cazy=f"{FGW}/cazy_families.tsv",
        omes=[f"{BO}/.layers/all/bin_omes.tsv", f"{BO}/.layers/bacteria_only/bin_omes.tsv"],
        roles=f"{BR}/bin_roles.tsv",
        domain=f"{BDC}/bin_domain_check.tsv",
        script=f"{workflow.basedir}/scripts/bin_function_table.py",
        merge=f"{workflow.basedir}/scripts/bacteria_only_merge.py",
        readme=BFT_README,
    output:
        bins=f"{BFT}/bin_function_table.tsv",
        excluded=f"{BFT}/bin_function_table_excluded.tsv",
        groups=f"{BFT}/bin_function_table_by_host_group.tsv",
        shortlist=f"{BFT}/bin_function_table_shortlist.tsv",
        excluded_bo=f"{BFT}/bin_function_table_excluded_bacteria_only.tsv",
        shortlist_bo=f"{BFT}/bin_function_table_shortlist_bacteria_only.tsv",
        changes=f"{BFT}/bacteria_only_changes.tsv",
        catalogue=f"{BFT}/function_catalogue.tsv",
        readme=f"{BFT}/README.md",
    params:
        settings=BFT_SETTINGS,
        layers=BFT_LAYERS,
        omes_dir=f"{BO}/.layers",
    log:
        f"{LOGS}/bin_function_table/tables.log",
    benchmark:
        f"{BENCH}/bin_function_table/tables.tsv"
    shell:
        "(set -e; mkdir -p {BFT} {params.layers}/all {params.layers}/bacteria_only; "
        "for layer in all bacteria_only; do "
        "  python -I {input.script} {input.catalogue} {input.bins} {input.kos} {input.modules} {input.cazy} "
        "    {params.omes_dir}/$layer/bin_omes.tsv {input.roles} {input.domain} '{params.settings}' "
        "    {params.layers}/$layer/bin_function_table.tsv "
        "    {params.layers}/$layer/bin_function_table_excluded.tsv "
        "    {params.layers}/$layer/bin_function_table_by_host_group.tsv "
        "    {params.layers}/$layer/bin_function_table_shortlist.tsv; "
        "done; "
        "for spec in {BFT_MERGE_SPECS}; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} {params.layers}/all/$name {params.layers}/bacteria_only/$name $keys "
        "    {BFT}/$name {params.layers}/changes.$name; "
        "done; "
        "cp {params.layers}/all/bin_function_table_excluded.tsv {output.excluded}; "
        "cp {params.layers}/all/bin_function_table_shortlist.tsv {output.shortlist}; "
        "cp {params.layers}/bacteria_only/bin_function_table_excluded.tsv {output.excluded_bo}; "
        "cp {params.layers}/bacteria_only/bin_function_table_shortlist.tsv {output.shortlist_bo}; "
        "head -1 {params.layers}/changes.bin_function_table.tsv > {output.changes}; "
        "tail -q -n +2 {params.layers}/changes.*.tsv >> {output.changes}; "
        "cp {input.catalogue} {output.catalogue}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule bin_function_table:
    input:
        rules.bin_function_table_tables.output,

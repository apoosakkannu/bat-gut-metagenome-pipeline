"""Bin resistome and virulome: one row per Stage 3m refined bin joining the curated resistance layer
(results/resistome_curated/hits.tsv, contig route, categories of config/megares_curation.tsv), the Stage 3f host-lens
virulence columns and flags, the geNomad plasmid / virus calls of the contigs carrying those genes, and the bin's host,
sample, Kraken2 majority genus, CheckM2 quality, size and depth; plus a per-host-group summary (share of acquired-gene
contigs in any bin and in high-quality bins, the taxa carrying acquired genes, bins with acquired resistance and
flagged virulence). geNomad and contig lengths come from the Stage 3c assembly the bins were built on
(`binning.assembly_dir`). README: docs/bin_omes/README.md, copied beside the tables. Target: `bin_omes`.
"""

BO = f"{RESULTS}/bin_omes"
BO_LAYERS = f"{BO}/.layers"
# The two passes of the bacteria-only contig filter, and the key columns each table is merged on.
BO_MERGE_SPECS = " ".join([
    "bin_omes.tsv:run_accession,bin",
    "bin_omes_by_host_group.tsv:host_group",
])
BO_README = f"{workflow.basedir}/../docs/bin_omes/README.md"
BO_SETTINGS = json.dumps({"lens_filter": config["virulence_lens"]["lens_filter"]}, separators=(",", ":"))


rule bin_omes_tables:
    """Per-bin and per-host-group resistome / virulome tables (bin_omes.py)."""
    input:
        bins=rules.binning_analysis_tables.output.bins,
        summary=rules.binning_analysis_tables.output.summary,
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        hits=rules.resistome_curated.output.hits_tsv,
        lens_bins=[rules.virulence_lens_tables.output.all_bins, rules.virulence_lens_tables.output.bo_bins],
        lens_contigs=[rules.virulence_lens_tables.output.all_contigs, rules.virulence_lens_tables.output.bo_contigs],
        contigs=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        genomad=[f"{ASM}/{r}/genomad/gn/{r}.contigs_aggregated_classification/{r}.contigs_aggregated_classification.tsv"
                 for r in BIN_RUNS],
        kraken=[f"{ASM}/{r}/kraken2/contigs.tsv.gz" for r in BIN_RUNS],
        script=f"{workflow.basedir}/scripts/bin_omes.py",
        labels=rules.contig_domain_table.output.labels,
        merge=f"{workflow.basedir}/scripts/bacteria_only_merge.py",
        cd_helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
        readme=BO_README,
    output:
        bins=f"{BO}/bin_omes.tsv",
        groups=f"{BO}/bin_omes_by_host_group.tsv",
        changes=f"{BO}/bacteria_only_changes.tsv",
        all_bins=f"{BO_LAYERS}/all/bin_omes.tsv",
        bo_bins=f"{BO_LAYERS}/bacteria_only/bin_omes.tsv",
        readme=f"{BO}/README.md",
    params:
        runs_file=f"{BO}/bin_omes.runs",
        runs=" ".join(BIN_RUNS),
        settings=BO_SETTINGS,
        layers=BO_LAYERS,
        lens_dir=f"{VLW}/.layers",
    log:
        f"{LOGS}/bin_omes/tables.log",
    benchmark:
        f"{BENCH}/bin_omes/tables.tsv"
    shell:
        "(set -e; mkdir -p {BO} {params.layers}/all {params.layers}/bacteria_only; "
        "printf '%s\\n' {params.runs} > {params.runs_file}; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd_labels=none; else cd_labels={input.labels}; fi; "
        "  python -I {input.script} {input.bins} {BINA} {ASM} {input.hits} "
        "    {params.lens_dir}/$layer/virulence_lens_by_bin.tsv "
        "    {params.lens_dir}/$layer/virulence_lens_contigs.tsv "
        "    '{params.settings}' {params.runs_file} {params.layers}/$layer $cd_labels {input.contigs}; "
        "done; "
        "for spec in {BO_MERGE_SPECS}; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} {params.layers}/all/$name {params.layers}/bacteria_only/$name $keys "
        "    {BO}/$name {params.layers}/changes.$name; "
        "done; "
        "head -1 {params.layers}/changes.bin_omes.tsv > {output.changes}; "
        "tail -q -n +2 {params.layers}/changes.*.tsv >> {output.changes}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule bin_omes:
    input:
        rules.bin_omes_tables.output,

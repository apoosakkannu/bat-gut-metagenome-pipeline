"""Reads, contigs and bins: the resistome (curated acquired, intrinsic and species-intrinsic gene units) and the
virulome (VFDB, the E. coli set and bacterial lens-diagnostic PHI-base genes within species) of every run counted at
three levels: host-free reads (Stage 3b / 3f read routes, filtered by `level_comparison.reads` and also unfiltered),
Stage 3c contigs (the existing contig cut-offs) and Stage 3m refined bins. Per sample and host group: distinct genes
per level, reads-only / contigs-only / both / in bins, recovery fractions, copies per cell of the reads-only genes
and the correlation of read copies per cell with contig coverage per cell for genes seen at both levels. No new tool
runs. README: docs/level_comparison/README.md, copied beside the tables. Target: `level_comparison`.
"""

LC = f"{RESULTS}/level_comparison"
LC_LAYERS = f"{LC}/.layers"
# The two passes of the bacteria-only contig filter, and the key columns each table is merged on.
LC_MERGE_SPECS = " ".join([
    "genes.tsv:run_accession,gene_set,gene",
    "by_sample.tsv:run_accession,gene_set",
    "by_host_group.tsv:host_group,gene_set",
    "summary.tsv:host_group,gene_set",
])
LC_README = f"{workflow.basedir}/../docs/level_comparison/README.md"
LC_SETTINGS = json.dumps(
    {
        "reads": config["level_comparison"]["reads"],
        "commensal_gut_relatives": VL["commensal_gut_relatives"],
        "lens_filter": VL["lens_filter"],
        "min_reference_length": VL["min_reference_length"],
        "species_lens": VL_SPECIES_LENS,
        "taxonomy_nodes": VL["taxonomy_nodes"],
        "taxonomy_names": VL["taxonomy_names"],
    },
    separators=(",", ":"),
)


rule level_comparison_tables:
    """Per gene, per sample and per host group tables (level_comparison.py)."""
    input:
        curation="config/megares_curation.tsv",
        reads=[f"{RESULTS}/stage3b_reads{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        contigs=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        samples=[f"{RESULTS}/stage3b_reads{s}/samples.tsv" for s in MC_SETS.values()],
        virulence=[f"{VRW}/runs/{r}/.sample_done" for r in VL_RUNS],
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        coverage=[f"{ASM}/{r}/map/coverage.tsv.gz" for r in VL_RUNS],
        meta=rules.virulence_phibase_subset.output.meta,
        faa=rules.virulence_phibase_subset.output.faa,
        gutrel=rules.virulence_lens_gutrel_homologs.output.hits,
        taxonomy=[VL["taxonomy_nodes"], VL["taxonomy_names"]],
        species_lens=VL_SPECIES_LENS,
        script=f"{workflow.basedir}/scripts/level_comparison.py",
        helpers=[f"{workflow.basedir}/scripts/{s}.py" for s in
                 ("resistome_curation_common", "virulence_lens_common", "virulence_source_species", "phibase_domain")],
        readme=LC_README,
        labels=rules.contig_domain_table.output.labels,
        merge=f"{workflow.basedir}/scripts/bacteria_only_merge.py",
        cd_helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        genes=f"{LC}/genes.tsv",
        samples=f"{LC}/by_sample.tsv",
        groups=f"{LC}/by_host_group.tsv",
        summary=f"{LC}/summary.tsv",
        changes=f"{LC}/bacteria_only_changes.tsv",
        all_genes=f"{LC_LAYERS}/all/genes.tsv",
        bo_genes=f"{LC_LAYERS}/bacteria_only/genes.tsv",
        readme=f"{LC}/README.md",
    params:
        runs_file=f"{LC}/level_comparison.runs",
        runs=" ".join(VL_RUNS),
        settings=LC_SETTINGS,
        layers=LC_LAYERS,
    log:
        f"{LOGS}/level_comparison/tables.log",
    benchmark:
        f"{BENCH}/level_comparison/tables.tsv"
    shell:
        "(set -e; mkdir -p {LC} {params.layers}/all {params.layers}/bacteria_only; "
        "printf '%s\\n' {params.runs} > {params.runs_file}; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd_labels=none; else cd_labels={input.labels}; fi; "
        "  python -I {input.script} {RESULTS} {input.curation} {VRW} {BINA} {ASM} {input.meta} {input.faa} "
        "    {input.gutrel} '{params.settings}' {params.runs_file} {params.layers}/$layer $cd_labels; "
        "done; "
        "for spec in {LC_MERGE_SPECS}; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} {params.layers}/all/$name {params.layers}/bacteria_only/$name $keys "
        "    {LC}/$name {params.layers}/changes.$name; "
        "done; "
        "head -1 {params.layers}/changes.by_sample.tsv > {output.changes}; "
        "tail -q -n +2 {params.layers}/changes.*.tsv >> {output.changes}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule level_comparison:
    input:
        rules.level_comparison_tables.output,

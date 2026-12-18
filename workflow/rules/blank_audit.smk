"""Blank audit of the two extraction blanks, target `blank_audit`.

blank_audit.tsv: one row per audit row and level. Rows: the four curated resistance categories (acquired headline
layer, intrinsic, species-intrinsic, biocide/metal; ResFinder + MEGARes), the virulence genes per database (VFDB,
Victors, E. coli set, bacterial lens-diagnostic PHI-base) and lens (species-to-lens label, PHI-base host label) plus
each database over all lenses, and the 13 contig marker families (contig level only). Per blank: genes, genes per
Mb, abundance per Mb (reads per Mb of host-free reads, or gene-contig pairs per Mb assembled) and the genes; per host
group the per-animal medians; and how many animal x gene pairs the blanks flag.

blank_audit_flags.tsv: every animal x gene (or family) pair at one level where the animal and at least one blank
carry the gene, the per-Mb density of each, the blank / animal ratios and `flag` = 1 when a blank's density is at
least `BA_FLAG_FRACTION` of the animal's.

Calls follow level_comparison.py (filtered read level, contigs after the minimum reference length, all contigs) and
are checked against results/level_comparison/genes.tsv. Definitions are in workflow/scripts/blank_audit.py.
Settings are fixed here (no config block): flag fraction 0.10, nominal read length 150 nt for the host-free Mb.
"""

BA_FLAG_FRACTION = 0.10
BA_READ_LENGTH = 150
BA_RUNS = f"{T1F1_DIR}/.blank_audit.runs"
BA_SETTINGS = json.dumps(
    {
        "results": RESULTS,
        "virulence_dir": VRW,
        "curation": "config/megares_curation.tsv",
        "reads": config["level_comparison"]["reads"],
        "min_reference_length": VL["min_reference_length"],
        "lens_filter": VL["lens_filter"],
        "commensal_gut_relatives": VL["commensal_gut_relatives"],
        "species_lens": VL_SPECIES_LENS,
        "taxonomy_nodes": VL["taxonomy_nodes"],
        "taxonomy_names": VL["taxonomy_names"],
        "phibase_meta": f"{VR_PHI}/phibase_protein_meta.tsv",
        "phibase_faa": f"{VR_PHI}/phibase_virulence.faa",
        "gut_relative_hits": f"{VLW}/phibase_vs_gut_relatives.tsv",
        "level_comparison_genes": f"{RESULTS}/level_comparison/genes.tsv",
        "marker_counts": f"{RESULTS}/contig_function_counts/counts_by_sample.tsv",
        "marker_blanks": f"{workflow.basedir}/../supplement/S10f_blank_marker_density.tsv",
        "runs_file": BA_RUNS,
        "read_length": BA_READ_LENGTH,
        "flag_fraction": BA_FLAG_FRACTION,
    },
    separators=(",", ":"),
)


rule blank_audit:
    """blank_audit.tsv and blank_audit_flags.tsv (blank_audit.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules blank_audit` builds from the existing tables.
        curation="config/megares_curation.tsv",
        reads=[f"{RESULTS}/stage3b_reads{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        contigs=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        samples=[f"{RESULTS}/stage3b_reads{s}/samples.tsv" for s in MC_SETS.values()],
        assembly=[f"{RESULTS}/stage3c_assembly{s}/assembly_stats.tsv" for s in MC_SETS.values()],
        virulence=[f"{VRW}/runs/{r}/.sample_done" for r in VL_RUNS],
        meta=f"{VR_PHI}/phibase_protein_meta.tsv",
        faa=f"{VR_PHI}/phibase_virulence.faa",
        gutrel=f"{VLW}/phibase_vs_gut_relatives.tsv",
        species_lens=VL_SPECIES_LENS,
        level_comparison=f"{RESULTS}/level_comparison/genes.tsv",
        marker_counts=f"{RESULTS}/contig_function_counts/counts_by_sample.tsv",
        marker_blanks=f"{workflow.basedir}/../supplement/S10f_blank_marker_density.tsv",
        script=f"{workflow.basedir}/scripts/blank_audit.py",
        helpers=[f"{workflow.basedir}/scripts/{s}.py" for s in
                 ("resistome_curation_common", "virulence_lens_common", "virulence_source_species", "phibase_domain")],
    output:
        table=f"{T1F1_DIR}/blank_audit.tsv",
        flags=f"{T1F1_DIR}/blank_audit_flags.tsv",
    params:
        runs=" ".join(VL_RUNS),
        settings=BA_SETTINGS,
    log:
        f"{LOGS}/manuscript/blank_audit.log",
    benchmark:
        f"{LOGS}/manuscript/blank_audit.benchmark.tsv"
    shell:
        "(set -e; printf '%s\\n' {params.runs} > {BA_RUNS}; "
        "python -I {input.script} '{params.settings}' {output.table} {output.flags}) > {log} 2>&1"

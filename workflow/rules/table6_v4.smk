"""Table 6 version 4 of the manuscript, target `table6_v4`.

The Stage 3f host lens by host group, the 60 animals only, on bacteria-only contigs and the 509 bacterial analysis
bins, counting only PHI-base entries whose source organism is a bacterium (the `bacterial_` scope of
results/stage3f_virulence_lens; fungal, oomycete and other eukaryote references are left out). One row per host
group plus all animals. Built from the host-lens tables of `results/stage3f_virulence_lens` (target
`virulence_lens`) and the bin list of `results/bin_function_table`; no hit is re-called. Written next to the
Table 1 outputs.

Against version 3 the change is the source scope of the hit and share columns: version 3 counted all PHI-base
source organisms, version 4 counts bacterial ones only, so hits, shares, genes and bin flags now share one scope.
The shared-label hits are added as their own columns, outside the 100 % triple. Definitions and the source of
every column are in make_table6_v4.py.

Column -> existing result it is read from (no new calls):
  host_group                  the four lens host groups, plus the all-animals union row
  animals_n                   stage3f_virulence_lens/virulence_lens_by_host_group.tsv samples_bacteria_only
  bins_509                    virulence_lens_by_bin.tsv rows whose <run>__<bin> is one of the 509 bin_id of
                              bin_function_table/bin_function_table.tsv (gtdb_domain Bacteria)
  <lens>_hits_strict          virulence_lens_by_host_group.tsv bacterial_<lens>_diagnostic_hits_bacteria_only
  <lens>_share_strict_pct     that over the sum of the three lenses' strict hits
  <lens>_hits_commensal       virulence_lens_by_host_group.tsv bacterial_<lens>_commensal_diagnostic_hits_bacteria_only
  <lens>_share_commensal_pct  that over the sum of the three lenses' commensal hits
  shared_hits_strict          bacterial_shared_diagnostic_hits_bacteria_only (not part of either share total)
  shared_hits_commensal       bacterial_shared_commensal_diagnostic_hits_bacteria_only (the same)
  distinct_genes_contig       union of virulence_lens_contigs.tsv
                              phibase_bacterial_diagnostic_gene_names_bacteria_only over the group's contigs
                              (bacterial scope, strict filter: the contig table carries only that set)
  distinct_genes_bin_509      the same union over contig rows whose bin_bacteria_only is one of the 509 bins
  bins_flagged_human          virulence_lens_by_bin.tsv bacterial_lens_flag_bacteria_only, over the 509 bins only
                              (the flag follows each lens's configured filter, so it is not per-filter)
  bins_flagged_animal         the same
  bins_flagged_plant          the same
"""


rule table6_v4:
    """table6_v4.tsv (make_table6_v4.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table6_v4` builds from the existing tables.
        groups=f"{VLW}/virulence_lens_by_host_group.tsv",
        samples=f"{VLW}/virulence_lens_by_sample.tsv",
        bins=f"{VLW}/virulence_lens_by_bin.tsv",
        contigs=f"{VLW}/virulence_lens_contigs.tsv",
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        script=f"{workflow.basedir}/scripts/make_table6_v4.py",
    output:
        table=f"{T1F1_DIR}/table6_v4.tsv",
    log:
        f"{LOGS}/manuscript/table6_v4.log",
    benchmark:
        f"{LOGS}/manuscript/table6_v4.benchmark.tsv"
    shell:
        "python -I {input.script} {input.groups} {input.samples} {input.bins} {input.contigs} "
        "{input.bin_function} {output.table} > {log} 2>&1"

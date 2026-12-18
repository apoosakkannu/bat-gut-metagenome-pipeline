"""Table 6 version 3 of the manuscript, target `table6_v3`.

The Stage 3f host lens by host group, the 60 animals only, on bacteria-only contigs and the 509 bacterial analysis
bins (the 517 high- and medium-quality bins minus the 8 non-bacterial ones). One row per host group plus all
animals. Built from the host-lens tables of `results/stage3f_virulence_lens` (target `virulence_lens`) and the bin
list of `results/bin_function_table`; no hit is re-called. Written next to the Table 1 outputs.

Against version 2 the change is that both diagnostic filters are reported instead of one. Each lens gets its hit
count and its share under the strict (`all`, six gut-relative proteomes) filter and under the `commensal` (three
proteomes) one. Within one filter the three shares sum to 100 %; shares of different filters are not summable.
Definitions, why the two filters differ and the source of every column are in make_table6_v3.py.

Column -> existing result it is read from (no new calls):
  host_group                  the four lens host groups, plus the all-animals union row
  animals_n                   stage3f_virulence_lens/virulence_lens_by_host_group.tsv samples_bacteria_only
  bins_509                    virulence_lens_by_bin.tsv rows whose <run>__<bin> is one of the 509 bin_id of
                              bin_function_table/bin_function_table.tsv (gtdb_domain Bacteria)
  <lens>_hits_strict          virulence_lens_by_host_group.tsv <lens>_diagnostic_hits_bacteria_only
  <lens>_share_strict_pct     that over the sum of the three lenses' strict hits
  <lens>_hits_commensal       virulence_lens_by_host_group.tsv <lens>_commensal_diagnostic_hits_bacteria_only
  <lens>_share_commensal_pct  that over the sum of the three lenses' commensal hits
  distinct_genes_contig       union of virulence_lens_contigs.tsv
                              phibase_bacterial_diagnostic_gene_names_bacteria_only over the group's contigs
                              (PHI-base bacterial scope, strict filter: the contig table carries only that set)
  distinct_genes_bin_509      the same union over contig rows whose bin_bacteria_only is one of the 509 bins
  bins_flagged_human          virulence_lens_by_bin.tsv lens_flag_bacteria_only, counted over the 509 bins only
                              (the flag follows each lens's configured filter, so it is not per-filter)
  bins_flagged_animal         the same
  bins_flagged_plant          the same
"""


rule table6_v3:
    """table6_v3.tsv (make_table6_v3.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table6_v3` builds from the existing tables.
        groups=f"{VLW}/virulence_lens_by_host_group.tsv",
        samples=f"{VLW}/virulence_lens_by_sample.tsv",
        bins=f"{VLW}/virulence_lens_by_bin.tsv",
        contigs=f"{VLW}/virulence_lens_contigs.tsv",
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        script=f"{workflow.basedir}/scripts/make_table6_v3.py",
    output:
        table=f"{T1F1_DIR}/table6_v3.tsv",
    log:
        f"{LOGS}/manuscript/table6_v3.log",
    benchmark:
        f"{LOGS}/manuscript/table6_v3.benchmark.tsv"
    shell:
        "python -I {input.script} {input.groups} {input.samples} {input.bins} {input.contigs} "
        "{input.bin_function} {output.table} > {log} 2>&1"

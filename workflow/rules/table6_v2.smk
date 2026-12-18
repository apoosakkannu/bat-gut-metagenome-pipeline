"""Table 6 version 2 of the manuscript, target `table6_v2`.

The Stage 3f host lens by host group, the 60 animals only, on bacteria-only contigs and the 509 bacterial analysis
bins (the 517 high- and medium-quality bins minus the 8 non-bacterial ones). One row per host group plus all
animals. Built from the host-lens tables of `results/stage3f_virulence_lens` (target `virulence_lens`) and the bin
list of `results/bin_function_table`; no hit is re-called. Written next to the Table 1 outputs.

Against Table 6 the two changes are the single lens filter and the bin set. All three lens shares read the same
filter (`T6V2_SINGLE_FILTER`, the `commensal` one) and are taken over the group's human + animal + plant diagnostic
hits under it, so they sum to 100 %; version 1 followed `virulence_lens.lens_filter`, which puts `plant` on the
`all` filter and the other two on the `commensal` one and so on two denominators. The bin columns keep the 509
bacterial bins instead of all 517. Definitions, the remaining scope caveats and the source of every column are in
make_table6_v2.py.

Column -> existing result it is read from (no new calls):
  host_group                  the four lens host groups, plus the all-animals union row
  animals_n                   stage3f_virulence_lens/virulence_lens_by_host_group.tsv samples_bacteria_only
  bins_509                    virulence_lens_by_bin.tsv rows whose <run>__<bin> is one of the 509 bin_id of
                              bin_function_table/bin_function_table.tsv (gtdb_domain Bacteria)
  human_share_pct             virulence_lens_by_host_group.tsv human_commensal_diagnostic_hits_bacteria_only over
                              the sum of the three lenses' hits under the same filter
  animal_share_pct            the same, animal_commensal_diagnostic_hits_bacteria_only
  plant_share_pct             the same, plant_commensal_diagnostic_hits_bacteria_only
  distinct_genes_contig       union of virulence_lens_contigs.tsv
                              phibase_bacterial_diagnostic_gene_names_bacteria_only over the group's contigs
                              (PHI-base bacterial scope, `all` filter: the contig table carries only that set)
  distinct_genes_bin_509      the same union over contig rows whose bin_bacteria_only is one of the 509 bins
  bins_flagged_human          virulence_lens_by_bin.tsv lens_flag_bacteria_only, counted over the 509 bins only
  bins_flagged_animal         the same
  bins_flagged_plant          the same
"""

# One filter for all three lens shares, so that they sum to 100 %: the commensal gut relatives only. See
# make_table6_v2.py and results/stage3f_virulence_lens/README.md for why the `all` filter is the wrong one here.
T6V2_SINGLE_FILTER = "commensal"


rule table6_v2:
    """table6_v2.tsv (make_table6_v2.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table6_v2` builds from the existing tables.
        groups=f"{VLW}/virulence_lens_by_host_group.tsv",
        samples=f"{VLW}/virulence_lens_by_sample.tsv",
        bins=f"{VLW}/virulence_lens_by_bin.tsv",
        contigs=f"{VLW}/virulence_lens_contigs.tsv",
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        script=f"{workflow.basedir}/scripts/make_table6_v2.py",
    output:
        table=f"{T1F1_DIR}/table6_v2.tsv",
    params:
        single_filter=T6V2_SINGLE_FILTER,
    log:
        f"{LOGS}/manuscript/table6_v2.log",
    benchmark:
        f"{LOGS}/manuscript/table6_v2.benchmark.tsv"
    shell:
        "python -I {input.script} {input.groups} {input.samples} {input.bins} {input.contigs} "
        "{input.bin_function} {params.single_filter} {output.table} > {log} 2>&1"

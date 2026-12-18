"""Table 4 version 2 of the manuscript, target `table4_v2`.

Resistance genes by host group, the 60 animals only, on bacteria-only contigs and the 509 bacterial analysis bins
(the 517 high- and medium-quality bins minus the 8 non-bacterial ones). One row per host group plus all animals.
Definitions and the source of every column are in make_table4_v2.py. Written next to the Table 1 outputs.

Column -> existing result it is read from (no new calls):
  host_group                                   level_comparison/genes.tsv host_group (blanks dropped)
  animals_n                                    level_comparison/genes.tsv distinct run_accession per host group
  animals_with_acquired_gene_curated_contig_of_n
                                               resistome_curated/hits.tsv route=contigs, curated_category=acquired,
                                               curated_headline=1, bacteria_only=1; carriers / animals_n
  acquired_genes_read_supported                read_supported_acquired/genes.tsv read_supported=1 (reads cannot be
                                               filtered to bacteria per read; docs/bacteria_only/README.md)
  acquired_genes_contig                        level_comparison/genes.tsv gene_set=resistome_acquired, contigs_bacteria_only=1
  acquired_genes_bin_509                       level_comparison/genes.tsv gene_set=resistome_acquired, bin_list_bacteria_only
                                               restricted to the 509 bin_id of bin_function_table.tsv
  intrinsic_genes_contig / _bin_509            same, gene_set=resistome_intrinsic
  species_intrinsic_genes_contig / _bin_509    same, gene_set=resistome_species_intrinsic
  biocide_metal_genes_contig                   resistome_curated/hits.tsv route=contigs, curated_category=biocide_metal,
                                               bacteria_only=1 (level_comparison does not carry this category)
  biocide_metal_genes_bin_509                  the same hits on a contig of one of the 509 bins (analysis-set refined
                                               bin FASTAs, BINA/runs/<run>/refined_bins/<bin>.fa)
"""


rule table4_v2:
    """table4_v2.tsv (make_table4_v2.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table4_v2` builds from the existing tables.
        level_comparison=f"{RESULTS}/level_comparison/genes.tsv",
        read_supported=f"{RESULTS}/read_supported_acquired/genes.tsv",
        hits=f"{RESULTS}/resistome_curated/hits.tsv",
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/make_table4_v2.py",
    output:
        table=f"{T1F1_DIR}/table4_v2.tsv",
    log:
        f"{LOGS}/manuscript/table4_v2.log",
    benchmark:
        f"{LOGS}/manuscript/table4_v2.benchmark.tsv"
    shell:
        "python -I {input.script} {input.level_comparison} {input.read_supported} {input.hits} "
        "{input.bin_function} {BINA} {output.table} > {log} 2>&1"

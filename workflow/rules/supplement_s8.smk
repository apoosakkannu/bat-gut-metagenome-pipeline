"""Supplementary Table S8, acquired resistance genes at three levels, target `supplement_s8`.

One row per sample and headline acquired gene unit with presence at the read-supported, contig and bin level and its
copies per cell (S8a), and the same by host group (S8b). Joins the existing three-level comparison outputs only;
nothing is rerun. Settings `supplement_s8:` in config/config.yaml.

Column sources (S8a, one row per run and gene present at one of the three levels):
  host_group, run_accession, sample_id, gene  <- results/level_comparison/genes.tsv (gene_set resistome_acquired)
  read_supported                              <- results/read_supported_acquired/genes.tsv `read_supported` (0 if absent)
  read_supported_databases                    <- results/read_supported_acquired/genes.tsv `databases`
  contig                                      <- results/level_comparison/genes.tsv `contigs`
  bin                                         <- results/level_comparison/genes.tsv `bins` (517 analysis-set bins)
  copies_per_cell_reads                       <- results/read_supported_acquired/genes.tsv `copies_per_cell`
  coverage_per_cell_contigs                   <- results/level_comparison/genes.tsv `contig_coverage_per_cell`
  (contig, bin and coverage_per_cell_contigs read the `_bacteria_only` twin when `supplement_s8.bacteria_only`)
Column sources (S8b, one row per host group and gene):
  host_group, gene                            <- S8a
  samples                                     <- results/level_comparison/by_host_group.tsv `samples`
  samples_read_supported                      <- S8a, checked equal to results/read_supported_acquired/by_host_group.tsv `samples`
  samples_contig, samples_bin                 <- S8a
  copies_per_cell_reads_median, _max          <- results/read_supported_acquired/by_host_group.tsv
                                                 `copies_per_cell_median`, `copies_per_cell_max`
  coverage_per_cell_contigs_median            <- S8a, over the samples with a contig call
"""

SUP8 = config["supplement_s8"]
SUP8W = f"{workflow.basedir}/../supplement"


rule supplement_s8:
    """S8a, S8b and the S8_columns.tsv dictionary (supplement_s8.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s8` builds from the existing tables.
        lc_genes=f"{SUP8['level_comparison']}/genes.tsv",
        lc_by_host_group=f"{SUP8['level_comparison']}/by_host_group.tsv",
        rs_genes=f"{SUP8['read_supported']}/genes.tsv",
        rs_by_host_group=f"{SUP8['read_supported']}/by_host_group.tsv",
        script=f"{workflow.basedir}/scripts/supplement_s8.py",
    output:
        s8a=f"{SUP8W}/S8a_acquired_three_levels.tsv",
        s8b=f"{SUP8W}/S8b_acquired_by_host_group.tsv",
        columns=f"{SUP8W}/S8_columns.tsv",
    params:
        settings=json.dumps(SUP8, separators=(",", ":")),
    log:
        f"{LOGS}/supplement/s8_acquired_three_levels.log",
    benchmark:
        f"{LOGS}/supplement/s8_acquired_three_levels.benchmark.tsv"
    shell:
        "python -I {input.script} '{params.settings}' {output.s8a} {output.s8b} {output.columns} > {log} 2>&1"

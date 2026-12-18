"""eggNOG and CAZyme function annotation of the public bat samples, with the S5e marker-family counts, target
`public_bat_function`. Skeleton: written 2026-11-24, not run yet.

The public bat samples have no function annotation. This is the 60-animal analysis (contig_function_annotation
-> contig_function_counts, the S5e and S5f tables) on the public bats, with one deliberate difference: only
contigs that Kraken2 labels Bacteria are kept (no unclassified, eukaryotic, archaeal or viral contigs).

- Contigs: the public_bats MEGAHIT contigs of at least `contig_function_annotation.min_contig_bp` (1,500 bp)
  whose Kraken2 domain is `contig_function_counts.bacteria_domain`.
- Proteins: reused from the plant marker run (plant_pathogen_markers_public_genes), which called pyrodigal
  3.7.1 meta mode, the Stage 3c caller and version, on every bacteria + unclassified contig of the same length
  floor; the bacterial subset is taken from it, nothing is called again. A sample has to be in
  `plant_pathogen_markers_public.samples` too (its genes step then runs first if needed).
- Annotation: eggNOG-mapper 2.1.13, DIAMOND mode, eggNOG 5.0.2, with the `funcgen` data directory, sensitivity,
  block size and index chunks of contig_function_annotation, in ONE combined job (the database pass is paid per
  job). CAZy families = eggNOG's `CAZy` column, KOs = its `KEGG_ko` column, parsed by the same functions.
- Counts: the 13 families of `contig_function_counts.families` (the S5e families, identifiers unchanged), genes
  per Mb of bacterial contig, depth-weighted by the public_bats samtools coverage, and the share on analysis-set
  bins (CheckM2 high + medium of `binning.quality`).

Every output has the columns of its 60-animal counterpart; the values sit in the `_bacteria` columns and the
unsuffixed (bacteria + unclassified) columns are NA. Every per-sample table appends cohort, host_species,
diet_group, diet and study. Details and the expected outputs: docs/public_bat_function/README.md.

Estimate for the 18 samples (measured on the inputs 2026-11-24): 243,897 bacterial contigs / 1.17 Gb,
1,202,216 proteins (0.47 x the 2,535,881 of the 60 animals). From the 60-animal benchmark (13.2 CPU-ms per protein,
40 GB RSS at block size 4): ~4.4 CPU-hours, ~1.5-2 h wall at 4 threads when the machine has idle cores, longer
under nice 19 when it does not; ~40 GB RAM whatever the thread count; ~1.5 GB peak scratch, ~0.2 GB kept. The
counts step takes a few minutes on one core.
Run:
  snakemake public_bat_function --cores 4 --nolock \
    --allowed-rules public_bat_function_annotation,public_bat_function_counts
"""

PBF = config["public_bat_function"]
PBFW = f"{RESULTS}/public_bat_function"
PBF_SAMPLES = list(PBF["samples"])
_pbf_missing = [s for s in PBF_SAMPLES if s not in PPMP_SAMPLES]
if _pbf_missing:
    raise WorkflowError(
        f"public_bat_function.samples not in plant_pathogen_markers_public.samples (their proteins come from "
        f"that run): {_pbf_missing}"
    )
# The plant marker run must have called genes on every contig this rule keeps, and its per-sample base totals
# are the per-Mb denominator, so its length floor must equal the 60-animal one and its domains include bacteria.
if PPM["min_contig_bp"] != CFA["min_contig_bp"] or CFC["bacteria_domain"] not in PPM["domains"]:
    raise WorkflowError("plant_pathogen_markers contig filter no longer covers the public_bat_function contigs")
PBF_SETTINGS = json.dumps(
    {
        "samples": PBF_SAMPLES,
        "runs": {s: PB_ROWS[s]["runs"] for s in PBF_SAMPLES},
        "cohort": PBF["cohort"],
        "min_contig_bp": CFA["min_contig_bp"],
        "domain": CFC["bacteria_domain"],
        "families": CFC["families"],
        "quality": BIN["quality"],
        "analysis_qualities": BIN["analysis_qualities"],
    },
    separators=(",", ":"),
)
PBF_NICE = f"nice -n {PBF['nice']} ionice -c 3"


rule public_bat_function_annotation:
    """Bacterial-contig proteins of the plant marker run -> eggNOG-mapper -> gene table, per-sample CAZy family and
    KO counts, and per-sample summary (public_bat_function.py select -> emapper.py -> public_bat_function.py
    tables)."""
    input:
        # The proteins of the plant marker run, by path and ancient(): reused as they stand, never recalled.
        faa=[ancient(f"{PPMPW}/genes/{s}.faa") for s in PBF_SAMPLES],
        genes=[ancient(f"{PPMPW}/genes/{s}.genes.tsv.gz") for s in PBF_SAMPLES],
        stats=[ancient(f"{PPMPW}/genes/{s}.contigs.tsv") for s in PBF_SAMPLES],
        diet=PPMP["diet_table"],
        script=f"{workflow.basedir}/scripts/public_bat_function.py",
        helpers=[
            f"{workflow.basedir}/scripts/contig_function_annotation.py",
            f"{workflow.basedir}/scripts/contig_function_counts.py",
        ],
    output:
        genes=f"{PBFW}/contig_genes.tsv.gz",
        annotations=f"{PBFW}/eggnog.annotations.tsv.gz",
        cazy=f"{PBFW}/cazy_families_by_sample.tsv",
        kos=f"{PBFW}/kegg_ko_by_sample.tsv",
        summary=f"{PBFW}/summary_by_sample.tsv",
    params:
        settings=PBF_SETTINGS,
        faa=lambda wc, input: " ".join(input.faa),
        genes=lambda wc, input: " ".join(input.genes),
        stats=lambda wc, input: " ".join(input.stats),
        # eggNOG database and settings of contig_function_annotation (config funcgen), unchanged.
        data=FG["eggnog_data_dir"],
        sensmode=FG["eggnog_sensmode"],
        block_size=FG["eggnog_block_size"],
        index_chunks=FG["eggnog_index_chunks"],
        work=f"{PBFW}/work",
        nice=PBF_NICE,
    log:
        f"{LOGS}/public_bat_function/annotation.log",
    benchmark:
        f"{BENCH}/public_bat_function/annotation.tsv"
    threads: PBF["threads"]
    resources:
        mem_mb=CFA["eggnog_mem_mb"],
    conda:
        "../../envs/eggnog_mapper.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "{params.nice} python -I {input.script} select '{params.settings}' '{params.genes}' '{params.faa}' "
        "'{params.stats}' {params.work}/contigs.faa {params.work}/selected.tsv; "
        "{params.nice} emapper.py -i {params.work}/contigs.faa --itype proteins -m diamond "
        "--sensmode {params.sensmode} --block_size {params.block_size} --index_chunks {params.index_chunks} "
        "--data_dir {params.data} --output contigs --output_dir {params.work} --temp_dir {params.work} "
        "--cpu {threads} --override; "
        "{params.nice} python -I {input.script} tables '{params.settings}' {input.diet} '{params.stats}' "
        "{params.work}/selected.tsv {params.work}/contigs.emapper.annotations "
        "{output.genes} {output.cazy} {output.kos} {output.summary}; "
        "gzip -c {params.work}/contigs.emapper.annotations > {output.annotations}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule public_bat_function_counts:
    """S5e marker-family counts (counts_by_sample.tsv) and S5f totals (totals_by_sample.tsv) of the public bats."""
    input:
        genes=rules.public_bat_function_annotation.output.genes,
        summary=rules.public_bat_function_annotation.output.summary,
        coverage=[f"{PBR}/{s}/coverage.tsv.gz" for s in PBF_SAMPLES],
        checkm2=[f"{PBR}/{s}/bins/refined_bins.checkm2.tsv" for s in PBF_SAMPLES],
        diet=PPMP["diet_table"],
        script=f"{workflow.basedir}/scripts/public_bat_function.py",
    output:
        counts=f"{PBFW}/counts_by_sample.tsv",
        totals=f"{PBFW}/totals_by_sample.tsv",
    params:
        settings=PBF_SETTINGS,
        pb_dir=PBR,
        nice=PBF_NICE,
    log:
        f"{LOGS}/public_bat_function/counts.log",
    benchmark:
        f"{BENCH}/public_bat_function/counts.tsv"
    shell:
        "{params.nice} python -I {input.script} counts '{params.settings}' {input.diet} {input.genes} "
        "{input.summary} {params.pb_dir} {output.counts} {output.totals} > {log} 2>&1"


rule public_bat_function:
    """Target: the annotation tables and the S5e / S5f counts of the public bats."""
    input:
        rules.public_bat_function_annotation.output,
        rules.public_bat_function_counts.output,

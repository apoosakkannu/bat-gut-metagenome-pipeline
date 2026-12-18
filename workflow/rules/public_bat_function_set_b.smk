"""eggNOG and CAZyme function annotation of all public bat samples on set B, with the S5e marker-family counts and the
plant-association KEGG and CAZy functions per megabase, target `public_bat_function_set_b`.

The 60-animal counterpart is version B of function_b_clean_density (06ec7e0). Differences from the skeleton of
267232c (rule public_bat_function, bacteria-only, 18 samples, never run): set B (Kraken2 bacteria + unclassified),
all samples of S11, contigs of at least 1.5 kb. Set B is unfiltered: the public bats have no
blanks of their own. Proteins are those the plant marker runs called (pyrodigal meta), reused where kept; only the
samples neither run covered are called here. eggNOG database, version and settings are those of
contig_function_annotation (config funcgen). Outputs go to results/public_bat_function_set_b only; results/public_bats,
results/supplement and the S11 files are only read. Details: docs/public_bat_function_set_b/README.md.

Short tier (500-1,499 bp): the proteins are predicted and kept (work/short.faa + work/short.selected.tsv, the
denominators in denominators.tsv) but NOT annotated and not in any table: the 60 animals have no short-tier
annotation, so a public-only short tier could not be compared with them (Anbu, 2026-11-25).

Run:
  snakemake public_bat_function_set_b --cores 4 --nolock --use-conda \
    --allowed-rules public_bat_function_set_b_genes public_bat_function_set_b_select \
      public_bat_function_set_b_annotation public_bat_function_set_b_tables public_bat_function_set_b
"""

PBFB = config["public_bat_function_set_b"]
PBFBW = f"{RESULTS}/public_bat_function_set_b"
PBFB_SAMPLES = list(PBFB["samples"])
_pbfb_unknown = [s for s in PBFB_SAMPLES if s not in PB_ROWS]
if _pbfb_unknown:
    raise WorkflowError(f"public_bat_function_set_b.samples not in public_bats.samples: {_pbfb_unknown}")
# Every sample's proteins must come from exactly one place: the plant-pathogen marker run, the plant-association
# marker run's extra samples, or this rule (new_gene_samples).
_pbfb_sources = [set(PPMP_SAMPLES), set(PAM_EXTRA), set(PBFB["new_gene_samples"])]
_pbfb_bad = [s for s in PBFB_SAMPLES if sum(s in x for x in _pbfb_sources) != 1]
if _pbfb_bad or set(PBFB["new_gene_samples"]) - set(PBFB_SAMPLES):
    raise WorkflowError(f"public_bat_function_set_b: protein source not unique for {_pbfb_bad}")
# select writes both length classes; only the primary tier is annotated and tabulated.
PBFB_TIERS = ["primary", "short"]
PBFB_SETTINGS = json.dumps(
    {
        "samples": PBFB_SAMPLES,
        "runs": {s: PB_ROWS[s]["runs"] for s in PBFB_SAMPLES},
        "cohort": PBFB["cohort"],
        "host_group": PBFB["host_group"],
        "new_gene_samples": list(PBFB["new_gene_samples"]),
        "ppm_samples": PPMP_SAMPLES,
        "ppm_genes_dir": f"{PPMPW}/genes",
        "pam_extra_samples": PAM_EXTRA,
        "pam_work": PAM_WORK,
        "own_genes_dir": f"{PBFBW}/genes",
        "public_dir": PBR,
        "script_dir": f"{workflow.basedir}/scripts",
        "short_contig_bp": PAM["short_contig_bp"],
        # contig_rules: set B and the length tiers (the whole block holds quotes and braces a shell string cannot).
        "domains": config["contig_rules"]["contig_set"]["domains"],
        "set_label": config["contig_rules"]["contig_set"]["label"],
        "length_tiers": config["contig_rules"]["length_tiers"],
        "diet_table": PPMP["diet_table"],
        "family_definitions": PBFB["family_definitions"],
        "expected_families": PBFB["expected_families"],
        "plant_definitions": PBFB["plant_definitions"],
        "quality": BIN["quality"],
        "analysis_qualities": BIN["analysis_qualities"],
    },
    separators=(",", ":"),
)
PBFB_NICE = f"nice -n {PBFB['nice']} ionice -c 3"
PBFB_SCRIPT = f"{workflow.basedir}/scripts/public_bat_function_set_b.py"


rule public_bat_function_set_b_genes:
    """pyrodigal meta mode on one sample's set B contigs of one length class, for the samples no plant marker run
    called (plant_association_markers.public_genes, unchanged)."""
    input:
        contigs=f"{PBR}/{{run}}/{{run}}.contigs.fa",
        report=f"{PBR}/{{run}}/kraken2/report.txt",
        kraken=f"{PBR}/{{run}}/kraken2/contigs.tsv.gz",
        script=PBFB_SCRIPT,
    output:
        faa=f"{PBFBW}/genes/{{which}}/{{run}}.faa",
    wildcard_constraints:
        run="|".join(sorted(PBFB["new_gene_samples"], key=len, reverse=True)),
        which="long|short",
    params:
        settings=lambda wc: PBFB_SETTINGS,
        nice=PBFB_NICE,
    log:
        f"{LOGS}/public_bat_function_set_b/genes.{{run}}.{{which}}.log",
    benchmark:
        f"{BENCH}/public_bat_function_set_b/genes.{{run}}.{{which}}.tsv"
    threads: PBFB["threads"]
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{params.nice} python -I {input.script} genes '{params.settings}' {wildcards.run} {wildcards.which} "
        "{output.faa} {threads} > {log} 2>&1"


rule public_bat_function_set_b_select:
    """One query FASTA and selected-gene table per tier, the set B denominators and the protein sources."""
    input:
        ppm=[ancient(f"{PPMPW}/genes/{s}.faa") for s in PBFB_SAMPLES if s in PPMP_SAMPLES],
        pam_long=[ancient(f"{PAM_WORK}/long/{s}.faa") for s in PBFB_SAMPLES if s in PAM_EXTRA],
        pam_short=[ancient(f"{PAM_WORK}/short/{s}.faa") for s in PBFB_SAMPLES
                   if s in PPMP_SAMPLES or s in PAM_EXTRA],
        own=expand(f"{PBFBW}/genes/{{which}}/{{run}}.faa", which=["long", "short"], run=PBFB["new_gene_samples"]),
        labels=[f"{PBR}/{s}/contig_labels.tsv.gz" for s in PBFB_SAMPLES],
        script=PBFB_SCRIPT,
    output:
        # Kept (not temp): the short-tier query is kept for a later annotation.
        faa=expand(f"{PBFBW}/work/{{tier}}.faa", tier=PBFB_TIERS),
        selected=expand(f"{PBFBW}/work/{{tier}}.selected.tsv", tier=PBFB_TIERS),
        denom=f"{PBFBW}/denominators.tsv",
        sources=f"{PBFBW}/protein_sources.tsv",
    params:
        settings=lambda wc: PBFB_SETTINGS,
        work=f"{PBFBW}/work",
        nice=PBFB_NICE,
    log:
        f"{LOGS}/public_bat_function_set_b/select.log",
    benchmark:
        f"{BENCH}/public_bat_function_set_b/select.tsv"
    shell:
        "(set -e; mkdir -p {params.work}; "
        "{params.nice} python -I {input.script} select '{params.settings}' {params.work}; "
        "mv {params.work}/denominators.tsv {output.denom}; mv {params.work}/protein_sources.tsv {output.sources}"
        ") > {log} 2>&1"


rule public_bat_function_set_b_annotation:
    """eggNOG-mapper over one tier's proteins (database and settings of contig_function_annotation), joined back
    to the genes. Refuses to start while less than `min_free_mem_gb` of memory is available."""
    input:
        faa=f"{PBFBW}/work/{{tier}}.faa",
        selected=f"{PBFBW}/work/{{tier}}.selected.tsv",
        script=PBFB_SCRIPT,
    output:
        genes=f"{PBFBW}/{{tier}}/contig_genes.tsv.gz",
        annotations=f"{PBFBW}/{{tier}}/eggnog.annotations.tsv.gz",
    wildcard_constraints:
        tier="primary",
    params:
        settings=lambda wc: PBFB_SETTINGS,
        data=FG["eggnog_data_dir"],
        sensmode=FG["eggnog_sensmode"],
        block_size=FG["eggnog_block_size"],
        index_chunks=FG["eggnog_index_chunks"],
        work=f"{PBFBW}/work/emapper_{{tier}}",
        min_free_kb=PBFB["min_free_mem_gb"] * 1024 * 1024,
        nice=PBFB_NICE,
    log:
        f"{LOGS}/public_bat_function_set_b/annotation.{{tier}}.log",
    benchmark:
        f"{BENCH}/public_bat_function_set_b/annotation.{{tier}}.tsv"
    threads: PBFB["threads"]
    resources:
        mem_mb=CFA["eggnog_mem_mb"],
    conda:
        "../../envs/eggnog_mapper.yaml"
    shell:
        "(set -e; avail=$(awk '/^MemAvailable:/ {{print $2}}' /proc/meminfo); "
        "echo \"MemAvailable ${{avail}} kB, need {params.min_free_kb} kB\"; "
        "if [ \"$avail\" -lt {params.min_free_kb} ]; then echo 'not enough free memory for eggNOG'; exit 1; fi; "
        "rm -rf {params.work}; mkdir -p {params.work}; "
        "{params.nice} emapper.py -i {input.faa} --itype proteins -m diamond "
        "--sensmode {params.sensmode} --block_size {params.block_size} --index_chunks {params.index_chunks} "
        "--data_dir {params.data} --output contigs --output_dir {params.work} --temp_dir {params.work} "
        "--cpu {threads} --override; "
        "{params.nice} python -I {input.script} genetable '{params.settings}' {wildcards.tier} {input.selected} "
        "{params.work}/contigs.emapper.annotations {output.genes}; "
        "gzip -c {params.work}/contigs.emapper.annotations > {output.annotations}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule public_bat_function_set_b_tables:
    """S5e marker-family counts, plant-association functions and totals per sample, one tier."""
    input:
        genes=f"{PBFBW}/{{tier}}/contig_genes.tsv.gz",
        denom=f"{PBFBW}/denominators.tsv",
        families=PBFB["family_definitions"],
        plant=PBFB["plant_definitions"],
        diet=PPMP["diet_table"],
        coverage=[f"{PBR}/{s}/coverage.tsv.gz" for s in PBFB_SAMPLES],
        checkm2=[f"{PBR}/{s}/bins/refined_bins.checkm2.tsv" for s in PBFB_SAMPLES],
        script=PBFB_SCRIPT,
    output:
        s5e=f"{PBFBW}/{{tier}}/s5e_marker_counts_by_animal.tsv",
        plant=f"{PBFBW}/{{tier}}/plant_functions_by_animal.tsv",
        totals=f"{PBFBW}/{{tier}}/totals_by_animal.tsv",
    wildcard_constraints:
        tier="primary",
    params:
        settings=lambda wc: PBFB_SETTINGS,
        out=f"{PBFBW}/{{tier}}",
        nice=PBFB_NICE,
    log:
        f"{LOGS}/public_bat_function_set_b/tables.{{tier}}.log",
    benchmark:
        f"{BENCH}/public_bat_function_set_b/tables.{{tier}}.tsv"
    shell:
        "{params.nice} python -I {input.script} tables '{params.settings}' {wildcards.tier} {input.genes} "
        "{input.denom} {params.out} > {log} 2>&1"


rule public_bat_function_set_b:
    """Target: the tables of the primary tier (set B, >= 1.5 kb, unfiltered)."""
    input:
        expand(f"{PBFBW}/primary/{{f}}.tsv",
               f=["s5e_marker_counts_by_animal", "plant_functions_by_animal", "totals_by_animal"]),

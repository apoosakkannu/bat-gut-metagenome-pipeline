"""PLaBAse PGPT / PIFAR annotation of the bacterial-contig proteins, target `plabase_annotation`.
Skeleton: written 2026-11-24, NOT run.

DIAMOND blastp of the proteins already called on the bacterial contigs of both cohorts against the PLaBAse
plant growth-promoting trait (PGPT) and plant-interaction factor (PIFAR) protein databases, and optionally
the metagenome database mgPGPT-db.

THE DATABASES ARE NOT PINNED YET. The session that wrote this skeleton had no web access and ran nothing,
so the licence, size, version and download URL of PGPT-db, PIFAR-db and mgPGPT-db are unknown here and are
deliberately left EMPTY in config/config.yaml rather than filled with plausible-looking values.
`plabase_fetch` refuses to start while `source` is empty. Before the first run, establish, as
docs/plant_association_checks/README.md section 3.1 sets out:

  1. whether each database is a stable, directly downloadable, versioned file at all, or only a web
     service - if only the latter, this stage cannot be pinned and should not be run;
  2. the licence of each, quoted verbatim into `licence_text` with its page in `licence_source`
     (PLaBAse is an academic resource and academic-use-only terms would constrain publication);
  3. version, release date, byte size and sequence count;
  4. whether the PGPT ontology (level hierarchy) files ship with the sequences - without them
     pgpt_levels_by_sample.tsv cannot be built and the rule writes a header and an explanatory row
     instead of inventing a hierarchy.

The entries then go in config/databases.yaml under `plant_association_databases:`, in the form that file
already uses for ResFinder and CARD (version, release_date, retrieved, source, source_sha256,
source_size_bytes, fasta, fasta_sha256, size_bytes, sequences, licence_source, licence_text, test), and
that file's own convention applies: a filled sha256 is verified and a mismatch stops the run, an empty one
is recorded in results/reference/downloads/<name>.tsv to be copied in and committed.

Queries, bacterial contigs only, nothing re-called (taken with ancient(), as public_bat_function takes
them):
- 60 animals: the contig_function proteins, pyrodigal 3.7.1 meta mode on contigs >= 1,500 bp, restricted
  to Kraken2 domain Bacteria - 2,535,881 proteins.
- Public bats: the plant_pathogen_markers_public per-sample .faa, same caller and settings, same
  bacterial restriction - 1,202,216 proteins.
  3.74 M proteins in total.

Acceptance is the plant_pathogen_markers rule (40% identity, 50% query and subject cover, e-value 1e-5),
so the two plant analyses share one rule; a protein keeps its best hit per database, ties broken by
bitscore then accession, deterministically.

Controls first, always (README section 4). The 11 pinned Erwiniaceae references are the plant-associated
bracket and ship RefSeq protein.faa.gz, so they need no gene calling; the 62-genome Escherichia panel is
the enteric floor and its cache holds only genomic.fna.gz, so its proteins are called with pyrodigal in
SINGLE-genome mode (these are isolates, not metagenomes), ~365 k proteins, ~1.3 CPU-hours. PGPT-db is
built from whole genomes of plant-associated bacteria, so a large share of ANY gut proteome will hit it on
housekeeping genes alone: whatever share of an E. coli proteome hits PGPT-db is the background, and a
sample's share means nothing above it. No PGPT result should be reported without controls.tsv beside it.

Cost (estimate, from this repository's eggNOG DIAMOND benchmark of 13.2 CPU-ms per protein at block size
4 with ~40 GB RSS): PGPT over 3.74 M proteins ~14 CPU-hours, ~3.5-4 h wall at 4 threads nice 19, ~40 GB
RAM at -b4.0 -c1 or ~20 GB at -b2.0 -c4 for ~30% more wall time; PIFAR is a small curated set, so minutes;
tables ~15-30 min on one core. Disk: .dmnd about half the source FASTA (size unknown until the database is
pinned), hits.tsv.gz ~1-3 GB, kept tables ~0.5 GB, scratch ~2x the largest .dmnd and deleted. Budget 50 GB
and re-check once the sizes are known. mgPGPT-db is `optional: true` and off by default precisely because
its size - and therefore its cost - is unknown.

The script this stage calls does not exist yet. It is a rule input, so including this file is safe and
asking for the target stops at once with a MissingInputException naming it.

Run (controls first, then the cohorts):
  snakemake plabase_controls --cores 4 --nolock \
    --allowed-rules plabase_fetch,plabase_controls
"""

import json

PLB = config["plabase_annotation"]
PLBW = f"{RESULTS}/plabase_annotation"
PLB_SCRIPT = f"{workflow.basedir}/scripts/plabase_annotation.py"
PLB_NICE = f"nice -n {PLB['nice']} ionice -c 3"
PLB_DBS = [name for name, entry in PLB["databases"].items() if not entry.get("optional", False)]

PLB_SETTINGS = json.dumps(
    {
        "databases": PLB["databases"],
        "samples": PLB["samples"],
        "public_samples": PLB["public_samples"],
        "cohorts": PLB["cohorts"],
        "min_contig_bp": CFA["min_contig_bp"],
        "bacteria_domain": CFC["bacteria_domain"],
        "max_evalue": PLB["max_evalue"],
        "min_identity": PLB["min_identity"],
        "min_query_cover": PLB["min_query_cover"],
        "min_subject_cover": PLB["min_subject_cover"],
        "max_target_seqs": PLB["max_target_seqs"],
        "quality": BIN["quality"],
        "analysis_qualities": BIN["analysis_qualities"],
    },
    separators=(",", ":"),
)


rule plabase_fetch:
    """Download PGPT-db, PIFAR-db and (when enabled) mgPGPT-db into `databases_dir`, verify every filled
    sha256 and stop on a mismatch, record what was downloaded when a value is empty, and build the DIAMOND
    databases. Refuses to start while a `source` is empty - see the header: the licence, version and size
    have to be established and committed first."""
    input:
        databases=DATABASES_FILE,
        script=PLB_SCRIPT,
    output:
        dmnd=f"{PLB['databases_dir']}/plabase/{{database}}.dmnd",
        record=f"{RESULTS}/reference/downloads/plabase_{{database}}.tsv",
    params:
        settings=PLB_SETTINGS,
        work=f"{PLB['databases_dir']}/plabase/work/{{database}}",
        nice=PLB_NICE,
    log:
        f"{LOGS}/plabase_annotation/fetch.{{database}}.log",
    benchmark:
        f"{BENCH}/plabase_annotation/fetch.{{database}}.tsv"
    threads: PLB["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; mkdir -p {params.work}; "
        "{params.nice} python -I {input.script} fetch '{params.settings}' {wildcards.database} "
        "{input.databases} {params.work} {output.record}; "
        "{params.nice} diamond makedb --threads {threads} --in {params.work}/{wildcards.database}.faa "
        "--db {output.dmnd}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule plabase_controls:
    """The control genomes, searched exactly as the samples are. Erwiniaceae: the pinned RefSeq
    protein.faa.gz of the 11 `erwiniaceae_references`. Escherichia: pyrodigal SINGLE-genome mode on the 62
    panel assemblies of the md5-verified cache, because that cache carries no protein.faa.gz. controls.tsv
    carries one row per genome with control_group (erwiniaceae | escherichia) and the share of its
    proteins hitting each database - the background every sample figure has to be read against."""
    input:
        dmnd=expand(f"{PLB['databases_dir']}/plabase/{{database}}.dmnd", database=PLB_DBS),
        databases=DATABASES_FILE,
        panel=PLB["escherichia_references"],
        script=PLB_SCRIPT,
    output:
        table=f"{PLBW}/controls.tsv",
        hits=f"{PLBW}/controls_hits.tsv.gz",
    params:
        settings=PLB_SETTINGS,
        erwiniaceae_cache=PLB["erwiniaceae_ref_cache"],
        escherichia_cache=PLB["escherichia_ref_cache"],
        dmnd=lambda wc, input: " ".join(input.dmnd),
        work=f"{PLBW}/work/controls",
        nice=PLB_NICE,
    log:
        f"{LOGS}/plabase_annotation/controls.log",
    benchmark:
        f"{BENCH}/plabase_annotation/controls.tsv"
    threads: PLB["threads"]
    resources:
        mem_mb=PLB["mem_mb"],
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "{params.nice} python -I {input.script} control-proteins '{params.settings}' {input.databases} "
        "{input.panel} {params.erwiniaceae_cache} {params.escherichia_cache} {params.work}; "
        "{params.nice} python -I {input.script} search '{params.settings}' {params.work}/controls.faa "
        "'{params.dmnd}' {params.work} {threads}; "
        "{params.nice} python -I {input.script} control-tables '{params.settings}' {params.work} "
        "{output.table} {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule plabase_search:
    """DIAMOND blastp of the bacterial-contig proteins of both cohorts against every enabled database, in
    one job per database (the database pass is paid per job). Proteins come from contig_function
    (60 animals) and plant_pathogen_markers_public (public bats) by path, with ancient(): reused as they
    stand, never re-called."""
    input:
        dmnd=expand(f"{PLB['databases_dir']}/plabase/{{database}}.dmnd", database=PLB_DBS),
        genes=ancient(PLB["genes"]),
        # contig_function keeps no protein FASTA, so the 60-animal proteins come from the Stage 3c
        # pyrodigal calls contig_function_annotation itself reads.
        faa=[ancient(f"{PLB['assembly_dir']}/{run}/genes/{run}.faa") for run in BIN_RUNS],
        public_faa=[ancient(f"{PPMPW}/genes/{s}.faa") for s in PLB["public_samples"]],
        public_genes=[ancient(f"{PPMPW}/genes/{s}.genes.tsv.gz") for s in PLB["public_samples"]],
        script=PLB_SCRIPT,
    output:
        hits=f"{PLBW}/hits.tsv.gz",
        proteins=f"{PLBW}/proteins.tsv.gz",
    params:
        settings=PLB_SETTINGS,
        dmnd=lambda wc, input: " ".join(input.dmnd),
        faa=lambda wc, input: " ".join(input.faa),
        public_faa=lambda wc, input: " ".join(input.public_faa),
        block_size=PLB["diamond_block_size"],
        index_chunks=PLB["diamond_index_chunks"],
        sensitivity=PLB["diamond_sensitivity"],
        work=f"{PLBW}/work/search",
        nice=PLB_NICE,
    log:
        f"{LOGS}/plabase_annotation/search.log",
    benchmark:
        f"{BENCH}/plabase_annotation/search.tsv"
    threads: PLB["threads"]
    resources:
        mem_mb=PLB["mem_mb"],
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "{params.nice} python -I {input.script} select '{params.settings}' {input.genes} "
        "'{params.faa}' '{params.public_faa}' {params.work}/query.faa {params.work}/selected.tsv; "
        "{params.nice} python -I {input.script} search '{params.settings}' {params.work}/query.faa "
        "'{params.dmnd}' {params.work} {threads} --block-size {params.block_size} "
        "--index-chunks {params.index_chunks} --sensitivity {params.sensitivity}; "
        "{params.nice} python -I {input.script} hits '{params.settings}' {params.work}/selected.tsv "
        "{params.work} {output.hits} {output.proteins}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule plabase_tables:
    """Per-sample and per-bin PGPT and PIFAR tables. Counts are reported as genes per Mb of bacterial
    contig, the contig_function_counts denominator, because sequencing depth differs by an order of
    magnitude across these animals and raw counts would mostly measure that. pgpt_levels_by_sample.tsv is
    written only when the PGPT ontology files are present; otherwise it carries a header and one row
    saying why."""
    input:
        hits=rules.plabase_search.output.hits,
        proteins=rules.plabase_search.output.proteins,
        controls=rules.plabase_controls.output.table,
        summary=PLB["summary"],
        bin_table=PLB["bin_table"],
        samples=PLB["samples"],
        diet=PLB["diet_table"],
        script=PLB_SCRIPT,
    output:
        pgpt_sample=f"{PLBW}/pgpt_by_sample.tsv",
        pgpt_levels=f"{PLBW}/pgpt_levels_by_sample.tsv",
        pifar_sample=f"{PLBW}/pifar_by_sample.tsv",
        pgpt_bin=f"{PLBW}/pgpt_by_bin.tsv",
        pifar_bin=f"{PLBW}/pifar_by_bin.tsv",
        summary=f"{PLBW}/summary.tsv",
    params:
        settings=PLB_SETTINGS,
        public_dir=PLB["public_dir"],
        nice=PLB_NICE,
    log:
        f"{LOGS}/plabase_annotation/tables.log",
    benchmark:
        f"{BENCH}/plabase_annotation/tables.tsv"
    shell:
        "{params.nice} python -I {input.script} tables '{params.settings}' {input.hits} "
        "{input.proteins} {input.controls} {input.summary} {input.bin_table} {input.samples} "
        "{input.diet} {params.public_dir} {output.pgpt_sample} {output.pgpt_levels} "
        "{output.pifar_sample} {output.pgpt_bin} {output.pifar_bin} {output.summary} > {log} 2>&1"


rule plabase_annotation:
    """Target: the PLaBAse hit tables, the per-sample and per-bin PGPT / PIFAR tables and the controls."""
    input:
        rules.plabase_controls.output,
        rules.plabase_tables.output,

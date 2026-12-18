"""Stage 2a: the combined host reference for host read removal.

Each host genome (plus its mitogenome when the assembly lacks one) is
downloaded from NCBI, its sequences renamed <prefix>__<original id>, and
regions matching ResFinder genes or the cell-count marker genes are
hard-masked before all genomes are joined into one bowtie2 index.

The fetch and table scripts use only the Python standard library and PyYAML
(envs/refpy.yaml). They read the expected checksums from
config/databases.yaml directly, so filling a checksum there after the first
download verifies the files on the next run without re-downloading them.
"""

import yaml

DATA = config["paths"]["data_dir"].rstrip("/")
REF = f"{DATA}/reference"
RREF = f"{RESULTS}/reference"
# The CSC route points this to its own copy (runtime config `databases_file`); the default is unchanged.
DATABASES_FILE = config.get("databases_file", "config/databases.yaml")
HREF = config["host_reference"]
HOSTS = HREF["genomes"]

with open(DATABASES_FILE) as _handle:
    DATABASES = yaml.safe_load(_handle)

_unknown = [g for g in HOSTS if g not in DATABASES["host_genomes"]]
if _unknown:
    raise WorkflowError(f"host_reference.genomes not in {DATABASES_FILE}: {_unknown}")
_prefixes = [DATABASES["host_genomes"][g]["prefix"] for g in HOSTS]
if len(set(_prefixes)) != len(_prefixes) or any("__" in p for p in _prefixes):
    raise WorkflowError(f"host prefixes must be unique and contain no '__': {_prefixes}")

HOST_INDEX = f"{REF}/bowtie2/host_combined"
HOST_INDEX_FILES = expand(
    f"{HOST_INDEX}.{{part}}.bt2l",
    part=["1", "2", "3", "4", "rev.1", "rev.2"],
)
HOST_TEST = f"{RREF}/index_test/{HREF['test']['run']}_{HREF['test']['mate']}"


wildcard_constraints:
    genome="|".join(HOSTS),


rule fetch_host_genome:
    """Download one host assembly (and its mitogenome if missing), verify md5 and sha256."""
    output:
        fna=f"{REF}/downloads/{{genome}}/genome.fna.gz",
        mito=f"{REF}/downloads/{{genome}}/mitochondrion.fa",
        record=f"{RREF}/downloads/{{genome}}.tsv",
    params:
        databases=DATABASES_FILE,
        min_free_gb=HREF["min_free_gb"],
    log:
        f"{LOGS}/fetch_host_genome/{{genome}}.log",
    benchmark:
        f"{BENCH}/fetch_host_genome/{{genome}}.tsv"
    resources:
        download_slots=1,
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/fetch_host_genome.py"


rule prepare_host_genome:
    """Rename sequences <prefix>__<id>, add the mitogenome, list sequence lengths."""
    input:
        fna=rules.fetch_host_genome.output.fna,
        mito=rules.fetch_host_genome.output.mito,
    output:
        fasta=temp(f"{REF}/hosts/{{genome}}.prefixed.fa"),
        sequences=f"{RREF}/sequences/{{genome}}.tsv",
    params:
        databases=DATABASES_FILE,
    log:
        f"{LOGS}/prepare_host_genome/{{genome}}.log",
    benchmark:
        f"{BENCH}/prepare_host_genome/{{genome}}.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/prepare_host_genome.py"


rule fetch_resfinder_db:
    """Download the pinned ResFinder commit and join its *.fsa files in name order."""
    output:
        fasta=f"{REF}/contamination/resfinder.fsa",
        record=f"{RREF}/downloads/resfinder.tsv",
    params:
        databases=DATABASES_FILE,
        min_free_gb=HREF["min_free_gb"],
    log:
        f"{LOGS}/fetch_resfinder_db/fetch.log",
    benchmark:
        f"{BENCH}/fetch_resfinder_db/fetch.tsv"
    resources:
        download_slots=1,
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/fetch_resfinder_db.py"


rule fetch_marker_genes:
    """Extract the ARGs-OAP ko30 single-copy marker proteins from the pinned package."""
    output:
        fasta=f"{REF}/contamination/ko30.faa",
        record=f"{RREF}/downloads/cell_count_markers.tsv",
    params:
        databases=DATABASES_FILE,
        min_free_gb=HREF["min_free_gb"],
    log:
        f"{LOGS}/fetch_marker_genes/fetch.log",
    benchmark:
        f"{BENCH}/fetch_marker_genes/fetch.tsv"
    resources:
        download_slots=1,
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/fetch_marker_genes.py"


rule align_resfinder_to_host:
    """Nucleotide alignment of every ResFinder gene to one host genome."""
    input:
        genome=rules.prepare_host_genome.output.fasta,
        genes=rules.fetch_resfinder_db.output.fasta,
    output:
        paf=f"{RREF}/alignments/{{genome}}.resfinder.paf",
    params:
        preset=HREF["minimap2_preset"],
    log:
        f"{LOGS}/align_resfinder_to_host/{{genome}}.log",
    benchmark:
        f"{BENCH}/align_resfinder_to_host/{{genome}}.tsv"
    threads: HREF["align_threads"]
    conda:
        "../../envs/minimap2.yaml"
    shell:
        "minimap2 -c -x {params.preset} -N 50 -t {threads} {input.genome} {input.genes}"
        " > {output.paf} 2> {log}"


rule align_markers_to_host:
    """Spliced protein alignment of every marker protein to one host genome."""
    input:
        genome=rules.prepare_host_genome.output.fasta,
        proteins=rules.fetch_marker_genes.output.fasta,
    output:
        paf=f"{RREF}/alignments/{{genome}}.markers.paf",
    log:
        f"{LOGS}/align_markers_to_host/{{genome}}.log",
    benchmark:
        f"{BENCH}/align_markers_to_host/{{genome}}.tsv"
    threads: HREF["align_threads"]
    conda:
        "../../envs/miniprot.yaml"
    shell:
        "miniprot -t {threads} -I {input.genome} {input.proteins} > {output.paf} 2> {log}"


rule host_mask_regions:
    """Filter the alignments by the config cut-offs and merge them into regions to mask."""
    input:
        resfinder=rules.align_resfinder_to_host.output.paf,
        markers=rules.align_markers_to_host.output.paf,
    output:
        bed=f"{RREF}/masking/{{genome}}.bed",
        regions=f"{RREF}/masking/{{genome}}.tsv",
    params:
        cutoffs=HREF["masking"],
    log:
        f"{LOGS}/host_mask_regions/{{genome}}.log",
    benchmark:
        f"{BENCH}/host_mask_regions/{{genome}}.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/host_mask_regions.py"


rule mask_host_genome:
    """Replace the regions to mask with N."""
    input:
        genome=rules.prepare_host_genome.output.fasta,
        bed=rules.host_mask_regions.output.bed,
    output:
        fasta=temp(f"{REF}/hosts/{{genome}}.masked.fa"),
    log:
        f"{LOGS}/mask_host_genome/{{genome}}.log",
    benchmark:
        f"{BENCH}/mask_host_genome/{{genome}}.tsv"
    conda:
        "../../envs/bedtools.yaml"
    shell:
        "bedtools maskfasta -fi {input.genome} -bed {input.bed} -fo {output.fasta} 2> {log}"


rule combine_host_reference:
    """Join the masked genomes in config order and write the masking tables."""
    input:
        fastas=expand(rules.mask_host_genome.output.fasta, genome=HOSTS),
        regions=expand(rules.host_mask_regions.output.regions, genome=HOSTS),
        sequences=expand(rules.prepare_host_genome.output.sequences, genome=HOSTS),
    output:
        fasta=f"{REF}/host_combined.masked.fa",
        regions=f"{RREF}/masked_regions.tsv",
        summary=f"{RREF}/masked_regions_summary.tsv",
        sequences=f"{RREF}/host_sequences.tsv",
    params:
        genomes=HOSTS,
    log:
        f"{LOGS}/combine_host_reference/combine.log",
    benchmark:
        f"{BENCH}/combine_host_reference/combine.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/combine_host_reference.py"


rule bowtie2_build_host:
    """Build the combined bowtie2 index (large index: the reference exceeds 4 Gbp)."""
    input:
        fasta=rules.combine_host_reference.output.fasta,
    output:
        HOST_INDEX_FILES,
    params:
        prefix=lambda w, output: output[0].removesuffix(".1.bt2l"),
        seed=config["seeds"]["global"],
    log:
        f"{LOGS}/bowtie2_build_host/build.log",
    benchmark:
        f"{BENCH}/bowtie2_build_host/build.tsv"
    threads: HREF["bowtie2_build_threads"]
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "bowtie2-build --large-index --threads {threads} --seed {params.seed}"
        " {input.fasta} {params.prefix} > {log} 2>&1"


rule test_host_index:
    """Map the first N reads of one test FASTQ (single-end) and time it."""
    input:
        index=HOST_INDEX_FILES,
        reads=ancient(fastq(HREF["test"]["run"], HREF["test"]["mate"])),
    output:
        sam=temp(f"{HOST_TEST}.sam"),
        seconds=f"{HOST_TEST}.seconds",
        stats=f"{HOST_TEST}.bowtie2.log",
    params:
        prefix=lambda w, input: input.index[0].removesuffix(".1.bt2l"),
        lines=4 * HREF["test"]["reads"],
        seed=config["seeds"]["global"],
    log:
        f"{LOGS}/test_host_index/test.log",
    benchmark:
        f"{BENCH}/test_host_index/test.tsv"
    threads: HREF["test"]["threads"]
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        """
        (set +o pipefail; gzip -dc {input.reads} | head -n {params.lines}) > {output.sam}.fq
        start=$(date +%s%N)
        bowtie2 -p {threads} --seed {params.seed} -x {params.prefix} -U {output.sam}.fq \
            -S {output.sam} 2> {output.stats}
        end=$(date +%s%N)
        awk -v s="$start" -v e="$end" 'BEGIN {{printf "%.2f\\n", (e - s) / 1e9}}' > {output.seconds}
        rm -f {output.sam}.fq
        cat {output.stats} > {log}
        """


rule summarise_host_index_test:
    """Share of the test reads per genome (primary alignment) and run time."""
    input:
        sam=rules.test_host_index.output.sam,
        seconds=rules.test_host_index.output.seconds,
        index=HOST_INDEX_FILES,
    output:
        summary=f"{HOST_TEST}.per_genome.tsv",
    params:
        genomes=[DATABASES["host_genomes"][g]["prefix"] for g in HOSTS],
        min_mapq=HREF["test"]["min_mapq"],
        reads=HREF["test"]["reads"],
    log:
        f"{LOGS}/summarise_host_index_test/summary.log",
    benchmark:
        f"{BENCH}/summarise_host_index_test/summary.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/summarise_host_index_test.py"


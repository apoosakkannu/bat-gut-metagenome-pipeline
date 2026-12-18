"""Contig-level blank similarity for our 60 animals, target `blank_similar_contigs`.

One row per contig of >= `min_contig_bp` whose Stage 3c Kraken2 domain label is one of `domains`
(`bacteria` or `unclassified`; eukaryotic, archaeal and viral contigs are never scored), for the 60 binned
animals only. The label is kept on every row as `contig_domain`, and every summary is reported for two
contig sets: `A_bacterial` (the scope of ce0e386) and `B_bacterial_plus_unclassified`. The extraction
blanks are read as evidence (their reads and their assemblies) but are never scored, and nothing under
results/public_bats or the public-bat marker runs is opened at all.

Three independent rules per contig, each reported on its own (definitions and thresholds in
workflow/scripts/blank_similar_contigs.py and docs/blank_similar_contigs/README.md):

  rule_reads     Blank2 / Blank3 host-free reads align to the contig at >= 99 % identity over >= 90 % of
                 the read, the rule of `blank_read_origin` (16e60db), with the reads counted per blank.
  rule_assembly  the contig aligns to a contig of the Blank2 assembly, the Blank3 assembly or the pooled
                 blank co-assembly (all at MEGAHIT --min-contig-len 500) at >= 99 % identity over >= 50 %
                 of the shorter of the two contigs.
  rule_kmers     >= 50 % of the contig's canonical 31-mers occur in the blank reads.

Every flagged contig is graded `strong` (at least `strong_min_rules` rules fired, or the contig attracts at
least `strong_min_blank_reads` blank reads) or `weak`; unflagged contigs grade `none`.

No existing result is changed: everything is written under results/blank_similar_contigs. The pooled blank
co-assembly is the only new computation on reads and it goes into this rule's own work folder.

Four cores at the lowest CPU and I/O priority throughout, as the machine also runs other sessions' work.

Run:

  snakemake blank_similar_contigs --nolock --cores 4 --allowed-rules blank_similar_contigs \
    blank_similar_contigs_inventory blank_similar_contigs_fasta blank_similar_contigs_pooled_assembly \
    blank_similar_contigs_blank_refs blank_similar_contigs_map_reads blank_similar_contigs_map_contigs \
    blank_similar_contigs_kmer_index blank_similar_contigs_kmers blank_similar_contigs_annotations \
    blank_similar_contigs_tables
"""

BSC = config["blank_similar_contigs"]
BSCW = f"{RESULTS}/blank_similar_contigs"
BSC_WORK = f"{BSCW}/work"
BSC_NICE = f"nice -n {BSC['nice']} ionice -c 3"
BSC_SCRIPT = f"{workflow.basedir}/scripts/blank_similar_contigs.py"
BSC_README = f"{workflow.basedir}/../docs/blank_similar_contigs/README.md"

# The 60 binned animals (the control blanks are not in `binning.batches`), and the two blanks.
BSC_RUNS = [r for r in BIN_RUNS if r not in {s["run_accession"] for s in SAMPLES if s["group"] == "control"}]
BSC_BLANKS = [r["run_accession"] for r in SAMPLES if r["group"] == "control"]
if len(BSC_RUNS) != BSC["expected_animals"]:
    raise ValueError(f"blank_similar_contigs: {len(BSC_RUNS)} animals, expected {BSC['expected_animals']}")
if len(BSC_BLANKS) != 2:
    raise ValueError(f"blank_similar_contigs: {len(BSC_BLANKS)} blanks, expected 2")

# run accession -> the name used in the manuscript, read off the sample sheet alias (`Blank2_shotgun`).
BSC_BLANK_NAMES = {r["run_accession"]: r["sample_id"].split("_")[0]
                   for r in SAMPLES if r["group"] == "control"}


def bsc_blank_reads(run):
    d = rp_local_dir(run)
    if d is None:
        raise ValueError(f"blank_similar_contigs: no local host-free reads for blank {run}")
    return [f"{d}/{run}_hostfree_{m}.fastq.gz" for m in (1, 2)]


BSC_SETTINGS = json.dumps(
    {
        "runs": BSC_RUNS,
        "blank_runs": BSC_BLANKS,
        "blank_names": BSC_BLANK_NAMES,
        "samples": SAMPLE_SHEET,
        "labels": f"{CD}/contig_domain_labels.tsv.gz",
        "domains": BSC["domains"],
        "expected_domain_contigs": BSC["expected_domain_contigs"],
        "assembly_dir": BSC["assembly_dir"].rstrip("/"),
        "binning_dir": BSC["binning_dir"].rstrip("/"),
        "analysis_bins": BSC["analysis_bins"],
        "pooled_contigs": f"{BSC_WORK}/pooled/pooled.contigs.fa",
        "work_dir": BSC_WORK,
        "scripts_dir": f"{workflow.basedir}/scripts",
        "min_contig_bp": BSC["min_contig_bp"],
        "blank_min_contig_bp": BSC["blank_min_contig_bp"],
        "read_min_identity": BSC["read_min_identity"],
        "read_min_query_cover": BSC["read_min_query_cover"],
        "asm_min_identity": BSC["asm_min_identity"],
        "asm_min_cover": BSC["asm_min_cover"],
        "kmer": BSC["kmer"],
        "kmer_min_share": BSC["kmer_min_share"],
        "kmer_batch_bp": BSC["kmer_batch_bp"],
        "strong_min_rules": BSC["strong_min_rules"],
        "strong_min_blank_reads": BSC["strong_min_blank_reads"],
        "acquired_genes": BSC["acquired_genes"],
        "virulence_dir": BSC["virulence_dir"].rstrip("/"),
        "virulence_clusters": BSC["virulence_clusters"],
        "virulence_members": BSC["virulence_members"],
        "vfdb_min_identity": BSC["vfdb_min_identity"],
        "vfdb_min_coverage": BSC["vfdb_min_coverage"],
        "min_other_databases": BSC["min_other_databases"],
        "plant_marker_tables": BSC["plant_marker_tables"],
    },
    separators=(",", ":"),
)


rule blank_similar_contigs_inventory:
    """Every scored contig with its length, depth, bin and Kraken2 genus."""
    input:
        samples=SAMPLE_SHEET,
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        analysis_bins=BSC["analysis_bins"],
        script=BSC_SCRIPT,
    output:
        contigs=f"{BSC_WORK}/contigs.tsv.gz",
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
    log:
        f"{LOGS}/blank_similar_contigs/inventory.log",
    shell:
        "{params.nice} python -I {input.script} inventory '{params.settings}' {output.contigs} > {log} 2>&1"


rule blank_similar_contigs_fasta:
    """One animal's scored contigs as a FASTA."""
    input:
        contigs=rules.blank_similar_contigs_inventory.output.contigs,
        script=BSC_SCRIPT,
    output:
        fa=temp(f"{BSC_WORK}/fa/{{run}}.fa"),
    wildcard_constraints:
        run="|".join(BSC_RUNS),
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
    log:
        f"{LOGS}/blank_similar_contigs/{{run}}.fasta.log",
    shell:
        "{params.nice} python -I {input.script} fasta '{params.settings}' {wildcards.run} "
        "{input.contigs} {output.fa} > {log} 2>&1"


rule blank_similar_contigs_pooled_assembly:
    """Co-assembly of the pooled host-free reads of both blanks, MEGAHIT --min-contig-len 500."""
    input:
        reads=[f for run in BSC_BLANKS for f in bsc_blank_reads(run)],
    output:
        contigs=f"{BSC_WORK}/pooled/pooled.contigs.fa",
    params:
        nice=BSC_NICE,
        out_dir=f"{BSC_WORK}/pooled/asm",
        r1=",".join(bsc_blank_reads(r)[0] for r in BSC_BLANKS),
        r2=",".join(bsc_blank_reads(r)[1] for r in BSC_BLANKS),
        min_len=BSC["blank_min_contig_bp"],
    log:
        f"{LOGS}/blank_similar_contigs/pooled_assembly.log",
    benchmark:
        f"{BENCH}/blank_similar_contigs/pooled_assembly.tsv"
    threads: BSC["threads"]
    resources:
        mem_mb=BSC["assembly_mem_mb"],
    conda:
        "../../envs/megahit.yaml"
    shell:
        "(set -euo pipefail; rm -rf {params.out_dir}; mkdir -p $(dirname {params.out_dir}); "
        "{params.nice} megahit -1 {params.r1} -2 {params.r2} -o {params.out_dir} "
        "--min-contig-len {params.min_len} -t {threads} --memory {resources.mem_mb}000000; "
        "cp {params.out_dir}/final.contigs.fa {output.contigs}) > {log} 2>&1"


rule blank_similar_contigs_blank_refs:
    """Blank2, Blank3 and the pooled co-assembly as one reference FASTA."""
    input:
        blanks=[f"{BSC['assembly_dir'].rstrip('/')}/{r}/megahit/asm/{r}.contigs.fa" for r in BSC_BLANKS],
        pooled=rules.blank_similar_contigs_pooled_assembly.output.contigs,
        script=BSC_SCRIPT,
    output:
        fa=f"{BSC_WORK}/blank_contigs.fa",
        table=f"{BSCW}/blank_reference_contigs.tsv",
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
    log:
        f"{LOGS}/blank_similar_contigs/blank_refs.log",
    shell:
        "{params.nice} python -I {input.script} blank_refs '{params.settings}' {output.fa} "
        "{output.table} > {log} 2>&1"


rule blank_similar_contigs_map_reads:
    """rule_reads: both blanks' host-free reads against one animal's scored contigs (minimap2 sr)."""
    input:
        reads=f"{RESULTS}/blank_read_origin/blank_reads.fa.gz",
        fa=rules.blank_similar_contigs_fasta.output.fa,
        script=BSC_SCRIPT,
    output:
        hits=f"{BSC_WORK}/reads/{{run}}.tsv.gz",
    wildcard_constraints:
        run="|".join(BSC_RUNS),
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
    log:
        f"{LOGS}/blank_similar_contigs/{{run}}.map_reads.log",
    benchmark:
        f"{BENCH}/blank_similar_contigs/{{run}}.map_reads.tsv"
    threads: BSC["threads"]
    conda:
        "../../envs/minimap2.yaml"
    shell:
        "(set -euo pipefail; {params.nice} minimap2 -x sr -c -t {threads} {input.fa} {input.reads} "
        "| {params.nice} python -I {input.script} reads '{params.settings}' {output.hits}) > {log} 2>&1"


rule blank_similar_contigs_map_contigs:
    """rule_assembly: one animal's scored contigs against the three blank assemblies (minimap2 asm5)."""
    input:
        blank=rules.blank_similar_contigs_blank_refs.output.fa,
        fa=rules.blank_similar_contigs_fasta.output.fa,
        script=BSC_SCRIPT,
    output:
        hits=f"{BSC_WORK}/asm/{{run}}.tsv.gz",
    wildcard_constraints:
        run="|".join(BSC_RUNS),
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
    log:
        f"{LOGS}/blank_similar_contigs/{{run}}.map_contigs.log",
    benchmark:
        f"{BENCH}/blank_similar_contigs/{{run}}.map_contigs.tsv"
    threads: BSC["threads"]
    conda:
        "../../envs/minimap2.yaml"
    shell:
        "(set -euo pipefail; {params.nice} minimap2 -x asm5 -c -N 50 -p 0.1 -t {threads} "
        "{input.blank} {input.fa} "
        "| {params.nice} python -I {input.script} asm '{params.settings}' {output.hits}) > {log} 2>&1"


rule blank_similar_contigs_kmer_index:
    """rule_kmers: every canonical 31-mer of both blanks' host-free reads, sorted and unique."""
    input:
        reads=f"{RESULTS}/blank_read_origin/blank_reads.fa.gz",
        script=BSC_SCRIPT,
    output:
        index=f"{BSC_WORK}/blank_kmers.npy",
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
    log:
        f"{LOGS}/blank_similar_contigs/kmer_index.log",
    benchmark:
        f"{BENCH}/blank_similar_contigs/kmer_index.tsv"
    resources:
        mem_mb=BSC["kmer_mem_mb"],
    conda:
        "../../envs/pysam.yaml"
    shell:
        "{params.nice} python -I {input.script} kmer_index '{params.settings}' {input.reads} "
        "{output.index} > {log} 2>&1"


rule blank_similar_contigs_kmers:
    """Share of one animal's contig 31-mers that occur in the blank reads."""
    input:
        index=rules.blank_similar_contigs_kmer_index.output.index,
        fa=rules.blank_similar_contigs_fasta.output.fa,
        script=BSC_SCRIPT,
    output:
        hits=f"{BSC_WORK}/kmers/{{run}}.tsv.gz",
    wildcard_constraints:
        run="|".join(BSC_RUNS),
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
    log:
        f"{LOGS}/blank_similar_contigs/{{run}}.kmers.log",
    benchmark:
        f"{BENCH}/blank_similar_contigs/{{run}}.kmers.tsv"
    resources:
        mem_mb=BSC["kmer_mem_mb"],
    conda:
        "../../envs/pysam.yaml"
    shell:
        "{params.nice} python -I {input.script} kmers '{params.settings}' {input.index} {input.fa} "
        "{output.hits} > {log} 2>&1"


rule blank_similar_contigs_annotations:
    """Acquired resistance gene, virulence family and plant marker hits, per contig."""
    input:
        contigs=rules.blank_similar_contigs_inventory.output.contigs,
        acquired=BSC["acquired_genes"],
        clusters=BSC["virulence_clusters"],
        members=BSC["virulence_members"],
        plant=BSC["plant_marker_tables"],
        script=BSC_SCRIPT,
        helper=f"{workflow.basedir}/scripts/virulence_source_species.py",
    output:
        table=f"{BSC_WORK}/annotations.tsv.gz",
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
    log:
        f"{LOGS}/blank_similar_contigs/annotations.log",
    benchmark:
        f"{BENCH}/blank_similar_contigs/annotations.tsv"
    shell:
        "{params.nice} python -I {input.script} annotations '{params.settings}' {input.contigs} "
        "{output.table} > {log} 2>&1"


rule blank_similar_contigs_tables:
    """The contig table, the per-animal, per-rule and per-grade totals, and the annotated contigs."""
    input:
        contigs=rules.blank_similar_contigs_inventory.output.contigs,
        annotations=rules.blank_similar_contigs_annotations.output.table,
        reads=expand(rules.blank_similar_contigs_map_reads.output.hits, run=BSC_RUNS),
        asm=expand(rules.blank_similar_contigs_map_contigs.output.hits, run=BSC_RUNS),
        kmers=expand(rules.blank_similar_contigs_kmers.output.hits, run=BSC_RUNS),
        script=BSC_SCRIPT,
        readme=BSC_README,
    output:
        table=f"{BSCW}/contig_table.tsv.gz",
        animal=f"{BSCW}/by_animal.tsv",
        rules_table=f"{BSCW}/by_rule.tsv",
        combinations=f"{BSCW}/by_rule_combination.tsv",
        grades=f"{BSCW}/by_grade.tsv",
        acquired=f"{BSCW}/flagged_acquired_contigs.tsv",
        annotated=f"{BSCW}/flagged_annotated_contigs.tsv",
        readme=f"{BSCW}/README.md",
    params:
        settings=BSC_SETTINGS,
        nice=BSC_NICE,
        out_dir=BSCW,
    log:
        f"{LOGS}/blank_similar_contigs/tables.log",
    shell:
        "(set -e; {params.nice} python -I {input.script} tables '{params.settings}' {input.contigs} "
        "{input.annotations} {params.out_dir}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule blank_similar_contigs:
    """Target: the contig table and its summaries."""
    input:
        rules.blank_similar_contigs_tables.output,

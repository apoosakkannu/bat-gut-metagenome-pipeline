"""Read-supported acquired genes by the taxonomy of their supporting reads.

The read-supported layer (results/read_supported_acquired/) says how many reads carry a curated headline acquired
gene unit in a sample; it does not say what those reads are. This rule pulls the reads themselves out of KMA and
classifies them: KMA is run again on the Stage 2b host-free reads of every run that holds a read-supported call,
with the Stage 3b options and the fragment file kept (`-nf` dropped, nothing else changed, so the `.res` of the run
is the committed Stage 3b one), the fragments whose template belongs to a call are written out, and Kraken2 labels
them against the Stage 3a Standard-16 index at the Stage 3d main confidence. The tables give, per call, the number
of supporting reads and how many are bacterial, eukaryotic, archaeal, viral, classified only above those four
domains, or unclassified. README: docs/read_supported_taxonomy/README.md, copied beside the tables.
Target: `read_supported_taxonomy`.
"""

RST = f"{RESULTS}/read_supported_taxonomy"
RSTW = f"{RST}/runs"
RST_README = f"{workflow.basedir}/../docs/read_supported_taxonomy/README.md"
RST_KMA = {d: RR_KMA[d] for d in ("resfinder", "megares3", "megares4")}
# The Stage 3b KMA options with the fragment file kept; the alignment itself is unchanged.
RST_KMA_OPTS = " ".join(o for o in RR["kma_options"].split() if o != "-nf")


checkpoint read_supported_taxonomy_templates:
    """Templates behind every read-supported call and the runs that hold one (read_supported_taxonomy_templates.py)."""
    input:
        genes=rules.read_supported_acquired_tables.output.genes,
        curation="config/megares_curation.tsv",
        reads=[f"{RESULTS}/stage3b_reads{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        samples=[f"{RESULTS}/stage3b_reads{s}/samples.tsv" for s in MC_SETS.values()],
        script=f"{workflow.basedir}/scripts/read_supported_taxonomy_templates.py",
        helper=f"{workflow.basedir}/scripts/resistome_curation_common.py",
    output:
        templates=f"{RST}/templates.tsv",
        runs=f"{RST}/runs.txt",
    params:
        settings=RSA_SETTINGS,
    log:
        f"{LOGS}/read_supported_taxonomy/templates.log",
    benchmark:
        f"{BENCH}/read_supported_taxonomy/templates.tsv"
    shell:
        "python -I {input.script} {RESULTS} {input.curation} '{params.settings}' {input.genes} "
        "{output.templates} {output.runs} > {log} 2>&1"


rule read_supported_taxonomy_kma:
    """Stage 3b KMA of one run against one database, keeping the fragment file (read names per template)."""
    input:
        reads=rp_reads,
        checked=rules.reads_profile_inputs.output[0],
    output:
        frag=f"{RSTW}/{{run}}/kma_{{kdb}}/{{run}}.kma_{{kdb}}.frag.gz",
        res=f"{RSTW}/{{run}}/kma_{{kdb}}/{{run}}.kma_{{kdb}}.res",
    wildcard_constraints:
        kdb="|".join(RST_KMA),
    params:
        dir=lambda wc: f"{RSTW}/{wc.run}/kma_{wc.kdb}",
        reads=abs_reads,
        db=lambda wc: f"{RR_DB}/{RST_KMA[wc.kdb]}",
        opts=RST_KMA_OPTS,
    log:
        f"{LOGS}/read_supported_taxonomy/{{run}}.kma_{{kdb}}.log",
    benchmark:
        f"{BENCH}/read_supported_taxonomy/{{run}}.kma_{{kdb}}.tsv"
    threads: 2
    conda:
        "../../envs/kma.yaml"
    shell:
        "(set -e; mkdir -p {params.dir}; cd {params.dir}; "
        "kma -ipe {params.reads[0]} {params.reads[1]} -t_db {params.db} -o {wildcards.run}.kma_{wildcards.kdb} "
        "{params.opts} -t {threads}) > {log} 2>&1"


rule read_supported_taxonomy_reads:
    """Supporting reads of one run's calls, as a table and as FASTA (read_supported_taxonomy_reads.py)."""
    input:
        templates=rules.read_supported_taxonomy_templates.output.templates,
        frags=expand(f"{RSTW}/{{{{run}}}}/kma_{{kdb}}/{{{{run}}}}.kma_{{kdb}}.frag.gz", kdb=list(RST_KMA)),
        script=f"{workflow.basedir}/scripts/read_supported_taxonomy_reads.py",
    output:
        reads=f"{RSTW}/{{run}}/reads.tsv",
        fasta=f"{RSTW}/{{run}}/reads.fasta",
    params:
        frags=lambda wc, input: " ".join(f"{k}={p}" for k, p in zip(list(RST_KMA), input.frags)),
    log:
        f"{LOGS}/read_supported_taxonomy/{{run}}.reads.log",
    benchmark:
        f"{BENCH}/read_supported_taxonomy/{{run}}.reads.tsv"
    shell:
        "python -I {input.script} {input.templates} {wildcards.run} {output.reads} {output.fasta} "
        "{params.frags} > {log} 2>&1"


rule read_supported_taxonomy_kraken2:
    """Kraken2 label of every supporting read of one run (Stage 3a index, Stage 3d main confidence)."""
    input:
        rules.read_supported_taxonomy_reads.output.fasta,
    output:
        out=f"{RSTW}/{{run}}/kraken2.out",
        report=f"{RSTW}/{{run}}/kraken2.report",
    params:
        db=RP["kraken2_db"],
        confidence=RP_CONF["main"],
        mmap="--memory-mapping" if RP["memory_mapping"] else "",
    log:
        f"{LOGS}/read_supported_taxonomy/{{run}}.kraken2.log",
    benchmark:
        f"{BENCH}/read_supported_taxonomy/{{run}}.kraken2.tsv"
    threads: RP["threads"]
    resources:
        mem_mb=RP["kraken2_mem_mb"],
    conda:
        "../../envs/kraken2.yaml"
    shell:
        "kraken2 --db {params.db} --threads {threads} --confidence {params.confidence} {params.mmap} "
        "--report {output.report} --output {output.out} {input} 2> {log}"


rule read_supported_taxonomy_domains:
    """Domain of every taxon of the Kraken2 index (read_supported_taxonomy_domains.py)."""
    input:
        script=f"{workflow.basedir}/scripts/read_supported_taxonomy_domains.py",
    output:
        inspect=f"{RST}/kraken2_inspect.tsv.gz",
        domains=f"{RST}/domains.tsv",
    params:
        db=RP["kraken2_db"],
        inspect=f"{RST}/kraken2_inspect.tsv",
    log:
        f"{LOGS}/read_supported_taxonomy/domains.log",
    benchmark:
        f"{BENCH}/read_supported_taxonomy/domains.tsv"
    threads: RP["threads"]
    conda:
        "../../envs/kraken2.yaml"
    shell:
        "(set -e; kraken2-inspect --db {params.db} --threads {threads} > {params.inspect}; "
        "python -I {input.script} {params.inspect} {output.domains}; gzip -f {params.inspect}) > {log} 2>&1"


def rst_runs(wc):
    with checkpoints.read_supported_taxonomy_templates.get().output.runs.open() as h:
        return [line.strip() for line in h if line.strip()]


def rst_run_files(wc):
    runs = rst_runs(wc)
    return ([f"{RSTW}/{r}/reads.tsv" for r in runs] + [f"{RSTW}/{r}/kraken2.out" for r in runs])


rule read_supported_taxonomy_tables:
    """Per call, host group and host group totals of the supporting reads by domain (read_supported_taxonomy_tables.py)."""
    input:
        per_run=rst_run_files,
        layer=rules.read_supported_acquired_tables.output.genes,
        runs=rules.read_supported_taxonomy_templates.output.runs,
        domains=rules.read_supported_taxonomy_domains.output.domains,
        script=f"{workflow.basedir}/scripts/read_supported_taxonomy_tables.py",
        readme=RST_README,
    output:
        genes=f"{RST}/genes.tsv",
        groups=f"{RST}/by_host_group.tsv",
        summary=f"{RST}/summary.tsv",
        readme=f"{RST}/README.md",
    log:
        f"{LOGS}/read_supported_taxonomy/tables.log",
    benchmark:
        f"{BENCH}/read_supported_taxonomy/tables.tsv"
    shell:
        "(set -e; python -I {input.script} {input.layer} {input.domains} {RSTW} {input.runs} {RST}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule read_supported_taxonomy:
    input:
        rules.read_supported_taxonomy_tables.output,

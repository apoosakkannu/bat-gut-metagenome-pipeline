"""Stage 3c: assembly route on the Stage 2b host-free reads.

Per run, one step directory each under {ASW}/runs/<run>/ (the layout of the original Stage 3c driver, which the
tables and Stage 3m read): MEGAHIT 1.2.9 (megahit; contigs >= 500 bp + seqkit stats), reads mapped back with
bowtie2 and sorted with samtools (map), pyrodigal meta genes (genes), BLASTN against eight nucleotide resistance
databases (blastn_<db>), DIAMOND blastp of the proteins against SARG and BacMet (diamond_sarg, diamond_bacmet),
AMRFinderPlus (amrfinder), RGI (rgi), Kraken2 per contig (kraken2) and geNomad (genomad); `status` = done.
Tables per `assembly.table_sets` entry, after the Stage 3b tables of the same set. Target: `assembly`.
A run with no contig >= 500 bp would stop at the first step after MEGAHIT (none of the project's runs has none).
"""

AS = config["assembly"]
ASW = f"{RESULTS}/stage3c_assembly"
ASW_ABS = os.path.abspath(ASW)
AS_BLAST = AS["blast_databases"]
AS_SETS = {  # controls first, as in the earlier assembly tables
    name: RP_CONTROLS + [r["run_accession"] for r in SAMPLES if r["batch"] in batches]
    for name, batches in AS["table_sets"].items()
}
AS_STEPS = (
    ["megahit", "map", "genes"]
    + [f"blastn_{d}" for d in AS_BLAST]
    + ["diamond_sarg", "diamond_bacmet", "amrfinder", "rgi", "kraken2", "genomad"]
)


def as_dir(run, step=None):
    return f"{ASW_ABS}/runs/{run}" + (f"/{step}" if step else "")


def as_db(path):
    return path if path.startswith("/") else f"{RR_DB}/{path}"


def as_contigs(run):
    return f"{ASW}/runs/{run}/megahit/asm/{run}.contigs.fa"


def as_faa(run):
    return f"{ASW}/runs/{run}/genes/{run}.faa"


rule assembly_megahit:
    input:
        reads=rp_reads,
        checked=rules.reads_profile_inputs.output[0],
    output:
        done=f"{ASW}/runs/{{run}}/megahit/.done",
        contigs=f"{ASW}/runs/{{run}}/megahit/asm/{{run}}.contigs.fa",
    params:
        dir=lambda wc: as_dir(wc.run, "megahit"),
        reads=abs_reads,
        tmp=f"{ASW_ABS}/tmp",
        mem=AS["megahit_memory"],
        min_len=AS["min_contig_length"],
    log:
        f"{LOGS}/assembly/{{run}}.megahit.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.megahit.tsv"
    threads: AS["threads"]
    resources:
        mem_mb=AS["megahit_mem_mb"],
    conda:
        "../../envs/megahit.yaml"
    shell:
        "mkdir -p {params.tmp}; bash {TIMED_STEP} {params.dir} {wildcards.run} megahit {threads} rss "
        "'megahit -1 {params.reads[0]} -2 {params.reads[1]} -t $T -m {params.mem} --min-contig-len {params.min_len} "
        "-o asm --out-prefix {wildcards.run} --tmp-dir {params.tmp}' > {log} 2>&1"


rule assembly_contig_stats:
    input:
        contigs=rules.assembly_megahit.output.contigs,
        seqkit=ancient(f"{RESULTS}/conda_envs/seqkit.path"),
    output:
        f"{ASW}/runs/{{run}}/megahit/contig_stats.tsv",
    shell:
        "$(cat {input.seqkit})/bin/seqkit stats -a -T {input.contigs} | "
        "sed 's|^{input.contigs}|asm/{wildcards.run}.contigs.fa|' > {output}"


rule assembly_map:
    """Host-free reads back onto the contigs: per-contig coverage and the sorted BAM for gene-region depth."""
    input:
        reads=rp_reads,
        contigs=rules.assembly_megahit.output.contigs,
        samtools=ancient(f"{RESULTS}/conda_envs/samtools.path"),
    output:
        done=f"{ASW}/runs/{{run}}/map/.done",
        bam=f"{ASW}/runs/{{run}}/map/{{run}}.bam",
        coverage=f"{ASW}/runs/{{run}}/map/coverage.tsv.gz",
    params:
        dir=lambda wc: as_dir(wc.run, "map"),
        reads=abs_reads,
        contigs=lambda wc: os.path.abspath(as_contigs(wc.run)),
        tmp=f"{ASW_ABS}/tmp",
    log:
        f"{LOGS}/assembly/{{run}}.map.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.map.tsv"
    threads: AS["threads"]
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "mkdir -p {params.tmp}; S=$(cat {input.samtools})/bin/samtools; bash {TIMED_STEP} {params.dir} {wildcards.run} map {threads} rss "
        "\"bowtie2-build --threads \\$T {params.contigs} idx > build.log && bowtie2 -p \\$T -x idx -1 {params.reads[0]} "
        "-2 {params.reads[1]} --no-unal 2> bowtie2.log | $S sort -@ 8 -m 1G -T {params.tmp}/{wildcards.run}.sort "
        "-o {wildcards.run}.bam - && $S index {wildcards.run}.bam && $S coverage {wildcards.run}.bam > coverage.tsv && "
        "$S flagstat -@ 8 {wildcards.run}.bam > flagstat.txt && rm -f idx*.bt2 && gzip -f coverage.tsv\" > {log} 2>&1"


rule assembly_genes:
    input:
        rules.assembly_megahit.output.contigs,
    output:
        done=f"{ASW}/runs/{{run}}/genes/.done",
        faa=f"{ASW}/runs/{{run}}/genes/{{run}}.faa",
        gff=f"{ASW}/runs/{{run}}/genes/{{run}}.gff",
    params:
        dir=lambda wc: as_dir(wc.run, "genes"),
        contigs=lambda wc: os.path.abspath(as_contigs(wc.run)),
        script=f"{workflow.basedir}/scripts/assembly_call_genes.py",
    log:
        f"{LOGS}/assembly/{{run}}.genes.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.genes.tsv"
    threads: AS["threads"]
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} genes {threads} rss "
        "'python -I {params.script} {params.contigs} {wildcards.run} $T' > {log} 2>&1"


rule assembly_blastn:
    input:
        rules.assembly_megahit.output.contigs,
    output:
        done=f"{ASW}/runs/{{run}}/blastn_{{bdb}}/.done",
        hits=f"{ASW}/runs/{{run}}/blastn_{{bdb}}/hits.tsv.gz",
    wildcard_constraints:
        bdb="|".join(AS_BLAST),
    params:
        dir=lambda wc: as_dir(wc.run, f"blastn_{wc.bdb}"),
        contigs=lambda wc: os.path.abspath(as_contigs(wc.run)),
        db=lambda wc: as_db(AS_BLAST[wc.bdb]),
    log:
        f"{LOGS}/assembly/{{run}}.blastn_{{bdb}}.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.blastn_{{bdb}}.tsv"
    threads: AS["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} blastn_{wildcards.bdb} {threads} rss "
        "\"blastn -query {params.contigs} -db {params.db} -outfmt '6 qseqid sseqid pident length qlen slen qstart qend "
        "sstart send evalue bitscore stitle' -perc_identity 80 -evalue 1e-10 -max_target_seqs 50 -num_threads \\$T "
        "-mt_mode 1 -out hits.tsv && gzip -f hits.tsv\" > {log} 2>&1"


rule assembly_diamond:
    input:
        rules.assembly_genes.output.faa,
    output:
        done=f"{ASW}/runs/{{run}}/diamond_{{pdb}}/.done",
        hits=f"{ASW}/runs/{{run}}/diamond_{{pdb}}/hits.tsv.gz",
    wildcard_constraints:
        pdb="sarg|bacmet",
    params:
        dir=lambda wc: as_dir(wc.run, f"diamond_{wc.pdb}"),
        faa=lambda wc: os.path.abspath(as_faa(wc.run)),
        db=lambda wc: as_db(AS["diamond_databases"][wc.pdb]),
    log:
        f"{LOGS}/assembly/{{run}}.diamond_{{pdb}}.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.diamond_{{pdb}}.tsv"
    threads: AS["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} diamond_{wildcards.pdb} {threads} rss "
        "'diamond blastp -q {params.faa} -d {params.db} -o hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen "
        "qstart qend sstart send evalue bitscore --id 50 --evalue 1e-5 --max-target-seqs 1 --max-hsps 1 --threads $T "
        "--tmpdir $PWD -b 4 && gzip -f hits.tsv' > {log} 2>&1"


rule assembly_amrfinder:
    input:
        contigs=rules.assembly_megahit.output.contigs,
        faa=rules.assembly_genes.output.faa,
        gff=rules.assembly_genes.output.gff,
    output:
        done=f"{ASW}/runs/{{run}}/amrfinder/.done",
        tsv=f"{ASW}/runs/{{run}}/amrfinder/amrfinder.tsv",
    params:
        dir=lambda wc: as_dir(wc.run, "amrfinder"),
        contigs=lambda wc: os.path.abspath(as_contigs(wc.run)),
        prefix=lambda wc: as_dir(wc.run, f"genes/{wc.run}"),
        db=as_db(AS["amrfinderplus_db"]),
    log:
        f"{LOGS}/assembly/{{run}}.amrfinder.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.amrfinder.tsv"
    threads: 8
    conda:
        "../../envs/amrfinderplus.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} amrfinder {threads} rss "
        "'amrfinder -n {params.contigs} -p {params.prefix}.faa -g {params.prefix}.gff --annotation_format standard "
        "--plus -d {params.db} --threads 8 -o amrfinder.tsv --nucleotide_output amrfinder_hits.fna' > {log} 2>&1"


rule assembly_rgi:
    input:
        rules.assembly_genes.output.faa,
    output:
        done=f"{ASW}/runs/{{run}}/rgi/.done",
        txt=f"{ASW}/runs/{{run}}/rgi/rgi.txt",
    params:
        dir=lambda wc: as_dir(wc.run, "rgi"),
        faa=lambda wc: os.path.abspath(as_faa(wc.run)),
        db=as_db(AS["rgi_local_db"]),
    log:
        f"{LOGS}/assembly/{{run}}.rgi.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.rgi.tsv"
    threads: AS["threads"]
    conda:
        "../../envs/rgi.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} rgi {threads} rss "
        "'cd {params.db} && rgi main -i {params.faa} -o {params.dir}/rgi -t protein -a DIAMOND --local -n $T --clean "
        "--include_loose' > {log} 2>&1"


rule assembly_kraken2:
    input:
        rules.assembly_megahit.output.contigs,
    output:
        done=f"{ASW}/runs/{{run}}/kraken2/.done",
        report=f"{ASW}/runs/{{run}}/kraken2/report.txt",
    params:
        dir=lambda wc: as_dir(wc.run, "kraken2"),
        contigs=lambda wc: os.path.abspath(as_contigs(wc.run)),
        db=RP["kraken2_db"],
    log:
        f"{LOGS}/assembly/{{run}}.kraken2.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.kraken2.tsv"
    threads: AS["threads"]
    resources:
        mem_mb=RP["kraken2_mem_mb"],
    conda:
        "../../envs/kraken2.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} kraken2 {threads} rss "
        "'kraken2 --db {params.db} --threads $T --memory-mapping --use-names --report report.txt --output contigs.tsv "
        "{params.contigs} && gzip -f contigs.tsv' > {log} 2>&1"


rule assembly_genomad:
    input:
        rules.assembly_megahit.output.contigs,
    output:
        done=f"{ASW}/runs/{{run}}/genomad/.done",
    params:
        dir=lambda wc: as_dir(wc.run, "genomad"),
        contigs=lambda wc: os.path.abspath(as_contigs(wc.run)),
        db=as_db(AS["genomad_db"]),
    log:
        f"{LOGS}/assembly/{{run}}.genomad.log",
    benchmark:
        f"{BENCH}/assembly/{{run}}.genomad.tsv"
    threads: AS["threads"]
    conda:
        "../../envs/genomad.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} genomad {threads} rss "
        "'genomad end-to-end --cleanup --disable-find-proviruses --splits 8 --threads $T {params.contigs} gn {params.db} "
        "&& rm -rf gn/*_annotate/*_proteins.faa' > {log} 2>&1"


rule assembly_run_done:
    input:
        lambda wc: [f"{ASW}/runs/{wc.run}/{s}/.done" for s in AS_STEPS],
        lambda wc: f"{ASW}/runs/{wc.run}/megahit/contig_stats.tsv",
    output:
        f"{ASW}/runs/{{run}}/status",
    shell:
        "echo done > {output}"


rule assembly_tables:
    """Per table set: assembly stats, hits, threshold grid, RGI layers, flagged AMRFinderPlus calls, gene summary and
    the reads (Stage 3b, same set + the mallard blanks) vs assembly comparison. Grids and RGI layers gzipped (-n)."""
    input:
        runs=lambda wc: [f"{ASW}/runs/{r}/status" for r in AS_SETS[wc.set]],
        cells=lambda wc: [rp_cells(r) for r in AS_SETS[wc.set]],
        reads_grids=lambda wc: [f"{RESULTS}/stage3b_reads/grid_card_internal.tsv.gz",
                                f"{RESULTS}/stage3b_reads_{wc.set}/grid_card_internal.tsv.gz"],
        reads_samples=f"{RESULTS}/stage3b_reads/samples.tsv",
        samtools=ancient(f"{RESULTS}/conda_envs/samtools.path"),
        script=f"{workflow.basedir}/scripts/assembly_tables.py",
        s3b_script=f"{workflow.basedir}/scripts/reads_resistance_tables.py",
    output:
        **{
            n.replace(".", "_"): f"{RESULTS}/stage3c_assembly_{{set}}/{n}"
            for n in [
                "assembly_stats.tsv", "hits.tsv", "hits_card_internal.tsv", "grid.tsv.gz",
                "grid_card_internal.tsv.gz", "rgi_loose_card_internal.tsv.gz", "rgi_broad_card_internal.tsv.gz",
                "amrfinder_flagged.tsv", "gene_summary.tsv", "gene_summary_card_internal.tsv",
                "reads_vs_assembly.tsv", "reads_vs_assembly_card_internal.tsv", "reads_vs_assembly_grid.tsv",
                "reads_vs_assembly_grid_card_internal.tsv",
            ]
        },
    params:
        view=lambda wc: f"{ASW_ABS}/views/{wc.set}",
        out=lambda wc: f"{RESULTS}/stage3c_assembly_{wc.set}",
        runs=lambda wc: " ".join(AS_SETS[wc.set]),
        cells_dirs=lambda wc: " ".join(os.path.dirname(os.path.abspath(rp_cells(r))) for r in AS_SETS[wc.set]),
        grids=lambda wc, input: ":".join(os.path.abspath(g) for g in input.reads_grids),
        rundir=f"{ASW_ABS}/runs",
    log:
        f"{LOGS}/assembly/tables.{{set}}.log",
    benchmark:
        f"{BENCH}/assembly/tables.{{set}}.tsv"
    shell:
        "(set -e; V={params.view}; rm -rf $V; mkdir -p $V/out $V/stage2_runs $V/tmp $V/s3b/out; "
        "for r in {params.runs}; do ln -s {params.rundir}/$r $V/out/$r; echo $r; done > $V/runs; "
        "for d in {params.cells_dirs}; do ln -sfn $d $V/stage2_runs/$(basename $d); done; "
        "S3C_RUNS=$V/runs SAMTOOLS=$(cat {input.samtools})/bin/samtools S3B_TABLES_SCRIPT={input.s3b_script} "
        "S3C_READS_GRIDS={params.grids} BIRDS_BAT_DB_DIR={RR_DB} python -I {input.script} $V $V/s3b $PWD {params.out}; "
        "rm -f {params.out}/blank2_mapping.tsv; "
        "gzip -n -f {params.out}/grid.tsv {params.out}/grid_card_internal.tsv {params.out}/rgi_loose_card_internal.tsv "
        "{params.out}/rgi_broad_card_internal.tsv; rm -rf $V) > {log} 2>&1"

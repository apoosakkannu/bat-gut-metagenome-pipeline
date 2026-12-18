"""Stage 3b: resistance genes on the Stage 2b host-free reads, every database (DeepARG not run for new batches).

Per run, one step directory each under {RRW}/runs/<run>/ (the layout of the original Stage 3b drivers, which the
tables read): KMA against eight nucleotide databases (kma_<db>), DIAMOND blastx of both mates against BacMet
(bacmet_diamond), ARGs-OAP 3.2.4 (args_oap; split into parts above `args_oap_chunk_bytes`) and the SARG positions of
the reads ARGs-OAP kept (args_oap_positions). Host-free reads and the Stage 2b cell counts are found as in Stage 3d.
Tables per `reads_resistance.table_sets` entry (its batches plus the controls). Target: `reads_resistance`.
"""

RR = config["reads_resistance"]
RRW = f"{RESULTS}/stage3b_reads"
RR_DB = DATABASES["databases_dir"].rstrip("/")  # config/databases.yaml (Stage 3a)
RR_KMA = RR["kma_databases"]
RR_SETS = {
    name: [r["run_accession"] for r in SAMPLES if r["batch"] in batches] + RP_CONTROLS
    for name, batches in RR["table_sets"].items()
}
RR_TOOLS = [f"kma_{d}" for d in RR_KMA] + ["bacmet_diamond", "args_oap", "args_oap_positions"]
TIMED_STEP = f"{workflow.basedir}/scripts/timed_step.sh"


def abs_reads(wc):
    return [os.path.abspath(p) for p in rp_reads(wc)]


rule conda_env_path:
    """Prefix of one of the pinned environments, for steps that pipe between two tools of different environments."""
    output:
        f"{RESULTS}/conda_envs/{{env}}.path",
    wildcard_constraints:
        env="seqkit|samtools",
    conda:
        "../../envs/{env}.yaml"
    shell:
        "echo $CONDA_PREFIX > {output}"


rule reads_resistance_kma:
    input:
        reads=rp_reads,
        checked=rules.reads_profile_inputs.output[0],
    output:
        done=f"{RRW}/runs/{{run}}/kma_{{kdb}}/.done",
        res=f"{RRW}/runs/{{run}}/kma_{{kdb}}/{{run}}.kma_{{kdb}}.res",
        mapstat=f"{RRW}/runs/{{run}}/kma_{{kdb}}/{{run}}.kma_{{kdb}}.mapstat",
    wildcard_constraints:
        kdb="|".join(RR_KMA),
    params:
        dir=lambda wc: f"{RRW}/runs/{wc.run}/kma_{wc.kdb}",
        reads=abs_reads,
        db=lambda wc: f"{RR_DB}/{RR_KMA[wc.kdb]}",
        opts=RR["kma_options"],
    log:
        f"{LOGS}/reads_resistance/{{run}}.kma_{{kdb}}.log",
    benchmark:
        f"{BENCH}/reads_resistance/{{run}}.kma_{{kdb}}.tsv"
    threads: 1
    conda:
        "../../envs/kma.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} kma_{wildcards.kdb} {threads} tool "
        "'kma -ipe {params.reads[0]} {params.reads[1]} -t_db {params.db} -o {wildcards.run}.kma_{wildcards.kdb} "
        "{params.opts} -t $T' > {log} 2>&1"


rule reads_resistance_bacmet:
    input:
        reads=rp_reads,
        checked=rules.reads_profile_inputs.output[0],
    output:
        done=f"{RRW}/runs/{{run}}/bacmet_diamond/.done",
        hits=expand(f"{RRW}/runs/{{{{run}}}}/bacmet_diamond/{{{{run}}}}.bacmet_{{m}}.tsv", m=(1, 2)),
    params:
        dir=lambda wc: f"{RRW}/runs/{wc.run}/bacmet_diamond",
        reads=abs_reads,
        db=f"{RR_DB}/bacmet/diamond/bacmet2_exp",
    log:
        f"{LOGS}/reads_resistance/{{run}}.bacmet_diamond.log",
    benchmark:
        f"{BENCH}/reads_resistance/{{run}}.bacmet_diamond.tsv"
    threads: RR["bacmet_threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} bacmet_diamond {threads} tool "
        "'for m in 1 2; do r=$(dirname {params.reads[0]})/{wildcards.run}_hostfree_$m.fastq.gz; "
        "diamond blastx --db {params.db} --query $r --out {wildcards.run}.bacmet_$m.tsv "
        "--outfmt 6 qseqid sseqid pident length qlen slen sstart send evalue bitscore --id 50 --evalue 1e-5 "
        "--max-target-seqs 1 --max-hsps 1 --threads $T --tmpdir $PWD -b 2 || exit 1; done' > {log} 2>&1"


rule reads_resistance_args_oap:
    input:
        reads=rp_reads,
        checked=rules.reads_profile_inputs.output[0],
        seqkit=ancient(f"{RESULTS}/conda_envs/seqkit.path"),
    output:
        done=f"{RRW}/runs/{{run}}/args_oap/.done",
        metadata=f"{RRW}/runs/{{run}}/args_oap/out/metadata.txt",
        extracted=f"{RRW}/runs/{{run}}/args_oap/out/extracted.fa.gz",
    params:
        dir=lambda wc: os.path.abspath(f"{RRW}/runs/{wc.run}"),
        reads=abs_reads,
        script=f"{workflow.basedir}/scripts/reads_args_oap.sh",
        chunk_bytes=RR["args_oap_chunk_bytes"],
        chunks=RR["args_oap_chunks"],
    log:
        f"{LOGS}/reads_resistance/{{run}}.args_oap.log",
    benchmark:
        f"{BENCH}/reads_resistance/{{run}}.args_oap.tsv"
    threads: RR["threads"]
    conda:
        "../../envs/args_oap.yaml"
    shell:
        "bash {params.script} {params.dir} {wildcards.run} {params.reads[0]} {params.reads[1]} {RR_DB} {threads} "
        "{params.chunk_bytes} {params.chunks} $(cat {input.seqkit}) {TIMED_STEP} > {log} 2>&1"


rule reads_resistance_sarg_positions:
    """SARG subject positions of the reads ARGs-OAP kept (best hit, ARGs-OAP's filters, >= 25 aa)."""
    input:
        rules.reads_resistance_args_oap.output.extracted,
    output:
        done=f"{RRW}/runs/{{run}}/args_oap_positions/.done",
        positions=f"{RRW}/runs/{{run}}/args_oap/sarg_positions.tsv",
    params:
        dir=lambda wc: f"{RRW}/runs/{wc.run}/args_oap_positions",
        query=lambda wc, input: os.path.abspath(input[0]),
        positions=lambda wc, output: os.path.abspath(output.positions),
        db=f"{RR_DB}/sarg_argsoap/sarg.fasta.dmnd",
    log:
        f"{LOGS}/reads_resistance/{{run}}.args_oap_positions.log",
    benchmark:
        f"{BENCH}/reads_resistance/{{run}}.args_oap_positions.tsv"
    threads: RR["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} args_oap_positions {threads} tool "
        "'diamond blastx --db {params.db} --query {params.query} --out sarg_hits.tsv --outfmt 6 qseqid sseqid pident length "
        "qlen slen sstart send evalue bitscore --evalue 1e-7 --id 80 --query-cover 75 --max-target-seqs 1 --max-hsps 1 "
        "--threads $T && awk -F\"\\t\" \"\\$4>=25\" sarg_hits.tsv > {params.positions} && rm sarg_hits.tsv' > {log} 2>&1"


def rr_run_done(run):
    return [f"{RRW}/runs/{run}/{t}/.done" for t in RR_TOOLS]


rule reads_resistance_run_done:
    input:
        lambda wc: rr_run_done(wc.run),
    output:
        f"{RRW}/runs/{{run}}/.sample_done",
    shell:
        "touch {output}"


rule reads_resistance_tables:
    """Per table set: hits, threshold grid, gene and class summaries, blank genes, samples (reads_resistance_tables.py
    on a view of the set's runs). Grids are written gzipped (gzip -n)."""
    input:
        runs=lambda wc: [f"{RRW}/runs/{r}/.sample_done" for r in RR_SETS[wc.set]],
        cells=lambda wc: [rp_cells(r) for r in RR_SETS[wc.set]],
        script=f"{workflow.basedir}/scripts/reads_resistance_tables.py",
    output:
        **{
            n.replace(".", "_"): f"{RESULTS}/stage3b_reads_{{set}}/{n}"
            for n in [
                "hits.tsv", "hits_card_internal.tsv", "grid.tsv.gz", "grid_card_internal.tsv.gz",
                "gene_summary.tsv", "gene_summary_card_internal.tsv", "blank_genes.tsv",
                "blank_genes_card_internal.tsv", "compare_gene.tsv", "compare_gene_card_internal.tsv",
                "compare_class.tsv", "compare_class_card_internal.tsv", "class_mapping.tsv",
                "class_mapping_card_internal.tsv", "card_gene_family_card_internal.tsv", "samples.tsv",
            ]
        },
    params:
        view=lambda wc: f"{RRW}/views/{wc.set}",
        out=lambda wc: f"{RESULTS}/stage3b_reads_{wc.set}",
        runs=lambda wc: " ".join(RR_SETS[wc.set]),
        cells_dirs=lambda wc: " ".join(os.path.dirname(os.path.abspath(rp_cells(r))) for r in RR_SETS[wc.set]),
        rundir=os.path.abspath(f"{RRW}/runs"),
        # only the databases these rules run are tabled (the blanks' mallard-era DeepARG outputs are left out)
        tools=",".join(list(RR_KMA) + ["bacmet", "args_oap"]),
    log:
        f"{LOGS}/reads_resistance/tables.{{set}}.log",
    benchmark:
        f"{BENCH}/reads_resistance/tables.{{set}}.tsv"
    shell:
        "(set -e; rm -rf {params.view}; mkdir -p {params.view}/out {params.view}/stage2_runs; "
        "for r in {params.runs}; do ln -s {params.rundir}/$r {params.view}/out/$r; done; "
        "for d in {params.cells_dirs}; do ln -sfn $d {params.view}/stage2_runs/$(basename $d); done; "
        "BIRDS_BAT_DB_DIR={RR_DB} S3B_SET_LABEL={wildcards.set} S3B_TOOLS={params.tools} python -I {input.script} {params.view} $PWD {params.out}; "
        "gzip -n -f {params.out}/grid.tsv {params.out}/grid_card_internal.tsv; rm -rf {params.view}) > {log} 2>&1"

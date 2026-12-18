"""Stage 3f: virulence genes on the Stage 2b host-free reads and on the Stage 3c contigs and gene calls.

Per run, one step directory each under {VRW}/runs/<run>/ (the layout of the original Stage 3f driver): KMA against
VFDB, Victors and the E. coli virulence set (kma_<db>), BLASTN of the Stage 3c contigs against the same three
(blastn_<db>), DIAMOND blastx of both mates against the PHI-base virulence subset (phibase_reads) and blastp of the
Stage 3c gene calls against it (phibase_genes); `.sample_done` when every step is done. The PHI-base subset and its
protein metadata are built by rule virulence_phibase_subset, the KMA indexes by virulence_kma_index.
Tables per `virulence.table_sets` entry (its batches plus the controls). Target: `virulence`.
"""

VR = config["virulence"]
VRW = f"{RESULTS}/stage3f_virulence"
VRW_ABS = os.path.abspath(VRW)
VR_DBS = list(VR["sequence_databases"])
VR_SETS = {
    name: RP_CONTROLS + [r["run_accession"] for r in SAMPLES if r["batch"] in batches]
    for name, batches in VR["table_sets"].items()
}
VR_STEPS = [f"kma_{d}" for d in VR_DBS] + [f"blastn_{d}" for d in VR_DBS] + ["phibase_reads", "phibase_genes"]
VR_PHI = f"{VRW}/phibase"


def vr_dir(run, step=None):
    return f"{VRW_ABS}/runs/{run}" + (f"/{step}" if step else "")


def vr_fasta(db):
    """Nucleotide FASTA of one virulence database; the BLAST database is the abricate one beside it (Stage 3a)."""
    return as_db(VR["sequence_databases"][db])


rule virulence_phibase_subset:
    """PHI-base proteins with a virulence phenotype, their metadata and the DIAMOND database."""
    output:
        faa=f"{VR_PHI}/phibase_virulence.faa",
        meta=f"{VR_PHI}/phibase_protein_meta.tsv",
        dmnd=f"{VR_PHI}/phibase_virulence.dmnd",
    params:
        script=f"{workflow.basedir}/scripts/phibase_subset.py",
        fasta=as_db(VR["phibase"]["fasta"]),
        table=as_db(VR["phibase"]["table"]),
        prefix=f"{VR_PHI}/phibase_virulence",
    log:
        f"{LOGS}/virulence/phibase_subset.log",
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; python -I {params.script} {params.fasta} {params.table} {output.faa} {output.meta}; "
        "diamond makedb --in {output.faa} -d {params.prefix} --quiet) > {log} 2>&1"


rule virulence_kma_index:
    """KMA index of one virulence database (the abricate FASTA has only a BLAST database beside it)."""
    input:
        lambda wc: vr_fasta(wc.vdb),
    output:
        f"{VRW}/db/{{vdb}}/{{vdb}}.comp.b",
    wildcard_constraints:
        vdb="|".join(VR_DBS),
    params:
        prefix=lambda wc: f"{VRW}/db/{wc.vdb}/{wc.vdb}",
    log:
        f"{LOGS}/virulence/kma_index.{{vdb}}.log",
    conda:
        "../../envs/kma.yaml"
    shell:
        "kma index -i {input} -o {params.prefix} > {log} 2>&1"


rule virulence_kma:
    input:
        reads=rp_reads,
        checked=rules.reads_profile_inputs.output[0],
        index=f"{VRW}/db/{{vdb}}/{{vdb}}.comp.b",
    output:
        done=f"{VRW}/runs/{{run}}/kma_{{vdb}}/.done",
        res=f"{VRW}/runs/{{run}}/kma_{{vdb}}/{{run}}.kma_{{vdb}}.res",
    wildcard_constraints:
        vdb="|".join(VR_DBS),
    params:
        dir=lambda wc: vr_dir(wc.run, f"kma_{wc.vdb}"),
        reads=abs_reads,
        db=lambda wc: os.path.abspath(f"{VRW}/db/{wc.vdb}/{wc.vdb}"),
        opts=VR["kma_options"],
    log:
        f"{LOGS}/virulence/{{run}}.kma_{{vdb}}.log",
    benchmark:
        f"{BENCH}/virulence/{{run}}.kma_{{vdb}}.tsv"
    threads: 1
    conda:
        "../../envs/kma.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} kma_{wildcards.vdb} {threads} tool "
        "'kma -ipe {params.reads[0]} {params.reads[1]} -t_db {params.db} -o {wildcards.run}.kma_{wildcards.vdb} "
        "{params.opts} -t $T' > {log} 2>&1"


rule virulence_blastn:
    input:
        contigs=lambda wc: as_contigs(wc.run),
    output:
        done=f"{VRW}/runs/{{run}}/blastn_{{vdb}}/.done",
        hits=f"{VRW}/runs/{{run}}/blastn_{{vdb}}/hits.tsv.gz",
    wildcard_constraints:
        vdb="|".join(VR_DBS),
    params:
        dir=lambda wc: vr_dir(wc.run, f"blastn_{wc.vdb}"),
        contigs=lambda wc: os.path.abspath(as_contigs(wc.run)),
        db=lambda wc: vr_fasta(wc.vdb),
    log:
        f"{LOGS}/virulence/{{run}}.blastn_{{vdb}}.log",
    benchmark:
        f"{BENCH}/virulence/{{run}}.blastn_{{vdb}}.tsv"
    threads: VR["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} blastn_{wildcards.vdb} {threads} rss "
        "\"blastn -query {params.contigs} -db {params.db} -outfmt '6 qseqid sseqid pident length qlen slen qstart qend "
        "sstart send evalue bitscore stitle' -perc_identity 80 -evalue 1e-10 -max_target_seqs 50 -num_threads \\$T "
        "-mt_mode 1 -out hits.tsv && gzip -f hits.tsv\" > {log} 2>&1"


rule virulence_phibase_reads:
    """PHI-base blastx of both mates. Kept for completeness; the species counts use the contig route only."""
    input:
        reads=rp_reads,
        dmnd=rules.virulence_phibase_subset.output.dmnd,
    output:
        done=f"{VRW}/runs/{{run}}/phibase_reads/.done",
        hits=expand(f"{VRW}/runs/{{{{run}}}}/phibase_reads/{{{{run}}}}.phibase_{{m}}.tsv", m=(1, 2)),
    params:
        dir=lambda wc: vr_dir(wc.run, "phibase_reads"),
        reads=abs_reads,
        db=lambda wc, input: os.path.abspath(input.dmnd),
    log:
        f"{LOGS}/virulence/{{run}}.phibase_reads.log",
    benchmark:
        f"{BENCH}/virulence/{{run}}.phibase_reads.tsv"
    threads: VR["phibase_reads_threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} phibase_reads {threads} tool "
        "'for m in 1 2; do r=$(dirname {params.reads[0]})/{wildcards.run}_hostfree_$m.fastq.gz; "
        "diamond blastx --db {params.db} --query $r --out {wildcards.run}.phibase_$m.tsv "
        "--outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --id 50 "
        "--evalue 1e-5 --max-target-seqs 1 --max-hsps 1 --threads $T --tmpdir $PWD -b 2 || exit 1; done' > {log} 2>&1"


rule virulence_phibase_genes:
    input:
        faa=lambda wc: as_faa(wc.run),
        dmnd=rules.virulence_phibase_subset.output.dmnd,
    output:
        done=f"{VRW}/runs/{{run}}/phibase_genes/.done",
        hits=f"{VRW}/runs/{{run}}/phibase_genes/hits.tsv.gz",
    params:
        dir=lambda wc: vr_dir(wc.run, "phibase_genes"),
        faa=lambda wc: os.path.abspath(as_faa(wc.run)),
        db=lambda wc, input: os.path.abspath(input.dmnd),
    log:
        f"{LOGS}/virulence/{{run}}.phibase_genes.log",
    benchmark:
        f"{BENCH}/virulence/{{run}}.phibase_genes.tsv"
    threads: VR["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "bash {TIMED_STEP} {params.dir} {wildcards.run} phibase_genes {threads} rss "
        "'diamond blastp -q {params.faa} -d {params.db} -o hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen "
        "qstart qend sstart send evalue bitscore --id 50 --evalue 1e-5 --max-target-seqs 1 --max-hsps 1 --threads $T "
        "--tmpdir $PWD -b 2 && gzip -f hits.tsv' > {log} 2>&1"


rule virulence_sample_done:
    input:
        lambda wc: [f"{VRW}/runs/{wc.run}/{step}/.done" for step in VR_STEPS],
    output:
        f"{VRW}/runs/{{run}}/.sample_done",
    shell:
        "touch {output}"


rule virulence_tables:
    input:
        done=lambda wc: [f"{VRW}/runs/{r}/.sample_done" for r in VR_SETS[wc.set]],
        meta=rules.virulence_phibase_subset.output.meta,
        script=f"{workflow.basedir}/scripts/virulence_tables.py",
        sheet=SAMPLE_SHEET,
    output:
        samples=f"{RESULTS}/stage3f_virulence_{{set}}/virulence_samples.tsv",
        genes=f"{RESULTS}/stage3f_virulence_{{set}}/virulence_gene_by_sample.tsv",
    params:
        out=lambda wc: f"{RESULTS}/stage3f_virulence_{wc.set}",
        runs_file=lambda wc: f"{VRW}/views/{wc.set}.runs",
        runs=lambda wc: " ".join(VR_SETS[wc.set]),
    log:
        f"{LOGS}/virulence/tables.{{set}}.log",
    benchmark:
        f"{BENCH}/virulence/tables.{{set}}.tsv"
    shell:
        "(set -e; mkdir -p $(dirname {params.runs_file}); printf '%s\\n' {params.runs} > {params.runs_file}; "
        "python -I {input.script} {VRW} {input.sheet} {input.meta} {params.runs_file} {params.out}) > {log} 2>&1"


rule virulence:
    input:
        expand(f"{RESULTS}/stage3f_virulence_{{set}}/virulence_samples.tsv", set=list(VR_SETS)),

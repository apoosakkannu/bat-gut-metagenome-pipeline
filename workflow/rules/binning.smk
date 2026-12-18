"""Stage 3m: metaWRAP consensus binning of every assembled sample.

Per run: contig depths from the Stage 3c read alignment (jgi_summarize_bam_contig_depths), contigs >= the minimum length,
MetaBAT2, MaxBin2 and CONCOCT, metaWRAP bin_refinement (CheckM1 reduced tree), then CheckM2 on the refined bins.
The settings are those of the Stage 3l pilot. Inputs are the Stage 3c assemblies and BAMs (`binning.assembly_dir`);
their checksums are recorded in the per-run inputs table. Target: `binning`.
"""

BIN = config["binning"]
BINW = f"{RESULTS}/stage3m_binning"
ASM = BIN["assembly_dir"].rstrip("/")
BIN_RUNS = [
    r["run_accession"]
    for r in SAMPLES
    if r["batch"] in BIN["batches"] and (r["group"] != "control" or BIN["include_controls"])
]


def asm_contigs(wc):
    return f"{ASM}/{wc.run}/megahit/asm/{wc.run}.contigs.fa"


def asm_bam(wc):
    return f"{ASM}/{wc.run}/map/{wc.run}.bam"


rule binning_inputs:
    """md5 of the Stage 3c contigs and BAM used for one run."""
    input:
        contigs=asm_contigs,
        bam=asm_bam,
    output:
        f"{BINW}/runs/{{run}}/inputs.tsv",
    log:
        f"{LOGS}/binning/{{run}}.inputs.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.inputs.tsv"
    shell:
        "(printf 'file\\tbytes\\tmd5\\n'; for f in {input.contigs} {input.bam}; do "
        "printf '%s\\t%s\\t%s\\n' $f $(stat -c %s $f) $(md5sum < $f | cut -d' ' -f1); done) > {output}"


rule binning_depth:
    """Per-contig depth from the Stage 3c BAM (as Stage 3g)."""
    input:
        bam=asm_bam,
    output:
        f"{BINW}/runs/{{run}}/depth.txt",
    log:
        f"{LOGS}/binning/{{run}}.depth.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.depth.tsv"
    conda:
        "../../envs/metabat2.yaml"
    shell:
        "jgi_summarize_bam_contig_depths --outputDepth {output} {input.bam} > {log} 2>&1"


rule binning_contigs:
    """Contigs >= the minimum length; contigs with a negative (overflowed) jgi depth are dropped for all binners."""
    input:
        contigs=asm_contigs,
        depth=rules.binning_depth.output[0],
    output:
        contigs=temp(f"{BINW}/runs/{{run}}/contigs.fa"),
        abund=temp(f"{BINW}/runs/{{run}}/maxbin2_abund.txt"),
    params:
        min_len=BIN["min_contig"],
    log:
        f"{LOGS}/binning/{{run}}.contigs.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.contigs.tsv"
    script:
        "../scripts/binning_contigs.py"


# No contig reached the binning length (tiny samples, e.g. ERR15951188: 15,368 read pairs): all three binners fail on
# an empty contigs.fa, so the binner is not run and its folder holds only no_contigs.txt (CONCOCT: and an empty bins/;
# 0 bins, a valid result).
BIN_NO_CONTIGS = ("mkdir -p {output}; if ! grep -q '^>' {input.contigs}; then echo 'no contigs >= {params.min_len} bp: '"
                  "'binner not run, no bins' | tee {output}/no_contigs.txt > {log}; exit 0; fi; ")

rule binning_metabat2:
    input:
        contigs=rules.binning_contigs.output.contigs,
        depth=rules.binning_depth.output[0],
    output:
        directory(f"{BINW}/runs/{{run}}/metabat2"),
    params:
        min_len=max(BIN["min_contig"], 1500),
        seed=BIN["metabat2_seed"],
    log:
        f"{LOGS}/binning/{{run}}.metabat2.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.metabat2.tsv"
    threads: BIN["threads"]
    conda:
        "../../envs/metabat2.yaml"
    shell:
        BIN_NO_CONTIGS + "mkdir -p {output} && metabat2 -i {input.contigs} -a {input.depth} -o {output}/bin "
        "-m {params.min_len} -t {threads} --seed {params.seed} > {log} 2>&1"


rule binning_maxbin2:
    input:
        contigs=rules.binning_contigs.output.contigs,
        abund=rules.binning_contigs.output.abund,
    output:
        directory(f"{BINW}/runs/{{run}}/maxbin2"),
    params:
        min_len=BIN["min_contig"],
    log:
        f"{LOGS}/binning/{{run}}.maxbin2.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.maxbin2.tsv"
    threads: BIN["threads"]
    conda:
        "../../envs/maxbin2_concoct.yaml"
    shell:
        # MaxBin2 exits non-zero when it finds no bin (tiny assemblies); an empty folder is a valid result.
        BIN_NO_CONTIGS + "mkdir -p {output} && (run_MaxBin.pl -contig {input.contigs} -abund {input.abund} -out {output}/bin "
        "-thread {threads} -min_contig_length {params.min_len} > {log} 2>&1 || "
        "grep -q -e 'no sequence' -e 'Marker gene search reveals that the dataset cannot be binned' {log})"


rule binning_concoct:
    input:
        contigs=rules.binning_contigs.output.contigs,
        bam=asm_bam,
    output:
        directory(f"{BINW}/runs/{{run}}/concoct"),
    params:
        min_len=BIN["min_contig"],
        chunk=BIN["concoct_chunk"],
        seed=BIN["concoct_seed"],
    log:
        f"{LOGS}/binning/{{run}}.concoct.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.concoct.tsv"
    threads: BIN["threads"]
    conda:
        "../../envs/maxbin2_concoct.yaml"
    shell:
        "mkdir -p {output}/bins; " + BIN_NO_CONTIGS + "(set -e; C=$(realpath {input.contigs}); O=$(realpath -m {output}); mkdir -p $O/work $O/bins; cd $O/work; "
        "cut_up_fasta.py $C -c {params.chunk} -o 0 --merge_last -b c.bed > c.fa; "
        "concoct_coverage_table.py c.bed {input.bam} > cov.tsv; "
        "concoct --composition_file c.fa --coverage_file cov.tsv -b run/ -t {threads} -l {params.min_len} -s {params.seed}; "
        "merge_cutup_clustering.py run/clustering_gt{params.min_len}.csv > merged.csv; "
        "extract_fasta_bins.py $C merged.csv --output_path $O/bins; "
        "rm -f c.fa cov.tsv) > {log} 2>&1"


rule binning_refinement:
    """metaWRAP bin_refinement of the three bin sets (bins are copied: metaWRAP skips symlinks)."""
    input:
        a=rules.binning_metabat2.output[0],
        b=rules.binning_maxbin2.output[0],
        c=rules.binning_concoct.output[0],
    output:
        bins=directory(f"{BINW}/runs/{{run}}/refined_bins"),
        stats=f"{BINW}/runs/{{run}}/refined_bins.checkm1.tsv",
    params:
        work=f"{BINW}/runs/{{run}}/metawrap",
        checkm_data=BIN["checkm1_data"],
        completeness=BIN["min_completeness"],
        contamination=BIN["max_contamination"],
    log:
        f"{LOGS}/binning/{{run}}.metawrap.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.metawrap.tsv"
    threads: BIN["threads"]
    resources:
        mem_mb=BIN["refinement_mem_mb"],
    conda:
        "../../envs/metawrap.yaml"
    shell:
        "bash workflow/scripts/binning_refinement.sh {input.a} {input.b} {input.c} {params.work} {output.bins} "
        "{output.stats} {params.checkm_data} {params.completeness} {params.contamination} {threads} > {log} 2>&1"


rule binning_checkm2:
    input:
        rules.binning_refinement.output.bins,
    output:
        f"{BINW}/runs/{{run}}/refined_bins.checkm2.tsv",
    params:
        db=BIN["checkm2_db"],
        work=f"{BINW}/runs/{{run}}/checkm2",
    log:
        f"{LOGS}/binning/{{run}}.checkm2.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.checkm2.tsv"
    threads: BIN["threads"]
    conda:
        "../../envs/checkm2.yaml"
    shell:
        "if ls {input}/*.fa > /dev/null 2>&1; then "
        "rm -rf {params.work}; checkm2 predict -i {input} -x fa -o {params.work} -t {threads} --database_path {params.db} > {log} 2>&1 "
        "&& cp {params.work}/quality_report.tsv {output} && rm -rf {params.work}; "
        "else printf 'Name\\tCompleteness\\tContamination\\n' > {output}; echo 'no refined bins' > {log}; fi"


rule binning_run_table:
    """One row per refined bin: size, depth, CheckM1 + CheckM2 quality, source binner, Kraken2 majority genus."""
    input:
        bins=rules.binning_refinement.output.bins,
        checkm1=rules.binning_refinement.output.stats,
        checkm2=rules.binning_checkm2.output[0],
        depth=rules.binning_depth.output[0],
        inputs=rules.binning_inputs.output[0],
        kraken_report=lambda wc: f"{ASM}/{wc.run}/kraken2/report.txt",
        kraken_contigs=lambda wc: f"{ASM}/{wc.run}/kraken2/contigs.tsv.gz",
    output:
        f"{BINW}/runs/{{run}}/bins.tsv",
    params:
        samples=SAMPLES,
        high=BIN["quality"]["high"],
        medium=BIN["quality"]["medium"],
    log:
        f"{LOGS}/binning/{{run}}.table.log",
    benchmark:
        f"{BENCH}/binning/{{run}}.table.tsv"
    script:
        "../scripts/binning_run_table.py"


rule binning_tables:
    """Combined bin table and per-run summary of every run in `binning.batches`."""
    input:
        expand(f"{BINW}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
    output:
        bins=f"{BINW}/{BIN['tag']}/bins.tsv",
        summary=f"{BINW}/{BIN['tag']}/summary.tsv",
    params:
        runs=BIN_RUNS,
        samples=SAMPLES,
        bench=BENCH,
    log:
        f"{LOGS}/binning/tables.{BIN['tag']}.log",
    benchmark:
        f"{BENCH}/binning/tables.{BIN['tag']}.tsv"
    script:
        "../scripts/binning_tables.py"



BINA = f"{BINW}/analysis"


rule binning_analysis_run:
    """Analysis set of one run: the bins of `binning.analysis_qualities` (low-quality bins left out)."""
    input:
        bins=rules.binning_refinement.output.bins,
        table=rules.binning_run_table.output[0],
    output:
        bins=directory(f"{BINA}/runs/{{run}}/refined_bins"),
        table=f"{BINA}/runs/{{run}}/bins.tsv",
    params:
        qualities=BIN["analysis_qualities"],
    log:
        f"{LOGS}/binning/{{run}}.analysis.log",
    script:
        "../scripts/binning_analysis_set.py"


rule binning_analysis_tables:
    """Combined analysis-set bin table; the per-run summary is copied unchanged (it counts every class)."""
    input:
        runs=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        bins=rules.binning_tables.output.bins,
        summary=rules.binning_tables.output.summary,
    output:
        bins=f"{BINA}/{BIN['tag']}/bins.tsv",
        summary=f"{BINA}/{BIN['tag']}/summary.tsv",
    params:
        qualities=BIN["analysis_qualities"],
    log:
        f"{LOGS}/binning/tables.{BIN['tag']}.analysis.log",
    script:
        "../scripts/binning_analysis_set.py"

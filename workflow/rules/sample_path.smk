"""Stage 2b: the per-sample path for one batch of the sample sheet.

For each run of `sample_path.batch` (plus the blank controls when
`include_controls` is set): download the .sra file from the NCBI SRA copy on
AWS, validate it and convert it to paired FASTQ (SRA Toolkit + pigz), trim with
fastp, remove host reads with bowtie2 against the Stage 2a combined index
(pairs where neither read maps are kept), count ResFinder genes with KMA and
estimate cell numbers from the ARGs-OAP 3.2.4 ko30 marker genes (DIAMOND).

Raw and trimmed FASTQ are temp(): Snakemake deletes them once every job that
reads them has finished, and the read check is one of those jobs, so they stay
on disk when a check fails. Host-free reads are kept (protected).

At most `max_in_progress` samples are in progress: runs are split into that
many lanes, and the download of a run waits for the previous run in its lane
to finish completely.
"""

wildcard_constraints:
    reads="hostfree|trimmed",
    mate="1|2",


rule sra_download:
    """prefetch from the NCBI SRA copy on AWS, vdb-validate, fasterq-dump, pigz."""
    input:
        gate=lane_gate,
        ena_report=ancient(ENA_REPORT),
    output:
        r1=temp(sp_raw(1)),
        r2=temp(sp_raw(2)),
        record=f"{SPRUN}/download.tsv",
    params:
        location=SP["download"]["sra_location"],
        scratch=f"{SPW}/sra-tmp/{{run}}",
        min_free_gb=SP["min_free_gb"],
        compress_threads=SP["download"]["compress_threads"],
    log:
        f"{LOGS}/sra_download/{{run}}.log",
    benchmark:
        f"{BENCH}/sra_download/{{run}}.tsv"
    threads: SP["download"]["threads"]
    resources:
        download_slots=1,
    conda:
        "../../envs/download.yaml"
    script:
        "../scripts/download_sra.py"


rule fastp:
    """Adapter and quality trimming of one run."""
    input:
        r1=sp_raw(1),
        r2=sp_raw(2),
    output:
        r1=temp(sp_trimmed(1)),
        r2=temp(sp_trimmed(2)),
        json=f"{SPRUN}/fastp.json",
        html=f"{SPRUN}/fastp.html",
    params:
        options=" ".join(
            (["--detect_adapter_for_pe"] if SP["fastp"]["detect_adapter_for_pe"] else [])
            + (["--trim_poly_g"] if SP["fastp"]["trim_poly_g"] else [])
            + [
                "--cut_front",
                "--cut_tail",
                f"--cut_window_size {SP['fastp']['cut_window_size']}",
                f"--cut_mean_quality {SP['fastp']['cut_mean_quality']}",
                f"--qualified_quality_phred {SP['fastp']['qualified_quality_phred']}",
                f"--length_required {SP['fastp']['length_required']}",
            ]
        ),
    log:
        f"{LOGS}/fastp/{{run}}.log",
    benchmark:
        f"{BENCH}/fastp/{{run}}.tsv"
    threads: SP["fastp"]["threads"]
    conda:
        "../../envs/fastp.yaml"
    shell:
        "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2}"
        " {params.options} --thread {threads}"
        " --json {output.json} --html {output.html} --report_title {wildcards.run}"
        " > {log} 2>&1"


rule check_reads:
    """Both raw and both trimmed files present with equal read counts that match
    the download record and the fastp report; fastp reports valid."""
    input:
        raw_r1=sp_raw(1),
        raw_r2=sp_raw(2),
        trimmed_r1=sp_trimmed(1),
        trimmed_r2=sp_trimmed(2),
        json=rules.fastp.output.json,
        html=rules.fastp.output.html,
        record=rules.sra_download.output.record,
    output:
        checks=f"{SPRUN}/read_checks.tsv",
    log:
        f"{LOGS}/check_reads/{{run}}.log",
    benchmark:
        f"{BENCH}/check_reads/{{run}}.tsv"
    threads: 4
    conda:
        "../../envs/download.yaml"
    script:
        "../scripts/check_reads.py"


rule host_removal:
    """Map the trimmed pairs to the combined host index; keep the BAM until both
    the host table and the host-free reads are written."""
    input:
        r1=sp_trimmed(1),
        r2=sp_trimmed(2),
        checks=rules.check_reads.output.checks,
        index=HOST_INDEX_FILES,
    output:
        bam=temp(f"{SPW}/host-bam/{{run}}.bam"),
        stats=f"{SPRUN}/bowtie2.log",
    params:
        prefix=lambda w, input: input.index[0].removesuffix(".1.bt2l"),
        preset=SP["host_removal"]["preset"],
        seed=config["seeds"]["global"],
    log:
        f"{LOGS}/host_removal/{{run}}.log",
    benchmark:
        f"{BENCH}/host_removal/{{run}}.tsv"
    threads: SP["host_removal"]["threads"]
    conda:
        "../../envs/hostremoval.yaml"
    shell:
        "(bowtie2 {params.preset} --seed {params.seed} -p {threads} -x {params.prefix}"
        " -1 {input.r1} -2 {input.r2} 2> {output.stats}"
        " | samtools view -b -@ 2 -o {output.bam} -) > {log} 2>&1"


rule host_stats:
    """Per sample: host share (all mapped reads), share at MAPQ >= min_mapq,
    human share and share per genome. Primary alignments; shares of all reads."""
    input:
        bam=rules.host_removal.output.bam,
    output:
        table=f"{SPRUN}/host_shares.tsv",
    params:
        genomes=" ".join(DATABASES["host_genomes"][g]["prefix"] for g in HOSTS),
        min_mapq=SP["host_removal"]["min_mapq"],
    log:
        f"{LOGS}/host_stats/{{run}}.log",
    benchmark:
        f"{BENCH}/host_stats/{{run}}.tsv"
    threads: 2
    conda:
        "../../envs/hostremoval.yaml"
    shell:
        "(samtools view -@ 2 -F 0x900 {input.bam} | awk -F '\\t' -v OFS='\\t'"
        " -v run={wildcards.run} -v q={params.min_mapq} -v genomes='{params.genomes}' '"
        " {{ n++; f = $2;"
        "   if (int(f / 4) % 2 == 1 && int(f / 8) % 2 == 1) both++;"
        "   if (int(f / 4) % 2 == 0) {{ m++; g = substr($3, 1, index($3, \"__\") - 1); per[g]++;"
        "     if ($5 >= q) {{ mq++; perq[g]++ }} }} }}"
        " END {{ if (n == 0) exit 1; k = split(genomes, gs, \" \");"
        "   h = \"run\\treads\\tmapped_reads\\thost_share\\tmin_mapq\\tmapped_reads_min_mapq\\thost_share_min_mapq\";"
        "   v = run OFS n OFS m + 0 OFS m / n OFS q OFS mq + 0 OFS mq / n;"
        "   for (i = 1; i <= k; i++) {{ h = h \"\\t\" gs[i] \"_share\"; v = v OFS per[gs[i]] / n }}"
        "   for (i = 1; i <= k; i++) {{ h = h \"\\t\" gs[i] \"_share_min_mapq\"; v = v OFS perq[gs[i]] / n }}"
        "   print h \"\\thostfree_pairs\"; print v OFS both / 2 }}'"
        " > {output.table}) 2> {log}"


rule host_free_reads:
    """Pairs where neither read maps (flags 4 and 8 set, primary records)."""
    input:
        bam=rules.host_removal.output.bam,
    output:
        r1=protected(sp_hostfree(1)),
        r2=protected(sp_hostfree(2)),
    log:
        f"{LOGS}/host_free_reads/{{run}}.log",
    benchmark:
        f"{BENCH}/host_free_reads/{{run}}.tsv"
    threads: 4
    conda:
        "../../envs/hostremoval.yaml"
    shell:
        "samtools fastq -@ {threads} -f 12 -F 0x900 -c 6"
        " -1 {output.r1} -2 {output.r2} -0 /dev/null -s /dev/null {input.bam} 2> {log}"


rule check_host_free:
    """Both host-free files hold the same number of reads, equal to the host
    table's pair count."""
    input:
        r1=rules.host_free_reads.output.r1,
        r2=rules.host_free_reads.output.r2,
        shares=rules.host_stats.output.table,
    output:
        checks=f"{SPRUN}/hostfree_checks.tsv",
    log:
        f"{LOGS}/check_host_free/{{run}}.log",
    benchmark:
        f"{BENCH}/check_host_free/{{run}}.tsv"
    threads: 2
    conda:
        "../../envs/download.yaml"
    script:
        "../scripts/check_host_free.py"


rule kma_index_resfinder:
    """KMA index of the pinned ResFinder FASTA (Stage 2a download)."""
    input:
        fasta=rules.fetch_resfinder_db.output.fasta,
    output:
        KMA_DB_FILES,
    params:
        prefix=lambda w, output: output[0].removesuffix(".comp.b"),
    log:
        f"{LOGS}/kma_index_resfinder/index.log",
    benchmark:
        f"{BENCH}/kma_index_resfinder/index.tsv"
    conda:
        "../../envs/kma.yaml"
    shell:
        "kma index -i {input.fasta} -o {params.prefix} > {log} 2>&1"


rule record_resfinder_kma:
    """Record the ResFinder database version, commit, licence and index checksums."""
    input:
        fasta=rules.fetch_resfinder_db.output.fasta,
        index=KMA_DB_FILES,
    output:
        record=f"{RESULTS}/reference/downloads/resfinder_kma.tsv",
    params:
        databases=DATABASES_FILE,
        archive_dir=lambda w, input: os.path.dirname(input.fasta),
    log:
        f"{LOGS}/record_resfinder_kma/record.log",
    benchmark:
        f"{BENCH}/record_resfinder_kma/record.tsv"
    conda:
        "../../envs/kma.yaml"
    script:
        "../scripts/record_resfinder_kma.py"


rule kma_resfinder:
    """KMA of one run's read pairs against ResFinder: host-free reads, or the
    trimmed reads before host removal for the comparison runs."""
    input:
        r1=lambda w: sp_hostfree(1) if w.reads == "hostfree" else sp_trimmed(1),
        r2=lambda w: sp_hostfree(2) if w.reads == "hostfree" else sp_trimmed(2),
        checks=lambda w: (
            rules.check_host_free.output.checks if w.reads == "hostfree"
            else rules.check_reads.output.checks
        ),
        index=KMA_DB_FILES,
    output:
        res=f"{SPRUN}/kma/{{reads}}.res",
        mapstat=f"{SPRUN}/kma/{{reads}}.mapstat",
    params:
        db=lambda w, input: input.index[0].removesuffix(".comp.b"),
        prefix=lambda w, output: output.res.removesuffix(".res"),
        options=SP["resistance"]["kma_options"],
    log:
        f"{LOGS}/kma_resfinder/{{run}}.{{reads}}.log",
    benchmark:
        f"{BENCH}/kma_resfinder/{{run}}.{{reads}}.tsv"
    threads: SP["resistance"]["threads"]
    conda:
        "../../envs/kma.yaml"
    shell:
        "kma -ipe {input.r1} {input.r2} -t_db {params.db} -o {params.prefix}"
        " {params.options} -t {threads} > {log} 2>&1"


rule kma_hits:
    """Join .res and .mapstat; mark templates passing the identity and coverage cut-offs."""
    input:
        res=rules.kma_resfinder.output.res,
        mapstat=rules.kma_resfinder.output.mapstat,
    output:
        hits=f"{SPRUN}/kma/{{reads}}.hits.tsv",
    params:
        min_identity=SP["resistance"]["min_identity"],
        min_coverage=SP["resistance"]["min_coverage"],
    log:
        f"{LOGS}/kma_hits/{{run}}.{{reads}}.log",
    benchmark:
        f"{BENCH}/kma_hits/{{run}}.{{reads}}.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/kma_hits.py"


rule fetch_ko30_structure:
    """Extract ko30_structure.txt (protein -> KEGG orthologue) from the ARGs-OAP
    3.2.4 package that Stage 2a downloaded; verify archive and file sha256."""
    input:
        fasta=rules.fetch_marker_genes.output.fasta,
    output:
        structure=KO30_STRUCTURE,
    params:
        databases=DATABASES_FILE,
    log:
        f"{LOGS}/fetch_ko30_structure/fetch.log",
    benchmark:
        f"{BENCH}/fetch_ko30_structure/fetch.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/fetch_ko30_structure.py"


rule diamond_db_ko30:
    """DIAMOND database of the ko30 marker proteins (as ARGs-OAP make_db)."""
    input:
        fasta=rules.fetch_marker_genes.output.fasta,
    output:
        db=KO30_DMND,
    log:
        f"{LOGS}/diamond_db_ko30/makedb.log",
    benchmark:
        f"{BENCH}/diamond_db_ko30/makedb.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        "diamond makedb --in {input.fasta} --db {output.db} > {log} 2>&1"


rule diamond_ko30:
    """DIAMOND blastx of one host-free read file against ko30, ARGs-OAP stage_one settings."""
    input:
        reads=sp_hostfree("{mate}"),
        checks=rules.check_host_free.output.checks,
        db=KO30_DMND,
    output:
        hits=f"{SPRUN}/ko30/{{run}}_{{mate}}.diamond.tsv",
    params:
        evalue=SP["cell_count"]["evalue"],
        identity=SP["cell_count"]["min_identity"],
        query_cover=SP["cell_count"]["query_cover"],
        tmp=f"{SPW}/diamond-tmp/{{run}}_{{mate}}",
    log:
        f"{LOGS}/diamond_ko30/{{run}}_{{mate}}.log",
    benchmark:
        f"{BENCH}/diamond_ko30/{{run}}_{{mate}}.tsv"
    threads: SP["cell_count"]["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "mkdir -p {params.tmp} && diamond blastx --db {input.db} --query {input.reads}"
        " --out {output.hits} --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore"
        " --evalue {params.evalue} --id {params.identity} --query-cover {params.query_cover}"
        " --max-hsps 1 --max-target-seqs 1 --threads {threads} --tmpdir {params.tmp}"
        " > {log} 2>&1 && rm -rf {params.tmp}"


rule cell_count:
    """Cells = sum over the 30 KOs of (aligned length / protein length), / 30,
    per read file and summed over both (ARGs-OAP 3.2.4 count_cells)."""
    input:
        hits=expand(f"{SPRUN}/ko30/{{run}}_{{mate}}.diamond.tsv", mate=(1, 2), allow_missing=True),
        structure=KO30_STRUCTURE,
    output:
        cells=f"{SPRUN}/cells.tsv",
        per_ko=f"{SPRUN}/cells_per_ko.tsv",
    log:
        f"{LOGS}/cell_count/{{run}}.log",
    benchmark:
        f"{BENCH}/cell_count/{{run}}.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/cell_count.py"


rule sample_done:
    """One summary row per finished sample; also the lane gate for the next run."""
    input:
        download=rules.sra_download.output.record,
        reads=rules.check_reads.output.checks,
        fastp=rules.fastp.output.json,
        shares=rules.host_stats.output.table,
        hostfree=rules.check_host_free.output.checks,
        hits=f"{SPRUN}/kma/hostfree.hits.tsv",
        trimmed_hits=lambda w: (
            [f"{SPR}/runs/{w.run}/kma/trimmed.hits.tsv"] if w.run in SP_COMPARE else []
        ),
        cells=rules.cell_count.output.cells,
    output:
        done=f"{SPRUN}/done.tsv",
    params:
        info=lambda w: next(r for r in SP_ROWS if r["run_accession"] == w.run),
        min_marker_reads=SP["cell_count"]["min_marker_reads"],
    log:
        f"{LOGS}/sample_done/{{run}}.log",
    benchmark:
        f"{BENCH}/sample_done/{{run}}.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/sample_done.py"


rule sample_path_tables:
    """Batch tables: download manifest, per-sample summary, marker-gene reads,
    resistance genes per cell, hits also in controls, host removal comparison."""
    input:
        done=expand(f"{SPRUN}/done.tsv", run=SP_RUNS),
        downloads=expand(f"{SPRUN}/download.tsv", run=SP_RUNS),
        hits=expand(f"{SPRUN}/kma/hostfree.hits.tsv", run=SP_RUNS),
        trimmed_hits=expand(f"{SPRUN}/kma/trimmed.hits.tsv", run=SP_COMPARE),
    output:
        manifest=f"{SP_TABLES}/download_manifest.tsv",
        manifest_copy=f"{PROV}/sample_path_manifest.{SP_TAG}.tsv",
        samples=f"{SP_TABLES}/samples.tsv",
        markers=f"{SP_TABLES}/marker_reads.tsv",
        genes=f"{SP_TABLES}/resistance_genes.tsv",
        controls=f"{SP_TABLES}/control_overlap.tsv",
        comparison=f"{SP_TABLES}/host_removal_comparison.tsv",
    params:
        runs=SP_RUNS,
        compare=SP_COMPARE,
        min_marker_reads=SP["cell_count"]["min_marker_reads"],
    log:
        f"{LOGS}/sample_path_tables/{SP_TAG}.log",
    benchmark:
        f"{BENCH}/sample_path_tables/{SP_TAG}.tsv"
    conda:
        "../../envs/refpy.yaml"
    script:
        "../scripts/sample_path_tables.py"

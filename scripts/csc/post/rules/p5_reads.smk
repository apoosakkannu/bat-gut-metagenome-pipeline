"""Patch 5: read-level taxonomy on the kept host-free reads: Kraken2 + Bracken profile (the first manuscript's Stage 3d
reads_profile) and read_supported_taxonomy (KMA again with the fragment file, Kraken2 on the reads behind each
read-supported acquired call). docs/csc/post/p5_reads.md.

A new job type, one per sample, because Kraken2 PlusPF needs its 103.4 GiB hash in memory: scripts/csc/submit_post_reads.sh
-> run_post_reads.sh -> target post_reads_sample for that sample (only the per-sample rules below may run in it). The
set-level tables come after every sample: submit_post.sh <set> post_reads_tables.
Inputs: the host-free reads the sample job kept (KEEP_READS/<s>/<s>_hostfree_{1,2}.fastq.gz + md5.txt), the set's
read-supported layer (patch 1), Stage 2 cells. Settings: config.yaml reads_profile (confidence 0.1 / 0.0, Bracken read
length 150, threshold 10) and reads_resistance.kma_options without -nf; Kraken2 database = the route's PlusPF.
"""
RPC = config["reads_profile"]
RRC = config["reads_resistance"]


def route_env(*names):
    """Values of config/csc/route.env (read, never changed): KEY=VALUE lines, $NAME expanded from earlier keys."""
    import re
    env = {}
    for line in open("config/csc/route.env"):
        m = re.match(r"^([A-Z0-9_]+)=([^#\s]*)", line)
        if m:
            env[m.group(1)] = re.sub(r"\$\{?([A-Z0-9_]+)\}?", lambda x: env.get(x.group(1), ""), m.group(2)).strip("'\"")
    return [env.get(n, "") for n in names]


KEEP, K2DB = (x.rstrip("/") for x in route_env("KEEP_READS", "KRAKEN2_DB"))
RPW_POST = f"{POSTW}/stage3d_reads_profile"
RST_POST = f"{O}/read_supported_taxonomy"
PBENCH = f"{config['paths']['benchmarks_dir']}/post"
RP_CONF_POST = {"main": RPC["confidence"]["main"], "summary": RPC["confidence"]["summary"]}
RST_DBS = {d: RRC["kma_databases"][d] for d in ("resfinder", "megares3", "megares4")}
RST_OPTS = " ".join(o for o in RRC["kma_options"].split() if o != "-nf")
# --memory-mapping: scripts/csc/bin/kraken2 reads hash.k2d into the page cache first (the route's sample jobs do the
# same); it changes memory use and speed, not the classification.
K2_MMAP = "--memory-mapping"
READ_RULES = ["post_reads_inputs", "post_reads_kraken2", "post_reads_bracken", "post_rst_kma", "post_rst_reads",
              "post_rst_kraken2", "post_reads_sample"]


def post_reads(wc):
    return [f"{KEEP}/{wc.run}/{wc.run}_hostfree_{m}.fastq.gz" for m in (1, 2)]


def rst_runs():
    p = f"{RST_POST}/runs.txt"
    return [line.strip() for line in open(p) if line.strip()] if os.path.exists(p) else []


def reads_sample_targets(s):
    out = [f"{RPW_POST}/runs/{s}/bracken_{c}_{L}.tsv" for c in ("main", "summary") for L in ("G", "S")]
    if s in rst_runs():
        out += [f"{RST_POST}/runs/{s}/reads.tsv", f"{RST_POST}/runs/{s}/kraken2.out"]
    return out


rule post_reads_inputs:
    """Size and md5 of the kept host-free reads; checked against their md5.txt."""
    input:
        post_reads,
    output:
        f"{RPW_POST}/runs/{{run}}/inputs.tsv",
    log:
        f"{config['paths']['logs_dir']}/post/reads_profile/{{run}}.inputs.log",
    benchmark:
        f"{PBENCH}/reads_profile/{{run}}.inputs.tsv"
    shell:
        "(set -e; d=$(dirname {input[0]}); if [ -s $d/md5.txt ]; then (cd $d && md5sum -c md5.txt); fi; "
        "(printf 'file\\tbytes\\tmd5\\n'; for f in {input}; do "
        "printf '%s\\t%s\\t%s\\n' $(basename $f) $(stat -L -c %s $f) $(md5sum < $f | cut -d' ' -f1); done) > {output}) "
        "> {log} 2>&1"


rule post_reads_kraken2:
    input:
        reads=post_reads,
        checked=rules.post_reads_inputs.output[0],
    output:
        f"{RPW_POST}/runs/{{run}}/kraken2_{{conf}}.report",
    wildcard_constraints:
        conf="main|summary",
    params:
        confidence=lambda wc: RP_CONF_POST[wc.conf],
    threads: RPC["threads"]
    log:
        f"{config['paths']['logs_dir']}/post/reads_profile/{{run}}.kraken2_{{conf}}.log",
    benchmark:
        f"{PBENCH}/reads_profile/{{run}}.kraken2_{{conf}}.tsv"
    shell:
        "kraken2 --db {K2DB} --threads {threads} --confidence {params.confidence} --paired --gzip-compressed "
        "{K2_MMAP} --report {output} --output - {input.reads} > /dev/null 2> {log}"


rule post_reads_bracken:
    input:
        report=rules.post_reads_kraken2.output[0],
        distrib=f"{K2DB}/database{RPC['bracken_read_length']}mers.kmer_distrib",
    output:
        tsv=f"{RPW_POST}/runs/{{run}}/bracken_{{conf}}_{{level}}.tsv",
        report=f"{RPW_POST}/runs/{{run}}/bracken_{{conf}}_{{level}}.report",
    wildcard_constraints:
        conf="main|summary",
        level="G|S",
    params:
        read_len=RPC["bracken_read_length"],
        threshold=RPC["bracken_threshold"],
    log:
        f"{config['paths']['logs_dir']}/post/reads_profile/{{run}}.bracken_{{conf}}_{{level}}.log",
    benchmark:
        f"{PBENCH}/reads_profile/{{run}}.bracken_{{conf}}_{{level}}.tsv"
    shell:
        "({POST_TOOLS}; bracken -d {K2DB} -i {input.report} -o {output.tsv} -w {output.report} -r {params.read_len} "
        "-l {wildcards.level} -t {params.threshold}) > {log} 2>&1"


rule post_rst_templates:
    """Templates behind every read-supported call of the set and the samples that hold one
    (read_supported_taxonomy_templates.py, host sets of the set). Set level: runs in a post job before the sample jobs."""
    input:
        genes=rules.post_read_supported_acquired.output.genes,
        curation=rules.post_megares_curation.output[0],
        reads=rules.post_split.output.reads,
        samples=rules.post_split.output.samples,
        script=f"{FMS}/read_supported_taxonomy_templates.py",
    output:
        templates=f"{RST_POST}/templates.tsv",
        runs=f"{RST_POST}/runs.txt",
    params:
        settings=json.dumps(config["level_comparison"]["reads"], separators=(",", ":")),
    log:
        f"{PLOGS}/rst_templates.log",
    shell:
        "{FIRSTMS} {input.script} {O} {input.curation} '{params.settings}' {input.genes} {output.templates} "
        "{output.runs} > {log} 2>&1"


rule post_rst_kma:
    input:
        reads=post_reads,
        checked=rules.post_reads_inputs.output[0],
    output:
        frag=f"{RST_POST}/runs/{{run}}/kma_{{kdb}}/{{run}}.kma_{{kdb}}.frag.gz",
        res=f"{RST_POST}/runs/{{run}}/kma_{{kdb}}/{{run}}.kma_{{kdb}}.res",
    wildcard_constraints:
        kdb="|".join(RST_DBS),
    params:
        dir=lambda wc: f"{RST_POST}/runs/{wc.run}/kma_{wc.kdb}",
        reads=lambda wc: [os.path.abspath(p) for p in post_reads(wc)],
        db=lambda wc: f"{DB}/{RST_DBS[wc.kdb]}",
        opts=RST_OPTS,
    threads: 2
    log:
        f"{PLOGS}/rst/{{run}}.kma_{{kdb}}.log",
    benchmark:
        f"{PBENCH}/read_supported_taxonomy/{{run}}.kma_{{kdb}}.tsv"
    shell:
        "(set -e; mkdir -p {params.dir}; cd {params.dir}; kma -ipe {params.reads[0]} {params.reads[1]} -t_db {params.db} "
        "-o {wildcards.run}.kma_{wildcards.kdb} {params.opts} -t {threads}) > {log} 2>&1"


rule post_rst_reads:
    input:
        templates=f"{RST_POST}/templates.tsv",
        frags=expand(f"{RST_POST}/runs/{{{{run}}}}/kma_{{kdb}}/{{{{run}}}}.kma_{{kdb}}.frag.gz", kdb=list(RST_DBS)),
        script=f"{FMS}/read_supported_taxonomy_reads.py",
    output:
        reads=f"{RST_POST}/runs/{{run}}/reads.tsv",
        fasta=f"{RST_POST}/runs/{{run}}/reads.fasta",
    params:
        frags=lambda wc, input: " ".join(f"{k}={p}" for k, p in zip(list(RST_DBS), input.frags)),
    log:
        f"{PLOGS}/rst/{{run}}.reads.log",
    shell:
        "python -I {input.script} {input.templates} {wildcards.run} {output.reads} {output.fasta} {params.frags} "
        "> {log} 2>&1"


rule post_rst_kraken2:
    input:
        rules.post_rst_reads.output.fasta,
    output:
        out=f"{RST_POST}/runs/{{run}}/kraken2.out",
        report=f"{RST_POST}/runs/{{run}}/kraken2.report",
    params:
        confidence=RP_CONF_POST["main"],
    threads: RPC["threads"]
    log:
        f"{PLOGS}/rst/{{run}}.kraken2.log",
    benchmark:
        f"{PBENCH}/read_supported_taxonomy/{{run}}.kraken2.tsv"
    shell:
        "kraken2 --db {K2DB} --threads {threads} --confidence {params.confidence} {K2_MMAP} "
        "--report {output.report} --output {output.out} {input} 2> {log}"


rule post_reads_sample:
    """The per-sample job's target (run_post_reads.sh): profile + read-supported reads of the runtime's samples."""
    input:
        lambda wc: [f for s in SAMPLES for f in reads_sample_targets(s)],


rule post_rst_domains:
    """Domain of every taxon of the Kraken2 database (kraken2-inspect + read_supported_taxonomy_domains.py)."""
    input:
        script=f"{FMS}/read_supported_taxonomy_domains.py",
    output:
        inspect=f"{POSTW}/kraken2_pluspf_inspect.tsv.gz",
        domains=f"{POSTW}/kraken2_pluspf_domains.tsv",
    params:
        inspect=f"{POSTW}/kraken2_pluspf_inspect.tsv",
    threads: RPC["threads"]
    log:
        f"{config['paths']['logs_dir']}/post/rst_domains.log",
    shell:
        "({POST_TOOLS}; set -e; kraken2-inspect --db {K2DB} --threads {threads} > {params.inspect}; "
        "python -I {input.script} {params.inspect} {output.domains}; gzip -f {params.inspect}) > {log} 2>&1"


rule post_rst_tables:
    input:
        per_run=lambda wc: [f"{RST_POST}/runs/{r}/{n}" for r in rst_runs() for n in ("reads.tsv", "kraken2.out")],
        layer=rules.post_read_supported_acquired.output.genes,
        runs=rules.post_rst_templates.output.runs,
        domains=rules.post_rst_domains.output.domains,
        script=f"{FMS}/read_supported_taxonomy_tables.py",
    output:
        genes=f"{RST_POST}/genes.tsv",
        groups=f"{RST_POST}/by_host_group.tsv",
        summary=f"{RST_POST}/summary.tsv",
    log:
        f"{PLOGS}/rst_tables.log",
    shell:
        "python -I {input.script} {input.layer} {input.domains} {RST_POST}/runs {input.runs} {RST_POST} > {log} 2>&1"


def rp_files_post(r):
    out = {"inputs": f"{RPW_POST}/runs/{r}/inputs.tsv", "main": f"{RPW_POST}/runs/{r}/kraken2_main.report",
           "summary": f"{RPW_POST}/runs/{r}/kraken2_summary.report"}
    for c in ("main", "summary"):
        for L in ("G", "S"):
            out[f"bracken_{c}_{L}"] = f"{RPW_POST}/runs/{r}/bracken_{c}_{L}.tsv"
    return out


rule post_reads_profile_tables:
    """Per set: summary, top 25 genera/species, wide genus table (reads_profile_tables.py; host groups of the set; no
    blanks in the CSC set, so the blank columns stay empty; reads vs contigs needs the first manuscript's contig clade
    shares and is written empty)."""
    input:
        runs=lambda wc: [f for r in SAMPLES for f in rp_files_post(r).values()],
        cells=expand(f"{CELLS}/{{s}}/cells.tsv", s=SAMPLES),
        contigs=[],  # the first manuscript's contig clade shares (reads_profile.contig_clade_shares): none here
    output:
        summary=f"{O}/stage3d_reads_profile/summary.tsv",
        top=f"{O}/stage3d_reads_profile/top25_genus_species.tsv",
        blanks=f"{O}/stage3d_reads_profile/blank_flags.tsv",
        wide=f"{O}/stage3d_reads_profile/genus_by_sample_wide.tsv",
        contigs=f"{O}/stage3d_reads_profile/reads_vs_contigs.tsv",
    params:
        runs=SAMPLES,
        files={r: rp_files_post(r) for r in SAMPLES},
        cells={r: f"{CELLS}/{r}/cells.tsv" for r in SAMPLES},
        batches=GROUPS,
        controls=[],
        samples=[{"run_accession": s, "sample_id": s, "batch": group_of(s), "host": SHEET_ROWS[s].get("species", ""),
                  "country": SHEET_ROWS[s].get("country", "")} for s in SAMPLES],
        bench=PBENCH,
    log:
        f"{PLOGS}/reads_profile_tables.log",
    script:
        "../../../../workflow/scripts/reads_profile_tables.py"


rule post_reads_prepare:
    """Patch 5 set-level step BEFORE the per-sample jobs: which samples hold read-supported calls (runs.txt)."""
    input:
        rules.post_rst_templates.output,


rule post_reads_tables:
    """Patch 5 set-level target, after every sample's reads job."""
    input:
        rules.post_reads_profile_tables.output,
        rules.post_rst_tables.output,

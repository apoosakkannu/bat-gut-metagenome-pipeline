"""Stage 3n continued: the Erwiniaceae bins of the bat samples.

Stage 3n asked what the 39 contigs behind the high-confidence Erwinia
amylovora call actually are. The bat samples have since been binned, so the
same question can be asked of whole genomes instead of contig fragments. This
stage does that, and then follows the one surprise it turns up.

Three tables:

* `bat_erwiniaceae_bins_ani.tsv` - every Stage 3m bin whose Kraken2 majority
  genus is one of `frugivore_bins.genera`, against the Stage 3n reference
  panel by ANIb, with the twelve ams genes. The species rule is fixed: "same
  species as E. amylovora" only at >= 95% ANI to an E. amylovora reference.
* `bat_lonsdalea_bin.tsv` - the one bin that lands at ~99% ANI to Lonsdalea
  populi, in full: assembly statistics, ams, ANIb to every RefSeq Lonsdalea
  assembly, the Kraken2 Lonsdalea signal of every run of its batch, and its
  PHI-base plant-host gene calls.
* `bat_lonsdalea_secretion.tsv` - which protein secretion system components of
  the two published L. populi genomes that bin carries, whether they keep the
  reference gene order, and whether the two blank extraction controls put any
  reads on the bin.

Only bins whose CheckM2 class is in `frugivore_bins.bin_qualities` are used,
so a low-quality bin cannot reach a table; rule `frugivore_select_bins` is the
single place that filter is applied, and it logs the genus matches it drops.

ANI is ANIb, not FastANI: the bin is cut into non-overlapping fragments, one
best HSP per fragment is kept under the pyani filters, and ANI is the mean
per-fragment identity. It is directional - the bin is always the query.

References are pinned by checksum: the panel and the two secretion genomes in
`config/databases.yaml`, all RefSeq Lonsdalea assemblies in
`config/lonsdalea_refseq_assemblies.tsv` (md5 as published by NCBI plus the
sha256 recorded when they were first fetched).

Target: `frugivore_bins`.
"""

import csv

FRUG = config["frugivore_bins"]
FRUG_ANIB = FRUG["anib"]
FRUG_SEC = FRUG["secretion"]
FRUG_FOCUS = FRUG["focus_bin"]

RFRUG = f"{RESULTS}/frugivore_bins"
FRUGDATA = f"{config['paths']['data_dir'].rstrip('/')}/frugivore_bins"

FRUG_REFS = FRUG["ani_references"]
_unknown = [r for r in FRUG_REFS + FRUG_SEC["references"] if r not in ERW_REFS]
if _unknown:
    raise WorkflowError(f"frugivore_bins references not in {DATABASES_FILE}: {_unknown}")

FRUG_AMYLOVORA = [
    label for label in FRUG_REFS if ERW_REFS[label]["organism"].startswith("Erwinia amylovora")
]
if not FRUG_AMYLOVORA:
    raise WorkflowError("frugivore_bins.ani_references has no Erwinia amylovora genome")

FRUG_AMS_GENES = [entry["gene"] for entry in ERW["ams_operon"]["genes"]]
# Same e-value the Stage 3n ams rules use against contigs and proteomes.
ERW_AMS_EVALUE = 1.0e-5
FRUG_SEC_ACCESSION = {label: ERW_REFS[label]["accession"] for label in FRUG_SEC["references"]}

# The bins are read here, not at run time, so that one blastn job per
# (bin, reference) pair can be a job of the DAG. Both filters of
# `frugivore_select_bins` are applied, and that rule re-applies and logs them.
with open(FRUG["bins_table"], newline="") as _handle:
    FRUG_BINS = [
        row
        for row in csv.DictReader(_handle, delimiter="\t")
        if row["quality"] in set(FRUG["bin_qualities"])
        and row["kraken2_majority_genus"] in set(FRUG["genera"])
    ]
if not FRUG_BINS:
    raise WorkflowError(f"no bin of {FRUG['bins_table']} passes the quality/genus filter")

FRUG_BIN_KEYS = sorted(f"{row['run_accession']}__{row['bin']}" for row in FRUG_BINS)
FRUG_BIN_FASTA = {
    f"{row['run_accession']}__{row['bin']}": (
        f"{FRUG['bin_dir'].rstrip('/')}/{row['run_accession']}"
        f"/refined_bins/{row['bin']}.fa"
    )
    for row in FRUG_BINS
}

FRUG_FOCUS_KEY = f"{FRUG_FOCUS['run']}__{FRUG_FOCUS['bin']}"
if FRUG_FOCUS_KEY not in FRUG_BIN_FASTA:
    raise WorkflowError(
        f"focus bin {FRUG_FOCUS_KEY} is not a selected bin - it fails the "
        "quality or genus filter"
    )

with open(FRUG["lonsdalea_assemblies"], newline="") as _handle:
    FRUG_LONSDALEA = {row["assembly_accession"]: row for row in csv.DictReader(_handle, delimiter="\t")}

with open(FRUG["samples_table"], newline="") as _handle:
    FRUG_BATCH_RUNS = sorted(
        row["run_accession"]
        for row in csv.DictReader(_handle, delimiter="\t")
        if row["batch"] == FRUG_FOCUS["batch"]
    )

FRUG_BLANKS = {blank["label"]: blank["run"] for blank in FRUG_SEC["blanks"]}


wildcard_constraints:
    frug_bin="|".join(FRUG_BIN_KEYS),
    frug_ref="|".join(FRUG_REFS),
    frug_sec_ref="|".join(FRUG_SEC["references"]),
    frug_acc="|".join(FRUG_LONSDALEA),
    frug_kind="protein|gff",
    frug_blank="|".join(FRUG_BLANKS),


rule frugivore_select_bins:
    """The Stage 3m bins this stage may use: quality and genus filter."""
    input:
        bins=FRUG["bins_table"],
    output:
        table=f"{RFRUG}/bins_selected.tsv",
    params:
        qualities=FRUG["bin_qualities"],
        genera=FRUG["genera"],
    log:
        f"{LOGS}/frugivore_bins/select_bins.log",
    script:
        "../scripts/frugivore_select_bins.py"


rule frugivore_bin_fragments:
    """Cut one bin into the ANIb query fragments."""
    input:
        fasta=lambda w: FRUG_BIN_FASTA[w.frug_bin],
    output:
        fasta=f"{FRUGDATA}/frags/{{frug_bin}}.fna",
        stats=f"{FRUGDATA}/frags/{{frug_bin}}.frag_stats.tsv",
    params:
        fragment_bp=FRUG_ANIB["fragment_bp"],
    log:
        f"{LOGS}/frugivore_bins/fragment_{{frug_bin}}.log",
    script:
        "../scripts/frugivore_fragment.py"


rule frugivore_bin_vs_reference:
    """One bin's fragments against one reference panel genome (blastn)."""
    input:
        frags=f"{FRUGDATA}/frags/{{frug_bin}}.fna",
        reference=f"{ERWREFDIR}/{{frug_ref}}.genomic.gz",
    output:
        hits=f"{FRUGDATA}/anib/panel/{{frug_bin}}__vs__{{frug_ref}}.tsv.gz",
    params:
        evalue=FRUG_ANIB["evalue"],
        timeout=FRUG_ANIB["timeout_seconds"],
    log:
        f"{LOGS}/frugivore_bins/anib_{{frug_bin}}__vs__{{frug_ref}}.log",
    benchmark:
        f"{BENCH}/frugivore_bins/anib_{{frug_bin}}__vs__{{frug_ref}}.tsv"
    threads: FRUG["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/{wildcards.frug_bin}__{wildcards.frug_ref}.db
        rm -rf "$work"; mkdir -p "$work"
        zcat {input.reference} > "$work/ref.fna"
        makeblastdb -in "$work/ref.fna" -dbtype nucl -out "$work/ref" > /dev/null
        timeout {params.timeout} blastn -task blastn -query {input.frags} -db "$work/ref" \
            -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore' \
            -dust no -evalue {params.evalue} -max_target_seqs 1 -xdrop_gap_final 150 \
            -penalty -1 -reward 1 -gapopen 5 -gapextend 2 -num_threads {threads} \
            | gzip -c > {output.hits}
        rm -rf "$work"
        echo "hsps: $(zcat {output.hits} | wc -l)"
        """


rule frugivore_panel_anib:
    """ANIb of every selected bin against every reference of the panel."""
    input:
        hits=expand(
            f"{FRUGDATA}/anib/panel/{{frug_bin}}__vs__{{frug_ref}}.tsv.gz",
            frug_bin=FRUG_BIN_KEYS,
            frug_ref=FRUG_REFS,
        ),
        stats=expand(
            f"{FRUGDATA}/frags/{{frug_bin}}.frag_stats.tsv", frug_bin=FRUG_BIN_KEYS
        ),
    output:
        table=f"{RFRUG}/anib_bins_vs_panel.tsv",
    params:
        min_identity=FRUG_ANIB["min_identity"],
        min_coverage=FRUG_ANIB["min_coverage"],
    log:
        f"{LOGS}/frugivore_bins/panel_anib.log",
    script:
        "../scripts/frugivore_anib.py"


rule frugivore_bin_ams:
    """The twelve pinned ams proteins against one bin's contigs (tblastn)."""
    input:
        query=f"{ERWDATA}/ams_operon.faa",
        bin=lambda w: FRUG_BIN_FASTA[w.frug_bin],
    output:
        hits=f"{FRUGDATA}/ams/{{frug_bin}}.tsv",
    params:
        evalue=ERW_AMS_EVALUE,
        timeout=FRUG_ANIB["timeout_seconds"],
    log:
        f"{LOGS}/frugivore_bins/ams_{{frug_bin}}.log",
    benchmark:
        f"{BENCH}/frugivore_bins/ams_{{frug_bin}}.tsv"
    threads: FRUG["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/{wildcards.frug_bin}.db
        rm -rf "$work"; mkdir -p "$work"
        makeblastdb -in {input.bin} -dbtype nucl -out "$work/db" > /dev/null
        timeout {params.timeout} tblastn -query {input.query} -db "$work/db" \
            -outfmt '6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore' \
            -evalue {params.evalue} -num_threads {threads} -max_target_seqs 5 \
            -out {output.hits}
        rm -rf "$work"
        echo "hits: $(wc -l < {output.hits})"
        """


rule frugivore_erwiniaceae_bins_ani:
    """bat_erwiniaceae_bins_ani.tsv."""
    input:
        bins=f"{RFRUG}/bins_selected.tsv",
        anib=f"{RFRUG}/anib_bins_vs_panel.tsv",
        ams=expand(f"{FRUGDATA}/ams/{{frug_bin}}.tsv", frug_bin=FRUG_BIN_KEYS),
    output:
        table=f"{RFRUG}/bat_erwiniaceae_bins_ani.tsv",
    params:
        references=FRUG_REFS,
        amylovora_references=FRUG_AMYLOVORA,
        ams_genes=FRUG_AMS_GENES,
        ams_min_identity=ERWT["ams_min_identity"],
        ams_min_coverage=ERWT["ams_min_coverage"],
    log:
        f"{LOGS}/frugivore_bins/erwiniaceae_bins_ani.log",
    script:
        "../scripts/frugivore_erwiniaceae_table.py"


rule frugivore_fetch_lonsdalea:
    """One RefSeq Lonsdalea assembly, md5-checked against NCBI and sha256-pinned."""
    output:
        path=f"{FRUGDATA}/lonsdalea/{{frug_acc}}.fna.gz",
    params:
        url=lambda w: (
            f"{FRUG_LONSDALEA[w.frug_acc]['base_url']}/"
            f"{FRUG_LONSDALEA[w.frug_acc]['genomic_file']}"
        ),
        md5=lambda w: FRUG_LONSDALEA[w.frug_acc]["md5"],
        sha256=lambda w: FRUG_LONSDALEA[w.frug_acc]["sha256"],
        nbytes=lambda w: FRUG_LONSDALEA[w.frug_acc]["bytes"],
    log:
        f"{LOGS}/frugivore_bins/fetch_lonsdalea_{{frug_acc}}.log",
    resources:
        download_slots=1,
    conda:
        "../../envs/download.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p $(dirname {output.path})
        curl -fsSL --retry 3 --max-time 300 -o {output.path} "{params.url}"
        got=$(md5sum {output.path} | cut -d' ' -f1)
        if [ "$got" != "{params.md5}" ]; then
            echo "md5 mismatch for {wildcards.frug_acc}: $got" >&2
            exit 1
        fi
        got=$(sha256sum {output.path} | cut -d' ' -f1)
        if [ "$got" != "{params.sha256}" ]; then
            echo "sha256 mismatch for {wildcards.frug_acc}: $got" >&2
            exit 1
        fi
        size=$(stat -c %s {output.path})
        if [ "$size" != "{params.nbytes}" ]; then
            echo "size mismatch for {wildcards.frug_acc}: $size" >&2
            exit 1
        fi
        echo "ok {wildcards.frug_acc} $size bytes"
        """


rule frugivore_focus_vs_lonsdalea:
    """The focus bin's fragments against one RefSeq Lonsdalea assembly."""
    input:
        frags=f"{FRUGDATA}/frags/{FRUG_FOCUS_KEY}.fna",
        reference=f"{FRUGDATA}/lonsdalea/{{frug_acc}}.fna.gz",
    output:
        hits=f"{FRUGDATA}/anib/lonsdalea/{FRUG_FOCUS_KEY}__vs__{{frug_acc}}.tsv.gz",
    params:
        evalue=FRUG_ANIB["evalue"],
        timeout=FRUG_ANIB["timeout_seconds"],
    log:
        f"{LOGS}/frugivore_bins/anib_lonsdalea_{{frug_acc}}.log",
    benchmark:
        f"{BENCH}/frugivore_bins/anib_lonsdalea_{{frug_acc}}.tsv"
    threads: FRUG["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/{wildcards.frug_acc}.db
        rm -rf "$work"; mkdir -p "$work"
        zcat {input.reference} > "$work/ref.fna"
        makeblastdb -in "$work/ref.fna" -dbtype nucl -out "$work/ref" > /dev/null
        timeout {params.timeout} blastn -task blastn -query {input.frags} -db "$work/ref" \
            -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore' \
            -dust no -evalue {params.evalue} -max_target_seqs 1 -xdrop_gap_final 150 \
            -penalty -1 -reward 1 -gapopen 5 -gapextend 2 -num_threads {threads} \
            | gzip -c > {output.hits}
        rm -rf "$work"
        echo "hsps: $(zcat {output.hits} | wc -l)"
        """


rule frugivore_lonsdalea_anib:
    """ANIb of the focus bin against every RefSeq Lonsdalea assembly."""
    input:
        hits=expand(
            f"{FRUGDATA}/anib/lonsdalea/{FRUG_FOCUS_KEY}__vs__{{frug_acc}}.tsv.gz",
            frug_acc=sorted(FRUG_LONSDALEA),
        ),
        stats=f"{FRUGDATA}/frags/{FRUG_FOCUS_KEY}.frag_stats.tsv",
    output:
        table=f"{RFRUG}/anib_focus_vs_lonsdalea.tsv",
    params:
        min_identity=FRUG_ANIB["min_identity"],
        min_coverage=FRUG_ANIB["min_coverage"],
    log:
        f"{LOGS}/frugivore_bins/lonsdalea_anib.log",
    script:
        "../scripts/frugivore_anib.py"


rule frugivore_lonsdalea_bin:
    """bat_lonsdalea_bin.tsv."""
    input:
        bins=f"{RFRUG}/bins_selected.tsv",
        bin_fasta=FRUG_BIN_FASTA[FRUG_FOCUS_KEY],
        ams=f"{FRUGDATA}/ams/{FRUG_FOCUS_KEY}.tsv",
        anib=f"{RFRUG}/anib_focus_vs_lonsdalea.tsv",
        assemblies=FRUG["lonsdalea_assemblies"],
        samples=FRUG["samples_table"],
        kraken2=expand(
            f"{FRUG['reads_profile_dir'].rstrip('/')}/{{run}}/kraken2_main.report",
            run=FRUG_BATCH_RUNS,
        ),
        phibase_meta=(
            f"{FRUG['stage3f_dir'].rstrip('/')}/phibase/phibase_protein_meta.tsv"
        ),
        phibase_hits=(
            f"{FRUG['stage3f_dir'].rstrip('/')}/runs/{FRUG_FOCUS['run']}"
            "/phibase_genes/hits.tsv.gz"
        ),
    output:
        table=f"{RFRUG}/bat_lonsdalea_bin.tsv",
    params:
        run=FRUG_FOCUS["run"],
        bin_name=FRUG_FOCUS["bin"],
        batch=FRUG_FOCUS["batch"],
        kraken2_genus=FRUG_FOCUS["kraken2_genus"],
        kraken2_genus_taxid=FRUG_FOCUS["kraken2_genus_taxid"],
        ams_genes=FRUG_AMS_GENES,
        ams_min_identity=ERWT["ams_min_identity"],
        ams_min_coverage=ERWT["ams_min_coverage"],
        phibase_host_types=FRUG["phibase_host_types"],
        phibase_strong_identity=FRUG["phibase_strong_identity"],
    log:
        f"{LOGS}/frugivore_bins/lonsdalea_bin.log",
    script:
        "../scripts/frugivore_lonsdalea_table.py"


rule frugivore_fetch_reference:
    """One RefSeq file of a published L. populi genome, sha256-checked.

    The two secretion references are fetched here rather than through
    `erwiniaceae_fetch_reference`, so that adding one cannot change the Stage
    3n reference panel. The entries themselves are the same
    `erwiniaceae_references` of config/databases.yaml.
    """
    output:
        path=f"{FRUGDATA}/references/{{frug_sec_ref}}.{{frug_kind}}.gz",
    params:
        url=lambda w: (
            f"{ERW_REFS[w.frug_sec_ref]['base_url']}_"
            f"{ERW_REFS[w.frug_sec_ref][w.frug_kind]['suffix']}"
        ),
        sha256=lambda w: ERW_REFS[w.frug_sec_ref][w.frug_kind]["sha256"],
        nbytes=lambda w: ERW_REFS[w.frug_sec_ref][w.frug_kind]["bytes"],
    log:
        f"{LOGS}/frugivore_bins/fetch_{{frug_sec_ref}}.{{frug_kind}}.log",
    resources:
        download_slots=1,
    conda:
        "../../envs/download.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p $(dirname {output.path})
        curl -fsSL --retry 3 -o {output.path} "{params.url}"
        got=$(sha256sum {output.path} | cut -d' ' -f1)
        if [ "$got" != "{params.sha256}" ]; then
            echo "sha256 mismatch for {wildcards.frug_sec_ref} {wildcards.frug_kind}: $got" >&2
            exit 1
        fi
        size=$(stat -c %s {output.path})
        if [ "$size" != "{params.nbytes}" ]; then
            echo "size mismatch for {wildcards.frug_sec_ref} {wildcards.frug_kind}: $size" >&2
            exit 1
        fi
        echo "ok {wildcards.frug_sec_ref} {wildcards.frug_kind} $size bytes"
        """


rule frugivore_secretion_cds:
    """One row per CDS of a published L. populi genome."""
    input:
        gff=f"{FRUGDATA}/references/{{frug_sec_ref}}.gff.gz",
    output:
        table=f"{FRUGDATA}/secretion/{{frug_sec_ref}}_cds.tsv",
    log:
        f"{LOGS}/frugivore_bins/cds_{{frug_sec_ref}}.log",
    script:
        "../scripts/frugivore_cds_table.py"


rule frugivore_secretion_select:
    """The CDS of one reference that are secretion system components."""
    input:
        cds=f"{FRUGDATA}/secretion/{{frug_sec_ref}}_cds.tsv",
    output:
        table=f"{RFRUG}/secretion/{{frug_sec_ref}}_secretion.tsv",
    log:
        f"{LOGS}/frugivore_bins/select_secretion_{{frug_sec_ref}}.log",
    script:
        "../scripts/frugivore_select_secretion.py"


rule frugivore_secretion_proteins:
    """The protein sequences of those CDS."""
    input:
        table=f"{RFRUG}/secretion/{{frug_sec_ref}}_secretion.tsv",
        proteome=f"{FRUGDATA}/references/{{frug_sec_ref}}.protein.gz",
    output:
        faa=f"{FRUGDATA}/secretion/{{frug_sec_ref}}_secretion.faa",
    log:
        f"{LOGS}/frugivore_bins/secretion_proteins_{{frug_sec_ref}}.log",
    script:
        "../scripts/frugivore_extract_proteins.py"


rule frugivore_secretion_blast:
    """Those proteins against the focus bin's contigs (tblastn)."""
    input:
        query=f"{FRUGDATA}/secretion/{{frug_sec_ref}}_secretion.faa",
        bin=FRUG_BIN_FASTA[FRUG_FOCUS_KEY],
    output:
        hits=f"{FRUGDATA}/secretion/{{frug_sec_ref}}_vs_bin.tsv",
    params:
        evalue=FRUG_SEC["evalue"],
        timeout=FRUG_ANIB["timeout_seconds"],
    log:
        f"{LOGS}/frugivore_bins/secretion_blast_{{frug_sec_ref}}.log",
    benchmark:
        f"{BENCH}/frugivore_bins/secretion_blast_{{frug_sec_ref}}.tsv"
    threads: FRUG["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/{wildcards.frug_sec_ref}.db
        rm -rf "$work"; mkdir -p "$work"
        makeblastdb -in {input.bin} -dbtype nucl -out "$work/db" > /dev/null
        timeout {params.timeout} tblastn -query {input.query} -db "$work/db" \
            -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \
            -evalue {params.evalue} -max_target_seqs 50 -num_threads {threads} \
            -out {output.hits}
        rm -rf "$work"
        echo "hsps: $(wc -l < {output.hits})"
        """


rule frugivore_blank_mapping:
    """One blank extraction control's host-free reads against the focus bin."""
    input:
        bin=FRUG_BIN_FASTA[FRUG_FOCUS_KEY],
        r1=lambda w: (
            f"{FRUG['hostfree_dir'].rstrip('/')}/{FRUG_BLANKS[w.frug_blank]}"
            f"/{FRUG_BLANKS[w.frug_blank]}_hostfree_1.fastq.gz"
        ),
        r2=lambda w: (
            f"{FRUG['hostfree_dir'].rstrip('/')}/{FRUG_BLANKS[w.frug_blank]}"
            f"/{FRUG_BLANKS[w.frug_blank]}_hostfree_2.fastq.gz"
        ),
    output:
        bowtie2_log=f"{FRUGDATA}/blanks/{{frug_blank}}.bowtie2.log",
        flagstat=f"{FRUGDATA}/blanks/{{frug_blank}}.flagstat",
        idxstats=f"{FRUGDATA}/blanks/{{frug_blank}}.idxstats",
        mapq10=f"{FRUGDATA}/blanks/{{frug_blank}}.mapq10.txt",
    log:
        f"{LOGS}/frugivore_bins/blank_{{frug_blank}}.log",
    benchmark:
        f"{BENCH}/frugivore_bins/blank_{{frug_blank}}.tsv"
    threads: FRUG["threads"]
    conda:
        "../../envs/hostremoval.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.flagstat})/{wildcards.frug_blank}.work
        rm -rf "$work"; mkdir -p "$work"
        bowtie2-build --threads {threads} {input.bin} "$work/bin" > "$work/build.log" 2>&1
        bowtie2 -x "$work/bin" -1 {input.r1} -2 {input.r2} \
            --threads {threads} --no-unal 2> {output.bowtie2_log} \
            | samtools sort -@ 1 -o "$work/aln.bam" -
        samtools index "$work/aln.bam"
        samtools flagstat "$work/aln.bam" > {output.flagstat}
        samtools idxstats "$work/aln.bam" > {output.idxstats}
        samtools view -c -q 10 "$work/aln.bam" > {output.mapq10}
        rm -rf "$work"
        cat {output.bowtie2_log}
        """


rule frugivore_blank_summary:
    """Read counts of one blank control against the focus bin."""
    input:
        bowtie2_log=f"{FRUGDATA}/blanks/{{frug_blank}}.bowtie2.log",
        flagstat=f"{FRUGDATA}/blanks/{{frug_blank}}.flagstat",
        idxstats=f"{FRUGDATA}/blanks/{{frug_blank}}.idxstats",
        mapq10=f"{FRUGDATA}/blanks/{{frug_blank}}.mapq10.txt",
    output:
        summary=f"{RFRUG}/blanks/{{frug_blank}}.summary.tsv",
    log:
        f"{LOGS}/frugivore_bins/blank_summary_{{frug_blank}}.log",
    script:
        "../scripts/frugivore_blank_summary.py"


rule frugivore_lonsdalea_secretion:
    """bat_lonsdalea_secretion.tsv."""
    input:
        bins=f"{RFRUG}/bins_selected.tsv",
        anib=f"{RFRUG}/anib_focus_vs_lonsdalea.tsv",
        selected=expand(
            f"{RFRUG}/secretion/{{frug_sec_ref}}_secretion.tsv",
            frug_sec_ref=FRUG_SEC["references"],
        ),
        blast=expand(
            f"{FRUGDATA}/secretion/{{frug_sec_ref}}_vs_bin.tsv",
            frug_sec_ref=FRUG_SEC["references"],
        ),
        blanks=expand(
            f"{RFRUG}/blanks/{{frug_blank}}.summary.tsv", frug_blank=list(FRUG_BLANKS)
        ),
    output:
        table=f"{RFRUG}/bat_lonsdalea_secretion.tsv",
    params:
        references=FRUG_SEC["references"],
        reference_labels=FRUG_SEC["reference_labels"],
        reference_accessions=FRUG_SEC_ACCESSION,
        min_identity=FRUG_SEC["min_identity"],
        min_coverage=FRUG_SEC["min_coverage"],
        blanks=FRUG_SEC["blanks"],
        run=FRUG_FOCUS["run"],
        bin_name=FRUG_FOCUS["bin"],
    log:
        f"{LOGS}/frugivore_bins/lonsdalea_secretion.log",
    script:
        "../scripts/frugivore_secretion_table.py"


rule frugivore_bins:
    input:
        rules.frugivore_erwiniaceae_bins_ani.output,
        rules.frugivore_lonsdalea_bin.output,
        rules.frugivore_lonsdalea_secretion.output,

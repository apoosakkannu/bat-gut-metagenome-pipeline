"""Stage 3n: the Erwiniaceae contigs behind the high-confidence plant pathogen
call, against Erwiniaceae reference genomes.

Stage 3f's contig route and the Stage 3g cascade left one high-confidence plant
pathogen, Erwinia amylovora, resting on 39 contigs from eight Nathusius' bat
samples - but not one of those contigs is called E. amylovora by Kraken2. This
stage asks what they are instead, using only the public reference genomes.

It reports three things for those contigs:

* the nearest Erwiniaceae reference genome and the percent identity to it
  (blastn, identity weighted by aligned length, with contig coverage);
* which amylovoran biosynthesis (ams) genes are present, and in what order -
  amylovoran is the exopolysaccharide E. amylovora needs for fire blight, so
  an intact ams operon is the claim this stage has to be able to refute;
* a maximum-likelihood tree (MAFFT, IQ-TREE, ultrafast bootstrap and SH-aLRT)
  of the genes the contigs share with E. amylovora through PHI-base.

A "shared gene" is one PHI-base E. amylovora protein that a contig gene call
hits at or above erwiniaceae.thresholds.phibase_min_identity in the Stage 3f
blastp. That protein is the orthogroup label: every reference contributes its
best blastp hit to it, every contig its own gene call. Contigs are short, so
occupancy is reported per taxon and a second tree is built from the contigs
that carry at least erwiniaceae.tree.min_shared_genes of them.

metaWRAP bins are read from erwiniaceae.bin_dirs when they exist. Stage 3m is
still running for the bat samples, so a missing folder is not an error: the
bin columns are empty until it finishes and the stage is re-run.

Target: `erwiniaceae_comparison`.
"""

import csv

import yaml

ERW = config["erwiniaceae"]
ERWT = ERW["thresholds"]
ERWTREE = ERW["tree"]
RERW = f"{RESULTS}/erwiniaceae"
ERWDATA = f"{config['paths']['data_dir'].rstrip('/')}/erwiniaceae"
ERWREFDIR = f"{ERWDATA}/references"

with open(DATABASES_FILE) as _handle:
    ERW_REFS = yaml.safe_load(_handle)["erwiniaceae_references"]

_unknown = [r for r in ERW["references"] if r not in ERW_REFS]
if _unknown:
    raise WorkflowError(
        f"erwiniaceae.references not in {DATABASES_FILE}: {_unknown}"
    )
for _key in ("amylovora_label",):
    if ERW[_key] not in ERW["references"]:
        raise WorkflowError(
            f"erwiniaceae.{_key} {ERW[_key]!r} is not in erwiniaceae.references"
        )
if ERW["ams_operon"]["reference"] not in ERW["references"]:
    raise WorkflowError(
        "erwiniaceae.ams_operon.reference is not in erwiniaceae.references"
    )

ERW_LABELS = ERW["references"]

# The runs that carry the contigs of the call. Read here so the whole-assembly
# ams scan can be one job per run.
with open(ERW["per_sample_table"], newline="") as _handle:
    _reader = csv.DictReader(_handle, delimiter="\t")
    ERW_RUNS = sorted(
        {
            row["sample_run"]
            for row in _reader
            if row["pathogen_species"] == ERW["pathogen_species"]
        }
    )
if not ERW_RUNS:
    raise WorkflowError(
        f"no {ERW['pathogen_species']!r} rows in {ERW['per_sample_table']}"
    )
ERW_KINDS = {"genomic": "fna", "protein": "faa", "gff": "gff"}


def erw_reference(label, kind):
    return f"{ERWREFDIR}/{label}.{kind}.gz"


# Labels `erwiniaceae_fetch_reference` may fetch into the shared reference folder: the comparison panel plus the
# Stage 3n ANI panel of frugivore_bins, which may name a genome the comparison does not use (P. stewartii). Only
# ERW_LABELS enters the comparison itself, so a genome added for ANI cannot move a comparison result.
ERW_FETCH_LABELS = sorted(set(ERW_LABELS) | set(config["frugivore_bins"]["ani_references"]))


wildcard_constraints:
    erw_label="|".join(ERW_FETCH_LABELS),
    erw_kind="|".join(ERW_KINDS),


rule erwiniaceae_fetch_reference:
    """One RefSeq file of one reference, verified against its recorded sha256."""
    output:
        path=f"{ERWREFDIR}/{{erw_label}}.{{erw_kind}}.gz",
    params:
        url=lambda w: (
            f"{ERW_REFS[w.erw_label]['base_url']}_"
            f"{ERW_REFS[w.erw_label][w.erw_kind]['suffix']}"
        ),
        sha256=lambda w: ERW_REFS[w.erw_label][w.erw_kind]["sha256"],
        nbytes=lambda w: ERW_REFS[w.erw_label][w.erw_kind]["bytes"],
        sequences=lambda w: ERW_REFS[w.erw_label][w.erw_kind].get("sequences", ""),
    log:
        f"{LOGS}/erwiniaceae/fetch_{{erw_label}}.{{erw_kind}}.log",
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
            echo "sha256 mismatch for {wildcards.erw_label} {wildcards.erw_kind}: $got" >&2
            exit 1
        fi
        size=$(stat -c %s {output.path})
        if [ "$size" != "{params.nbytes}" ]; then
            echo "size mismatch for {wildcards.erw_label} {wildcards.erw_kind}: $size" >&2
            exit 1
        fi
        want="{params.sequences}"
        if [ -n "$want" ]; then
            n=$(zcat {output.path} | grep -c '^>')
            if [ "$n" != "$want" ]; then
                echo "sequence count for {wildcards.erw_label}: $n (want $want)" >&2
                exit 1
            fi
        fi
        echo "ok {wildcards.erw_label} {wildcards.erw_kind} $size bytes"
        """


rule erwiniaceae_contig_set:
    """The contigs of the call, their gene calls and any bin that carries them."""
    input:
        per_sample=ERW["per_sample_table"],
    output:
        contigs=f"{RERW}/contigs.tsv",
        fna=f"{ERWDATA}/contigs.fna",
        faa=f"{ERWDATA}/contigs.faa",
        genes=f"{RERW}/contig_genes.tsv",
    params:
        pathogen_species=ERW["pathogen_species"],
        stage3c_dir=ERW["stage3c_dir"],
        bin_dirs=ERW["bin_dirs"],
    log:
        f"{LOGS}/erwiniaceae/contig_set.log",
    benchmark:
        f"{BENCH}/erwiniaceae/contig_set.tsv"
    script:
        "../scripts/erwiniaceae_contig_set.py"


rule erwiniaceae_contig_blast:
    """Every contig against one reference genome (megablast)."""
    input:
        contigs=f"{ERWDATA}/contigs.fna",
        reference=f"{ERWREFDIR}/{{erw_label}}.genomic.gz",
    output:
        hits=f"{ERWDATA}/blastn/{{erw_label}}.tsv",
    params:
        evalue=ERWT["contig_evalue"],
        min_hsp=ERWT["contig_min_hsp_bp"],
    log:
        f"{LOGS}/erwiniaceae/blastn_{{erw_label}}.log",
    benchmark:
        f"{BENCH}/erwiniaceae/blastn_{{erw_label}}.tsv"
    threads: ERW["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/{wildcards.erw_label}.db
        mkdir -p "$work"
        zcat {input.reference} > "$work/ref.fna"
        makeblastdb -in "$work/ref.fna" -dbtype nucl -out "$work/ref" > /dev/null
        blastn -task megablast -query {input.contigs} -db "$work/ref" \
            -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen' \
            -evalue {params.evalue} -num_threads {threads} -max_target_seqs 50 \
            | awk -F'\t' '$4 >= {params.min_hsp}' > {output.hits}
        rm -rf "$work"
        echo "hsps: $(wc -l < {output.hits})"
        """


rule erwiniaceae_nearest_reference:
    """Per contig: the nearest reference genome, its identity and coverage."""
    input:
        contigs=f"{RERW}/contigs.tsv",
        hits=expand(f"{ERWDATA}/blastn/{{erw_label}}.tsv", erw_label=ERW_LABELS),
    output:
        nearest=f"{RERW}/contig_nearest_reference.tsv",
        matrix=f"{RERW}/contig_reference_identity.tsv",
    params:
        labels=ERW_LABELS,
        references=ERW_REFS,
        min_aligned_bp=ERWT["contig_min_aligned_bp"],
    log:
        f"{LOGS}/erwiniaceae/nearest_reference.log",
    benchmark:
        f"{BENCH}/erwiniaceae/nearest_reference.tsv"
    script:
        "../scripts/erwiniaceae_nearest_reference.py"


rule erwiniaceae_shared_gene_set:
    """Contig genes whose Stage 3f PHI-base hit is an E. amylovora protein."""
    input:
        contigs=f"{RERW}/contigs.tsv",
        genes=f"{RERW}/contig_genes.tsv",
        faa=f"{ERWDATA}/contigs.faa",
        phibase_fasta=PHIBASE_FASTA,
    output:
        shared=f"{RERW}/shared_genes.tsv",
        queries=f"{ERWDATA}/shared_gene_queries.faa",
        contig_proteins=f"{ERWDATA}/shared_gene_contig_proteins.faa",
    params:
        stage3f_dir=ERW["stage3f_dir"],
        min_identity=ERWT["phibase_min_identity"],
    log:
        f"{LOGS}/erwiniaceae/shared_gene_set.log",
    benchmark:
        f"{BENCH}/erwiniaceae/shared_gene_set.tsv"
    script:
        "../scripts/erwiniaceae_shared_gene_set.py"


rule erwiniaceae_reference_orthologs:
    """Best hit of each shared-gene query in one reference proteome."""
    input:
        queries=f"{ERWDATA}/shared_gene_queries.faa",
        proteome=f"{ERWREFDIR}/{{erw_label}}.protein.gz",
    output:
        hits=f"{ERWDATA}/blastp/{{erw_label}}.tsv",
    params:
        evalue=ERWT["ortholog_evalue"],
        min_identity=ERWT["ortholog_min_identity"],
    log:
        f"{LOGS}/erwiniaceae/blastp_{{erw_label}}.log",
    benchmark:
        f"{BENCH}/erwiniaceae/blastp_{{erw_label}}.tsv"
    threads: ERW["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/{wildcards.erw_label}.db
        mkdir -p "$work"
        zcat {input.proteome} > "$work/ref.faa"
        makeblastdb -in "$work/ref.faa" -dbtype prot -out "$work/ref" > /dev/null
        blastp -query {input.queries} -db "$work/ref" \
            -outfmt '6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore' \
            -evalue {params.evalue} -num_threads {threads} \
            -max_target_seqs 5 -max_hsps 1 \
            | awk -F'\t' '$3 >= {params.min_identity}' > {output.hits}
        rm -rf "$work"
        echo "hits: $(wc -l < {output.hits})"
        """


rule erwiniaceae_ams_query:
    """The twelve pinned ams proteins, checked against the reference annotation."""
    input:
        proteome=lambda w: f"{ERWREFDIR}/{ERW['ams_operon']['reference']}.protein.gz",
        gff=lambda w: f"{ERWREFDIR}/{ERW['ams_operon']['reference']}.gff.gz",
    output:
        faa=f"{ERWDATA}/ams_operon.faa",
        order=f"{RERW}/ams_operon_reference.tsv",
    params:
        genes=ERW["ams_operon"]["genes"],
        reference=ERW["ams_operon"]["reference"],
    log:
        f"{LOGS}/erwiniaceae/ams_query.log",
    script:
        "../scripts/erwiniaceae_ams_query.py"


rule erwiniaceae_ams_contig_hits:
    """ams proteins against the contig gene calls (blastp)."""
    input:
        query=f"{ERWDATA}/ams_operon.faa",
        subject=f"{ERWDATA}/contigs.faa",
    output:
        hits=f"{ERWDATA}/ams/contigs.tsv",
    params:
        min_identity=ERWT["ams_min_identity"],
    log:
        f"{LOGS}/erwiniaceae/ams_contigs.log",
    threads: ERW["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/contigs.db
        mkdir -p "$work"
        makeblastdb -in {input.subject} -dbtype prot -out "$work/db" > /dev/null
        blastp -query {input.query} -db "$work/db" \
            -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \
            -evalue 1e-5 -num_threads {threads} -max_target_seqs 2000 -max_hsps 1 \
            | awk -F'\t' '$3 >= {params.min_identity}' > {output.hits}
        rm -rf "$work"
        echo "hits: $(wc -l < {output.hits})"
        """


rule erwiniaceae_ams_reference_hits:
    """ams proteins against one reference proteome (blastp)."""
    input:
        query=f"{ERWDATA}/ams_operon.faa",
        proteome=f"{ERWREFDIR}/{{erw_label}}.protein.gz",
    output:
        hits=f"{ERWDATA}/ams/{{erw_label}}.tsv",
    params:
        min_identity=ERWT["ams_min_identity"],
    log:
        f"{LOGS}/erwiniaceae/ams_{{erw_label}}.log",
    threads: ERW["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/{wildcards.erw_label}.db
        mkdir -p "$work"
        zcat {input.proteome} > "$work/ref.faa"
        makeblastdb -in "$work/ref.faa" -dbtype prot -out "$work/db" > /dev/null
        blastp -query {input.query} -db "$work/db" \
            -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \
            -evalue 1e-5 -num_threads {threads} -max_target_seqs 50 -max_hsps 1 \
            | awk -F'\t' '$3 >= {params.min_identity}' > {output.hits}
        rm -rf "$work"
        echo "hits: $(wc -l < {output.hits})"
        """


rule erwiniaceae_ams_table:
    """ams presence and gene order, per contig and per reference."""
    input:
        order=f"{RERW}/ams_operon_reference.tsv",
        contigs=f"{RERW}/contigs.tsv",
        genes=f"{RERW}/contig_genes.tsv",
        contig_hits=f"{ERWDATA}/ams/contigs.tsv",
        reference_hits=expand(f"{ERWDATA}/ams/{{erw_label}}.tsv", erw_label=ERW_LABELS),
        reference_gffs=expand(f"{ERWREFDIR}/{{erw_label}}.gff.gz", erw_label=ERW_LABELS),
    output:
        contig_ams=f"{RERW}/ams_genes_per_contig.tsv",
        reference_ams=f"{RERW}/ams_genes_per_reference.tsv",
    params:
        labels=ERW_LABELS,
        references=ERW_REFS,
        min_coverage=ERWT["ams_min_coverage"],
    log:
        f"{LOGS}/erwiniaceae/ams_table.log",
    benchmark:
        f"{BENCH}/erwiniaceae/ams_table.tsv"
    script:
        "../scripts/erwiniaceae_ams_table.py"


rule erwiniaceae_gene_sets:
    """One unaligned FASTA per shared gene: every contig and reference that has it."""
    input:
        shared=f"{RERW}/shared_genes.tsv",
        contig_proteins=f"{ERWDATA}/shared_gene_contig_proteins.faa",
        queries=f"{ERWDATA}/shared_gene_queries.faa",
        hits=expand(f"{ERWDATA}/blastp/{{erw_label}}.tsv", erw_label=ERW_LABELS),
        proteomes=expand(f"{ERWREFDIR}/{{erw_label}}.protein.gz", erw_label=ERW_LABELS),
    output:
        genes=directory(f"{ERWDATA}/genes"),
        table=f"{RERW}/shared_gene_orthologs.tsv",
        occupancy=f"{RERW}/shared_gene_occupancy.tsv",
    params:
        labels=ERW_LABELS,
        min_identity=ERWT["ortholog_min_identity"],
        min_coverage=ERWT["ortholog_min_coverage"],
        min_taxa=ERWTREE["min_taxa_per_gene"],
    log:
        f"{LOGS}/erwiniaceae/gene_sets.log",
    benchmark:
        f"{BENCH}/erwiniaceae/gene_sets.tsv"
    script:
        "../scripts/erwiniaceae_gene_sets.py"


rule erwiniaceae_align:
    """MAFFT on every shared gene."""
    input:
        genes=f"{ERWDATA}/genes",
        occupancy=f"{RERW}/shared_gene_occupancy.tsv",
    output:
        alignments=directory(f"{ERWDATA}/alignments"),
    params:
        options=ERWTREE["mafft_options"],
    log:
        f"{LOGS}/erwiniaceae/mafft.log",
    benchmark:
        f"{BENCH}/erwiniaceae/mafft.tsv"
    threads: ERW["threads"]
    conda:
        "../../envs/mafft.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p {output.alignments}
        n=0
        for f in {input.genes}/*.faa; do
            [ -e "$f" ] || continue
            base=$(echo "$f" | sed 's#.*/##; s#\.faa$##')
            mafft {params.options} --thread {threads} "$f" \
                > {output.alignments}/"$base".aln.faa 2>> {log}.mafft
            n=$((n + 1))
        done
        echo "aligned genes: $n"
        """


rule erwiniaceae_supermatrix:
    """Concatenate the alignments into a partitioned supermatrix."""
    input:
        alignments=f"{ERWDATA}/alignments",
        occupancy=f"{RERW}/shared_gene_occupancy.tsv",
        nearest=f"{RERW}/contig_nearest_reference.tsv",
    output:
        all_fasta=f"{ERWDATA}/supermatrix.all.faa",
        all_partitions=f"{ERWDATA}/supermatrix.all.partitions.txt",
        core_fasta=f"{ERWDATA}/supermatrix.core.faa",
        core_partitions=f"{ERWDATA}/supermatrix.core.partitions.txt",
        occupancy=f"{RERW}/supermatrix_occupancy.tsv",
    params:
        labels=ERW_LABELS,
        references=ERW_REFS,
        min_shared_genes=ERWTREE["min_shared_genes"],
    log:
        f"{LOGS}/erwiniaceae/supermatrix.log",
    benchmark:
        f"{BENCH}/erwiniaceae/supermatrix.tsv"
    script:
        "../scripts/erwiniaceae_supermatrix.py"


rule erwiniaceae_tree:
    """IQ-TREE on one supermatrix: ModelFinder, ultrafast bootstrap, SH-aLRT."""
    input:
        fasta=f"{ERWDATA}/supermatrix.{{matrix}}.faa",
        partitions=f"{ERWDATA}/supermatrix.{{matrix}}.partitions.txt",
    output:
        treefile=f"{RERW}/tree/erwiniaceae.{{matrix}}.treefile",
        iqtree=f"{RERW}/tree/erwiniaceae.{{matrix}}.iqtree",
        contree=f"{RERW}/tree/erwiniaceae.{{matrix}}.contree",
    params:
        prefix=lambda w, output: output.treefile[: -len(".treefile")],
        model=ERWTREE["model"],
        boot=ERWTREE["ultrafast_bootstrap"],
        alrt=ERWTREE["alrt"],
        seed=ERWTREE["seed"],
    log:
        f"{LOGS}/erwiniaceae/iqtree_{{matrix}}.log",
    benchmark:
        f"{BENCH}/erwiniaceae/iqtree_{{matrix}}.tsv"
    threads: ERW["threads"]
    conda:
        "../../envs/iqtree.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p $(dirname {params.prefix})
        iqtree2 -s {input.fasta} -p {input.partitions} -m {params.model} \
            -B {params.boot} -alrt {params.alrt} -T {threads} \
            -seed {params.seed} -pre {params.prefix} -redo
        """


rule erwiniaceae_ams_sample_scan:
    """The ams proteins against every gene call of one sample, not just our contigs.

    The 39 contigs are a thin slice of any one genome, so their lack of ams
    genes on its own proves little. This scan asks the stronger question: does
    the amylovoran cluster appear anywhere in the samples that carry them?
    """
    input:
        query=f"{ERWDATA}/ams_operon.faa",
    output:
        hits=f"{ERWDATA}/ams_scan/{{run}}.tsv",
    params:
        faa=lambda w: (
            f"{ERW['stage3c_dir'].rstrip('/')}/out/{w.run}/genes/{w.run}.faa"
        ),
        min_identity=ERWT["ams_min_identity"],
    log:
        f"{LOGS}/erwiniaceae/ams_scan_{{run}}.log",
    benchmark:
        f"{BENCH}/erwiniaceae/ams_scan_{{run}}.tsv"
    threads: ERW["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        work=$(dirname {output.hits})/{wildcards.run}.db
        mkdir -p "$work"
        makeblastdb -in {params.faa} -dbtype prot -out "$work/db" > /dev/null
        blastp -query {input.query} -db "$work/db" \
            -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \
            -evalue 1e-5 -num_threads {threads} -max_target_seqs 50 -max_hsps 1 \
            | awk -F'\t' '$3 >= {params.min_identity}' > {output.hits}
        rm -rf "$work"
        echo "hits: $(wc -l < {output.hits})"
        """


rule erwiniaceae_ams_sample_table:
    """Per sample: which ams genes occur anywhere in the assembly, and how close."""
    input:
        order=f"{RERW}/ams_operon_reference.tsv",
        contigs=f"{RERW}/contigs.tsv",
        hits=expand(f"{ERWDATA}/ams_scan/{{run}}.tsv", run=ERW_RUNS),
        reference_ams=f"{RERW}/ams_genes_per_reference.tsv",
    output:
        table=f"{RERW}/ams_genes_per_sample.tsv",
    params:
        runs=ERW_RUNS,
        min_coverage=ERWT["ams_min_coverage"],
    log:
        f"{LOGS}/erwiniaceae/ams_sample_table.log",
    benchmark:
        f"{BENCH}/erwiniaceae/ams_sample_table.tsv"
    script:
        "../scripts/erwiniaceae_ams_sample_table.py"


rule erwiniaceae_report:
    """One README tying the tables, the ams call and the trees together."""
    input:
        contigs=f"{RERW}/contigs.tsv",
        nearest=f"{RERW}/contig_nearest_reference.tsv",
        matrix=f"{RERW}/contig_reference_identity.tsv",
        shared=f"{RERW}/shared_genes.tsv",
        orthologs=f"{RERW}/shared_gene_orthologs.tsv",
        occupancy=f"{RERW}/supermatrix_occupancy.tsv",
        contig_ams=f"{RERW}/ams_genes_per_contig.tsv",
        reference_ams=f"{RERW}/ams_genes_per_reference.tsv",
        sample_ams=f"{RERW}/ams_genes_per_sample.tsv",
        ams_order=f"{RERW}/ams_operon_reference.tsv",
        trees=expand(f"{RERW}/tree/erwiniaceae.{{matrix}}.treefile", matrix=["all", "core"]),
        iqtree=expand(f"{RERW}/tree/erwiniaceae.{{matrix}}.iqtree", matrix=["all", "core"]),
    output:
        readme=f"{RERW}/README.md",
        stats=f"{RERW}/erwiniaceae_stats.json",
    params:
        labels=ERW_LABELS,
        references=ERW_REFS,
        thresholds=ERWT,
        tree=ERWTREE,
    log:
        f"{LOGS}/erwiniaceae/report.log",
    script:
        "../scripts/erwiniaceae_report.py"


rule erwiniaceae_comparison:
    input:
        rules.erwiniaceae_report.output,

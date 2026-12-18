"""Escherichia genome check, target `escherichia_check`.

One row per Escherichia bin of the Stage 3m analysis set (high and medium quality), with:

  * CheckM2 completeness and contamination, size and contigs as the binning tables report them;
  * the closest RefSeq reference genomes by skani ANI, over the reference panel of
    config/escherichia_references.tsv (every Escherichia species reference plus the four Shigella
    references, because GTDB places Shigella inside Escherichia), with the GTDB-Tk closest reference
    kept beside them;
  * the sequence type of the seven-gene Achtman scheme (mlst, `ecoli_achtman_4`), with the number of
    loci that were called, so a bin whose genes are not all present is visible as such;
  * the phylogroup (EzClermont, the in silico quadruplex);
  * the panel genes of config/escherichia_genes.tsv - eae, tir and the LEE genes, stx1, stx2, ipaH,
    elt, est, aggR, bfpA, papC, fimH, iucA, ibeA, kpsM - each with the identity and the query coverage
    of its best blastn hit.

Nothing is re-assembled or re-binned: the rule reads the existing bins and their CheckM2/GTDB-Tk record,
fetches the reference genomes from NCBI (md5 against the assembly's md5checksums.txt) and runs skani,
mlst, EzClermont and blastn on the bin FASTAs. The gene queries come from the Stage 3a abricate
nucleotide databases (VFDB and the E. coli virulence set), so no new sequence database is introduced.

Outputs in results/escherichia_check: escherichia_check.tsv (one row per bin), gene_hits.tsv (one row
per bin and gene, long form), ref_meta.tsv, skani.tsv, mlst.tsv, phylogroup.tsv and the README.
Run: snakemake escherichia_check --nolock --allowed-rules $(grep -o '^rule escherichia[a-z_]*'
workflow/rules/escherichia_check.smk | cut -d' ' -f2 | paste -sd,)
"""

ECK = config["escherichia_check"]
ECKW = f"{RESULTS}/escherichia_check"
ECK_SCRIPT = f"{workflow.basedir}/scripts/escherichia_check.py"
ECK_README = f"{workflow.basedir}/../docs/escherichia_check/README.md"
ECK_SETTINGS = json.dumps({k: v for k, v in ECK.items() if not isinstance(v, dict)}, separators=(",", ":"))
ECK_DBS = ",".join(f"{name}={as_db(path)}" for name, path in ECK["sequence_databases"].items())


rule escherichia_check_bins:
    """The Escherichia bins of the analysis set, with their CheckM2 and GTDB-Tk record."""
    input:
        # Paths, not rules.<rule>.output, so the rule reads the existing binning and funcgen tables.
        funcgen=ECK["funcgen_bins"],
        bins=f"{BINA}/all/bins.tsv",
        script=ECK_SCRIPT,
    output:
        listing=f"{ECKW}/bins.list",
        selected=f"{ECKW}/bins_selected.tsv",
    params:
        settings=ECK_SETTINGS,
        bin_dir=BINA,
    log:
        f"{LOGS}/escherichia_check/bins.log",
    shell:
        "python -I {input.script} bins {input.funcgen} {input.bins} {params.bin_dir} '{params.settings}' "
        "{output.listing} {output.selected} > {log} 2>&1"


rule escherichia_check_refs:
    """The RefSeq reference panel, md5-checked against each assembly's md5checksums.txt."""
    input:
        references=ECK["references"],
        script=ECK_SCRIPT,
    output:
        refs=directory(f"{ECKW}/refs"),
        meta=f"{ECKW}/ref_meta.tsv",
    params:
        cache=ECK["ref_cache"],
    log:
        f"{LOGS}/escherichia_check/refs.log",
    shell:
        "python -I {input.script} refs {input.references} '{params.cache}' {output.refs} {output.meta} "
        "> {log} 2>&1"


rule escherichia_check_skani:
    """skani over every bin x reference pair."""
    input:
        bins=rules.escherichia_check_bins.output.listing,
        meta=rules.escherichia_check_refs.output.meta,
        refs=rules.escherichia_check_refs.output.refs,
    output:
        f"{ECKW}/skani.tsv",
    params:
        args=ECK["skani_args"],
    threads: ECK["threads"]
    log:
        f"{LOGS}/escherichia_check/skani.log",
    benchmark:
        f"{BENCH}/escherichia_check/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} -o {output}; "
        "rm {output}.refs; skani --version) > {log} 2>&1"


rule escherichia_check_mlst:
    """Seven-gene Achtman scheme on each bin; a bin missing loci keeps the alleles it has."""
    input:
        bins=rules.escherichia_check_bins.output.listing,
        script=ECK_SCRIPT,
    output:
        raw=f"{ECKW}/mlst_raw.tsv",
        table=f"{ECKW}/mlst.tsv",
    params:
        scheme=ECK["mlst_scheme"],
        tmp=f"{ECKW}/mlst_tmp",
    threads: ECK["threads"]
    log:
        f"{LOGS}/escherichia_check/mlst.log",
    benchmark:
        f"{BENCH}/escherichia_check/mlst.tsv"
    conda:
        "../../envs/mlst.yaml"
    shell:
        # mlst unpacks every input into TMPDIR before blastn, so it gets a directory of its own.
        "(set -e; mlst --version; mkdir -p {params.tmp}; "
        "TMPDIR=$(realpath {params.tmp}) mlst --scheme {params.scheme} --threads {threads} "
        "$(cat {input.bins}) > {output.raw}; rm -rf {params.tmp}; "
        "python -I {input.script} mlst_table {output.raw} {output.table}) > {log} 2>&1"


rule escherichia_check_phylogroup:
    """EzClermont in silico quadruplex phylogroup per bin."""
    input:
        bins=rules.escherichia_check_bins.output.listing,
        script=ECK_SCRIPT,
    output:
        raw=f"{ECKW}/phylogroup_raw.tsv",
        table=f"{ECKW}/phylogroup.tsv",
    log:
        f"{LOGS}/escherichia_check/phylogroup.log",
    benchmark:
        f"{BENCH}/escherichia_check/phylogroup.tsv"
    conda:
        "../../envs/ezclermont.yaml"
    shell:
        "(set -e; ezclermont --version; : > {output.raw}; "
        "while read -r fasta; do label=$(basename $(dirname $(dirname $fasta)))__$(basename $fasta .fa); "
        "ezclermont \"$fasta\" --experiment_name \"$label\" >> {output.raw} || true; done < {input.bins}; "
        "python -I {input.script} phylogroup_table {output.raw} {output.table}) > {log} 2>&1"


rule escherichia_check_queries:
    """The panel query sequences, pulled out of the Stage 3a abricate databases by gene symbol."""
    input:
        genes=ECK["genes"],
        databases=[as_db(p) for p in ECK["sequence_databases"].values()],
        script=ECK_SCRIPT,
    output:
        fasta=f"{ECKW}/queries.fna",
        meta=f"{ECKW}/query_meta.tsv",
    params:
        databases=ECK_DBS,
    log:
        f"{LOGS}/escherichia_check/queries.log",
    shell:
        "python -I {input.script} queries {input.genes} '{params.databases}' {output.fasta} {output.meta} "
        "> {log} 2>&1"


rule escherichia_check_genes:
    """blastn of every panel query against each bin; best hit per bin and gene."""
    input:
        queries=rules.escherichia_check_queries.output.fasta,
        meta=rules.escherichia_check_queries.output.meta,
        bins=rules.escherichia_check_bins.output.listing,
        script=ECK_SCRIPT,
    output:
        f"{ECKW}/gene_hits.tsv",
    params:
        settings=ECK_SETTINGS,
        tmp=f"{ECKW}/genes_tmp",
    threads: ECK["threads"]
    log:
        f"{LOGS}/escherichia_check/genes.log",
    benchmark:
        f"{BENCH}/escherichia_check/genes.tsv"
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastn -version; python -I {input.script} genes {input.queries} {input.meta} {input.bins} "
        "$(command -v blastn) $(command -v makeblastdb) {threads} '{params.settings}' {params.tmp} {output}; "
        "rm -rf {params.tmp}) > {log} 2>&1"


rule escherichia_check_table:
    """The comparison table: one row per bin, plus the long per-gene table."""
    input:
        selected=rules.escherichia_check_bins.output.selected,
        skani=rules.escherichia_check_skani.output,
        meta=rules.escherichia_check_refs.output.meta,
        mlst=rules.escherichia_check_mlst.output.table,
        phylogroup=rules.escherichia_check_phylogroup.output.table,
        genes=rules.escherichia_check_genes.output,
        gene_table=ECK["genes"],
        script=ECK_SCRIPT,
        readme=ECK_README,
    output:
        table=f"{ECKW}/escherichia_check.tsv",
        long=f"{ECKW}/escherichia_check_genes_long.tsv",
        readme=f"{ECKW}/README.md",
    params:
        settings=ECK_SETTINGS,
    log:
        f"{LOGS}/escherichia_check/table.log",
    shell:
        "(set -e; python -I {input.script} table {input.selected} {input.skani} {input.meta} {input.mlst} "
        "{input.phylogroup} {input.genes} {input.gene_table} '{params.settings}' {output.table} {output.long}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule escherichia_check:
    """Target: the Escherichia bin comparison table."""
    input:
        rules.escherichia_check_table.output,

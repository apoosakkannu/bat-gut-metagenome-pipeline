"""Escherichia pathotype comparison, target `escherichia_pathotype`.

A deeper comparison of the five Escherichia coli bins and the Escherichia marmotae bin of the Stage 3m
analysis set than `escherichia_check` makes, against a panel of characterised reference genomes pinned by
RefSeq accession in config/escherichia_pathotype_references.tsv: representative strains of the
enteropathogenic, enterohaemorrhagic/Shiga-toxigenic, enterotoxigenic, enteroaggregative, enteroinvasive,
uropathogenic, avian-pathogenic and neonatal-meningitis types, commensal and laboratory strains, a
phylogroup-spanning subset of the ECOR collection, the four Shigella species, the other Escherichia species
references and the E. marmotae genomes, the four human bloodstream isolates of PRJEB108305 among them.

Per bin the run reports:

  * the ANI against every panel genome (skani), long form and as a matrix;
  * its place on a core-gene tree: pyrodigal proteins, single-copy orthologues against the seed proteome
    (DIAMOND), MAFFT per gene, a concatenated supermatrix, FastTree, and IQ-TREE as a separate target;
  * the serotype from the O and H antigen loci (the EcOH database bundled with abricate);
  * the intimin subtype of eae where eae is present, by the 3' variable region of the coding sequence
    against the eae alleles of the intimin-typed panel references (config/escherichia_pathotype_intimin.tsv);
  * the LEE insertion site: the tRNA locus (selC, pheU, pheV) found on the LEE-carrying contig and its
    distance from the LEE span;
  * the ColV plasmid markers iss, iutA, hlyF, ompT, iroN, cvaC and sitA, the urinary markers fyuA, irp2,
    sfa, afa, hlyA and cnf1, and the enteroaggregative markers aaiC, aatA, pic and sat, beside the LEE and
    pathotype genes of config/escherichia_genes.tsv.

Every panel genome goes through the same serotype, intimin, marker and tree steps as the bins, so the panel
is its own control: a published serotype that the pipeline reproduces, or an EHEC reference whose intimin
subtype comes back as the subtype it was pinned for, says the method works on this data.

Nothing is re-assembled or re-binned. The bins and their selection come from the existing
`escherichia_check` tables (paths, not rules, so the DAG does not pull their producers in). Reference
assemblies are fetched from NCBI and md5-checked against each assembly's md5checksums.txt; the one query
sequence with no gene-name annotation anywhere in the panel or the abricate databases (hlyF) is pinned by
nucleotide accession and range.

Settings `escherichia_pathotype:` in config/config.yaml. README: docs/escherichia_pathotype/README.md.
Targets: `escherichia_pathotype` (tables and figure) and `escherichia_pathotype_iqtree`.
Run: snakemake escherichia_pathotype --nolock --allowed-rules $(grep -o '^rule escherichia_pathotype[a-z_]*' \
  workflow/rules/escherichia_pathotype.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

EPT = config["escherichia_pathotype"]
EPTW = f"{RESULTS}/escherichia_pathotype"
EPTD = f"{EPTW}/work"
EPT_SCRIPT = f"{workflow.basedir}/scripts/escherichia_pathotype.py"
EPT_README = f"{workflow.basedir}/../docs/escherichia_pathotype/README.md"
EPT_SETTINGS = json.dumps({k: v for k, v in EPT.items() if not isinstance(v, dict)},
                          separators=(",", ":"))
EPT_FIGURE_SETTINGS = json.dumps({"figure": EPT["figure"]}, separators=(",", ":"))
EPT_DBS = ",".join(f"{name}={as_db(path)}" for name, path in EPT["sequence_databases"].items())
EPT_GENE_TABLES = ",".join(EPT["gene_tables"])
EPT_NICE = f"nice -n {EPT['nice']}"
# The four query sets that go through the same blastn rule; the mode selects how the hits are reduced.
EPT_MODES = {"markers": "markers", "serotype": "serotype", "intimin": "intimin", "site": "site"}


rule escherichia_pathotype_refs:
    """The panel assemblies, md5-checked against each assembly's md5checksums.txt."""
    input:
        references=EPT["references"],
        script=EPT_SCRIPT,
    output:
        refs=directory(f"{EPTD}/refs"),
        meta=f"{EPTW}/ref_meta.tsv",
    params:
        cache=EPT["ref_cache"],
    log:
        f"{LOGS}/escherichia_pathotype/refs.log",
    shell:
        "{EPT_NICE} python -I {input.script} refs {input.references} '{params.cache}' {output.refs} "
        "{output.meta} genomic > {log} 2>&1"


rule escherichia_pathotype_cds:
    """Coding sequences of the references a query is cut from: the intimin-typed strains."""
    input:
        intimin=EPT["intimin"],
        references=EPT["references"],
        refs=rules.escherichia_pathotype_refs.output.refs,
        script=EPT_SCRIPT,
    output:
        meta=f"{EPTW}/ref_meta_cds.tsv",
        marker=touch(f"{EPTD}/cds.done"),
    params:
        cache=EPT["ref_cache"],
        subset=f"{EPTD}/cds_references.tsv",
    log:
        f"{LOGS}/escherichia_pathotype/cds.log",
    shell:
        "(set -e; head -1 {input.references} > {params.subset}; "
        "tail -n +2 {input.intimin} | cut -f2 | sort -u | while read -r acc; do "
        "  awk -F'\\t' -v a=\"$acc\" '$1 == a' {input.references} >> {params.subset}; done; "
        "{EPT_NICE} python -I {input.script} refs {params.subset} '{params.cache}' {input.refs} "
        "{output.meta} cds) > {log} 2>&1"


rule escherichia_pathotype_gff:
    """The annotation of the LEE insertion-site reference, so the tRNA loci can be cut out by name."""
    input:
        references=EPT["references"],
        refs=rules.escherichia_pathotype_refs.output.refs,
        script=EPT_SCRIPT,
    output:
        meta=f"{EPTW}/ref_meta_gff.tsv",
        marker=touch(f"{EPTD}/gff.done"),
    params:
        cache=EPT["ref_cache"],
        subset=f"{EPTD}/gff_references.tsv",
        accession=EPT["lee_site_reference"],
    log:
        f"{LOGS}/escherichia_pathotype/gff.log",
    shell:
        "(set -e; head -1 {input.references} > {params.subset}; "
        "awk -F'\\t' -v a='{params.accession}' '$1 == a' {input.references} >> {params.subset}; "
        "{EPT_NICE} python -I {input.script} refs {params.subset} '{params.cache}' {input.refs} "
        "{output.meta} gff) > {log} 2>&1"


rule escherichia_pathotype_genomes:
    """One row per genome that enters the comparison: the bins and the panel."""
    input:
        # A path, not rules.<rule>.output: the bin selection of escherichia_check is read as it stands.
        bins=EPT["bins_list"],
        meta=rules.escherichia_pathotype_refs.output.meta,
        refs=rules.escherichia_pathotype_refs.output.refs,
        script=EPT_SCRIPT,
    output:
        table=f"{EPTW}/genomes.tsv",
        listing=f"{EPTD}/genomes.list",
    log:
        f"{LOGS}/escherichia_pathotype/genomes.log",
    shell:
        "{EPT_NICE} python -I {input.script} genomes {input.bins} {input.meta} {input.refs} "
        "{output.table} {output.listing} > {log} 2>&1"


rule escherichia_pathotype_skani:
    """skani over every bin x panel-genome pair."""
    input:
        bins=EPT["bins_list"],
        meta=rules.escherichia_pathotype_refs.output.meta,
        refs=rules.escherichia_pathotype_refs.output.refs,
    output:
        f"{EPTD}/skani.tsv",
    params:
        args=EPT["skani_args"],
    threads: EPT["threads"]
    log:
        f"{LOGS}/escherichia_pathotype/skani.log",
    benchmark:
        f"{BENCH}/escherichia_pathotype/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f1 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "{EPT_NICE} skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} "
        "-o {output}; rm {output}.refs; skani --version) > {log} 2>&1"


rule escherichia_pathotype_ani:
    """The ANI table: every bin against every panel genome, long form and as a matrix."""
    input:
        skani=rules.escherichia_pathotype_skani.output,
        genomes=rules.escherichia_pathotype_genomes.output.table,
        bins=EPT["bins_list"],
        meta=rules.escherichia_pathotype_refs.output.meta,
        script=EPT_SCRIPT,
    output:
        table=f"{EPTW}/ani.tsv",
        matrix=f"{EPTW}/ani_matrix.tsv",
    log:
        f"{LOGS}/escherichia_pathotype/ani.log",
    shell:
        "{EPT_NICE} python -I {input.script} ani {input.skani} {input.genomes} {input.bins} {input.meta} "
        "{output.table} {output.matrix} > {log} 2>&1"


rule escherichia_pathotype_ecoh_db:
    """The EcOH O and H antigen sequences bundled with abricate, copied out of the environment so the
    serotype queries do not depend on the environment path at query time."""
    output:
        sequences=f"{EPTD}/ecoh/sequences",
    log:
        f"{LOGS}/escherichia_pathotype/ecoh_db.log",
    conda:
        "../../envs/abricate.yaml"
    shell:
        "(set -e; abricate --version; mkdir -p $(dirname {output.sequences}); "
        "cp \"$CONDA_PREFIX/db/ecoh/sequences\" {output.sequences}; "
        "grep -c '>' {output.sequences}) > {log} 2>&1"


rule escherichia_pathotype_marker_queries:
    """Marker queries: the abricate databases, a panel assembly's coding sequences, or a pinned accession
    and range for the one gene that carries no gene-name annotation anywhere (hlyF)."""
    input:
        tables=EPT["gene_tables"],
        databases=[as_db(p) for p in EPT["sequence_databases"].values()],
        cds=rules.escherichia_pathotype_cds.output.marker,
        refs=rules.escherichia_pathotype_refs.output.refs,
        script=EPT_SCRIPT,
    output:
        fasta=f"{EPTD}/markers_queries.fna",
        meta=f"{EPTD}/markers_query_meta.tsv",
    params:
        databases=EPT_DBS,
        tables=EPT_GENE_TABLES,
    log:
        f"{LOGS}/escherichia_pathotype/marker_queries.log",
    shell:
        "{EPT_NICE} python -I {input.script} queries '{params.tables}' '{params.databases}' {input.refs} "
        "{output.fasta} {output.meta} > {log} 2>&1"


rule escherichia_pathotype_serotype_queries:
    """Serotype queries: every O and H antigen locus of the EcOH database."""
    input:
        table=EPT["ecoh_table"],
        sequences=rules.escherichia_pathotype_ecoh_db.output.sequences,
        refs=rules.escherichia_pathotype_refs.output.refs,
        script=EPT_SCRIPT,
    output:
        fasta=f"{EPTD}/serotype_queries.fna",
        meta=f"{EPTD}/serotype_query_meta.tsv",
    log:
        f"{LOGS}/escherichia_pathotype/serotype_queries.log",
    shell:
        "{EPT_NICE} python -I {input.script} queries {input.table} 'ecoh={input.sequences}' {input.refs} "
        "{output.fasta} {output.meta} > {log} 2>&1"


rule escherichia_pathotype_intimin_queries:
    """Intimin queries: the 3' variable region of eae of every intimin-typed panel reference."""
    input:
        intimin=EPT["intimin"],
        cds=rules.escherichia_pathotype_cds.output.marker,
        refs=rules.escherichia_pathotype_refs.output.refs,
        script=EPT_SCRIPT,
    output:
        fasta=f"{EPTD}/intimin_queries.fna",
        meta=f"{EPTD}/intimin_query_meta.tsv",
    params:
        variable_bp=EPT["intimin_variable_bp"],
    log:
        f"{LOGS}/escherichia_pathotype/intimin_queries.log",
    shell:
        "{EPT_NICE} python -I {input.script} intimin_queries {input.intimin} {input.refs} "
        "{params.variable_bp} {output.fasta} {output.meta} > {log} 2>&1"


rule escherichia_pathotype_site_queries:
    """Insertion-site queries: each LEE insertion-site tRNA locus with its flanks."""
    input:
        gff=rules.escherichia_pathotype_gff.output.marker,
        refs=rules.escherichia_pathotype_refs.output.refs,
        script=EPT_SCRIPT,
    output:
        fasta=f"{EPTD}/site_queries.fna",
        meta=f"{EPTD}/site_query_meta.tsv",
    params:
        sites=",".join(EPT["lee_sites"]),
        flank=EPT["lee_site_flank_bp"],
        accession=EPT["lee_site_reference"],
    log:
        f"{LOGS}/escherichia_pathotype/site_queries.log",
    shell:
        "{EPT_NICE} python -I {input.script} site_queries {input.refs}/{params.accession}.gff.gz "
        "{input.refs}/{params.accession}.fna '{params.sites}' {params.flank} {output.fasta} "
        "{output.meta} > {log} 2>&1"


rule escherichia_pathotype_blast:
    """blastn of one query set against every genome, bins and panel alike."""
    input:
        queries=f"{EPTD}/{{eptset}}_queries.fna",
        meta=f"{EPTD}/{{eptset}}_query_meta.tsv",
        genomes=rules.escherichia_pathotype_genomes.output.table,
        script=EPT_SCRIPT,
    output:
        f"{EPTD}/{{eptset}}_hits.tsv",
    params:
        settings=EPT_SETTINGS,
        mode=lambda w: EPT_MODES[w.eptset],
        tmp=f"{EPTD}/blast_{{eptset}}",
    wildcard_constraints:
        eptset="|".join(EPT_MODES),
    threads: EPT["threads"]
    log:
        f"{LOGS}/escherichia_pathotype/blast_{{eptset}}.log",
    benchmark:
        f"{BENCH}/escherichia_pathotype/blast_{{eptset}}.tsv"
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastn -version; {EPT_NICE} python -I {input.script} blast {input.queries} {input.meta} "
        "{input.genomes} $(command -v blastn) $(command -v makeblastdb) {threads} '{params.settings}' "
        "{params.mode} {params.tmp} {output}; rm -rf {params.tmp}) > {log} 2>&1"


rule escherichia_pathotype_serotype:
    """The O and H antigen call per genome, with the published serotype of the panel beside it."""
    input:
        hits=f"{EPTD}/serotype_hits.tsv",
        genomes=rules.escherichia_pathotype_genomes.output.table,
        script=EPT_SCRIPT,
    output:
        f"{EPTW}/serotype.tsv",
    params:
        settings=EPT_SETTINGS,
    log:
        f"{LOGS}/escherichia_pathotype/serotype.log",
    shell:
        "{EPT_NICE} python -I {input.script} serotype {input.hits} {input.genomes} '{params.settings}' "
        "{output} > {log} 2>&1"


rule escherichia_pathotype_intimin:
    """The intimin subtype per genome from the eae 3' variable region."""
    input:
        hits=f"{EPTD}/intimin_hits.tsv",
        meta=f"{EPTD}/intimin_query_meta.tsv",
        genomes=rules.escherichia_pathotype_genomes.output.table,
        script=EPT_SCRIPT,
    output:
        f"{EPTW}/intimin.tsv",
    params:
        settings=EPT_SETTINGS,
    log:
        f"{LOGS}/escherichia_pathotype/intimin.log",
    shell:
        "{EPT_NICE} python -I {input.script} intimin {input.hits} {input.meta} {input.genomes} "
        "'{params.settings}' {output} > {log} 2>&1"


rule escherichia_pathotype_lee_site:
    """The LEE insertion site: the tRNA locus on the LEE contig and its distance from the LEE span."""
    input:
        markers=f"{EPTD}/markers_hits.tsv",
        sites=f"{EPTD}/site_hits.tsv",
        tables=EPT["gene_tables"],
        script=EPT_SCRIPT,
    output:
        f"{EPTW}/lee_insertion_site.tsv",
    params:
        settings=EPT_SETTINGS,
        tables=EPT_GENE_TABLES,
    log:
        f"{LOGS}/escherichia_pathotype/lee_site.log",
    shell:
        "{EPT_NICE} python -I {input.script} lee_site {input.markers} {input.sites} '{params.tables}' "
        "'{params.settings}' {output} > {log} 2>&1"


rule escherichia_pathotype_proteins:
    """pyrodigal gene calls for every genome of the comparison."""
    input:
        genomes=rules.escherichia_pathotype_genomes.output.table,
        script=EPT_SCRIPT,
    output:
        proteins=directory(f"{EPTD}/proteins"),
        table=f"{EPTW}/proteins.tsv",
    threads: EPT["threads"]
    log:
        f"{LOGS}/escherichia_pathotype/proteins.log",
    benchmark:
        f"{BENCH}/escherichia_pathotype/proteins.tsv"
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{EPT_NICE} python -I {input.script} proteins {input.genomes} {output.proteins} {threads} "
        "{output.table} > {log} 2>&1"


rule escherichia_pathotype_orthologs:
    """DIAMOND blastp of every genome's proteins against the seed proteome."""
    input:
        proteins=rules.escherichia_pathotype_proteins.output.proteins,
        genomes=rules.escherichia_pathotype_genomes.output.table,
    output:
        hits=directory(f"{EPTD}/orthologs"),
    params:
        seed=EPT["seed_genome"],
        evalue=EPT["ortholog_evalue"],
    threads: EPT["threads"]
    log:
        f"{LOGS}/escherichia_pathotype/orthologs.log",
    benchmark:
        f"{BENCH}/escherichia_pathotype/orthologs.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        mkdir -p {output.hits}
        {EPT_NICE} diamond makedb --in {input.proteins}/{params.seed}.faa \
            --db {output.hits}/seed --threads {threads} --quiet
        tail -n +2 {input.genomes} | cut -f1 | while read -r g; do
            {EPT_NICE} diamond blastp --query {input.proteins}/"$g".faa --db {output.hits}/seed \
                --outfmt 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore \
                --evalue {params.evalue} --max-target-seqs 1 --threads {threads} --quiet \
                --out {output.hits}/"$g".tsv
            echo "$g $(wc -l < {output.hits}/"$g".tsv)"
        done
        """


rule escherichia_pathotype_core:
    """The single-copy core gene set and one unaligned FASTA per core gene."""
    input:
        genomes=rules.escherichia_pathotype_genomes.output.table,
        orthologs=rules.escherichia_pathotype_orthologs.output.hits,
        proteins=rules.escherichia_pathotype_proteins.output.proteins,
        script=EPT_SCRIPT,
    output:
        genes=directory(f"{EPTD}/core_genes"),
        core=f"{EPTW}/core_genes.tsv",
        occupancy=f"{EPTW}/core_gene_occupancy.tsv",
    params:
        settings=EPT_SETTINGS,
    log:
        f"{LOGS}/escherichia_pathotype/core.log",
    benchmark:
        f"{BENCH}/escherichia_pathotype/core.tsv"
    shell:
        "{EPT_NICE} python -I {input.script} core {input.genomes} {input.orthologs} {input.proteins} "
        "'{params.settings}' {output.genes} {output.core} {output.occupancy} > {log} 2>&1"


rule escherichia_pathotype_align:
    """MAFFT on every core gene."""
    input:
        genes=rules.escherichia_pathotype_core.output.genes,
        core=rules.escherichia_pathotype_core.output.core,
    output:
        alignments=directory(f"{EPTD}/core_alignments"),
    params:
        options=EPT["mafft_options"],
    threads: EPT["threads"]
    log:
        f"{LOGS}/escherichia_pathotype/align.log",
    benchmark:
        f"{BENCH}/escherichia_pathotype/align.tsv"
    conda:
        "../../envs/mafft.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        mkdir -p {output.alignments}
        n=0
        for f in {input.genes}/*.faa; do
            [ -e "$f" ] || continue
            base=$(echo "$f" | sed 's#.*/##; s#\.faa$##')
            {EPT_NICE} mafft {params.options} --thread {threads} "$f" \
                > {output.alignments}/"$base".aln.faa
            n=$((n + 1))
        done
        echo "aligned core genes: $n"
        """


rule escherichia_pathotype_supermatrix:
    """Concatenate the core-gene alignments into a partitioned supermatrix."""
    input:
        alignments=rules.escherichia_pathotype_align.output.alignments,
        genomes=rules.escherichia_pathotype_genomes.output.table,
        core=rules.escherichia_pathotype_core.output.core,
        script=EPT_SCRIPT,
    output:
        fasta=f"{EPTD}/supermatrix.faa",
        partitions=f"{EPTD}/supermatrix.partitions.txt",
        taxa=f"{EPTW}/supermatrix_taxa.tsv",
    log:
        f"{LOGS}/escherichia_pathotype/supermatrix.log",
    shell:
        "{EPT_NICE} python -I {input.script} supermatrix {input.alignments} {input.genomes} {input.core} "
        "{output.fasta} {output.partitions} {output.taxa} > {log} 2>&1"


rule escherichia_pathotype_tree:
    """FastTree on the supermatrix; this is the tree the comparison table reads."""
    input:
        fasta=rules.escherichia_pathotype_supermatrix.output.fasta,
    output:
        tree=f"{EPTW}/core_gene_tree.nwk",
    params:
        options=EPT["fasttree_options"],
    threads: EPT["threads"]
    log:
        f"{LOGS}/escherichia_pathotype/tree.log",
    benchmark:
        f"{BENCH}/escherichia_pathotype/tree.tsv"
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "({EPT_NICE} FastTree {params.options} {input.fasta} > {output.tree}) 2> {log}"


rule escherichia_pathotype_iqtree_run:
    """IQ-TREE on the same supermatrix: a bootstrapped tree for when there is time for one."""
    input:
        fasta=rules.escherichia_pathotype_supermatrix.output.fasta,
        partitions=rules.escherichia_pathotype_supermatrix.output.partitions,
    output:
        tree=f"{EPTW}/core_gene_tree.iqtree.treefile",
        report=f"{EPTW}/core_gene_tree.iqtree.iqtree",
    params:
        model=EPT["iqtree_model"],
        options=EPT["iqtree_options"],
        prefix=f"{EPTW}/core_gene_tree.iqtree",
    threads: EPT["threads"]
    log:
        f"{LOGS}/escherichia_pathotype/iqtree.log",
    benchmark:
        f"{BENCH}/escherichia_pathotype/iqtree.tsv"
    conda:
        "../../envs/iqtree.yaml"
    shell:
        "({EPT_NICE} iqtree2 -s {input.fasta} -p {input.partitions} -m {params.model} {params.options} "
        "-T {threads} -pre {params.prefix} -redo) > {log} 2>&1"


rule escherichia_pathotype_table:
    """The comparison table: one row per genome, with the long marker table beside it."""
    input:
        genomes=rules.escherichia_pathotype_genomes.output.table,
        markers=f"{EPTD}/markers_hits.tsv",
        serotype=rules.escherichia_pathotype_serotype.output,
        intimin=rules.escherichia_pathotype_intimin.output,
        lee=rules.escherichia_pathotype_lee_site.output,
        ani=rules.escherichia_pathotype_ani.output.table,
        tree=rules.escherichia_pathotype_tree.output.tree,
        taxa=rules.escherichia_pathotype_supermatrix.output.taxa,
        tables=EPT["gene_tables"],
        script=EPT_SCRIPT,
        readme=EPT_README,
    output:
        table=f"{EPTW}/escherichia_pathotype.tsv",
        long=f"{EPTW}/escherichia_pathotype_markers_long.tsv",
        readme=f"{EPTW}/README.md",
    params:
        settings=EPT_SETTINGS,
        tables=EPT_GENE_TABLES,
    log:
        f"{LOGS}/escherichia_pathotype/table.log",
    shell:
        "(set -e; {EPT_NICE} python -I {input.script} table {input.genomes} {input.markers} "
        "{input.serotype} {input.intimin} {input.lee} {input.ani} {input.tree} {input.taxa} "
        "'{params.tables}' '{params.settings}' {output.table} {output.long}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule escherichia_pathotype_figure:
    """Two panels: the bin x panel ANI grid and the marker-gene calls of the bins."""
    input:
        table=rules.escherichia_pathotype_table.output.table,
        ani=rules.escherichia_pathotype_ani.output.table,
        long=rules.escherichia_pathotype_table.output.long,
        script=EPT_SCRIPT,
    output:
        png=f"{EPTW}/escherichia_pathotype.png",
        pdf=f"{EPTW}/escherichia_pathotype.pdf",
    params:
        settings=EPT_FIGURE_SETTINGS,
    log:
        f"{LOGS}/escherichia_pathotype/figure.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{EPT_NICE} python -I {input.script} figure {input.table} {input.ani} {input.long} "
        "'{params.settings}' {output.png} {output.pdf} > {log} 2>&1"


rule escherichia_pathotype:
    """Target: the pathotype comparison tables and the figure."""
    input:
        rules.escherichia_pathotype_table.output,
        rules.escherichia_pathotype_figure.output,
        rules.escherichia_pathotype_ani.output,


rule escherichia_pathotype_iqtree:
    """Target: the bootstrapped core-gene tree."""
    input:
        rules.escherichia_pathotype_iqtree_run.output,

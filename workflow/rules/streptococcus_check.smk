"""Streptococcus genome check, target `streptococcus_check`.

The check is for the seven Streptococcus bins of the analysis set - six bins called GTDB
`s__Streptococcus faecavium` in six different mallards (SRR31861003__bin.24, SRR31861007__bin.15,
SRR31861008__bin.1, SRR31861009__bin.2, SRR31861010__bin.41 and SRR31861011__bin.3) and
SRR31861030__bin.2 of a blackbird, GTDB `s__Streptococcus pasteurianus` - against the pinned panel
of config/streptococcus_references.tsv: seven genomes of the gallolyticus group, seven of the wider
bovis complex, two avian-associated Streptococcus, three related species, Streptococcus suis outside
the complex, and the Candidatus Streptococcus faecavium GenBank MAG, 21 genomes in all. That last
row is the only genome of the mallard bins' called species in any public archive; it is a GenBank
assembly rather than RefSeq, which its note column records.

It is the Escherichia, Campylobacter, Vibrio and Bartonella method with a Streptococcus
bovis-complex panel, and it runs the same code: every subcommand of
workflow/scripts/streptococcus_check.py is reused from the Vibrio check and, through it, from the
Campylobacter and Escherichia checks, so no step of the comparison is written a second time. What is
specific to this check is in config, not in code.

Stage 1, the panel. Each genome is taken from the local cache or from the NCBI FTP path the panel
file records, and checked against the md5, the sha256 and the byte count that file pinned when the
panel was built. The pin, not a fresh md5checksums.txt, is the reference value.
`expected_references` and `min_per_group` stop a silently shrunken panel.

Stage 2, completeness and ANI. Nothing is re-assembled, re-binned or re-run through CheckM2:
completeness, contamination, size, contigs and depth are the values the Stage 3m binning and funcgen
tables already hold, and the run stops if a bin is no longer in the analysis set or no longer
carries the GTDB genus the target list names. skani then compares each bin against all 21 panel
genomes. `ani_long.tsv` keeps a row for every pair whether or not skani reported it, so a pair
screened out below `skani_screen_identity` is never read as a pair that was not compared, and
`ani_trusted_identity` marks the values below which skani's estimate is only a lower bound.
`ani_summary.tsv` adds the closest references, the best ANI per panel group and where each bin falls
against the `species_boundary` of 95 %.

Stage 3, the core-gene tree. The bins and the 21 panel genomes go through pyrodigal, DIAMOND blastp
against the seed proteome of Streptococcus gallolyticus FDAARGOS_755, single-copy core gene
selection, MAFFT and FastTree. A seed gene counts for a genome only when exactly one of that
genome's proteins has it as its best hit, so a paralogue family is dropped rather than guessed at.
`core_genes.tsv` and `core_gene_occupancy.tsv` say how much core survived, and
`supermatrix_taxa.tsv` gives the gap fraction per genome, which is where an incomplete bin shows up.
FastTree writes an unrooted tree, so the tree is rooted on the `outgroup_streptococcus` branch, the
Streptococcus suis genome that sits outside the bovis complex before the placement is read.
`tree_summary.tsv` says which tips each bin sits with on the rooted tree, the FastTree support of
that branch, the same reading on the unrooted tree and the nearest references by patristic distance,
which does not depend on the rooting.

Everything runs at `threads` (4) and `nice -n 19`, so the check never competes with the other work
on this machine.

Outputs in results/streptococcus_check: ref_meta.tsv, bins_selected.tsv, skani.tsv, ani_long.tsv,
ani_summary.tsv, genomes.tsv, core_genes.tsv, core_gene_occupancy.tsv, core_gene_tree.nwk,
tree_tips.tsv, tree_summary.tsv and the README.
Run: snakemake streptococcus_check --nolock --allowed-rules $(grep -o '^rule streptococcus_check[a-z_]*'
workflow/rules/streptococcus_check.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

SCK = config["streptococcus_check"]
SCKW = f"{RESULTS}/streptococcus_check"
SCKD = SCK["work_dir"].rstrip("/")
SCK_SCRIPT = f"{workflow.basedir}/scripts/streptococcus_check.py"
SCK_README = f"{workflow.basedir}/../docs/streptococcus_check/README.md"
SCK_NICE = f"nice -n {SCK['nice']}"
SCK_PANEL_SETTINGS = json.dumps({k: SCK[k] for k in ("expected_references", "min_per_group")},
                                separators=(",", ":"))
SCK_BIN_SETTINGS = json.dumps({k: SCK[k] for k in ("bins", "expected_per_target")},
                              separators=(",", ":"))
SCK_ANI_SETTINGS = json.dumps(
    {k: SCK[k] for k in ("skani_screen_identity", "ani_trusted_identity", "report_top_n",
                         "species_boundary")},
    separators=(",", ":"))
SCK_TREE_SETTINGS = json.dumps(
    {k: SCK[k] for k in ("ortholog_min_identity", "ortholog_min_coverage", "core_min_occupancy",
                         "min_core_genes", "max_core_genes")},
    separators=(",", ":"))
SCK_TIP_SETTINGS = json.dumps(
    {"max_sister_tips": SCK["max_sister_tips"], "outgroup_group": SCK["outgroup_group"],
     "report_top_n": SCK["report_top_n"], "bins_selected": f"{SCKW}/bins_selected.tsv"},
    separators=(",", ":"))


rule streptococcus_check_refs:
    """The pinned panel, each assembly checked against the md5/sha256/size the panel file records."""
    input:
        references=SCK["references"],
        script=SCK_SCRIPT,
    output:
        refs=directory(f"{SCKW}/refs"),
        meta=f"{SCKW}/ref_meta.tsv",
    params:
        cache=SCK["ref_cache"],
        settings=SCK_PANEL_SETTINGS,
    log:
        f"{LOGS}/streptococcus_check/refs.log",
    shell:
        "python -I {input.script} refs {input.references} '{params.cache}' {output.refs} {output.meta} "
        "'{params.settings}' > {log} 2>&1"


rule streptococcus_check_bins:
    """The target bins, with the CheckM2 and GTDB-Tk record the existing tables already hold."""
    input:
        # Paths, not rules.<rule>.output, so the rule reads the existing binning and funcgen tables.
        funcgen=SCK["funcgen_bins"],
        bins=f"{BINA}/all/bins.tsv",
        script=SCK_SCRIPT,
    output:
        listing=f"{SCKW}/bins.list",
        selected=f"{SCKW}/bins_selected.tsv",
    params:
        settings=SCK_BIN_SETTINGS,
        bin_dir=BINA,
    log:
        f"{LOGS}/streptococcus_check/bins.log",
    shell:
        "python -I {input.script} bins {input.funcgen} {input.bins} {params.bin_dir} "
        "'{params.settings}' {output.listing} {output.selected} > {log} 2>&1"


rule streptococcus_check_skani:
    """skani over each bin x every panel genome."""
    input:
        bins=rules.streptococcus_check_bins.output.listing,
        meta=rules.streptococcus_check_refs.output.meta,
        refs=rules.streptococcus_check_refs.output.refs,
    output:
        f"{SCKW}/skani.tsv",
    params:
        args=SCK["skani_args"],
    threads: SCK["threads"]
    log:
        f"{LOGS}/streptococcus_check/skani.log",
    benchmark:
        f"{BENCH}/streptococcus_check/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "{SCK_NICE} skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} "
        "-o {output}; rm {output}.refs; skani --version) > {log} 2>&1"


rule streptococcus_check_ani:
    """The completeness and ANI tables: one row per bin x panel genome, plus the summary."""
    input:
        selected=rules.streptococcus_check_bins.output.selected,
        meta=rules.streptococcus_check_refs.output.meta,
        skani=rules.streptococcus_check_skani.output,
        script=SCK_SCRIPT,
    output:
        long=f"{SCKW}/ani_long.tsv",
        summary=f"{SCKW}/ani_summary.tsv",
    params:
        settings=SCK_ANI_SETTINGS,
    log:
        f"{LOGS}/streptococcus_check/ani.log",
    shell:
        "python -I {input.script} ani {input.selected} {input.meta} {input.skani} "
        "'{params.settings}' {output.long} {output.summary} > {log} 2>&1"


rule streptococcus_check_genomes:
    """The bins and the panel genomes as one table for the tree."""
    input:
        bins=rules.streptococcus_check_bins.output.listing,
        selected=rules.streptococcus_check_bins.output.selected,
        meta=rules.streptococcus_check_refs.output.meta,
        refs=rules.streptococcus_check_refs.output.refs,
        script=SCK_SCRIPT,
    output:
        table=f"{SCKW}/genomes.tsv",
        listing=f"{SCKW}/genomes.list",
    log:
        f"{LOGS}/streptococcus_check/genomes.log",
    shell:
        "python -I {input.script} genomes {input.bins} {input.selected} {input.meta} {input.refs} "
        "{output.table} {output.listing} > {log} 2>&1"


rule streptococcus_check_proteins:
    """pyrodigal gene calls for every genome of the comparison."""
    input:
        genomes=rules.streptococcus_check_genomes.output.table,
        script=SCK_SCRIPT,
    output:
        proteins=directory(f"{SCKD}/proteins"),
        table=f"{SCKW}/proteins.tsv",
    threads: SCK["threads"]
    log:
        f"{LOGS}/streptococcus_check/proteins.log",
    benchmark:
        f"{BENCH}/streptococcus_check/proteins.tsv"
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{SCK_NICE} python -I {input.script} proteins {input.genomes} {output.proteins} {threads} "
        "{output.table} > {log} 2>&1"


rule streptococcus_check_orthologs:
    """DIAMOND blastp of every genome's proteins against the seed proteome."""
    input:
        proteins=rules.streptococcus_check_proteins.output.proteins,
        genomes=rules.streptococcus_check_genomes.output.table,
    output:
        hits=directory(f"{SCKD}/orthologs"),
    params:
        seed=SCK["seed_genome"],
        evalue=SCK["ortholog_evalue"],
    threads: SCK["threads"]
    log:
        f"{LOGS}/streptococcus_check/orthologs.log",
    benchmark:
        f"{BENCH}/streptococcus_check/orthologs.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        mkdir -p {output.hits}
        {SCK_NICE} diamond makedb --in {input.proteins}/{params.seed}.faa \
            --db {output.hits}/seed --threads {threads} --quiet
        tail -n +2 {input.genomes} | cut -f1 | while read -r g; do
            {SCK_NICE} diamond blastp --query {input.proteins}/"$g".faa --db {output.hits}/seed \
                --outfmt 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore \
                --evalue {params.evalue} --max-target-seqs 1 --threads {threads} --quiet \
                --out {output.hits}/"$g".tsv
            echo "$g $(wc -l < {output.hits}/"$g".tsv)"
        done
        """


rule streptococcus_check_core:
    """The single-copy core gene set and one unaligned FASTA per core gene."""
    input:
        genomes=rules.streptococcus_check_genomes.output.table,
        orthologs=rules.streptococcus_check_orthologs.output.hits,
        proteins=rules.streptococcus_check_proteins.output.proteins,
        script=SCK_SCRIPT,
    output:
        genes=directory(f"{SCKD}/core_genes"),
        core=f"{SCKW}/core_genes.tsv",
        occupancy=f"{SCKW}/core_gene_occupancy.tsv",
    params:
        settings=SCK_TREE_SETTINGS,
    log:
        f"{LOGS}/streptococcus_check/core.log",
    shell:
        "{SCK_NICE} python -I {input.script} core {input.genomes} {input.orthologs} {input.proteins} "
        "'{params.settings}' {output.genes} {output.core} {output.occupancy} > {log} 2>&1"


rule streptococcus_check_align:
    """MAFFT on every core gene."""
    input:
        genes=rules.streptococcus_check_core.output.genes,
        core=rules.streptococcus_check_core.output.core,
    output:
        alignments=directory(f"{SCKD}/core_alignments"),
    params:
        options=SCK["mafft_options"],
    threads: SCK["threads"]
    log:
        f"{LOGS}/streptococcus_check/align.log",
    benchmark:
        f"{BENCH}/streptococcus_check/align.tsv"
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
            {SCK_NICE} mafft {params.options} --thread {threads} "$f" \
                > {output.alignments}/"$base".aln.faa
            n=$((n + 1))
        done
        echo "aligned core genes: $n"
        """


rule streptococcus_check_supermatrix:
    """Concatenate the core-gene alignments into a partitioned supermatrix."""
    input:
        alignments=rules.streptococcus_check_align.output.alignments,
        genomes=rules.streptococcus_check_genomes.output.table,
        core=rules.streptococcus_check_core.output.core,
        script=SCK_SCRIPT,
    output:
        fasta=f"{SCKD}/supermatrix.faa",
        partitions=f"{SCKD}/supermatrix.partitions.txt",
        taxa=f"{SCKW}/supermatrix_taxa.tsv",
    log:
        f"{LOGS}/streptococcus_check/supermatrix.log",
    shell:
        "{SCK_NICE} python -I {input.script} supermatrix {input.alignments} {input.genomes} "
        "{input.core} {output.fasta} {output.partitions} {output.taxa} > {log} 2>&1"


rule streptococcus_check_tree:
    """FastTree on the supermatrix."""
    input:
        fasta=rules.streptococcus_check_supermatrix.output.fasta,
    output:
        tree=f"{SCKW}/core_gene_tree.nwk",
    params:
        options=SCK["fasttree_options"],
    threads: SCK["threads"]
    log:
        f"{LOGS}/streptococcus_check/tree.log",
    benchmark:
        f"{BENCH}/streptococcus_check/tree.tsv"
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "({SCK_NICE} FastTree {params.options} {input.fasta} > {output.tree}) 2> {log}"


rule streptococcus_check_tips:
    """Tip labels of the tree and where each bin sits in it."""
    input:
        genomes=rules.streptococcus_check_genomes.output.table,
        core=rules.streptococcus_check_core.output.core,
        tree=rules.streptococcus_check_tree.output.tree,
        selected=rules.streptococcus_check_bins.output.selected,
        script=SCK_SCRIPT,
    output:
        tips=f"{SCKW}/tree_tips.tsv",
        summary=f"{SCKW}/tree_summary.tsv",
        readme=f"{SCKW}/README.md",
    params:
        settings=SCK_TIP_SETTINGS,
        readme=SCK_README,
    log:
        f"{LOGS}/streptococcus_check/tips.log",
    shell:
        "(set -e; python -I {input.script} tips {input.genomes} {input.core} {input.tree} "
        "'{params.settings}' {output.tips} {output.summary}; cp {params.readme} {output.readme}) "
        "> {log} 2>&1"


rule streptococcus_check:
    """Target: the seven Streptococcus bins - completeness, ANI and the core-gene tree."""
    input:
        rules.streptococcus_check_ani.output,
        rules.streptococcus_check_tips.output,

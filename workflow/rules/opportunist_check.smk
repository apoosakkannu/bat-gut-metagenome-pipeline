"""Opportunist genome check, target `opportunist_check`.

The check is for the twelve Hafnia, Serratia, Aeromonas and Providencia bins of the Nathusius bats:
three GTDB `g__Hafnia` (SRR31860986__bin.24, SRR31860991__bin.10, SRR31861013__bin.12), three
`g__Serratia_A` (SRR31861002__bin.3, SRR31861024__bin.7, SRR31861046__bin.8), four `g__Serratia_J`
(SRR31861002__bin.5, SRR31861024__bin.26, SRR31861024__bin.36, SRR31861038__bin.19), one
`g__Aeromonas` (SRR31861024__bin.30) and one `g__Providencia_D` (SRR31860986__bin.12), against the
pinned panel of config/opportunist_references.tsv: ten genomes of each of the four genera, 40 in
all. The five GTDB genera are kept as separate targets, so a reclassified bin stops the run rather
than entering the comparison as another genus.

The panel spans two families, so `core_genes.tsv` and `core_gene_occupancy.tsv` are the first thing
to read: a core that has to survive both Aeromonadaceae and Enterobacterales is thinner than a
within-genus core, and a thin core would mean a thin tree.

It is the Escherichia, Campylobacter, Vibrio and Bartonella method with a opportunist panel, and it
runs the same code: every subcommand of workflow/scripts/opportunist_check.py is reused from the
Vibrio check and, through it, from the Campylobacter and Escherichia checks, so no step of the
comparison is written a second time. What is specific to this check is in config, not in code.

Stage 1, the panel. Each genome is taken from the local cache or from the NCBI FTP path the panel
file records, and checked against the md5, the sha256 and the byte count that file pinned when the
panel was built. The pin, not a fresh md5checksums.txt, is the reference value.
`expected_references` and `min_per_group` stop a silently shrunken panel.

Stage 2, completeness and ANI. Nothing is re-assembled, re-binned or re-run through CheckM2:
completeness, contamination, size, contigs and depth are the values the Stage 3m binning and funcgen
tables already hold, and the run stops if a bin is no longer in the analysis set or no longer
carries the GTDB genus the target list names. skani then compares each bin against all 40 panel
genomes. `ani_long.tsv` keeps a row for every pair whether or not skani reported it, so a pair
screened out below `skani_screen_identity` is never read as a pair that was not compared, and
`ani_trusted_identity` marks the values below which skani's estimate is only a lower bound.
`ani_summary.tsv` adds the closest references, the best ANI per panel group and where each bin falls
against the `species_boundary` of 95 %.

Stage 3, the core-gene tree. The bins and the 40 panel genomes go through pyrodigal, DIAMOND blastp
against the seed proteome of Serratia liquefaciens ATCC 27592, single-copy core gene selection,
MAFFT and FastTree. A seed gene counts for a genome only when exactly one of that genome's proteins
has it as its best hit, so a paralogue family is dropped rather than guessed at. `core_genes.tsv`
and `core_gene_occupancy.tsv` say how much core survived, and `supermatrix_taxa.tsv` gives the gap
fraction per genome, which is where an incomplete bin shows up. FastTree writes an unrooted tree, so
the tree is rooted on the `aeromonas` branch, the ten Aeromonas genomes, which are Aeromonadaceae
and so sit outside the Enterobacterales the other three genera belong to before the placement is
read. `tree_summary.tsv` says which tips each bin sits with on the rooted tree, the FastTree support
of that branch, the same reading on the unrooted tree and the nearest references by patristic
distance, which does not depend on the rooting.

Everything runs at `threads` (4) and `nice -n 19`, so the check never competes with the other work
on this machine.

Outputs in results/opportunist_check: ref_meta.tsv, bins_selected.tsv, skani.tsv, ani_long.tsv,
ani_summary.tsv, genomes.tsv, core_genes.tsv, core_gene_occupancy.tsv, core_gene_tree.nwk,
tree_tips.tsv, tree_summary.tsv and the README.
Run: snakemake opportunist_check --nolock --allowed-rules $(grep -o '^rule opportunist_check[a-z_]*'
workflow/rules/opportunist_check.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

OCK = config["opportunist_check"]
OCKW = f"{RESULTS}/opportunist_check"
OCKD = OCK["work_dir"].rstrip("/")
OCK_SCRIPT = f"{workflow.basedir}/scripts/opportunist_check.py"
OCK_README = f"{workflow.basedir}/../docs/opportunist_check/README.md"
OCK_NICE = f"nice -n {OCK['nice']}"
OCK_PANEL_SETTINGS = json.dumps({k: OCK[k] for k in ("expected_references", "min_per_group")},
                                separators=(",", ":"))
OCK_BIN_SETTINGS = json.dumps({k: OCK[k] for k in ("bins", "expected_per_target")},
                              separators=(",", ":"))
OCK_ANI_SETTINGS = json.dumps(
    {k: OCK[k] for k in ("skani_screen_identity", "ani_trusted_identity", "report_top_n",
                         "species_boundary")},
    separators=(",", ":"))
OCK_TREE_SETTINGS = json.dumps(
    {k: OCK[k] for k in ("ortholog_min_identity", "ortholog_min_coverage", "core_min_occupancy",
                         "min_core_genes", "max_core_genes")},
    separators=(",", ":"))
OCK_TIP_SETTINGS = json.dumps(
    {"max_sister_tips": OCK["max_sister_tips"], "outgroup_group": OCK["outgroup_group"],
     "report_top_n": OCK["report_top_n"], "bins_selected": f"{OCKW}/bins_selected.tsv"},
    separators=(",", ":"))


rule opportunist_check_refs:
    """The pinned panel, each assembly checked against the md5/sha256/size the panel file records."""
    input:
        references=OCK["references"],
        script=OCK_SCRIPT,
    output:
        refs=directory(f"{OCKW}/refs"),
        meta=f"{OCKW}/ref_meta.tsv",
    params:
        cache=OCK["ref_cache"],
        settings=OCK_PANEL_SETTINGS,
    log:
        f"{LOGS}/opportunist_check/refs.log",
    shell:
        "python -I {input.script} refs {input.references} '{params.cache}' {output.refs} {output.meta} "
        "'{params.settings}' > {log} 2>&1"


rule opportunist_check_bins:
    """The target bins, with the CheckM2 and GTDB-Tk record the existing tables already hold."""
    input:
        # Paths, not rules.<rule>.output, so the rule reads the existing binning and funcgen tables.
        funcgen=OCK["funcgen_bins"],
        bins=f"{BINA}/all/bins.tsv",
        script=OCK_SCRIPT,
    output:
        listing=f"{OCKW}/bins.list",
        selected=f"{OCKW}/bins_selected.tsv",
    params:
        settings=OCK_BIN_SETTINGS,
        bin_dir=BINA,
    log:
        f"{LOGS}/opportunist_check/bins.log",
    shell:
        "python -I {input.script} bins {input.funcgen} {input.bins} {params.bin_dir} "
        "'{params.settings}' {output.listing} {output.selected} > {log} 2>&1"


rule opportunist_check_skani:
    """skani over each bin x every panel genome."""
    input:
        bins=rules.opportunist_check_bins.output.listing,
        meta=rules.opportunist_check_refs.output.meta,
        refs=rules.opportunist_check_refs.output.refs,
    output:
        f"{OCKW}/skani.tsv",
    params:
        args=OCK["skani_args"],
    threads: OCK["threads"]
    log:
        f"{LOGS}/opportunist_check/skani.log",
    benchmark:
        f"{BENCH}/opportunist_check/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "{OCK_NICE} skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} "
        "-o {output}; rm {output}.refs; skani --version) > {log} 2>&1"


rule opportunist_check_ani:
    """The completeness and ANI tables: one row per bin x panel genome, plus the summary."""
    input:
        selected=rules.opportunist_check_bins.output.selected,
        meta=rules.opportunist_check_refs.output.meta,
        skani=rules.opportunist_check_skani.output,
        script=OCK_SCRIPT,
    output:
        long=f"{OCKW}/ani_long.tsv",
        summary=f"{OCKW}/ani_summary.tsv",
    params:
        settings=OCK_ANI_SETTINGS,
    log:
        f"{LOGS}/opportunist_check/ani.log",
    shell:
        "python -I {input.script} ani {input.selected} {input.meta} {input.skani} "
        "'{params.settings}' {output.long} {output.summary} > {log} 2>&1"


rule opportunist_check_genomes:
    """The bins and the panel genomes as one table for the tree."""
    input:
        bins=rules.opportunist_check_bins.output.listing,
        selected=rules.opportunist_check_bins.output.selected,
        meta=rules.opportunist_check_refs.output.meta,
        refs=rules.opportunist_check_refs.output.refs,
        script=OCK_SCRIPT,
    output:
        table=f"{OCKW}/genomes.tsv",
        listing=f"{OCKW}/genomes.list",
    log:
        f"{LOGS}/opportunist_check/genomes.log",
    shell:
        "python -I {input.script} genomes {input.bins} {input.selected} {input.meta} {input.refs} "
        "{output.table} {output.listing} > {log} 2>&1"


rule opportunist_check_proteins:
    """pyrodigal gene calls for every genome of the comparison."""
    input:
        genomes=rules.opportunist_check_genomes.output.table,
        script=OCK_SCRIPT,
    output:
        proteins=directory(f"{OCKD}/proteins"),
        table=f"{OCKW}/proteins.tsv",
    threads: OCK["threads"]
    log:
        f"{LOGS}/opportunist_check/proteins.log",
    benchmark:
        f"{BENCH}/opportunist_check/proteins.tsv"
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{OCK_NICE} python -I {input.script} proteins {input.genomes} {output.proteins} {threads} "
        "{output.table} > {log} 2>&1"


rule opportunist_check_orthologs:
    """DIAMOND blastp of every genome's proteins against the seed proteome."""
    input:
        proteins=rules.opportunist_check_proteins.output.proteins,
        genomes=rules.opportunist_check_genomes.output.table,
    output:
        hits=directory(f"{OCKD}/orthologs"),
    params:
        seed=OCK["seed_genome"],
        evalue=OCK["ortholog_evalue"],
    threads: OCK["threads"]
    log:
        f"{LOGS}/opportunist_check/orthologs.log",
    benchmark:
        f"{BENCH}/opportunist_check/orthologs.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        mkdir -p {output.hits}
        {OCK_NICE} diamond makedb --in {input.proteins}/{params.seed}.faa \
            --db {output.hits}/seed --threads {threads} --quiet
        tail -n +2 {input.genomes} | cut -f1 | while read -r g; do
            {OCK_NICE} diamond blastp --query {input.proteins}/"$g".faa --db {output.hits}/seed \
                --outfmt 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore \
                --evalue {params.evalue} --max-target-seqs 1 --threads {threads} --quiet \
                --out {output.hits}/"$g".tsv
            echo "$g $(wc -l < {output.hits}/"$g".tsv)"
        done
        """


rule opportunist_check_core:
    """The single-copy core gene set and one unaligned FASTA per core gene."""
    input:
        genomes=rules.opportunist_check_genomes.output.table,
        orthologs=rules.opportunist_check_orthologs.output.hits,
        proteins=rules.opportunist_check_proteins.output.proteins,
        script=OCK_SCRIPT,
    output:
        genes=directory(f"{OCKD}/core_genes"),
        core=f"{OCKW}/core_genes.tsv",
        occupancy=f"{OCKW}/core_gene_occupancy.tsv",
    params:
        settings=OCK_TREE_SETTINGS,
    log:
        f"{LOGS}/opportunist_check/core.log",
    shell:
        "{OCK_NICE} python -I {input.script} core {input.genomes} {input.orthologs} {input.proteins} "
        "'{params.settings}' {output.genes} {output.core} {output.occupancy} > {log} 2>&1"


rule opportunist_check_align:
    """MAFFT on every core gene."""
    input:
        genes=rules.opportunist_check_core.output.genes,
        core=rules.opportunist_check_core.output.core,
    output:
        alignments=directory(f"{OCKD}/core_alignments"),
    params:
        options=OCK["mafft_options"],
    threads: OCK["threads"]
    log:
        f"{LOGS}/opportunist_check/align.log",
    benchmark:
        f"{BENCH}/opportunist_check/align.tsv"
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
            {OCK_NICE} mafft {params.options} --thread {threads} "$f" \
                > {output.alignments}/"$base".aln.faa
            n=$((n + 1))
        done
        echo "aligned core genes: $n"
        """


rule opportunist_check_supermatrix:
    """Concatenate the core-gene alignments into a partitioned supermatrix."""
    input:
        alignments=rules.opportunist_check_align.output.alignments,
        genomes=rules.opportunist_check_genomes.output.table,
        core=rules.opportunist_check_core.output.core,
        script=OCK_SCRIPT,
    output:
        fasta=f"{OCKD}/supermatrix.faa",
        partitions=f"{OCKD}/supermatrix.partitions.txt",
        taxa=f"{OCKW}/supermatrix_taxa.tsv",
    log:
        f"{LOGS}/opportunist_check/supermatrix.log",
    shell:
        "{OCK_NICE} python -I {input.script} supermatrix {input.alignments} {input.genomes} "
        "{input.core} {output.fasta} {output.partitions} {output.taxa} > {log} 2>&1"


rule opportunist_check_tree:
    """FastTree on the supermatrix."""
    input:
        fasta=rules.opportunist_check_supermatrix.output.fasta,
    output:
        tree=f"{OCKW}/core_gene_tree.nwk",
    params:
        options=OCK["fasttree_options"],
    threads: OCK["threads"]
    log:
        f"{LOGS}/opportunist_check/tree.log",
    benchmark:
        f"{BENCH}/opportunist_check/tree.tsv"
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "({OCK_NICE} FastTree {params.options} {input.fasta} > {output.tree}) 2> {log}"


rule opportunist_check_tips:
    """Tip labels of the tree and where each bin sits in it."""
    input:
        genomes=rules.opportunist_check_genomes.output.table,
        core=rules.opportunist_check_core.output.core,
        tree=rules.opportunist_check_tree.output.tree,
        selected=rules.opportunist_check_bins.output.selected,
        script=OCK_SCRIPT,
    output:
        tips=f"{OCKW}/tree_tips.tsv",
        summary=f"{OCKW}/tree_summary.tsv",
        readme=f"{OCKW}/README.md",
    params:
        settings=OCK_TIP_SETTINGS,
        readme=OCK_README,
    log:
        f"{LOGS}/opportunist_check/tips.log",
    shell:
        "(set -e; python -I {input.script} tips {input.genomes} {input.core} {input.tree} "
        "'{params.settings}' {output.tips} {output.summary}; cp {params.readme} {output.readme}) "
        "> {log} 2>&1"


rule opportunist_check:
    """Target: the twelve opportunist bins - completeness, ANI and the core-gene tree."""
    input:
        rules.opportunist_check_ani.output,
        rules.opportunist_check_tips.output,

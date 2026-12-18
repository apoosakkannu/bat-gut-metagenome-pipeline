"""Bartonella genome check, target `bartonella_check`.

The check is for the two Bartonellaceae bins of the analysis set, SRR31860991__bin.20 of the Nathusius
bat 17_19 (GTDB `g__Bartonella_B`) and SRR31860986__bin.6 of the Nathusius bat 24_1 (GTDB
`g__Bartonella_A`), against the pinned panel of config/bartonella_references.tsv: eight bat-associated
Bartonella, eleven Bartonella of other hosts, the honey-bee-gut Ditibartonella that was the first
panel's outgroup, six further Bartonella_A/Bartonella_B Bartonellaceae and four Rhizobiaceae outside
the family, 30 genomes in all.

It is the Escherichia, Campylobacter and Vibrio method with a Bartonella panel, and it runs the same
code: every subcommand of workflow/scripts/bartonella_check.py is reused from the Vibrio check and,
through it, from the Campylobacter and Escherichia checks, so no step of the comparison is written a
second time. What is specific to this check is in config, not in code.

Stage 1, the panel. Each genome is taken from the local cache or from the NCBI FTP path the panel file
records, and checked against the md5, the sha256 and the byte count that file pinned when the panel was
built. The pin, not a fresh md5checksums.txt, is the reference value: the genomes this run compares
against are byte for byte the genomes the panel named. `expected_references` and `min_per_group` stop a
silently shrunken panel.

Stage 2, completeness and ANI. Nothing is re-assembled, re-binned or re-run through CheckM2:
completeness, contamination, size, contigs and depth are the values the Stage 3m binning and funcgen
tables already hold, and the run stops if a bin is no longer in the analysis set or no longer carries
the GTDB genus the target list names - the two bins are taken for different genera, so that guard is
what keeps them from swapping places. skani then compares each bin against all 30 panel genomes.
`ani_long.tsv` keeps a row for every pair whether or not skani reported it, so a pair screened out
below `skani_screen_identity` is never read as a pair that was not compared. The panel reaches outside
the genus, where skani's estimate is no longer reliable, so `ani_trusted_identity` marks those values
as lower bounds; `ani_summary.tsv` adds the closest references, the best ANI per panel group and where
each bin falls against the `species_boundary` of 95 %.

Stage 3, the core-gene tree. The two bins and the 30 panel genomes go through pyrodigal, DIAMOND blastp
against the seed proteome of Bartonella henselae Houston-1, single-copy core gene selection, MAFFT and
FastTree. A seed gene counts for a genome only when exactly one of that genome's proteins has it as its
best hit, so a paralogue family is dropped rather than guessed at. The panel spans a whole family here,
not a genus, so `core_genes.tsv` and `core_gene_occupancy.tsv` are the first thing to read: they say how
much core survived the Rhizobiaceae arm and the 59 % complete bin, and a thin core would mean a thin
tree. `supermatrix_taxa.tsv` gives the gap fraction per genome, which is where that incomplete bin shows
up. FastTree writes an unrooted tree, so the tree is rooted on the `outgroup_group` branch - the
Rhizobiaceae are in the panel for exactly this - before the placement is read. `tree_summary.tsv` says
which tips each bin sits with on the rooted tree, the FastTree support of that branch, the same reading
on the unrooted tree and the nearest references by patristic distance, which does not depend on the
rooting.

Everything runs at `threads` (4) and `nice -n 19`, so the check never competes with the other work on
this machine.

Outputs in results/bartonella_check: ref_meta.tsv, bins_selected.tsv, skani.tsv, ani_long.tsv,
ani_summary.tsv, genomes.tsv, core_genes.tsv, core_gene_occupancy.tsv, core_gene_tree.nwk,
tree_tips.tsv, tree_summary.tsv and the README.
Run: snakemake bartonella_check --nolock --allowed-rules $(grep -o '^rule bartonella_check[a-z_]*'
workflow/rules/bartonella_check.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

BCK = config["bartonella_check"]
BCKW = f"{RESULTS}/bartonella_check"
BCKD = BCK["work_dir"].rstrip("/")
BCK_SCRIPT = f"{workflow.basedir}/scripts/bartonella_check.py"
BCK_README = f"{workflow.basedir}/../docs/bartonella_check/README.md"
BCK_NICE = f"nice -n {BCK['nice']}"
BCK_PANEL_SETTINGS = json.dumps({k: BCK[k] for k in ("expected_references", "min_per_group")},
                                separators=(",", ":"))
BCK_BIN_SETTINGS = json.dumps({k: BCK[k] for k in ("bins", "expected_per_target")},
                              separators=(",", ":"))
BCK_ANI_SETTINGS = json.dumps(
    {k: BCK[k] for k in ("skani_screen_identity", "ani_trusted_identity", "report_top_n",
                         "species_boundary")},
    separators=(",", ":"))
BCK_TREE_SETTINGS = json.dumps(
    {k: BCK[k] for k in ("ortholog_min_identity", "ortholog_min_coverage", "core_min_occupancy",
                         "min_core_genes", "max_core_genes")},
    separators=(",", ":"))
BCK_TIP_SETTINGS = json.dumps(
    {"max_sister_tips": BCK["max_sister_tips"], "outgroup_group": BCK["outgroup_group"],
     "report_top_n": BCK["report_top_n"], "bins_selected": f"{BCKW}/bins_selected.tsv"},
    separators=(",", ":"))


rule bartonella_check_refs:
    """The pinned panel, each assembly checked against the md5/sha256/size the panel file records."""
    input:
        references=BCK["references"],
        script=BCK_SCRIPT,
    output:
        refs=directory(f"{BCKW}/refs"),
        meta=f"{BCKW}/ref_meta.tsv",
    params:
        cache=BCK["ref_cache"],
        settings=BCK_PANEL_SETTINGS,
    log:
        f"{LOGS}/bartonella_check/refs.log",
    shell:
        "python -I {input.script} refs {input.references} '{params.cache}' {output.refs} {output.meta} "
        "'{params.settings}' > {log} 2>&1"


rule bartonella_check_bins:
    """The target bins, with the CheckM2 and GTDB-Tk record the existing tables already hold."""
    input:
        # Paths, not rules.<rule>.output, so the rule reads the existing binning and funcgen tables.
        funcgen=BCK["funcgen_bins"],
        bins=f"{BINA}/all/bins.tsv",
        script=BCK_SCRIPT,
    output:
        listing=f"{BCKW}/bins.list",
        selected=f"{BCKW}/bins_selected.tsv",
    params:
        settings=BCK_BIN_SETTINGS,
        bin_dir=BINA,
    log:
        f"{LOGS}/bartonella_check/bins.log",
    shell:
        "python -I {input.script} bins {input.funcgen} {input.bins} {params.bin_dir} "
        "'{params.settings}' {output.listing} {output.selected} > {log} 2>&1"


rule bartonella_check_skani:
    """skani over each bin x every panel genome."""
    input:
        bins=rules.bartonella_check_bins.output.listing,
        meta=rules.bartonella_check_refs.output.meta,
        refs=rules.bartonella_check_refs.output.refs,
    output:
        f"{BCKW}/skani.tsv",
    params:
        args=BCK["skani_args"],
    threads: BCK["threads"]
    log:
        f"{LOGS}/bartonella_check/skani.log",
    benchmark:
        f"{BENCH}/bartonella_check/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "{BCK_NICE} skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} "
        "-o {output}; rm {output}.refs; skani --version) > {log} 2>&1"


rule bartonella_check_ani:
    """The completeness and ANI tables: one row per bin x panel genome, plus the summary."""
    input:
        selected=rules.bartonella_check_bins.output.selected,
        meta=rules.bartonella_check_refs.output.meta,
        skani=rules.bartonella_check_skani.output,
        script=BCK_SCRIPT,
    output:
        long=f"{BCKW}/ani_long.tsv",
        summary=f"{BCKW}/ani_summary.tsv",
    params:
        settings=BCK_ANI_SETTINGS,
    log:
        f"{LOGS}/bartonella_check/ani.log",
    shell:
        "python -I {input.script} ani {input.selected} {input.meta} {input.skani} "
        "'{params.settings}' {output.long} {output.summary} > {log} 2>&1"


rule bartonella_check_genomes:
    """The bins and the panel genomes as one table for the tree."""
    input:
        bins=rules.bartonella_check_bins.output.listing,
        selected=rules.bartonella_check_bins.output.selected,
        meta=rules.bartonella_check_refs.output.meta,
        refs=rules.bartonella_check_refs.output.refs,
        script=BCK_SCRIPT,
    output:
        table=f"{BCKW}/genomes.tsv",
        listing=f"{BCKW}/genomes.list",
    log:
        f"{LOGS}/bartonella_check/genomes.log",
    shell:
        "python -I {input.script} genomes {input.bins} {input.selected} {input.meta} {input.refs} "
        "{output.table} {output.listing} > {log} 2>&1"


rule bartonella_check_proteins:
    """pyrodigal gene calls for every genome of the comparison."""
    input:
        genomes=rules.bartonella_check_genomes.output.table,
        script=BCK_SCRIPT,
    output:
        proteins=directory(f"{BCKD}/proteins"),
        table=f"{BCKW}/proteins.tsv",
    threads: BCK["threads"]
    log:
        f"{LOGS}/bartonella_check/proteins.log",
    benchmark:
        f"{BENCH}/bartonella_check/proteins.tsv"
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{BCK_NICE} python -I {input.script} proteins {input.genomes} {output.proteins} {threads} "
        "{output.table} > {log} 2>&1"


rule bartonella_check_orthologs:
    """DIAMOND blastp of every genome's proteins against the seed proteome."""
    input:
        proteins=rules.bartonella_check_proteins.output.proteins,
        genomes=rules.bartonella_check_genomes.output.table,
    output:
        hits=directory(f"{BCKD}/orthologs"),
    params:
        seed=BCK["seed_genome"],
        evalue=BCK["ortholog_evalue"],
    threads: BCK["threads"]
    log:
        f"{LOGS}/bartonella_check/orthologs.log",
    benchmark:
        f"{BENCH}/bartonella_check/orthologs.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        mkdir -p {output.hits}
        {BCK_NICE} diamond makedb --in {input.proteins}/{params.seed}.faa \
            --db {output.hits}/seed --threads {threads} --quiet
        tail -n +2 {input.genomes} | cut -f1 | while read -r g; do
            {BCK_NICE} diamond blastp --query {input.proteins}/"$g".faa --db {output.hits}/seed \
                --outfmt 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore \
                --evalue {params.evalue} --max-target-seqs 1 --threads {threads} --quiet \
                --out {output.hits}/"$g".tsv
            echo "$g $(wc -l < {output.hits}/"$g".tsv)"
        done
        """


rule bartonella_check_core:
    """The single-copy core gene set and one unaligned FASTA per core gene."""
    input:
        genomes=rules.bartonella_check_genomes.output.table,
        orthologs=rules.bartonella_check_orthologs.output.hits,
        proteins=rules.bartonella_check_proteins.output.proteins,
        script=BCK_SCRIPT,
    output:
        genes=directory(f"{BCKD}/core_genes"),
        core=f"{BCKW}/core_genes.tsv",
        occupancy=f"{BCKW}/core_gene_occupancy.tsv",
    params:
        settings=BCK_TREE_SETTINGS,
    log:
        f"{LOGS}/bartonella_check/core.log",
    shell:
        "{BCK_NICE} python -I {input.script} core {input.genomes} {input.orthologs} {input.proteins} "
        "'{params.settings}' {output.genes} {output.core} {output.occupancy} > {log} 2>&1"


rule bartonella_check_align:
    """MAFFT on every core gene."""
    input:
        genes=rules.bartonella_check_core.output.genes,
        core=rules.bartonella_check_core.output.core,
    output:
        alignments=directory(f"{BCKD}/core_alignments"),
    params:
        options=BCK["mafft_options"],
    threads: BCK["threads"]
    log:
        f"{LOGS}/bartonella_check/align.log",
    benchmark:
        f"{BENCH}/bartonella_check/align.tsv"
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
            {BCK_NICE} mafft {params.options} --thread {threads} "$f" \
                > {output.alignments}/"$base".aln.faa
            n=$((n + 1))
        done
        echo "aligned core genes: $n"
        """


rule bartonella_check_supermatrix:
    """Concatenate the core-gene alignments into a partitioned supermatrix."""
    input:
        alignments=rules.bartonella_check_align.output.alignments,
        genomes=rules.bartonella_check_genomes.output.table,
        core=rules.bartonella_check_core.output.core,
        script=BCK_SCRIPT,
    output:
        fasta=f"{BCKD}/supermatrix.faa",
        partitions=f"{BCKD}/supermatrix.partitions.txt",
        taxa=f"{BCKW}/supermatrix_taxa.tsv",
    log:
        f"{LOGS}/bartonella_check/supermatrix.log",
    shell:
        "{BCK_NICE} python -I {input.script} supermatrix {input.alignments} {input.genomes} "
        "{input.core} {output.fasta} {output.partitions} {output.taxa} > {log} 2>&1"


rule bartonella_check_tree:
    """FastTree on the supermatrix."""
    input:
        fasta=rules.bartonella_check_supermatrix.output.fasta,
    output:
        tree=f"{BCKW}/core_gene_tree.nwk",
    params:
        options=BCK["fasttree_options"],
    threads: BCK["threads"]
    log:
        f"{LOGS}/bartonella_check/tree.log",
    benchmark:
        f"{BENCH}/bartonella_check/tree.tsv"
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "({BCK_NICE} FastTree {params.options} {input.fasta} > {output.tree}) 2> {log}"


rule bartonella_check_tips:
    """Tip labels of the tree and where each bin sits in it."""
    input:
        genomes=rules.bartonella_check_genomes.output.table,
        core=rules.bartonella_check_core.output.core,
        tree=rules.bartonella_check_tree.output.tree,
        selected=rules.bartonella_check_bins.output.selected,
        script=BCK_SCRIPT,
    output:
        tips=f"{BCKW}/tree_tips.tsv",
        summary=f"{BCKW}/tree_summary.tsv",
        readme=f"{BCKW}/README.md",
    params:
        settings=BCK_TIP_SETTINGS,
        readme=BCK_README,
    log:
        f"{LOGS}/bartonella_check/tips.log",
    shell:
        "(set -e; python -I {input.script} tips {input.genomes} {input.core} {input.tree} "
        "'{params.settings}' {output.tips} {output.summary}; cp {params.readme} {output.readme}) "
        "> {log} 2>&1"


rule bartonella_check:
    """Target: the two Bartonellaceae bins - completeness, ANI and the core-gene tree."""
    input:
        rules.bartonella_check_ani.output,
        rules.bartonella_check_tips.output,

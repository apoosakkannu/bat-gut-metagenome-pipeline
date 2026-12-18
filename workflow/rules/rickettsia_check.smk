"""Rickettsia genome check, target `rickettsia_check`.

The check is for the four Rickettsia bins of the Nathusius bats - SRR31860986__bin.5 and
SRR31860991__bin.12, both GTDB `s__Rickettsia bellii`, and SRR31861013__bin.11 and
SRR31861038__bin.12, both GTDB `s__Rickettsia sp020404485` - against the pinned panel of
config/rickettsia_references.tsv: three ancestral-group, four transitional-group, ten spotted-fever-
group and two typhus-group Rickettsia, plus Orientia tsutsugamushi outside the genus, 20 genomes in
all. The two GTDB species are kept as separate targets, so a bin that has been reclassified stops
the run instead of quietly entering the comparison as the other species.

It is the Escherichia, Campylobacter, Vibrio and Bartonella method with a Rickettsia panel, and it
runs the same code: every subcommand of workflow/scripts/rickettsia_check.py is reused from the
Vibrio check and, through it, from the Campylobacter and Escherichia checks, so no step of the
comparison is written a second time. What is specific to this check is in config, not in code.

Stage 1, the panel. Each genome is taken from the local cache or from the NCBI FTP path the panel
file records, and checked against the md5, the sha256 and the byte count that file pinned when the
panel was built. The pin, not a fresh md5checksums.txt, is the reference value.
`expected_references` and `min_per_group` stop a silently shrunken panel.

Stage 2, completeness and ANI. Nothing is re-assembled, re-binned or re-run through CheckM2:
completeness, contamination, size, contigs and depth are the values the Stage 3m binning and funcgen
tables already hold, and the run stops if a bin is no longer in the analysis set or no longer
carries the GTDB genus the target list names. skani then compares each bin against all 20 panel
genomes. `ani_long.tsv` keeps a row for every pair whether or not skani reported it, so a pair
screened out below `skani_screen_identity` is never read as a pair that was not compared, and
`ani_trusted_identity` marks the values below which skani's estimate is only a lower bound.
`ani_summary.tsv` adds the closest references, the best ANI per panel group and where each bin falls
against the `species_boundary` of 95 %.

Stage 3, the core-gene tree. The bins and the 20 panel genomes go through pyrodigal, DIAMOND blastp
against the seed proteome of Rickettsia bellii RML369-C, single-copy core gene selection, MAFFT and
FastTree. A seed gene counts for a genome only when exactly one of that genome's proteins has it as
its best hit, so a paralogue family is dropped rather than guessed at. `core_genes.tsv` and
`core_gene_occupancy.tsv` say how much core survived, and `supermatrix_taxa.tsv` gives the gap
fraction per genome, which is where an incomplete bin shows up. FastTree writes an unrooted tree, so
the tree is rooted on the `outgroup_rickettsiaceae` branch, the Orientia tsutsugamushi genome that
sits outside Rickettsia before the placement is read. `tree_summary.tsv` says which tips each bin
sits with on the rooted tree, the FastTree support of that branch, the same reading on the unrooted
tree and the nearest references by patristic distance, which does not depend on the rooting.

Everything runs at `threads` (4) and `nice -n 19`, so the check never competes with the other work
on this machine.

Outputs in results/rickettsia_check: ref_meta.tsv, bins_selected.tsv, skani.tsv, ani_long.tsv,
ani_summary.tsv, genomes.tsv, core_genes.tsv, core_gene_occupancy.tsv, core_gene_tree.nwk,
tree_tips.tsv, tree_summary.tsv and the README.
Run: snakemake rickettsia_check --nolock --allowed-rules $(grep -o '^rule rickettsia_check[a-z_]*'
workflow/rules/rickettsia_check.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

RCK = config["rickettsia_check"]
RCKW = f"{RESULTS}/rickettsia_check"
RCKD = RCK["work_dir"].rstrip("/")
RCK_SCRIPT = f"{workflow.basedir}/scripts/rickettsia_check.py"
RCK_README = f"{workflow.basedir}/../docs/rickettsia_check/README.md"
RCK_NICE = f"nice -n {RCK['nice']}"
RCK_PANEL_SETTINGS = json.dumps({k: RCK[k] for k in ("expected_references", "min_per_group")},
                                separators=(",", ":"))
RCK_BIN_SETTINGS = json.dumps({k: RCK[k] for k in ("bins", "expected_per_target")},
                              separators=(",", ":"))
RCK_ANI_SETTINGS = json.dumps(
    {k: RCK[k] for k in ("skani_screen_identity", "ani_trusted_identity", "report_top_n",
                         "species_boundary")},
    separators=(",", ":"))
RCK_TREE_SETTINGS = json.dumps(
    {k: RCK[k] for k in ("ortholog_min_identity", "ortholog_min_coverage", "core_min_occupancy",
                         "min_core_genes", "max_core_genes")},
    separators=(",", ":"))
RCK_TIP_SETTINGS = json.dumps(
    {"max_sister_tips": RCK["max_sister_tips"], "outgroup_group": RCK["outgroup_group"],
     "report_top_n": RCK["report_top_n"], "bins_selected": f"{RCKW}/bins_selected.tsv"},
    separators=(",", ":"))


rule rickettsia_check_refs:
    """The pinned panel, each assembly checked against the md5/sha256/size the panel file records."""
    input:
        references=RCK["references"],
        script=RCK_SCRIPT,
    output:
        refs=directory(f"{RCKW}/refs"),
        meta=f"{RCKW}/ref_meta.tsv",
    params:
        cache=RCK["ref_cache"],
        settings=RCK_PANEL_SETTINGS,
    log:
        f"{LOGS}/rickettsia_check/refs.log",
    shell:
        "python -I {input.script} refs {input.references} '{params.cache}' {output.refs} {output.meta} "
        "'{params.settings}' > {log} 2>&1"


rule rickettsia_check_bins:
    """The target bins, with the CheckM2 and GTDB-Tk record the existing tables already hold."""
    input:
        # Paths, not rules.<rule>.output, so the rule reads the existing binning and funcgen tables.
        funcgen=RCK["funcgen_bins"],
        bins=f"{BINA}/all/bins.tsv",
        script=RCK_SCRIPT,
    output:
        listing=f"{RCKW}/bins.list",
        selected=f"{RCKW}/bins_selected.tsv",
    params:
        settings=RCK_BIN_SETTINGS,
        bin_dir=BINA,
    log:
        f"{LOGS}/rickettsia_check/bins.log",
    shell:
        "python -I {input.script} bins {input.funcgen} {input.bins} {params.bin_dir} "
        "'{params.settings}' {output.listing} {output.selected} > {log} 2>&1"


rule rickettsia_check_skani:
    """skani over each bin x every panel genome."""
    input:
        bins=rules.rickettsia_check_bins.output.listing,
        meta=rules.rickettsia_check_refs.output.meta,
        refs=rules.rickettsia_check_refs.output.refs,
    output:
        f"{RCKW}/skani.tsv",
    params:
        args=RCK["skani_args"],
    threads: RCK["threads"]
    log:
        f"{LOGS}/rickettsia_check/skani.log",
    benchmark:
        f"{BENCH}/rickettsia_check/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "{RCK_NICE} skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} "
        "-o {output}; rm {output}.refs; skani --version) > {log} 2>&1"


rule rickettsia_check_ani:
    """The completeness and ANI tables: one row per bin x panel genome, plus the summary."""
    input:
        selected=rules.rickettsia_check_bins.output.selected,
        meta=rules.rickettsia_check_refs.output.meta,
        skani=rules.rickettsia_check_skani.output,
        script=RCK_SCRIPT,
    output:
        long=f"{RCKW}/ani_long.tsv",
        summary=f"{RCKW}/ani_summary.tsv",
    params:
        settings=RCK_ANI_SETTINGS,
    log:
        f"{LOGS}/rickettsia_check/ani.log",
    shell:
        "python -I {input.script} ani {input.selected} {input.meta} {input.skani} "
        "'{params.settings}' {output.long} {output.summary} > {log} 2>&1"


rule rickettsia_check_genomes:
    """The bins and the panel genomes as one table for the tree."""
    input:
        bins=rules.rickettsia_check_bins.output.listing,
        selected=rules.rickettsia_check_bins.output.selected,
        meta=rules.rickettsia_check_refs.output.meta,
        refs=rules.rickettsia_check_refs.output.refs,
        script=RCK_SCRIPT,
    output:
        table=f"{RCKW}/genomes.tsv",
        listing=f"{RCKW}/genomes.list",
    log:
        f"{LOGS}/rickettsia_check/genomes.log",
    shell:
        "python -I {input.script} genomes {input.bins} {input.selected} {input.meta} {input.refs} "
        "{output.table} {output.listing} > {log} 2>&1"


rule rickettsia_check_proteins:
    """pyrodigal gene calls for every genome of the comparison."""
    input:
        genomes=rules.rickettsia_check_genomes.output.table,
        script=RCK_SCRIPT,
    output:
        proteins=directory(f"{RCKD}/proteins"),
        table=f"{RCKW}/proteins.tsv",
    threads: RCK["threads"]
    log:
        f"{LOGS}/rickettsia_check/proteins.log",
    benchmark:
        f"{BENCH}/rickettsia_check/proteins.tsv"
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{RCK_NICE} python -I {input.script} proteins {input.genomes} {output.proteins} {threads} "
        "{output.table} > {log} 2>&1"


rule rickettsia_check_orthologs:
    """DIAMOND blastp of every genome's proteins against the seed proteome."""
    input:
        proteins=rules.rickettsia_check_proteins.output.proteins,
        genomes=rules.rickettsia_check_genomes.output.table,
    output:
        hits=directory(f"{RCKD}/orthologs"),
    params:
        seed=RCK["seed_genome"],
        evalue=RCK["ortholog_evalue"],
    threads: RCK["threads"]
    log:
        f"{LOGS}/rickettsia_check/orthologs.log",
    benchmark:
        f"{BENCH}/rickettsia_check/orthologs.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        mkdir -p {output.hits}
        {RCK_NICE} diamond makedb --in {input.proteins}/{params.seed}.faa \
            --db {output.hits}/seed --threads {threads} --quiet
        tail -n +2 {input.genomes} | cut -f1 | while read -r g; do
            {RCK_NICE} diamond blastp --query {input.proteins}/"$g".faa --db {output.hits}/seed \
                --outfmt 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore \
                --evalue {params.evalue} --max-target-seqs 1 --threads {threads} --quiet \
                --out {output.hits}/"$g".tsv
            echo "$g $(wc -l < {output.hits}/"$g".tsv)"
        done
        """


rule rickettsia_check_core:
    """The single-copy core gene set and one unaligned FASTA per core gene."""
    input:
        genomes=rules.rickettsia_check_genomes.output.table,
        orthologs=rules.rickettsia_check_orthologs.output.hits,
        proteins=rules.rickettsia_check_proteins.output.proteins,
        script=RCK_SCRIPT,
    output:
        genes=directory(f"{RCKD}/core_genes"),
        core=f"{RCKW}/core_genes.tsv",
        occupancy=f"{RCKW}/core_gene_occupancy.tsv",
    params:
        settings=RCK_TREE_SETTINGS,
    log:
        f"{LOGS}/rickettsia_check/core.log",
    shell:
        "{RCK_NICE} python -I {input.script} core {input.genomes} {input.orthologs} {input.proteins} "
        "'{params.settings}' {output.genes} {output.core} {output.occupancy} > {log} 2>&1"


rule rickettsia_check_align:
    """MAFFT on every core gene."""
    input:
        genes=rules.rickettsia_check_core.output.genes,
        core=rules.rickettsia_check_core.output.core,
    output:
        alignments=directory(f"{RCKD}/core_alignments"),
    params:
        options=RCK["mafft_options"],
    threads: RCK["threads"]
    log:
        f"{LOGS}/rickettsia_check/align.log",
    benchmark:
        f"{BENCH}/rickettsia_check/align.tsv"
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
            {RCK_NICE} mafft {params.options} --thread {threads} "$f" \
                > {output.alignments}/"$base".aln.faa
            n=$((n + 1))
        done
        echo "aligned core genes: $n"
        """


rule rickettsia_check_supermatrix:
    """Concatenate the core-gene alignments into a partitioned supermatrix."""
    input:
        alignments=rules.rickettsia_check_align.output.alignments,
        genomes=rules.rickettsia_check_genomes.output.table,
        core=rules.rickettsia_check_core.output.core,
        script=RCK_SCRIPT,
    output:
        fasta=f"{RCKD}/supermatrix.faa",
        partitions=f"{RCKD}/supermatrix.partitions.txt",
        taxa=f"{RCKW}/supermatrix_taxa.tsv",
    log:
        f"{LOGS}/rickettsia_check/supermatrix.log",
    shell:
        "{RCK_NICE} python -I {input.script} supermatrix {input.alignments} {input.genomes} "
        "{input.core} {output.fasta} {output.partitions} {output.taxa} > {log} 2>&1"


rule rickettsia_check_tree:
    """FastTree on the supermatrix."""
    input:
        fasta=rules.rickettsia_check_supermatrix.output.fasta,
    output:
        tree=f"{RCKW}/core_gene_tree.nwk",
    params:
        options=RCK["fasttree_options"],
    threads: RCK["threads"]
    log:
        f"{LOGS}/rickettsia_check/tree.log",
    benchmark:
        f"{BENCH}/rickettsia_check/tree.tsv"
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "({RCK_NICE} FastTree {params.options} {input.fasta} > {output.tree}) 2> {log}"


rule rickettsia_check_tips:
    """Tip labels of the tree and where each bin sits in it."""
    input:
        genomes=rules.rickettsia_check_genomes.output.table,
        core=rules.rickettsia_check_core.output.core,
        tree=rules.rickettsia_check_tree.output.tree,
        selected=rules.rickettsia_check_bins.output.selected,
        script=RCK_SCRIPT,
    output:
        tips=f"{RCKW}/tree_tips.tsv",
        summary=f"{RCKW}/tree_summary.tsv",
        readme=f"{RCKW}/README.md",
    params:
        settings=RCK_TIP_SETTINGS,
        readme=RCK_README,
    log:
        f"{LOGS}/rickettsia_check/tips.log",
    shell:
        "(set -e; python -I {input.script} tips {input.genomes} {input.core} {input.tree} "
        "'{params.settings}' {output.tips} {output.summary}; cp {params.readme} {output.readme}) "
        "> {log} 2>&1"


rule rickettsia_check:
    """Target: the four bat Rickettsia bins - completeness, ANI and the core-gene tree."""
    input:
        rules.rickettsia_check_ani.output,
        rules.rickettsia_check_tips.output,

"""Chlamydia genome check, target `chlamydia_check`.

The check is for the one Chlamydiaceae bin of the analysis set, SRR31861007__bin.41 of the Kuopio
mallard 7A (GTDB `g__Chlamydophila`, `s__Chlamydophila abortus`, CheckM2 99.88 % complete on a
single 1.13 Mb contig), against the pinned panel of config/chlamydia_references.tsv: four
avian-clade and three mammalian-clade Chlamydia abortus including Chlamydophila parapsittaci, two
Chlamydia psittaci, four further avian Chlamydiaceae including the sister genus Chlamydiifrater, and
seven other Chlamydia, 20 genomes in all.

It is the Escherichia, Campylobacter, Vibrio and Bartonella method with a Chlamydiaceae panel, and
it runs the same code: every subcommand of workflow/scripts/chlamydia_check.py is reused from the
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
against the seed proteome of Chlamydia trachomatis D/UW-3/CX, single-copy core gene selection, MAFFT
and FastTree. A seed gene counts for a genome only when exactly one of that genome's proteins has it
as its best hit, so a paralogue family is dropped rather than guessed at. `core_genes.tsv` and
`core_gene_occupancy.tsv` say how much core survived, and `supermatrix_taxa.tsv` gives the gap
fraction per genome, which is where an incomplete bin shows up. FastTree writes an unrooted tree, so
the tree is rooted on Chlamydiifrater phoenicopteri, the one panel genome outside the genus
Chlamydia. That genome sits in the panel's `avian_other` group rather than in a group of its own, so
it is named by accession in `outgroup_genomes` before the placement is read. `tree_summary.tsv` says
which tips each bin sits with on the rooted tree, the FastTree support of that branch, the same
reading on the unrooted tree and the nearest references by patristic distance, which does not depend
on the rooting.

Everything runs at `threads` (4) and `nice -n 19`, so the check never competes with the other work
on this machine.

Outputs in results/chlamydia_check: ref_meta.tsv, bins_selected.tsv, skani.tsv, ani_long.tsv,
ani_summary.tsv, genomes.tsv, core_genes.tsv, core_gene_occupancy.tsv, core_gene_tree.nwk,
tree_tips.tsv, tree_summary.tsv and the README.
Run: snakemake chlamydia_check --nolock --allowed-rules $(grep -o '^rule chlamydia_check[a-z_]*'
workflow/rules/chlamydia_check.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

CHK = config["chlamydia_check"]
CHKW = f"{RESULTS}/chlamydia_check"
CHKD = CHK["work_dir"].rstrip("/")
CHK_SCRIPT = f"{workflow.basedir}/scripts/chlamydia_check.py"
CHK_README = f"{workflow.basedir}/../docs/chlamydia_check/README.md"
CHK_NICE = f"nice -n {CHK['nice']}"
CHK_PANEL_SETTINGS = json.dumps({k: CHK[k] for k in ("expected_references", "min_per_group")},
                                separators=(",", ":"))
CHK_BIN_SETTINGS = json.dumps({k: CHK[k] for k in ("bins", "expected_per_target")},
                              separators=(",", ":"))
CHK_ANI_SETTINGS = json.dumps(
    {k: CHK[k] for k in ("skani_screen_identity", "ani_trusted_identity", "report_top_n",
                         "species_boundary")},
    separators=(",", ":"))
CHK_TREE_SETTINGS = json.dumps(
    {k: CHK[k] for k in ("ortholog_min_identity", "ortholog_min_coverage", "core_min_occupancy",
                         "min_core_genes", "max_core_genes")},
    separators=(",", ":"))
CHK_TIP_SETTINGS = json.dumps(
    {"max_sister_tips": CHK["max_sister_tips"], "outgroup_genomes": CHK["outgroup_genomes"],
     "report_top_n": CHK["report_top_n"], "bins_selected": f"{CHKW}/bins_selected.tsv"},
    separators=(",", ":"))


rule chlamydia_check_refs:
    """The pinned panel, each assembly checked against the md5/sha256/size the panel file records."""
    input:
        references=CHK["references"],
        script=CHK_SCRIPT,
    output:
        refs=directory(f"{CHKW}/refs"),
        meta=f"{CHKW}/ref_meta.tsv",
    params:
        cache=CHK["ref_cache"],
        settings=CHK_PANEL_SETTINGS,
    log:
        f"{LOGS}/chlamydia_check/refs.log",
    shell:
        "python -I {input.script} refs {input.references} '{params.cache}' {output.refs} {output.meta} "
        "'{params.settings}' > {log} 2>&1"


rule chlamydia_check_bins:
    """The target bins, with the CheckM2 and GTDB-Tk record the existing tables already hold."""
    input:
        # Paths, not rules.<rule>.output, so the rule reads the existing binning and funcgen tables.
        funcgen=CHK["funcgen_bins"],
        bins=f"{BINA}/all/bins.tsv",
        script=CHK_SCRIPT,
    output:
        listing=f"{CHKW}/bins.list",
        selected=f"{CHKW}/bins_selected.tsv",
    params:
        settings=CHK_BIN_SETTINGS,
        bin_dir=BINA,
    log:
        f"{LOGS}/chlamydia_check/bins.log",
    shell:
        "python -I {input.script} bins {input.funcgen} {input.bins} {params.bin_dir} "
        "'{params.settings}' {output.listing} {output.selected} > {log} 2>&1"


rule chlamydia_check_skani:
    """skani over each bin x every panel genome."""
    input:
        bins=rules.chlamydia_check_bins.output.listing,
        meta=rules.chlamydia_check_refs.output.meta,
        refs=rules.chlamydia_check_refs.output.refs,
    output:
        f"{CHKW}/skani.tsv",
    params:
        args=CHK["skani_args"],
    threads: CHK["threads"]
    log:
        f"{LOGS}/chlamydia_check/skani.log",
    benchmark:
        f"{BENCH}/chlamydia_check/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "{CHK_NICE} skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} "
        "-o {output}; rm {output}.refs; skani --version) > {log} 2>&1"


rule chlamydia_check_ani:
    """The completeness and ANI tables: one row per bin x panel genome, plus the summary."""
    input:
        selected=rules.chlamydia_check_bins.output.selected,
        meta=rules.chlamydia_check_refs.output.meta,
        skani=rules.chlamydia_check_skani.output,
        script=CHK_SCRIPT,
    output:
        long=f"{CHKW}/ani_long.tsv",
        summary=f"{CHKW}/ani_summary.tsv",
    params:
        settings=CHK_ANI_SETTINGS,
    log:
        f"{LOGS}/chlamydia_check/ani.log",
    shell:
        "python -I {input.script} ani {input.selected} {input.meta} {input.skani} "
        "'{params.settings}' {output.long} {output.summary} > {log} 2>&1"


rule chlamydia_check_genomes:
    """The bins and the panel genomes as one table for the tree."""
    input:
        bins=rules.chlamydia_check_bins.output.listing,
        selected=rules.chlamydia_check_bins.output.selected,
        meta=rules.chlamydia_check_refs.output.meta,
        refs=rules.chlamydia_check_refs.output.refs,
        script=CHK_SCRIPT,
    output:
        table=f"{CHKW}/genomes.tsv",
        listing=f"{CHKW}/genomes.list",
    log:
        f"{LOGS}/chlamydia_check/genomes.log",
    shell:
        "python -I {input.script} genomes {input.bins} {input.selected} {input.meta} {input.refs} "
        "{output.table} {output.listing} > {log} 2>&1"


rule chlamydia_check_proteins:
    """pyrodigal gene calls for every genome of the comparison."""
    input:
        genomes=rules.chlamydia_check_genomes.output.table,
        script=CHK_SCRIPT,
    output:
        proteins=directory(f"{CHKD}/proteins"),
        table=f"{CHKW}/proteins.tsv",
    threads: CHK["threads"]
    log:
        f"{LOGS}/chlamydia_check/proteins.log",
    benchmark:
        f"{BENCH}/chlamydia_check/proteins.tsv"
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{CHK_NICE} python -I {input.script} proteins {input.genomes} {output.proteins} {threads} "
        "{output.table} > {log} 2>&1"


rule chlamydia_check_orthologs:
    """DIAMOND blastp of every genome's proteins against the seed proteome."""
    input:
        proteins=rules.chlamydia_check_proteins.output.proteins,
        genomes=rules.chlamydia_check_genomes.output.table,
    output:
        hits=directory(f"{CHKD}/orthologs"),
    params:
        seed=CHK["seed_genome"],
        evalue=CHK["ortholog_evalue"],
    threads: CHK["threads"]
    log:
        f"{LOGS}/chlamydia_check/orthologs.log",
    benchmark:
        f"{BENCH}/chlamydia_check/orthologs.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        mkdir -p {output.hits}
        {CHK_NICE} diamond makedb --in {input.proteins}/{params.seed}.faa \
            --db {output.hits}/seed --threads {threads} --quiet
        tail -n +2 {input.genomes} | cut -f1 | while read -r g; do
            {CHK_NICE} diamond blastp --query {input.proteins}/"$g".faa --db {output.hits}/seed \
                --outfmt 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore \
                --evalue {params.evalue} --max-target-seqs 1 --threads {threads} --quiet \
                --out {output.hits}/"$g".tsv
            echo "$g $(wc -l < {output.hits}/"$g".tsv)"
        done
        """


rule chlamydia_check_core:
    """The single-copy core gene set and one unaligned FASTA per core gene."""
    input:
        genomes=rules.chlamydia_check_genomes.output.table,
        orthologs=rules.chlamydia_check_orthologs.output.hits,
        proteins=rules.chlamydia_check_proteins.output.proteins,
        script=CHK_SCRIPT,
    output:
        genes=directory(f"{CHKD}/core_genes"),
        core=f"{CHKW}/core_genes.tsv",
        occupancy=f"{CHKW}/core_gene_occupancy.tsv",
    params:
        settings=CHK_TREE_SETTINGS,
    log:
        f"{LOGS}/chlamydia_check/core.log",
    shell:
        "{CHK_NICE} python -I {input.script} core {input.genomes} {input.orthologs} {input.proteins} "
        "'{params.settings}' {output.genes} {output.core} {output.occupancy} > {log} 2>&1"


rule chlamydia_check_align:
    """MAFFT on every core gene."""
    input:
        genes=rules.chlamydia_check_core.output.genes,
        core=rules.chlamydia_check_core.output.core,
    output:
        alignments=directory(f"{CHKD}/core_alignments"),
    params:
        options=CHK["mafft_options"],
    threads: CHK["threads"]
    log:
        f"{LOGS}/chlamydia_check/align.log",
    benchmark:
        f"{BENCH}/chlamydia_check/align.tsv"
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
            {CHK_NICE} mafft {params.options} --thread {threads} "$f" \
                > {output.alignments}/"$base".aln.faa
            n=$((n + 1))
        done
        echo "aligned core genes: $n"
        """


rule chlamydia_check_supermatrix:
    """Concatenate the core-gene alignments into a partitioned supermatrix."""
    input:
        alignments=rules.chlamydia_check_align.output.alignments,
        genomes=rules.chlamydia_check_genomes.output.table,
        core=rules.chlamydia_check_core.output.core,
        script=CHK_SCRIPT,
    output:
        fasta=f"{CHKD}/supermatrix.faa",
        partitions=f"{CHKD}/supermatrix.partitions.txt",
        taxa=f"{CHKW}/supermatrix_taxa.tsv",
    log:
        f"{LOGS}/chlamydia_check/supermatrix.log",
    shell:
        "{CHK_NICE} python -I {input.script} supermatrix {input.alignments} {input.genomes} "
        "{input.core} {output.fasta} {output.partitions} {output.taxa} > {log} 2>&1"


rule chlamydia_check_tree:
    """FastTree on the supermatrix."""
    input:
        fasta=rules.chlamydia_check_supermatrix.output.fasta,
    output:
        tree=f"{CHKW}/core_gene_tree.nwk",
    params:
        options=CHK["fasttree_options"],
    threads: CHK["threads"]
    log:
        f"{LOGS}/chlamydia_check/tree.log",
    benchmark:
        f"{BENCH}/chlamydia_check/tree.tsv"
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "({CHK_NICE} FastTree {params.options} {input.fasta} > {output.tree}) 2> {log}"


rule chlamydia_check_tips:
    """Tip labels of the tree and where each bin sits in it."""
    input:
        genomes=rules.chlamydia_check_genomes.output.table,
        core=rules.chlamydia_check_core.output.core,
        tree=rules.chlamydia_check_tree.output.tree,
        selected=rules.chlamydia_check_bins.output.selected,
        script=CHK_SCRIPT,
    output:
        tips=f"{CHKW}/tree_tips.tsv",
        summary=f"{CHKW}/tree_summary.tsv",
        readme=f"{CHKW}/README.md",
    params:
        settings=CHK_TIP_SETTINGS,
        readme=CHK_README,
    log:
        f"{LOGS}/chlamydia_check/tips.log",
    shell:
        "(set -e; python -I {input.script} tips {input.genomes} {input.core} {input.tree} "
        "'{params.settings}' {output.tips} {output.summary}; cp {params.readme} {output.readme}) "
        "> {log} 2>&1"


rule chlamydia_check:
    """Target: the mallard Chlamydiaceae bin - completeness, ANI and the core-gene tree."""
    input:
        rules.chlamydia_check_ani.output,
        rules.chlamydia_check_tips.output,

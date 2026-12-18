"""Enterococcus genome check, target `enterococcus_check`.

The check is for the nine Enterococcus bins of the analysis set: four GTDB `g__Enterococcus` bins of
the Nathusius bats (SRR31860986__bin.9, SRR31861038__bin.4, SRR31861046__bin.6 and
SRR31861046__bin.9), three `g__Enterococcus_A` bins of the Nathusius bats (SRR31860991__bin.11,
SRR31860991__bin.22 and SRR31861024__bin.20) and two `g__Enterococcus_E` bins of mallards
(SRR31861003__bin.15 and SRR31861010__bin.27), against the pinned panel of
config/enterococcus_references.tsv: five Enterococcus faecalis of different origins, three of the
faecium group, two avian-associated species, four environmental type strains and eleven further
species of the genus, 25 genomes in all. The three GTDB genera are kept as separate targets.

It is the Escherichia, Campylobacter, Vibrio and Bartonella method with a Enterococcus panel, and it
runs the same code: every subcommand of workflow/scripts/enterococcus_check.py is reused from the
Vibrio check and, through it, from the Campylobacter and Escherichia checks, so no step of the
comparison is written a second time. What is specific to this check is in config, not in code.

Stage 1, the panel. Each genome is taken from the local cache or from the NCBI FTP path the panel
file records, and checked against the md5, the sha256 and the byte count that file pinned when the
panel was built. The pin, not a fresh md5checksums.txt, is the reference value.
`expected_references` and `min_per_group` stop a silently shrunken panel.

Stage 2, completeness and ANI. Nothing is re-assembled, re-binned or re-run through CheckM2:
completeness, contamination, size, contigs and depth are the values the Stage 3m binning and funcgen
tables already hold, and the run stops if a bin is no longer in the analysis set or no longer
carries the GTDB genus the target list names. skani then compares each bin against all 25 panel
genomes. `ani_long.tsv` keeps a row for every pair whether or not skani reported it, so a pair
screened out below `skani_screen_identity` is never read as a pair that was not compared, and
`ani_trusted_identity` marks the values below which skani's estimate is only a lower bound.
`ani_summary.tsv` adds the closest references, the best ANI per panel group and where each bin falls
against the `species_boundary` of 95 %.

Stage 3, the core-gene tree. The bins and the 25 panel genomes go through pyrodigal, DIAMOND blastp
against the seed proteome of Enterococcus faecalis V583, single-copy core gene selection, MAFFT and
FastTree. A seed gene counts for a genome only when exactly one of that genome's proteins has it as
its best hit, so a paralogue family is dropped rather than guessed at. `core_genes.tsv` and
`core_gene_occupancy.tsv` say how much core survived, and `supermatrix_taxa.tsv` gives the gap
fraction per genome, which is where an incomplete bin shows up. FastTree writes an unrooted tree, so
the tree is rooted on Enterococcus casseliflavus and Enterococcus gallinarum, the VanC pair that is
the deepest branch of the genus in this panel. The panel is a single genus throughout and so has no
group outside it; the two genomes are named by accession in `outgroup_genomes`, and because this is
a within-genus root rather than a true outgroup the unrooted reading and the patristic distances in
`tree_summary.tsv` are the primary evidence before the placement is read. `tree_summary.tsv` says
which tips each bin sits with on the rooted tree, the FastTree support of that branch, the same
reading on the unrooted tree and the nearest references by patristic distance, which does not depend
on the rooting.

Everything runs at `threads` (4) and `nice -n 19`, so the check never competes with the other work
on this machine.

Outputs in results/enterococcus_check: ref_meta.tsv, bins_selected.tsv, skani.tsv, ani_long.tsv,
ani_summary.tsv, genomes.tsv, core_genes.tsv, core_gene_occupancy.tsv, core_gene_tree.nwk,
tree_tips.tsv, tree_summary.tsv and the README.
Run: snakemake enterococcus_check --nolock --allowed-rules $(grep -o '^rule enterococcus_check[a-z_]*'
workflow/rules/enterococcus_check.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

ENK = config["enterococcus_check"]
ENKW = f"{RESULTS}/enterococcus_check"
ENKD = ENK["work_dir"].rstrip("/")
ENK_SCRIPT = f"{workflow.basedir}/scripts/enterococcus_check.py"
ENK_README = f"{workflow.basedir}/../docs/enterococcus_check/README.md"
ENK_NICE = f"nice -n {ENK['nice']}"
ENK_PANEL_SETTINGS = json.dumps({k: ENK[k] for k in ("expected_references", "min_per_group")},
                                separators=(",", ":"))
ENK_BIN_SETTINGS = json.dumps({k: ENK[k] for k in ("bins", "expected_per_target")},
                              separators=(",", ":"))
ENK_ANI_SETTINGS = json.dumps(
    {k: ENK[k] for k in ("skani_screen_identity", "ani_trusted_identity", "report_top_n",
                         "species_boundary")},
    separators=(",", ":"))
ENK_TREE_SETTINGS = json.dumps(
    {k: ENK[k] for k in ("ortholog_min_identity", "ortholog_min_coverage", "core_min_occupancy",
                         "min_core_genes", "max_core_genes")},
    separators=(",", ":"))
ENK_TIP_SETTINGS = json.dumps(
    {"max_sister_tips": ENK["max_sister_tips"], "outgroup_genomes": ENK["outgroup_genomes"],
     "report_top_n": ENK["report_top_n"], "bins_selected": f"{ENKW}/bins_selected.tsv"},
    separators=(",", ":"))


rule enterococcus_check_refs:
    """The pinned panel, each assembly checked against the md5/sha256/size the panel file records."""
    input:
        references=ENK["references"],
        script=ENK_SCRIPT,
    output:
        refs=directory(f"{ENKW}/refs"),
        meta=f"{ENKW}/ref_meta.tsv",
    params:
        cache=ENK["ref_cache"],
        settings=ENK_PANEL_SETTINGS,
    log:
        f"{LOGS}/enterococcus_check/refs.log",
    shell:
        "python -I {input.script} refs {input.references} '{params.cache}' {output.refs} {output.meta} "
        "'{params.settings}' > {log} 2>&1"


rule enterococcus_check_bins:
    """The target bins, with the CheckM2 and GTDB-Tk record the existing tables already hold."""
    input:
        # Paths, not rules.<rule>.output, so the rule reads the existing binning and funcgen tables.
        funcgen=ENK["funcgen_bins"],
        bins=f"{BINA}/all/bins.tsv",
        script=ENK_SCRIPT,
    output:
        listing=f"{ENKW}/bins.list",
        selected=f"{ENKW}/bins_selected.tsv",
    params:
        settings=ENK_BIN_SETTINGS,
        bin_dir=BINA,
    log:
        f"{LOGS}/enterococcus_check/bins.log",
    shell:
        "python -I {input.script} bins {input.funcgen} {input.bins} {params.bin_dir} "
        "'{params.settings}' {output.listing} {output.selected} > {log} 2>&1"


rule enterococcus_check_skani:
    """skani over each bin x every panel genome."""
    input:
        bins=rules.enterococcus_check_bins.output.listing,
        meta=rules.enterococcus_check_refs.output.meta,
        refs=rules.enterococcus_check_refs.output.refs,
    output:
        f"{ENKW}/skani.tsv",
    params:
        args=ENK["skani_args"],
    threads: ENK["threads"]
    log:
        f"{LOGS}/enterococcus_check/skani.log",
    benchmark:
        f"{BENCH}/enterococcus_check/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "{ENK_NICE} skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} "
        "-o {output}; rm {output}.refs; skani --version) > {log} 2>&1"


rule enterococcus_check_ani:
    """The completeness and ANI tables: one row per bin x panel genome, plus the summary."""
    input:
        selected=rules.enterococcus_check_bins.output.selected,
        meta=rules.enterococcus_check_refs.output.meta,
        skani=rules.enterococcus_check_skani.output,
        script=ENK_SCRIPT,
    output:
        long=f"{ENKW}/ani_long.tsv",
        summary=f"{ENKW}/ani_summary.tsv",
    params:
        settings=ENK_ANI_SETTINGS,
    log:
        f"{LOGS}/enterococcus_check/ani.log",
    shell:
        "python -I {input.script} ani {input.selected} {input.meta} {input.skani} "
        "'{params.settings}' {output.long} {output.summary} > {log} 2>&1"


rule enterococcus_check_genomes:
    """The bins and the panel genomes as one table for the tree."""
    input:
        bins=rules.enterococcus_check_bins.output.listing,
        selected=rules.enterococcus_check_bins.output.selected,
        meta=rules.enterococcus_check_refs.output.meta,
        refs=rules.enterococcus_check_refs.output.refs,
        script=ENK_SCRIPT,
    output:
        table=f"{ENKW}/genomes.tsv",
        listing=f"{ENKW}/genomes.list",
    log:
        f"{LOGS}/enterococcus_check/genomes.log",
    shell:
        "python -I {input.script} genomes {input.bins} {input.selected} {input.meta} {input.refs} "
        "{output.table} {output.listing} > {log} 2>&1"


rule enterococcus_check_proteins:
    """pyrodigal gene calls for every genome of the comparison."""
    input:
        genomes=rules.enterococcus_check_genomes.output.table,
        script=ENK_SCRIPT,
    output:
        proteins=directory(f"{ENKD}/proteins"),
        table=f"{ENKW}/proteins.tsv",
    threads: ENK["threads"]
    log:
        f"{LOGS}/enterococcus_check/proteins.log",
    benchmark:
        f"{BENCH}/enterococcus_check/proteins.tsv"
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{ENK_NICE} python -I {input.script} proteins {input.genomes} {output.proteins} {threads} "
        "{output.table} > {log} 2>&1"


rule enterococcus_check_orthologs:
    """DIAMOND blastp of every genome's proteins against the seed proteome."""
    input:
        proteins=rules.enterococcus_check_proteins.output.proteins,
        genomes=rules.enterococcus_check_genomes.output.table,
    output:
        hits=directory(f"{ENKD}/orthologs"),
    params:
        seed=ENK["seed_genome"],
        evalue=ENK["ortholog_evalue"],
    threads: ENK["threads"]
    log:
        f"{LOGS}/enterococcus_check/orthologs.log",
    benchmark:
        f"{BENCH}/enterococcus_check/orthologs.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        mkdir -p {output.hits}
        {ENK_NICE} diamond makedb --in {input.proteins}/{params.seed}.faa \
            --db {output.hits}/seed --threads {threads} --quiet
        tail -n +2 {input.genomes} | cut -f1 | while read -r g; do
            {ENK_NICE} diamond blastp --query {input.proteins}/"$g".faa --db {output.hits}/seed \
                --outfmt 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore \
                --evalue {params.evalue} --max-target-seqs 1 --threads {threads} --quiet \
                --out {output.hits}/"$g".tsv
            echo "$g $(wc -l < {output.hits}/"$g".tsv)"
        done
        """


rule enterococcus_check_core:
    """The single-copy core gene set and one unaligned FASTA per core gene."""
    input:
        genomes=rules.enterococcus_check_genomes.output.table,
        orthologs=rules.enterococcus_check_orthologs.output.hits,
        proteins=rules.enterococcus_check_proteins.output.proteins,
        script=ENK_SCRIPT,
    output:
        genes=directory(f"{ENKD}/core_genes"),
        core=f"{ENKW}/core_genes.tsv",
        occupancy=f"{ENKW}/core_gene_occupancy.tsv",
    params:
        settings=ENK_TREE_SETTINGS,
    log:
        f"{LOGS}/enterococcus_check/core.log",
    shell:
        "{ENK_NICE} python -I {input.script} core {input.genomes} {input.orthologs} {input.proteins} "
        "'{params.settings}' {output.genes} {output.core} {output.occupancy} > {log} 2>&1"


rule enterococcus_check_align:
    """MAFFT on every core gene."""
    input:
        genes=rules.enterococcus_check_core.output.genes,
        core=rules.enterococcus_check_core.output.core,
    output:
        alignments=directory(f"{ENKD}/core_alignments"),
    params:
        options=ENK["mafft_options"],
    threads: ENK["threads"]
    log:
        f"{LOGS}/enterococcus_check/align.log",
    benchmark:
        f"{BENCH}/enterococcus_check/align.tsv"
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
            {ENK_NICE} mafft {params.options} --thread {threads} "$f" \
                > {output.alignments}/"$base".aln.faa
            n=$((n + 1))
        done
        echo "aligned core genes: $n"
        """


rule enterococcus_check_supermatrix:
    """Concatenate the core-gene alignments into a partitioned supermatrix."""
    input:
        alignments=rules.enterococcus_check_align.output.alignments,
        genomes=rules.enterococcus_check_genomes.output.table,
        core=rules.enterococcus_check_core.output.core,
        script=ENK_SCRIPT,
    output:
        fasta=f"{ENKD}/supermatrix.faa",
        partitions=f"{ENKD}/supermatrix.partitions.txt",
        taxa=f"{ENKW}/supermatrix_taxa.tsv",
    log:
        f"{LOGS}/enterococcus_check/supermatrix.log",
    shell:
        "{ENK_NICE} python -I {input.script} supermatrix {input.alignments} {input.genomes} "
        "{input.core} {output.fasta} {output.partitions} {output.taxa} > {log} 2>&1"


rule enterococcus_check_tree:
    """FastTree on the supermatrix."""
    input:
        fasta=rules.enterococcus_check_supermatrix.output.fasta,
    output:
        tree=f"{ENKW}/core_gene_tree.nwk",
    params:
        options=ENK["fasttree_options"],
    threads: ENK["threads"]
    log:
        f"{LOGS}/enterococcus_check/tree.log",
    benchmark:
        f"{BENCH}/enterococcus_check/tree.tsv"
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "({ENK_NICE} FastTree {params.options} {input.fasta} > {output.tree}) 2> {log}"


rule enterococcus_check_tips:
    """Tip labels of the tree and where each bin sits in it."""
    input:
        genomes=rules.enterococcus_check_genomes.output.table,
        core=rules.enterococcus_check_core.output.core,
        tree=rules.enterococcus_check_tree.output.tree,
        selected=rules.enterococcus_check_bins.output.selected,
        script=ENK_SCRIPT,
    output:
        tips=f"{ENKW}/tree_tips.tsv",
        summary=f"{ENKW}/tree_summary.tsv",
        readme=f"{ENKW}/README.md",
    params:
        settings=ENK_TIP_SETTINGS,
        readme=ENK_README,
    log:
        f"{LOGS}/enterococcus_check/tips.log",
    shell:
        "(set -e; python -I {input.script} tips {input.genomes} {input.core} {input.tree} "
        "'{params.settings}' {output.tips} {output.summary}; cp {params.readme} {output.readme}) "
        "> {log} 2>&1"


rule enterococcus_check:
    """Target: the nine Enterococcus bins - completeness, ANI and the core-gene tree."""
    input:
        rules.enterococcus_check_ani.output,
        rules.enterococcus_check_tips.output,

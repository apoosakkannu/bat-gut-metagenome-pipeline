"""Campylobacter genome check, target `campylobacter_check`.

The check covers the Campylobacter bins named in config (the C. jejuni bin of blackbird A810982, the
C. novaezeelandiae bin of blackbird A686080 and the ten Campylobacter_E bins of the mallards) and, at read
level, mallard F2_Luhanka and blackbird A810982, against a pinned reference panel.

Stage 1, this file so far: the reference panel. config/campylobacter_references.tsv pins 43 RefSeq
assemblies by accession and assembly name -

  * C. jejuni of human (7), poultry (4), cattle (3), sheep (1) and wild-bird (9) origin, the wild-bird arm
    including four Finnish mallard isolates and two Turdus isolates, so the bins of this study have
    same-host references to sit beside;
  * C. coli of human, poultry and swine origin (3);
  * the C. lari group - C. lari subsp. lari and subsp. concheus, C. peloridis, C. subantarcticus,
    C. insulaenigrae, C. volucris, C. armoricus (7);
  * C. novaezeelandiae, C. canadensis and C. hepaticus (4), the species the request names;
  * C. upsaliensis and C. helveticus as the nearest named outgroups (2);
  * Campylobacter sp. RM5004, RM12651 and RM16704 (3), the unnamed lineages the Stage 3h mallard bins came
    closest to, so the mallard Campylobacter_E bins keep their nearest known relatives in the comparison.

Each genome is fetched from the NCBI FTP path built from its accession and verified against the md5 in the
assembly's own md5checksums.txt; the digest is written into ref_meta.tsv, so a later run can be compared
against this one byte for byte. Genomes are cached in `ref_cache`, so a rerun re-verifies the cached copy
without downloading again. `expected_references`, `min_per_group` and `min_jejuni_per_origin` guard the
panel composition: a panel that has silently lost a species or a host origin stops the run.

Clonal complexes are deliberately not recorded in the panel file. They are computed, for the panel genomes
and for the bins alike, by the MLST stage of this check, so no clonal complex enters a table without a
seven-gene profile behind it.

Stage 2: completeness and ANI. The twelve target bins are read out of the existing Stage 3m binning and
funcgen tables - nothing is re-assembled, re-binned or re-run through CheckM2, so completeness and
contamination are the values those tables already hold. skani then compares every bin against every panel
genome and against every other target bin.

Two properties of that comparison are carried into the table rather than hidden. skani screens out pairs
below `skani_screen_identity`, so `ani_long.tsv` keeps a row for every bin x panel pair with an empty ANI
and a note where the pair was screened out: "not reported" can never be read as "not compared". And skani's
own estimate stops being reliable below roughly `ani_trusted_identity`, which is where the mallard bins sit
against the named species, so those rows carry a note saying the value is a lower bound. Stage 3h already
established the distant end of that range with ANIb (70-78 % to the named species, RM5004 at 97.6 %); it is
not recomputed here.

Stage 3: the core-gene tree. The twelve bins and the 43 panel genomes go through pyrodigal gene calling,
DIAMOND blastp against a seed proteome, single-copy core gene selection, MAFFT and FastTree. Those four
steps are not reimplemented: they are the genome-agnostic `proteins`, `core` and `supermatrix`
subcommands of workflow/scripts/escherichia_pathotype.py, so both checks build their tree the same way.
The seed is `seed_genome`; a seed gene counts for a genome only when exactly one protein of that genome
has it as its best hit, so a paralogue family is dropped rather than guessed at, and `core_min_occupancy`
decides how many genomes a gene must be in. `core_genes.tsv` and `core_gene_occupancy.tsv` record how
large the core actually came out, which is the number to read before trusting the tree: this panel spans
the whole genus, and a thin core would mean a thin tree.

`tree_summary.tsv` reports, per bin, the sister tips it sits with, the FastTree support of that branch and
the nearest reference by patristic distance. Where a bin has more sister tips than `max_sister_tips` the
row says so, because that is a bin on a poorly resolved branch rather than a bin with many close relatives.

Stage 4: the seven-gene MLST sequence type and clonal complex. `mlst` runs the PubMLST `campylobacter`
scheme (aspA, glnA, gltA, glyA, pgm, tkt, uncA) on the twelve bins and on all 43 panel genomes, so the
clonal complexes the panel was built to span are measured rather than asserted - the promise stage 1 made
by leaving them out of the panel file. The clonal complex comes from the `clonal_complex` column of the
profile table that ships inside the mlst conda environment, so the lookup is pinned to the same scheme
revision as the allele calls and needs no network.

Only a bare allele number counts as a call: `-` is absent, `~n` an inexact match and `n?` a partial one.
A genome with fewer than seven calls gets no sequence type and a note saying the scheme does not reach it,
which is the expected outcome for the C. lari group, C. hepaticus, C. canadensis and the mallard lineages -
the scheme is a C. jejuni / C. coli scheme.

Where a sample carries C. jejuni that did not bin, the type is called from reads instead. The Stage 3k
BAMs are reused for this: their reference is byte-identical to this check's own copy of NCTC 11168 (same
md5, fb27daf0...), so nothing is re-mapped and no reads are re-derived. The seven loci are located in that
reference with the scheme's own allele sequences, `samtools consensus` calls each locus from the pileup,
and the consensus is matched against the allele database exactly. An ST is reported only when all seven
loci match exactly; a thin locus is reported with its depth, covered fraction and undetermined bases
instead of a guessed allele.

Stage 5: the marker panel. Query sequences come out of the Stage 3a abricate nucleotide databases, so no
new sequence database is introduced, and they are filtered by the organism the VFDB description names as
well as by gene symbol - VFDB holds a flaA for Aeromonas, Borrelia, Helicobacter and Vibrio too, and none
of them belongs in a search for a Campylobacter flaA. blastn then runs every query against every bin and
every panel genome, so a bin's call always has the panel's own calls beside it as a baseline.

The capsule and lipo-oligosaccharide loci are multi-gene and vary between strains, so they are reported as
locus completeness - how many of the locus's genes are present out of how many were searched - rather than
as a single present/absent call. `locus_partial_min` is where `partial` starts; `complete` means every
gene of the locus.

The type VI secretion cluster is the one marker that cannot use the same route: VFDB has no Campylobacter
T6SS entry at all. Its queries are therefore the T6SS core proteins of other genera, translated from the
same abricate database and searched with tblastn, which crosses the genus boundary where blastn would not.
That is a different and weaker method than the rest of the panel, the identity and coverage of every hit
are in the table, and `t6ss_call` should be read with that in mind.

tssH / clpV is deliberately absent from config/campylobacter_t6ss.tsv. The first stage 5 run searched it
and it hit all 24 C. jejuni panel genomes, including every genome carrying none of tssB, tssC or hcp,
because ClpV belongs to the ClpA/ClpB chaperone family that every genome carries. A query matching every
genome says nothing about the cluster and only inflates the locus count by one, so it was dropped and the
T6SS denominator is 10 rather than 11. (The panel files are plain TSV read with csv.DictReader, which has
no comment syntax - a `#` line becomes a row of None values - so this note lives here, not in the file.)

The resistance determinants - gyrA, tet(O), erm(B) and the 23S positions - come from AMRFinderPlus with
`--organism Campylobacter`, which is what resolves a point mutation rather than gene presence. A
determinant AMRFinderPlus did not report is written into amr.tsv as absent at its thresholds, with a note
saying so, rather than being left out of the table where absence and silence look the same.

Outputs in results/campylobacter_check: refs/ and ref_meta.tsv (stage 1); bins.list, bins_selected.tsv,
skani.tsv, bin_skani.tsv, ani_long.tsv and ani_summary.tsv (stage 2).
Run: snakemake campylobacter_check --nolock --allowed-rules $(grep -o '^rule campylobacter_check[a-z_]*'
workflow/rules/campylobacter_check.smk | cut -d' ' -f2 | paste -sd,)
"""

CCK = config["campylobacter_check"]
CCKW = f"{RESULTS}/campylobacter_check"
CCK_SCRIPT = f"{workflow.basedir}/scripts/campylobacter_check.py"
CCK_PANEL_SETTINGS = json.dumps(
    {k: CCK[k] for k in ("expected_references", "min_per_group", "min_jejuni_per_origin")},
    separators=(",", ":"))
CCK_BIN_SETTINGS = json.dumps({k: CCK[k] for k in ("bins", "expected_per_target")},
                              separators=(",", ":"))
CCK_ANI_SETTINGS = json.dumps(
    {k: CCK[k] for k in ("skani_screen_identity", "ani_trusted_identity", "report_top_n")},
    separators=(",", ":"))
CCKD = f"{CCK['work_dir'].rstrip('/')}"
CCK_TREE_SETTINGS = json.dumps(
    {k: CCK[k] for k in ("ortholog_min_identity", "ortholog_min_coverage", "core_min_occupancy",
                         "min_core_genes", "max_core_genes")},
    separators=(",", ":"))
CCK_TIP_SETTINGS = json.dumps(
    {"max_sister_tips": CCK["max_sister_tips"], "bins_selected": f"{CCKW}/bins_selected.tsv"},
    separators=(",", ":"))
CCK_NICE = f"nice -n {CCK['nice']}"
CCK_README = f"{workflow.basedir}/../docs/campylobacter_check/README.md"
CCK_DBS = ",".join(f"{name}={as_db(path)}" for name, path in CCK["sequence_databases"].items())
CCK_MARKER_SETTINGS = json.dumps(
    {k: CCK[k] for k in ("blast_task", "evalue", "max_target_seqs", "blast_min_identity",
                         "min_identity", "min_coverage")},
    separators=(",", ":"))
CCK_T6SS_SETTINGS = json.dumps(
    {"blast_task": CCK["blast_task"], "evalue": CCK["evalue"],
     "max_target_seqs": CCK["max_target_seqs"], "blast_min_identity": CCK["blast_min_identity"],
     "min_identity": CCK["t6ss_min_identity"], "min_coverage": CCK["t6ss_min_coverage"]},
    separators=(",", ":"))
CCK_MARKERS_TABLE_SETTINGS = json.dumps(
    {"locus_partial_min": CCK["locus_partial_min"], "amr_determinants": CCK["amr_determinants"],
     "bins_selected": f"{CCKW}/bins_selected.tsv"},
    separators=(",", ":"))
CCK_READ_SETTINGS = json.dumps(
    {"samples": CCK["read_samples"],
     "samples_host": {k: v["host"] for k, v in CCK["read_samples_meta"].items()}},
    separators=(",", ":"))
CCK_MLST_SETTINGS = json.dumps(
    {"mlst_scheme": CCK["mlst_scheme"],
     "min_panel_clonal_complexes": CCK["min_panel_clonal_complexes"],
     "combine": CCK["combine"],
     "samples": CCK["read_samples"],
     "samples_host": {k: v["host"] for k, v in CCK["read_samples_meta"].items()}},
    separators=(",", ":"))


rule campylobacter_check_refs:
    """The pinned RefSeq panel, md5-checked against each assembly's md5checksums.txt."""
    input:
        references=CCK["references"],
        script=CCK_SCRIPT,
    output:
        refs=directory(f"{CCKW}/refs"),
        meta=f"{CCKW}/ref_meta.tsv",
    params:
        cache=CCK["ref_cache"],
        settings=CCK_PANEL_SETTINGS,
    log:
        f"{LOGS}/campylobacter_check/refs.log",
    shell:
        "python -I {input.script} refs {input.references} '{params.cache}' {output.refs} {output.meta} "
        "'{params.settings}' > {log} 2>&1"


rule campylobacter_check_bins:
    """The twelve target bins, with the CheckM2 and GTDB-Tk record the existing tables already hold."""
    input:
        # Paths, not rules.<rule>.output, so the rule reads the existing binning and funcgen tables.
        funcgen=CCK["funcgen_bins"],
        bins=f"{BINA}/all/bins.tsv",
        script=CCK_SCRIPT,
    output:
        listing=f"{CCKW}/bins.list",
        selected=f"{CCKW}/bins_selected.tsv",
    params:
        settings=CCK_BIN_SETTINGS,
        bin_dir=BINA,
    log:
        f"{LOGS}/campylobacter_check/bins.log",
    shell:
        "python -I {input.script} bins {input.funcgen} {input.bins} {params.bin_dir} "
        "'{params.settings}' {output.listing} {output.selected} > {log} 2>&1"


rule campylobacter_check_skani:
    """skani over every bin x panel-genome pair."""
    input:
        bins=rules.campylobacter_check_bins.output.listing,
        meta=rules.campylobacter_check_refs.output.meta,
        refs=rules.campylobacter_check_refs.output.refs,
    output:
        f"{CCKW}/skani.tsv",
    params:
        args=CCK["skani_args"],
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/skani.log",
    benchmark:
        f"{BENCH}/campylobacter_check/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {output}.refs; "
        "skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} -o {output}; "
        "rm {output}.refs; skani --version) > {log} 2>&1"


rule campylobacter_check_bin_skani:
    """skani over every bin x bin pair, so the ten mallard bins can be read against each other."""
    input:
        bins=rules.campylobacter_check_bins.output.listing,
    output:
        f"{CCKW}/bin_skani.tsv",
    params:
        args=CCK["skani_args"],
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/bin_skani.log",
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; skani dist --ql {input.bins} --rl {input.bins} -t {threads} {params.args} "
        "-o {output}; skani --version) > {log} 2>&1"


rule campylobacter_check_ani:
    """The completeness and ANI tables: one row per bin x subject, plus the per-bin summary."""
    input:
        selected=rules.campylobacter_check_bins.output.selected,
        meta=rules.campylobacter_check_refs.output.meta,
        skani=rules.campylobacter_check_skani.output,
        bin_skani=rules.campylobacter_check_bin_skani.output,
        script=CCK_SCRIPT,
    output:
        long=f"{CCKW}/ani_long.tsv",
        summary=f"{CCKW}/ani_summary.tsv",
    params:
        settings=CCK_ANI_SETTINGS,
    log:
        f"{LOGS}/campylobacter_check/ani.log",
    shell:
        "python -I {input.script} ani {input.selected} {input.meta} {input.skani} {input.bin_skani} "
        "'{params.settings}' {output.long} {output.summary} > {log} 2>&1"


rule campylobacter_check_genomes:
    """The bins and the panel genomes as one table for the tree."""
    input:
        bins=rules.campylobacter_check_bins.output.listing,
        selected=rules.campylobacter_check_bins.output.selected,
        meta=rules.campylobacter_check_refs.output.meta,
        refs=rules.campylobacter_check_refs.output.refs,
        script=CCK_SCRIPT,
    output:
        table=f"{CCKW}/genomes.tsv",
        listing=f"{CCKW}/genomes.list",
    log:
        f"{LOGS}/campylobacter_check/genomes.log",
    shell:
        "python -I {input.script} genomes {input.bins} {input.selected} {input.meta} {input.refs} "
        "{output.table} {output.listing} > {log} 2>&1"


rule campylobacter_check_proteins:
    """pyrodigal gene calls for every genome of the comparison."""
    input:
        genomes=rules.campylobacter_check_genomes.output.table,
        script=CCK_SCRIPT,
    output:
        proteins=directory(f"{CCKD}/proteins"),
        table=f"{CCKW}/proteins.tsv",
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/proteins.log",
    benchmark:
        f"{BENCH}/campylobacter_check/proteins.tsv"
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{CCK_NICE} python -I {input.script} proteins {input.genomes} {output.proteins} {threads} "
        "{output.table} > {log} 2>&1"


rule campylobacter_check_orthologs:
    """DIAMOND blastp of every genome's proteins against the seed proteome."""
    input:
        proteins=rules.campylobacter_check_proteins.output.proteins,
        genomes=rules.campylobacter_check_genomes.output.table,
    output:
        hits=directory(f"{CCKD}/orthologs"),
    params:
        seed=CCK["seed_genome"],
        evalue=CCK["ortholog_evalue"],
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/orthologs.log",
    benchmark:
        f"{BENCH}/campylobacter_check/orthologs.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        mkdir -p {output.hits}
        {CCK_NICE} diamond makedb --in {input.proteins}/{params.seed}.faa             --db {output.hits}/seed --threads {threads} --quiet
        tail -n +2 {input.genomes} | cut -f1 | while read -r g; do
            {CCK_NICE} diamond blastp --query {input.proteins}/"$g".faa --db {output.hits}/seed                 --outfmt 6 qseqid sseqid pident length qlen slen qstart qend evalue bitscore                 --evalue {params.evalue} --max-target-seqs 1 --threads {threads} --quiet                 --out {output.hits}/"$g".tsv
            echo "$g $(wc -l < {output.hits}/"$g".tsv)"
        done
        """


rule campylobacter_check_core:
    """The single-copy core gene set and one unaligned FASTA per core gene."""
    input:
        genomes=rules.campylobacter_check_genomes.output.table,
        orthologs=rules.campylobacter_check_orthologs.output.hits,
        proteins=rules.campylobacter_check_proteins.output.proteins,
        script=CCK_SCRIPT,
    output:
        genes=directory(f"{CCKD}/core_genes"),
        core=f"{CCKW}/core_genes.tsv",
        occupancy=f"{CCKW}/core_gene_occupancy.tsv",
    params:
        settings=CCK_TREE_SETTINGS,
    log:
        f"{LOGS}/campylobacter_check/core.log",
    shell:
        "{CCK_NICE} python -I {input.script} core {input.genomes} {input.orthologs} {input.proteins} "
        "'{params.settings}' {output.genes} {output.core} {output.occupancy} > {log} 2>&1"


rule campylobacter_check_align:
    """MAFFT on every core gene."""
    input:
        genes=rules.campylobacter_check_core.output.genes,
        core=rules.campylobacter_check_core.output.core,
    output:
        alignments=directory(f"{CCKD}/core_alignments"),
    params:
        options=CCK["mafft_options"],
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/align.log",
    benchmark:
        f"{BENCH}/campylobacter_check/align.tsv"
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
            {CCK_NICE} mafft {params.options} --thread {threads} "$f"                 > {output.alignments}/"$base".aln.faa
            n=$((n + 1))
        done
        echo "aligned core genes: $n"
        """


rule campylobacter_check_supermatrix:
    """Concatenate the core-gene alignments into a partitioned supermatrix."""
    input:
        alignments=rules.campylobacter_check_align.output.alignments,
        genomes=rules.campylobacter_check_genomes.output.table,
        core=rules.campylobacter_check_core.output.core,
        script=CCK_SCRIPT,
    output:
        fasta=f"{CCKD}/supermatrix.faa",
        partitions=f"{CCKD}/supermatrix.partitions.txt",
        taxa=f"{CCKW}/supermatrix_taxa.tsv",
    log:
        f"{LOGS}/campylobacter_check/supermatrix.log",
    shell:
        "{CCK_NICE} python -I {input.script} supermatrix {input.alignments} {input.genomes} {input.core} "
        "{output.fasta} {output.partitions} {output.taxa} > {log} 2>&1"


rule campylobacter_check_tree:
    """FastTree on the supermatrix."""
    input:
        fasta=rules.campylobacter_check_supermatrix.output.fasta,
    output:
        tree=f"{CCKW}/core_gene_tree.nwk",
    params:
        options=CCK["fasttree_options"],
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/tree.log",
    benchmark:
        f"{BENCH}/campylobacter_check/tree.tsv"
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "({CCK_NICE} FastTree {params.options} {input.fasta} > {output.tree}) 2> {log}"


rule campylobacter_check_tips:
    """Tip labels of the tree and where each bin sits in it."""
    input:
        genomes=rules.campylobacter_check_genomes.output.table,
        core=rules.campylobacter_check_core.output.core,
        tree=rules.campylobacter_check_tree.output.tree,
        selected=rules.campylobacter_check_bins.output.selected,
        script=CCK_SCRIPT,
    output:
        tips=f"{CCKW}/tree_tips.tsv",
        summary=f"{CCKW}/tree_summary.tsv",
    params:
        settings=CCK_TIP_SETTINGS,
    log:
        f"{LOGS}/campylobacter_check/tips.log",
    shell:
        "python -I {input.script} tips {input.genomes} {input.core} {input.tree} '{params.settings}' "
        "{output.tips} {output.summary} > {log} 2>&1"


rule campylobacter_check_mlst:
    """The seven-gene scheme on every bin and every panel genome."""
    input:
        bins=rules.campylobacter_check_bins.output.listing,
        meta=rules.campylobacter_check_refs.output.meta,
        refs=rules.campylobacter_check_refs.output.refs,
    output:
        raw=f"{CCKW}/mlst_raw.tsv",
        scheme_dir=f"{CCKW}/mlst_scheme_path.txt",
        profiles=f"{CCKW}/mlst_profiles.txt",
    params:
        scheme=CCK["mlst_scheme"],
        tmp=f"{CCKW}/mlst_tmp",
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/mlst.log",
    benchmark:
        f"{BENCH}/campylobacter_check/mlst.tsv"
    conda:
        "../../envs/mlst.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        mlst --version
        # The scheme and its profile table live inside the conda environment, so they are located from
        # the tool itself and stay pinned to the same scheme revision as the allele calls.
        db=$(dirname "$(readlink -f "$(command -v mlst)")")/../db/pubmlst/{params.scheme}
        realpath "$db" > {output.scheme_dir}
        cp "$db"/{params.scheme}.txt {output.profiles}
        md5sum "$db"/{params.scheme}.txt "$db"/*.tfa
        mkdir -p {params.tmp}
        tail -n +2 {input.meta} | cut -f2 | sed 's|$|.fna|; s|^|{input.refs}/|' > {params.tmp}/refs.txt
        # mlst unpacks every input into TMPDIR before blastn, so it gets a directory of its own.
        TMPDIR=$(realpath {params.tmp}) mlst --scheme {params.scheme} --threads {threads}             $(cat {input.bins}) $(cat {params.tmp}/refs.txt) > {output.raw}
        rm -rf {params.tmp}
        """


rule campylobacter_check_loci:
    """Where the seven loci sit in NCTC 11168, from the scheme's own allele sequences."""
    input:
        scheme_dir=rules.campylobacter_check_mlst.output.scheme_dir,
        refs=rules.campylobacter_check_refs.output.refs,
        script=CCK_SCRIPT,
    output:
        bed=f"{CCKW}/mlst_loci.bed",
        table=f"{CCKW}/mlst_loci.tsv",
    params:
        reference=CCK["read_reference"],
    log:
        f"{LOGS}/campylobacter_check/loci.log",
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastn -version; python -I {input.script} loci $(cat {input.scheme_dir}) "
        "{input.refs}/{params.reference}.fna $(command -v blastn) $(command -v makeblastdb) "
        "{output.bed} {output.table}) > {log} 2>&1"


rule campylobacter_check_consensus:
    """Per-locus pileup consensus and depth from the existing Stage 3k BAMs."""
    input:
        bed=rules.campylobacter_check_loci.output.bed,
        refs=rules.campylobacter_check_refs.output.refs,
    output:
        directory(f"{CCKW}/read_consensus"),
    params:
        bam_dir=CCK["read_bam_dir"],
        bam_suffix=CCK["read_bam_suffix"],
        runs=" ".join(sorted(CCK["read_samples"].values())),
        reference=CCK["read_reference"],
        min_depth=CCK["read_min_depth"],
        min_mapq=CCK["read_min_mapq"],
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/consensus.log",
    conda:
        "../../envs/samtools.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        samtools --version | head -1
        mkdir -p {output}
        for run in {params.runs}; do
            bam={params.bam_dir}/"$run".{params.bam_suffix}
            [ -f "$bam" ] || {{ echo "missing BAM $bam"; exit 1; }}
            : > {output}/"$run".consensus.fa
            : > {output}/"$run".depth.tsv
            while read -r contig start end locus; do
                region="$contig:$((start + 1))-$end"
                # One record per locus, named by the locus, so the allele lookup can find it.
                {CCK_NICE} samtools consensus -r "$region" --min-depth {params.min_depth}                     --min-MQ {params.min_mapq} --show-del no --show-ins no                     -a "$bam" 2>/dev/null | sed "1s|.*|>$locus|"                     >> {output}/"$run".consensus.fa
                {CCK_NICE} samtools depth -a -r "$region" -Q {params.min_mapq} "$bam"                     | awk -v l="$locus" -v d={params.min_depth} '{{t += $3; if ($3 >= d) c++}} END {{printf "%s\t%d\t%.4f\n", l, c + 0, NR ? t / NR : 0}}'                     >> {output}/"$run".depth.tsv
            done < {input.bed}
            echo "$run"; cat {output}/"$run".depth.tsv
        done
        """


rule campylobacter_check_read_mlst:
    """The allele of each locus called from the read pileup of the two samples."""
    input:
        bed=rules.campylobacter_check_loci.output.bed,
        scheme_dir=rules.campylobacter_check_mlst.output.scheme_dir,
        consensus=rules.campylobacter_check_consensus.output,
        script=CCK_SCRIPT,
    output:
        f"{CCKW}/read_mlst.tsv",
    params:
        settings=CCK_READ_SETTINGS,
    log:
        f"{LOGS}/campylobacter_check/read_mlst.log",
    shell:
        "python -I {input.script} readmlst {input.bed} $(cat {input.scheme_dir}) {input.consensus} "
        "'{params.settings}' {output} > {log} 2>&1"


rule campylobacter_check_mlst_table:
    """Sequence type and clonal complex per bin, per panel genome and per read-level sample."""
    input:
        raw=rules.campylobacter_check_mlst.output.raw,
        profiles=rules.campylobacter_check_mlst.output.profiles,
        reads=rules.campylobacter_check_read_mlst.output,
        selected=rules.campylobacter_check_bins.output.selected,
        meta=rules.campylobacter_check_refs.output.meta,
        script=CCK_SCRIPT,
    output:
        table=f"{CCKW}/mlst.tsv",
        panel=f"{CCKW}/mlst_panel.tsv",
    params:
        settings=CCK_MLST_SETTINGS,
    log:
        f"{LOGS}/campylobacter_check/mlst_table.log",
    shell:
        "python -I {input.script} mlst_table {input.raw} {input.reads} {input.selected} {input.meta} "
        "{input.profiles} '{params.settings}' {output.table} {output.panel} > {log} 2>&1"


rule campylobacter_check_queries:
    """Panel query sequences, by gene symbol and by the organism the VFDB description names."""
    input:
        genes=CCK["genes"],
        databases=[as_db(p) for p in CCK["sequence_databases"].values()],
        script=CCK_SCRIPT,
    output:
        fasta=f"{CCKW}/queries.fna",
        meta=f"{CCKW}/query_meta.tsv",
    params:
        databases=CCK_DBS,
    log:
        f"{LOGS}/campylobacter_check/queries.log",
    shell:
        "python -I {input.script} queries {input.genes} '{params.databases}' nucleotide {output.fasta} "
        "{output.meta} > {log} 2>&1"


rule campylobacter_check_t6ss_queries:
    """T6SS core proteins, translated from the same databases: VFDB has no Campylobacter T6SS entry."""
    input:
        genes=CCK["t6ss_genes"],
        databases=[as_db(p) for p in CCK["sequence_databases"].values()],
        script=CCK_SCRIPT,
    output:
        fasta=f"{CCKW}/t6ss_queries.faa",
        meta=f"{CCKW}/t6ss_query_meta.tsv",
    params:
        databases=CCK_DBS,
    log:
        f"{LOGS}/campylobacter_check/t6ss_queries.log",
    shell:
        "python -I {input.script} queries {input.genes} '{params.databases}' protein {output.fasta} "
        "{output.meta} > {log} 2>&1"


rule campylobacter_check_markers:
    """blastn of every panel query against every bin and every panel genome."""
    input:
        queries=rules.campylobacter_check_queries.output.fasta,
        meta=rules.campylobacter_check_queries.output.meta,
        genomes=rules.campylobacter_check_genomes.output.table,
        script=CCK_SCRIPT,
    output:
        f"{CCKW}/marker_hits.tsv",
    params:
        settings=CCK_MARKER_SETTINGS,
        tmp=f"{CCKW}/markers_tmp",
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/markers.log",
    benchmark:
        f"{BENCH}/campylobacter_check/markers.tsv"
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastn -version; {CCK_NICE} python -I {input.script} markers {input.queries} "
        "{input.meta} {input.genomes} $(command -v blastn) $(command -v makeblastdb) {threads} "
        "'{params.settings}' {params.tmp} {output}; rm -rf {params.tmp}) > {log} 2>&1"


rule campylobacter_check_t6ss:
    """tblastn of the translated T6SS queries against every bin and every panel genome."""
    input:
        queries=rules.campylobacter_check_t6ss_queries.output.fasta,
        meta=rules.campylobacter_check_t6ss_queries.output.meta,
        genomes=rules.campylobacter_check_genomes.output.table,
        script=CCK_SCRIPT,
    output:
        f"{CCKW}/t6ss_hits.tsv",
    params:
        settings=CCK_T6SS_SETTINGS,
        tmp=f"{CCKW}/t6ss_tmp",
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/t6ss.log",
    benchmark:
        f"{BENCH}/campylobacter_check/t6ss.tsv"
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; tblastn -version; {CCK_NICE} python -I {input.script} markers {input.queries} "
        "{input.meta} {input.genomes} $(command -v tblastn) $(command -v makeblastdb) {threads} "
        "'{params.settings}' {params.tmp} {output}; rm -rf {params.tmp}) > {log} 2>&1"


rule campylobacter_check_amrfinder_one:
    """AMRFinderPlus with --organism Campylobacter on one target bin, for the point mutations."""
    input:
        bins=rules.campylobacter_check_bins.output.listing,
    output:
        f"{CCKW}/amrfinder/{{cck_bin}}.tsv",
    params:
        db=CCK["amrfinder_db"],
        organism=CCK["amrfinder_organism"],
    threads: CCK["threads"]
    log:
        f"{LOGS}/campylobacter_check/amrfinder.{{cck_bin}}.log",
    conda:
        "../../envs/amrfinderplus.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        # bins.list holds .../runs/<run>/refined_bins/<bin>.fa, so the wildcard is split back into the
        # two parts the path keeps apart rather than matched as one `<run>__<bin>` string.
        run=$(echo {wildcards.cck_bin} | sed 's|__.*||')
        name=$(echo {wildcards.cck_bin} | sed 's|.*__||')
        fasta=$(grep -F "/$run/refined_bins/$name.fa" {input.bins} || true)
        [ -n "$fasta" ] || {{ echo "no FASTA for {wildcards.cck_bin} in {input.bins}"; exit 1; }}
        {CCK_NICE} amrfinder -n "$fasta" --organism {params.organism} --plus -d {params.db}             --threads {threads} --name {wildcards.cck_bin} -o {output}
        """


rule campylobacter_check_amrfinder:
    """Those per-bin AMRFinderPlus tables in one file."""
    input:
        tables=expand(f"{CCKW}/amrfinder/{{cck_bin}}.tsv", cck_bin=sorted(CCK["bins"])),
    output:
        f"{CCKW}/amrfinder.tsv",
    log:
        f"{LOGS}/campylobacter_check/amrfinder.log",
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        head -1 {input.tables[0]} > {output}
        for t in {input.tables}; do tail -n +2 "$t" >> {output}; done
        wc -l {output}
        """


rule campylobacter_check_markers_table:
    """The marker table: every panel gene per genome, the locus calls, and the resistance determinants."""
    input:
        markers=rules.campylobacter_check_markers.output,
        t6ss=rules.campylobacter_check_t6ss.output,
        genes=CCK["genes"],
        t6ss_genes=CCK["t6ss_genes"],
        genomes=rules.campylobacter_check_genomes.output.table,
        amrfinder=rules.campylobacter_check_amrfinder.output,
        selected=rules.campylobacter_check_bins.output.selected,
        script=CCK_SCRIPT,
        readme=CCK_README,
    output:
        table=f"{CCKW}/markers.tsv",
        long=f"{CCKW}/markers_long.tsv",
        amr=f"{CCKW}/amr.tsv",
        readme=f"{CCKW}/README.md",
    params:
        settings=CCK_MARKERS_TABLE_SETTINGS,
    log:
        f"{LOGS}/campylobacter_check/markers_table.log",
    shell:
        "(set -e; python -I {input.script} markers_table {input.markers} {input.t6ss} {input.genes} "
        "{input.t6ss_genes} {input.genomes} {input.amrfinder} '{params.settings}' {output.table} "
        "{output.long} {output.amr}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule campylobacter_check:
    """Target: the Campylobacter genome check, stages 1-5."""
    input:
        rules.campylobacter_check_refs.output,
        rules.campylobacter_check_ani.output,
        rules.campylobacter_check_tips.output,
        rules.campylobacter_check_mlst_table.output,
        rules.campylobacter_check_markers_table.output,

"""Vibrio typing, target `vibrio_typing`.

Two calls for the one Vibrio bin of the analysis set, SRR31861038__bin.21 of the Nathusius bat
BA05554F: the seven-gene MLST sequence type, and the serogroup read off the O-antigen gene cluster.
It runs on top of workflow/rules/vibrio_check.smk, whose panel, verified reference copies and bin
selection it reuses rather than repeating - the bin is the genome that check already confirmed is in
the analysis set and is GTDB Vibrio cholerae.

Stage 1, MLST. `mlst` runs the PubMLST `vcholerae` scheme, the seven-locus scheme
(adk, gyrB, mdh, metE, pntA, purM, pyrC), over the bin and all 35 panel genomes, so the bin's profile
is read beside the pandemic, non-pandemic, environmental, waterbird and V. paracholerae references of
the same run. The scheme and its profile table are located from the mlst binary itself, so the allele
calls and the ST lookup come from one pinned database copy. A locus `mlst` reports as `~n` (nearest
allele) or `n?` (partial) is not an exact call and cannot enter an ST lookup; where the profile is
novel, `mlst_nearest_profiles.tsv` records how many of the seven alleles the closest named STs share,
so a novel type is reported as a distance from the scheme and not only as a blank.

Stage 2, the O-antigen gene cluster. In V. cholerae the cluster sits between two conserved genes,
gmhD and rjg, which lie outside the serogroup-specific part and are present whatever the serogroup is.
The rules take those two genes from the O1 reference N16961, locate them in every panel genome and in
the bin, and keep the sequence they bracket as that genome's cluster. A metagenomic assembly can break
inside the cluster, which is repeat-rich and carries IS copies, so the bin's flanks may sit on two
contigs; the run then keeps the cluster-facing end of each contig and reports the cluster as the
fragments it is assembled in, rather than failing.

Stage 3, the serogroup call. Three readings of the same cluster:
  - `cluster_comparison.tsv`: how much of each panel genome's cluster the bin's cluster covers. A
    cluster of the same serogroup is nearly fully covered at high identity; clusters of different
    serogroups share only their conserved edges.
  - `serogroup_markers.tsv`: every annotated CDS of the O1 (wbe) and O139 (wbf) clusters, searched in
    the bin's cluster one gene at a time. This is the call that matters epidemiologically, and it is
    made gene by gene rather than from one summary number.
  - `cluster_orf_annotation.tsv`: the bin's own cluster ORFs, named by DIAMOND against the pinned
    reference proteomes. ORFs with no homologue in any reference are the positive evidence that the
    serogroup-specific part belongs to a serogroup the panel does not carry.
The summary reports a serogroup name only when a panel cluster is actually matched. Otherwise it
reports non-O1/non-O139 and says so: naming an O number would need a curated O-antigen cluster
database, which this workflow does not pin.

Everything runs at `threads` (4) and `nice -n 19`.

Outputs in results/vibrio_typing: annotations.tsv, mlst_raw.tsv, mlst_profiles.txt, mlst.tsv,
mlst_nearest_profiles.tsv, cluster_flanks.tsv, reference_clusters.tsv, bin_cluster.tsv,
cluster_comparison.tsv, serogroup_markers.tsv, cluster_orfs.tsv, cluster_orf_annotation.tsv,
typing_summary.tsv and the README.
Run: snakemake vibrio_typing --nolock --allowed-rules $(grep -o '^rule vibrio_typing[a-z_]*'
workflow/rules/vibrio_typing.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

VTY = config["vibrio_typing"]
VTYW = f"{RESULTS}/vibrio_typing"
VTYD = VTY["work_dir"].rstrip("/")
VTY_SCRIPT = f"{workflow.basedir}/scripts/vibrio_typing.py"
VTY_README = f"{workflow.basedir}/../docs/vibrio_typing/README.md"
VTY_NICE = f"nice -n {VTY['nice']}"
VTY_CHECK = f"{RESULTS}/vibrio_check"
VTY_MLST_SETTINGS = json.dumps({"mlst_scheme": VTY["mlst_scheme"],
                                "nearest_min_shared": VTY["nearest_min_shared"]},
                               separators=(",", ":"))
VTY_FLANK_SETTINGS = json.dumps({k: VTY[k] for k in ("anchor_reference", "anchor_contig",
                                                     "anchor_left", "anchor_right")}
                                | {"ref_dir": f"{VTY_CHECK}/refs"}, separators=(",", ":"))
VTY_BIN_SETTINGS = json.dumps({"flank_min_coverage": VTY["flank_min_coverage"]},
                              separators=(",", ":"))
VTY_CMP_SETTINGS = json.dumps({k: VTY[k] for k in ("cluster_evalue", "same_cluster_min_frac",
                                                   "same_cluster_min_identity")},
                              separators=(",", ":"))
VTY_MARKER_SETTINGS = json.dumps({k: VTY[k] for k in ("marker_references", "marker_evalue",
                                                      "gene_present_min_frac",
                                                      "gene_present_min_identity",
                                                      "gene_partial_min_frac")},
                                 separators=(",", ":"))
VTY_ORF_SETTINGS = json.dumps({"orf_min_identity": VTY["orf_min_identity"]}, separators=(",", ":"))
VTY_SUMMARY_SETTINGS = json.dumps({k: VTY[k] for k in ("same_cluster_min_frac", "no_match_call")},
                                  separators=(",", ":"))


rule vibrio_typing_annotations:
    """The pinned RefSeq annotation files: the two cluster GFFs and the reference proteomes."""
    input:
        annotations=VTY["annotations"],
        script=VTY_SCRIPT,
    output:
        annotations=directory(f"{VTYD}/annotations"),
        meta=f"{VTYW}/annotations.tsv",
    params:
        cache=VTY["annotation_cache"],
    log:
        f"{LOGS}/vibrio_typing/annotations.log",
    shell:
        "python -I {input.script} annotations {input.annotations} '{params.cache}' "
        "{output.annotations} {output.meta} > {log} 2>&1"


rule vibrio_typing_mlst:
    """The seven-gene scheme on the bin and every panel genome."""
    input:
        # Paths, not rules.<rule>.output: the bin list, the panel metadata and the verified reference
        # copies are the ones workflow/rules/vibrio_check.smk already produced for this bin.
        bins=f"{VTY_CHECK}/bins.list",
        meta=f"{VTY_CHECK}/ref_meta.tsv",
        refs=f"{VTY_CHECK}/refs",
    output:
        raw=f"{VTYW}/mlst_raw.tsv",
        scheme_dir=f"{VTYW}/mlst_scheme_path.txt",
        profiles=f"{VTYW}/mlst_profiles.txt",
    params:
        scheme=VTY["mlst_scheme"],
        tmp=f"{VTYD}/mlst_tmp",
    threads: VTY["threads"]
    log:
        f"{LOGS}/vibrio_typing/mlst.log",
    benchmark:
        f"{BENCH}/vibrio_typing/mlst.tsv"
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
        TMPDIR=$(realpath {params.tmp}) {VTY_NICE} mlst --scheme {params.scheme} \
            --threads {threads} $(cat {input.bins}) $(cat {params.tmp}/refs.txt) > {output.raw}
        rm -rf {params.tmp}
        """


rule vibrio_typing_mlst_table:
    """The allele calls read into one row per genome, with the nearest profiles for the bin."""
    input:
        raw=rules.vibrio_typing_mlst.output.raw,
        profiles=rules.vibrio_typing_mlst.output.profiles,
        selected=f"{VTY_CHECK}/bins_selected.tsv",
        meta=f"{VTY_CHECK}/ref_meta.tsv",
        script=VTY_SCRIPT,
    output:
        table=f"{VTYW}/mlst.tsv",
        nearest=f"{VTYW}/mlst_nearest_profiles.tsv",
    params:
        settings=VTY_MLST_SETTINGS,
    log:
        f"{LOGS}/vibrio_typing/mlst_table.log",
    shell:
        "python -I {input.script} mlst_table {input.raw} {input.selected} {input.meta} "
        "{input.profiles} '{params.settings}' {output.table} {output.nearest} > {log} 2>&1"


rule vibrio_typing_flanks:
    """gmhD and rjg, the two conserved genes that bracket the O-antigen cluster."""
    input:
        annotations=rules.vibrio_typing_annotations.output.annotations,
        meta=rules.vibrio_typing_annotations.output.meta,
        refs=f"{VTY_CHECK}/refs",
        script=VTY_SCRIPT,
    output:
        fasta=f"{VTYD}/cluster_flanks.fna",
        table=f"{VTYW}/cluster_flanks.tsv",
    params:
        settings=VTY_FLANK_SETTINGS,
    log:
        f"{LOGS}/vibrio_typing/flanks.log",
    shell:
        "python -I {input.script} flanks {input.annotations} {input.meta} '{params.settings}' "
        "{output.fasta} {output.table} > {log} 2>&1"


rule vibrio_typing_clusters:
    """The O-antigen cluster of every panel genome, as the sequence between the two flanks."""
    input:
        references=VTY["references"],
        flanks=rules.vibrio_typing_flanks.output.fasta,
        refs=f"{VTY_CHECK}/refs",
        script=VTY_SCRIPT,
    output:
        clusters=directory(f"{VTYD}/reference_clusters"),
        table=f"{VTYW}/reference_clusters.tsv",
    log:
        f"{LOGS}/vibrio_typing/clusters.log",
    benchmark:
        f"{BENCH}/vibrio_typing/clusters.tsv"
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastn -version; {VTY_NICE} python -I {input.script} clusters {input.references} "
        "{input.refs} {input.flanks} $(command -v blastn) {output.clusters} {output.table}) "
        "> {log} 2>&1"


rule vibrio_typing_bin_cluster:
    """The bin's own cluster, in the fragments the assembly carries it in."""
    input:
        bins=f"{VTY_CHECK}/bins.list",
        flanks=rules.vibrio_typing_flanks.output.fasta,
        script=VTY_SCRIPT,
    output:
        fasta=f"{VTYD}/bin_cluster.fna",
        table=f"{VTYW}/bin_cluster.tsv",
    params:
        settings=VTY_BIN_SETTINGS,
    log:
        f"{LOGS}/vibrio_typing/bin_cluster.log",
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; {VTY_NICE} python -I {input.script} bin_cluster {input.bins} {input.flanks} "
        "$(command -v blastn) '{params.settings}' {output.fasta} {output.table}) > {log} 2>&1"


rule vibrio_typing_cluster_cmp:
    """How much of each panel genome's cluster the bin's cluster covers."""
    input:
        fragments=rules.vibrio_typing_bin_cluster.output.fasta,
        clusters=rules.vibrio_typing_clusters.output.clusters,
        table=rules.vibrio_typing_clusters.output.table,
        script=VTY_SCRIPT,
    output:
        f"{VTYW}/cluster_comparison.tsv",
    params:
        settings=VTY_CMP_SETTINGS,
    log:
        f"{LOGS}/vibrio_typing/cluster_cmp.log",
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; {VTY_NICE} python -I {input.script} cluster_cmp {input.fragments} "
        "{input.clusters} {input.table} $(command -v blastn) '{params.settings}' {output}) "
        "> {log} 2>&1"


rule vibrio_typing_markers:
    """Every annotated CDS of the O1 and O139 clusters, searched in the bin's cluster."""
    input:
        annotations=rules.vibrio_typing_annotations.output.annotations,
        meta=rules.vibrio_typing_annotations.output.meta,
        clusters=rules.vibrio_typing_clusters.output.table,
        fragments=rules.vibrio_typing_bin_cluster.output.fasta,
        refs=f"{VTY_CHECK}/refs",
        script=VTY_SCRIPT,
    output:
        f"{VTYW}/serogroup_markers.tsv",
    params:
        settings=VTY_MARKER_SETTINGS,
    log:
        f"{LOGS}/vibrio_typing/markers.log",
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; {VTY_NICE} python -I {input.script} markers {input.annotations} {input.meta} "
        "{input.refs} {input.clusters} {input.fragments} $(command -v blastn) '{params.settings}' "
        "{output}) > {log} 2>&1"


rule vibrio_typing_orfs:
    """pyrodigal gene calls for the bin's cluster."""
    input:
        fragments=rules.vibrio_typing_bin_cluster.output.fasta,
        script=VTY_SCRIPT,
    output:
        proteins=f"{VTYD}/cluster_orfs.faa",
        table=f"{VTYW}/cluster_orfs.tsv",
    log:
        f"{LOGS}/vibrio_typing/orfs.log",
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{VTY_NICE} python -I {input.script} orfs {input.fragments} {output.proteins} "
        "{output.table} > {log} 2>&1"


rule vibrio_typing_orf_hits:
    """DIAMOND blastp of the cluster ORFs against the pinned reference proteomes."""
    input:
        proteins=rules.vibrio_typing_orfs.output.proteins,
        annotations=rules.vibrio_typing_annotations.output.annotations,
        meta=rules.vibrio_typing_annotations.output.meta,
    output:
        hits=f"{VTYD}/cluster_orf_hits.tsv",
    params:
        evalue=VTY["orf_evalue"],
        db=f"{VTYD}/reference_proteins",
    threads: VTY["threads"]
    log:
        f"{LOGS}/vibrio_typing/orf_hits.log",
    benchmark:
        f"{BENCH}/vibrio_typing/orf_hits.tsv"
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        diamond --version
        # One DIAMOND database over every pinned proteome, each protein id prefixed with its assembly
        # accession so the annotation step can name both the protein and the genome it came from.
        : > {params.db}.faa
        tail -n +2 {input.meta} | awk -F'\t' '$5 == "faa" {{print $1"\t"$6}}' | sort -u |
        while IFS=$'\t' read -r accession file; do
            zcat {input.annotations}/"$file" |
                sed "s|^>\([^ ]*\).*|>$accession\|\1|" >> {params.db}.faa
        done
        grep -c '^>' {params.db}.faa
        {VTY_NICE} diamond makedb --in {params.db}.faa --db {params.db} --threads {threads} --quiet
        {VTY_NICE} diamond blastp --query {input.proteins} --db {params.db} \
            --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore \
            --evalue {params.evalue} --max-target-seqs 5 --threads {threads} --quiet \
            --out {output.hits}
        wc -l < {output.hits}
        """


rule vibrio_typing_orf_annotation:
    """The best reference protein per cluster ORF, with its RefSeq product name."""
    input:
        hits=rules.vibrio_typing_orf_hits.output.hits,
        annotations=rules.vibrio_typing_annotations.output.annotations,
        meta=rules.vibrio_typing_annotations.output.meta,
        orfs=rules.vibrio_typing_orfs.output.table,
        script=VTY_SCRIPT,
    output:
        f"{VTYW}/cluster_orf_annotation.tsv",
    params:
        settings=VTY_ORF_SETTINGS,
    log:
        f"{LOGS}/vibrio_typing/orf_annotation.log",
    shell:
        "python -I {input.script} orf_annotation {input.hits} {input.annotations} {input.meta} "
        "{input.orfs} '{params.settings}' {output} > {log} 2>&1"


rule vibrio_typing_summary:
    """The sequence type and the serogroup call, with the evidence each one rests on."""
    input:
        mlst=rules.vibrio_typing_mlst_table.output.table,
        nearest=rules.vibrio_typing_mlst_table.output.nearest,
        bin_cluster=rules.vibrio_typing_bin_cluster.output.table,
        comparison=rules.vibrio_typing_cluster_cmp.output,
        markers=rules.vibrio_typing_markers.output,
        orfs=rules.vibrio_typing_orf_annotation.output,
        script=VTY_SCRIPT,
    output:
        summary=f"{VTYW}/typing_summary.tsv",
        readme=f"{VTYW}/README.md",
    params:
        settings=VTY_SUMMARY_SETTINGS,
        readme=VTY_README,
    log:
        f"{LOGS}/vibrio_typing/summary.log",
    shell:
        "(set -e; python -I {input.script} summary {input.mlst} {input.nearest} "
        "{input.bin_cluster} {input.comparison} {input.markers} {input.orfs} '{params.settings}' "
        "{output.summary}; cp {params.readme} {output.readme}) > {log} 2>&1"


rule vibrio_typing:
    """The whole typing chain."""
    input:
        rules.vibrio_typing_summary.output,
        rules.vibrio_typing_mlst_table.output.nearest,
        rules.vibrio_typing_orf_annotation.output,
        rules.vibrio_typing_flanks.output.table,
        rules.vibrio_typing_summary.output.readme,

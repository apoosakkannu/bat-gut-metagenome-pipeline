"""Vibrio marker genes and islands, target `vibrio_markers`.

One table for the one Vibrio bin of the analysis set, SRR31861038__bin.21 of the Nathusius bat
BA05554F: every standard V. cholerae marker gene and pathogenicity island with its identity, its
covered fraction and a present / partial / absent call, and for every marker the bin does not carry,
whether the unassembled part of the genome could hold it.

It runs on top of workflow/rules/vibrio_check.smk, whose panel, verified reference copies and bin
selection it reuses rather than repeating, and beside workflow/rules/vibrio_typing.smk, which makes
the sequence-type and serogroup calls for the same bin.

The marker set, config/vibrio_marker_genes.tsv:
  - CTX prophage: ctxA, ctxB, zot, ace
  - toxin-coregulated pilus and its regulators: tcpA, tcpP, tcpH, toxR, toxT
  - other toxins: hlyA, rtxA
  - type VI secretion: hcp (both chromosomal copies) and vasK
  - type III secretion: vcsC2, vcsN2, vspD
  - islands: VPI-1, VPI-2, VSP-I, VSP-II

Where each marker comes from. Thirteen of the genes and all four islands are cut out of the O1
reference N16961 by RefSeq locus tag, so their coordinates come from a checksummed annotation file
and not from a number written into a config. N16961 carries no type III secretion system, so
vcsC2, vcsN2 and vspD are cut out of DQ124262, the pinned 31,576 bp AM-19226 contig of Dziejman 2005,
which is the record that carries those published gene names. Two markers are pinned by locus tag
because the current RefSeq annotation does not use the name the request does: toxR (VC0984) has no
`gene=` attribute at all, and vasK (VCA0120) is now annotated `tssM`.

Each island is searched twice: once as the whole span between its first and last gene, and once as
every annotated CDS inside that span. A 39 kb island is never present or absent as one block in a
metagenomic assembly, and the per-CDS count is what makes a partial call readable.

The calls rest on the covered fraction of the marker and on identity weighted by covered bases, not
on the best alignment: a toxin gene whose first 200 bp align at 99% is not a present gene.

Every marker is also searched in all 35 panel genomes of the same run. That is the control the
absent calls rest on - the same code, on the same day, finds ctxA in the toxigenic references and
does not find it in the environmental ones - and it is reported in the summary as
`references_present` beside each call.

Everything runs at `threads` (4) and `nice -n 19`.

Outputs in results/vibrio_markers: marker_sources.tsv, markers.tsv, subjects.tsv, marker_hits.tsv,
marker_calls.tsv, island_cds.tsv, unassembled_capacity.tsv, marker_summary.tsv and the README.
Run: snakemake vibrio_markers --nolock --allowed-rules $(grep -o '^rule vibrio_markers[a-z_]*'
workflow/rules/vibrio_markers.smk | cut -d' ' -f2 | tr '\n' ' ')
"""

VMK = config["vibrio_markers"]
VMKW = f"{RESULTS}/vibrio_markers"
VMKD = VMK["work_dir"].rstrip("/")
VMK_SCRIPT = f"{workflow.basedir}/scripts/vibrio_markers.py"
VMK_README = f"{workflow.basedir}/../docs/vibrio_markers/README.md"
VMK_NICE = f"nice -n {VMK['nice']}"
VMK_CHECK = f"{RESULTS}/vibrio_check"
VMK_SEARCH_SETTINGS = json.dumps({k: VMK[k] for k in ("task", "evalue")}
                                 | {"threads": VMK["threads"]}, separators=(",", ":"))
VMK_CALL_SETTINGS = json.dumps({k: VMK[k] for k in ("present_min_frac", "present_min_identity",
                                                    "partial_min_frac", "partial_min_identity",
                                                    "hsp_min_identity", "hsp_min_length")},
                               separators=(",", ":"))
VMK_CAPACITY_SETTINGS = json.dumps({"basis": VMK["capacity_basis"]}, separators=(",", ":"))
VMK_SUMMARY_SETTINGS = json.dumps({"marker_order": VMK["marker_order"]}, separators=(",", ":"))


rule vibrio_markers_sources:
    """The pinned annotation records the marker coordinates are read from."""
    input:
        sources=VMK["sources"],
        script=VMK_SCRIPT,
    output:
        sources=directory(f"{VMKD}/sources"),
        meta=f"{VMKW}/marker_sources.tsv",
    params:
        cache=VMK["source_cache"],
    log:
        f"{LOGS}/vibrio_markers/sources.log",
    shell:
        "python -I {input.script} sources {input.sources} '{params.cache}' {output.sources} "
        "{output.meta} > {log} 2>&1"


rule vibrio_markers_extract:
    """Every marker cut out of its source genome, plus the per-CDS set of each island."""
    input:
        markers=VMK["markers"],
        sources=rules.vibrio_markers_sources.output.sources,
        meta=rules.vibrio_markers_sources.output.meta,
        # Not rules.<rule>.output: the verified reference copies are the ones
        # workflow/rules/vibrio_check.smk already produced and checksummed for this bin.
        refs=f"{VMK_CHECK}/refs",
        script=VMK_SCRIPT,
    output:
        fasta=f"{VMKD}/markers.fna",
        table=f"{VMKW}/markers.tsv",
    log:
        f"{LOGS}/vibrio_markers/extract.log",
    shell:
        "python -I {input.script} extract {input.markers} {input.sources} {input.meta} "
        "{input.refs} {output.fasta} {output.table} > {log} 2>&1"


rule vibrio_markers_subjects:
    """The genomes the markers are searched in: the bin, then all 35 panel references."""
    input:
        bins=f"{VMK_CHECK}/bins.list",
        selected=f"{VMK_CHECK}/bins_selected.tsv",
        meta=f"{VMK_CHECK}/ref_meta.tsv",
        refs=f"{VMK_CHECK}/refs",
    output:
        f"{VMKW}/subjects.tsv",
    log:
        f"{LOGS}/vibrio_markers/subjects.log",
    shell:
        r"""
        exec > {log} 2>&1
        set -e
        printf 'subject_id\trole\tgroup\tpath\n' > {output}
        # The bin ids are the ones vibrio_check selected, in the order it wrote them.
        paste <(tail -n +2 {input.selected} | cut -f1) <(cat {input.bins}) |
            awk -F'\t' '{{print $1"\tbin\tbat_bin\t"$2}}' >> {output}
        tail -n +2 {input.meta} |
            awk -F'\t' '{{print $2"\treference\t"$7"\t{input.refs}/"$2".fna"}}' >> {output}
        wc -l < {output}
        cut -f2 {output} | sort | uniq -c
        """


rule vibrio_markers_search:
    """Each marker against the bin and against every panel genome."""
    input:
        markers=rules.vibrio_markers_extract.output.fasta,
        subjects=rules.vibrio_markers_subjects.output,
        script=VMK_SCRIPT,
    output:
        f"{VMKW}/marker_hits.tsv",
    params:
        settings=VMK_SEARCH_SETTINGS,
    threads: VMK["threads"]
    log:
        f"{LOGS}/vibrio_markers/search.log",
    benchmark:
        f"{BENCH}/vibrio_markers/search.tsv"
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastn -version; {VMK_NICE} python -I {input.script} search {input.markers} "
        "{input.subjects} $(command -v blastn) '{params.settings}' {output}) > {log} 2>&1"


rule vibrio_markers_calls:
    """Coverage, identity and the present / partial / absent call per marker per genome."""
    input:
        hits=rules.vibrio_markers_search.output,
        markers=VMK["markers"],
        meta=rules.vibrio_markers_extract.output.table,
        subjects=rules.vibrio_markers_subjects.output,
        script=VMK_SCRIPT,
    output:
        calls=f"{VMKW}/marker_calls.tsv",
        islands=f"{VMKW}/island_cds.tsv",
    params:
        settings=VMK_CALL_SETTINGS,
    log:
        f"{LOGS}/vibrio_markers/calls.log",
    shell:
        "python -I {input.script} calls {input.hits} {input.markers} {input.meta} "
        "{input.subjects} '{params.settings}' {output.calls} {output.islands} > {log} 2>&1"


rule vibrio_markers_capacity:
    """For each absent marker: whether the unassembled part of the bin could hold it."""
    input:
        calls=rules.vibrio_markers_calls.output.calls,
        selected=f"{VMK_CHECK}/bins_selected.tsv",
        meta=rules.vibrio_markers_extract.output.table,
        ref_meta=f"{VMK_CHECK}/ref_meta.tsv",
        script=VMK_SCRIPT,
    output:
        f"{VMKW}/unassembled_capacity.tsv",
    params:
        settings=VMK_CAPACITY_SETTINGS,
    log:
        f"{LOGS}/vibrio_markers/capacity.log",
    shell:
        "python -I {input.script} capacity {input.calls} {input.selected} {input.meta} "
        "{input.ref_meta} '{params.settings}' {output} > {log} 2>&1"


rule vibrio_markers_summary:
    """The bin's marker table, each row with the panel control the call rests on."""
    input:
        calls=rules.vibrio_markers_calls.output.calls,
        capacity=rules.vibrio_markers_capacity.output,
        islands=rules.vibrio_markers_calls.output.islands,
        subjects=rules.vibrio_markers_subjects.output,
        script=VMK_SCRIPT,
    output:
        summary=f"{VMKW}/marker_summary.tsv",
        readme=f"{VMKW}/README.md",
    params:
        settings=VMK_SUMMARY_SETTINGS,
        readme=VMK_README,
    log:
        f"{LOGS}/vibrio_markers/summary.log",
    shell:
        "(set -e; python -I {input.script} summary {input.calls} {input.capacity} "
        "{input.islands} {input.subjects} '{params.settings}' {output.summary}; "
        "cp {params.readme} {output.readme}) > {log} 2>&1"


rule vibrio_markers:
    """The whole marker chain."""
    input:
        rules.vibrio_markers_summary.output,
        rules.vibrio_markers_capacity.output,
        rules.vibrio_markers_calls.output.islands,
        rules.vibrio_markers_extract.output.table,

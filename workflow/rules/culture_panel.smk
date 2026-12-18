"""Stage 3i/3j as rules: sample QC and the culture-comparable gene panel per `culture_panel.table_sets` entry (its
reads_resistance batches plus the controls), with the criteria of the bird run (commit 034c62e): the 37-gene panel
matched in every Stage 3b read and Stage 3c contig table row, a bowtie2 --very-sensitive-local search of the host-free
reads against the full ResFinder database (80 % identity, 50 % coverage, >= 5 pairs), support only from ResFinder /
AMRFinderPlus (KMA, blastn on AMR_CDS and the AMRFinderPlus tool calls on the assemblies), samples under 80 cells not
assessable. mcr hits below `culture_panel.mcr_min_identity` or named mcr-11+ are reported as mcr-like, not mcr-1 to
mcr-10. Host-free reads come from the Stage 3d locations (local copy, else fetched from S3 and removed after use).
The QC table also carries the Stage 3d Kraken2 read counts of those reads and `cells_per_million_bacterial_pairs`
beside `cells_per_million_pairs`; the contig route is built twice, with and without the bacteria-only contig
filter (results/contig_domain), and the two passes stand side by side in every summary table.
Target: `culture_panel`.
"""

CP = config["culture_panel"]
CPS = f"{RESULTS}/culture_panel_search"
CP_SETS = {name: RR_SETS[name] for name in CP["table_sets"]}
CP_RUNS = sorted({r for runs in CP_SETS.values() for r in runs})
CP_RESFINDER = f"{RR_DB}/resfinder/resfinder.fsa"
CP_AMRPROT = f"{as_db(AS['amrfinderplus_db'])}/AMRProt.fa"
CP_BT2 = [f"{CPS}/index/resfinder.{s}.bt2" for s in ("1", "2", "3", "4", "rev.1", "rev.2")]
# The two passes of the bacteria-only contig filter, and the key columns each summary table is merged on. The
# two raw hit lists are not merged: they are one row per call, and the filter deletes rows rather than lowering
# a number, so the filtered pass is written beside the unfiltered one instead.
CP_MERGE_SPECS = " ".join([
    "hits.tsv:run_accession,panel_gene",
    "presence_long.tsv:run_accession,panel_gene",
    "presence_matrix.tsv:run_accession",
    "host_summary.tsv:host,panel_gene",
    "host_summary_tet_family.tsv:host,gene_row",
    "host_summary_amrfinderplus_effect.tsv:host,panel_gene",
])
CP_RAW = "hits_all.tsv hits_all_card_internal.tsv"


rule culture_panel_index:
    """bowtie2 index of the full ResFinder database."""
    input:
        fasta=ancient(CP_RESFINDER),
    output:
        CP_BT2,
    params:
        prefix=f"{CPS}/index/resfinder",
    log:
        f"{LOGS}/culture_panel/index.log",
    threads: 4
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "bowtie2-build --threads {threads} {input.fasta} {params.prefix} > {log} 2>&1"


rule culture_panel_search:
    """Aligned host-free read pairs of one run against the full ResFinder database (culture_panel_search.sh)."""
    input:
        reads=rp_reads,
        index=CP_BT2,
    output:
        sam=f"{CPS}/{{run}}.sam.gz",
        done=f"{CPS}/{{run}}.done",
    params:
        prefix=f"{CPS}/index/resfinder",
        script=f"{workflow.basedir}/scripts/culture_panel_search.sh",
    log:
        f"{LOGS}/culture_panel/{{run}}.search.log",
    benchmark:
        f"{BENCH}/culture_panel/{{run}}.search.tsv"
    threads: CP["search_threads"]
    priority: 10
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "(rm -f {output.done}; bash {params.script} {wildcards.run} {input.reads[0]} {input.reads[1]} {params.prefix} "
        "{CPS} {threads}) > {log} 2>&1"


rule culture_panel_sample_qc:
    """Stage 3i sample QC (cells, detection limit, load tier, host-label check) of a table set."""
    input:
        sheet=SAMPLE_SHEET,
        done=lambda wc: [f"{os.path.dirname(rp_cells(r))}/done.tsv" for r in CP_SETS[wc.set]],
        kraken=lambda wc: [f"{RPW}/runs/{r}/kraken2_main.report" for r in CP_SETS[wc.set]],
        script=f"{workflow.basedir}/scripts/sample_qc.py",
    output:
        f"{RESULTS}/sample_qc_{{set}}/sample_qc.tsv",
    params:
        batches=lambda wc: ",".join(RR["table_sets"][wc.set] + ["controls"]),
        dirs=" ".join(RP["stage2_runs_dirs"]),
        kraken=lambda wc: f"{RPW}/runs/{{run}}/kraken2_main.report",
    log:
        f"{LOGS}/culture_panel/{{set}}.sample_qc.log",
    shell:
        "python -I {input.script} --samples {input.sheet} --batches {params.batches} --stage2-runs {params.dirs} "
        "--kraken2-reports '{params.kraken}' --out {output} > {log} 2>&1"


rule culture_panel_tables:
    """Per table set: hits, presence matrix/long, host summary, tet(O) family and AMRFinderPlus effect tables."""
    input:
        qc=rules.culture_panel_sample_qc.output[0],
        reads=ancient(f"{RRW}_{{set}}/hits_card_internal.tsv"),
        contigs=ancient(f"{ASW}_{{set}}/hits_card_internal.tsv"),
        search=lambda wc: [f"{CPS}/{r}.done" for r in CP_SETS[wc.set]],
        resfinder=ancient(CP_RESFINDER),
        amrprot=ancient(CP_AMRPROT),
        samtools=ancient(f"{RESULTS}/conda_envs/samtools.path"),
        script=f"{workflow.basedir}/scripts/culture_panel.py",
        labels=rules.contig_domain_table.output.labels,
        merge=f"{workflow.basedir}/scripts/bacteria_only_merge.py",
        cd_helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        **{k: f"{RESULTS}/culture_panel_{{set}}/{k}.tsv" for k in (
            "hits", "hits_all", "hits_all_card_internal", "presence_long", "presence_matrix", "host_summary",
            "host_summary_tet_family", "host_summary_amrfinderplus_effect")},
        hits_all_bo=f"{RESULTS}/culture_panel_{{set}}/hits_all_bacteria_only.tsv",
        hits_all_ci_bo=f"{RESULTS}/culture_panel_{{set}}/hits_all_card_internal_bacteria_only.tsv",
        changes=f"{RESULTS}/culture_panel_{{set}}/bacteria_only_changes.tsv",
    params:
        outdir=f"{RESULTS}/culture_panel_{{set}}",
        layers=f"{RESULTS}/culture_panel_{{set}}/.layers",
        genomad=lambda wc: f"{ASW}/runs/{{run}}/genomad/gn/{{run}}.contigs_annotate/{{run}}.contigs_genes.tsv",
        bam=lambda wc: f"{ASW}/runs/{{run}}/map/{{run}}.bam",
        mcr=CP["mcr_min_identity"],
    log:
        f"{LOGS}/culture_panel/{{set}}.tables.log",
    benchmark:
        f"{BENCH}/culture_panel/{{set}}.tables.tsv"
    shell:
        "(set -e; mkdir -p {params.layers}/all {params.layers}/bacteria_only; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd_labels=none; else cd_labels={input.labels}; fi; "
        "  python -I {input.script} --qc {input.qc} --reads-dirs $(dirname {input.reads}) "
        "    --contig-dirs $(dirname {input.contigs}) --search-dir {CPS} --resfinder-fasta {input.resfinder} "
        "    --amrprot {input.amrprot} --genomad-genes '{params.genomad}' --contig-bam '{params.bam}' "
        "    --samtools $(cat {input.samtools})/bin/samtools --mcr-min-identity {params.mcr} "
        "    --contig-domain-labels $cd_labels --outdir {params.layers}/$layer; "
        "done; "
        "for spec in {CP_MERGE_SPECS}; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} {params.layers}/all/$name {params.layers}/bacteria_only/$name $keys "
        "    {params.outdir}/$name {params.layers}/changes.$name; "
        "done; "
        "for name in {CP_RAW}; do "
        "  cp {params.layers}/all/$name {params.outdir}/$name; "
        "  cp {params.layers}/bacteria_only/$name {params.outdir}/${{name%.tsv}}_bacteria_only.tsv; "
        "done; "
        "head -1 {params.layers}/changes.hits.tsv > {output.changes}; "
        "tail -q -n +2 {params.layers}/changes.*.tsv >> {output.changes}) > {log} 2>&1"


rule culture_panel:
    input:
        [f"{RESULTS}/culture_panel_{s}/host_summary.tsv" for s in CP_SETS],

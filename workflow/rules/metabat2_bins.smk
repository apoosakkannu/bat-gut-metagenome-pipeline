"""Stage 3g: MetaBAT2-only binning of every Stage 3c assembly, as the ad-hoc 10-mallard Stage 3g run, for all hosts.

Per run: MetaBAT2 2.17 on the whole assembly (-m `min_contig`, fixed seed) with the Stage 3m contig depths (the same
jgi_summarize_bam_contig_depths call on the same Stage 3c BAM as the ad-hoc runs; the BAMs themselves were deleted to
free disk), CheckM2 1.0.2, Kraken2 majority genus and top two species per bin from the Stage 3c contig calls, and ANIb
against an NCBI reference genome of the bin's top species that is not Homo sapiens (one comparison per bin, time
limited). Per `metabat2_bins.table_sets` entry: the bin table and the target-family carrier contigs assigned to bins
(from the Stage 3c hits of the same set). Target: `metabat2_bins`.
"""

MB = config["metabat2_bins"]
MBW = f"{RESULTS}/stage3g_binning"
MB_SETS = {
    name: [r["run_accession"] for r in SAMPLES if r["batch"] in batches and r["group"] != "control"]
    for name, batches in MB["table_sets"].items()
}
MB_RUNS = sorted({r for runs in MB_SETS.values() for r in runs})


def mb_kraken2(run):
    return {k: f"{ASM}/{run}/kraken2/{f}" for k, f in (("report", "report.txt"), ("contigs", "contigs.tsv.gz"))}


rule metabat2_bins_metabat2:
    input:
        contigs=asm_contigs,
        depth=f"{BINW}/runs/{{run}}/depth.txt",
    output:
        directory(f"{MBW}/runs/{{run}}/bins"),
    params:
        min_len=MB["min_contig"],
        seed=MB["seed"],
    log:
        f"{LOGS}/metabat2_bins/{{run}}.metabat2.log",
    benchmark:
        f"{BENCH}/metabat2_bins/{{run}}.metabat2.tsv"
    threads: MB["metabat2_threads"]
    conda:
        "../../envs/metabat2.yaml"
    shell:
        "mkdir -p {output} && metabat2 -i {input.contigs} -a {input.depth} -o {output}/bin "
        "-m {params.min_len} -t {threads} --seed {params.seed} > {log} 2>&1"


rule metabat2_bins_checkm2:
    """CheckM2 of one run's bins, named <run>_bin.N (a header-only table when MetaBAT2 made no bin; completeness and
    contamination 0 with a note when none of the run's bins has a protein DIAMOND can annotate)."""
    input:
        rules.metabat2_bins_metabat2.output[0],
    output:
        f"{MBW}/runs/{{run}}/checkm2.tsv",
    params:
        db=BIN["checkm2_db"],
        work=f"{MBW}/runs/{{run}}/checkm2",
    log:
        f"{LOGS}/metabat2_bins/{{run}}.checkm2.log",
    benchmark:
        f"{BENCH}/metabat2_bins/{{run}}.checkm2.tsv"
    threads: MB["checkm2_threads"]
    conda:
        "../../envs/checkm2.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}/in; "
        "for f in {input}/bin.*.fa; do [ -e $f ] && ln -s $(realpath $f) {params.work}/in/{wildcards.run}_$(basename $f); done; "
        "if ls {params.work}/in | grep -q .; then "
        "if checkm2 predict -i {params.work}/in -x fa -o {params.work}/out -t {threads} --database_path {params.db} "
        "> {params.work}/checkm2.log 2>&1; then cat {params.work}/checkm2.log; cp {params.work}/out/quality_report.tsv {output}; "
        # tiny bins with no protein DIAMOND can annotate (low-biomass runs): CheckM2 exits; scored 0/0 and noted
        "elif grep -q 'No DIAMOND annotation was generated' {params.work}/checkm2.log; then cat {params.work}/checkm2.log; "
        "(printf 'Name\tCompleteness\tContamination\tAdditional_Notes\n'; for f in {params.work}/in/*.fa; do "
        "printf '%s\t0\t0\tno DIAMOND annotation (not scored by CheckM2)\n' $(basename $f .fa); done) > {output}; "
        "else cat {params.work}/checkm2.log; exit 1; fi; "
        "else printf 'Name\\tCompleteness\\tContamination\\n' > {output}; echo 'no bins'; fi; "
        "rm -rf {params.work}) > {log} 2>&1"


rule metabat2_bins_taxa:
    input:
        unpack(lambda wc: mb_kraken2(wc.run)),
        bins=rules.metabat2_bins_metabat2.output[0],
        depth=f"{BINW}/runs/{{run}}/depth.txt",
    output:
        taxa=f"{MBW}/runs/{{run}}/bin_taxa.tsv",
        jobs=f"{MBW}/runs/{{run}}/ani_jobs.tsv",
    log:
        f"{LOGS}/metabat2_bins/{{run}}.taxa.log",
    shell:
        "python -I workflow/scripts/metabat2_bin_taxa.py {wildcards.run} {input.bins} {input.depth} {input.report} "
        "{input.contigs} {output.taxa} {output.jobs} > {log} 2>&1"


rule metabat2_bins_refs:
    """NCBI reference genomes of every species named by an ANIb job (ad-hoc Stage 3g downloads reused)."""
    input:
        expand(f"{MBW}/runs/{{run}}/ani_jobs.tsv", run=MB_RUNS),
    output:
        f"{MBW}/refs/refs.tsv",
    params:
        cache=MB["refs_cache"] or "",
        dir=f"{MBW}/refs",
    log:
        f"{LOGS}/metabat2_bins/refs.log",
    benchmark:
        f"{BENCH}/metabat2_bins/refs.tsv"
    resources:
        fetch_slots=1,
    shell:
        "python -I workflow/scripts/metabat2_refs.py '{params.cache}' {params.dir} {input} > {log} 2>&1"


rule metabat2_bins_ani:
    input:
        jobs=rules.metabat2_bins_taxa.output.jobs,
        bins=rules.metabat2_bins_metabat2.output[0],
        refs=rules.metabat2_bins_refs.output[0],
    output:
        f"{MBW}/runs/{{run}}/ani.tsv",
    params:
        tmp=f"{MBW}/runs/{{run}}/ani_tmp",
        timeout=MB["ani_timeout_s"],
        anib=f"{workflow.basedir}/scripts/campylobacter_anib.py",
    log:
        f"{LOGS}/metabat2_bins/{{run}}.ani.log",
    benchmark:
        f"{BENCH}/metabat2_bins/{{run}}.ani.tsv"
    threads: MB["ani_threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        "bash workflow/scripts/metabat2_bins_ani.sh {input.jobs} {input.bins} $(dirname {input.refs}) {params.anib} "
        "{params.tmp} {params.timeout} {threads} {output} > {log} 2>&1"


def mb_run_files(run):
    return {
        "bins": f"{MBW}/runs/{run}/bins",
        "checkm2": f"{MBW}/runs/{run}/checkm2.tsv",
        "bin_taxa": f"{MBW}/runs/{run}/bin_taxa.tsv",
        "ani": f"{MBW}/runs/{run}/ani.tsv",
        "kraken2_report": mb_kraken2(run)["report"],
    }


rule metabat2_bins_tables:
    input:
        runs=lambda wc: [f for r in MB_SETS[wc.set] for f in mb_run_files(r).values()],
        refs=rules.metabat2_bins_refs.output[0],
        hits=f"{RESULTS}/stage3c_assembly_{{set}}/hits.tsv",
        stats=f"{RESULTS}/stage3c_assembly_{{set}}/assembly_stats.tsv",
    output:
        bins=f"{RESULTS}/stage3g_binning_{{set}}/bins.tsv",
        carriers=f"{RESULTS}/stage3g_binning_{{set}}/acquired_carrier_contigs_to_bins.tsv",
        settings=f"{MBW}/settings.{{set}}.json",
    params:
        settings=lambda wc, input, output: {
            "runs": MB_SETS[wc.set],
            "run_files": {r: mb_run_files(r) for r in MB_SETS[wc.set]},
            "refs": input.refs,
            "hits": input.hits,
            "assembly_stats": input.stats,
            "quality": BIN["quality"],
            "same_species_ani": MB["same_species"]["ani"],
            "same_species_af": MB["same_species"]["aligned_fraction"],
            "min_contig": MB["min_contig"],
            "out_bins": output.bins,
            "out_carriers": output.carriers,
        },
    log:
        f"{LOGS}/metabat2_bins/tables.{{set}}.log",
    run:
        import json

        with open(output.settings, "w") as h:
            json.dump(params.settings, h, indent=1)
        shell("python -I workflow/scripts/metabat2_bins_tables.py {output.settings} > {log} 2>&1")

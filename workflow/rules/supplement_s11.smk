"""Supplementary Table S11, public bat diet metagenomes, target `supplement_s11`.

One row per finished public bat sample (S11a): source project, host, assembly size and N50, bins by CheckM2 quality,
bacterial genera of the assembly (Kraken2 on the contigs, by assembled bp) and the GTDB names of the bins; one row per
bin (S11b); one column dictionary (S11_columns.tsv).

A sample counts as finished when `results/public_bats/<sample>/summary.tsv` exists (the last step of its chain), so
rerunning the target after more samples finish adds their rows; `supplement_s11.samples` overrides the selection.
Only the GTDB-Tk step is new per sample (`public_bats_gtdbtk`: classify_wf release 220 with the settings of
`funcgen_gtdbtk`, which named the Stage 3m bins); the rest joins existing tables.
"""

SUP11 = config["supplement_s11"]
SUP11W = f"{workflow.basedir}/../supplement"
SUP11_SAMPLES = SUP11["samples"] or [s for s in PB_ROWS if os.path.exists(f"{PBR}/{s}/summary.tsv")]
_sup11_unknown = set(SUP11_SAMPLES) - set(PB_ROWS)
if _sup11_unknown:
    raise WorkflowError(f"supplement_s11.samples not in public_bats.samples: {sorted(_sup11_unknown)}")


rule public_bats_gtdbtk:
    """GTDB-Tk classify_wf (release 220, as funcgen_gtdbtk) on every refined bin of one sample, named `<sample>__<bin>`."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules public_bats_gtdbtk` runs on the finished bins.
        bins=f"{PBS}/bins/refined_bins",
        checkm2=f"{PBS}/bins/refined_bins.checkm2.tsv",
    output:
        f"{PBS}/gtdbtk/gtdbtk.summary.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        data=FG["gtdbtk_data_dir"],
        work=f"{PBW}/gtdbtk/{{run}}",
        out=f"{PBS}/gtdbtk/out",
        pplacer_cpus=FG["gtdbtk_pplacer_cpus"],
        options=FG.get("gtdbtk_classify_options", "--skip_ani_screen"),
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.gtdbtk.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.gtdbtk.tsv"
    threads: SUP11["gtdbtk_threads"]
    resources:
        mem_mb=SUP11["gtdbtk_mem_mb"],
    conda:
        "../../envs/gtdbtk.yaml"
    shell:
        # No --scratch_dir: it moves pplacer's tree (~80 GB) from memory to disk, which filled the disk on 2026-11-22.
        "(set -e; rm -rf {params.work} {params.out}; mkdir -p {params.work}/genomes; "
        "tail -n +2 {input.checkm2} | cut -f1 | while read bin; do "
        "ln -s $(realpath {input.bins}/$bin.fa) {params.work}/genomes/{wildcards.run}__$bin.fa; done; "
        "n=$(ls {params.work}/genomes | wc -l); "
        "if [ $n -eq 0 ]; then printf 'user_genome\\tclassification\\n' > {output}; else "
        "export GTDBTK_DATA_PATH={params.data}; "
        "gtdbtk classify_wf --genome_dir {params.work}/genomes --extension fa --out_dir {params.out} --cpus {threads} "
        "--pplacer_cpus {params.pplacer_cpus} {params.options}; "
        "cat {params.out}/gtdbtk.bac120.summary.tsv > {output}.part; "
        "if [ -s {params.out}/gtdbtk.ar53.summary.tsv ]; then tail -n +2 {params.out}/gtdbtk.ar53.summary.tsv >> {output}.part; fi; "
        "rows=$(( $(wc -l < {output}.part) - 1 )); "
        "[ $rows -eq $n ] || {{ echo \"$rows GTDB-Tk rows for $n bins\"; exit 1; }}; mv {output}.part {output}; fi; "
        "rm -rf {params.work}) > {log} 2>&1"


rule supplement_s11:
    """S11a (per sample), S11b (per bin) and S11_columns.tsv (supplement_s11.py) for the finished public bat samples."""
    input:
        summary=expand(f"{PBR}/{{run}}/summary.tsv", run=SUP11_SAMPLES),
        checkm2=expand(f"{PBR}/{{run}}/bins/refined_bins.checkm2.tsv", run=SUP11_SAMPLES),
        labels=expand(f"{PBR}/{{run}}/contig_labels.tsv.gz", run=SUP11_SAMPLES),
        kraken2=expand(f"{PBR}/{{run}}/kraken2/report.txt", run=SUP11_SAMPLES),
        gtdbtk=expand(f"{PBR}/{{run}}/gtdbtk/gtdbtk.summary.tsv", run=SUP11_SAMPLES),
        selection=SUP11["selection"],
        bioprojects=SUP11["bioprojects"],
        script=f"{workflow.basedir}/scripts/supplement_s11.py",
    output:
        s11a=f"{SUP11W}/S11a_public_bat_samples.tsv",
        s11b=f"{SUP11W}/S11b_public_bat_bins.tsv",
        columns=f"{SUP11W}/S11_columns.tsv",
    params:
        settings=json.dumps({**SUP11, "samples": SUP11_SAMPLES, "results": PBR,
                             "sample_sheet": {s: PB_ROWS[s] for s in SUP11_SAMPLES},
                             "quality": BIN["quality"], "analysis_qualities": BIN["analysis_qualities"]},
                            separators=(",", ":")),
        settings_json=f"{LOGS}/supplement/s11_settings.json",
    log:
        f"{LOGS}/supplement/s11_public_bats.log",
    benchmark:
        f"{LOGS}/supplement/s11_public_bats.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell(
            "python -I {input.script} @{params.settings_json} {output.s11a} {output.s11b} {output.columns} > {log} 2>&1"
        )

"""CSC route: GTDB-Tk ONCE over all refined bins of a job set (target ALL), instead of one classify_wf per sample.

Same settings as public_bats_gtdbtk (GTDB-Tk 2.7.2, R232, ANI screen on, --place_species, no --scratch_dir); the reference data and
pplacer tree are loaded once for the whole set. Genome names are <sample>__<bin>, so the set table is split back into
results/public_bats_csc/<samples>/<sample>/gtdbtk/gtdbtk.summary.tsv for every sample (header only without bins), the
files the batch tables read. Used only when the runtime config has csc_set (scripts/csc/run_gtdbtk.sh --set ALL).
"""
CSC_SET_SAMPLES = CSC_SET["samples"]


rule csc_gtdbtk_set:
    input:
        bins=expand(f"{PBR}/{{run}}/bins/refined_bins", run=CSC_SET_SAMPLES),
        checkm2=expand(f"{PBR}/{{run}}/bins/refined_bins.checkm2.tsv", run=CSC_SET_SAMPLES),
    output:
        table=f"{RESULTS}/gtdbtk_set/{CSC_SET['name']}{CSC_SET.get('tag', '')}/gtdbtk.summary.tsv",
        per_sample=expand(f"{PBR}/{{run}}/gtdbtk/gtdbtk.summary.tsv", run=CSC_SET_SAMPLES),
    params:
        samples=CSC_SET_SAMPLES,
        pbr=PBR,
        data=FG["gtdbtk_data_dir"],
        work=f"{PBW}/gtdbtk_set",
        out=f"{RESULTS}/gtdbtk_set/{CSC_SET['name']}{CSC_SET.get('tag', '')}/out",
        pplacer_cpus=FG["gtdbtk_pplacer_cpus"],
        options=FG["gtdbtk_classify_options"],
    log:
        f"{LOGS}/gtdbtk_set_{CSC_SET['name']}{CSC_SET.get('tag', '')}.log",
    benchmark:
        f"{BENCH}/gtdbtk_set_{CSC_SET['name']}{CSC_SET.get('tag', '')}.tsv"
    threads: SUP11["gtdbtk_threads"]
    resources:
        mem_mb=SUP11["gtdbtk_mem_mb"],
    shell:
        "(set -e; rm -rf {params.work} {params.out}; mkdir -p {params.work}/genomes; "
        "for s in {params.samples}; do tail -n +2 {params.pbr}/$s/bins/refined_bins.checkm2.tsv | cut -f1 | "
        "while read bin; do ln -s $(realpath {params.pbr}/$s/bins/refined_bins/$bin.fa) {params.work}/genomes/${{s}}__$bin.fa; "
        "done; done; n=$(ls {params.work}/genomes | wc -l); echo \"$n bins of $(echo {params.samples} | wc -w) samples\"; "
        "if [ $n -eq 0 ]; then printf 'user_genome\\tclassification\\n' > {output.table}; else "
        "export GTDBTK_DATA_PATH={params.data}; "
        "gtdbtk classify_wf --genome_dir {params.work}/genomes --extension fa --out_dir {params.out} --cpus {threads} "
        "--pplacer_cpus {params.pplacer_cpus} {params.options}; "
        "cat {params.out}/gtdbtk.bac120.summary.tsv > {output.table}.part; "
        "if [ -s {params.out}/gtdbtk.ar53.summary.tsv ]; then tail -n +2 {params.out}/gtdbtk.ar53.summary.tsv >> {output.table}.part; fi; "
        "rows=$(( $(wc -l < {output.table}.part) - 1 )); "
        "[ $rows -eq $n ] || {{ echo \"$rows GTDB-Tk rows for $n bins\"; exit 1; }}; mv {output.table}.part {output.table}; fi; "
        "for s in {params.samples}; do mkdir -p {params.pbr}/$s/gtdbtk; "
        "awk -F'\\t' -v s=\"$s\" 'NR==1 || index($1, s \"__\") == 1' {output.table} > {params.pbr}/$s/gtdbtk/gtdbtk.summary.tsv; done; "
        "rm -rf {params.work}) > {log} 2>&1"


ruleorder: csc_gtdbtk_set > public_bats_gtdbtk

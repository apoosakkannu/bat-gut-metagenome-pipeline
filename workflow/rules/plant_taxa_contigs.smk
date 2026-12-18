"""Plant taxa contig hits: every Stage 3c contig of at least plant_taxa_contigs.min_length against the reference
genomes of config/plant_pathogen_taxa.tsv (the md5-checked copies of the plant taxa bin screen). minimap2 asm10 picks
candidate contig x reference pairs; ANIb (1020 bp fragments, as the bin screen) is the call. A contig is reported
when its best ANIb reaches species_ani over at least min_aligned_fraction of its fragments, with sample, length,
read depth (samtools coverage, Stage 3c map), Kraken2 contig label and Stage 3m bin. Identity screen only, no
pathogen-level call. Target: `plant_taxa_contigs`; table copied to docs/plant_taxa_contig_hits.tsv.
"""

PTCO = f"{RESULTS}/plant_taxa_contigs"
PTCC = config["plant_taxa_contigs"]
PTC_SCRIPT = f"{workflow.basedir}/scripts/plant_taxa_contigs.py"
PTC_SETTINGS = json.dumps({**PTCC}, separators=(",", ":"))
# Every assembled run, controls included (the contig_domain set).
PTC_RUNS = sorted({r for runs in AS_SETS.values() for r in runs})


rule plant_taxa_contigs_refs:
    """The plant taxa bin screen's reference genomes in one FASTA for minimap2."""
    input:
        meta=rules.plant_taxa_screen_refs.output.meta,
        refs=rules.plant_taxa_screen_refs.output.refs,
        script=PTC_SCRIPT,
    output:
        f"{PTCO}/refs.fa",
    log:
        f"{LOGS}/plant_taxa_contigs/refs.log",
    shell:
        "python -I {input.script} refs {input.meta} {input.refs} {output} > {log} 2>&1"


rule plant_taxa_contigs_pairs:
    """Contigs >= min_length of one run, minimap2 against all references, candidate pairs."""
    input:
        contigs=lambda wc: f"{ASM}/{wc.run}/megahit/asm/{wc.run}.contigs.fa",
        refs=rules.plant_taxa_contigs_refs.output,
        script=PTC_SCRIPT,
    output:
        long=temp(f"{PTCO}/runs/{{run}}/long.fa"),
        pairs=f"{PTCO}/runs/{{run}}/pairs.tsv",
    params:
        settings=PTC_SETTINGS,
        args=PTCC["minimap2_args"],
        paf=f"{PTCO}/runs/{{run}}/minimap2.paf",
    threads: 2
    log:
        f"{LOGS}/plant_taxa_contigs/{{run}}.pairs.log",
    conda:
        "../../envs/minimap2.yaml"
    shell:
        "(set -e; minimap2 --version; python -I {input.script} long {input.contigs} '{params.settings}' {output.long}; "
        "minimap2 {params.args} -t {threads} {input.refs} {output.long} > {params.paf}; "
        "python -I {input.script} pairs {output.long} {params.paf} '{params.settings}' {output.pairs}; "
        "rm {params.paf}) > {log} 2>&1"


rule plant_taxa_contigs_anib:
    """ANIb of every candidate pair of one run."""
    input:
        pairs=rules.plant_taxa_contigs_pairs.output.pairs,
        long=rules.plant_taxa_contigs_pairs.output.long,
        refs=rules.plant_taxa_screen_refs.output.refs,
        script=PTC_SCRIPT,
    output:
        f"{PTCO}/runs/{{run}}/anib.tsv",
    params:
        tmp=f"{PTCO}/runs/{{run}}/anib_tmp",
    threads: 2
    log:
        f"{LOGS}/plant_taxa_contigs/{{run}}.anib.log",
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastn -version; python -I {input.script} anib {input.pairs} {input.long} {input.refs} "
        "$(command -v blastn) {threads} {params.tmp} {output}; rm -rf {params.tmp}) > {log} 2>&1"


rule plant_taxa_contigs_table:
    """One row per contig at >= species_ani to a plant taxa reference."""
    input:
        sheet=SAMPLE_SHEET,
        meta=rules.plant_taxa_screen_refs.output.meta,
        anib=expand(f"{PTCO}/runs/{{run}}/anib.tsv", run=PTC_RUNS),
        coverage=[f"{ASM}/{r}/map/coverage.tsv.gz" for r in PTC_RUNS],
        kraken=[f"{ASM}/{r}/kraken2/contigs.tsv.gz" for r in PTC_RUNS],
        script=PTC_SCRIPT,
    output:
        f"{PTCO}/plant_taxa_contig_hits.tsv",
    params:
        settings=PTC_SETTINGS,
        runs_file=f"{PTCO}/runs.list",
        runs=" ".join(PTC_RUNS),
    log:
        f"{LOGS}/plant_taxa_contigs/table.log",
    shell:
        "(set -e; printf '%s\\n' {params.runs} > {params.runs_file}; "
        "python -I {input.script} table {input.sheet} {params.runs_file} {ASM} {BINW} {BINA} {input.meta} "
        "'{params.settings}' {output} {input.anib}) > {log} 2>&1"


rule plant_taxa_contigs:
    input:
        rules.plant_taxa_contigs_table.output,

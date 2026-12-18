"""Plant taxa bin screen: every Stage 3m bin of the screened set against the reference genomes of
config/plant_pathogen_taxa.tsv. skani is the prefilter over all bin x reference pairs; every bin whose best skani
hit reaches plant_taxa_screen.flag_ani is re-measured with ANIb against every reference of that genus. A sequence
identity screen only: no pathogen-level call. Settings `plant_taxa_screen:` in config/config.yaml. README:
docs/plant_taxa_bin_screen.README.md. Target: `plant_taxa_screen`.
"""

PTS = f"{RESULTS}/plant_taxa_screen"
PTSC = config["plant_taxa_screen"]
PTS_SCRIPT = f"{workflow.basedir}/scripts/plant_taxa_screen.py"
PTS_SETTINGS = json.dumps({**PTSC}, separators=(",", ":"))


rule plant_taxa_screen_refs:
    """The taxa table's reference genomes, md5-checked (from ref_cache when present, else NCBI)."""
    input:
        taxa=PTSC["taxa"],
        script=PTS_SCRIPT,
    output:
        refs=directory(f"{PTS}/refs"),
        meta=f"{PTS}/ref_meta.tsv",
    params:
        cache=PTSC["ref_cache"],
    log:
        f"{LOGS}/plant_taxa_screen/refs.log",
    shell:
        "python -I {input.script} refs {input.taxa} '{params.cache}' {output.refs} {output.meta} > {log} 2>&1"


rule plant_taxa_screen_bins:
    """Bins to screen: `in_analysis_set` if bins.tsv has it, else the CheckM2 completeness/contamination cut."""
    input:
        # A path, not rules.<rule>.output, so `--allowed-rules` reads the existing Stage 3m table.
        bins=f"{BINW}/all/bins.tsv",
        script=PTS_SCRIPT,
    output:
        listing=f"{PTS}/bins.list",
        selected=f"{PTS}/bins_selected.tsv",
    params:
        settings=PTS_SETTINGS,
    log:
        f"{LOGS}/plant_taxa_screen/bins.log",
    shell:
        "python -I {input.script} bins {input.bins} {BINW} '{params.settings}' {output.listing} {output.selected} "
        "> {log} 2>&1"


rule plant_taxa_screen_skani:
    """skani over every selected bin x reference pair."""
    input:
        bins=rules.plant_taxa_screen_bins.output.listing,
        meta=rules.plant_taxa_screen_refs.output.meta,
        refs=rules.plant_taxa_screen_refs.output.refs,
    output:
        f"{PTS}/skani.tsv",
    params:
        args=PTSC["skani_args"],
    threads: 2
    log:
        f"{LOGS}/plant_taxa_screen/skani.log",
    benchmark:
        f"{BENCH}/plant_taxa_screen/skani.tsv"
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; tail -n +2 {input.meta} | cut -f1 | sed 's|^|{input.refs}/|' > {output}.refs; "
        "skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} -o {output}; "
        "rm {output}.refs; skani --version) > {log} 2>&1"


rule plant_taxa_screen_anib:
    """ANIb (Goris 2007) for each flagged bin against every reference of its best skani genus."""
    input:
        skani=rules.plant_taxa_screen_skani.output,
        meta=rules.plant_taxa_screen_refs.output.meta,
        refs=rules.plant_taxa_screen_refs.output.refs,
        bins=rules.plant_taxa_screen_bins.output.listing,
        script=PTS_SCRIPT,
    output:
        f"{PTS}/anib.tsv",
    params:
        settings=PTS_SETTINGS,
        tmp=f"{PTS}/anib_tmp",
    threads: 2
    log:
        f"{LOGS}/plant_taxa_screen/anib.log",
    benchmark:
        f"{BENCH}/plant_taxa_screen/anib.tsv"
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastn -version; python -I {input.script} anib {input.skani} {input.meta} {input.refs} {input.bins} "
        "$(command -v blastn) {threads} '{params.settings}' {params.tmp} {output}; rm -rf {params.tmp}) > {log} 2>&1"


rule plant_taxa_screen_table:
    """One row per screened bin: bins.tsv columns, best skani hit, flag, ANIb confirmation."""
    input:
        selected=rules.plant_taxa_screen_bins.output.selected,
        skani=rules.plant_taxa_screen_skani.output,
        meta=rules.plant_taxa_screen_refs.output.meta,
        anib=rules.plant_taxa_screen_anib.output,
        script=PTS_SCRIPT,
    output:
        f"{PTS}/plant_taxa_bin_screen.tsv",
    params:
        settings=PTS_SETTINGS,
    log:
        f"{LOGS}/plant_taxa_screen/table.log",
    shell:
        "python -I {input.script} table {input.selected} {input.skani} {input.meta} {input.anib} "
        "'{params.settings}' {output} > {log} 2>&1"


rule plant_taxa_screen:
    input:
        rules.plant_taxa_screen_table.output,

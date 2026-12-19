"""Patch 4: plant follow-up on a CSC set: plant_taxa_screen (bins vs the 57 plant-pathogen taxa references, skani +
ANIb), plant_taxa_contigs (contigs >= 3 kb vs the same references, minimap2 + ANIb) and plant_interaction_profile
(distinct plant-interaction KO / CAZy families per bacterial bin, against the first manuscript's Erwiniaceae ceiling
and Escherichia floor panels). docs/csc/post/p4_plant.md. Needs patch 1 (bins, bin_function_table).

With this file present (POST_PLANT_TAXA_READY) patch 2's virulence families get their plant lens and patch 3's
annotation its plant-associated tag. plant_marker_gene_trees is not ported (see the doc).
Targets: post_plant_refs (reference genomes: run once, on a login node if it has to fetch from NCBI), post_plant.
"""
POST_PLANT_TAXA_READY = True
PTSC = config["plant_taxa_screen"]
PTCC = config["plant_taxa_contigs"]
PIPC = config["plant_interaction_profile"]
PLANT_REFS = f"{POSTW}/plant_taxa_refs"            # set-independent: the 57 md5-checked reference genomes
PLANT_REF_CACHE = f"{DB}/plant_taxa_refs"          # optional local copies (any missing one is fetched from NCBI)
PTS_POST = f"{O}/plant_taxa_screen"
PTC_POST = f"{O}/plant_taxa_contigs"
PIP_POST = f"{O}/plant_interaction_profile"
PIP_RES = "resources/csc_post/plant_interaction"


rule post_bins_runs_view:
    """<set>/stage3m_binning/runs/<s>/: every refined bin (all qualities) and its table, the layout the plant screens
    read (the analysis set is <set>/stage3m_binning/analysis/)."""
    input:
        tables=expand(f"{POSTW}/stage3m_binning/runs/{{run}}/bins.tsv", run=BIN_SAMPLES),
    output:
        f"{O}/stage3m_binning/.runs_all_linked",
    params:
        runs=" ".join(BIN_SAMPLES),
        pb=os.path.abspath(PB),
        tables=os.path.abspath(f"{POSTW}/stage3m_binning/runs"),
    shell:
        "for r in {params.runs}; do d={O}/stage3m_binning/runs/$r; mkdir -p $d; "
        "ln -sfn {params.pb}/$r/bins/refined_bins $d/refined_bins; ln -sfn {params.tables}/$r/bins.tsv $d/bins.tsv; "
        "done; touch {output}"


rule post_plant_refs:
    """The taxa table's 57 reference genomes, md5-checked (plant_taxa_screen.py refs; DB_ROOT/plant_taxa_refs first,
    else NCBI, about 78 MB)."""
    input:
        taxa=PTSC["taxa"],
        script=f"{FMS}/plant_taxa_screen.py",
    output:
        refs=directory(f"{PLANT_REFS}/refs"),
        meta=f"{PLANT_REFS}/ref_meta.tsv",
    log:
        f"{config['paths']['logs_dir']}/post/plant_refs.log",
    shell:
        "python -I {input.script} refs {input.taxa} '{PLANT_REF_CACHE}' {output.refs} {output.meta} > {log} 2>&1"


rule post_plant_taxa_screen_bins:
    input:
        bins=f"{O}/stage3m_binning/all/bins.tsv",
        linked=rules.post_bins_runs_view.output[0],
        script=f"{FMS}/plant_taxa_screen.py",
    output:
        listing=f"{PTS_POST}/bins.list",
        selected=f"{PTS_POST}/bins_selected.tsv",
    params:
        settings=json.dumps(PTSC, separators=(",", ":")),
    log:
        f"{PLOGS}/plant_taxa_screen_bins.log",
    shell:
        "{FIRSTMS} {input.script} bins {input.bins} {O}/stage3m_binning '{params.settings}' {output.listing} "
        "{output.selected} > {log} 2>&1"


rule post_plant_taxa_screen_skani:
    input:
        bins=rules.post_plant_taxa_screen_bins.output.listing,
        meta=rules.post_plant_refs.output.meta,
        refs=rules.post_plant_refs.output.refs,
    output:
        f"{PTS_POST}/skani.tsv",
    params:
        args=PTSC["skani_args"],
    threads: 2
    log:
        f"{PLOGS}/plant_taxa_screen_skani.log",
    shell:
        "({POST_TOOLS}; set -e; tail -n +2 {input.meta} | cut -f1 | sed 's|^|{input.refs}/|' > {output}.refs; "
        "skani dist --ql {input.bins} --rl {output}.refs -t {threads} {params.args} -o {output}; "
        "rm {output}.refs; skani --version) > {log} 2>&1"


rule post_plant_taxa_screen_anib:
    input:
        skani=rules.post_plant_taxa_screen_skani.output[0],
        meta=rules.post_plant_refs.output.meta,
        refs=rules.post_plant_refs.output.refs,
        bins=rules.post_plant_taxa_screen_bins.output.listing,
        script=f"{FMS}/plant_taxa_screen.py",
    output:
        f"{PTS_POST}/anib.tsv",
    params:
        settings=json.dumps(PTSC, separators=(",", ":")),
        tmp=f"{PTS_POST}/anib_tmp",
    threads: 2
    log:
        f"{PLOGS}/plant_taxa_screen_anib.log",
    shell:
        "(set -e; blastn -version; {FIRSTMS} {input.script} anib {input.skani} {input.meta} {input.refs} {input.bins} "
        "$(command -v blastn) {threads} '{params.settings}' {params.tmp} {output}; rm -rf {params.tmp}) > {log} 2>&1"


rule post_plant_taxa_screen_table:
    input:
        selected=rules.post_plant_taxa_screen_bins.output.selected,
        skani=rules.post_plant_taxa_screen_skani.output[0],
        meta=rules.post_plant_refs.output.meta,
        anib=rules.post_plant_taxa_screen_anib.output[0],
        script=f"{FMS}/plant_taxa_screen.py",
    output:
        f"{PTS_POST}/plant_taxa_bin_screen.tsv",
    params:
        settings=json.dumps(PTSC, separators=(",", ":")),
    log:
        f"{PLOGS}/plant_taxa_screen_table.log",
    shell:
        "{FIRSTMS} {input.script} table {input.selected} {input.skani} {input.meta} {input.anib} '{params.settings}' "
        "{output} > {log} 2>&1"


rule post_plant_taxa_contigs_refs:
    input:
        meta=rules.post_plant_refs.output.meta,
        refs=rules.post_plant_refs.output.refs,
        script=f"{FMS}/plant_taxa_contigs.py",
    output:
        f"{PLANT_REFS}/refs.fa",
    log:
        f"{config['paths']['logs_dir']}/post/plant_contigs_refs.log",
    shell:
        "python -I {input.script} refs {input.meta} {input.refs} {output} > {log} 2>&1"


rule post_plant_taxa_contigs_pairs:
    """Contigs >= plant_taxa_contigs.min_length of one sample (Stage 3c contigs >= 500 bp of the screens job) against
    every reference, minimap2 asm10, candidate pairs."""
    input:
        contigs=f"{S3C}/runs/{{run}}/megahit/asm/{{run}}.contigs.fa",
        refs=rules.post_plant_taxa_contigs_refs.output[0],
        script=f"{FMS}/plant_taxa_contigs.py",
    output:
        long=temp(f"{POSTW}/plant_taxa_contigs/runs/{{run}}/long.fa"),
        pairs=f"{POSTW}/plant_taxa_contigs/runs/{{run}}/pairs.tsv",
    params:
        settings=json.dumps(PTCC, separators=(",", ":")),
        args=PTCC["minimap2_args"],
        paf=f"{POSTW}/plant_taxa_contigs/runs/{{run}}/minimap2.paf",
    threads: 2
    log:
        f"{config['paths']['logs_dir']}/post/plant_taxa_contigs/{{run}}.pairs.log",
    shell:
        "({POST_TOOLS}; set -e; minimap2 --version; python -I {input.script} long {input.contigs} '{params.settings}' "
        "{output.long}; minimap2 {params.args} -t {threads} {input.refs} {output.long} > {params.paf}; "
        "python -I {input.script} pairs {output.long} {params.paf} '{params.settings}' {output.pairs}; rm {params.paf}) "
        "> {log} 2>&1"


rule post_plant_taxa_contigs_anib:
    input:
        pairs=rules.post_plant_taxa_contigs_pairs.output.pairs,
        long=rules.post_plant_taxa_contigs_pairs.output.long,
        refs=rules.post_plant_refs.output.refs,
        script=f"{FMS}/plant_taxa_contigs.py",
    output:
        f"{POSTW}/plant_taxa_contigs/runs/{{run}}/anib.tsv",
    params:
        tmp=f"{POSTW}/plant_taxa_contigs/runs/{{run}}/anib_tmp",
    threads: 2
    log:
        f"{config['paths']['logs_dir']}/post/plant_taxa_contigs/{{run}}.anib.log",
    shell:
        "(set -e; blastn -version; python -I {input.script} anib {input.pairs} {input.long} {input.refs} "
        "$(command -v blastn) {threads} {params.tmp} {output}; rm -rf {params.tmp}) > {log} 2>&1"


rule post_plant_taxa_contigs_table:
    input:
        sheet=f"{O}/sheet.tsv",
        meta=rules.post_plant_refs.output.meta,
        anib=expand(f"{POSTW}/plant_taxa_contigs/runs/{{run}}/anib.tsv", run=SAMPLES),
        linked=[rules.post_bins_runs_view.output[0], f"{O}/stage3m_binning/analysis/.runs_linked"],
        script=f"{FMS}/plant_taxa_contigs.py",
    output:
        f"{PTC_POST}/plant_taxa_contig_hits.tsv",
    params:
        settings=json.dumps(PTCC, separators=(",", ":")),
        runs=" ".join(SAMPLES),
    log:
        f"{PLOGS}/plant_taxa_contigs_table.log",
    shell:
        "(set -e; mkdir -p {PTC_POST}; printf '%s\\n' {params.runs} > {PTC_POST}/runs.list; "
        "{FIRSTMS} {input.script} table {input.sheet} {PTC_POST}/runs.list {S3C}/runs {O}/stage3m_binning "
        "{O}/stage3m_binning/analysis {input.meta} '{params.settings}' {output} {input.anib}) > {log} 2>&1"


rule post_plant_interaction_profile:
    """Distinct plant-interaction families per bacterial bin of the set (plant_interaction_profile.py tables), with the
    first manuscript's reference panels (their eggNOG rows that carry a family: resources/csc_post/plant_interaction)."""
    input:
        bft=rules.post_bins_na.output.bft,
        annotations=f"{FNS}/eggnog/eggnog.annotations.tsv",
        sheet=f"{O}/sheet.tsv",
        context=f"{O}/context.json",
        references=f"{PIP_RES}/plant_interaction_reference_proteins.tsv",
        ref_annotations=f"{PIP_RES}/references.emapper.matched.tsv.gz",
        settings_script=f"{POST}/plant_settings.py",
        script=f"{FMS}/plant_interaction_profile.py",
    output:
        **{n: f"{PIP_POST}/plant_interaction_{n}.tsv" for n in
           ("families", "bins", "references", "reference_summary", "by_animal", "by_host", "flagged_bins", "columns")},
        summary=f"{PIP_POST}/plant_interaction_profile.json",
    params:
        base={k: v for k, v in PIPC.items()},
        work=f"{PIP_POST}/work",
    log:
        f"{PLOGS}/plant_interaction_profile.log",
    run:
        # the config block as a file: its family descriptions carry quotes a shell argument cannot
        os.makedirs(params.work, exist_ok=True)
        json.dump(params.base, open(f"{params.work}/base.json", "w"), separators=(",", ":"))
        shell("(set -e; W={params.work}; zcat {input.ref_annotations} > $W/references.emapper.annotations; "
              "python -I {input.settings_script} $W/base.json {input.bft} {input.annotations} {input.sheet} "
              "{input.context} $W/samples.tsv $W/settings.json; "
              "{FIRSTMS} {input.script} tables @$W/settings.json $W/references.emapper.annotations {input.references} "
              "{PIP_POST}; rm $W/references.emapper.annotations) > {log} 2>&1")


rule post_plant:
    """Patch 4 target."""
    input:
        rules.post_plant_taxa_screen_table.output,
        rules.post_plant_taxa_contigs_table.output,
        rules.post_plant_interaction_profile.output,

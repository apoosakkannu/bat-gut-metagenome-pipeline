"""Plant marker screens of the CSC route (second paper): the plant-pathogen marker panel (commit a429c2e) and the
plant-associated bacterial gene panel (commit db03ee3) on every sample's contigs and bins, as the first manuscript ran
them on its 23 public bats (workflow/rules/public_bat_plant_markers_23.smk, on top of
plant_pathogen_markers_public.smk and plant_association_markers.smk). Target `public_bat_plant_screens`; the screens
patch adds the same outputs to `public_bat_screens`, so they run in the main screens job.

Nothing of either panel is restated here. Read from config/config.yaml as the first manuscript left it:
  plant_pathogen_markers         references (161 proteins, sha256 each), families (decoy flags), diamond_block_size
  plant_association_markers      panel_tsv / panel_faa (85 proteins), short_contig_bp [500, 1500], domains
                                 [bacteria, unclassified], bacteria_domain, max_evalue 1e-10,
                                 plant_diets / insect_diets
  public_bat_plant_markers_23    excluded_markers (second marker set), low_yield_mb 20 (on CSC counted on all
                                 set B contigs >= 500 bp, like the per-Mb rates)
The plant-pathogen reference FASTA is the one the first manuscript searched (results/plant_pathogen_markers/
reference/marker_proteins.faa of 2026-11-22), committed as resources/plant_pathogen_markers/marker_proteins.faa so
that nothing is fetched from UniProt; scripts/csc/plant_screens.py checks every protein of both panels against its
pinned sha256 before any table is written.

Rules, in the order of public_bat_plant_markers_23.smk:
  public_bat_plant_genes    pyrodigal meta mode on the set B contigs of one length class (long >= 1,500 bp,
                            short 500-1,499 bp): Kraken2 domain bacteria or unclassified, read off the sample's own
                            Kraken2 report (samples/<s>/kraken2/, PlusPF on CSC; not the host label).
  public_bat_plant_query    the gene table, the set B denominators and the two FASTAs to search.
  public_bat_plant_ppm      DIAMOND blastp, plant-pathogen panel (evalue 1e-5, --id 25, --max-target-seqs 5).
  public_bat_plant_pam      DIAMOND blastp, plant-association panel (the same settings).
  public_bat_plant_tables   the three tiers (csc_contig_screens.plant_tiers: primary 80/80/80, sens60, sens40 =
                            40/50/50, on all set B contigs >= 500 bp; Anbu 2026-12-04) on both hit files: markers
                            per contig (6 files), per sample, per bin
                            (metaWRAP refined bins with their CheckM2 quality), per tier.
Contigs and bins only, no reads. Outputs: results/public_bats_csc/plant_screens/runs/<sample>/.
Four threads per step, as in the first manuscript (there at nice 19, which has no use in a Slurm job).
"""
PLS = f"{RESULTS}/plant_screens"
PLS_PPM = config["plant_pathogen_markers"]
PLS_PAM = config["plant_association_markers"]
PLS_P23 = config["public_bat_plant_markers_23"]
PLS_THREADS = PLS_P23["threads"]
# Tiers: csc_contig_screens.plant_tiers (csc.yaml; Anbu 2026-12-04: one set of contigs >= 500 bp, the first
# manuscript's cut-offs), not the first manuscript's long-only primary/sens60/sens40 + short tier.
PLS_TIERS = CSC_CONTIG_SCREENS["plant_tiers"]
PLS_SETTINGS = json.dumps(
    {
        "public_dir": PBR,
        "script_dir": f"{workflow.basedir}/scripts",
        "genes_dir": f"{PLS}/runs/{{run}}/genes",
        "work_dir": f"{PLS}/runs/{{run}}/work",
        "sample_sheet": "config/csc/samples.tsv",
        "ppm_faa": "resources/plant_pathogen_markers/marker_proteins.faa",
        "ppm_references": PLS_PPM["references"],
        "ppm_families": PLS_PPM["families"],
        "pam_faa": PLS_PAM["panel_faa"],
        "pam_panel_tsv": PLS_PAM["panel_tsv"],
        "short_contig_bp": PLS_PAM["short_contig_bp"],
        "domains": PLS_PAM["domains"],
        "bacteria_domain": PLS_PAM["bacteria_domain"],
        "max_evalue": PLS_PAM["max_evalue"],
        "tiers": PLS_TIERS,
        "plant_diets": PLS_PAM["plant_diets"],
        "insect_diets": PLS_PAM["insect_diets"],
        "low_yield_mb": PLS_P23["low_yield_mb"],
        "excluded_markers": PLS_P23["excluded_markers"],
        "quality": config["binning"]["quality"],
        "analysis_qualities": config["binning"]["analysis_qualities"],
    },
    separators=(",", ":"),
)


rule public_bat_plant_genes:
    """pyrodigal meta mode on one sample's set B contigs of one length class (plant_association_markers.public_genes)."""
    input:
        contigs=f"{PBR}/{{run}}/{{run}}.contigs.fa",
        report=f"{PBR}/{{run}}/kraken2/report.txt",
        kraken=f"{PBR}/{{run}}/kraken2/contigs.tsv.gz",
        script="scripts/csc/plant_screens.py",
    output:
        faa=f"{PLS}/runs/{{run}}/genes/{{which}}/{{run}}.faa",
    wildcard_constraints:
        run=PB_RUN,
        which="long|short",
    params:
        settings=PLS_SETTINGS,
    log:
        f"{LOGS}/plant_screens/{{run}}.genes_{{which}}.log",
    benchmark:
        f"{BENCH}/plant_screens/{{run}}.genes_{{which}}.tsv"
    threads: PLS_THREADS
    resources:
        # pyrodigal keeps every gene of the class in memory: up to 19.4 GB RSS (F_2918 short, first manuscript).
        mem_mb=24000,
    conda:
        "../../../envs/pyrodigal.yaml"
    shell:
        "python -I {input.script} genes '{params.settings}' {wildcards.run} {wildcards.which} {output.faa} "
        "{threads} > {log} 2>&1"


rule public_bat_plant_query:
    """The sample's gene table, set B denominators and the two FASTAs to search (all its proteins, both classes)."""
    input:
        faa=expand(f"{PLS}/runs/{{{{run}}}}/genes/{{which}}/{{{{run}}}}.faa", which=["long", "short"]),
        labels=f"{PBR}/{{run}}/contig_labels.tsv.gz",
        script="scripts/csc/plant_screens.py",
    output:
        genes=f"{PLS}/runs/{{run}}/work/genes.tsv.gz",
        denom=f"{PLS}/runs/{{run}}/work/denom.tsv",
        sources=f"{PLS}/runs/{{run}}/work/protein_sources.tsv",
        ppm=temp(f"{PLS}/runs/{{run}}/work/ppm_new.faa"),
        pam=temp(f"{PLS}/runs/{{run}}/work/pam_new.faa"),
    wildcard_constraints:
        run=PB_RUN,
    params:
        settings=PLS_SETTINGS,
        work=f"{PLS}/runs/{{run}}/work",
    log:
        f"{LOGS}/plant_screens/{{run}}.query.log",
    benchmark:
        f"{BENCH}/plant_screens/{{run}}.query.tsv"
    shell:
        "python -I {input.script} query '{params.settings}' {wildcards.run} {params.work} {output.genes} "
        "{output.denom} {output.ppm} {output.pam} > {log} 2>&1"


rule public_bat_plant_ppm:
    """DIAMOND blastp of the plant-pathogen panel (public_bat_plant_markers_23_ppm, unchanged settings)."""
    input:
        faa=rules.public_bat_plant_query.output.ppm,
        reference="resources/plant_pathogen_markers/marker_proteins.faa",
    output:
        hits=f"{PLS}/runs/{{run}}/hits_pathogen.tsv.gz",
    wildcard_constraints:
        run=PB_RUN,
    params:
        work=f"{PLS}/runs/{{run}}/work/diamond_ppm",
        block_size=PLS_PPM["diamond_block_size"],
        evalue=1e-5,
        identity=25,
    log:
        f"{LOGS}/plant_screens/{{run}}.search_pathogen.log",
    benchmark:
        f"{BENCH}/plant_screens/{{run}}.search_pathogen.tsv"
    threads: PLS_THREADS
    conda:
        "../../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "diamond makedb --in {input.reference} --db {params.work}/panel.dmnd --threads {threads}; "
        "diamond blastp --query {input.faa} --db {params.work}/panel.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -n > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule public_bat_plant_pam:
    """DIAMOND blastp of the pinned plant-association panel (public_bat_plant_markers_23_pam, unchanged settings)."""
    input:
        faa=rules.public_bat_plant_query.output.pam,
        reference=PLS_PAM["panel_faa"],
    output:
        hits=f"{PLS}/runs/{{run}}/hits_association.tsv.gz",
    wildcard_constraints:
        run=PB_RUN,
    params:
        work=f"{PLS}/runs/{{run}}/work/diamond_pam",
        block_size=PLS_PAM["diamond_block_size"],
        evalue=1e-5,
        identity=25,
    log:
        f"{LOGS}/plant_screens/{{run}}.search_association.log",
    benchmark:
        f"{BENCH}/plant_screens/{{run}}.search_association.tsv"
    threads: PLS_THREADS
    conda:
        "../../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "diamond makedb --in {input.reference} --db {params.work}/panel.dmnd --threads {threads}; "
        "diamond blastp --query {input.faa} --db {params.work}/panel.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -n > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule public_bat_plant_tables:
    """The three tiers on both hit files: per contig, per sample, per bin, per tier (GTDB names added by combine)."""
    input:
        genes=rules.public_bat_plant_query.output.genes,
        denom=rules.public_bat_plant_query.output.denom,
        sources=rules.public_bat_plant_query.output.sources,
        ppm=rules.public_bat_plant_ppm.output.hits,
        pam=rules.public_bat_plant_pam.output.hits,
        ppm_faa="resources/plant_pathogen_markers/marker_proteins.faa",
        pam_faa=PLS_PAM["panel_faa"],
        pam_tsv=PLS_PAM["panel_tsv"],
        sheet="config/csc/samples.tsv",
        script="scripts/csc/plant_screens.py",
    output:
        contig=expand(f"{PLS}/runs/{{{{run}}}}/markers_by_contig_{{panel}}_{{tier}}.tsv.gz",
                      panel=["plant_association", "plant_pathogen"], tier=[t["tier_id"] for t in PLS_TIERS]),
        samples=f"{PLS}/runs/{{run}}/markers_by_sample.tsv",
        bins=f"{PLS}/runs/{{run}}/markers_by_bin.tsv",
        tiers=f"{PLS}/runs/{{run}}/tier_summary.tsv",
        sources=f"{PLS}/runs/{{run}}/protein_sources.tsv",
        panels=f"{PLS}/runs/{{run}}/panels.txt",
        done=f"{PLS}/runs/{{run}}/.sample_done",
    wildcard_constraints:
        run=PB_RUN,
    params:
        settings=PLS_SETTINGS,
        out_dir=f"{PLS}/runs/{{run}}",
        # The bins are read by path, NOT as inputs: as an input, refined_bins.checkm2.tsv brings the binning chain into
        # the screens job's DAG, and since run_screens.sh rewrites conda_envs/samtools.path (an input of public_bats_map),
        # Snakemake would plan mapping, binning, MEGAHIT and the download again (dry run 2026-12-04: 68 jobs instead of 54).
        checkm2=f"{PBR}/{{run}}/bins/refined_bins.checkm2.tsv",
    log:
        f"{LOGS}/plant_screens/{{run}}.tables.log",
    benchmark:
        f"{BENCH}/plant_screens/{{run}}.tables.tsv"
    shell:
        "(set -e; test -s {params.checkm2} || {{ echo 'no {params.checkm2}: run the sample job first'; exit 1; }}; "
        "python -I {input.script} tables '{params.settings}' {wildcards.run} {params.out_dir}; "
        "date -u > {output.done}) > {log} 2>&1"


PLS_SAMPLES = PB["run_samples"] or [s["sample"] for s in PB["samples"]]


rule public_bat_plant_screens:
    """Both plant marker panels on every sample of the run (public_bats.run_samples, or all)."""
    input:
        [f"{PLS}/runs/{s}/.sample_done" for s in PLS_SAMPLES],

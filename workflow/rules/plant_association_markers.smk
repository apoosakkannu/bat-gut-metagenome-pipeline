"""Plant-association marker search, target `plant_association_markers`.

The panel of commit `db03ee3` (`resources/plant_association_markers/`, 47 marker references in 10 families and
38 decoys in 13 families, every protein pinned by the sha256 of its sequence) searched with the code, search
settings, decoy rule and bin assignment of the plant-pathogen marker search of commit `a429c2e`
(`workflow/rules/plant_pathogen_markers.smk`). The panel itself is read from
`plant_association_panel.tsv`, never restated in the config, and no protein is fetched again.

Four cohorts in one DIAMOND search:

  animals      the 60 binned animals and Blank2, Stage 3c pyrodigal calls on the MEGAHIT contigs, Kraken2
               domain from `contig_domain_labels.tsv.gz`;
  public_bats  the 18 finished public_bats samples of `plant_pathogen_markers_public.samples`. Their
               >= 1.5 kb proteins are the ones that run already wrote; the 500-1499 bp contigs are called
               here, into this rule's own folders. results/public_bats, its logs and its config are READ ONLY;
  ceiling      the 59 plant reference genomes of `plant_marker_tree_inventory`, 11 of them the Erwiniaceae
               panel, proteins as the tree inventory called them;
  floor        the 62 Escherichia pathotype references, proteins as `escherichia_pathotype` called them.

Four tiers, all applied in the tables step on one hit file, so the rejected hits stay visible:
primary (>= 1.5 kb, 80/80/80), sens60 (>= 1.5 kb, 60/80/80), sens40 (>= 1.5 kb, 40/50/50) and short
(500-1499 bp, 40/50/50, every gene marked a partial gene). Main tables are the Kraken2-Bacteria contigs;
the Kraken2-unclassified contigs are separate sensitivity files.

This machine also runs another session's public-bat assemblies and GTDB-Tk, so every rule takes four cores at
the lowest CPU and I/O priority.

Run:

  snakemake plant_association_markers --allowed-rules plant_association_markers,\
    plant_association_markers_animals,plant_association_markers_public_genes,\
    plant_association_markers_public,plant_association_markers_controls,\
    plant_association_markers_search,plant_association_markers_tables --nolock --cores 4
"""

PAM = config["plant_association_markers"]
PAMW = f"{RESULTS}/plant_association_markers"
PAM_WORK = f"{PAMW}/work"
PAM_NICE = f"nice -n {PAM['nice']} ionice -c 3"
PAM_PUBLIC = list(config["plant_pathogen_markers_public"]["samples"])
# Samples that finished after `plant_pathogen_markers_public` ran: they have no proteins there, so both
# length classes are called by this rule. Their run folders are still only read.
PAM_EXTRA = list(PAM["public_extra_samples"])
PAM_ALL_PUBLIC = PAM_PUBLIC + PAM_EXTRA
PAM_README = f"{workflow.basedir}/../docs/plant_association_markers/README.md"

PAM_SETTINGS = json.dumps(
    {
        "panel_tsv": PAM["panel_tsv"],
        "animal_runs": BIN_RUNS,
        "samples": PAM["samples"],
        "labels": PAM["labels"],
        "assembly_dir": PAM["assembly_dir"].rstrip("/"),
        "blank_run": PAM["blank_run"],
        "blank_like": PAM["blank_like"],
        "load_low": PAM["load_low"],
        "expected_flags": PAM["expected_flags"],
        "all_bins": PAM["all_bins"],
        "all_bin_dir": PAM["all_bin_dir"].rstrip("/"),
        "analysis_bins": PAM["analysis_bins"],
        "expected_all_bins": PAM["expected_all_bins"],
        "expected_analysis_bins": PAM["expected_analysis_bins"],
        "public_samples": PAM_PUBLIC,
        "public_extra_samples": PAM_EXTRA,
        "public_dir": PAM["public_dir"].rstrip("/"),
        "public_genes_dir": PAM["public_genes_dir"].rstrip("/"),
        "public_diet_table": PAM["public_diet_table"],
        "plant_diets": PAM["plant_diets"],
        "insect_diets": PAM["insect_diets"],
        "ceiling_genomes": PAM["ceiling_genomes"],
        "ceiling_protein_dir": PAM["ceiling_protein_dir"].rstrip("/"),
        "erwiniaceae_references": PAM["erwiniaceae_references"],
        "floor_proteins": PAM["floor_proteins"],
        "floor_protein_dir": PAM["floor_protein_dir"].rstrip("/"),
        "expected_ceiling": PAM["expected_ceiling"],
        "expected_erwiniaceae": PAM["expected_erwiniaceae"],
        "expected_floor": PAM["expected_floor"],
        "short_contig_bp": PAM["short_contig_bp"],
        "domains": PAM["domains"],
        "bacteria_domain": PAM["bacteria_domain"],
        "max_evalue": PAM["max_evalue"],
        "tiers": PAM["tiers"],
        "script_dir": f"{workflow.basedir}/scripts",
        "gene_tables": [f"{PAM_WORK}/animals.genes.tsv.gz", f"{PAM_WORK}/public_bats.genes.tsv.gz"],
        "denominators": [f"{PAM_WORK}/animals.denom.tsv", f"{PAM_WORK}/public_bats.denom.tsv"],
        "control_table": f"{PAM_WORK}/controls.genes.tsv.gz",
        "hits": f"{PAMW}/hits.tsv.gz",
    },
    separators=(",", ":"),
)


rule plant_association_markers_animals:
    """Query proteins of the 60 animals and Blank2: contigs >= 500 bp of the bacteria-only filter."""
    input:
        labels=PAM["labels"],
        contigs=expand(f"{PAM['assembly_dir'].rstrip('/')}/{{run}}/megahit/asm/{{run}}.contigs.fa",
                       run=BIN_RUNS + [PAM["blank_run"]]),
        faa=expand(f"{PAM['assembly_dir'].rstrip('/')}/{{run}}/genes/{{run}}.faa",
                   run=BIN_RUNS + [PAM["blank_run"]]),
        script=f"{workflow.basedir}/scripts/plant_association_markers.py",
    output:
        faa=temp(f"{PAM_WORK}/animals.faa"),
        genes=f"{PAM_WORK}/animals.genes.tsv.gz",
        denom=f"{PAM_WORK}/animals.denom.tsv",
    params:
        settings=PAM_SETTINGS,
        nice=PAM_NICE,
    log:
        f"{LOGS}/plant_association_markers/animals.log",
    benchmark:
        f"{BENCH}/plant_association_markers/animals.tsv"
    shell:
        "{params.nice} python -I {input.script} animals '{params.settings}' {output.faa} {output.genes} "
        "{output.denom} > {log} 2>&1"


rule plant_association_markers_public_genes:
    """pyrodigal meta-mode on one public bat sample's in-scope contigs of one length class.

    `short` (500-1499 bp) is called for every sample; `long` (>= 1.5 kb) only for the samples that finished
    after `plant_pathogen_markers_public` ran. The sample's run folder is only read.
    """
    input:
        contigs=f"{RESULTS}/public_bats/{{run}}/{{run}}.contigs.fa",
        report=f"{RESULTS}/public_bats/{{run}}/kraken2/report.txt",
        kraken=f"{RESULTS}/public_bats/{{run}}/kraken2/contigs.tsv.gz",
        labels=f"{RESULTS}/public_bats/{{run}}/contig_labels.tsv.gz",
        script=f"{workflow.basedir}/scripts/plant_association_markers.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        faa=f"{PAM_WORK}/{{which}}/{{run}}.faa",
    wildcard_constraints:
        run="|".join(sorted(PAM_ALL_PUBLIC, key=len, reverse=True)),
        which="long|short",
    params:
        settings=PAM_SETTINGS,
        nice=PAM_NICE,
    log:
        f"{LOGS}/plant_association_markers/{{run}}.{{which}}.log",
    benchmark:
        f"{BENCH}/plant_association_markers/{{run}}.{{which}}.tsv"
    threads: PAM["threads"]
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{params.nice} python -I {input.script} public_genes '{params.settings}' {wildcards.run} "
        "{wildcards.which} {output.faa} {threads} > {log} 2>&1"


rule plant_association_markers_public:
    """One query FASTA for the 18 public bats: the existing >= 1.5 kb proteins plus the short ones."""
    input:
        short=expand(f"{PAM_WORK}/short/{{run}}.faa", run=PAM_ALL_PUBLIC),
        extra_long=expand(f"{PAM_WORK}/long/{{run}}.faa", run=PAM_EXTRA),
        long_faa=expand(f"{PAM['public_genes_dir'].rstrip('/')}/{{run}}.faa", run=PAM_PUBLIC),
        long_genes=expand(f"{PAM['public_genes_dir'].rstrip('/')}/{{run}}.genes.tsv.gz", run=PAM_PUBLIC),
        script=f"{workflow.basedir}/scripts/plant_association_markers.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        faa=temp(f"{PAM_WORK}/public_bats.faa"),
        genes=f"{PAM_WORK}/public_bats.genes.tsv.gz",
        denom=f"{PAM_WORK}/public_bats.denom.tsv",
    params:
        settings=PAM_SETTINGS,
        nice=PAM_NICE,
        work_dir=PAM_WORK,
    log:
        f"{LOGS}/plant_association_markers/public.log",
    benchmark:
        f"{BENCH}/plant_association_markers/public.tsv"
    shell:
        "{params.nice} python -I {input.script} public '{params.settings}' {params.work_dir} "
        "{output.faa} {output.genes} {output.denom} > {log} 2>&1"


rule plant_association_markers_controls:
    """Floor (62 Escherichia) and ceiling (59 plant references, 11 of them Erwiniaceae) proteins as they stand."""
    input:
        ceiling=PAM["ceiling_genomes"],
        floor=PAM["floor_proteins"],
        script=f"{workflow.basedir}/scripts/plant_association_markers.py",
    output:
        faa=temp(f"{PAM_WORK}/controls.faa"),
        genes=f"{PAM_WORK}/controls.genes.tsv.gz",
    params:
        settings=PAM_SETTINGS,
        nice=PAM_NICE,
    log:
        f"{LOGS}/plant_association_markers/controls.log",
    benchmark:
        f"{BENCH}/plant_association_markers/controls.tsv"
    shell:
        "{params.nice} python -I {input.script} controls '{params.settings}' {output.faa} {output.genes} "
        "> {log} 2>&1"


rule plant_association_markers_search:
    """DIAMOND blastp of every cohort against the pinned panel, at a looser set than any tier keeps."""
    input:
        animals=rules.plant_association_markers_animals.output.faa,
        public=rules.plant_association_markers_public.output.faa,
        controls=rules.plant_association_markers_controls.output.faa,
        reference=PAM["panel_faa"],
    output:
        hits=f"{PAMW}/hits.tsv.gz",
    params:
        work=f"{PAM_WORK}/diamond",
        block_size=PAM["diamond_block_size"],
        nice=PAM_NICE,
        evalue=1e-5,
        identity=25,
    log:
        f"{LOGS}/plant_association_markers/search.log",
    benchmark:
        f"{BENCH}/plant_association_markers/search.tsv"
    threads: PAM["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "{params.nice} diamond makedb --in {input.reference} --db {params.work}/panel.dmnd "
        "--threads {threads}; "
        "cat {input.animals} {input.public} {input.controls} > {params.work}/query.faa; "
        "{params.nice} diamond blastp --query {params.work}/query.faa --db {params.work}/panel.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -c > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule plant_association_markers_tables:
    """Tiered marker call, bins, per animal, the control classes and the animal-unit tests."""
    input:
        hits=rules.plant_association_markers_search.output.hits,
        genes=rules.plant_association_markers_animals.output.genes,
        public=rules.plant_association_markers_public.output.genes,
        controls=rules.plant_association_markers_controls.output.genes,
        denom=rules.plant_association_markers_animals.output.denom,
        public_denom=rules.plant_association_markers_public.output.denom,
        panel=PAM["panel_tsv"],
        samples=PAM["samples"],
        blank_like=PAM["blank_like"],
        all_bins=PAM["all_bins"],
        analysis_bins=PAM["analysis_bins"],
        diet=PAM["public_diet_table"],
        s10=f"{workflow.basedir}/scripts/supplement_s10.py",
        script=f"{workflow.basedir}/scripts/plant_association_markers.py",
        readme=PAM_README,
    output:
        contig=expand(f"{PAMW}/markers_by_contig_{{tier}}.tsv.gz",
                      tier=[t["tier_id"] for t in PAM["tiers"]]),
        unclassified=expand(f"{PAMW}/unclassified_markers_by_contig_{{tier}}.tsv.gz",
                            tier=[t["tier_id"] for t in PAM["tiers"]]),
        outside=f"{PAMW}/markers_in_non_analysis_bins.tsv",
        bins=f"{PAMW}/markers_by_bin.tsv",
        animal=f"{PAMW}/markers_by_animal.tsv",
        classes=f"{PAMW}/marker_classes.tsv",
        tiers=f"{PAMW}/tier_summary.tsv",
        comparisons=f"{PAMW}/comparisons.tsv",
        readme=f"{PAMW}/README.md",
    params:
        settings=PAM_SETTINGS,
        nice=PAM_NICE,
        out_dir=PAMW,
    log:
        f"{LOGS}/plant_association_markers/tables.log",
    benchmark:
        f"{BENCH}/plant_association_markers/tables.tsv"
    shell:
        "(set -e; {params.nice} python -I {input.script} tables '{params.settings}' {input.s10} "
        "{params.out_dir}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule plant_association_markers:
    """Target: the tiered tables, the control classes and the comparisons."""
    input:
        rules.plant_association_markers_tables.output,

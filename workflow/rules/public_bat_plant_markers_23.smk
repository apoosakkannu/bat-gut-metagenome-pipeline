"""Both plant marker panels over all 23 public bat samples, target `public_bat_plant_markers_23`.

The plant-pathogen marker panel (commit a429c2e, run 399f947) covers 18 of the 23 public bat diet
metagenomes of Supplementary Table S11 (commit 9542d4c) and the plant-association marker panel (commit
db03ee3, run 6c0f0e2) covers 21. This rule extends both to all 23 without changing either: it reads
results/public_bats, results/plant_pathogen_markers, results/plant_pathogen_markers_public and
results/plant_association_markers, their logs and their configs, and writes only into
results/public_bat_plant_markers_23.

Nothing of either panel is restated here. The plant-pathogen references, families and decoy flags come from
`config plant_pathogen_markers`; the plant-association panel is its pinned `plant_association_panel.tsv` +
`.faa`; the marker call, the decoy rule and the bin assignment are the code of commit a429c2e, reached
through the plant-association script of commit db03ee3.

Only the missing work is done:

  public_bat_plant_markers_23_genes   pyrodigal meta mode on DL2205 and SZ2201, the two samples with no
                                      proteins anywhere, both length classes;
  public_bat_plant_markers_23_query   one gene table and set B denominator over all 23 samples, reusing
                                      every protein the two earlier runs already wrote, and the two
                                      FASTAs that still have to be searched;
  public_bat_plant_markers_23_ppm     DIAMOND blastp of the plant-pathogen panel against the >= 1.5 kb
                                      proteins of the five samples it never saw and the 500-1499 bp
                                      proteins of all 23 (that panel was only ever searched at >= 1.5 kb);
  public_bat_plant_markers_23_pam     DIAMOND blastp of the plant-association panel against the two new
                                      samples only;
  public_bat_plant_markers_23_tables  the merged tables over 23 samples and the diet comparison.

Contigs are set B, unfiltered: at least 500 bp and Kraken2 domain bacteria or unclassified, with no
blank-derived filter, since the public bats have no blanks of their own. The 500-1499 bp short tier is
reported in its own files and every gene in it is marked partial.

This machine also runs another session's public-bat function annotation, so every rule takes four cores at
the lowest CPU and I/O priority.

Run:

  snakemake public_bat_plant_markers_23 --cores 4 --nolock --use-conda --allowed-rules \
    public_bat_plant_markers_23 public_bat_plant_markers_23_genes public_bat_plant_markers_23_query \
    public_bat_plant_markers_23_ppm public_bat_plant_markers_23_pam public_bat_plant_markers_23_tables
"""

P23 = config["public_bat_plant_markers_23"]
P23W = f"{RESULTS}/public_bat_plant_markers_23"
P23_WORK = f"{P23W}/work"
P23_NICE = f"nice -n {P23['nice']} ionice -c 3"
P23_SAMPLES = list(P23["samples"])
P23_NEW = list(P23["new_gene_samples"])
P23_README = f"{workflow.basedir}/../docs/public_bat_plant_markers_23/README.md"
_p23_unknown = [s for s in P23_SAMPLES if s not in PB_ROWS]
if _p23_unknown:
    raise WorkflowError(f"public_bat_plant_markers_23.samples not in public_bats.samples: {_p23_unknown}")
_p23_missing = [s for s in P23_NEW if s not in P23_SAMPLES]
if _p23_missing:
    raise WorkflowError(f"new_gene_samples not in samples: {_p23_missing}")

P23_SETTINGS = json.dumps(
    {
        "samples": P23_SAMPLES,
        "ppm_samples": list(config["plant_pathogen_markers_public"]["samples"]),
        "new_gene_samples": P23_NEW,
        "plant_pathogen_prior_samples": list(config["plant_pathogen_markers_public"]["samples"]),
        "plant_association_prior_samples": (list(config["plant_pathogen_markers_public"]["samples"])
                                            + list(PAM["public_extra_samples"])),
        "public_dir": PAM["public_dir"].rstrip("/"),
        "ppm_genes_dir": PAM["public_genes_dir"].rstrip("/"),
        "pam_work": f"{RESULTS}/plant_association_markers/work",
        "own_genes_dir": f"{P23W}/genes",
        "script_dir": f"{workflow.basedir}/scripts",
        # Panels and thresholds, read from the two earlier configs and never restated.
        "ppm_references": PPM["references"],
        "ppm_families": PPM["families"],
        "pam_panel_tsv": PAM["panel_tsv"],
        "short_contig_bp": PAM["short_contig_bp"],
        "domains": PAM["domains"],
        "bacteria_domain": PAM["bacteria_domain"],
        "max_evalue": PAM["max_evalue"],
        "tiers": PAM["tiers"],
        # Earlier hit files, read as they stand, plus this rule's own.
        "ppm_hits": [f"{RESULTS}/plant_pathogen_markers_public/hits.tsv.gz", f"{P23W}/hits_pathogen.tsv.gz"],
        "pam_hits": [f"{RESULTS}/plant_association_markers/hits.tsv.gz",
                     f"{P23W}/hits_association.tsv.gz"],
        "ppm_animal_hits": [f"{RESULTS}/plant_pathogen_markers/hits.tsv.gz"],
        "ppm_animal_genes": f"{RESULTS}/plant_pathogen_markers/contig_genes.tsv.gz",
        "pam_animal_genes": f"{RESULTS}/plant_association_markers/work/animals.genes.tsv.gz",
        "animal_denominator": f"{RESULTS}/plant_association_markers/work/animals.denom.tsv",
        "gene_table": f"{P23_WORK}/public23.genes.tsv.gz",
        "denominator": f"{P23_WORK}/public23.denom.tsv",
        "protein_sources": f"{P23_WORK}/protein_sources.tsv",
        "s11_bins": P23["s11_bins"],
        "expected_s11_bins": P23["expected_s11_bins"],
        "s1_samples": PAM["samples"],
        "expected_nathusius": P23["expected_nathusius"],
        "diet_table": PAM["public_diet_table"],
        "plant_diets": PAM["plant_diets"],
        "insect_diets": PAM["insect_diets"],
        "low_yield_mb": P23["low_yield_mb"],
        "excluded_markers": P23["excluded_markers"],
    },
    separators=(",", ":"),
)


rule public_bat_plant_markers_23_genes:
    """pyrodigal meta mode on one of the two samples that have no proteins yet, one length class."""
    input:
        contigs=f"{RESULTS}/public_bats/{{run}}/{{run}}.contigs.fa",
        report=f"{RESULTS}/public_bats/{{run}}/kraken2/report.txt",
        kraken=f"{RESULTS}/public_bats/{{run}}/kraken2/contigs.tsv.gz",
        labels=f"{RESULTS}/public_bats/{{run}}/contig_labels.tsv.gz",
        script=f"{workflow.basedir}/scripts/public_bat_plant_markers_23.py",
        pam=f"{workflow.basedir}/scripts/plant_association_markers.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        faa=f"{P23W}/genes/{{which}}/{{run}}.faa",
    wildcard_constraints:
        run="|".join(sorted(P23_NEW, key=len, reverse=True)),
        which="long|short",
    params:
        settings=P23_SETTINGS,
        nice=P23_NICE,
    log:
        f"{LOGS}/public_bat_plant_markers_23/{{run}}.{{which}}.log",
    benchmark:
        f"{BENCH}/public_bat_plant_markers_23/{{run}}.{{which}}.tsv"
    threads: P23["threads"]
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{params.nice} python -I {input.script} genes '{params.settings}' {wildcards.run} "
        "{wildcards.which} {output.faa} {threads} > {log} 2>&1"


rule public_bat_plant_markers_23_query:
    """The 23-sample gene table and set B denominators, and the two FASTAs still to be searched."""
    input:
        new_faa=expand(f"{P23W}/genes/{{which}}/{{run}}.faa", which=["long", "short"], run=P23_NEW),
        ppm_faa=expand(f"{PAM['public_genes_dir'].rstrip('/')}/{{run}}.faa",
                       run=config["plant_pathogen_markers_public"]["samples"]),
        pam_long=expand(f"{RESULTS}/plant_association_markers/work/long/{{run}}.faa",
                        run=PAM["public_extra_samples"]),
        pam_short=expand(f"{RESULTS}/plant_association_markers/work/short/{{run}}.faa",
                         run=[s for s in P23_SAMPLES if s not in P23_NEW]),
        labels=expand(f"{RESULTS}/public_bats/{{run}}/contig_labels.tsv.gz", run=P23_SAMPLES),
        script=f"{workflow.basedir}/scripts/public_bat_plant_markers_23.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        genes=f"{P23_WORK}/public23.genes.tsv.gz",
        denom=f"{P23_WORK}/public23.denom.tsv",
        sources=f"{P23_WORK}/protein_sources.tsv",
        ppm=temp(f"{P23_WORK}/ppm_new.faa"),
        pam=temp(f"{P23_WORK}/pam_new.faa"),
    params:
        settings=P23_SETTINGS,
        nice=P23_NICE,
        work=P23_WORK,
    log:
        f"{LOGS}/public_bat_plant_markers_23/query.log",
    benchmark:
        f"{BENCH}/public_bat_plant_markers_23/query.tsv"
    shell:
        "{params.nice} python -I {input.script} query '{params.settings}' {params.work} {output.genes} "
        "{output.denom} {output.ppm} {output.pam} > {log} 2>&1"


rule public_bat_plant_markers_23_ppm:
    """DIAMOND blastp of the plant-pathogen panel against what it has never seen.

    The reference FASTA is the one run 399f947 pinned, by path and `ancient()`, so no UniProt fetch is
    started and the panel is reused exactly as it stands. DIAMOND is asked for a looser set than any tier
    keeps, as in commit a429c2e, so the rejected hits stay visible.
    """
    input:
        faa=rules.public_bat_plant_markers_23_query.output.ppm,
        reference=ancient(f"{RESULTS}/plant_pathogen_markers/reference/marker_proteins.faa"),
    output:
        hits=f"{P23W}/hits_pathogen.tsv.gz",
    params:
        work=f"{P23_WORK}/diamond_ppm",
        block_size=PPM["diamond_block_size"],
        nice=P23_NICE,
        evalue=1e-5,
        identity=25,
    log:
        f"{LOGS}/public_bat_plant_markers_23/search_pathogen.log",
    benchmark:
        f"{BENCH}/public_bat_plant_markers_23/search_pathogen.tsv"
    threads: P23["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "{params.nice} diamond makedb --in {input.reference} --db {params.work}/panel.dmnd "
        "--threads {threads}; "
        "{params.nice} diamond blastp --query {input.faa} --db {params.work}/panel.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -c > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule public_bat_plant_markers_23_pam:
    """DIAMOND blastp of the pinned plant-association panel against the two new samples."""
    input:
        faa=rules.public_bat_plant_markers_23_query.output.pam,
        reference=PAM["panel_faa"],
    output:
        hits=f"{P23W}/hits_association.tsv.gz",
    params:
        work=f"{P23_WORK}/diamond_pam",
        block_size=PAM["diamond_block_size"],
        nice=P23_NICE,
        evalue=1e-5,
        identity=25,
    log:
        f"{LOGS}/public_bat_plant_markers_23/search_association.log",
    benchmark:
        f"{BENCH}/public_bat_plant_markers_23/search_association.tsv"
    threads: P23["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "{params.nice} diamond makedb --in {input.reference} --db {params.work}/panel.dmnd "
        "--threads {threads}; "
        "{params.nice} diamond blastp --query {input.faa} --db {params.work}/panel.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -c > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule public_bat_plant_markers_23_tables:
    """The merged tables over 23 samples, the bins with their S11b GTDB names, and the diet comparison."""
    input:
        genes=rules.public_bat_plant_markers_23_query.output.genes,
        denom=rules.public_bat_plant_markers_23_query.output.denom,
        sources=rules.public_bat_plant_markers_23_query.output.sources,
        ppm_hits=rules.public_bat_plant_markers_23_ppm.output.hits,
        pam_hits=rules.public_bat_plant_markers_23_pam.output.hits,
        ppm_prior=f"{RESULTS}/plant_pathogen_markers_public/hits.tsv.gz",
        pam_prior=f"{RESULTS}/plant_association_markers/hits.tsv.gz",
        animal_hits=f"{RESULTS}/plant_pathogen_markers/hits.tsv.gz",
        animal_genes=f"{RESULTS}/plant_pathogen_markers/contig_genes.tsv.gz",
        pam_animals=f"{RESULTS}/plant_association_markers/work/animals.genes.tsv.gz",
        animal_denom=f"{RESULTS}/plant_association_markers/work/animals.denom.tsv",
        panel=PAM["panel_tsv"],
        s11=P23["s11_bins"],
        s1=PAM["samples"],
        diet=PAM["public_diet_table"],
        s10=f"{workflow.basedir}/scripts/supplement_s10.py",
        script=f"{workflow.basedir}/scripts/public_bat_plant_markers_23.py",
        readme=P23_README,
    output:
        contig=expand(f"{P23W}/markers_by_contig_{{panel}}_{{tier}}.tsv.gz",
                      panel=["plant_association", "plant_pathogen"],
                      tier=[t["tier_id"] for t in PAM["tiers"]]),
        samples=f"{P23W}/markers_by_sample.tsv",
        bins=f"{P23W}/markers_by_bin.tsv",
        tiers=f"{P23W}/tier_summary.tsv",
        sources=f"{P23W}/protein_sources.tsv",
        comparisons=f"{P23W}/comparisons.tsv",
        changes=f"{P23W}/comparison_changes.tsv",
        readme=f"{P23W}/README.md",
    params:
        settings=P23_SETTINGS,
        nice=P23_NICE,
        out_dir=P23W,
    log:
        f"{LOGS}/public_bat_plant_markers_23/tables.log",
    benchmark:
        f"{BENCH}/public_bat_plant_markers_23/tables.tsv"
    shell:
        "(set -e; {params.nice} python -I {input.script} tables '{params.settings}' {input.s10} "
        "{params.out_dir}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule public_bat_plant_markers_23:
    """Target: both panels over all 23 public bat samples."""
    input:
        rules.public_bat_plant_markers_23_tables.output,

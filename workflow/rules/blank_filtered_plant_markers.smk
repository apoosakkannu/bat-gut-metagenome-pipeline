"""Blank-derived flags for both plant marker searches, target `blank_filtered_plant_markers`.

No new marker search. The accepted marker genes of `plant_association_markers` (commit 6c0f0e2, four
tiers, bacterial and unclassified scope) and of `plant_pathogen_markers` (commit a429c2e) are read as
those runs wrote them and each hit gets three independent blank flags - the contig's or its bin's genus,
blank reads attracted by the contig, and nucleotide identity of the gene to a Blank2 gene. Every table is
written twice, over all hits and over the hits no rule flagged. See
docs/blank_filtered_plant_markers/README.md.

`blank_read_origin` (16e60db) kept only per-read hits with no contig column, so its alignment cannot be
reused at contig grain; it is redone here with the same tool, preset and thresholds against the hit
contigs ONLY (a few thousand, seconds of work). results/public_bats is read, never written.

Four cores at the lowest CPU and I/O priority, as the machine also runs another session's work.

Run:

  snakemake blank_filtered_plant_markers --allowed-rules blank_filtered_plant_markers,\
    blank_filtered_plant_markers_inventory,blank_filtered_plant_markers_sequences,\
    blank_filtered_plant_markers_map,blank_filtered_plant_markers_genes,\
    blank_filtered_plant_markers_flags,blank_filtered_plant_markers_tables --nolock --cores 4
"""

BFM = config["blank_filtered_plant_markers"]
BFMW = f"{RESULTS}/blank_filtered_plant_markers"
BFM_WORK = f"{BFMW}/work"
BFM_NICE = f"nice -n {BFM['nice']} ionice -c 3"
BFM_README = f"{workflow.basedir}/../docs/blank_filtered_plant_markers/README.md"

BFM_SETTINGS = json.dumps(
    {
        "pam_dir": BFM["pam_dir"].rstrip("/"),
        "ppm_contigs": BFM["ppm_contigs"],
        "ppm_tier": BFM["ppm_tier"],
        "assembly_dir": PAM["assembly_dir"].rstrip("/"),
        "public_dir": PAM["public_dir"].rstrip("/"),
        "public_samples": PAM_ALL_PUBLIC,
        "public_diet_table": PAM["public_diet_table"],
        "plant_diets": PAM["plant_diets"],
        "insect_diets": PAM["insect_diets"],
        "samples": PAM["samples"],
        "animal_runs": BIN_RUNS,
        "blank_run": PAM["blank_run"],
        "blank_like": PAM["blank_like"],
        "load_low": PAM["load_low"],
        "all_bins": PAM["all_bins"],
        "analysis_bins": PAM["analysis_bins"],
        "bacteria_domain": PAM["bacteria_domain"],
        "denominators": [f"{RESULTS}/plant_association_markers/work/animals.denom.tsv",
                         f"{RESULTS}/plant_association_markers/work/public_bats.denom.tsv"],
        # The blank-read rule and thresholds of blank_read_origin (16e60db), unchanged.
        "blank_genera": BAP_SETTINGS["blank_genera"],
        "min_identity": BFM["min_identity"],
        "min_query_cover": BFM["min_query_cover"],
        "min_gene_identity": BFM["min_gene_identity"],
        "min_gene_cover": BFM["min_gene_cover"],
    },
    separators=(",", ":"),
)


rule blank_filtered_plant_markers_inventory:
    """Every accepted marker gene of both searches as one table, plus its distinct contigs."""
    input:
        pam=expand(f"{RESULTS}/plant_association_markers/{{p}}markers_by_contig_{{tier}}.tsv.gz",
                   p=["", "unclassified_"], tier=[t["tier_id"] for t in PAM["tiers"]]),
        ppm=BFM["ppm_contigs"],
        script=f"{workflow.basedir}/scripts/blank_filtered_plant_markers.py",
    output:
        hits=f"{BFM_WORK}/hits.tsv",
        contigs=f"{BFM_WORK}/contigs.tsv",
    params:
        settings=BFM_SETTINGS,
        nice=BFM_NICE,
    log:
        f"{LOGS}/blank_filtered_plant_markers/inventory.log",
    shell:
        "{params.nice} python -I {input.script} inventory '{params.settings}' {output.hits} "
        "{output.contigs} > {log} 2>&1"


rule blank_filtered_plant_markers_sequences:
    """Nucleotides of the hit contigs and of the hit genes, both cohorts, one file each."""
    input:
        hits=rules.blank_filtered_plant_markers_inventory.output.hits,
        contigs=rules.blank_filtered_plant_markers_inventory.output.contigs,
        script=f"{workflow.basedir}/scripts/blank_filtered_plant_markers.py",
    output:
        contig_fa=f"{BFM_WORK}/hit_contigs.fa",
        gene_fa=f"{BFM_WORK}/hit_genes.fna",
    params:
        settings=BFM_SETTINGS,
        nice=BFM_NICE,
    log:
        f"{LOGS}/blank_filtered_plant_markers/sequences.log",
    threads: BFM["threads"]
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{params.nice} python -I {input.script} sequences '{params.settings}' {input.hits} "
        "{input.contigs} {output.contig_fa} {output.gene_fa} > {log} 2>&1"


rule blank_filtered_plant_markers_map:
    """Both blanks' host-free reads against the hit contigs (minimap2 sr, as blank_read_origin)."""
    input:
        reads=f"{RESULTS}/blank_read_origin/blank_reads.fa.gz",
        contigs=rules.blank_filtered_plant_markers_sequences.output.contig_fa,
    output:
        paf=f"{BFM_WORK}/blank_reads.paf",
    params:
        nice=BFM_NICE,
    log:
        f"{LOGS}/blank_filtered_plant_markers/map.log",
    benchmark:
        f"{BENCH}/blank_filtered_plant_markers/map.tsv"
    threads: BFM["threads"]
    conda:
        "../../envs/minimap2.yaml"
    shell:
        "({params.nice} minimap2 -x sr -c -t {threads} {input.contigs} {input.reads} > {output.paf}) "
        "2> {log}"


rule blank_filtered_plant_markers_genes:
    """blastn of the hit genes against the genes of the Blank2 assembly."""
    input:
        genes=rules.blank_filtered_plant_markers_sequences.output.gene_fa,
        blank=f"{PAM['assembly_dir'].rstrip('/')}/{PAM['blank_run']}/genes/{PAM['blank_run']}.fna",
    output:
        hits=f"{BFM_WORK}/blank2_gene_hits.tsv",
    params:
        nice=BFM_NICE,
        db=f"{BFM_WORK}/blank2_genes",
        identity=BFM["min_gene_identity"],
    log:
        f"{LOGS}/blank_filtered_plant_markers/genes.log",
    benchmark:
        f"{BENCH}/blank_filtered_plant_markers/genes.tsv"
    threads: BFM["threads"]
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -euo pipefail; mkdir -p $(dirname {params.db}); "
        "{params.nice} makeblastdb -in {input.blank} -dbtype nucl -out {params.db}; "
        "{params.nice} blastn -query {input.genes} -db {params.db} -outfmt "
        "'6 qseqid sseqid pident length qlen slen' -perc_identity {params.identity} "
        "-max_target_seqs 5 -num_threads {threads} > {output.hits}; "
        "rm -f {params.db}.*) > {log} 2>&1"


rule blank_filtered_plant_markers_flags:
    """The three rules per hit, and which of them fired."""
    input:
        hits=rules.blank_filtered_plant_markers_inventory.output.hits,
        paf=rules.blank_filtered_plant_markers_map.output.paf,
        genes=rules.blank_filtered_plant_markers_genes.output.hits,
        all_bins=PAM["all_bins"],
        analysis_bins=PAM["analysis_bins"],
        script=f"{workflow.basedir}/scripts/blank_filtered_plant_markers.py",
    output:
        flags=f"{BFMW}/hit_flags.tsv",
    params:
        settings=BFM_SETTINGS,
        nice=BFM_NICE,
        out_dir=BFMW,
    log:
        f"{LOGS}/blank_filtered_plant_markers/flags.log",
    shell:
        "{params.nice} python -I {input.script} flags '{params.settings}' {input.hits} {input.paf} "
        "{input.genes} {params.out_dir} > {log} 2>&1"


rule blank_filtered_plant_markers_tables:
    """Both versions of every table, the recomputed tests and what is left in the animals."""
    input:
        hits=rules.blank_filtered_plant_markers_inventory.output.hits,
        flags=rules.blank_filtered_plant_markers_flags.output.flags,
        samples=PAM["samples"],
        blank_like=PAM["blank_like"],
        diet=PAM["public_diet_table"],
        denom=f"{RESULTS}/plant_association_markers/work/animals.denom.tsv",
        public_denom=f"{RESULTS}/plant_association_markers/work/public_bats.denom.tsv",
        s10=f"{workflow.basedir}/scripts/supplement_s10.py",
        script=f"{workflow.basedir}/scripts/blank_filtered_plant_markers.py",
        readme=BFM_README,
    output:
        all_hits=f"{BFMW}/markers_by_contig_all.tsv.gz",
        filtered=f"{BFMW}/markers_by_contig_filtered.tsv.gz",
        summary=f"{BFMW}/flag_summary.tsv",
        animal=f"{BFMW}/markers_by_animal.tsv",
        comparisons=f"{BFMW}/comparisons.tsv",
        markers=f"{BFMW}/remaining_markers.tsv",
        genera=f"{BFMW}/remaining_genera.tsv",
        readme=f"{BFMW}/README.md",
    params:
        settings=BFM_SETTINGS,
        nice=BFM_NICE,
        out_dir=BFMW,
    log:
        f"{LOGS}/blank_filtered_plant_markers/tables.log",
    shell:
        "(set -e; {params.nice} python -I {input.script} tables '{params.settings}' {input.hits} "
        "{input.flags} {input.s10} {params.out_dir}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule blank_filtered_plant_markers:
    """Target: the flags and both versions of every table."""
    input:
        rules.blank_filtered_plant_markers_tables.output,

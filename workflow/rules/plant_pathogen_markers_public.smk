"""Plant-pathogen markers in the public bat diet metagenomes, target `plant_pathogen_markers_public`.

The same analysis as `plant_pathogen_markers` (commit a429c2e) on the public bat samples: the same pinned
panel of 125 reference proteins for 111 markers and the 36 decoys beside them, the same DIAMOND blastp
acceptance thresholds, the same contig filter (at least `min_contig_bp`, Kraken2 domain bacteria or
unclassified) and the same pyrodigal meta-mode gene calling. Nothing of the panel or the thresholds is
re-stated here: they are read from `config plant_pathogen_markers`, and the reference FASTA the 60-animal
run pinned is reused as it stands.

What differs is only the input set. The public bat samples are assembled, labelled and binned by the
`public_bats` rules, not by Stage 3c, so:

- contigs come from `results/public_bats/<sample>/<sample>.contigs.fa`;
- the domain label is read off each sample's own Kraken2 report tree (the public_bats Kraken2 rule runs
  without `--use-names`, so the contig table carries the taxid itself);
- the proteins are called here, with the Stage 3c settings (pyrodigal meta mode), because the public bat
  pipeline calls no genes;
- a marker contig is assigned to its metaWRAP refined bin, or to none;
- the bin quality tiers are the CheckM2 tiers of `config binning.quality`, and the GTDB-Tk classification
  is used where the sample already has one (`gtdbtk/gtdbtk.summary.tsv`, read as a parameter, so this rule
  never starts a GTDB-Tk run).

The sample list is `plant_pathogen_markers_public.samples`, so the five samples that are still assembling
can be added to the config and the rule rerun. Results go to results/plant_pathogen_markers_public,
separate from the 60-animal results.

Every table that lists a hit carries its identity, query cover, subject cover, e-value and bitscore, and
beside them the best decoy hit of the same protein; the best hit is banded by identity
(`identity_bands`) and flagged full length when both covers reach `full_length_cover`. The per-sample
table carries the diet group, diet and study of docs/bat_diet_selection.tsv and the bacterial share of
contig bases.

Three steps, all `nice`d and capped at `threads`, so the GTDB-Tk run and the assemblies that share this
machine keep their cores:

  plant_pathogen_markers_public_genes    kept contigs and their pyrodigal proteins, per sample;
  plant_pathogen_markers_public_search   DIAMOND blastp of all of them against the pinned panel;
  plant_pathogen_markers_public_tables   the marker call and the six tables.

Outputs in results/plant_pathogen_markers_public: markers_by_contig.tsv.gz, markers_by_bin.tsv,
markers_by_animal.tsv, samples.tsv, t3ss_bins.tsv and marker_summary.tsv.
README: docs/plant_pathogen_markers_public/README.md, copied beside the tables.
Run (the pinned reference FASTA of the 60-animal run has to exist):

  snakemake plant_pathogen_markers_public --cores 4 --nolock --allowed-rules \
    plant_pathogen_markers_public,plant_pathogen_markers_public_genes,\
    plant_pathogen_markers_public_search,plant_pathogen_markers_public_tables
"""

PPMP = config["plant_pathogen_markers_public"]
PPMPW = f"{RESULTS}/plant_pathogen_markers_public"
PPMP_README = f"{workflow.basedir}/../docs/plant_pathogen_markers_public/README.md"
PPMP_SAMPLES = list(PPMP["samples"])
_ppmp_unknown = [s for s in PPMP_SAMPLES if s not in PB_ROWS]
if _ppmp_unknown:
    raise WorkflowError(f"plant_pathogen_markers_public.samples not in public_bats.samples: {_ppmp_unknown}")
# Panel, decoys and thresholds: config plant_pathogen_markers, unchanged (commit a429c2e).
PPMP_SETTINGS = json.dumps(
    {
        "samples": PPMP_SAMPLES,
        "min_contig_bp": PPM["min_contig_bp"],
        "domains": PPM["domains"],
        "bacteria_domain": PPM["bacteria_domain"],
        "max_evalue": PPM["max_evalue"],
        "min_identity": PPM["min_identity"],
        "min_query_cover": PPM["min_query_cover"],
        "min_subject_cover": PPM["min_subject_cover"],
        "min_t3ss_markers": PPM["min_t3ss_markers"],
        "t3ss_families": PPM["t3ss_families"],
        "unclassified_genus": PPM["unclassified_genus"],
        "families": PPM["families"],
        "references": PPM["references"],
        "identity_bands": PPMP["identity_bands"],
        "full_length_cover": PPMP["full_length_cover"],
        "quality": BIN["quality"],
    },
    separators=(",", ":"),
)
PPMP_NICE = f"nice -n {PPMP['nice']} ionice -c 3"


rule plant_pathogen_markers_public_genes:
    """Kept contigs of one public bat sample and the pyrodigal meta-mode proteins called on them."""
    input:
        contigs=f"{PBS}/{{run}}.contigs.fa",
        report=f"{PBS}/kraken2/report.txt",
        kraken=f"{PBS}/kraken2/contigs.tsv.gz",
        script=f"{workflow.basedir}/scripts/plant_pathogen_markers_public.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        faa=f"{PPMPW}/genes/{{run}}.faa",
        genes=f"{PPMPW}/genes/{{run}}.genes.tsv.gz",
        stats=f"{PPMPW}/genes/{{run}}.contigs.tsv",
    wildcard_constraints:
        run="|".join(sorted(PPMP_SAMPLES, key=len, reverse=True)),
    params:
        settings=PPMP_SETTINGS,
        nice=PPMP_NICE,
    log:
        f"{LOGS}/plant_pathogen_markers_public/{{run}}.genes.log",
    benchmark:
        f"{BENCH}/plant_pathogen_markers_public/{{run}}.genes.tsv"
    threads: PPMP["threads"]
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "{params.nice} python -I {input.script} genes '{params.settings}' {wildcards.run} {input.contigs} "
        "{input.report} {input.kraken} {output.faa} {output.genes} {output.stats} {threads} > {log} 2>&1"


rule plant_pathogen_markers_public_search:
    """DIAMOND blastp of every sample's proteins against the pinned marker and decoy panel."""
    input:
        faa=expand(f"{PPMPW}/genes/{{run}}.faa", run=PPMP_SAMPLES),
        # The reference FASTA the 60-animal run pinned, by path and ancient(): the panel is reused exactly
        # as it stands and no UniProt fetch is started here.
        reference=ancient(f"{RESULTS}/plant_pathogen_markers/reference/marker_proteins.faa"),
    output:
        hits=f"{PPMPW}/hits.tsv.gz",
    params:
        settings=PPMP_SETTINGS,
        work=f"{PPMPW}/work",
        block_size=PPM["diamond_block_size"],
        nice=PPMP_NICE,
        # DIAMOND is asked for a looser set than the rule keeps, so the acceptance thresholds live in one
        # place (the tables step) and the rejected hits stay visible in hits.tsv.gz.
        evalue=1e-5,
        identity=25,
    log:
        f"{LOGS}/plant_pathogen_markers_public/search.log",
    benchmark:
        f"{BENCH}/plant_pathogen_markers_public/search.tsv"
    threads: PPMP["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; cat {input.faa} > {params.work}/query.faa; "
        "{params.nice} diamond makedb --in {input.reference} --db {params.work}/reference.dmnd "
        "--threads {threads}; "
        "{params.nice} diamond blastp --query {params.work}/query.faa --db {params.work}/reference.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -c > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule plant_pathogen_markers_public_tables:
    """Marker presence per contig, per bin and per sample, and the T3SS bins."""
    input:
        genes=expand(f"{PPMPW}/genes/{{run}}.genes.tsv.gz", run=PPMP_SAMPLES),
        stats=expand(f"{PPMPW}/genes/{{run}}.contigs.tsv", run=PPMP_SAMPLES),
        hits=rules.plant_pathogen_markers_public_search.output.hits,
        checkm2=expand(f"{PBR}/{{run}}/bins/refined_bins.checkm2.tsv", run=PPMP_SAMPLES),
        diet=PPMP["diet_table"],
        script=f"{workflow.basedir}/scripts/plant_pathogen_markers_public.py",
        readme=PPMP_README,
    output:
        contig=f"{PPMPW}/markers_by_contig.tsv.gz",
        bins=f"{PPMPW}/markers_by_bin.tsv",
        animal=f"{PPMPW}/markers_by_animal.tsv",
        samples=f"{PPMPW}/samples.tsv",
        t3ss=f"{PPMPW}/t3ss_bins.tsv",
        summary=f"{PPMPW}/marker_summary.tsv",
        readme=f"{PPMPW}/README.md",
    params:
        settings=PPMP_SETTINGS,
        genes=lambda wc, input: " ".join(input.genes),
        stats=lambda wc, input: " ".join(input.stats),
        bins_dir=PBR,
        nice=PPMP_NICE,
    log:
        f"{LOGS}/plant_pathogen_markers_public/tables.log",
    benchmark:
        f"{BENCH}/plant_pathogen_markers_public/tables.tsv"
    shell:
        "(set -e; {params.nice} python -I {input.script} tables '{params.settings}' '{params.genes}' "
        "'{params.stats}' {input.hits} {input.diet} {params.bins_dir} {output.contig} {output.bins} "
        "{output.animal} {output.samples} {output.t3ss} {output.summary}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule plant_pathogen_markers_public:
    """Target: the six tables."""
    input:
        rules.plant_pathogen_markers_public_tables.output,

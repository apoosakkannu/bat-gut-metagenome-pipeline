"""Plant-pathogen marker genes on the assembled contigs and in the bins, target `plant_pathogen_markers`.

A named panel of the genes a plant-pathogenic bacterium needs, searched in the predicted proteins of the kept
contigs: the hrp/hrc type III secretion system, the effectors AvrE, DspE/DspF and the Hop family, the
amylovoran operon amsA-amsL, pectate lyase and polygalacturonase (pelB, pehA), levansucrase (lsc), the
indole-3-acetic acid genes iaaM and iaaH, the Pantoea agglomerans pPATH genes pthG and hsvG, the coronatine
(cfa/cma/cor) and syringomycin (syr) clusters, ice nucleation (inaZ) and the HiVir phosphonate cluster around
pepM.

The references come from the databases the workflow already holds, each pinned by the sha256 of its sequence
in `plant_pathogen_markers.references`:

  refseq   proteins of the RefSeq reference proteomes of config/databases.yaml `erwiniaceae_references` -
           the Erwinia amylovora ATCC 49946 hrp pathogenicity island and ams operon (the same twelve ams
           accessions `erwiniaceae.ams_operon` pins), and the pepM block of Pantoea ananatis PA13;
  uniprot  one protein per accession from UniProt REST, for the markers no held proteome carries: the
           Pseudomonas syringae hrp regulators and Hop effectors, coronatine, syringomycin, inaZ, iaaM/iaaH,
           pthG/hsvG, pelB/pehA and a second pepM.

Several references can stand for one marker; the DIAMOND subject id is `<marker>|<accession>`, so the best
of them wins and the tables record which one it was.

Beside the markers the panel carries decoys: the paralogues a gut bacterium has for its own reasons - the
Escherichia coli K-12 flagellar export apparatus and switch, the colanic acid capsule machinery, and the
Salmonella SPI-1, SPI-2 and E. coli LEE injectisomes. A gene whose best hit is a decoy is not a marker gene,
however well it also hits one. Without them the hrc core collects FliI/FliP/FliQ homologs and the ams operon
collects Wzc/Wza/Wzb/WbaP homologs at 40-50% identity; `marker_summary.tsv` reports how many genes each
marker lost that way.

Three steps:

  plant_pathogen_markers_reference  build the pinned reference FASTA (UniProt REST + held proteomes);
  plant_pathogen_markers_search     DIAMOND blastp of the predicted proteins on the kept contigs against it;
  plant_pathogen_markers_tables     the marker call and the five tables.

Contigs and proteins are the set the other contig tables use and nothing is re-annotated: the MEGAHIT contigs
of the 60 binned animals (`BIN_RUNS`) of at least `min_contig_bp` kept by the bacteria-only filter
(results/contig_domain labels `bacteria` and `unclassified`), with the Stage 3c pyrodigal calls on them.

The hrc core is shared with the type III secretion systems of animal pathogens and commensal
Enterobacteriaceae, so the `min_t3ss_markers` rule in t3ss_bins.tsv is a secretion-system count, not a
plant-pathogen call; the table keeps the hrp and hrc counts apart and reports the markers of the families
marked `specific` beside them.

Outputs in results/plant_pathogen_markers: markers_by_contig.tsv.gz, markers_by_bin.tsv,
markers_by_animal.tsv, t3ss_bins.tsv, marker_summary.tsv and the reference record.
README: docs/plant_pathogen_markers/README.md, copied beside the tables.
Run: the two reference proteomes first (`--allowed-rules` cannot reach a rule of another stage, so
`erwiniaceae_fetch_reference` has to be asked for by file), then the target:

  snakemake data/erwiniaceae/references/{erwinia_amylovora_ATCC49946,pantoea_ananatis_PA13}.protein.gz \
    --allowed-rules erwiniaceae_fetch_reference --nolock
  snakemake plant_pathogen_markers --allowed-rules plant_pathogen_markers,\
    plant_pathogen_markers_reference,plant_pathogen_markers_search,plant_pathogen_markers_tables --nolock
"""

PPM = config["plant_pathogen_markers"]
PPMW = f"{RESULTS}/plant_pathogen_markers"
PPM_README = f"{workflow.basedir}/../docs/plant_pathogen_markers/README.md"
PPM_PROTEOMES = sorted({r["reference"] for r in PPM["references"] if r["source"] == "refseq"})
PPM_SETTINGS = json.dumps(
    {
        "runs": BIN_RUNS,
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
    },
    separators=(",", ":"),
)


rule plant_pathogen_markers_reference:
    """The pinned marker reference proteins (plant_pathogen_markers_reference.py)."""
    input:
        proteomes=expand(f"{PPM['proteome_dir'].rstrip('/')}/{{label}}.protein.gz", label=PPM_PROTEOMES),
        script=f"{workflow.basedir}/scripts/plant_pathogen_markers_reference.py",
    output:
        faa=f"{PPMW}/reference/marker_proteins.faa",
        table=f"{PPMW}/reference/reference_proteins.tsv",
    params:
        # A lambda, because `uniprot_url` contains `{accession}` and Snakemake would read it as a wildcard.
        settings=lambda wildcards: json.dumps(
            {"uniprot_url": PPM["uniprot_url"], "families": PPM["families"],
             "references": PPM["references"]},
            separators=(",", ":"),
        ),
        proteome_dir=PPM["proteome_dir"].rstrip("/"),
    log:
        f"{LOGS}/plant_pathogen_markers/reference.log",
    benchmark:
        f"{BENCH}/plant_pathogen_markers/reference.tsv"
    resources:
        download_slots=1,
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {params.proteome_dir} {output.faa} {output.table} "
        "> {log} 2>&1"


rule plant_pathogen_markers_search:
    """Kept-contig proteins, and DIAMOND blastp against the marker reference."""
    input:
        # Paths, not rules.<rule>.output, so the rule builds from the existing assembly and contig labels.
        labels=PPM["labels"],
        contigs=expand(f"{ASM}/{{run}}/megahit/asm/{{run}}.contigs.fa", run=BIN_RUNS),
        faa=expand(f"{ASM}/{{run}}/genes/{{run}}.faa", run=BIN_RUNS),
        reference=rules.plant_pathogen_markers_reference.output.faa,
        script=f"{workflow.basedir}/scripts/plant_pathogen_markers.py",
    output:
        genes=f"{PPMW}/contig_genes.tsv.gz",
        hits=f"{PPMW}/hits.tsv.gz",
    params:
        settings=PPM_SETTINGS,
        asm=ASM,
        work=f"{PPMW}/work",
        block_size=PPM["diamond_block_size"],
        # DIAMOND is asked for a looser set than the rule keeps, so the acceptance thresholds live in one
        # place (the tables step) and the rejected hits stay visible in hits.tsv.gz.
        evalue=1e-5,
        identity=25,
    log:
        f"{LOGS}/plant_pathogen_markers/search.log",
    benchmark:
        f"{BENCH}/plant_pathogen_markers/search.tsv"
    threads: PPM["diamond_threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "python -I {input.script} select '{params.settings}' {input.labels} {params.asm} "
        "{params.work}/contigs.faa {output.genes}; "
        "diamond makedb --in {input.reference} --db {params.work}/reference.dmnd --threads {threads}; "
        "diamond blastp --query {params.work}/contigs.faa --db {params.work}/reference.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -c > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule plant_pathogen_markers_tables:
    """Marker presence per contig, per bin and per animal, and the T3SS bins (plant_pathogen_markers.py)."""
    input:
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        genes=rules.plant_pathogen_markers_search.output.genes,
        hits=rules.plant_pathogen_markers_search.output.hits,
        summary=PPM["summary"],
        run_tables=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        bin_function=PPM["bin_function_table"],
        script=f"{workflow.basedir}/scripts/plant_pathogen_markers.py",
        readme=PPM_README,
    output:
        contig=f"{PPMW}/markers_by_contig.tsv.gz",
        bins=f"{PPMW}/markers_by_bin.tsv",
        animal=f"{PPMW}/markers_by_animal.tsv",
        t3ss=f"{PPMW}/t3ss_bins.tsv",
        summary=f"{PPMW}/marker_summary.tsv",
        readme=f"{PPMW}/README.md",
    params:
        settings=PPM_SETTINGS,
        bina_runs=f"{BINA}/runs",
    log:
        f"{LOGS}/plant_pathogen_markers/tables.log",
    benchmark:
        f"{BENCH}/plant_pathogen_markers/tables.tsv"
    shell:
        "(set -e; python -I {input.script} tables '{params.settings}' {input.s1} {input.genes} "
        "{input.hits} {input.summary} {params.bina_runs} {input.bin_function} {output.contig} "
        "{output.bins} {output.animal} {output.t3ss} {output.summary}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule plant_pathogen_markers:
    """Target: the five tables and the reference record."""
    input:
        rules.plant_pathogen_markers_tables.output,
        rules.plant_pathogen_markers_reference.output.table,

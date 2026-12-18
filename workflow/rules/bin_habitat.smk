"""Isolation source and host of the nearest reference genomes of every analysis bin, target `bin_habitat`.

The question this answers: for each bacterial analysis bin of the 60 binned animals, where were its
closest known relatives isolated from - a plant, an insect, another animal, a human, soil or water,
food, or nothing the metadata names. Nothing is re-binned, re-assembled or re-annotated: the bins are
the Stage 3m analysis bins of `results/bin_function_table/bin_function_table.tsv` exactly as they are.

Close relatives of a bin are the reference genomes within `min_ani` ANI of it, from two sources:

  * the GTDB-Tk species representative (`closest_genome_reference`) and closest placement reference
    already recorded per bin in supplement/S3c_bin_gtdb.tsv, with the ANI GTDB-Tk reported;
  * every pinned reference genome of this repository - the Bartonella, Campylobacter, Chlamydia,
    Enterococcus, Escherichia, Escherichia pathotype, opportunist, Rickettsia, Streptococcus,
    Vibrio, plant-pathogen, Lonsdalea and Erwiniaceae panels - that skani places within the same
    ANI cut at an alignment fraction of at least `min_alignment_fraction`.

Habitat comes from the metadata of those references, not from this repository's own labels: the NCBI
datasets v2 assembly report, which carries the BioSample `host` and `isolation_source`, with the GTDB
R220 metadata as the fallback for an isolation source NCBI no longer returns. The host field is read
first and the isolation source second; `bin_habitat:` in config/config.yaml holds the keyword lists
and their precedence, and reference_metadata.tsv records the field and keyword that decided each
reference, so every call can be checked.

Five steps:

  bin_habitat_inventory  resolve the pinned references to FASTA files, fetching the pinned
                         assemblies no earlier rule left on disk (sha256 verified);
  bin_habitat_ani        skani dist of the analysis bins against those references;
  bin_habitat_relatives  the close relatives of each bin, from skani and from GTDB-Tk;
  bin_habitat_metadata   GTDB R220 metadata download, NCBI reports, and the habitat call;
  bin_habitat_tables     the four tables.

Outputs in results/bin_habitat: close_relatives.tsv (one row per bin and reference),
reference_metadata.tsv (one row per reference), bin_habitat_shares.tsv (one row per bin, counts and
shares per group), habitat_by_host_group.tsv, plant_dominant_bins.tsv and summary.tsv.
README: docs/bin_habitat/README.md, copied beside the tables.
Run: `bin_habitat --allowed-rules bin_habitat,bin_habitat_inventory,bin_habitat_ani,bin_habitat_relatives,bin_habitat_gtdb_metadata,bin_habitat_metadata,bin_habitat_tables --nolock`.
"""

BH = config["bin_habitat"]
BHW = f"{RESULTS}/bin_habitat"
BH_README = f"{workflow.basedir}/../docs/bin_habitat/README.md"
BH_REPO = f"{workflow.basedir}/.."
# A lambda, because the settings carry `bin_fasta` with its `{run}` and `{bin}` placeholders and
# Snakemake would read them as wildcards in a plain params string.
BH_SETTINGS = lambda wildcards: json.dumps(BH, separators=(",", ":"))


rule bin_habitat_inventory:
    """The repository's pinned reference genomes resolved to FASTA files (bin_habitat.py inventory)."""
    input:
        tables=[f"{BH_REPO}/{spec['path']}" for spec in BH["pinned_tables"]],
        databases=f"{BH_REPO}/{BH['databases_yaml']}",
        script=f"{workflow.basedir}/scripts/bin_habitat.py",
    output:
        table=f"{BHW}/pinned_references.tsv",
    params:
        settings=BH_SETTINGS,
        repo=BH_REPO,
        refs=f"{BHW}/refs",
    log:
        f"{LOGS}/bin_habitat/inventory.log",
    benchmark:
        f"{BENCH}/bin_habitat/inventory.tsv"
    resources:
        download_slots=1,
    shell:
        "python -I {input.script} inventory '{params.settings}' {params.repo} {params.refs} "
        "{output.table} > {log} 2>&1"


rule bin_habitat_ani:
    """skani dist of every bacterial analysis bin against the pinned reference genomes."""
    input:
        inventory=rules.bin_habitat_inventory.output.table,
        bins=f"{BH_REPO}/{BH['bin_table']}",
        script=f"{workflow.basedir}/scripts/bin_habitat.py",
    output:
        queries=f"{BHW}/work/bin_fastas.txt",
        references=f"{BHW}/work/reference_fastas.txt",
        dist=f"{BHW}/work/skani_dist.tsv",
    params:
        settings=BH_SETTINGS,
        repo=BH_REPO,
        # skani's own screening cut, below the rule's: the rule applies min_ani and
        # min_alignment_fraction in one place, and the rejected pairs stay visible in skani_dist.tsv.
        screen=90,
    log:
        f"{LOGS}/bin_habitat/ani.log",
    benchmark:
        f"{BENCH}/bin_habitat/ani.tsv"
    threads: 8
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; python -I {input.script} ani '{params.settings}' {params.repo} {input.inventory} "
        "{output.queries} {output.references}; "
        "skani dist --ql {output.queries} --rl {output.references} -o {output.dist} "
        "-t {threads} -s {params.screen}) > {log} 2>&1"


rule bin_habitat_relatives:
    """Reference genomes within the ANI cut of each bin, from skani and from GTDB-Tk."""
    input:
        dist=rules.bin_habitat_ani.output.dist,
        gtdb=f"{BH_REPO}/{BH['gtdb_table']}",
        bins=f"{BH_REPO}/{BH['bin_table']}",
        script=f"{workflow.basedir}/scripts/bin_habitat.py",
    output:
        table=f"{BHW}/close_relatives.tsv",
    params:
        settings=BH_SETTINGS,
        repo=BH_REPO,
    log:
        f"{LOGS}/bin_habitat/relatives.log",
    benchmark:
        f"{BENCH}/bin_habitat/relatives.tsv"
    shell:
        "python -I {input.script} relatives '{params.settings}' {params.repo} {input.dist} "
        "{output.table} > {log} 2>&1"


rule bin_habitat_gtdb_metadata:
    """GTDB R220 bacterial metadata, pinned by sha256 (the fallback isolation-source source)."""
    output:
        archive=f"{BHW}/work/bac120_metadata_r220.tsv.gz",
    params:
        url=BH["gtdb_metadata_url"],
        sha256=BH["gtdb_metadata_sha256"],
    log:
        f"{LOGS}/bin_habitat/gtdb_metadata.log",
    benchmark:
        f"{BENCH}/bin_habitat/gtdb_metadata.tsv"
    resources:
        download_slots=1,
    shell:
        "(set -e; curl -fsSL --retry 4 --retry-delay 5 -o {output.archive} {params.url}; "
        "echo '{params.sha256}  {output.archive}' | sha256sum -c -) > {log} 2>&1"


rule bin_habitat_metadata:
    """Isolation source, host and habitat group of every close relative (bin_habitat.py metadata)."""
    input:
        relatives=rules.bin_habitat_relatives.output.table,
        inventory=rules.bin_habitat_inventory.output.table,
        gtdb=rules.bin_habitat_gtdb_metadata.output.archive,
        script=f"{workflow.basedir}/scripts/bin_habitat.py",
    output:
        table=f"{BHW}/reference_metadata.tsv",
    params:
        settings=BH_SETTINGS,
        repo=BH_REPO,
    log:
        f"{LOGS}/bin_habitat/metadata.log",
    benchmark:
        f"{BENCH}/bin_habitat/metadata.tsv"
    resources:
        download_slots=1,
    shell:
        "python -I {input.script} metadata '{params.settings}' {params.repo} {input.inventory} "
        "{input.relatives} {input.gtdb} {output.table} > {log} 2>&1"


rule bin_habitat_tables:
    """Habitat shares per bin and per host group, the flagged bins and the summary."""
    input:
        relatives=rules.bin_habitat_relatives.output.table,
        metadata=rules.bin_habitat_metadata.output.table,
        bins=f"{BH_REPO}/{BH['bin_table']}",
        script=f"{workflow.basedir}/scripts/bin_habitat.py",
        readme=BH_README,
    output:
        bins=f"{BHW}/bin_habitat_shares.tsv",
        host_groups=f"{BHW}/habitat_by_host_group.tsv",
        flagged=f"{BHW}/plant_dominant_bins.tsv",
        summary=f"{BHW}/summary.tsv",
        readme=f"{BHW}/README.md",
    params:
        settings=BH_SETTINGS,
        repo=BH_REPO,
    log:
        f"{LOGS}/bin_habitat/tables.log",
    benchmark:
        f"{BENCH}/bin_habitat/tables.tsv"
    shell:
        "(set -e; python -I {input.script} tables '{params.settings}' {params.repo} {input.relatives} "
        "{input.metadata} {output.bins} {output.host_groups} {output.flagged} {output.summary}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule bin_habitat:
    """Target: the close relatives, their metadata and the four tables."""
    input:
        rules.bin_habitat_tables.output,
        rules.bin_habitat_relatives.output,
        rules.bin_habitat_metadata.output,

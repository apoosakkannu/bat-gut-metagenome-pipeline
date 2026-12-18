"""Plant-interaction profile per bin, target `plant_interaction_profile`.

The number of DISTINCT plant-interaction gene families present in each of the 509 bacterial analysis bins, in
three groups - colonisation and surface life, plant-polymer degradation, and the plant growth-promotion
functions rule `plant_association` already counts - from the eggNOG KEGG-KO and CAZy calls that already exist
for those bins. No new database and nothing re-searched on the bins.

Two reference panels bracket the scale and are annotated here with the same eggNOG-mapper database and settings,
because no eggNOG annotation of them existed: the 11 pinned Erwiniaceae plant-associated references (CEILING,
proteins called here with pyrodigal in single-genome mode from the sha256-verified cached assemblies) and the
62-genome Escherichia pathotype panel (FLOOR, proteins reused unchanged from `escherichia_pathotype`).

The family list is defined directly from KEGG orthologues and CAZy families. The PLaBAse PGPT ontology page was
not reachable from the session that wrote this stage (2026-11-24), so no PLaBAse list is used and PLaBAse is not
cited for it; the definitions table says this on every row. Family list and settings:
`plant_interaction_profile:` in config/config.yaml. Outputs and columns: plant_interaction_profile.py and
plant_interaction_columns.tsv. Bacteria only throughout.

The eggNOG job runs at nice 19 / ionice -c3 with DIAMOND block size 2 and 4 index chunks (about 20 GB instead of
40 GB) because this machine also carries another session's public-bat binning.

Run:
  snakemake plant_interaction_profile --cores 8 --nolock \
    --allowed-rules plant_interaction_erwiniaceae_proteins plant_interaction_reference_proteins \
                    plant_interaction_eggnog plant_interaction_profile
"""

import json
import os

import yaml

PIP = config["plant_interaction_profile"]
PIPW = f"{RESULTS}/plant_interaction_profile"
PIP_SCRIPT = f"{workflow.basedir}/scripts/plant_interaction_profile.py"
PIP_NICE = f"nice -n {PIP['nice']} ionice -c 3"

with open(DATABASES_FILE) as _handle:
    _PIP_REFS = yaml.safe_load(_handle)["erwiniaceae_references"]

# Only what the pyrodigal step needs, so envs/pyrodigal.yaml does not have to carry PyYAML.
PIP_SETTINGS = json.dumps(
    {
        **{k: v for k, v in PIP.items() if k != "families"},
        "families": PIP["families"],
        "erwiniaceae_entries": {
            name: {
                "accession": _PIP_REFS[name]["accession"],
                "organism": _PIP_REFS[name]["organism"],
                "genomic_sha256": (_PIP_REFS[name].get("genomic") or {}).get("sha256", ""),
            }
            for name in PIP["erwiniaceae_references"]
        },
    },
    separators=(",", ":"),
)
PIP_SETTINGS_JSON = f"{LOGS}/plant_interaction_profile/settings.json"


def _pip_settings_file():
    os.makedirs(os.path.dirname(PIP_SETTINGS_JSON), exist_ok=True)
    with open(PIP_SETTINGS_JSON, "w") as fh:
        fh.write(PIP_SETTINGS)
    return PIP_SETTINGS_JSON


rule plant_interaction_erwiniaceae_proteins:
    """Proteins of the 11 pinned Erwiniaceae references: pyrodigal single-genome mode (the mode `funcgen` uses
    on the bins) on the cached genomic FASTA, whose sha256 is verified against config/databases.yaml first.
    Headers are `<genome_id>|<n>`, so every protein carries its genome."""
    input:
        databases=DATABASES_FILE,
        genomes=[f"{PIP['erwiniaceae_cache']}/{name}.genomic.gz" for name in PIP["erwiniaceae_references"]],
        script=PIP_SCRIPT,
    output:
        faa=f"{PIPW}/work/erwiniaceae.faa",
        table=f"{PIPW}/work/erwiniaceae_proteins.tsv",
    params:
        cache=PIP["erwiniaceae_cache"],
        nice=PIP_NICE,
    log:
        f"{LOGS}/plant_interaction_profile/erwiniaceae_proteins.log",
    benchmark:
        f"{BENCH}/plant_interaction_profile/erwiniaceae_proteins.tsv"
    threads: 4
    conda:
        "../../envs/pyrodigal.yaml"
    run:
        settings_json = _pip_settings_file()
        shell("{params.nice} python -I {input.script} erwiniaceae-proteins @" + settings_json +
              " {params.cache} {output.faa} {output.table} > {log} 2>&1")


rule plant_interaction_reference_proteins:
    """Both panels in one FASTA: the Erwiniaceae calls above plus the 62 Escherichia panel proteomes of
    `escherichia_pathotype` reused unchanged (never re-called), with one row per reference recording where its
    proteins came from."""
    input:
        faa=rules.plant_interaction_erwiniaceae_proteins.output.faa,
        table=rules.plant_interaction_erwiniaceae_proteins.output.table,
        panel=PIP["escherichia_references"],
        proteins=PIP["escherichia_proteins"],
        script=PIP_SCRIPT,
    output:
        faa=f"{PIPW}/work/references.faa",
        table=f"{PIPW}/plant_interaction_reference_proteins.tsv",
    log:
        f"{LOGS}/plant_interaction_profile/reference_proteins.log",
    run:
        settings_json = _pip_settings_file()
        shell("python -I {input.script} reference-proteins @" + settings_json +
              " {input.faa} {input.table} {output.faa} {output.table} > {log} 2>&1")


rule plant_interaction_eggnog:
    """eggNOG-mapper (DIAMOND, eggNOG 5.0.2) on the reference proteins only - the bins keep the `funcgen`
    annotation and are never re-annotated. Same database, version and sensitivity mode as `funcgen`; smaller
    DIAMOND blocks and more index chunks, which change memory and speed but not the calls."""
    input:
        faa=rules.plant_interaction_reference_proteins.output.faa,
    output:
        f"{PIPW}/work/references.emapper.annotations",
    params:
        data=PIP["eggnog_data_dir"],
        sensmode=PIP["eggnog_sensmode"],
        block_size=PIP["eggnog_block_size"],
        index_chunks=PIP["eggnog_index_chunks"],
        work=f"{PIPW}/work/eggnog",
        nice=PIP_NICE,
    log:
        f"{LOGS}/plant_interaction_profile/eggnog.log",
    benchmark:
        f"{BENCH}/plant_interaction_profile/eggnog.tsv"
    threads: PIP["eggnog_threads"]
    resources:
        mem_mb=PIP["eggnog_mem_mb"],
    conda:
        "../../envs/eggnog_mapper.yaml"
    shell:
        "(set -e; mkdir -p {params.work}; "
        "{params.nice} emapper.py -i {input.faa} --itype proteins -m diamond "
        "--sensmode {params.sensmode} --block_size {params.block_size} --index_chunks {params.index_chunks} "
        "--data_dir {params.data} --output references --output_dir {params.work} --temp_dir {params.work} "
        "--cpu {threads} --override; "
        "mv {params.work}/references.emapper.annotations {output}) > {log} 2>&1"


rule plant_interaction_profile:
    """The profile tables: family definitions, per bin, per reference, the panel ceiling and floor, animal and
    host medians, and the bins that reach the reference level."""
    input:
        bin_table=PIP["bin_table"],
        bin_annotations=PIP["bin_annotations"],
        samples=PIP["samples"],
        references=rules.plant_interaction_reference_proteins.output.table,
        annotations=rules.plant_interaction_eggnog.output[0],
        script=PIP_SCRIPT,
    output:
        families=f"{PIPW}/plant_interaction_families.tsv",
        bins=f"{PIPW}/plant_interaction_bins.tsv",
        references_table=f"{PIPW}/plant_interaction_references.tsv",
        reference_summary=f"{PIPW}/plant_interaction_reference_summary.tsv",
        by_animal=f"{PIPW}/plant_interaction_by_animal.tsv",
        by_host=f"{PIPW}/plant_interaction_by_host.tsv",
        flagged=f"{PIPW}/plant_interaction_flagged_bins.tsv",
        columns=f"{PIPW}/plant_interaction_columns.tsv",
        summary=f"{PIPW}/plant_interaction_profile.json",
    log:
        f"{LOGS}/plant_interaction_profile/plant_interaction_profile.log",
    benchmark:
        f"{BENCH}/plant_interaction_profile/plant_interaction_profile.tsv"
    run:
        settings_json = _pip_settings_file()
        shell("python -I {input.script} tables @" + settings_json +
              " {input.annotations} {input.references} " + PIPW + " > {log} 2>&1")

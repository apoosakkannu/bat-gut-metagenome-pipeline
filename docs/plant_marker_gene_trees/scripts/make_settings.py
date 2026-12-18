"""Build the settings json for the plant marker gene trees.

Everything the tree build needs, resolved once: the contig rules block, the plant-pathogen panel,
the hit and gene tables of our 60 animals, the 23-sample public bat table, the pinned reference
genome proteins of the tree inventory run, and the tool binaries.
"""
import csv
import json
import os
import sys

import yaml

W = "WORKDIR/plantmarkertrees-1125"
SRC = f"{W}/src"
REPO = "WORKDIR/birds-bat-s3b-1117/repo"
INV = "WORKDIR/ppm-tree-inv-1124"
ENVS = f"{REPO}/.snakemake/conda"

cfg = yaml.safe_load(open(f"{SRC}/config/config.yaml"))
ppm = cfg["plant_pathogen_markers"]

binning = cfg["binning"]
rows = list(csv.DictReader(open(f"{SRC}/resources/samples.tsv"), delimiter="\t"))
runs = [r["run_accession"] for r in rows
        if r["batch"] in binning["batches"]
        and (r["group"] != "control" or binning["include_controls"])]
assert len(runs) == 60, len(runs)

host = {r["run_accession"]: r["host"] for r in rows}
sample_id = {r["run_accession"]: r["sample_id"] for r in rows}

s = {
    "repo": REPO,
    "src": SRC,
    "work": W,
    "contig_rules": cfg["contig_rules"],
    "stats_module": f"{SRC}/workflow/scripts/supplement_s10.py",
    "blank_module": f"{SRC}/workflow/scripts/blank_filtered_plant_markers.py",
    "rules_module": f"{SRC}/workflow/scripts/contig_rules_common.py",

    "max_evalue": ppm["max_evalue"],
    "ppm": {"families": ppm["families"], "references": ppm["references"]},
    "reference_proteins": "results/plant_pathogen_markers/reference/reference_proteins.tsv",
    "reference_faa": "results/plant_pathogen_markers/reference/marker_proteins.faa",

    # our 60 animals
    "ppm_hits": "results/plant_pathogen_markers/hits.tsv.gz",
    "ppm_genes": "results/plant_pathogen_markers/contig_genes.tsv.gz",
    "animal_runs": runs,
    "animal_host": host,
    "animal_sample_id": sample_id,
    "labels": "results/contig_domain/contig_domain_labels.tsv.gz",
    "assembly_dir": "WORKDIR/birds-bat-s3c-1117/out",
    "all_bins": "results/stage3m_binning/all/bins.tsv",
    "all_bin_dir": "results/stage3m_binning/runs",
    "analysis_bins": "results/bin_function_table/bin_function_table.tsv",
    "expected_all_bins": 538,
    "expected_analysis_bins": 509,

    # the 23 public bat samples, set B, unfiltered (contig rules definition 7)
    "public23_sens60": "results/public_bat_plant_markers_23/markers_by_contig_plant_pathogen_sens60.tsv.gz",
    "public23_sources": "results/public_bat_plant_markers_23/protein_sources.tsv",
    "public_dir": "results/public_bats",

    # the tree inventory of 17e0656 and its pinned reference genomes
    "inventory": "results/plant_marker_tree_inventory/plant_marker_tree_inventory.tsv",
    "inventory_commit": "17e0656",
    "ref_genomes": f"{INV}/genomes.tsv",
    "ref_genome_prot": f"{INV}/prot",
    "ref_genome_hits": f"{INV}/out/ref_hits.tsv",

    # acceptance, as the author asked
    "min_identity": 60.0,
    "min_query_cover": 80.0,
    "min_subject_cover": 80.0,
    "version": "B_clean_density",

    "threads": 8,
    "nice": ["nice", "-n", "19", "ionice", "-c", "3"],
    "diamond": f"{ENVS}/231bae94e24a9cb1e83113d6b218da0a_/bin/diamond",
    "mafft": f"{ENVS}/99d336b921a812e1600dc9726a3f6bdf_/bin/mafft",
    "iqtree2": f"{ENVS}/95e99a314b07820b07c6ecee657f47c5_/bin/iqtree2",
    "treeplot_python": f"{ENVS}/8a167400632c36f4c0efa6a49ea26727_/bin/python",
}

for key in ("diamond", "mafft", "iqtree2", "treeplot_python", "ref_genome_hits"):
    if not os.path.exists(s[key]):
        sys.exit(f"missing {key}: {s[key]}")

json.dump(s, open(f"{W}/settings.json", "w"), indent=1)
print("wrote settings.json", len(runs), "animal runs")

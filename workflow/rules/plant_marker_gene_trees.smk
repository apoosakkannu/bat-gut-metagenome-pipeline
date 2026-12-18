"""The plant marker gene trees, target `plant_marker_gene_trees`.

`docs/plant_marker_gene_trees/scripts/*.py` are committed beside their tables, but they were never wired
into Snakemake, so `marker_summary.tsv`, `nearest_reference.tsv` and `bat_diet_comparison.tsv` - all three
read by the manuscript text - are written by no rule. This file wires them.

The scripts are unchanged. Their settings builder (`scripts/make_settings.py`) resolved its paths against
one person's working directories and the conda prefixes of one checkout, which is why the run was never
reproducible; the settings are rebuilt here from the config blocks and from `workflow.basedir`, and the
tool binaries come from the pinned environments instead of a hard-coded prefix.

ONE INPUT IS NOT IN THE REPOSITORY. The tree set is rooted on the pinned reference genomes of the tree
inventory run (`17e0656`): their table, their proteins and their panel hits. Those three live outside the
repository and nothing in `results/` holds them, so this rule reads them from
`config plant_marker_gene_trees.reference_genomes` - a config block that does not exist yet and is
proposed, not added, in `docs/text_number_followups/proposals/config_block.yaml`. Until those three inputs
are deposited under `resources/` and the block is added, this rule is wired but cannot run, and that is
stated rather than worked around.

  collect.py   the marker genes of the 60 animals, the 23 public bats and the reference genomes
  trees.py     MAFFT per marker and IQ-TREE on each alignment
  tables.py    marker_summary.tsv, nearest_reference.tsv, bat_diet_comparison.tsv, tree_members.tsv,
               tree_build.tsv, heatmap_marker_by_animal.tsv
  figure.py    plant_marker_gene_trees.pdf
"""

import json
import os

PMGT_DOCS = f"{workflow.basedir}/../docs/plant_marker_gene_trees"
PMGT_SCRIPTS = f"{PMGT_DOCS}/scripts"
PMGT_OUT = f"{RESULTS}/plant_marker_gene_trees"
PMGT_SETTINGS_JSON = f"{PMGT_OUT}/settings.json"
PMGT_TABLES = ["marker_summary.tsv", "nearest_reference.tsv", "bat_diet_comparison.tsv",
               "tree_members.tsv", "tree_build.tsv", "heatmap_marker_by_animal.tsv"]

# The acceptance the author asked the tree set for: 60 % identity at the contig-rules covers, on the main
# version. Written here because it is this analysis's own choice, not a threshold of either panel.
PMGT_MIN_IDENTITY = 60.0
PMGT_MIN_QUERY_COVER = 80.0
PMGT_MIN_SUBJECT_COVER = 80.0
PMGT_VERSION = "B_clean_density"

_PMGT_PPM = config["plant_pathogen_markers"]
_PMGT_PAM = config["plant_association_markers"]
# Proposed, not added: see the module docstring and proposals/config_block.yaml.
_PMGT_REFS = config.get("plant_marker_gene_trees", {}).get("reference_genomes", {})


def pmgt_settings():
    return {
        "repo": ".",
        "contig_rules": config["contig_rules"],
        "stats_module": f"{workflow.basedir}/scripts/supplement_s10.py",
        "blank_module": f"{workflow.basedir}/scripts/blank_filtered_plant_markers.py",
        "rules_module": f"{workflow.basedir}/scripts/contig_rules_common.py",
        "max_evalue": _PMGT_PPM["max_evalue"],
        "ppm": {"families": _PMGT_PPM["families"], "references": _PMGT_PPM["references"]},
        "reference_proteins": f"{RESULTS}/plant_pathogen_markers/reference/reference_proteins.tsv",
        "reference_faa": f"{RESULTS}/plant_pathogen_markers/reference/marker_proteins.faa",
        "ppm_hits": f"{RESULTS}/plant_pathogen_markers/hits.tsv.gz",
        "ppm_genes": f"{RESULTS}/plant_pathogen_markers/contig_genes.tsv.gz",
        "animal_runs": PMGT_RUNS,
        "animal_host": {r["run_accession"]: r["host"] for r in SAMPLES},
        "animal_sample_id": {r["run_accession"]: r["sample_id"] for r in SAMPLES},
        "labels": f"{CD}/contig_domain_labels.tsv.gz",
        "assembly_dir": _PMGT_PAM["assembly_dir"],
        "all_bins": _PMGT_PAM["all_bins"],
        "all_bin_dir": _PMGT_PAM["all_bin_dir"],
        "analysis_bins": _PMGT_PAM["analysis_bins"],
        "expected_all_bins": _PMGT_PAM["expected_all_bins"],
        "expected_analysis_bins": _PMGT_PAM["expected_analysis_bins"],
        "public23_sens60": (f"{RESULTS}/public_bat_plant_markers_23/"
                            "markers_by_contig_plant_pathogen_sens60.tsv.gz"),
        "public23_sources": f"{RESULTS}/public_bat_plant_markers_23/protein_sources.tsv",
        "public_dir": f"{RESULTS}/public_bats",
        "inventory": f"{RESULTS}/plant_marker_tree_inventory/plant_marker_tree_inventory.tsv",
        "inventory_commit": "17e0656",
        # Not in the repository: proposed config block, see the module docstring.
        "ref_genomes": _PMGT_REFS.get("genomes", ""),
        "ref_genome_prot": _PMGT_REFS.get("protein_dir", ""),
        "ref_genome_hits": _PMGT_REFS.get("hits", ""),
        "min_identity": PMGT_MIN_IDENTITY,
        "min_query_cover": PMGT_MIN_QUERY_COVER,
        "min_subject_cover": PMGT_MIN_SUBJECT_COVER,
        "version": PMGT_VERSION,
        "threads": 8,
        "nice": ["nice", "-n", "19", "ionice", "-c", "3"],
        # Resolved by the conda environments of the steps, not by a hard-coded prefix.
        "diamond": "diamond",
        "mafft": "mafft",
        "iqtree2": "iqtree2",
        "treeplot_python": "python",
    }


PMGT_RUNS = [r["run_accession"] for r in SAMPLES
             if r["batch"] in config["binning"]["batches"]
             and (r["group"] != "control" or config["binning"]["include_controls"])]


rule plant_marker_gene_trees_settings:
    """The settings, rebuilt from the config blocks instead of one checkout's absolute paths."""
    input:
        config="config/config.yaml",
        sheet=SAMPLE_SHEET,
    output:
        settings=PMGT_SETTINGS_JSON,
    run:
        s = pmgt_settings()
        missing = [k for k in ("ref_genomes", "ref_genome_prot", "ref_genome_hits") if not s[k]]
        if missing:
            raise WorkflowError(
                "plant_marker_gene_trees: the pinned reference genomes of the tree inventory are not in "
                "this repository and config has no `plant_marker_gene_trees.reference_genomes` block yet "
                f"({', '.join(missing)}). See docs/text_number_followups/proposals/config_block.yaml.")
        os.makedirs(os.path.dirname(output.settings), exist_ok=True)
        with open(output.settings, "w") as fh:
            json.dump(s, fh, indent=1)


rule plant_marker_gene_trees_collect:
    """The marker genes of the animals, the public bats and the reference genomes."""
    input:
        settings=PMGT_SETTINGS_JSON,
        script=f"{PMGT_SCRIPTS}/collect.py",
        ppm_hits=f"{RESULTS}/plant_pathogen_markers/hits.tsv.gz",
        public23=(f"{RESULTS}/public_bat_plant_markers_23/"
                  "markers_by_contig_plant_pathogen_sens60.tsv.gz"),
        inventory=f"{RESULTS}/plant_marker_tree_inventory/plant_marker_tree_inventory.tsv",
    output:
        done=touch(f"{PMGT_OUT}/.collect_done"),
    params:
        out=PMGT_OUT,
        nice="nice -n 19 ionice -c 3",
    log:
        f"{LOGS}/plant_marker_gene_trees/collect.log",
    threads: 8
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; mkdir -p {params.out}; {params.nice} python -I {input.script} {input.settings} "
        "{params.out}) > {log} 2>&1"


rule plant_marker_gene_trees_trees:
    """MAFFT per marker and IQ-TREE on each alignment."""
    input:
        settings=PMGT_SETTINGS_JSON,
        script=f"{PMGT_SCRIPTS}/trees.py",
        collected=rules.plant_marker_gene_trees_collect.output.done,
    output:
        done=touch(f"{PMGT_OUT}/.trees_done"),
    params:
        out=PMGT_OUT,
        nice="nice -n 19 ionice -c 3",
    log:
        f"{LOGS}/plant_marker_gene_trees/trees.log",
    threads: 8
    conda:
        "../../envs/iqtree.yaml"
    shell:
        "(set -e; {params.nice} python -I {input.script} {input.settings} {params.out}) > {log} 2>&1"


rule plant_marker_gene_trees_tables:
    """The three tables the manuscript text reads, and the three that describe the build."""
    input:
        settings=PMGT_SETTINGS_JSON,
        script=f"{PMGT_SCRIPTS}/tables.py",
        trees=rules.plant_marker_gene_trees_trees.output.done,
    output:
        tables=expand(f"{PMGT_OUT}/{{table}}", table=PMGT_TABLES),
        docs=expand(f"{PMGT_DOCS}/{{table}}", table=PMGT_TABLES),
    params:
        out=PMGT_OUT,
        docs=PMGT_DOCS,
        nice="nice -n 19 ionice -c 3",
    log:
        f"{LOGS}/plant_marker_gene_trees/tables.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "(set -e; {params.nice} python -I {input.script} {input.settings} {params.out}; "
        "cp {output.tables} {params.docs}/) > {log} 2>&1"


rule plant_marker_gene_trees:
    """Target: the marker gene trees and their tables."""
    input:
        rules.plant_marker_gene_trees_tables.output,

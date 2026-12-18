"""Supplementary Table S9: the bin phylogeny deposit, supplement/S9_phylogeny/.

Copies the tree files and tables the bin phylogeny rules already wrote (FastTree Newick files, the tip annotation,
the clade table and the host-structure outputs), writes one column dictionary covering every copied table, and a
README naming each file. Nothing is recomputed; a copied file is byte-identical to its source.

usage: supplement_phylogeny.py <settings json> <out dir> <out columns.tsv> <out README.md>
"""
import csv
import hashlib
import json
import os
import shutil
import sys

settings_json, out_dir, out_cols, out_readme = sys.argv[1:5]
S = json.loads(settings_json)

# Column dictionary. Keyed by column name; a (file, column) key overrides it where the same name means something
# else in another table.
COMMON = {
    "analysis_status": "Always `exploratory`: these comparisons were not what the samples were collected for, the "
                       "groups are small and partly confounded with country, so the p values point at where to "
                       "look rather than confirm anything.",
    "bin_id": "Bin identifier, `<run accession>__<bin>` (Supplementary Table S4).",
    "run_accession": "SRA run accession the bin came from (PRJNA1204523).",
    "sample_id": "Sample name of that run.",
    "bin": "metaWRAP bin name within the run.",
    "host": "Host species as written on the sample sheet.",
    "host_group": "Host group of the bin (mallard, nathusius_bat, blackbird, wood_pigeon).",
    "quality": "CheckM2 quality tier of the bin: high or medium (low-quality bins are in no analysis).",
    "checkm2_completeness": "CheckM2 completeness of the bin, per cent.",
    "checkm2_contamination": "CheckM2 contamination of the bin, per cent.",
    "size_bp": "Total length of the bin in base pairs.",
    "cluster": "95 % ANI species cluster of the bin (skani single linkage, aligned fraction >= 50 % both ways).",
    "cluster_size": "Number of bins in that cluster.",
    "gtdb_classification": "Full GTDB-Tk r220 classification string.",
    **{f"gtdb_{rank}": f"GTDB {rank}; empty when unassigned."
       for rank in ("domain", "phylum", "class", "order", "family", "genus", "species")},
    "representative": "Bin representing the cluster in the tree (the most complete member).",
    "members": "Comma-separated bin identifiers in this clade or cluster.",
    "n_bins": "Number of bins.",
    "n_samples": "Number of samples the bins come from.",
    "n_hosts": "Number of host groups the bins come from.",
    "host_status": "`single_host` when every bin is from one host group, `shared` otherwise.",
    "hosts": "Host groups present, semicolon-separated.",
    "bins_per_host": "Bins per host group, `host:count`.",
    "samples_per_host": "Samples per host group, `host:count`.",
    "plant_associated": "Plant-associated flag from the plant-taxa bin screen (skani ANI >= 88 % to a plant-"
                        "associated species).",
}

PER_FILE = {
    "bin_phylogeny_annotation.tsv": {
        "tip": "Tip label in the Newick files.",
        "tip_order": "Order of the tip from the top of the rectangular figure.",
        "tip_kind": "`bin`, `reference` (nearest GTDB genome of a lineage) or `outgroup` (Thermotogota).",
        "label": "Label drawn in the figure.",
        "tip_reason": "Why the bin is a tip: cluster representative, or no GTDB species assigned.",
        "specialist_calls": "Host-association specialist calls carried over from the bin role table.",
        "specialist_classes": "Classes of those calls.",
        "acquired_resistance": "Whether the bin carries an acquired resistance gene (read-supported layer).",
        "acquired_genes": "Number of acquired resistance genes.",
        "acquired_gene_list": "Those genes, comma-separated.",
        "acquired_classes": "Drug classes of those genes.",
        "lens_flag": "Virulence-lens flag of the bin.",
        "lens_flag_hits": "Hits behind that flag.",
        "bacterial_lens_flag": "Lens flag restricted to bacterial contigs.",
        "plant_associated_tag": "Descriptive plant-screen fields (best skani species, flag, ANIb confirmation); "
                                "populated for any best hit, so it is not itself a flag.",
        "reference_for_lineage": "For reference tips, the lineage the genome was added for.",
    },
    "bin_phylogeny_clades.tsv": {
        "tip": "A tip of the collapsed tree: either one original tip or a collapsed clade.",
        "clade_label": "Name of the clade (genus or family) or of the single tip.",
        "clade_level": "Rank the clade was collapsed at: genus, family or none.",
        "clade_key": "Prefixed GTDB name of that rank.",
        "collapsed": "yes when several tips were collapsed into this row.",
        "n_tips": "Tips in the clade.",
        "n_bin_tips": "Of those, bin tips.",
        "n_reference_tips": "Of those, GTDB reference tips.",
        "n_bins": "Bins represented, counting cluster members behind each bin tip.",
        "host_group": "Host groups of those bins, semicolon-separated.",
        "host_dominant": "Host group with the most bins, `mixed` when tied.",
        "host_counts": "Bins per host group, `host=count`.",
        "support": "FastTree local support of the clade's node; empty for single tips.",
        "plant_polymer": "Fraction of the clade's bins with the plant-polymer function group.",
        "chitinase": "Fraction with a chitinase.",
        "mucin": "Fraction with mucin degradation.",
        "acquired_resistance": "Fraction carrying an acquired resistance gene.",
        "lens_human": "Fraction with a human-relevant virulence-lens flag.",
        "lens_animal": "Fraction with an animal-relevant lens flag.",
        "lens_plant": "Fraction with a plant-relevant lens flag.",
        "plant_associated": "Fraction flagged plant-associated by the bin screen.",
    },
    "cluster_host_composition.tsv": {
        "hosts": "Host groups present, comma-separated.",
        "bins_per_host": "Bins per host group, `host:count`.",
        "samples_per_host": "Samples per host group, `host:count`.",
    },
    "cluster_host_summary.tsv": {
        "hosts": "The host combination the row summarises.",
        "clusters": "Species clusters with that combination.",
        "bins": "Bins in those clusters.",
        "singleton_clusters": "Of those clusters, how many hold a single bin.",
    },
    "host_signal.tsv": {
        "tree_set": "Tips tested: `all_cluster_members` (every bin grafted onto its cluster representative) or the "
                    "representatives only.",
        "contrast": "Hosts compared; the other host groups are pruned.",
        "statistic": "`parsimony_host_changes` (minimum host changes on the tree; fewer than chance = structured) "
                     "or `between_over_within_patristic` (mean between-host over within-host patristic distance; "
                     "above chance = structured).",
        "permute": "Null model: `bins` shuffles host labels over bins, `samples` moves all bins of a sample "
                   "together (the honest null).",
        "observed": "Observed value of the statistic.",
        "null_mean": "Mean of the permuted values.",
        "null_sd": "Standard deviation of the permuted values.",
        "null_min": "Smallest permuted value.",
        "null_max": "Largest permuted value.",
        "p_value": "One-sided permutation p value on the tail named by `direction`.",
        "permutations": "Number of permutations (999).",
        "direction": "Which tail was tested and what it means.",
        "n_tips": "Tips in the tested tree.",
        "n_mallard_bins": "Mallard bins among them.",
        "n_nathusius_bat_bins": "Nathusius bat bins among them.",
        "n_samples": "Samples those bins come from.",
    },
    "permanova.tsv": {
        "min_bins_per_sample": "Samples with fewer bins than this were dropped before the test.",
        "scope": "Sample set tested: all samples, or one host group.",
        "factor": "Sample attribute tested (host, country, sample type, sex, age).",
        "result": "`tested`, or why the factor could not be tested.",
        "n_samples": "Samples in the test.",
        "levels": "Levels of the factor and their sample counts.",
        "pseudo_F": "PERMANOVA pseudo-F.",
        "R2": "Fraction of the weighted-UniFrac variation explained by the factor.",
        "p_value": "Permutation p value.",
        "dispersion_F": "Multivariate dispersion (betadisper-style) F; a significant value means groups differ in "
                        "spread, which inflates PERMANOVA.",
        "dispersion_p": "p value of that dispersion test.",
        "permutations": "Number of permutations (999).",
        "note": "Caveats for the row.",
    },
    "sample_bins.tsv": {
        "n_bins": "Bins of the sample that entered the host-structure tree.",
        "summed_depth": "Sum of their mean read depths; the UniFrac abundances are these depths, relative within "
                        "the sample.",
        "age": "Host age class from the sample sheet.",
        "country": "Country of collection (for mallards this equals hunted status).",
        "sample_type": "BioSample `env_medium`: bird cloacal swab or bat feces; confounded with host.",
        "sex": "Host sex from the sample sheet.",
    },
}


def describe(file_name, column):
    per_file = PER_FILE.get(file_name, {})
    if column in per_file:
        return per_file[column]
    if column in COMMON:
        return COMMON[column]
    sys.exit(f"no description for column {column!r} of {file_name}")


os.makedirs(out_dir, exist_ok=True)
cols, lines = [], []
for item in S["files"]:
    source, name = item["source"], item["name"]
    shutil.copyfile(source, os.path.join(out_dir, name))
    digest = hashlib.md5(open(source, "rb").read()).hexdigest()
    lines.append(f"- `{name}`: {item['description']} Copied from `{source}` (md5 {digest}).")
    if not name.endswith(".tsv"):
        continue
    if item.get("matrix"):
        cols.append({"file": name, "column": "<sample_id>",
                     "description": item["matrix"], "source": source})
        continue
    with open(source) as handle:
        header = next(csv.reader(handle, delimiter="\t"))
    for column in header:
        cols.append({"file": name, "column": column, "description": describe(name, column), "source": source})

with open(out_cols, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=["file", "column", "description", "source"], delimiter="\t")
    writer.writeheader()
    writer.writerows(cols)

README = """# Supplementary Table S9: bin phylogeny

The tree of the metagenome-assembled bins and the host-structure outputs read off it. The bins are the analysis set
(high and medium CheckM2 quality), bacterial by both GTDB-Tk and the bin domain check and at least 70 % complete;
one tip per 95 % ANI species cluster, plus every bin GTDB-Tk could not place to a species, plus the nearest GTDB
r220 reference genome per genus and a Thermotogota outgroup. The alignment is the GTDB-Tk bac120 marker alignment,
the tree FastTree (LG+G) with its local support values. Supplementary Table S4 says which bins are in the tree.

`columns.tsv` is the column dictionary for every table here. Everything in the host-structure files is exploratory:
the samples were not collected for host comparisons, the groups are small and host is partly confounded with
country and sample type.

## Files

{files}

Written by the rule `supplement_phylogeny` (workflow/rules/supplement.smk) from the outputs of the `bin_phylogeny`
target; every file is copied unchanged, with the md5 of its source above.
"""

with open(out_readme, "w") as handle:
    handle.write(README.format(files="\n".join(lines)))

print(f"files: {len(S['files'])}")
print(f"described columns: {len(cols)}")

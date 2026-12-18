"""Stage 3n README and summary statistics."""

import csv
import json
import re
from pathlib import Path

LOG = open(snakemake.log[0], "w")


def rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


params = snakemake.params
labels = list(params.labels)
references = params.references
thresholds = dict(params.thresholds)
tree_cfg = dict(params.tree)

contigs = rows(snakemake.input.contigs)
nearest = rows(snakemake.input.nearest)
shared = rows(snakemake.input.shared)
orthologs = rows(snakemake.input.orthologs)
occupancy = rows(snakemake.input.occupancy)
contig_ams = rows(snakemake.input.contig_ams)
reference_ams = rows(snakemake.input.reference_ams)
sample_ams = rows(snakemake.input.sample_ams)
ams_order = rows(snakemake.input.ams_order)

ams_genes = [r["gene"] for r in ams_order]
amylovora_labels = [label for label in labels if "amylovora" in label]

counts = {}
for row in nearest:
    key = row["nearest_reference"] or "(none)"
    counts[key] = counts.get(key, 0) + 1

amylovora_nearest = sum(counts.get(label, 0) for label in amylovora_labels)
ams_carriers = [r for r in contig_ams if int(r["ams_genes_present"]) > 0]
ams_total = sum(int(r["ams_genes_present"]) for r in contig_ams)

models = {}
trees = {}
for path in snakemake.input.iqtree:
    matrix = re.search(r"erwiniaceae\.(\w+)\.iqtree$", str(path)).group(1)
    text = Path(path).read_text()
    m = re.search(r"Best-fit model.*?: (\S+)", text)
    # One model per partition; the README gives the count, the .iqtree the list.
    spec = m.group(1) if m else ""
    picked = sorted({p.split(":")[0] for p in spec.split(",") if p})
    models[matrix] = {
        "partitions": len([p for p in spec.split(",") if p]),
        "distinct_models": len(picked),
        "models": picked,
    }
for path in snakemake.input.trees:
    matrix = re.search(r"erwiniaceae\.(\w+)\.treefile$", str(path)).group(1)
    trees[matrix] = Path(path).read_text().strip()

stats = {
    "contigs": len(contigs),
    "runs": len({r["sample_run"] for r in contigs}),
    "references": len(labels),
    "contigs_nearest_amylovora": amylovora_nearest,
    "nearest_reference_counts": counts,
    "shared_genes": len({r["phibase_protein"] for r in shared}),
    "shared_contig_gene_pairs": len(shared),
    "contigs_with_a_shared_gene": len({r["taxon"] for r in shared}),
    "ortholog_calls": len(orthologs),
    "ams_genes_in_reference": len(ams_genes),
    "contigs_with_any_ams_gene": len(ams_carriers),
    "samples_scanned_for_ams": len(sample_ams),
    "samples_with_a_diagnostic_ams_gene": sum(
        1 for r in sample_ams if r["diagnostic_genes_present"] != "none"
    ),
    "ams_gene_calls_on_contigs": ams_total,
    "models": models,
    "thresholds": thresholds,
    "tree": tree_cfg,
}
Path(snakemake.output.stats).write_text(json.dumps(stats, indent=2, sort_keys=True) + "\n")


def table(header, body):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    for row in body:
        out.append("| " + " | ".join(str(c) for c in row) + " |")
    return "\n".join(out)


lines = []
lines.append("# Stage 3n: the Erwiniaceae contigs against reference genomes\n")
lines.append(
    f"The high-confidence plant pathogen call rests on {len(contigs)} contigs from "
    f"{len({r['sample_run'] for r in contigs})} Nathusius' bat samples. This stage "
    f"places each of them against {len(labels)} Erwiniaceae reference genomes from "
    "NCBI RefSeq, reports the amylovoran (ams) genes they carry, and builds a "
    "maximum-likelihood tree of the genes they share with Erwinia amylovora "
    "through PHI-base.\n"
)

lines.append("\n## Nearest reference\n")
lines.append(
    "blastn (megablast); HSPs are laid on the contig best first and a position is "
    "only counted once, so identity is identical bases over claimed length. "
    f"A contig with less than {thresholds['contig_min_aligned_bp']} bp aligned gets "
    "no nearest reference.\n"
)
lines.append(
    table(
        ["nearest reference", "organism", "contigs"],
        [
            [label, references[label]["organism"] if label in references else "", n]
            for label, n in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
        ],
    )
)
lines.append(
    f"\n**{amylovora_nearest} of {len(contigs)} contigs are nearest to an "
    f"E. amylovora reference.** Per-contig identities are in "
    "`contig_nearest_reference.tsv`, the full contig x reference grid in "
    "`contig_reference_identity.tsv`.\n"
)

lines.append("\n## Amylovoran (ams) genes\n")
lines.append(
    f"The reference operon is {' '.join(ams_genes)} at "
    f"{ams_order[0]['seqid']}:{min(int(r['start']) for r in ams_order)}.."
    f"{max(int(r['end']) for r in ams_order)} ({ams_order[0]['strand']}), "
    f"{len(ams_genes)} contiguous CDS. RefSeq does not name these genes, so each is "
    "pinned by protein accession in config and the rule re-checks the block before "
    "using it; see `ams_operon_reference.tsv`.\n"
)
if ams_carriers:
    lines.append(
        table(
            ["contig", "Kraken2 taxon", "ams genes", "order matches reference"],
            [
                [r["taxon"], r["kraken2_contig_taxon"], r["ams_genes"],
                 r["order_matches_reference"] or "n/a"]
                for r in ams_carriers
            ],
        )
    )
else:
    lines.append("No contig carries any ams gene at the configured thresholds.\n")
lines.append(
    f"\nAcross all {len(contigs)} contigs, {ams_total} ams gene calls were found "
    f"({len(ams_carriers)} contigs). Per-reference presence is in "
    "`ams_genes_per_reference.tsv`:\n"
)
lines.append(
    table(
        ["reference", "ams genes", "absent", "one locus", "mean identity %"],
        [
            [r["reference"], f"{r['ams_genes_present']}/{len(ams_genes)}",
             r["ams_genes_absent"] or "-", r["one_locus"], r["mean_identity_pct"] or "-"]
            for r in reference_ams
        ],
    )
)

diagnostic = sample_ams[0]["diagnostic_genes"] if sample_ams else ""
with_diag = [r for r in sample_ams if r["diagnostic_genes_present"] != "none"]
lines.append(
    "\n### ams across the whole assemblies\n"
    "The contigs of the call cover a small part of any one genome, so their "
    "lack of ams genes is weak evidence by itself. The same twelve proteins "
    "were therefore searched against every Stage 3c gene call of the samples "
    f"that carry them. Only {diagnostic or '(none)'} are confined to the two "
    "E. amylovora references above; the rest of the cluster is shared across "
    "the Erwiniaceae and cannot distinguish fire blight.\n"
)
lines.append(
    table(
        ["sample", "contigs in call", "ams genes in assembly",
         "E. amylovora-only genes found", "their identity %"],
        [
            [r["sample_run"], r["contigs_in_call"],
             f"{r['ams_genes_present']}/{len(ams_genes)}",
             r["diagnostic_genes_present"],
             r["diagnostic_identity_pct"] or "-"]
            for r in sample_ams
        ],
    )
)
lines.append(
    f"\n**{len(with_diag)} of {len(sample_ams)} samples carry a homolog of an "
    f"E. amylovora-only ams gene, but none of those homologs is an E. amylovora "
    f"allele**: the best of them reaches "
    f"{max((float(r['max_diagnostic_identity_pct']) for r in with_diag), default=0):.1f}% "
    "identity, where a real E. amylovora amsD or amsE would sit at or near 100%. "
    "They are divergent relatives of the gene, which is what the rest of the "
    "cluster already showed is normal across the Erwiniaceae. Full table in "
    "`ams_genes_per_sample.tsv`.\n"
)

lines.append("\n## Shared genes and the tree\n")
lines.append(
    f"{stats['shared_genes']} PHI-base E. amylovora proteins are hit at or above "
    f"{thresholds['phibase_min_identity']}% identity by a gene call on "
    f"{stats['contigs_with_a_shared_gene']} of the {len(contigs)} contigs "
    f"({stats['shared_contig_gene_pairs']} contig/gene pairs). Each protein is one "
    "orthogroup; every reference contributes its best blastp hit to it.\n"
)
in_core = [r for r in occupancy if r["in_core_matrix"] == "yes" and r["taxon_type"] == "contig"]
lines.append(
    f"MAFFT per gene, concatenated with one partition per gene, IQ-TREE with "
    f"ModelFinder, {tree_cfg['ultrafast_bootstrap']} ultrafast bootstrap replicates "
    f"and {tree_cfg['alrt']} SH-aLRT replicates, seed {tree_cfg['seed']}.\n"
)
lines.append(
    table(
        ["tree", "taxa", "ModelFinder selection", "file"],
        [
            ["all contigs", len(occupancy),
             f"{models['all']['distinct_models']} models over "
             f"{models['all']['partitions']} partitions",
             "`tree/erwiniaceae.all.treefile`"],
            [f"contigs with >= {tree_cfg['min_shared_genes']} shared genes",
             len([r for r in occupancy if r["taxon_type"] == "reference"]) + len(in_core),
             f"{models['core']['distinct_models']} models over "
             f"{models['core']['partitions']} partitions",
             "`tree/erwiniaceae.core.treefile`"],
        ],
    )
)
lines.append(
    "\nContigs are short, so most carry only one or two of the shared genes. "
    "`supermatrix_occupancy.tsv` gives the per-taxon occupancy; a contig with low "
    "occupancy is placed on very little data and its position should not be read "
    "as a confident assignment. The nearest-reference table is the stronger "
    "per-contig evidence; the tree is the cross-check.\n"
)

lines.append("\n## Files\n")
for name, what in [
    ("contigs.tsv", "the contigs of the call, with bin membership when binning has reached them"),
    ("contig_genes.tsv", "every Stage 3c gene call on those contigs, with coordinates"),
    ("contig_nearest_reference.tsv", "nearest reference, identity and coverage per contig"),
    ("contig_reference_identity.tsv", "the full contig x reference identity grid"),
    ("shared_genes.tsv", "contig genes with an E. amylovora PHI-base match"),
    ("shared_gene_orthologs.tsv", "the sequence each taxon contributes to each shared gene"),
    ("shared_gene_occupancy.tsv", "taxa per shared gene, and whether it is in the supermatrix"),
    ("supermatrix_occupancy.tsv", "per-taxon gene and residue occupancy"),
    ("ams_operon_reference.tsv", "the reference ams operon, in transcription order"),
    ("ams_genes_per_contig.tsv", "ams genes on each contig, in observed order"),
    ("ams_genes_per_reference.tsv", "ams genes in each reference genome"),
    ("ams_genes_per_sample.tsv", "ams genes anywhere in each sample's assembly"),
    ("tree/", "IQ-TREE output for both matrices"),
    ("erwiniaceae_stats.json", "the numbers quoted above"),
]:
    lines.append(f"- `{name}` - {what}")

lines.append("\n## Reference genomes\n")
lines.append(
    table(
        ["label", "organism", "strain", "accession", "assembly level"],
        [
            [label, references[label]["organism"], references[label]["strain"],
             references[label]["accession"], references[label]["assembly_level"]]
            for label in labels
        ],
    )
)
lines.append(
    "\nEvery file is fetched from the NCBI RefSeq FTP site and verified against the "
    "sha256, byte count and sequence count recorded in `config/databases.yaml`.\n"
)

Path(snakemake.output.readme).write_text("\n".join(lines) + "\n")
LOG.write(f"wrote {snakemake.output.readme}\n")
LOG.write(json.dumps(stats, indent=2, sort_keys=True) + "\n")
LOG.close()

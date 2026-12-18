"""Stage 3f, host lens: the PHI-base contig-route hits labelled by the host of their reference gene's source organism.

Every hit gets one of human / animal / plant / shared / generic from the PHI-base host groups of the protein it
matched, counted per sample and per host group, and joined to the Stage 3m refined bins so each bin is one row with
its Kraken2 genus, CheckM2 completeness and its hits per label. The label is a property of the reference entry, not
of the sample; the README written beside the tables says so.

Beside the all-hits columns every table carries two diagnostic columns per label, one per filter. A PHI-base
protein is diagnostic when it has no DIAMOND blastp homolog at or above `virulence_lens.diagnostic_min_identity`
in the reference proteomes, so the conserved Enterobacteriaceae core a gut organism carries anyway is not counted
as a host-labelled hit.

Two reference sets, because one does not serve both ends. The `all` filter is the plant-pathogen call's six
proteomes (`plant_pathogen.gut_relatives`, the same `gut_relatives.dmnd`); it is the right one for the plant lens,
whose pathogens are not in that set. Three of the six are enteric pathogens (EPEC E2348/69, S. Typhimurium LT2,
C. rodentium ICC168), so that filter also deletes their own virulence genes from the human and animal lenses. The
`commensal` filter uses only `virulence_lens.commensal_gut_relatives` and is the one those two lenses read.
`virulence_lens.lens_filter` records which lens reads which.

Both come out of the same DIAMOND run: the database prefixes every sequence id with its organism label, so the
commensal subset is that table restricted to those prefixes.

The per-bin table also carries a flag: a bin whose Kraken2 majority genus fits a lens
(`virulence_lens.bin_flag.genera`) and which carries at least `bin_flag.min_diagnostic_hits` diagnostic hits of
that lens, under that lens's own filter.

The VFDB, Victors and E. coli set contig hits are labelled too, by the lens of their reference's source species
(`virulence_lens.species_lens`, config/virulence_species_lens.tsv), after a per-database minimum reference length
(`virulence_lens.min_reference_length`). Their columns stand beside the PHI-base ones; the diagnostic filters do
not apply to them. Beside each database's hit count stands its count of distinct genes (reference alleles grouped
by gene name), and `virulence_db_references.tsv` gives each database's reference sequences and distinct gene names.

The PHI-base hits on bacterial source organisms carry distinct-gene counts too, per sample and per host group
(union over its samples): a gene name within its source species, and the gene names alone, for all hits and for
the diagnostic hits under each label's own filter. PHI-base stands in `virulence_db_references.tsv` as two rows,
bacterial and non-bacterial source organisms.

Every PHI-base column also comes as a `bacterial_` column over bacterial source organisms only, beside the
all-sources one, with its own bin flag: the bacterial/eukaryote split of the PHI-base source-species table
(workflow/scripts/phibase_domain.py on the NCBI taxonomy dump `virulence_lens.taxonomy_nodes` / `taxonomy_names`).
Target: `virulence_lens`.
"""

import json

VL = config["virulence_lens"]
VLW = f"{RESULTS}/stage3f_virulence_lens"
VL_BINW = f"{RESULTS}/stage3m_binning/analysis"
VL_RUNS = sorted({r for s in VL["table_sets"] for r in VR_SETS[s]})
VL_README = f"{workflow.basedir}/../docs/virulence_lens/README.md"
VL_SPECIES_LENS = f"{workflow.basedir}/../{VL['species_lens']}"
# The two passes of the bacteria-only filter, and the key columns each table is merged on.
VL_LAYERS = f"{VLW}/.layers"
VL_MERGE_SPECS = " ".join([
    "virulence_lens_by_sample.tsv:run_accession",
    "virulence_lens_by_host_group.tsv:host_group",
    "virulence_lens_by_bin.tsv:run_accession,bin",
    "virulence_lens_contigs.tsv:run_accession,contig",
    "virulence_db_references.tsv:database",
])

_VL_COMMENSALS = VL["commensal_gut_relatives"]
_unknown = [g for g in _VL_COMMENSALS if g not in config["plant_pathogen"]["gut_relatives"]]
if _unknown:
    raise WorkflowError(
        f"virulence_lens.commensal_gut_relatives not in plant_pathogen.gut_relatives: {_unknown}"
    )
_unknown = [k for k in VL["lens_filter"] if VL["lens_filter"][k] not in ("all", "commensal")]
if _unknown:
    raise WorkflowError(f"virulence_lens.lens_filter values must be all|commensal: {_unknown}")

# What the labelling script needs from the config, as one JSON argument (no spaces, no single quotes).
VL_SETTINGS = json.dumps(
    {
        "commensal_gut_relatives": _VL_COMMENSALS,
        "lens_filter": VL["lens_filter"],
        "bin_flag": VL["bin_flag"],
        "min_reference_length": VL["min_reference_length"],
        "species_lens": VL_SPECIES_LENS,
        "taxonomy_nodes": VL["taxonomy_nodes"],
        "taxonomy_names": VL["taxonomy_names"],
        "database_fasta": {db: vr_fasta(db) for db in ("vfdb", "victors", "ecoli_vf")},
    },
    separators=(",", ":"),
)


rule virulence_lens_gutrel_homologs:
    """Which PHI-base virulence proteins have a gut-relative homolog; the rest are the diagnostic ones.

    The whole PHI-base virulence subset is queried, not just the plant proteins, so every host label gets the
    filter. The database is the one built for the plant-pathogen call (rule gut_relative_db), whose sequence ids
    carry an `<organism>|` prefix: both filters are read off this one table, the commensal one by keeping only the
    rows whose subject comes from a commensal proteome. `diagnostic_max_target_seqs` is high enough that a
    protein's homologs in all six proteomes survive the per-query cut-off, which the per-organism split needs.
    """
    input:
        query=rules.virulence_phibase_subset.output.faa,
        dmnd=rules.gut_relative_db.output.dmnd,
    output:
        hits=f"{VLW}/phibase_vs_gut_relatives.tsv",
    params:
        min_identity=VL["diagnostic_min_identity"],
        evalue=VL["diagnostic_evalue"],
        max_targets=VL["diagnostic_max_target_seqs"],
    log:
        f"{LOGS}/virulence/lens_gutrel_homologs.log",
    threads: VL["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p $(dirname {output.hits})
        diamond blastp -q {input.query} -d {input.dmnd} -o {output.hits} \
            --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore \
            --id {params.min_identity} --evalue {params.evalue} \
            --max-target-seqs {params.max_targets} --max-hsps 1 --threads {threads}
        echo "rows: $(wc -l < {output.hits})"
        echo "proteins with a gut-relative homolog: $(cut -f1 {output.hits} | sort -u | wc -l)"
        echo "per subject proteome:"
        cut -f2 {output.hits} | cut -d'|' -f1 | sort | uniq -c
        """


rule virulence_lens_tables:
    """Label, count and join. The controls are not binned (`binning.include_controls`), so they have no bin row."""
    input:
        done=[f"{VRW}/runs/{r}/.sample_done" for r in VL_RUNS],
        bins=[f"{VL_BINW}/runs/{r}/bins.tsv" for r in VL_RUNS if r in BIN_RUNS],
        meta=rules.virulence_phibase_subset.output.meta,
        faa=rules.virulence_phibase_subset.output.faa,
        taxonomy=[VL["taxonomy_nodes"], VL["taxonomy_names"]],
        gutrel=rules.virulence_lens_gutrel_homologs.output.hits,
        script=f"{workflow.basedir}/scripts/virulence_lens.py",
        species_script=f"{workflow.basedir}/scripts/virulence_source_species.py",
        domain_script=f"{workflow.basedir}/scripts/phibase_domain.py",
        species_lens=VL_SPECIES_LENS,
        db_fasta=[vr_fasta(db) for db in ("vfdb", "victors", "ecoli_vf")],
        readme=VL_README,
        sheet=SAMPLE_SHEET,
        labels=rules.contig_domain_table.output.labels,
        merge=f"{workflow.basedir}/scripts/bacteria_only_merge.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        samples=f"{VLW}/virulence_lens_by_sample.tsv",
        groups=f"{VLW}/virulence_lens_by_host_group.tsv",
        bins=f"{VLW}/virulence_lens_by_bin.tsv",
        databases=f"{VLW}/virulence_db_references.tsv",
        contigs=f"{VLW}/virulence_lens_contigs.tsv",
        changes=f"{VLW}/bacteria_only_changes.tsv",
        all_samples=f"{VL_LAYERS}/all/virulence_lens_by_sample.tsv",
        bo_samples=f"{VL_LAYERS}/bacteria_only/virulence_lens_by_sample.tsv",
        all_bins=f"{VL_LAYERS}/all/virulence_lens_by_bin.tsv",
        bo_bins=f"{VL_LAYERS}/bacteria_only/virulence_lens_by_bin.tsv",
        all_contigs=f"{VL_LAYERS}/all/virulence_lens_contigs.tsv",
        bo_contigs=f"{VL_LAYERS}/bacteria_only/virulence_lens_contigs.tsv",
        readme=f"{VLW}/README.md",
    params:
        runs_file=f"{VLW}/lens.runs",
        runs=" ".join(VL_RUNS),
        binning=VL_BINW,
        settings=VL_SETTINGS,
        layers=VL_LAYERS,
    log:
        f"{LOGS}/virulence/lens.log",
    benchmark:
        f"{BENCH}/virulence/lens.tsv"
    shell:
        "(set -e; mkdir -p {VLW} {params.layers}/all {params.layers}/bacteria_only; "
        "printf '%s\\n' {params.runs} > {params.runs_file}; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd_labels=none; else cd_labels={input.labels}; fi; "
        "  python -I {input.script} {VRW} {params.binning} {input.sheet} {input.meta} {params.runs_file} "
        "    {params.layers}/$layer {input.gutrel} '{params.settings}' {input.faa} $cd_labels; "
        "done; "
        "for spec in {VL_MERGE_SPECS}; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} {params.layers}/all/$name {params.layers}/bacteria_only/$name $keys "
        "    {VLW}/$name {params.layers}/changes.$name; "
        "done; "
        "head -1 {params.layers}/changes.virulence_lens_by_sample.tsv > {output.changes}; "
        "tail -q -n +2 {params.layers}/changes.*.tsv >> {output.changes}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule virulence_lens:
    input:
        rules.virulence_lens_tables.output,

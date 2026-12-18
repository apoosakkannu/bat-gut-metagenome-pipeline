"""Virulence gene families: the reference sequences of the four virulence databases clustered into families, and
each family called on a contig or a bin by the same shape of rule the acquired resistance genes use (one strong
database, or agreement between two weaker ones).

The family definition. The reference sequences of VFDB, Victors, the E. coli virulence set and the PHI-base
virulence subset restricted to bacterial source organisms are put into one protein space (the first three are
abricate nucleotide CDS FASTAs, translated in frame 1; PHI-base is already protein) and clustered into gene
families at `VFAM_CLUSTER_IDENTITY` / `VFAM_CLUSTER_COVERAGE`. A family is therefore a cluster of reference
sequences, not a gene name, and it carries the set of databases its members come from.

The calling rule, per contig and per bin, mirroring the two-database acquired-resistance rule:
  * VFDB alone is sufficient: a VFDB member of the family hit at >= `VFAM_VFDB_MIN_IDENTITY` percent identity over
    >= `VFAM_VFDB_MIN_COVERAGE` percent of the reference;
  * otherwise at least `VFAM_MIN_OTHER_DATABASES` of the other three (PHI-base bacterial, Victors, E. coli set)
    must find a member of the family, each at its own route's existing cut-off;
  * the plant lens is stricter than either: the family must have a PHI-base member AND the contig carrying it must
    be assigned to a plant-pathogen taxon by the Stage 3n plant taxa contig screen. A bin is plant-lens positive
    through its plant-lens positive contigs.

Existing results each step is wired to (nothing is recomputed here):
  * reference FASTAs, VFDB / Victors / E. coli set:   `virulence.sequence_databases` via vr_fasta() (rules/virulence.smk)
  * PHI-base virulence subset + protein metadata:     rule virulence_phibase_subset
      -> results/stage3f_virulence/phibase/phibase_virulence.faa, phibase_protein_meta.tsv
  * bacterial / eukaryote source-organism split:      workflow/scripts/phibase_domain.py on `virulence_lens.taxonomy_nodes`
                                                      and `virulence_lens.taxonomy_names` (same call as the lens)
  * contig hits of the three nucleotide databases:    rule virulence_blastn
      -> results/stage3f_virulence/runs/<run>/blastn_<db>/hits.tsv.gz
  * contig hits of PHI-base (gene calls route):       rule virulence_phibase_genes
      -> results/stage3f_virulence/runs/<run>/phibase_genes/hits.tsv.gz
  * per-run step completion:                          rule virulence_sample_done -> .sample_done
  * bins and their contigs:                           results/stage3m_binning/analysis/runs/<run>/bins.tsv
                                                      and .../refined_bins/ (the virulence_lens input set)
  * bacteria-only contig labels:                      rule contig_domain_table -> contig_domain_labels.tsv.gz
  * plant-pathogen contig assignment:                 rule plant_taxa_contigs_table
      -> results/plant_taxa_contigs/plant_taxa_contig_hits.tsv
  * sample sheet / host groups:                       SAMPLE_SHEET, as everywhere else

Outputs, all under results/manuscript/:
  * virulence_families.tsv                 one row per family: member databases, gene names, source species, the
                                           rule branch that called it, and its contig / bin / sample counts per
                                           host group, all-hits and plant-lens;
  * virulence_families_by_host_group.tsv   one row per host group and one for all animals: samples, families,
                                           families by branch and by lens, contigs, bins and the plant-lens counts;
  * virulence_families_bin_flags.tsv       one row per bacterial analysis bin: its families and its human /
                                           animal / plant lens flags with the family lists behind them.
Target: `virulence_families`.
"""

VFAMW = f"{RESULTS}/virulence_families"
VFAM_RUNS = VL_RUNS  # the same run set the host lens reads
VFAM_SCRIPT = f"{workflow.basedir}/scripts/virulence_families.py"

# Thresholds live here, not in config/config.yaml; moving them into a `virulence_families:` block (plus
# config/config.schema.yaml) is a follow-up step.
VFAM_CLUSTER_IDENTITY = 80       # diamond cluster --approx-id, percent
VFAM_CLUSTER_COVERAGE = 80       # diamond cluster --member-cover, percent
VFAM_VFDB_MIN_IDENTITY = 80      # VFDB-alone branch: percent identity
VFAM_VFDB_MIN_COVERAGE = 80      # VFDB-alone branch: percent of the reference covered
VFAM_MIN_OTHER_DATABASES = 2     # agreement branch: how many of phibase / victors / ecoli_vf

VFAM_SETTINGS = json.dumps(
    {
        "cluster_identity": VFAM_CLUSTER_IDENTITY,
        "cluster_coverage": VFAM_CLUSTER_COVERAGE,
        "vfdb_min_identity": VFAM_VFDB_MIN_IDENTITY,
        "vfdb_min_coverage": VFAM_VFDB_MIN_COVERAGE,
        "min_other_databases": VFAM_MIN_OTHER_DATABASES,
        "other_databases": ["phibase", "victors", "ecoli_vf"],
        "taxonomy_nodes": VL["taxonomy_nodes"],
        "taxonomy_names": VL["taxonomy_names"],
        "species_lens": VL_SPECIES_LENS,
        "database_fasta": {db: vr_fasta(db) for db in ("vfdb", "victors", "ecoli_vf")},
    },
    separators=(",", ":"),
)


rule virulence_families_proteins:
    """One protein FASTA of all four databases' references, ids prefixed `<db>|`.

    VFDB / Victors / E. coli set are the abricate nucleotide CDS FASTAs, translated in frame 1; PHI-base is the
    virulence subset restricted to bacterial source organisms (phibase_domain.py on the taxonomy dump). The
    members table keeps, per reference sequence, its database, its gene name and its source species, so the
    family table can report gene names without going back to the FASTAs.
    """
    input:
        db_fasta=[vr_fasta(db) for db in ("vfdb", "victors", "ecoli_vf")],
        phibase=rules.virulence_phibase_subset.output.faa,
        meta=rules.virulence_phibase_subset.output.meta,
        taxonomy=[VL["taxonomy_nodes"], VL["taxonomy_names"]],
        domain_script=f"{workflow.basedir}/scripts/phibase_domain.py",
        script=VFAM_SCRIPT,
    output:
        faa=f"{VFAMW}/references.faa",
        members=f"{VFAMW}/reference_members.tsv",
    params:
        settings=VFAM_SETTINGS,
    log:
        f"{LOGS}/virulence_families/proteins.log",
    conda:
        "../../envs/seqkit.yaml"
    shell:
        "python -I {input.script} proteins {input.phibase} {input.meta} '{params.settings}' "
        "{output.faa} {output.members} > {log} 2>&1"


rule virulence_families_cluster:
    """Cluster the references into gene families (diamond cluster, 2.1.10 in envs/diamond.yaml).

    Output is diamond's two-column representative/member table; the family id is the representative's sequence id.
    """
    input:
        faa=rules.virulence_families_proteins.output.faa,
    output:
        clusters=f"{VFAMW}/clusters.tsv",
    params:
        identity=VFAM_CLUSTER_IDENTITY,
        coverage=VFAM_CLUSTER_COVERAGE,
    log:
        f"{LOGS}/virulence_families/cluster.log",
    benchmark:
        f"{BENCH}/virulence_families/cluster.tsv"
    threads: VR["threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "diamond cluster -d {input.faa} -o {output.clusters} --approx-id {params.identity} "
        "--member-cover {params.coverage} --threads {threads} --tmpdir $(dirname {output.clusters}) > {log} 2>&1"


rule virulence_families_table:
    """Call each family per contig and per bin and write results/manuscript/virulence_families.tsv.

    Reads the existing Stage 3f hit tables only (blastn_<db>/hits.tsv.gz and phibase_genes/hits.tsv.gz); the
    `.sample_done` sentinels are the inputs so `--allowed-rules virulence_families_table` does not try to redo
    Stage 3f. Contigs are restricted to the bacterial ones by contig_domain_labels.tsv.gz, as Table 6 v4 is, and
    the plant lens additionally needs the contig in plant_taxa_contig_hits.tsv. Calls are lifted to the 509
    bacterial analysis bins (bin_function_table.tsv gtdb_domain == Bacteria), the bin set the acquired-gene
    tables use.

    Beside the per-family table it writes the per-host-group summary and the per-bin human / animal / plant lens
    flags.
    """
    input:
        done=[f"{VRW}/runs/{r}/.sample_done" for r in VFAM_RUNS],
        clusters=rules.virulence_families_cluster.output.clusters,
        members=rules.virulence_families_proteins.output.members,
        bins=[f"{VL_BINW}/runs/{r}/bins.tsv" for r in VFAM_RUNS if r in BIN_RUNS],
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        plant=f"{RESULTS}/plant_taxa_contigs/plant_taxa_contig_hits.tsv",
        phimeta=rules.virulence_phibase_subset.output.meta,
        species_lens=VL_SPECIES_LENS,
        sheet=SAMPLE_SHEET,
        script=VFAM_SCRIPT,
    output:
        table=f"{T1F1_DIR}/virulence_families.tsv",
        host_group=f"{T1F1_DIR}/virulence_families_by_host_group.tsv",
        bin_flags=f"{T1F1_DIR}/virulence_families_bin_flags.tsv",
    params:
        settings=VFAM_SETTINGS,
        runs_file=f"{VFAMW}/families.runs",
        runs=" ".join(VFAM_RUNS),
        binning=VL_BINW,
    log:
        f"{LOGS}/virulence_families/table.log",
    benchmark:
        f"{BENCH}/virulence_families/table.tsv"
    shell:
        "(set -e; mkdir -p {VFAMW} {T1F1_DIR}; printf '%s\\n' {params.runs} > {params.runs_file}; "
        "python -I {input.script} table {VRW} {params.binning} {input.sheet} {params.runs_file} "
        "{input.clusters} {input.members} {input.labels} {input.plant} {input.bin_function} {input.phimeta} "
        "'{params.settings}' {output.table} {output.host_group} {output.bin_flags}) "
        "> {log} 2>&1"


rule virulence_families:
    input:
        rules.virulence_families_table.output,

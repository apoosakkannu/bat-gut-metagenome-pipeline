"""Escherichia genome sizes, target `escherichia_genome_sizes`.

Genome size, gene count and GC content for the six Escherichia bins of the Stage 3m analysis set and for
every genome of the `escherichia_pathotype` reference panel, so the size of a bin can be read against the
pathotype group it sits nearest.

Nothing is re-assembled, re-binned or re-called. The genome list, the pyrodigal gene calls and the panel
metadata of `escherichia_pathotype` are read as they stand, and the only new measurement is base
composition, straight off the same FASTA the gene calls were made on; the rule fails rather than writes a
row if those two disagree about an assembly's length.

Three tables:

  * `genome_sizes.tsv` — one row per genome: contigs, bases, size in Mb, contig N50 and longest contig,
    gene count, genes per Mb, GC per cent over the unambiguous bases, ambiguous bases, coding density.
  * `genome_size_ranges.tsv` — min, median and max of each measurement per group, at two grains in one
    table: the `pathotype` of the panel row and the `panel_group` it was pinned into. The bins are their
    own group at both grains and are never pooled into a reference group.
  * `escherichia_pathotype_sizes.tsv` — the pathotype comparison table with the measurements inserted
    after its identity columns, so the sizes travel with the calls they explain. The pathotype rule's own
    outputs are not touched.

A size here is the size of the assembly, not of the organism's genome: a draft bin is a lower bound, and
`tree_gap_fraction` in the pathotype run's `supermatrix_taxa.tsv` is the companion number for how
incomplete it is.

Settings `escherichia_genome_sizes:` in config/config.yaml. README: docs/escherichia_genome_sizes/README.md.
Run: snakemake escherichia_genome_sizes --nolock --allowed-rules $(grep -o \
  '^rule escherichia_genome_sizes[a-z_]*' workflow/rules/escherichia_genome_sizes.smk | cut -d' ' -f2 \
  | tr '\n' ' ')
"""

EGS = config["escherichia_genome_sizes"]
EGSW = f"{RESULTS}/escherichia_genome_sizes"
EGS_SCRIPT = f"{workflow.basedir}/scripts/escherichia_genome_sizes.py"
EGS_README = f"{workflow.basedir}/../docs/escherichia_genome_sizes/README.md"
EGS_SETTINGS = json.dumps({k: v for k, v in EGS.items() if not isinstance(v, dict)},
                          separators=(",", ":"))
EGS_NICE = f"nice -n {EGS['nice']}"


rule escherichia_genome_sizes_table:
    """Size, gene count and base composition of every genome of the comparison."""
    input:
        genomes=rules.escherichia_pathotype_genomes.output.table,
        proteins=rules.escherichia_pathotype_proteins.output.table,
        meta=rules.escherichia_pathotype_refs.output.meta,
        script=EGS_SCRIPT,
    output:
        table=f"{EGSW}/genome_sizes.tsv",
    log:
        f"{LOGS}/escherichia_genome_sizes/sizes.log",
    shell:
        "{EGS_NICE} python -I {input.script} sizes {input.genomes} {input.proteins} {input.meta} "
        "{output.table} > {log} 2>&1"


rule escherichia_genome_sizes_ranges:
    """The range of each measurement per pathotype group and per panel group."""
    input:
        sizes=rules.escherichia_genome_sizes_table.output.table,
        script=EGS_SCRIPT,
    output:
        table=f"{EGSW}/genome_size_ranges.tsv",
    log:
        f"{LOGS}/escherichia_genome_sizes/ranges.log",
    shell:
        "{EGS_NICE} python -I {input.script} ranges {input.sizes} '{EGS_SETTINGS}' {output.table} "
        "> {log} 2>&1"


rule escherichia_genome_sizes_join:
    """The pathotype comparison table with the three measurements carried into it."""
    input:
        sizes=rules.escherichia_genome_sizes_table.output.table,
        pathotype=f"{RESULTS}/escherichia_pathotype/escherichia_pathotype.tsv",
        script=EGS_SCRIPT,
    output:
        table=f"{EGSW}/escherichia_pathotype_sizes.tsv",
    log:
        f"{LOGS}/escherichia_genome_sizes/join.log",
    shell:
        "{EGS_NICE} python -I {input.script} join {input.sizes} {input.pathotype} {output.table} "
        "> {log} 2>&1"


rule escherichia_genome_sizes:
    """Target: the three tables."""
    input:
        rules.escherichia_genome_sizes_table.output.table,
        rules.escherichia_genome_sizes_ranges.output.table,
        rules.escherichia_genome_sizes_join.output.table,
        EGS_README,

"""Profile of the known and emerging pathogen groups of config/pathogen_taxa.tsv, target `pathogen_profile`.

One row per listed genus or species, with two independent sides that are never mixed:

  bins   the bacterial analysis bins (the 509 bins of results/bin_function_table/bin_function_table.tsv, with
         GTDB-Tk and CheckM2 from results/funcgen/funcgen_bins.tsv): how many there are, how many animals carry
         one, their CheckM2 completeness and the best GTDB-Tk ANI with the reference it was measured against;
  reads  Kraken2 + Bracken on the host-free reads (results/stage3d_reads_profile, main confidence): the animals in
         which the group reaches `min_read_share` of the classified bacterial reads at its rank, with the median
         and maximum share over those animals, and the largest share the same group reaches in a blank.

Nothing is re-run: the rule reads the existing bin tables, the existing per-run Bracken tables and the Kraken2
database taxonomy (`ktaxonomy`) that names the target taxids. Definitions, the GTDB suffix handling and the
aliases are in pathogen_profile.py and config/pathogen_taxa.tsv.

Outputs in results/pathogen_profile: pathogen_profile.tsv (one row per group), pathogen_profile_bins.tsv (one row
per matched bin), pathogen_profile_reads.tsv (one row per group and animal with reads) and the README.
Run: snakemake pathogen_profile --allowed-rules pathogen_profile,pathogen_profile_tables --nolock
"""

PGP = config["pathogen_profile"]
PGPW = f"{RESULTS}/pathogen_profile"
PGP_README = f"{workflow.basedir}/../docs/pathogen_profile/README.md"
PGP_RUNS = sorted({r["run_accession"] for r in SAMPLES if r["batch"] in PGP["batches"]}
                  | {r["run_accession"] for r in SAMPLES if r["group"] == "control"})
PGP_SETTINGS = json.dumps(
    {
        "run_dir": PGP["run_dir"].rstrip("/"),
        "min_read_share": PGP["min_read_share"],
        "confidence": PGP["confidence"],
        "expected_bacterial_bins": PGP["expected_bacterial_bins"],
    },
    separators=(",", ":"),
)


rule pathogen_profile_tables:
    """The three pathogen tables (pathogen_profile.py)."""
    input:
        # Paths, not rules.<rule>.output, so the rule builds from the existing tables and read profiles.
        taxa=PGP["taxa"],
        ktaxonomy=PGP["ktaxonomy"],
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        bin_function=PGP["bin_function_table"],
        funcgen=PGP["funcgen_bins"],
        reports=expand(f"{PGP['run_dir'].rstrip('/')}/{{run}}/kraken2_{PGP['confidence']}.report", run=PGP_RUNS),
        bracken=expand(f"{PGP['run_dir'].rstrip('/')}/{{run}}/bracken_{PGP['confidence']}_{{level}}.tsv",
                       run=PGP_RUNS, level=["G", "S"]),
        script=f"{workflow.basedir}/scripts/pathogen_profile.py",
        readme=PGP_README,
    output:
        profile=f"{PGPW}/pathogen_profile.tsv",
        bins=f"{PGPW}/pathogen_profile_bins.tsv",
        reads=f"{PGPW}/pathogen_profile_reads.tsv",
        readme=f"{PGPW}/README.md",
    params:
        settings=PGP_SETTINGS,
    log:
        f"{LOGS}/pathogen_profile/tables.log",
    benchmark:
        f"{BENCH}/pathogen_profile/tables.tsv"
    shell:
        "(set -e; python -I {input.script} '{params.settings}' {input.taxa} {input.ktaxonomy} {input.s1} "
        "{input.bin_function} {input.funcgen} {output.profile} {output.bins} {output.reads}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule pathogen_profile:
    """Target: the pathogen profile tables."""
    input:
        rules.pathogen_profile_tables.output,

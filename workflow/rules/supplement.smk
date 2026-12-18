"""Supplementary Tables, target `supplement`. S1 (samples) and S2 (raw-read QC): one row per run, joined from existing
tables only (sample sheet, BioSample metadata, sample QC, Stage 3d Kraken2 summaries, docs/raw_data_summary.tsv,
docs/assembly_bins_per_sample.tsv). S3a-c (Stage 3d read profiles, contig domains by length class, bin GTDB lineage
and ANI) and the deposit contig label file with contig length: rule supplement_s3. Nothing is rerun. Each table has a
column dictionary beside it. Settings `supplement:` in config/config.yaml.
"""

SUP = config["supplement"]
SUPW = f"{workflow.basedir}/../supplement"
# S1/S2 settings; the S3 block is passed on its own (its path templates hold {run} and {level}).
SUP_SETTINGS = json.dumps({k: v for k, v in SUP.items() if k != "s3"}, separators=(",", ":"))


rule supplement_tables:
    """S1_samples.tsv and S2_raw_qc.tsv with their column dictionaries (supplement_tables.py)."""
    input:
        # Paths, not rules.<rule>.output: the rule only joins the tables as they are.
        raw=SUP["raw_data_summary"],
        assembly=SUP["assembly_bins"],
        samples=SUP["samples"],
        biosample=SUP["biosample"],
        sample_qc=SUP["sample_qc"],
        kraken2=SUP["kraken2_summaries"],
        script=f"{workflow.basedir}/scripts/supplement_tables.py",
    output:
        s1=f"{SUPW}/S1_samples.tsv",
        s1_columns=f"{SUPW}/S1_samples.columns.tsv",
        s2=f"{SUPW}/S2_raw_qc.tsv",
        s2_columns=f"{SUPW}/S2_raw_qc.columns.tsv",
    params:
        settings=SUP_SETTINGS,
    log:
        f"{LOGS}/supplement/tables.log",
    shell:
        "python -I {input.script} '{params.settings}' {output.s1} {output.s1_columns} {output.s2} "
        "{output.s2_columns} > {log} 2>&1"


SUP3 = SUP["s3"]
DEPW = f"{workflow.basedir}/../deposit"
SUP3_SETTINGS = json.dumps({"expected_runs": SUP["expected_runs"], "s3": SUP3}, separators=(",", ":"))


def sup3_profile_files(wc):
    """Every existing per-run Stage 3d Kraken2/Bracken file of every source (the script checks duplicates agree)."""
    out = []
    for run in CD_RUNS:
        for src in SUP3["profile_sources"]:
            files = [src["kraken2"].format(run=run)] + [src["bracken"].format(run=run, level=L) for L in ("G", "S")]
            out += [f for f in files if os.path.exists(f)]
    return out


rule supplement_s3:
    """S3a read profiles, S3b contig domains by length class, S3c bin GTDB lineage and ANI, and the deposit contig
    label file with contig length (supplement_s3.py). Every run of the sample sheet, controls included."""
    input:
        sheet=SAMPLE_SHEET,
        profiles=sup3_profile_files,
        check_tables=SUP3["profile_check_tables"],
        kraken=[f"{ASM}/{r}/kraken2/contigs.tsv.gz" for r in CD_RUNS],
        report=[f"{ASM}/{r}/kraken2/report.txt" for r in CD_RUNS],
        summary=SUP3["contig_domain_summary"],
        labels=SUP3["contig_domain_labels"],
        bins=SUP3["bins"],
        analysis_bins=SUP3["analysis_bins"],
        gtdbtk=SUP3["gtdbtk"],
        domain_check=SUP3["bin_domain_check"],
        script=f"{workflow.basedir}/scripts/supplement_s3.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        s3a=f"{SUPW}/S3a_read_profiles.tsv",
        s3a_columns=f"{SUPW}/S3a_read_profiles.columns.tsv",
        s3b=f"{SUPW}/S3b_contig_domain.tsv",
        s3b_columns=f"{SUPW}/S3b_contig_domain.columns.tsv",
        s3c=f"{SUPW}/S3c_bin_gtdb.tsv",
        s3c_columns=f"{SUPW}/S3c_bin_gtdb.columns.tsv",
        deposit=f"{DEPW}/contig_domain_labels_with_length.tsv.gz",
        deposit_columns=f"{DEPW}/contig_domain_labels_with_length.columns.tsv",
    params:
        # A function: the profile path templates hold {run} and {level}, which are not rule wildcards.
        settings=lambda wc: SUP3_SETTINGS,
        runs_file=f"{RESULTS}/supplement/s3.runs",
        runs=" ".join(CD_RUNS),
    log:
        f"{LOGS}/supplement/s3.log",
    shell:
        "(set -e; mkdir -p $(dirname {params.runs_file}); printf '%s\\n' {params.runs} > {params.runs_file}; "
        "python -I {input.script} '{params.settings}' {input.sheet} {ASM} {params.runs_file} {output.s3a} "
        "{output.s3a_columns} {output.s3b} {output.s3b_columns} {output.s3c} {output.s3c_columns} {output.deposit} "
        "{output.deposit_columns}) > {log} 2>&1"


rule supplement:
    input:
        rules.supplement_tables.output,
        rules.supplement_s3.output,

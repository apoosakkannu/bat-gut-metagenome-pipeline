"""S1 with the per-depth load column, S16 and S3f, target `supplement_s1_s3f_s16`.

- S1_samples_cleaned_v2 keeps every published column and appends
  `cell_equivalents_per_million_host_free_pairs`, so the load can be read independently of sequencing depth.
- S16 holds the Spearman correlations of the host share with the raw read pairs and with the DNA yield, per host
  group and over all 60 animals, with p values. No DNA yield is recorded anywhere in this repository, so those
  rows carry the status `not_recorded` rather than being dropped.
- S3f is the cleaned-against-unfiltered summary as a supplement table, with a readable Markdown rendering beside
  it. Tables rebuilt after docs/cleaned_all_levels/cleaned_vs_unfiltered.tsv are appended through `extra_rows`.

Settings: `supplement_s1_s3f_s16:` in config/pipeline_1126.yaml. Joins existing tables; nothing is recomputed.
"""

S1F = P1126["supplement_s1_s3f_s16"]
S1F_OUT = f"{RESULTS}/supplement_s1_s3f_s16"


rule supplement_s1_s3f_s16:
    """S1_*_v2, S16 and S3f (supplement_s1_s3f_s16.py)."""
    input:
        s1=list(S1F["s1_tables"].values()),
        columns=list(S1F["s1_columns"].values()),
        comparison=S1F["cleaned_vs_unfiltered"],
        script=f"{workflow.basedir}/scripts/supplement_s1_s3f_s16.py",
    output:
        s1=[f"{P1126_SUP}/{n}" for n in S1F["s1_tables"]],
        s1_columns=[f"{P1126_SUP}/{n}" for n in S1F["s1_columns_out"].values()],
        s16=f"{P1126_SUP}/{S1F['s16_name']}",
        s3f=f"{P1126_SUP}/{S1F['s3f_name']}",
        s3f_md=f"{P1126_SUP}/{S1F['s3f_name'][:-4]}.md",
        totals=f"{S1F_OUT}/s3f_totals.tsv",
    params:
        settings=lambda w: p1126_settings("supplement_s1_s3f_s16"),
        settings_json=f"{LOGS}/pipeline_1126/supplement_s1_s3f_s16.settings.json",
    log:
        f"{LOGS}/pipeline_1126/supplement_s1_s3f_s16.log",
    benchmark:
        f"{BENCH}/pipeline_1126/supplement_s1_s3f_s16.tsv"
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} " + P1126_SUP + " " + S1F_OUT + " > {log} 2>&1")

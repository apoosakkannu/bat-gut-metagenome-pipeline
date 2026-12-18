"""The candidate and kept contig x family pairs of the virulence family call, target `virulence_family_pair_counts`.

Two numbers the manuscript text quotes - 22,994 candidate contig x family pairs and the 1,785 the calling
rule keeps - are counted by `virulence_families_table` and printed to its log, which is git-ignored. No
committed file holds them. This rule replays that same call, unchanged, into a scratch directory and writes
the counts out; `results/manuscript/virulence_families.tsv` is not touched and the replayed tables are
discarded.

It must be included after `rules/virulence_families.smk`, whose inputs and settings it reuses. It re-reads
the whole Stage 3f hit set (about 8 GB), so it is not part of any aggregate target.
"""

TNF_OUT = f"{RESULTS}/text_number_followups"
TNF_DOCS = f"{workflow.basedir}/../docs/text_number_followups"
TNF_NICE = "nice -n 19 ionice -c 3"


rule virulence_family_pair_counts:
    """The candidate and kept contig x family pairs of the virulence family call, as a table.

    `virulence_families_table` counts them and prints them to its log; it writes no table, so the 22,994
    candidates and the 1,785 calls the text quotes are in no committed file. This rule replays that call
    unchanged into a scratch directory, writes the counts out and discards the replayed tables, so
    `results/manuscript/virulence_families.tsv` is not touched.

    It re-reads the whole Stage 3f hit set (about 8 GB), so it is not part of the `text_number_followups`
    target; run it on its own when the counts have to be rebuilt:

      snakemake virulence_family_pair_counts --nolock --use-conda --cores 1
    """
    input:
        done=[f"{VRW}/runs/{r}/.sample_done" for r in VFAM_RUNS],
        clusters=rules.virulence_families_cluster.output.clusters,
        members=rules.virulence_families_proteins.output.members,
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        plant=f"{RESULTS}/plant_taxa_contigs/plant_taxa_contig_hits.tsv",
        phimeta=rules.virulence_phibase_subset.output.meta,
        sheet=SAMPLE_SHEET,
        families=VFAM_SCRIPT,
        script=f"{workflow.basedir}/scripts/virulence_family_pair_counts.py",
    output:
        counts=f"{TNF_OUT}/virulence_family_pair_counts.tsv",
        docs=f"{TNF_DOCS}/virulence_family_pair_counts.tsv",
    params:
        settings=VFAM_SETTINGS,
        runs_file=f"{VFAMW}/families.runs",
        runs=" ".join(VFAM_RUNS),
        binning=VL_BINW,
        scratch=f"{TNF_OUT}/virulence_replay",
        docs=TNF_DOCS,
        nice=TNF_NICE,
    log:
        f"{LOGS}/text_number_followups/virulence_family_pair_counts.log",
    benchmark:
        f"{BENCH}/text_number_followups/virulence_family_pair_counts.tsv"
    threads: 1
    shell:
        "(set -e; mkdir -p {VFAMW} {params.docs}; printf '%s\n' {params.runs} > {params.runs_file}; "
        "{params.nice} python -I {input.script} {params.scratch} {output.counts} python {input.families} "
        "{VRW} {params.binning} {input.sheet} {params.runs_file} {input.clusters} {input.members} "
        "{input.labels} {input.plant} {input.bin_function} {input.phimeta} '{params.settings}'; "
        "cp {output.counts} {params.docs}/) > {log} 2>&1"

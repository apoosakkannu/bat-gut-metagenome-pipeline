"""MEGARes curation draft: one row per MEGARes group hit in Stage 3b (reads, strict_v1) or Stage 3c (contigs, main)
across every host set and the blanks, with class and mechanism, flags (mobile element, regulator, requires-SNP,
biocide/metal only, single database), supporting databases, hits and samples per host group and a proposed category
(acquired, intrinsic, species_intrinsic, not_resistance, biocide_metal) with its reason and source.

The draft is reviewed into config/megares_curation.tsv (rule `megares_curation`), which the rule `resistome_curated` reads. The second output lists the acquired-gene calls
per host group that would change if the proposal were applied. README: docs/megares_curation/README.md.
Mallard and blackbird read the committed ad-hoc Stage 3b/3c tables (results/stage3b_reads, results/stage3c_assembly,
results/stage3b_reads_blackbird, results/stage3c_assembly_blackbird) until the clean full run.
Targets: `megares_curation_draft`, `megares_curation`, `resistome_curated`.
"""

MC_SETS = {"mallard": "", "blackbird": "_blackbird", "nathusius_bat": "_nathusius_bat", "wood_pigeon": "_wood_pigeon"}
MC_DB = DATABASES["databases_dir"].rstrip("/")


rule megares_curation_draft:
    """Draft MEGARes curation table and the acquired-layer changes it implies (megares_curation_draft.py)."""
    input:
        reads=[f"{RESULTS}/stage3b_reads{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        contigs=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        megares4=f"{MC_DB}/megares/megares_v4.00/megares_extended_annotations_v4.00.csv",
        megares3=f"{MC_DB}/megares/megares_v3.00/megares_annotations_v3.00.csv",
        resfinder=f"{MC_DB}/resfinder/repo/phenotypes.txt",
        script=f"{workflow.basedir}/scripts/megares_curation_draft.py",
    output:
        table="config/megares_curation_draft.tsv",
        changes="docs/megares_curation/acquired_changes.tsv",
    log:
        f"{LOGS}/megares_curation/draft.log",
    shell:
        "python -I {input.script} {RESULTS} $(dirname {input.megares4}) $(dirname {input.megares3}) "
        "$(dirname {input.resfinder}) {output.table} {output.changes} > {log} 2>&1"


rule megares_curation:
    """Applied MEGARes curation (Anbu review 2026-11-20): the draft with the review decisions, final category, headline
    flag and accession override rows (megares_curation_apply.py)."""
    input:
        draft="config/megares_curation_draft.tsv",
        script=f"{workflow.basedir}/scripts/megares_curation_apply.py",
    output:
        "config/megares_curation.tsv",
    log:
        f"{LOGS}/megares_curation/apply.log",
    shell:
        "python -I {input.script} {input.draft} {output} > {log} 2>&1"


rule resistome_curated:
    """Acquired-gene layer per hit, sample, host group and class (adequate samples), old (ResFinder) and curated
    (config/megares_curation.tsv) side by side, each count also over bacterial contigs only
    (results/contig_domain); rebuilds whenever the curation table changes (resistome_curated.py)."""
    input:
        curation="config/megares_curation.tsv",
        reads=[f"{RESULTS}/stage3b_reads{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        contigs=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        samples=[f"{RESULTS}/stage3b_reads{s}/samples.tsv" for s in MC_SETS.values()],
        labels=rules.contig_domain_table.output.labels,
        script=f"{workflow.basedir}/scripts/resistome_curated.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
    output:
        **{n.replace(".", "_"): f"{RESULTS}/resistome_curated/{n}" for n in
           ["hits.tsv", "samples.tsv", "hosts.tsv", "class_adequate.tsv", "class_adequate_350.tsv", "gene_changes.tsv",
            "single_database.tsv", "bacteria_only_changes.tsv"]},
    log:
        f"{LOGS}/megares_curation/resistome_curated.log",
    shell:
        "python -I {input.script} {RESULTS} {input.curation} {input.labels} {RESULTS}/resistome_curated > {log} 2>&1"

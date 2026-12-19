"""Patch 2: virulence host lens and virulence gene families at contig and bin level on a CSC set, from the five
virulence databases the screens job keeps (VFDB, Victors, E. coli set, PHI-base; CGE VirulenceFinder beside them).
docs/csc/post/p2_virulence.md.

  virulence_lens          -> post_species_lens_draft / post_species_lens (the species-to-lens table: first manuscript
                             + CSC review of the species the set adds; stop until reviewed), post_virulence_lens_tables
  virulence_families      -> post_virulence_families_proteins / _cluster / _table (+ post_virulence_families_na: the
                             plant-lens columns are NA until patch 4 adds plant_taxa_contigs)
  VirulenceFinder         -> post_virulencefinder_lens, post_virulencefinder_families (scripts/csc/post/virulencefinder_post.py)
With this file present, patch 1's bin_omes / bin_function_table read the real lens (POST_LENS_READY) and
level_comparison reads the set's species-to-lens table, so `post_virulence` also rebuilds them with the lens columns.
Targets: post_virulence_draft (up to the species review list), post_virulence.
"""
POST_LENS_READY = True
VLW_POST = f"{O}/stage3f_virulence_lens"
VFAMW_POST = f"{O}/virulence_families"
SPECIES_REVIEW = "config/csc/post/virulence_species_lens_review.tsv"
VF_DB = f"{DB}/virulencefinder_db"
VR_DB_FASTA = {d: f"{DB}/{config['virulence']['sequence_databases'][d]}" for d in ("vfdb", "victors", "ecoli_vf")}
# Patch 35 (Anbu, 17 December): the PHI-base hit rule. `current` is the rule the paper's lens tables have always used
# (identity >= 80 % over >= 60 aa) and adds nothing to the settings, so their text stays byte for byte what it was;
# `new` is identity >= 80 % and DIAMOND length >= 70 % of the reference length (gaps included, no aa floor), applied
# by scripts/csc/post/virulence_lens_35.py. THE SWITCH: config key `phibase_lens_rule` (default current; `--config
# phibase_lens_rule=new`, or a top-level line in a config file) makes `new` the rule of the paper's lens tables;
# p35_phibase_rule.smk always builds the other rule beside them (docs/csc/post/p35_phibase_rule.md).
PHI_HIT_RULES = {"current": {"min_identity": 80, "min_aln": 60, "min_reference_fraction": 0,
                             "reference_fraction_of": "alignment"},
                 "new": {"min_identity": 80, "min_aln": 0, "min_reference_fraction": 0.7,
                         "reference_fraction_of": "alignment"}}
PHI_LENS_RULE = config.get("phibase_lens_rule", "current")
if PHI_LENS_RULE not in PHI_HIT_RULES:
    raise WorkflowError(f"phibase_lens_rule must be one of {sorted(PHI_HIT_RULES)}, not {PHI_LENS_RULE!r}")
PHI_OTHER_RULE = "new" if PHI_LENS_RULE == "current" else "current"
PHI_LENS_SCRIPT = {"current": f"{FMS}/virulence_lens.py", "new": f"{POST}/virulence_lens_35.py"}
VL_SETTINGS_POST = lambda rule=None: json.dumps(  # noqa: E731  (virulence_lens.smk VL_SETTINGS, CSC paths)
    {**({} if (rule or PHI_LENS_RULE) == "current" else {"phibase_hit_rule": PHI_HIT_RULES[rule or PHI_LENS_RULE]}),
     "commensal_gut_relatives": VL["commensal_gut_relatives"], "lens_filter": VL["lens_filter"],
     "bin_flag": VL["bin_flag"], "min_reference_length": VL["min_reference_length"],
     "species_lens": f"{VLW_POST}/virulence_species_lens.tsv", "taxonomy_nodes": f"{TAX_DIR}/nodes.dmp",
     "taxonomy_names": f"{TAX_DIR}/names.dmp", "database_fasta": VR_DB_FASTA}, separators=(",", ":"))
VFAM_SETTINGS_POST = lambda: json.dumps(  # noqa: E731  (virulence_families.smk VFAM_SETTINGS, constants read from it)
    {"cluster_identity": first_ms_constant("virulence_families.smk", "VFAM_CLUSTER_IDENTITY"),
     "cluster_coverage": first_ms_constant("virulence_families.smk", "VFAM_CLUSTER_COVERAGE"),
     "vfdb_min_identity": first_ms_constant("virulence_families.smk", "VFAM_VFDB_MIN_IDENTITY"),
     "vfdb_min_coverage": first_ms_constant("virulence_families.smk", "VFAM_VFDB_MIN_COVERAGE"),
     "min_other_databases": first_ms_constant("virulence_families.smk", "VFAM_MIN_OTHER_DATABASES"),
     "other_databases": ["phibase", "victors", "ecoli_vf"], "taxonomy_nodes": f"{TAX_DIR}/nodes.dmp",
     "taxonomy_names": f"{TAX_DIR}/names.dmp", "species_lens": f"{VLW_POST}/virulence_species_lens.tsv",
     "database_fasta": VR_DB_FASTA}, separators=(",", ":"))
LENS_MERGE = ("virulence_lens_by_sample.tsv:run_accession virulence_lens_by_host_group.tsv:host_group "
              "virulence_lens_by_bin.tsv:run_accession,bin virulence_lens_contigs.tsv:run_accession,contig "
              "virulence_db_references.tsv:database")


def plant_contigs_table():
    """plant_taxa_contig_hits.tsv of patch 4 when its rule file is there, else an empty table (plant lens NA)."""
    if globals().get("POST_PLANT_TAXA_READY"):
        return f"{O}/plant_taxa_contigs/plant_taxa_contig_hits.tsv"
    return f"{VFAMW_POST}/no_plant_taxa_contigs.tsv"


localrules: post_virulence_draft, post_virulence


rule post_species_lens_draft:
    """Source species of the set's virulence hits that the first manuscript's species-to-lens table does not list."""
    input:
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        table=SPECIES_LENS_FIRST,
        context=f"{O}/context.json",
        script=f"{POST}/species_lens_review.py",
    output:
        review=f"{VLW_POST}/species_for_review.tsv",
        template=f"{VLW_POST}/review_template.tsv",
    params:
        runs=" ".join(SAMPLES),
    log:
        f"{PLOGS}/species_lens_draft.log",
    shell:
        "(set -e; mkdir -p {VLW_POST}; printf '%s\\n' {params.runs} > {VLW_POST}/lens.runs; "
        "python -I {input.script} draft {S3F} {VLW_POST}/lens.runs {input.table} {VLW_POST}) > {log} 2>&1"


rule post_virulence_draft:
    """Stop here for the review: <set>/stage3f_virulence_lens/species_for_review.tsv and review_template.tsv."""
    input:
        rules.post_species_lens_draft.output,


rule post_species_lens:
    """The set's species-to-lens table (first manuscript + config/csc/post/virulence_species_lens_review.tsv); stops,
    listing the species, while one of the set's species has no lens."""
    input:
        review_list=rules.post_species_lens_draft.output.review,
        table=SPECIES_LENS_FIRST,
        review=lambda wc: [SPECIES_REVIEW] if os.path.exists(SPECIES_REVIEW) else [],
        script=f"{POST}/species_lens_review.py",
    output:
        f"{VLW_POST}/virulence_species_lens.tsv",
    log:
        f"{PLOGS}/species_lens.log",
    shell:
        "python -I {input.script} apply {input.table} {VLW_POST} {SPECIES_REVIEW} {output} 2>&1 | tee {log}; "
        "exit ${{PIPESTATUS[0]}}"


rule post_virulence_lens_tables:
    """The PHI-base host lens with the VFDB / Victors / E. coli set columns, both passes of the bacteria-only filter
    (virulence_lens.py + bacteria_only_merge.py)."""
    input:
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        sheet=f"{O}/sheet.tsv",
        meta=PHI_META,
        faa=PHI_FAA,
        gutrel=rules.post_lens_refs.output.hits,
        species_lens=rules.post_species_lens.output[0],
        db_fasta=list(VR_DB_FASTA.values()),
        labels=rules.post_contig_domain.output.labels,
        script=PHI_LENS_SCRIPT[PHI_LENS_RULE],
        merge=f"{FMS}/bacteria_only_merge.py",
    output:
        samples=f"{VLW_POST}/virulence_lens_by_sample.tsv",
        groups=f"{VLW_POST}/virulence_lens_by_host_group.tsv",
        bins=f"{VLW_POST}/virulence_lens_by_bin.tsv",
        databases=f"{VLW_POST}/virulence_db_references.tsv",
        contigs=f"{VLW_POST}/virulence_lens_contigs.tsv",
        changes=f"{VLW_POST}/bacteria_only_changes.tsv",
        layers=[f"{VLW_POST}/.layers/{layer}/{n}" for layer in ("all", "bacteria_only")
                for n in ("virulence_lens_by_bin.tsv", "virulence_lens_contigs.tsv")],
    params:
        runs=" ".join(SAMPLES),
        settings=lambda wc: VL_SETTINGS_POST(),
    log:
        f"{PLOGS}/virulence_lens.log",
    benchmark:
        f"{PLOGS}/virulence_lens.benchmark.tsv"
    shell:
        "(set -e; L={VLW_POST}/.layers; mkdir -p $L/all $L/bacteria_only; printf '%s\\n' {params.runs} > {VLW_POST}/lens.runs; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd=none; else cd={input.labels}; fi; "
        "  {FIRSTMS} {input.script} {S3F} {O}/stage3m_binning/analysis {input.sheet} {input.meta} {VLW_POST}/lens.runs "
        "    $L/$layer {input.gutrel} '{params.settings}' {input.faa} $cd; "
        "done; "
        "for spec in {LENS_MERGE}; do name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {VLW_POST}/$name $L/changes.$name; "
        "done; head -1 $L/changes.virulence_lens_by_sample.tsv > {output.changes}; "
        "tail -q -n +2 $L/changes.*.tsv >> {output.changes}) > {log} 2>&1"


rule post_virulencefinder_lens:
    """CGE VirulenceFinder hits labelled by the lens of their database's species group (virulencefinder_post.py lens)."""
    input:
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        sheet=f"{O}/sheet.tsv",
        species_lens=rules.post_species_lens.output[0],
        labels=rules.post_contig_domain.output.labels,
        script=f"{POST}/virulencefinder_post.py",
    output:
        [f"{VLW_POST}/virulencefinder_lens_{n}.tsv" for n in ("by_sample", "by_host_group", "by_bin", "contigs")],
    params:
        runs=" ".join(SAMPLES),
    log:
        f"{PLOGS}/virulencefinder_lens.log",
    shell:
        "(set -e; printf '%s\\n' {params.runs} > {VLW_POST}/virulencefinder.runs; "
        "python -I {input.script} lens {S3F} {VLW_POST}/virulencefinder.runs {input.sheet} {O}/stage3m_binning/analysis "
        "{input.labels} {input.species_lens} {VLW_POST}) > {log} 2>&1"


rule post_virulence_families_proteins:
    """One protein FASTA of the four databases' references (virulence_families.py proteins)."""
    input:
        db_fasta=list(VR_DB_FASTA.values()),
        phibase=PHI_FAA,
        meta=PHI_META,
        species_lens=rules.post_species_lens.output[0],
        script=f"{FMS}/virulence_families.py",
    output:
        faa=f"{VFAMW_POST}/references.faa",
        members=f"{VFAMW_POST}/reference_members.tsv",
    params:
        settings=lambda wc: VFAM_SETTINGS_POST(),
    log:
        f"{PLOGS}/virulence_families_proteins.log",
    shell:
        "{FIRSTMS} {input.script} proteins {input.phibase} {input.meta} '{params.settings}' {output.faa} {output.members} "
        "> {log} 2>&1"


rule post_virulence_families_cluster:
    """Gene families: diamond cluster at the first manuscript's identity / member coverage."""
    input:
        faa=rules.post_virulence_families_proteins.output.faa,
    output:
        clusters=f"{VFAMW_POST}/clusters.tsv",
    params:
        identity=first_ms_constant("virulence_families.smk", "VFAM_CLUSTER_IDENTITY"),
        coverage=first_ms_constant("virulence_families.smk", "VFAM_CLUSTER_COVERAGE"),
    threads: 4
    log:
        f"{PLOGS}/virulence_families_cluster.log",
    shell:
        "diamond cluster -d {input.faa} -o {output.clusters} --approx-id {params.identity} "
        "--member-cover {params.coverage} --threads {threads} --tmpdir $(dirname {output.clusters}) > {log} 2>&1"


rule post_no_plant_taxa_contigs:
    """Empty plant-contig table (plant_taxa_contig_hits.tsv columns) while patch 4 is not applied."""
    output:
        f"{VFAMW_POST}/no_plant_taxa_contigs.tsv",
    shell:
        "printf 'run_accession\\tsample_id\\thost\\tbatch\\tgroup\\tcontig\\n' > {output}"


rule post_virulence_families_table:
    """Each family called per contig and per bin (virulence_families.py table), host groups of the set."""
    input:
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        clusters=rules.post_virulence_families_cluster.output.clusters,
        members=rules.post_virulence_families_proteins.output.members,
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        bin_function=rules.post_bins_na.output.bft,
        labels=rules.post_contig_domain.output.labels,
        plant=lambda wc: plant_contigs_table(),
        phimeta=PHI_META,
        species_lens=rules.post_species_lens.output[0],
        sheet=f"{O}/sheet.tsv",
        script=f"{FMS}/virulence_families.py",
    output:
        table=f"{VFAMW_POST}/.raw/virulence_families.tsv",
        host_group=f"{VFAMW_POST}/.raw/virulence_families_by_host_group.tsv",
        bin_flags=f"{VFAMW_POST}/.raw/virulence_families_bin_flags.tsv",
    params:
        settings=lambda wc: VFAM_SETTINGS_POST(),
        runs=" ".join(SAMPLES),
    log:
        f"{PLOGS}/virulence_families_table.log",
    benchmark:
        f"{PLOGS}/virulence_families_table.benchmark.tsv"
    shell:
        "(set -e; mkdir -p {VFAMW_POST}/.raw; printf '%s\\n' {params.runs} > {VFAMW_POST}/families.runs; "
        "{FIRSTMS} {input.script} table {S3F} {O}/stage3m_binning/analysis {input.sheet} {VFAMW_POST}/families.runs "
        "{input.clusters} {input.members} {input.labels} {input.plant} {input.bin_function} {input.phimeta} "
        "'{params.settings}' {output.table} {output.host_group} {output.bin_flags}) > {log} 2>&1"


rule post_virulence_families_na:
    """The family tables as the paper reads them: the plant-lens columns NA until plant_taxa_contigs (patch 4)."""
    input:
        raw=f"{VFAMW_POST}/.raw/{{name}}.tsv",
        script=f"{POST}/set_na.py",
    output:
        table=f"{VFAMW_POST}/{{name}}.tsv",
        na=f"{VFAMW_POST}/.raw/{{name}}.not_computed.tsv",
    wildcard_constraints:
        name="virulence_families|virulence_families_by_host_group|virulence_families_bin_flags",
    params:
        ready=lambda wc: int(bool(globals().get("POST_PLANT_TAXA_READY"))),
    log:
        f"{PLOGS}/virulence_families_na.{{name}}.log",
    shell:
        "python -I {input.script} {params.ready} {input.raw} {output.table} {output.na} "
        "'needs plant_taxa_contigs (patch 4); the plant lens of a family needs its contig assigned to a plant-pathogen "
        "taxon' plant_lens family_list_plant_lens > {log} 2>&1"


rule post_virulencefinder_families:
    """VirulenceFinder references placed into the families, and its hits per family (virulencefinder_post.py families)."""
    input:
        refs=rules.post_virulence_families_proteins.output.faa,
        clusters=rules.post_virulence_families_cluster.output.clusters,
        vfdb=VF_DB,
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        sheet=f"{O}/sheet.tsv",
        labels=rules.post_contig_domain.output.labels,
        script=f"{POST}/virulencefinder_post.py",
    output:
        refs=f"{VFAMW_POST}/virulencefinder_reference_families.tsv",
        families=f"{VFAMW_POST}/virulencefinder_families.tsv",
    params:
        runs=" ".join(SAMPLES),
    threads: 4
    log:
        f"{PLOGS}/virulencefinder_families.log",
    shell:
        "(set -e; printf '%s\\n' {params.runs} > {VFAMW_POST}/virulencefinder.runs; "
        "python -I {input.script} families {input.refs} {input.clusters} {input.vfdb} {S3F} {VFAMW_POST}/virulencefinder.runs "
        "{input.sheet} {input.labels} $(command -v diamond) {threads} {VFAMW_POST}) > {log} 2>&1"


rule post_virulence:
    """Patch 2 target: lens, families, VirulenceFinder, and patch 1's bin tables and level comparison with the lens."""
    input:
        rules.post_virulence_lens_tables.output,
        rules.post_virulencefinder_lens.output,
        expand(f"{VFAMW_POST}/{{name}}.tsv",
               name=["virulence_families", "virulence_families_by_host_group", "virulence_families_bin_flags"]),
        rules.post_virulencefinder_families.output,
        rules.post_bins_na.output,
        rules.post_level_comparison.output,

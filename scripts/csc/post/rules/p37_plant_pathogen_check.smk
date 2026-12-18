"""Patch 37: how specific the plant-pathogen marker panel is, which plant pathogens it covers, and the same screen
with an extension panel for the genera the panel does not reach (docs/csc/post/p37_plant_pathogen_check.md).

Check only. Every output is a new file beside the old ones; no rule here rebuilds a table, a figure or a screen of
the paper, and nothing outside this file reads anything written here. The plant-association panel is not touched.

  post_plant_panel_37_specificity   DIAMOND blastp of the plant-pathogen panel's own reference proteins against the
                                    PHI-base protein set of the virulence screens (phibase_virulence.faa), identity
                                    >= 90 %, query cover >= 80 %; then one row per reference protein with the
                                    PHI-base entry it matches, its pathogen species, host_type and phenotype, and
                                    the summary rows (S17f)
  post_plant_panel_37_bins          bins of each GTDB genus with at least one marker, out of all bins of that genus,
                                    per tier, from the set's combined markers_by_bin.tsv (S17g)
  post_plant_ext_candidates_37      PHI-base 4.19 read again on CSC: the candidate table of the extension with the
                                    decision and reason for every entry (S17i), what the phenotype rule costs
                                    (S17j), and the species coverage of the five genera
  post_plant_panel_37_coverage      the 34 plant pathogens of Table S12bh: existing panel, extension, or neither,
                                    with the reason counted in PHI-base (S17h)
  post_plant_ext_37_search          per sample: DIAMOND blastp of the pinned extension panel against the proteins
                                    the existing screen already called
  post_plant_ext_37_tables          per sample: the three tiers on those hits, in the columns of the old screen
  post_plant_ext_37_combine         the per-sample tables of the whole batch in one, with the GTDB-Tk bin names
  post_plant_ext_37_diet            the extension panel per diet and the Kruskal-Wallis q, as S16a and S16b (S16d,
                                    S16e, S16f)
  post_plant_family_diet_37         the existing panel per marker family and diet, and the animals carrying a
                                    marker of a specific family per diet with the Kruskal-Wallis q (S16g, S16h,
                                    S16i), from the per-animal contig files of the finished screens
  post_plant_aod_37_hits            DIAMOND of both panels against the four published acute oak decline genomes
  post_plant_aod_candidates_37      a target of its own: Gibbsiella and Brenneria candidates for review (S17k).
                                    The genomes are NOT in the repository and no rule downloads them;
                                    `scripts/csc/fetch_aod_genomes.sh --i-approve` fetches them by hand after
                                    approval (fetch script of patch 37e), and this rule stops with that instruction
                                    until it has been run.
                                    Candidates only: no screen is run on them.
  post_plant_check_37               target: every table numbered and captioned with
                                    config/csc/post/paper_numbering_patch37.tsv, in plant_check_37/paper_37/

Numbers: the next free letters of Additional file 16 (S16a-c are patch 10h's) and of Additional file 17 (S17a-e are
patch 10i's). Nothing of either file is renumbered or rewritten.

The extension panel is pinned in resources/plant_pathogen_markers_ext/ with one sha256 per protein, exactly as the
existing panel is; no rule here downloads a sequence or rebuilds the panel. post_plant_ext_candidates_37 rebuilds
only the candidate table, from the PHI-base release that is on CSC, and the test compares it with the pinned copy.

The search reads results/public_bats_csc/plant_screens/runs/<s>/genes/{long,short}/<s>.faa, work/genes.tsv.gz and
work/denom.tsv, which the finished screens left behind, so no screen job is planned again. The sample's refined bins
and their CheckM2 table are read by PATH, not declared as inputs, for the reason plant_screens.smk gives: as an
input, refined_bins.checkm2.tsv pulls the binning, mapping and download chain into this DAG.
"""
P37 = f"{O}/plant_check_37"
P37_PAPER = f"{P37}/paper_37"
P37_RUNS = f"{P37}/runs"
P37_EXT = f"{P37}/ext_combined"
P37_SCREEN_RUNS = f"{R}/plant_screens/runs"
P37_TABLES = f"{R}/{P['tables_dir']}/{SET}/plant_screens"
NUMBERING_P37 = "config/csc/post/paper_numbering_patch37.tsv"
P37_PANEL = "resources/plant_pathogen_markers"
P37_EXT_PANEL = "resources/plant_pathogen_markers_ext"
P37_SPECIES = "config/csc/post/plant_ext_species_37.tsv"
P37_OVERRIDES = "config/csc/post/plant_ext_overrides_37.tsv"
P37_TREE_MEMBERS = "docs/plant_marker_gene_trees/tree_members.tsv"
P37_LOOSE_PANEL = "docs/plant_markers_loose_tier/loose_tier_panel.tsv"
P37_AOD_CFG = "config/csc/post/plant_aod_genomes_37.tsv"
P37_AOD_DIR = "resources/plant_pathogen_markers_aod/genomes"
P37_CALLS = "config/csc/post/pathogen_calls_animal_plant.tsv"
P37_PHI_CSV = f"{DB}/phibase/phi-base_v4-19_2026-03-25.csv"
# The protein FASTA of the same release. scripts/csc/setup_databases.sh fetches phi-base_v4-19_2026-11-23.fas; the
# pinned panel was built from an earlier file of release 4.19, so the release that is there is used and named in the
# candidate table's log rather than hard-wired. The panel itself is not rebuilt from it.
P37_PHI_FAS = sorted(glob.glob(f"{DB}/phibase/phi-base_v4-19_*.fas"))
if not P37_PHI_FAS:
    raise WorkflowError(f"no phi-base_v4-19_*.fas in {DB}/phibase (scripts/csc/setup_databases.sh db_phibase)")
P37_PHI_FAS = P37_PHI_FAS[-1]

# Item 1's cut-off for "the PHI-base protein a reference protein matches": identity >= 90 % over >= 80 % of the
# reference protein (DIAMOND --id and --query-cover, as the request writes it). It is not the hit rule of the
# screens and nothing of the screens or of the virulence lens reads it.
P37_SPEC_IDENTITY = 90
P37_SPEC_COVER = 80
# Item 4's search: the e-value of the request (1e-10), and DIAMOND's first pass at the loosest tier, 40 % identity.
# The tiers themselves are csc_contig_screens.plant_tiers, the three the existing screen uses.
P37_EVALUE = 1e-10
P37_MIN_IDENTITY = 40
P37_TIERS = config["csc_contig_screens"]["plant_tiers"]
P37_PPM = config["plant_pathogen_markers"]
P37_PAM = config["plant_association_markers"]
P37_P23 = config["public_bat_plant_markers_23"]
P37_THREADS = P37_P23["threads"]
# The animal sets of the diet tables, patch 10h's, read from patch 10h's rule file so that nothing is restated.
P37_MIN_SET_B_MB = PD_MIN_SET_B_MB
P37_SAMPLES_TABLE = PD_SAMPLES_TABLE

P37_SCREEN_SETTINGS = json.dumps(
    {
        "public_dir": f"{R}/{P['samples_dir']}",
        "script_dir": f"{workflow.basedir}/../../workflow/scripts",
        "genes_dir": f"{P37_SCREEN_RUNS}/{{run}}/genes",
        "work_dir": f"{P37_SCREEN_RUNS}/{{run}}/work",
        "sample_sheet": SHEET,
        "ext_faa": f"{P37_EXT_PANEL}/marker_proteins.faa",
        "ext_references": f"{P37_EXT_PANEL}/reference_proteins.tsv",
        "short_contig_bp": P37_PAM["short_contig_bp"],
        "domains": P37_PAM["domains"],
        "bacteria_domain": P37_PAM["bacteria_domain"],
        "max_evalue": P37_EVALUE,
        "tiers": P37_TIERS,
        "plant_diets": P37_PAM["plant_diets"],
        "insect_diets": P37_PAM["insect_diets"],
        "low_yield_mb": P37_P23["low_yield_mb"],
        "excluded_markers": [],
        "quality": config["binning"]["quality"],
        "analysis_qualities": config["binning"]["analysis_qualities"],
    },
    separators=(",", ":"),
)
# The second denominator of Table S17g: the bin qualities counted beside every bin of Table S4.
# Addition 2: the match rule of patch 10i's reference step (a marker's copy in a reference genome), not the
# screens' tier rule, because the question is "is the panel's marker in this genome", not "how much is there".
P37_AOD_SETTINGS_ID = 60
P37_AOD_SETTINGS = json.dumps({"min_identity": P37_AOD_SETTINGS_ID, "min_query_cover": 80,
                               "min_subject_cover": 80, "max_evalue": P37_EVALUE}, separators=(",", ":"))
P37_BINS_SETTINGS = json.dumps({"qualities": config["binning"]["analysis_qualities"]},
                              separators=(",", ":"))
# counts_as_pathogen of Table S12bh is patch 27's rule, read from patch 27's settings, not restated here.
P37_COVERAGE_SETTINGS = json.dumps(
    {"pathogen_calls": json.loads(P27_SETTINGS)["pathogen_calls"]}, separators=(",", ":"))

# The samples whose plant screens finished: the search reads what they left behind, nothing else.
P37_SCREEN_SAMPLES = [s for s in SAMPLES if os.path.exists(f"{P37_SCREEN_RUNS}/{s}/.sample_done")]


def p37_rows(path=NUMBERING_P37):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


localrules: post_plant_panel_37_specificity_tables, post_plant_panel_37_bins, post_plant_ext_candidates_37, \
            post_plant_panel_37_coverage, post_plant_ext_37_combine, post_plant_ext_37_diet, \
            post_plant_family_diet_37, post_plant_aod_candidates_37, post_plant_check_37


rule post_plant_panel_37_hits:
    """DIAMOND blastp of the plant-pathogen panel's reference proteins against the PHI-base proteins (item 1)."""
    input:
        faa=f"{P37_PANEL}/marker_proteins.faa",
        phibase=PHI_FAA,
    output:
        hits=f"{P37}/panel_vs_phibase.tsv",
    params:
        work=f"{P37}/work/diamond_spec",
        identity=P37_SPEC_IDENTITY,
        cover=P37_SPEC_COVER,
    log:
        f"{PLOGS}/plant_panel_37_hits.log",
    threads: P37_THREADS
    conda:
        "../../../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work} $(dirname {output.hits}); "
        "diamond makedb --in {input.phibase} --db {params.work}/phibase.dmnd --threads {threads}; "
        "diamond blastp --query {input.faa} --db {params.work}/phibase.dmnd --out {output.hits} "
        "--outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore "
        "--id {params.identity} --query-cover {params.cover} --max-target-seqs 25 --evalue 1e-10 "
        "--threads {threads} --tmpdir {params.work}; rm -rf {params.work}) > {log} 2>&1"


rule post_plant_panel_37_specificity_tables:
    """One row per reference protein with its PHI-base entry, and the summary rows (S17f)."""
    input:
        hits=rules.post_plant_panel_37_hits.output.hits,
        faa=f"{P37_PANEL}/marker_proteins.faa",
        panel=f"{P37_PANEL}/reference_proteins.tsv",
        # The headers the hits are looked up in: DIAMOND's sseqid is only the first word of a header (patch 37c).
        phibase=PHI_FAA,
        meta=PHI_META,
        script=f"{POST}/plant_panel_check_37.py",
    output:
        spec=f"{P37}/specificity.tsv",
    log:
        f"{PLOGS}/plant_panel_37_specificity.log",
    shell:
        "python -I {input.script} specificity {input.faa} {input.panel} {input.hits} {input.phibase} {input.meta} "
        "plant_pathogen {P37} > {log} 2>&1"


rule post_plant_panel_37_bins:
    """Bins with at least one marker out of all bins of the genus, per GTDB genus and tier (S17g)."""
    input:
        by_bin=f"{P37_TABLES}/markers_by_bin.tsv",
        script=f"{POST}/plant_panel_check_37.py",
    output:
        bins=f"{P37}/bins_by_genus.tsv",
    params:
        settings=P37_BINS_SETTINGS,
        # Table S4, read by PATH, not declared as an input: as an input it pulls the paper's table rules into this
        # DAG (dry run 2026-12-17: 24 jobs instead of 22), and patch 37 rebuilds nothing of the paper. The step
        # stops with an instruction when the table is not there.
        bin_gtdb=f"{O}/paper/work/S4_bins.tsv",
    log:
        f"{PLOGS}/plant_panel_37_bins.log",
    shell:
        "(set -e; test -s {params.bin_gtdb} || {{ echo 'no {params.bin_gtdb}: run the paper tables first'; exit 1; }}; "
        "python -I {input.script} bins {input.by_bin} {params.bin_gtdb} '{params.settings}' {P37}) > {log} 2>&1"


rule post_plant_ext_candidates_37:
    """The candidate table of the extension, built again from the PHI-base release on CSC (S17i, S17j)."""
    input:
        csv=P37_PHI_CSV,
        meta=PHI_META,
        fas=P37_PHI_FAS,
        species=P37_SPECIES,
        overrides=P37_OVERRIDES,
        baseline=f"{P37_EXT_PANEL}/candidates.tsv",
        script=f"{POST}/plant_ext_candidates_37.py",
    output:
        candidates=f"{P37}/candidates/candidates.tsv",
        summary=f"{P37}/candidates/candidates_summary.tsv",
        cost=f"{P37}/candidates/phenotype_cost.tsv",
        species=f"{P37}/candidates/species_coverage.tsv",
    log:
        f"{PLOGS}/plant_ext_candidates_37.log",
    shell:
        "python -I {input.script} candidates {input.csv} {input.meta} {input.fas} {input.species} "
        "{input.overrides} {P37}/candidates {input.baseline} > {log} 2>&1"


rule post_plant_panel_37_coverage:
    """The 34 plant pathogens of Table S12bh: existing panel, extension or neither, with the reason (S17h)."""
    input:
        calls=P37_CALLS,
        members=P37_TREE_MEMBERS,
        species=P37_SPECIES,
        candidates=f"{P37_EXT_PANEL}/candidates.tsv",
        csv=P37_PHI_CSV,
        meta=PHI_META,
        script=f"{POST}/plant_panel_check_37.py",
    output:
        coverage=f"{P37}/coverage.tsv",
    params:
        settings=P37_COVERAGE_SETTINGS,
    log:
        f"{PLOGS}/plant_panel_37_coverage.log",
    shell:
        "python -I {input.script} coverage {input.calls} {input.members} {input.species} {input.candidates} "
        "{input.csv} {input.meta} '{params.settings}' {P37} > {log} 2>&1"


rule post_plant_ext_37_search:
    """DIAMOND blastp of the pinned extension panel against the proteins the existing screen already called."""
    input:
        faa=expand(f"{P37_SCREEN_RUNS}/{{{{run}}}}/genes/{{which}}/{{{{run}}}}.faa", which=["long", "short"]),
        reference=f"{P37_EXT_PANEL}/marker_proteins.faa",
    output:
        hits=f"{P37_RUNS}/{{run}}/hits_pathogen_ext.tsv.gz",
    params:
        work=f"{P37_RUNS}/{{run}}/work",
        block_size=P37_PPM["diamond_block_size"],
        evalue=P37_EVALUE,
        identity=P37_MIN_IDENTITY,
    log:
        f"{PLOGS}/plant_ext_37/{{run}}.search.log",
    benchmark:
        f"{PLOGS}/plant_ext_37/{{run}}.search.benchmark.tsv"
    threads: P37_THREADS
    conda:
        "../../../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "diamond makedb --in {input.reference} --db {params.work}/panel.dmnd --threads {threads}; "
        "cat {input.faa} > {params.work}/query.faa; "
        "diamond blastp --query {params.work}/query.faa --db {params.work}/panel.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -n > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule post_plant_ext_37_tables:
    """The three tiers on one sample's extension hits, in the columns of the existing screen."""
    input:
        hits=rules.post_plant_ext_37_search.output.hits,
        genes=f"{P37_SCREEN_RUNS}/{{run}}/work/genes.tsv.gz",
        denom=f"{P37_SCREEN_RUNS}/{{run}}/work/denom.tsv",
        faa=f"{P37_EXT_PANEL}/marker_proteins.faa",
        panel=f"{P37_EXT_PANEL}/reference_proteins.tsv",
        sheet=SHEET,
        script=f"{POST}/plant_ext_screen_37.py",
        helper="scripts/csc/plant_screens.py",
    output:
        samples=f"{P37_RUNS}/{{run}}/markers_by_sample.tsv",
        bins=f"{P37_RUNS}/{{run}}/markers_by_bin.tsv",
        tiers=f"{P37_RUNS}/{{run}}/tier_summary.tsv",
        panels=f"{P37_RUNS}/{{run}}/panels.txt",
        done=f"{P37_RUNS}/{{run}}/.sample_done",
    params:
        settings=P37_SCREEN_SETTINGS,
        out_dir=f"{P37_RUNS}/{{run}}",
        checkm2=f"{R}/{P['samples_dir']}/{{run}}/bins/refined_bins.checkm2.tsv",
    log:
        f"{PLOGS}/plant_ext_37/{{run}}.tables.log",
    shell:
        "(set -e; test -s {params.checkm2} || {{ echo 'no {params.checkm2}: run the sample job first'; exit 1; }}; "
        "python -I {input.script} tables '{params.settings}' {wildcards.run} {params.out_dir}; "
        "date -u > {output.done}) > {log} 2>&1"


rule post_plant_ext_37_combine:
    """The per-sample extension tables of the whole batch in one, with the GTDB-Tk name and genus of every bin."""
    input:
        done=[f"{P37_RUNS}/{s}/.sample_done" for s in P37_SCREEN_SAMPLES],
        sheet=SHEET,
        script=f"{POST}/plant_ext_screen_37.py",
        helper="scripts/csc/plant_screens.py",
    output:
        samples=f"{P37_EXT}/markers_by_sample.tsv",
        bins=f"{P37_EXT}/markers_by_bin.tsv",
        tiers=f"{P37_EXT}/tier_summary.tsv",
    params:
        samples_dir=f"{R}/{P['samples_dir']}",
    log:
        f"{PLOGS}/plant_ext_37_combine.log",
    shell:
        "python -I {input.script} combine ALL {params.samples_dir} {P37} {P37_EXT} > {log} 2>&1"


rule post_plant_ext_37_diet:
    """The extension panel per diet, with the Kruskal-Wallis q, as S16a and S16b (S16d, S16e, S16f)."""
    input:
        markers=rules.post_plant_ext_37_combine.output.samples,
        samples=P37_SAMPLES_TABLE,
        script=f"{POST}/plant_ext_diet_37.py",
        helper=f"{POST}/plant_diet_10h.py",
    output:
        by_animal=f"{P37}/diet/by_animal.tsv",
        by_diet=f"{P37}/diet/by_diet.tsv",
        tests=f"{P37}/diet/tests.tsv",
        post_samples=f"{P37}/diet/post_set_samples.txt",
    params:
        runs=" ".join(SAMPLES),
        min_mb=P37_MIN_SET_B_MB,
        studies=lambda wc, input: " ".join(pd_studies(input.samples)),
    log:
        f"{PLOGS}/plant_ext_37_diet.log",
    shell:
        "(set -e; mkdir -p {P37}/diet; printf '%s\\n' {params.runs} > {output.post_samples}; "
        "python -I {input.script} {input.markers} {input.samples} {output.post_samples} {P37}/diet "
        "{params.min_mb} {params.studies}) > {log} 2>&1"


rule post_plant_family_diet_37:
    """Addition 1: the panel per marker family and diet, and the specific families per diet (S16g, S16h, S16i)."""
    input:
        samples=P37_SAMPLES_TABLE,
        panel=P37_LOOSE_PANEL,
        script=f"{POST}/plant_family_diet_37.py",
        helper=f"{POST}/plant_diet_10h.py",
    output:
        families=f"{P37}/family/by_family_diet.tsv",
        diets=f"{P37}/family/specific_by_diet.tsv",
        tests=f"{P37}/family/specific_tests.tsv",
        checks=f"{P37}/family/family_checks.tsv",
    params:
        # The per-animal contig files of the finished screens, read by PATH: they are outputs of the screens job,
        # which this DAG must not plan, and the animals are whichever of the sample table have one.
        runs=P37_SCREEN_RUNS,
    log:
        f"{PLOGS}/plant_family_diet_37.log",
    shell:
        "(set -e; mkdir -p {P37}/family; "
        "python -I {input.script} {params.runs} {input.samples} {input.panel} {P37}/family) > {log} 2>&1"


rule post_plant_aod_37_hits:
    """Addition 2: DIAMOND of both panels against the proteins of the four acute oak decline genomes."""
    input:
        panel=f"{P37_PANEL}/marker_proteins.faa",
        ext=f"{P37_EXT_PANEL}/marker_proteins.faa",
    output:
        hits=f"{P37}/aod/panel_vs_aod.tsv.gz",
    params:
        work=f"{P37}/aod/work",
        genomes=P37_AOD_DIR,
        # Read by PATH, with the instruction in the shell, so that asking for this target without the genomes gives
        # the sentence that says what to do instead of a missing-input traceback. NO rule downloads them.
        provenance=f"{P37_AOD_DIR}/provenance.tsv",
        identity=P37_AOD_SETTINGS_ID,
    log:
        f"{PLOGS}/plant_aod_37_hits.log",
    threads: P37_THREADS
    conda:
        "../../../../envs/diamond.yaml"
    shell:
        "(set -e; test -s {params.provenance} || {{ echo 'no {params.provenance}: the four published acute oak "
        "decline genomes are not here. Run `scripts/csc/fetch_aod_genomes.sh --i-approve` by hand once Anbu has "
        "approved the download; no rule fetches them.'; exit 1; }}; "
        "rm -rf {params.work}; mkdir -p {params.work} $(dirname {output.hits}); "
        "cat {input.panel} {input.ext} > {params.work}/panels.faa; "
        "cat {params.genomes}/*.faa > {params.work}/genomes.faa; "
        "diamond makedb --in {params.work}/panels.faa --db {params.work}/panels.dmnd --threads {threads}; "
        "diamond blastp --query {params.work}/genomes.faa --db {params.work}/panels.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {P37_EVALUE} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -n > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule post_plant_aod_candidates_37:
    """Addition 2 target: Gibbsiella and Brenneria candidates for review (S17k). CANDIDATES ONLY, no screen."""
    input:
        hits=rules.post_plant_aod_37_hits.output.hits,
        panel=f"{P37_PANEL}/reference_proteins.tsv",
        ext=f"{P37_EXT_PANEL}/reference_proteins.tsv",
        config=P37_AOD_CFG,
        script=f"{POST}/plant_aod_candidates_37.py",
    output:
        candidates=f"{P37}/aod/aod_candidates.tsv",
        summary=f"{P37}/aod/aod_summary.tsv",
    params:
        settings=P37_AOD_SETTINGS,
        provenance=f"{P37_AOD_DIR}/provenance.tsv",
        numbering=NUMBERING_P37,
        paper=P37_PAPER,
    log:
        f"{PLOGS}/plant_aod_candidates_37.log",
    shell:
        "(set -e; python -I {input.script} {input.hits} {params.provenance} {input.panel} {input.ext} "
        "'{params.settings}' {P37}/aod; mkdir -p {params.paper}; "
        "awk -F'\\t' 'NR==1{{for(i=1;i<=NF;i++)h[$i]=i; next}} "
        "$h[\"target\"]==\"post_plant_aod_candidates_37\"{{print $h[\"additional_file\"]\"\\t\"$h[\"number\"]\"\\t\"$h[\"source\"]}}' "
        "<(grep -v '^#' {params.numbering}) | while IFS=$'\\t' read -r af num src; do "
        "cp {P37}/$src {params.paper}/Additional_file_${{af}}_Table_${{num}}.tsv; done) > {log} 2>&1"


rule post_plant_check_37:
    """Target: every table of patch 37 numbered and captioned, in the numbering file's order."""
    input:
        spec=rules.post_plant_panel_37_specificity_tables.output,
        bins=rules.post_plant_panel_37_bins.output,
        coverage=rules.post_plant_panel_37_coverage.output,
        candidates=rules.post_plant_ext_candidates_37.output,
        diet=rules.post_plant_ext_37_diet.output,
        ext=rules.post_plant_ext_37_combine.output,
        family=rules.post_plant_family_diet_37.output,
        numbering=NUMBERING_P37,
    output:
        captions=f"{P37_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = [r for r in p37_rows() if r["target"] == "post_plant_check_37"]
        mine = {(r["additional_file"], r["number"]) for r in p37_rows()}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P37):
                continue
            taken = {(r.get("additional_file"), r.get("number")) for r in p37_rows(other)}
            if mine & taken:
                raise ValueError(f"number {sorted(mine & taken)} is also used in {other}")
        os.makedirs(P37_PAPER, exist_ok=True)
        have = {os.path.abspath(p) for v in input.items() for p in (v[1] if isinstance(v[1], list) else [v[1]])}
        seen, caps = set(), []
        for r in rows:
            src = f"{P37}/{r['source']}"
            if os.path.abspath(src) not in have:
                raise ValueError(f"{r['number']}: {r['source']} is not an output of patch 37")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            label = f"Additional file {r['additional_file']}: Table {r['number']}"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}: change a number in {NUMBERING_P37}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{P37_PAPER}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src,
                         "version": "patch 37 (plant-pathogen panel check and extension)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

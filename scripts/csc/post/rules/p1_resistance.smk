"""Patch 1: resistance categories (acquired, intrinsic, species-intrinsic, biocide/metal) at read, contig and bin level
on a CSC set, with the first manuscript's MEGARes curation rules. docs/csc/post/p1_resistance.md.

Order (first-manuscript rule -> CSC rule here):
  binning_run_table / binning_analysis_run / binning_analysis_tables -> Stage 3m bin tables of the CSC bins
  assembly_tables         -> post_stage3c_tables   per-set Stage 3c hit tables, copies per cell from the kept BAMs
  contig_domain_table     -> post_contig_domain    Kraken2 domain of every contig (bacteria-only filter)
  megares_curation_draft  -> post_megares_draft    draft rows of every MEGARes group the set hit
  megares_curation        -> post_megares_apply    the first manuscript's review decisions on that draft, then the
                             post_megares_curation  CSC review of the groups new in the set (stop until reviewed)
  resistome_curated, level_comparison, read_supported_acquired
  funcgen tables, bin_domain_check, bin_omes, bin_roles, bin_function_table (acquired_resistance, acquired_gene_list)
  table4_v2, card_acquired, card_acquired_v2, acquired_genes_v3, acquired_v3_calls, acquired_genes_v5,
  intrinsic_genes_card
Targets: post_resistance_draft (up to the review list) and post_resistance (everything; needs the review file).
The PHI-base host lens (virulence_lens) is patch 2. Until its rule file is present, bin_omes reads lens tables with
zero hits and the lens-derived columns of bin_omes / bin_function_table are set to NA afterwards (post_bins_na).
"""
import json

LC_CFG = config["level_comparison"]
VL = config["virulence_lens"]
REVIEW = "config/csc/post/megares_curation_review.tsv"
LENS_REFS = f"{POSTW}/lens_refs"
TAX_DIR = "resources/csc_post/taxonomy_phibase"
SPECIES_LENS_FIRST = f"config/{os.path.basename(VL['species_lens'])}"
PHI_FAA, PHI_META = f"{S3F}/phibase/phibase_virulence.faa", f"{S3F}/phibase/phibase_protein_meta.tsv"
CARD_JSON = f"{DB}/card/card.json"
ACQ = f"{O}/acquired_tables"            # the first manuscript's T1F1_DIR outputs of the acquired chain


def lens_layer(layer, name):
    """The lens table bin_omes reads: patch 2's when its rule file is there, else the zero stand-in."""
    if globals().get("POST_LENS_READY"):  # set by patch 2's rule file (included after this one)
        return f"{O}/stage3f_virulence_lens/.layers/{layer}/{name}"
    return f"{O}/lens_standin/{layer}/{name}"


def species_lens_table():
    """The species-to-lens table: patch 2's (first manuscript + CSC review) when present, else the first manuscript's."""
    return f"{O}/stage3f_virulence_lens/virulence_species_lens.tsv" if globals().get("POST_LENS_READY") else SPECIES_LENS_FIRST


def lc_settings():
    return json.dumps({"reads": LC_CFG["reads"], "commensal_gut_relatives": VL["commensal_gut_relatives"],
                       "lens_filter": VL["lens_filter"], "min_reference_length": VL["min_reference_length"],
                       "species_lens": species_lens_table(), "taxonomy_nodes": f"{TAX_DIR}/nodes.dmp",
                       "taxonomy_names": f"{TAX_DIR}/names.dmp"}, separators=(",", ":"))


localrules: post_context, post_bin_inputs, post_resistance_draft, post_resistance


rule post_context:
    """The set's sample sheet view, host groups and context (scripts/csc/post/view.py context)."""
    input:
        sheet=SHEET,
        post="config/csc/post.yaml",
        script=f"{POST}/view.py",
    output:
        post=f"{O}/post.json",
        context=f"{O}/context.json",
        sheet=f"{O}/sheet.tsv",
        left=f"{O}/samples_left_out.tsv",
    params:
        post={"set": SET, "samples": SAMPLES, "sheet": SHEET, "group_column": P["group_column"],
              "group_order": P["group_order"], "required": {}, "bin_samples": BIN_SAMPLES,
              "stage3c_runs": os.path.abspath(f"{S3C}/runs")},
    log:
        f"{PLOGS}/context.log",
    run:
        os.makedirs(O, exist_ok=True)
        json.dump(params.post, open(output.post, "w"), indent=1)
        shell("python -I {input.script} context {output.post} {O} > {log} 2>&1")
        with open(output.left, "w") as h:  # the samples of the runtime list this set leaves out, and why
            h.write("sample\tmissing\n" + "".join(f"{r['sample']}\t{r['missing']}\n" for r in LEFT_OUT))


# ---- Stage 3m bin tables of the CSC bins (binning_run_table.py, binning_analysis_set.py, binning_tables.py) --------
rule post_bin_inputs:
    """The md5 table binning_run_table.py reads (contigs, BAM): empty here, the sample job keeps neither checksum."""
    output:
        f"{POSTW}/stage3m_binning/runs/{{run}}/inputs.tsv",
    shell:
        "printf 'file\\tmd5\\n' > {output}"


rule binning_run_table:
    """One row per refined bin of a CSC sample (the first manuscript's script; Kraken2 genus from the Stage 3c labels
    of the same MEGAHIT contigs)."""
    input:
        bins=f"{PB}/{{run}}/bins/refined_bins",
        checkm1=f"{PB}/{{run}}/bins/refined_bins.checkm1.tsv",
        checkm2=f"{PB}/{{run}}/bins/refined_bins.checkm2.tsv",
        depth=f"{PB}/{{run}}/bins/depth.txt",
        inputs=f"{POSTW}/stage3m_binning/runs/{{run}}/inputs.tsv",
        kraken_report=f"{S3C}/runs/{{run}}/kraken2/report.txt",
        kraken_contigs=f"{S3C}/runs/{{run}}/kraken2/contigs.tsv.gz",
    output:
        f"{POSTW}/stage3m_binning/runs/{{run}}/bins.tsv",
    params:
        samples=BIN_SHEET,
        high=config["binning"]["quality"]["high"],
        medium=config["binning"]["quality"]["medium"],
    log:
        f"{config['paths']['logs_dir']}/post/stage3m/{{run}}.table.log",
    script:
        "../../../../workflow/scripts/binning_run_table.py"


rule binning_analysis_run:
    """Analysis set of one sample: the bins of binning.analysis_qualities (high, medium)."""
    input:
        bins=f"{PB}/{{run}}/bins/refined_bins",
        table=f"{POSTW}/stage3m_binning/runs/{{run}}/bins.tsv",
    output:
        bins=directory(f"{POSTW}/stage3m_binning/analysis/runs/{{run}}/refined_bins"),
        table=f"{POSTW}/stage3m_binning/analysis/runs/{{run}}/bins.tsv",
    params:
        qualities=config["binning"]["analysis_qualities"],
    log:
        f"{config['paths']['logs_dir']}/post/stage3m/{{run}}.analysis.log",
    script:
        "../../../../workflow/scripts/binning_analysis_set.py"


rule post_binning_tables:
    """Combined bin table and per-sample summary of the set's binned samples."""
    input:
        expand(f"{POSTW}/stage3m_binning/runs/{{run}}/bins.tsv", run=BIN_SAMPLES),
    output:
        bins=f"{O}/stage3m_binning/all/bins.tsv",
        summary=f"{O}/stage3m_binning/all/summary.tsv",
    params:
        runs=BIN_SAMPLES,
        samples=BIN_SHEET,
        bench=f"{config['paths']['benchmarks_dir']}/post_none",
    log:
        f"{PLOGS}/binning_tables.log",
    script:
        "../../../../workflow/scripts/binning_tables.py"


rule post_binning_analysis_tables:
    input:
        runs=expand(f"{POSTW}/stage3m_binning/analysis/runs/{{run}}/bins.tsv", run=BIN_SAMPLES),
        bins=f"{O}/stage3m_binning/all/bins.tsv",
        summary=f"{O}/stage3m_binning/all/summary.tsv",
    output:
        bins=f"{O}/stage3m_binning/analysis/all/bins.tsv",
        summary=f"{O}/stage3m_binning/analysis/all/summary.tsv",
    params:
        qualities=config["binning"]["analysis_qualities"],
    log:
        f"{PLOGS}/binning_analysis_tables.log",
    script:
        "../../../../workflow/scripts/binning_analysis_set.py"


rule post_bins_view:
    """runs/<s> links of the set's samples under <set>/stage3m_binning/analysis, GTDB-Tk tables of the set's GTDB-Tk
    job sets (ALL, ALL_deep_last) under <set>/funcgen/gtdbtk/out, and the bins' eggNOG table."""
    input:
        context=f"{O}/context.json",
        runs=expand(f"{POSTW}/stage3m_binning/analysis/runs/{{run}}/bins.tsv", run=BIN_SAMPLES),
        eggnog=f"{FNS}/eggnog/eggnog.annotations.tsv",
        script=f"{POST}/view.py",
    output:
        done=f"{O}/stage3m_binning/analysis/.runs_linked",
        eggnog=f"{O}/funcgen/eggnog/eggnog.annotations.tsv",
        gtdb=f"{O}/funcgen/gtdbtk/out/gtdbtk.bac120.summary.tsv",
    params:
        outs=",".join(GTDB_OUTS),
    log:
        f"{PLOGS}/bins_view.log",
    shell:
        "(set -e; python -I {input.script} bins {O} {POSTW}/stage3m_binning/analysis/runs {params.outs}; "
        "ln -sfn $(realpath {input.eggnog}) {output.eggnog}; touch {output.done}) > {log} 2>&1"


rule post_funcgen_tables:
    """The first manuscript's funcgen tables of the set's bins, with the Stage 3m columns (Kraken2 genus, CheckM1,
    depth) and the host groups of this route, from the function job's eggNOG / KEGG / gene tables (funcgen_tables.py)."""
    input:
        bins=f"{O}/stage3m_binning/analysis/all/bins.tsv",
        gtdbtk=f"{FNS}/gtdbtk.summary.tsv",
        modules=f"{FNS}/kegg/module_completeness.tsv",
        eggnog=f"{FNS}/eggnog/eggnog.annotations.tsv",
        script=f"{FMS}/funcgen_tables.py",
    output:
        bins=f"{O}/funcgen/funcgen_bins.tsv",
        kos=f"{O}/funcgen/ko_counts.tsv",
        modules=f"{O}/funcgen/kegg_modules.tsv",
        matrix=f"{O}/funcgen/kegg_modules_matrix.tsv",
        cog=f"{O}/funcgen/cog_categories.tsv",
        cazy=f"{O}/funcgen/cazy_families.tsv",
        groups=f"{O}/funcgen/kegg_modules_by_host_group.tsv",
    params:
        fg=json.dumps({"module_complete_min": config["funcgen"]["module_complete_min"],
                       "group_qualities": config["funcgen"]["group_qualities"]}, separators=(",", ":")),
    log:
        f"{PLOGS}/funcgen_tables.log",
    shell:
        "python -I {input.script} {input.bins} {input.gtdbtk} {input.modules} '{params.fg}' {FNS} {output.bins} "
        "{output.kos} {output.modules} {output.matrix} {output.cog} {output.cazy} {output.groups} > {log} 2>&1"


# ---- Stage 3c per-set tables (assembly_tables.py) and the per-group views ------------------------------------------
S3C_TABLES = ["assembly_stats.tsv", "hits.tsv", "hits_card_internal.tsv", "grid.tsv.gz", "grid_card_internal.tsv.gz",
              "rgi_loose_card_internal.tsv.gz", "rgi_broad_card_internal.tsv.gz", "amrfinder_flagged.tsv",
              "gene_summary.tsv", "gene_summary_card_internal.tsv", "reads_vs_assembly.tsv",
              "reads_vs_assembly_card_internal.tsv", "reads_vs_assembly_grid.tsv",
              "reads_vs_assembly_grid_card_internal.tsv"]


rule post_stage3c_tables:
    """Per-set Stage 3c tables: every contig hit with gene depth (samtools bedcov on the kept Stage 3c BAM) and copies
    per cell, the threshold grid, RGI layers and reads vs assembly (the first manuscript's assembly_tables.py)."""
    input:
        status=expand(f"{S3C}/runs/{{s}}/status", s=SAMPLES),
        cells=expand(f"{CELLS}/{{s}}/cells.tsv", s=SAMPLES),
        reads_samples=f"{TABLES}/samples.tsv",
        reads_grid=f"{TABLES}/grid_card_internal.tsv.gz",
        script=f"{FMS}/assembly_tables.py",
        s3b_script=f"{FMS}/reads_resistance_tables.py",
    output:
        **{n.replace(".", "_"): f"{O}/stage3c_assembly/{n}" for n in S3C_TABLES},
    params:
        view=f"{O}/.views/stage3c",
        runs=" ".join(SAMPLES),
        s3c=os.path.abspath(f"{S3C}/runs"),
        cells=os.path.abspath(CELLS),
        tables=os.path.abspath(TABLES),
    log:
        f"{PLOGS}/stage3c_tables.log",
    benchmark:
        f"{PLOGS}/stage3c_tables.benchmark.tsv"
    shell:
        "(set -e; V={params.view}; rm -rf $V; mkdir -p $V/out $V/stage2_runs $V/tmp $V/s3b/out $V/repo/results/stage3b_reads; "
        "for r in {params.runs}; do ln -s {params.s3c}/$r $V/out/$r; ln -s {params.cells}/$r $V/stage2_runs/$r; "
        "echo $r; done > $V/runs; ln -s {params.tables}/samples.tsv $V/repo/results/stage3b_reads/samples.tsv; "
        "S3C_RUNS=$V/runs SAMTOOLS=$(command -v samtools) S3B_TABLES_SCRIPT={input.s3b_script} "
        "S3B_SAMPLES_TSV={params.tables}/samples.tsv S3B_RUN_PREFIX='' S3C_READS_GRIDS={params.tables}/grid_card_internal.tsv.gz "
        "BIRDS_BAT_DB_DIR={DB} python -I {input.script} $V $V/s3b $V/repo {O}/stage3c_assembly; "
        "rm -f {O}/stage3c_assembly/blank2_mapping.tsv; "
        "for f in grid grid_card_internal rgi_loose_card_internal rgi_broad_card_internal; do "
        "gzip -n -f {O}/stage3c_assembly/$f.tsv; done; rm -rf $V) > {log} 2>&1"


rule post_split:
    """The set's read and contig hit tables split by host group: <set>/stage3b_reads_<group>/ and
    <set>/stage3c_assembly_<group>/, the first manuscript's per-host-set layout (view.py split)."""
    input:
        context=f"{O}/context.json",
        reads=f"{TABLES}/hits_card_internal.tsv",
        reads_samples=f"{TABLES}/samples.tsv",
        contigs=f"{O}/stage3c_assembly/hits_card_internal.tsv",
        script=f"{POST}/view.py",
    output:
        reads=expand(f"{O}/stage3b_reads_{{g}}/hits_card_internal.tsv", g=GROUPS),
        samples=expand(f"{O}/stage3b_reads_{{g}}/samples.tsv", g=GROUPS),
        contigs=expand(f"{O}/stage3c_assembly_{{g}}/hits_card_internal.tsv", g=GROUPS),
    log:
        f"{PLOGS}/split.log",
    shell:
        "(set -e; python -I {input.script} split {O} reads {TABLES}; "
        "python -I {input.script} split {O} contigs {O}/stage3c_assembly) > {log} 2>&1"


rule post_contig_domain:
    """Kraken2 domain of every contig of the set's samples (contig_domain.py; Stage 3c Kraken2 output, PlusPF)."""
    input:
        sheet=f"{O}/sheet.tsv",
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        kraken=expand(f"{S3C}/runs/{{s}}/kraken2/contigs.tsv.gz", s=SAMPLES),
        script=f"{FMS}/contig_domain.py",
    output:
        contigs=f"{O}/contig_domain/contig_domain.tsv",
        summary=f"{O}/contig_domain/contig_domain_summary.tsv",
        labels=f"{O}/contig_domain/contig_domain_labels.tsv.gz",
    params:
        runs=" ".join(SAMPLES),
    log:
        f"{PLOGS}/contig_domain.log",
    shell:
        "(set -e; mkdir -p {O}/contig_domain; printf '%s\\n' {params.runs} > {O}/contig_domain/contig_domain.runs; "
        "python -I {input.script} {input.sheet} {S3C}/runs {O}/stage3m_binning/analysis {O}/contig_domain/contig_domain.runs "
        "{O}/contig_domain) > {log} 2>&1"


# ---- MEGARes curation ----------------------------------------------------------------------------------------------
rule post_megares_draft:
    """Draft row for every MEGARes group the set hit (megares_curation_draft.py, host groups of the set)."""
    input:
        reads=rules.post_split.output.reads,
        contigs=rules.post_split.output.contigs,
        megares4=f"{DB}/megares/megares_v4.00/megares_extended_annotations_v4.00.csv",
        megares3=f"{DB}/megares/megares_v3.00/megares_annotations_v3.00.csv",
        resfinder=f"{DB}/resfinder/repo/phenotypes.txt",
        script=f"{FMS}/megares_curation_draft.py",
        runner=f"{POST}/firstms.py",
    output:
        draft=f"{O}/megares_curation/megares_curation_draft.tsv",
        changes=f"{O}/megares_curation/acquired_changes.tsv",
    log:
        f"{PLOGS}/megares_draft.log",
    shell:
        "{FIRSTMS} {input.script} {O} $(dirname {input.megares4}) $(dirname {input.megares3}) "
        "$(dirname {input.resfinder}) {output.draft} {output.changes} > {log} 2>&1"


rule post_megares_apply:
    """The first manuscript's review decisions applied to the set's draft (megares_curation_apply.py), and the list of
    MEGARes groups new in the set (curation_review.py compare)."""
    input:
        draft=rules.post_megares_draft.output.draft,
        first="config/megares_curation.tsv",
        script=f"{FMS}/megares_curation_apply.py",
        review_script=f"{POST}/curation_review.py",
    output:
        applied=f"{O}/megares_curation/applied_first_ms_rules.tsv",
        new=f"{O}/megares_curation/new_groups_for_review.tsv",
        changed=f"{O}/megares_curation/changed_groups.tsv",
        added=f"{O}/megares_curation/first_ms_rows_added.tsv",
        template=f"{O}/megares_curation/review_template.tsv",
    log:
        f"{PLOGS}/megares_apply.log",
    shell:
        "({FIRSTMS} {input.script} {input.draft} {output.applied}; "
        "python -I {input.review_script} compare {output.applied} {input.first} {O}/megares_curation) > {log} 2>&1"


rule post_resistance_draft:
    """Stop here for the review: <set>/megares_curation/new_groups_for_review.tsv and review_template.tsv."""
    input:
        rules.post_megares_apply.output,
        rules.post_contig_domain.output,


rule post_megares_curation:
    """The set's curation table: first-manuscript rules + rows kept from the first manuscript + the CSC review
    (config/csc/post/megares_curation_review.tsv). Stops, printing the groups, while any new group has no review row."""
    input:
        applied=rules.post_megares_apply.output.applied,
        new=rules.post_megares_apply.output.new,
        added=rules.post_megares_apply.output.added,
        first="config/megares_curation.tsv",
        review=lambda wc: [REVIEW] if os.path.exists(REVIEW) else [],
        script=f"{POST}/curation_review.py",
    output:
        f"{O}/megares_curation/megares_curation.tsv",
    log:
        f"{PLOGS}/megares_curation.log",
    shell:
        "python -I {input.script} apply {input.applied} {input.first} {O}/megares_curation "
        "{REVIEW} {output} 2>&1 | tee {log}; exit ${{PIPESTATUS[0]}}"


rule post_resistome_curated:
    """Acquired-gene layer per hit, sample, host group and class, curated (resistome_curated.py)."""
    input:
        curation=rules.post_megares_curation.output[0],
        reads=rules.post_split.output.reads,
        samples=rules.post_split.output.samples,
        contigs=rules.post_split.output.contigs,
        labels=rules.post_contig_domain.output.labels,
        script=f"{FMS}/resistome_curated.py",
    output:
        **{n.replace(".", "_"): f"{O}/resistome_curated/{n}" for n in
           ["hits.tsv", "samples.tsv", "hosts.tsv", "class_adequate.tsv", "class_adequate_350.tsv", "gene_changes.tsv",
            "single_database.tsv", "bacteria_only_changes.tsv"]},
    log:
        f"{PLOGS}/resistome_curated.log",
    shell:
        "{FIRSTMS} {input.script} {O} {input.curation} {input.labels} {O}/resistome_curated > {log} 2>&1"


# ---- PHI-base references of the lens filter (level_comparison here, virulence_lens in patch 2) ----------------------
rule post_lens_refs:
    """phibase_vs_gut_relatives.tsv for the CSC PHI-base subset: the first manuscript's table when the subset is the
    same file (sha256 in resources/csc_post/manifest.tsv), else the first manuscript's DIAMOND blastp
    (virulence_lens_gutrel_homologs settings) against its six gut-relative proteomes (resources/csc_post/
    gut_relatives.faa.gz). And the check that the pruned taxonomy covers every PHI-base source organism of the subset."""
    input:
        faa=PHI_FAA,
        manifest="resources/csc_post/manifest.tsv",
        table="resources/csc_post/phibase_vs_gut_relatives.tsv",
        proteomes="resources/csc_post/gut_relatives.faa.gz",
        taxonomy=[f"{TAX_DIR}/nodes.dmp", f"{TAX_DIR}/names.dmp", f"{TAX_DIR}/lookups.tsv"],
        script=f"{POST}/prune_taxonomy.py",
    output:
        hits=f"{LENS_REFS}/phibase_vs_gut_relatives.tsv",
        note=f"{LENS_REFS}/route.txt",
    params:
        min_identity=VL["diagnostic_min_identity"],
        evalue=VL["diagnostic_evalue"],
        max_targets=VL["diagnostic_max_target_seqs"],
    threads: 8
    log:
        f"{config['paths']['logs_dir']}/post/lens_refs.log",
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail
        python -I {input.script} cover {input.faa} {TAX_DIR}
        want=$(awk -F'\t' '$1=="phibase_virulence.faa"{{print $2}}' {input.manifest})
        have=$(sha256sum < {input.faa} | cut -c1-64)
        if [ "$want" = "$have" ]; then
          cp {input.table} {output.hits}
          echo "PHI-base subset = the first manuscript's ($have): its phibase_vs_gut_relatives.tsv, unchanged" > {output.note}
        else
          w=$(dirname {output.hits})/gutrel_db; rm -rf $w; mkdir -p $w
          zcat {input.proteomes} > $w/gut_relatives.faa
          diamond makedb --in $w/gut_relatives.faa -d $w/gut_relatives --quiet
          diamond blastp -q {input.faa} -d $w/gut_relatives.dmnd -o {output.hits} \
            --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore \
            --id {params.min_identity} --evalue {params.evalue} \
            --max-target-seqs {params.max_targets} --max-hsps 1 --threads {threads}
          rm -rf $w
          echo "PHI-base subset $have differs from the first manuscript's ($want): DIAMOND blastp against the six gut-relative proteomes (rows: $(wc -l < {output.hits}))" > {output.note}
        fi
        cat {output.note}
        """


rule post_level_comparison:
    """Reads, contigs and bins, resistome and virulome, both passes of the bacteria-only filter (level_comparison.py)."""
    input:
        curation=rules.post_megares_curation.output[0],
        reads=rules.post_split.output.reads,
        samples=rules.post_split.output.samples,
        contigs=rules.post_split.output.contigs,
        virulence=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        gutrel=rules.post_lens_refs.output.hits,
        species_lens=lambda wc: species_lens_table(),
        labels=rules.post_contig_domain.output.labels,
        script=f"{FMS}/level_comparison.py",
        merge=f"{FMS}/bacteria_only_merge.py",
    output:
        genes=f"{O}/level_comparison/genes.tsv",
        samples=f"{O}/level_comparison/by_sample.tsv",
        groups=f"{O}/level_comparison/by_host_group.tsv",
        summary=f"{O}/level_comparison/summary.tsv",
        changes=f"{O}/level_comparison/bacteria_only_changes.tsv",
    params:
        runs=" ".join(SAMPLES),
        settings=lambda wc: lc_settings(),
        layers=f"{O}/level_comparison/.layers",
        specs="genes.tsv:run_accession,gene_set,gene by_sample.tsv:run_accession,gene_set "
              "by_host_group.tsv:host_group,gene_set summary.tsv:host_group,gene_set",
    log:
        f"{PLOGS}/level_comparison.log",
    benchmark:
        f"{PLOGS}/level_comparison.benchmark.tsv"
    shell:
        "(set -e; L={params.layers}; mkdir -p $L/all $L/bacteria_only; "
        "printf '%s\\n' {params.runs} > {O}/level_comparison/level_comparison.runs; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd=none; else cd={input.labels}; fi; "
        "  {FIRSTMS} {input.script} {O} {input.curation} {S3F} {O}/stage3m_binning/analysis {S3C}/runs {PHI_META} {PHI_FAA} "
        "    {input.gutrel} '{params.settings}' {O}/level_comparison/level_comparison.runs $L/$layer $cd; "
        "done; "
        "for spec in {params.specs}; do name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {O}/level_comparison/$name $L/changes.$name; "
        "done; head -1 $L/changes.by_sample.tsv > {output.changes}; tail -q -n +2 $L/changes.*.tsv >> {output.changes}) "
        "> {log} 2>&1"


rule post_read_supported_acquired:
    """Read-supported acquired layer (read_supported_acquired.py)."""
    input:
        curation=rules.post_megares_curation.output[0],
        reads=rules.post_split.output.reads,
        samples=rules.post_split.output.samples,
        contigs=rules.post_split.output.contigs,
        script=f"{FMS}/read_supported_acquired.py",
    output:
        genes=f"{O}/read_supported_acquired/genes.tsv",
        single=f"{O}/read_supported_acquired/single_database.tsv",
        groups=f"{O}/read_supported_acquired/by_host_group.tsv",
        summary=f"{O}/read_supported_acquired/summary.tsv",
    params:
        settings=json.dumps(LC_CFG["reads"], separators=(",", ":")),
    log:
        f"{PLOGS}/read_supported_acquired.log",
    shell:
        "{FIRSTMS} {input.script} {O} {input.curation} '{params.settings}' {O}/read_supported_acquired > {log} 2>&1"


# ---- bins: domain check, resistome/virulome, roles, function table --------------------------------------------------
rule post_bin_domain_check:
    """Per-bin clearly-bacterial call (bin_domain_check.py)."""
    input:
        bins=rules.post_funcgen_tables.output.bins,
        gtdb=rules.post_bins_view.output.gtdb,
        eggnog=rules.post_bins_view.output.eggnog,
        script=f"{FMS}/bin_domain_check.py",
    output:
        f"{O}/bin_domain_check/bin_domain_check.tsv",
    params:
        settings=json.dumps(config["bin_domain_check"], separators=(",", ":")),
    log:
        f"{PLOGS}/bin_domain_check.log",
    shell:
        "python -I {input.script} {input.bins} {O}/stage3m_binning/analysis {S3C}/runs {O}/funcgen/gtdbtk/out "
        "{input.eggnog} '{params.settings}' {output} > {log} 2>&1"


rule post_lens_standin:
    """Zero-hit lens tables in virulence_lens.py's columns (used by bin_omes until patch 2 adds the real lens)."""
    input:
        bins=f"{O}/stage3m_binning/analysis/all/bins.tsv",
        script=f"{POST}/lens_standin.py",
    output:
        [f"{O}/lens_standin/{layer}/{n}" for layer in ("all", "bacteria_only")
         for n in ("virulence_lens_by_bin.tsv", "virulence_lens_contigs.tsv")],
    params:
        lenses=" ".join(sorted(VL["lens_filter"])),
    log:
        f"{PLOGS}/lens_standin.log",
    shell:
        "python -I {input.script} {input.bins} {O}/lens_standin {params.lenses} > {log} 2>&1"


rule post_bin_omes:
    """Per-bin resistome (curated categories, native_on_mobile_element mark) and virulome (bin_omes.py)."""
    input:
        bins=f"{O}/stage3m_binning/analysis/all/bins.tsv",
        summary=f"{O}/stage3m_binning/analysis/all/summary.tsv",
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        hits=rules.post_resistome_curated.output.hits_tsv,
        lens=lambda wc: [lens_layer(l, n) for l in ("all", "bacteria_only")
                         for n in ("virulence_lens_by_bin.tsv", "virulence_lens_contigs.tsv")],
        contigs=rules.post_split.output.contigs,
        labels=rules.post_contig_domain.output.labels,
        script=f"{FMS}/bin_omes.py",
        merge=f"{FMS}/bacteria_only_merge.py",
    output:
        bins=f"{O}/bin_omes/bin_omes.tsv",
        groups=f"{O}/bin_omes/bin_omes_by_host_group.tsv",
        changes=f"{O}/bin_omes/bacteria_only_changes.tsv",
        all_bins=f"{O}/bin_omes/.layers/all/bin_omes.tsv",
        bo_bins=f"{O}/bin_omes/.layers/bacteria_only/bin_omes.tsv",
    params:
        runs=" ".join(BIN_SAMPLES),
        settings=json.dumps({"lens_filter": VL["lens_filter"]}, separators=(",", ":")),
        lens_all=lambda wc: os.path.dirname(lens_layer("all", "x")),
        lens_bo=lambda wc: os.path.dirname(lens_layer("bacteria_only", "x")),
        layers=f"{O}/bin_omes/.layers",
    log:
        f"{PLOGS}/bin_omes.log",
    shell:
        "(set -e; L={params.layers}; mkdir -p $L/all $L/bacteria_only; printf '%s\\n' {params.runs} > {O}/bin_omes/bin_omes.runs; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd=none; lens={params.lens_all}; else cd={input.labels}; lens={params.lens_bo}; fi; "
        "  {FIRSTMS} {input.script} {input.bins} {O}/stage3m_binning/analysis {S3C}/runs {input.hits} "
        "    $lens/virulence_lens_by_bin.tsv $lens/virulence_lens_contigs.tsv '{params.settings}' {O}/bin_omes/bin_omes.runs "
        "    $L/$layer $cd {input.contigs}; "
        "done; "
        "for spec in bin_omes.tsv:run_accession,bin bin_omes_by_host_group.tsv:host_group; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {O}/bin_omes/$name $L/changes.$name; "
        "done; head -1 $L/changes.bin_omes.tsv > {output.changes}; tail -q -n +2 $L/changes.*.tsv >> {output.changes}) "
        "> {log} 2>&1"


rule post_bin_roles:
    input:
        bins=rules.post_funcgen_tables.output.bins,
        kos=rules.post_funcgen_tables.output.kos,
        modules=rules.post_funcgen_tables.output.modules,
        cazy=rules.post_funcgen_tables.output.cazy,
        omes=rules.post_bin_omes.output.bins,
        script=f"{FMS}/bin_roles.py",
    output:
        bins=f"{O}/bin_roles/bin_roles.tsv",
        groups=f"{O}/bin_roles/bin_roles_by_host_group.tsv",
    params:
        settings=json.dumps(config["bin_roles"], separators=(",", ":")),
    log:
        f"{PLOGS}/bin_roles.log",
    shell:
        "{FIRSTMS} {input.script} {input.bins} {input.kos} {input.modules} {input.cazy} {input.omes} "
        "'{params.settings}' {output.bins} {output.groups} > {log} 2>&1"


rule post_bin_function_table:
    """bin_function_table.py on the set's bins with bin_omes, bin_roles and bin_domain_check: fills acquired_resistance
    and acquired_gene_list (NA in the function job's table)."""
    input:
        catalogue=config["bin_function_table"]["catalogue"],
        bins=rules.post_funcgen_tables.output.bins,
        kos=rules.post_funcgen_tables.output.kos,
        modules=rules.post_funcgen_tables.output.modules,
        cazy=rules.post_funcgen_tables.output.cazy,
        omes=[rules.post_bin_omes.output.all_bins, rules.post_bin_omes.output.bo_bins],
        roles=rules.post_bin_roles.output.bins,
        domain=rules.post_bin_domain_check.output[0],
        script=f"{FMS}/bin_function_table.py",
        merge=f"{FMS}/bacteria_only_merge.py",
    output:
        bins=f"{O}/bin_function_table/.raw/bin_function_table.tsv",
        groups=f"{O}/bin_function_table/.raw/bin_function_table_by_host_group.tsv",
        excluded=f"{O}/bin_function_table/bin_function_table_excluded.tsv",
        shortlist=f"{O}/bin_function_table/bin_function_table_shortlist.tsv",
        excluded_bo=f"{O}/bin_function_table/bin_function_table_excluded_bacteria_only.tsv",
        shortlist_bo=f"{O}/bin_function_table/bin_function_table_shortlist_bacteria_only.tsv",
        changes=f"{O}/bin_function_table/bacteria_only_changes.tsv",
    params:
        settings=json.dumps(config["bin_function_table"], separators=(",", ":")),
        layers=f"{O}/bin_function_table/.layers",
    log:
        f"{PLOGS}/bin_function_table.log",
    shell:
        "(set -e; L={params.layers}; mkdir -p $L/all $L/bacteria_only {O}/bin_function_table/.raw; "
        "for layer in all bacteria_only; do "
        "  {FIRSTMS} {input.script} {input.catalogue} {input.bins} {input.kos} {input.modules} {input.cazy} "
        "    {O}/bin_omes/.layers/$layer/bin_omes.tsv {input.roles} {input.domain} '{params.settings}' "
        "    $L/$layer/bin_function_table.tsv $L/$layer/bin_function_table_excluded.tsv "
        "    $L/$layer/bin_function_table_by_host_group.tsv $L/$layer/bin_function_table_shortlist.tsv; "
        "done; "
        "for spec in bin_function_table.tsv:bin_id bin_function_table_by_host_group.tsv:host_group; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {O}/bin_function_table/.raw/$name $L/changes.$name; "
        "done; "
        "cp $L/all/bin_function_table_excluded.tsv {output.excluded}; cp $L/all/bin_function_table_shortlist.tsv {output.shortlist}; "
        "cp $L/bacteria_only/bin_function_table_excluded.tsv {output.excluded_bo}; "
        "cp $L/bacteria_only/bin_function_table_shortlist.tsv {output.shortlist_bo}; "
        "head -1 $L/changes.bin_function_table.tsv > {output.changes}; tail -q -n +2 $L/changes.*.tsv >> {output.changes}) "
        "> {log} 2>&1"


rule post_bins_na:
    """bin_omes / bin_function_table as the downstream steps read them: unchanged when the lens is patch 2's, else the
    lens-derived columns set to NA (not 0) and listed in csc_not_computed.tsv (bins_na.py)."""
    input:
        omes=rules.post_bin_omes.output.bins,
        bft=rules.post_bin_function_table.output.bins,
        groups=rules.post_bin_function_table.output.groups,
        script=f"{POST}/bins_na.py",
    output:
        bft=f"{O}/bin_function_table/bin_function_table.tsv",
        groups=f"{O}/bin_function_table/bin_function_table_by_host_group.tsv",
        omes=f"{O}/bin_omes/bin_omes_for_tables.tsv",
        na=f"{O}/bin_function_table/csc_not_computed.tsv",
    params:
        real=lambda wc: int(bool(globals().get("POST_LENS_READY"))),
    log:
        f"{PLOGS}/bins_na.log",
    shell:
        "python -I {input.script} {params.real} {input.omes} {input.bft} {input.groups} {output.omes} {output.bft} "
        "{output.groups} {output.na} > {log} 2>&1"


# ---- the acquired chain (Table 4 v2 -> card_acquired v1/v2 -> acquired genes v3, calls, v5) -------------------------
_ACQ_IN = dict(curation=rules.post_megares_curation.output[0], aliases="config/card_aliases.tsv",
               contigs=rules.post_split.output.contigs, labels=rules.post_contig_domain.output.labels,
               hits=rules.post_resistome_curated.output.hits_tsv, level=rules.post_level_comparison.output.genes,
               bft=rules.post_bins_na.output.bft, linked=f"{O}/stage3m_binning/analysis/.runs_linked")


rule post_table4_v2:
    input:
        **_ACQ_IN,
        read_supported=rules.post_read_supported_acquired.output.genes,
        script=f"{FMS}/make_table4_v2.py",
    output:
        f"{ACQ}/table4_v2.tsv",
    log:
        f"{PLOGS}/table4_v2.log",
    shell:
        "{FIRSTMS} {input.script} {input.level} {input.read_supported} {input.hits} {input.bft} "
        "{O}/stage3m_binning/analysis {output} > {log} 2>&1"


rule post_card_acquired:
    input:
        **_ACQ_IN,
        script=f"{FMS}/card_acquired.py",
    output:
        [f"{ACQ}/card_acquired_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences")],
    log:
        f"{PLOGS}/card_acquired.log",
    shell:
        "{FIRSTMS} {input.script} {O} {input.curation} {input.aliases} {input.bft} {ACQ} > {log} 2>&1"


rule post_card_acquired_v2:
    input:
        **_ACQ_IN,
        card_json=CARD_JSON,
        script=f"{FMS}/card_acquired.py",
    output:
        [f"{ACQ}/card_acquired_v2_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences",
                                                     "selected_genes")],
    params:
        floor=first_ms_constant("card_acquired_v2.smk", "CARD_V2_FLOOR"),
        genes=",".join(first_ms_constant("card_acquired_v2.smk", "CARD_V2_GENES")),
    log:
        f"{PLOGS}/card_acquired_v2.log",
    shell:
        "{FIRSTMS} {input.script} {O} {input.curation} {input.aliases} {input.bft} {ACQ} --identity-floor {params.floor} "
        "--suffix _v2 --detail-genes {params.genes} --card-json {input.card_json} > {log} 2>&1"


rule post_acquired_genes_v3:
    input:
        **_ACQ_IN,
        table4_v2=rules.post_table4_v2.output[0],
        script=f"{FMS}/acquired_genes_v3.py",
    output:
        [f"{ACQ}/acquired_v3_{n}.tsv" for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")],
    log:
        f"{PLOGS}/acquired_genes_v3.log",
    shell:
        "{FIRSTMS} {input.script} {O} {input.curation} {input.aliases} {input.bft} {input.table4_v2} {ACQ} "
        "--version v3 > {log} 2>&1"


rule post_acquired_v3_calls:
    input:
        **_ACQ_IN,
        card_json=CARD_JSON,
        animal_genes=rules.post_acquired_genes_v3.output[1],
        script=f"{FMS}/acquired_v3_calls.py",
    output:
        f"{ACQ}/acquired_v3_selected_calls.tsv",
    params:
        units=",".join(first_ms_constant("acquired_v3_calls.smk", "ACQ_V3_CALL_UNITS")),
    log:
        f"{PLOGS}/acquired_v3_calls.log",
    shell:
        "(set -e; export PATH=$PATH:$PWD/{POST}/bin; blastp -version; "
        "u=$(python -I {POST}/excluded_view.py present {input.animal_genes} {params.units} {ACQ}/units_rerun_v3_calls.tsv v3_calls); "
        "if [ -z \"$u\" ]; then python -I {POST}/readfree_view.py calls_header {input.script} {output}; "
        "else {FIRSTMS} {input.script} {O} {input.curation} "
        "{input.aliases} {input.bft} {input.card_json} {input.animal_genes} {output} --units $u; fi) > {log} 2>&1"


rule post_acquired_genes_v5:
    input:
        **_ACQ_IN,
        table4_v2=rules.post_table4_v2.output[0],
        script=f"{FMS}/acquired_genes_v3.py",
    output:
        [f"{ACQ}/acquired_v5_{n}.tsv" for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")],
    params:
        exclude=",".join(config["acquired_genes_v5"]["exclude"]),
    log:
        f"{PLOGS}/acquired_genes_v5.log",
    shell:
        "{FIRSTMS} {input.script} {O} {input.curation} {input.aliases} {input.bft} {input.table4_v2} {ACQ} "
        "--version v5 --exclude {params.exclude} > {log} 2>&1"


rule post_intrinsic_genes_card:
    """CARD intrinsic / species-intrinsic genes on the set's analysis bins (intrinsic_genes_card.py)."""
    input:
        curation=rules.post_megares_curation.output[0],
        aliases="config/card_aliases.tsv",
        card_json=CARD_JSON,
        contigs=rules.post_split.output.contigs,
        labels=rules.post_contig_domain.output.labels,
        bins=f"{O}/stage3m_binning/analysis/all/bins.tsv",
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        funcgen=rules.post_funcgen_tables.output.bins,
        script=f"{FMS}/intrinsic_genes_card.py",
    output:
        table=f"{O}/intrinsic_genes_card/intrinsic_genes_card.tsv",
        plain=f"{O}/intrinsic_genes_card/card_plain_genes.tsv",
    log:
        f"{PLOGS}/intrinsic_genes_card.log",
    shell:
        "{FIRSTMS} {input.script} {O} {input.curation} {input.aliases} {input.card_json} {output.table} {output.plain} "
        "{input.contigs} > {log} 2>&1"


rule post_resistance:
    """Patch 1 target: every table of the resistance categories for the set."""
    input:
        rules.post_resistome_curated.output,
        rules.post_level_comparison.output,
        rules.post_read_supported_acquired.output,
        rules.post_bins_na.output,
        rules.post_table4_v2.output,
        rules.post_card_acquired.output,
        rules.post_card_acquired_v2.output,
        rules.post_acquired_genes_v3.output,
        rules.post_acquired_v3_calls.output,
        rules.post_acquired_genes_v5.output,
        rules.post_intrinsic_genes_card.output,
        rules.post_megares_apply.output,

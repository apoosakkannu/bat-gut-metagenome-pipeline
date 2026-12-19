"""Patch 10c: the per-group bin tables of bin omes, function, roles, plant interaction and KEGG modules, and the
VirulenceFinder families, without the bins patch 10 leaves out (docs/csc/post/p10c_excluded_groups.md).

Patch 10 filters the per-bin rows of these steps; their per-host-group tables count bins and cannot be corrected
row by row. Here the steps are rerun with the first manuscript's scripts, unchanged, on patch 10b's filtered view of
the set (excluded_bins/view/O), in patch 1, 2 and 4's order:

  post_xc_fns                  excluded_view_10c.py fns: the function job's folder with eggNOG rows of the left-out
                               bins removed (funcgen_tables.py stops on an annotation of a bin it does not know)
  post_xc_funcgen_tables       funcgen_tables.py on the view's analysis bins -> funcgen tables + kegg_modules_by_host_group
  post_xc_bin_omes             bin_omes.py (both layers + merge) on the view's bins, refined_bins and contig labels, with
                               patch 10's row-filtered curated hits -> bin_omes + bin_omes_by_host_group
  post_xc_bin_roles            bin_roles.py -> bin_roles + bin_roles_by_host_group
  post_xc_bin_function_table   bin_function_table.py (both layers + merge) and bins_na.py -> bin_function_table +
                               bin_function_table_by_host_group
  post_xc_plant_interaction    plant_settings.py + plant_interaction_profile.py tables -> plant_interaction_*
  post_xc_vf_view              excluded_view_10c.py vf: VirulenceFinder hits without the left-out contigs
  post_xc_virulencefinder      virulencefinder_post.py families (its DIAMOND step included) -> virulencefinder_families
  post_xc_changes              every rerun table against the unfiltered one (view_changes_10c.tsv)

Everything is written under excluded_bins/view_10c/, outside the view (whose folders for these steps are symlinks
into the set) and outside the set. Same contract as patches 7 to 10b: new files only; nothing is screened, binned or
classified again and no existing output is rewritten. Like p10_*.smk this file sorts before p1_*.smk, so it names the
outputs of patches 1, 2 and 4 by path and reads their settings and rules only inside lambdas and shell commands.

Target: post_excluded_bins_10c. It includes post_excluded_bins_10b.
"""
XC = f"{XB}/view_10c"
XC_FG = f"{XC}/funcgen"
XC_BO = f"{XC}/bin_omes"
XC_BR = f"{XC}/bin_roles"
XC_BFT = f"{XC}/bin_function_table"
XC_PIP = f"{XC}/plant_interaction_profile"
XC_VF = f"{XC}/virulence_families"
XC_FG_OUT = {"bins": "funcgen_bins.tsv", "kos": "ko_counts.tsv", "modules": "kegg_modules.tsv",
             "matrix": "kegg_modules_matrix.tsv", "cog": "cog_categories.tsv", "cazy": "cazy_families.tsv",
             "groups": "kegg_modules_by_host_group.tsv"}
XC_PIP_OUT = ("families", "bins", "references", "reference_summary", "by_animal", "by_host", "flagged_bins", "columns")
XC_VIEW = f"{XBV}/view_filtered.tsv"        # patch 10b's view (rules.post_excluded_view)


localrules: post_xc_vf_view, post_xc_changes, post_excluded_bins_10c, post_excluded_bins_10c_groups


rule post_xc_fns:
    """The function job's set folder with the eggNOG rows of the left-out bins removed (excluded_view_10c.py fns)."""
    input:
        bins=rules.post_excluded_bins_list.output.bins,
        eggnog=f"{FNS}/eggnog/eggnog.annotations.tsv",
        sheet=SHEET,
        script=f"{POST}/excluded_view_10c.py",
    output:
        filtered=f"{XC}/function/fns_filtered.tsv",
        eggnog=f"{XC}/function/eggnog/eggnog.annotations.tsv",
    log:
        f"{PLOGS}/xc_fns.log",
    shell:
        "python -I {input.script} fns {FNS} {XB} {input.sheet} {XC}/function > {log} 2>&1"


rule post_xc_funcgen_tables:
    """funcgen_tables.py on the view's analysis bins and the filtered eggNOG table (the function job's tables are per
    bin; the left-out bins are simply not asked for)."""
    input:
        view=XC_VIEW,
        fns=rules.post_xc_fns.output.eggnog,
        gtdbtk=f"{FNS}/gtdbtk.summary.tsv",
        modules=f"{FNS}/kegg/module_completeness.tsv",
        script=f"{FMS}/funcgen_tables.py",
    output:
        **{k: f"{XC_FG}/{v}" for k, v in XC_FG_OUT.items()},
    params:
        fg=json.dumps({"module_complete_min": config["funcgen"]["module_complete_min"],
                       "group_qualities": config["funcgen"]["group_qualities"]}, separators=(",", ":")),
    log:
        f"{PLOGS}/xc_funcgen_tables.log",
    shell:
        "python -I {input.script} {V}/stage3m_binning/analysis/all/bins.tsv {input.gtdbtk} {input.modules} "
        "'{params.fg}' {XC}/function {output.bins} {output.kos} {output.modules} {output.matrix} {output.cog} {output.cazy} "
        "{output.groups} > {log} 2>&1"


rule post_xc_bin_omes:
    """bin_omes.py on the view, both layers (every contig / bacteria-only contigs) and the merge, as patch 1."""
    input:
        view=XC_VIEW,
        hits=f"{XBF}/resistome_curated/hits.tsv",          # patch 10's row filter: contig hits of left-out contigs gone
        lens=lambda wc: [lens_layer(l, n) for l in ("all", "bacteria_only")
                         for n in ("virulence_lens_by_bin.tsv", "virulence_lens_contigs.tsv")],
        contigs=expand(f"{V}/stage3c_assembly_{{g}}/hits_card_internal.tsv", g=GROUPS),
        script=f"{FMS}/bin_omes.py",
        merge=f"{FMS}/bacteria_only_merge.py",
    output:
        bins=f"{XC_BO}/bin_omes.tsv",
        groups=f"{XC_BO}/bin_omes_by_host_group.tsv",
        changes=f"{XC_BO}/bacteria_only_changes.tsv",
        all_bins=f"{XC_BO}/.layers/all/bin_omes.tsv",
        bo_bins=f"{XC_BO}/.layers/bacteria_only/bin_omes.tsv",
    params:
        runs=" ".join(BIN_SAMPLES),
        settings=lambda wc: json.dumps({"lens_filter": VL["lens_filter"]}, separators=(",", ":")),
        lens_all=lambda wc: os.path.dirname(lens_layer("all", "x")),
        lens_bo=lambda wc: os.path.dirname(lens_layer("bacteria_only", "x")),
        layers=f"{XC_BO}/.layers",
    log:
        f"{PLOGS}/xc_bin_omes.log",
    shell:
        "(set -e; L={params.layers}; mkdir -p $L/all $L/bacteria_only; printf '%s\\n' {params.runs} > {XC_BO}/bin_omes.runs; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd=none; lens={params.lens_all}; "
        "  else cd={V}/contig_domain/contig_domain_labels.tsv.gz; lens={params.lens_bo}; fi; "
        "  {FIRSTMS_V} {input.script} {V}/stage3m_binning/analysis/all/bins.tsv {V}/stage3m_binning/analysis {S3C}/runs "
        "    {input.hits} $lens/virulence_lens_by_bin.tsv $lens/virulence_lens_contigs.tsv '{params.settings}' "
        "    {XC_BO}/bin_omes.runs $L/$layer $cd {input.contigs}; "
        "done; "
        "for spec in bin_omes.tsv:run_accession,bin bin_omes_by_host_group.tsv:host_group; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {XC_BO}/$name $L/changes.$name; "
        "done; head -1 $L/changes.bin_omes.tsv > {output.changes}; tail -q -n +2 $L/changes.*.tsv >> {output.changes}) "
        "> {log} 2>&1"


rule post_xc_bin_roles:
    input:
        bins=rules.post_xc_funcgen_tables.output.bins,
        kos=rules.post_xc_funcgen_tables.output.kos,
        modules=rules.post_xc_funcgen_tables.output.modules,
        cazy=rules.post_xc_funcgen_tables.output.cazy,
        omes=rules.post_xc_bin_omes.output.bins,
        script=f"{FMS}/bin_roles.py",
    output:
        bins=f"{XC_BR}/bin_roles.tsv",
        groups=f"{XC_BR}/bin_roles_by_host_group.tsv",
    params:
        settings=json.dumps(config["bin_roles"], separators=(",", ":")),
    log:
        f"{PLOGS}/xc_bin_roles.log",
    shell:
        "{FIRSTMS_V} {input.script} {input.bins} {input.kos} {input.modules} {input.cazy} {input.omes} "
        "'{params.settings}' {output.bins} {output.groups} > {log} 2>&1"


rule post_xc_bin_function_table:
    """bin_function_table.py (both layers + merge) and bins_na.py, as patch 1 and 2. The per-bin domain call
    (bin_domain_check.tsv) is the set's: one row per bin, read by bin."""
    input:
        catalogue=config["bin_function_table"]["catalogue"],
        bins=rules.post_xc_funcgen_tables.output.bins,
        kos=rules.post_xc_funcgen_tables.output.kos,
        modules=rules.post_xc_funcgen_tables.output.modules,
        cazy=rules.post_xc_funcgen_tables.output.cazy,
        omes=[rules.post_xc_bin_omes.output.all_bins, rules.post_xc_bin_omes.output.bo_bins],
        omes_merged=rules.post_xc_bin_omes.output.bins,
        roles=rules.post_xc_bin_roles.output.bins,
        domain=f"{O}/bin_domain_check/bin_domain_check.tsv",
        script=f"{FMS}/bin_function_table.py",
        merge=f"{FMS}/bacteria_only_merge.py",
        na_script=f"{POST}/bins_na.py",
    output:
        bft=f"{XC_BFT}/bin_function_table.tsv",
        groups=f"{XC_BFT}/bin_function_table_by_host_group.tsv",
        omes=f"{XC_BFT}/bin_omes_for_tables.tsv",
        na=f"{XC_BFT}/csc_not_computed.tsv",
        excluded=f"{XC_BFT}/bin_function_table_excluded.tsv",
        shortlist=f"{XC_BFT}/bin_function_table_shortlist.tsv",
        changes=f"{XC_BFT}/bacteria_only_changes.tsv",
    params:
        settings=json.dumps(config["bin_function_table"], separators=(",", ":")),
        layers=f"{XC_BFT}/.layers",
        raw=f"{XC_BFT}/.raw",
        real=lambda wc: int(bool(globals().get("POST_LENS_READY"))),
    log:
        f"{PLOGS}/xc_bin_function_table.log",
    shell:
        "(set -e; L={params.layers}; mkdir -p $L/all $L/bacteria_only {params.raw}; "
        "for layer in all bacteria_only; do "
        "  {FIRSTMS_V} {input.script} {input.catalogue} {input.bins} {input.kos} {input.modules} {input.cazy} "
        "    {XC_BO}/.layers/$layer/bin_omes.tsv {input.roles} {input.domain} '{params.settings}' "
        "    $L/$layer/bin_function_table.tsv $L/$layer/bin_function_table_excluded.tsv "
        "    $L/$layer/bin_function_table_by_host_group.tsv $L/$layer/bin_function_table_shortlist.tsv; "
        "done; "
        "for spec in bin_function_table.tsv:bin_id bin_function_table_by_host_group.tsv:host_group; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {params.raw}/$name $L/changes.$name; "
        "done; "
        "cp $L/all/bin_function_table_excluded.tsv {output.excluded}; cp $L/all/bin_function_table_shortlist.tsv {output.shortlist}; "
        "head -1 $L/changes.bin_function_table.tsv > {output.changes}; tail -q -n +2 $L/changes.*.tsv >> {output.changes}; "
        "python -I {input.na_script} {params.real} {input.omes_merged} {params.raw}/bin_function_table.tsv "
        "  {params.raw}/bin_function_table_by_host_group.tsv {output.omes} {output.bft} {output.groups} {output.na}) "
        "> {log} 2>&1"


rule post_xc_plant_interaction:
    """plant_interaction_profile.py tables on the rerun bin function table, as patch 4."""
    input:
        bft=rules.post_xc_bin_function_table.output.bft,
        annotations=f"{FNS}/eggnog/eggnog.annotations.tsv",
        sheet=f"{O}/sheet.tsv",
        context=f"{V}/context.json",
        references="resources/csc_post/plant_interaction/plant_interaction_reference_proteins.tsv",
        ref_annotations="resources/csc_post/plant_interaction/references.emapper.matched.tsv.gz",
        settings_script=f"{POST}/plant_settings.py",
        script=f"{FMS}/plant_interaction_profile.py",
    output:
        **{n: f"{XC_PIP}/plant_interaction_{n}.tsv" for n in XC_PIP_OUT},
        summary=f"{XC_PIP}/plant_interaction_profile.json",
    params:
        base=lambda wc: dict(PIPC),
        work=f"{XC_PIP}/work",
    log:
        f"{PLOGS}/xc_plant_interaction_profile.log",
    run:
        os.makedirs(params.work, exist_ok=True)
        json.dump(params.base, open(f"{params.work}/base.json", "w"), separators=(",", ":"))
        shell("(set -e; W={params.work}; zcat {input.ref_annotations} > $W/references.emapper.annotations; "
              "python -I {input.settings_script} $W/base.json {input.bft} {input.annotations} {input.sheet} "
              "{input.context} $W/samples.tsv $W/settings.json; "
              "{FIRSTMS_V} {input.script} tables @$W/settings.json $W/references.emapper.annotations {input.references} "
              "{XC_PIP}; rm $W/references.emapper.annotations) > {log} 2>&1")


rule post_xc_vf_view:
    """The VirulenceFinder hits of the screens without the left-out contigs (excluded_view_10c.py vf)."""
    input:
        view=XC_VIEW,
        excluded=rules.post_excluded_bins_list.output.contigs,
        sheet=SHEET,
        script=f"{POST}/excluded_view_10c.py",
    output:
        f"{XC}/stage3f/vf_filtered.tsv",
    log:
        f"{PLOGS}/xc_vf_view.log",
    shell:
        "python -I {input.script} vf {VS3F} {XB} {input.sheet} {XC}/stage3f > {log} 2>&1"


rule post_xc_virulencefinder:
    """virulencefinder_post.py families on the filtered hits, with the set's family references and clusters: the
    DIAMOND step (VirulenceFinder references against the family references) is rerun as it is part of the step."""
    input:
        view=rules.post_xc_vf_view.output[0],
        refs=f"{O}/virulence_families/references.faa",
        clusters=f"{O}/virulence_families/clusters.tsv",
        vfdb=lambda wc: VF_DB,
        sheet=f"{O}/sheet.tsv",
        labels=f"{V}/contig_domain/contig_domain_labels.tsv.gz",
        script=f"{POST}/virulencefinder_post.py",
    output:
        refs=f"{XC_VF}/virulencefinder_reference_families.tsv",
        families=f"{XC_VF}/virulencefinder_families.tsv",
    params:
        runs=" ".join(SAMPLES),
    threads: 4
    log:
        f"{PLOGS}/xc_virulencefinder_families.log",
    benchmark:
        f"{PLOGS}/xc_virulencefinder_families.benchmark.tsv"
    shell:
        "(set -e; mkdir -p {XC_VF}; printf '%s\\n' {params.runs} > {XC_VF}/virulencefinder.runs; "
        "python -I {input.script} families {input.refs} {input.clusters} {input.vfdb} {XC}/stage3f "
        "{XC_VF}/virulencefinder.runs {input.sheet} {input.labels} $(command -v diamond) {threads} {XC_VF}) > {log} 2>&1"


XC_COMPARE = (
    [(f"funcgen/{v}", f"{O}/funcgen/{v}", f"{XC_FG}/{v}") for v in XC_FG_OUT.values()]
    + [(f"bin_omes/{n}", f"{O}/bin_omes/{n}", f"{XC_BO}/{n}") for n in ("bin_omes.tsv", "bin_omes_by_host_group.tsv")]
    + [(f"bin_roles/{n}", f"{O}/bin_roles/{n}", f"{XC_BR}/{n}") for n in ("bin_roles.tsv", "bin_roles_by_host_group.tsv")]
    + [(f"bin_function_table/{n}", f"{O}/bin_function_table/{n}", f"{XC_BFT}/{n}")
       for n in ("bin_function_table.tsv", "bin_function_table_by_host_group.tsv", "bin_function_table_excluded.tsv",
                 "bin_function_table_shortlist.tsv")]
    + [(f"plant_interaction_profile/plant_interaction_{n}.tsv", f"{O}/plant_interaction_profile/plant_interaction_{n}.tsv",
        f"{XC_PIP}/plant_interaction_{n}.tsv") for n in XC_PIP_OUT]
    + [(f"virulence_families/{n}", f"{O}/virulence_families/{n}", f"{XC_VF}/{n}")
       for n in ("virulencefinder_families.tsv", "virulencefinder_reference_families.tsv")]
    # the self-check: patch 10b's row-filtered bin function table against the rerun one (must be identical)
    + [("bin_function_table/bin_function_table.tsv (patch 10b row filter vs rerun)",
        f"{V}/bin_function_table/bin_function_table.tsv", f"{XC_BFT}/bin_function_table.tsv")])


rule post_xc_changes:
    """Every rerun table against the unfiltered one (excluded_view_10c.py compare)."""
    input:
        rerun=[b for _t, _a, b in XC_COMPARE],
        script=f"{POST}/excluded_view_10c.py",
    output:
        pairs=f"{XC}/compare_pairs.tsv",
        changes=f"{XB}/view_changes_10c.tsv",
    run:
        with open(output.pairs, "w") as h:
            for t, a, b in XC_COMPARE:
                h.write(f"{t}\t{a}\t{b}\n")
        shell("python -I {input.script} compare {output.pairs} {output.changes}")


rule post_excluded_bins_10c_groups:
    """Patch 10c's own tables only: patch 10's list and row filters, the view, and the reruns of this file. It does not
    run patch 10b's reruns (several of which read read-level tables, see the docs)."""
    input:
        rules.post_xc_changes.output,
        rules.post_xc_plant_interaction.output,
        rules.post_xc_virulencefinder.output,


rule post_excluded_bins_10c:
    """Patch 10c target: patch 10b's target, the per-group bin tables and the VirulenceFinder families on the view."""
    input:
        rules.post_excluded_bins_10b.input,
        rules.post_excluded_bins_10c_groups.input,

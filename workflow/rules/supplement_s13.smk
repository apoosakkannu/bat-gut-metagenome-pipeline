"""Supplementary Table S13, genome-level checks of the binned pathogen groups, target `supplement_s13`.

One workbook from the result tables the nine checks already wrote (escherichia_check with escherichia_pathotype and
escherichia_genome_sizes, campylobacter_check, vibrio_check with vibrio_typing and vibrio_markers, bartonella_check,
chlamydia_check, rickettsia_check, streptococcus_check, enterococcus_check, opportunist_check) and their reference
panel configs: sheets panels, ANI, trees, typing, markers and genome sizes, plus the Newick trees as text files in a
folder. Nothing is recomputed. The inputs are paths, not rules.<rule>.output, so `--allowed-rules supplement_s13`
reads the checks as they stand.

The file names carry the short hash of the last commit of this rule and its script, so a workbook names the code
that built it. With uncommitted edits to either file the tag is `uncommitted`. Settings `supplement_s13:` in
config/config.yaml; README docs/supplement_s13/README.md.
"""

import json
import subprocess

SUP13 = config["supplement_s13"]
SUP13W = f"{workflow.basedir}/../supplement"
SUP13_CODE = [f"{workflow.basedir}/rules/supplement_s13.smk", f"{workflow.basedir}/scripts/supplement_s13.py"]


def s13_tag():
    repo = f"{workflow.basedir}/.."
    git = ["git", "-C", repo]
    sha = subprocess.run(git + ["log", "-1", "--format=%h", "--abbrev=7", "--"] + SUP13_CODE,
                         capture_output=True, text=True).stdout.strip()
    if not sha:
        return "uncommitted"
    # Blob hashes of the working files against HEAD's, not `git status`/`git diff HEAD`: those go through the
    # clone's shared index, which lags HEAD after commit-tree commits and then reports these files as changed.
    for path in SUP13_CODE:
        rel = os.path.relpath(path, repo)
        head = subprocess.run(git + ["rev-parse", f"HEAD:{rel}"], capture_output=True, text=True).stdout.strip()
        work = subprocess.run(git + ["hash-object", path], capture_output=True, text=True).stdout.strip()
        if not head or head != work:
            return "uncommitted"
    return sha


SUP13_TAG = s13_tag()


def s13_files():
    """Every table the workbook reads, keyed `<check>.<table>`; the script reads them through this map."""
    f = {}
    for c in SUP13["checks"]:
        name = c["name"]
        for i, panel in enumerate(c["panels"]):
            f[f"{name}.panel{i}"] = panel
        if c["layout"] == "standard":
            d = f"{RESULTS}/{name}_check"
            for t in ("ani_long", "tree_tips", "tree_summary", "bins_selected", "ref_meta"):
                f[f"{name}.{t}"] = f"{d}/{t}.tsv"
            f[f"{name}.tree"] = f"{d}/core_gene_tree.nwk"
    ec, ep = f"{RESULTS}/escherichia_check", f"{RESULTS}/escherichia_pathotype"
    f.update({
        "escherichia.check_bins": f"{ec}/bins_selected.tsv",
        "escherichia.check_ref_meta": f"{ec}/ref_meta.tsv",
        "escherichia.check_skani": f"{ec}/skani.tsv",
        "escherichia.check_mlst": f"{ec}/mlst.tsv",
        "escherichia.check_phylogroup": f"{ec}/phylogroup.tsv",
        "escherichia.check_genes": f"{ec}/escherichia_check_genes_long.tsv",
        "escherichia.pathotype_ani": f"{ep}/ani.tsv",
        "escherichia.pathotype_table": f"{ep}/escherichia_pathotype.tsv",
        "escherichia.pathotype_genomes": f"{ep}/genomes.tsv",
        "escherichia.pathotype_serotype": f"{ep}/serotype.tsv",
        "escherichia.pathotype_intimin": f"{ep}/intimin.tsv",
        "escherichia.pathotype_markers": f"{ep}/escherichia_pathotype_markers_long.tsv",
        "escherichia.tree": f"{ep}/core_gene_tree.nwk",
        "escherichia.genome_sizes": f"{RESULTS}/escherichia_genome_sizes/genome_sizes.tsv",
        "campylobacter.mlst": f"{RESULTS}/campylobacter_check/mlst.tsv",
        "campylobacter.mlst_panel": f"{RESULTS}/campylobacter_check/mlst_panel.tsv",
        "campylobacter.markers_long": f"{RESULTS}/campylobacter_check/markers_long.tsv",
        "campylobacter.amr": f"{RESULTS}/campylobacter_check/amr.tsv",
        "vibrio.typing_mlst": f"{RESULTS}/vibrio_typing/mlst.tsv",
        "vibrio.typing_summary": f"{RESULTS}/vibrio_typing/typing_summary.tsv",
        "vibrio.marker_calls": f"{RESULTS}/vibrio_markers/marker_calls.tsv",
        "vibrio.marker_summary": f"{RESULTS}/vibrio_markers/marker_summary.tsv",
    })
    return f


SUP13_FILES = s13_files()


rule supplement_s13:
    """S13 workbook and tree folder (supplement_s13.py)."""
    input:
        tables=sorted(SUP13_FILES.values()),
        script=f"{workflow.basedir}/scripts/supplement_s13.py",
    output:
        xlsx=f"{SUP13W}/S13_genome_checks_{SUP13_TAG}.xlsx",
        trees=directory(f"{SUP13W}/S13_trees_{SUP13_TAG}"),
    params:
        # Through a file, never the shell: the settings carry apostrophes and the map is long.
        settings=lambda wc: json.dumps({"tag": SUP13_TAG, "checks": SUP13["checks"], "files": SUP13_FILES},
                                       separators=(",", ":")),
        settings_json=f"{RESULTS}/supplement/s13_settings.json",
    log:
        f"{LOGS}/supplement/s13.log",
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} {params.settings_json} {output.xlsx} {output.trees} > {log} 2>&1")

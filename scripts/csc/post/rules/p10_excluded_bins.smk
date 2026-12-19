"""Patch 10: the bins patch 9's rules leave out, and their contigs, out of the whole second paper
(docs/csc/post/p10_excluded_bins.md).

  post_excluded_bins_list      excluded_bins.tsv, excluded_taxa.tsv, excluded_contigs.tsv.gz,
                               bins_before_after.tsv, duplicate_bins.tsv, unbinned_excluded_taxa.tsv
  post_excluded_bins_filter    one filtered copy per table of config/csc/post/excluded_bins_tables.tsv
  post_excluded_bins_*         the bin-level aggregates rerun on the filtered tables: Table 3, Tables 4-5, S5a-d
                               and patch 8's pathogen and pathotype tables, with the first manuscript's / patch 8's
                               scripts unchanged
  post_excluded_bins_paper     every numbered table of patches 6, 9 and 10 in one folder, filtered where a
                               filtered version exists; captions.tsv says which version each file is

Same contract as patches 7 to 9: new files only. Nothing is binned, assembled, classified or screened again, no
sample, screens, function, GTDB-Tk or tables job is run, changed or read by this file's rules beyond its finished
outputs, and no existing output is rewritten: every unfiltered table stays where it is, so each number can be traced
to either version. Everything is written under results/public_bats_csc/post/<set>/excluded_bins/.

This file sorts before p1_*.smk (scripts/csc/Snakefile_post includes rules/*.smk alphabetically), so it refers to
the other patches' outputs by path, never through `rules.` or their path variables, and reads their settings
(PATHOGEN_EXT_SETTINGS, PATHOTYPE_SETTINGS, POST_TOOLS) only inside rules, when every file is included.

Target: post_excluded_bins.
"""
import re

XB = f"{O}/excluded_bins"
XBF = f"{XB}/filtered"
XBW = f"{XB}/paper/work"
XB_TABLES = "config/csc/post/excluded_bins_tables.tsv"
NUMBERING_P10 = "config/csc/post/paper_numbering_patch10.tsv"

# audit_genera: also leave out a reagent-contaminant genus that is a row of neither taxon list when its carriers
# meet rule A (patch 9's reagent_contaminant_genera.tsv, is_target = no, would_be_left_out = yes). Bradyrhizobium is
# such a genus, but switched on this takes every genus of that kind, not Bradyrhizobium alone. Off: target rows only,
# the decided scope. Rule C and the diet groups follow patch 9's settings (PATHOGEN_EXT_SETTINGS).
EXCLUDED_BINS_SETTINGS = {"audit_genera": False}

with open(XB_TABLES, newline="") as _h:
    XB_ROWS = [r for r in csv.DictReader((line for line in _h if not line.startswith("#")), delimiter="\t")]
XB_BY_TABLE = {r["table"]: r for r in XB_ROWS}
XB_TABLES_DIR = f"{R}/{P['tables_dir']}/{SET}"


def xb_source(table):
    """The unfiltered table: tables/<file> is the tables job's folder of the set, anything else is under post/<set>/."""
    return f"{XB_TABLES_DIR}/{table[len('tables/'):]}" if table.startswith("tables/") else f"{O}/{table}"


def xb_present(row):
    """Is the source made in this workflow (its rule is included) or, for the tables job, on disk?"""
    if row["produced_by"] == "tables_job":
        return os.path.exists(xb_source(row["table"]))
    return hasattr(rules, row["produced_by"])


def xb_filtered(wildcards=None):
    return [f"{XBF}/{r['table']}" for r in XB_ROWS if xb_present(r)]


localrules: post_excluded_bins_paper, post_excluded_bins, post_excluded_bins_coverage


rule post_excluded_bins_list:
    """The bins and contigs left out, from patch 9's excluded and audit tables (excluded_bins.py build)."""
    input:
        base="config/csc/post/pathogen_taxa_second_paper.tsv",
        extension="config/csc/post/pathogen_taxa_second_paper_extension.tsv",
        side_only="config/csc/post/group_genus_pathogen_side_only.tsv",
        rule_b="config/csc/post/rule_b_non_pathogen_species.tsv",
        excluded=f"{O}/pathogens_extended/pathogen_taxa_excluded.tsv",
        audit=f"{O}/pathogens_extended/reagent_contaminant_genera.tsv",
        s4=f"{O}/paper/work/S4_bins.tsv",
        sheet=SHEET,
        kraken=expand(f"{S3C}/runs/{{s}}/kraken2/contigs.tsv.gz", s=SAMPLES),
        script=f"{POST}/excluded_bins.py",
        p9=f"{POST}/pathogen_extended.py",
    output:
        bins=f"{XB}/excluded_bins.tsv",
        taxa=f"{XB}/excluded_taxa.tsv",
        contigs=f"{XB}/excluded_contigs.tsv.gz",
        before_after=f"{XB}/bins_before_after.tsv",
        duplicates=f"{XB}/duplicate_bins.tsv",
        unbinned=f"{XB}/unbinned_excluded_taxa.tsv",
        summary=f"{XB}/excluded_bins_summary.json",
    params:
        settings=lambda wc: json.dumps({**PATHOGEN_EXT_SETTINGS, **EXCLUDED_BINS_SETTINGS}, separators=(",", ":")),
        runs=" ".join(SAMPLES),
    log:
        f"{PLOGS}/excluded_bins_list.log",
    benchmark:
        f"{PLOGS}/excluded_bins_list.benchmark.tsv"
    shell:
        "(set -e; mkdir -p {XB}; printf '%s\\n' {params.runs} > {XB}/samples.txt; "
        "python -I {input.script} build {input.base} {input.extension} {input.side_only} {input.rule_b} "
        "{input.excluded} {input.audit} {input.s4} {input.sheet} '{params.settings}' {PB} {XB}/samples.txt "
        "{S3C}/runs {XB}) > {log} 2>&1"


rule post_excluded_bins_filter:
    """One table without the left-out bins, contigs or targets (excluded_bins.py filter / kraken_profile)."""
    input:
        source=lambda wc: xb_source(wc.table),
        bins=rules.post_excluded_bins_list.output.bins,
        contigs=rules.post_excluded_bins_list.output.contigs,
        taxa=rules.post_excluded_bins_list.output.taxa,
        sheet=SHEET,
        script=f"{POST}/excluded_bins.py",
    output:
        f"{XBF}/{{table}}",
    wildcard_constraints:
        table="|".join(re.escape(r["table"]) for r in XB_ROWS),
    params:
        kind=lambda wc: XB_BY_TABLE[wc.table]["kind"],
        columns=lambda wc: XB_BY_TABLE[wc.table]["columns"],
    log:
        f"{PLOGS}/excluded_bins_filter/{{table}}.log",
    shell:
        "if [ {params.kind} = kraken_profile ]; then "
        "python -I {input.script} kraken_profile {input.source} {XB} {input.sheet} {PB} {output} > {log} 2>&1; "
        "else python -I {input.script} filter {params.kind} '{params.columns}' {input.source} {XB} {input.sheet} "
        "{output} > {log} 2>&1; fi"


rule post_excluded_bins_coverage:
    """Which listed tables were filtered and which were skipped because their patch is not in the workflow."""
    input:
        xb_filtered,
    output:
        f"{XBF}/coverage.tsv",
    run:
        with open(output[0], "w", newline="") as h:
            w = csv.writer(h, delimiter="\t", lineterminator="\n")
            w.writerow(["table", "kind", "produced_by", "state", "rows", "left_out", "kept"])
            for r in XB_ROWS:
                n = ["", "", ""]
                log_tsv = f"{XBF}/{r['table']}.filter.tsv"
                if os.path.exists(log_tsv):
                    n = open(log_tsv).read().splitlines()[1].split("\t")[2:5]
                w.writerow([r["table"], r["kind"], r["produced_by"],
                            "filtered" if xb_present(r) else "skipped: source not in this workflow", *n])


# ---- the bin-level aggregates, rerun on the filtered tables (same scripts and settings as patches 6 and 8) -----
rule post_excluded_bins_table3:
    input:
        s4=f"{XBF}/paper/work/S4_bins.tsv",
        s3c=f"{XBF}/paper/work/S3c_bin_gtdb.tsv",
        script=f"{FMS}/make_table3.py",
    output:
        f"{XBW}/table3_bin_taxonomy.tsv",
    log:
        f"{PLOGS}/excluded_bins_table3.log",
    shell:
        "({POST_TOOLS}; n=$(awk -F'\\t' 'NR==1{{for(i=1;i<=NF;i++){{if($i==\"analysis_set\")a=i; if($i==\"bacterial\")b=i}}}} "
        "NR>1 && $a==\"yes\" && $b==\"yes\"' {input.s4} | wc -l); "
        "treeplot_python -I {POST}/firstms.py {O}/context.json {input.script} {input.s4} {input.s3c} {output} $n) > {log} 2>&1"


rule post_excluded_bins_function_summary:
    input:
        bft=f"{XBF}/bin_function_table/bin_function_table.tsv",
        script=f"{FMS}/make_function_summary.py",
    output:
        f"{XBW}/function_summary.tsv",
    log:
        f"{PLOGS}/excluded_bins_function_summary.log",
    shell:
        "n=$(($(wc -l < {input.bft}) - 1)); {FIRSTMS} {input.script} {input.bft} {output} $n > {log} 2>&1"


rule post_excluded_bins_function_genera:
    input:
        bft=f"{XBF}/bin_function_table/bin_function_table.tsv",
        script=f"{FMS}/make_function_genera.py",
    output:
        f"{XBW}/function_genera.tsv",
    log:
        f"{PLOGS}/excluded_bins_function_genera.log",
    shell:
        "{FIRSTMS} {input.script} {input.bft} {output} > {log} 2>&1"


rule post_excluded_bins_s5:
    input:
        bft=f"{XBF}/bin_function_table/bin_function_table.tsv",
        kos=f"{XBF}/funcgen/ko_counts.tsv",
        cazy=f"{XBF}/funcgen/cazy_families.tsv",
        eggnog=f"{FNS}/eggnog/eggnog.annotations.tsv",
        catalogue=config["bin_function_table"]["catalogue"],
        script=f"{FMS}/supplement_s5.py",
    output:
        s5a=f"{XBW}/S5a_bin_function.tsv",
        s5b=f"{XBW}/S5b_function_catalogue.tsv",
        s5c=f"{XBW}/S5c_ko_matrix.tsv.gz",
        s5d=f"{XBW}/S5d_cazy_matrix.tsv",
        columns=f"{XBW}/S5_columns.tsv",
    log:
        f"{PLOGS}/excluded_bins_s5.log",
    run:
        with open(input.bft) as h:
            n = sum(1 for _ in h) - 1
        s = {**config["supplement_s5"], "expected_bins": n, "function_table": input.bft, "ko_counts": input.kos,
             "cazy_families": input.cazy, "eggnog": input.eggnog, "catalogue": input.catalogue,
             "starch_families": config["bin_roles"]["starch_families"]}
        os.makedirs(XBW, exist_ok=True)
        json.dump(s, open(f"{XBW}/s5_settings.json", "w"), separators=(",", ":"))
        shell("{FIRSTMS} {input.script} @{XBW}/s5_settings.json {output.s5a} {output.s5b} {output.s5c} {output.s5d} "
              "{output.columns} > {log} 2>&1")


rule post_excluded_bins_pathogen_bins:
    """Patch 8's pathogen list on the filtered S4 (pathogen_bins.py)."""
    input:
        s4=f"{XBF}/paper/work/S4_bins.tsv",
        taxa="config/csc/post/pathogen_taxa_second_paper.tsv",
        script=f"{POST}/pathogen_bins.py",
    output:
        bins=f"{XB}/rerun/pathogens/pathogen_bins.tsv",
        taxa=f"{XB}/rerun/pathogens/pathogen_taxa_bins.tsv",
        excluded=f"{XB}/rerun/pathogens/pathogen_bins_excluded.tsv",
    log:
        f"{PLOGS}/excluded_bins_pathogen_bins.log",
    shell:
        "python -I {input.script} {input.taxa} {input.s4} {XB}/rerun/pathogens > {log} 2>&1"


rule post_excluded_bins_pathotype:
    """Patch 8's bin virulence genes and pathotype call on the filtered contig calls and S4 (pathotype.py)."""
    input:
        contigs=f"{XBF}/virulence_merged/virulence_merged_contigs.tsv",
        s4=f"{XBF}/paper/work/S4_bins.tsv",
        markers="config/csc/post/pathotype_markers.tsv",
        script=f"{POST}/pathotype.py",
    output:
        genes=f"{XB}/rerun/pathotype/virulence_bin_genes.tsv",
        summary=f"{XB}/rerun/pathotype/virulence_bin_gene_summary.tsv",
        bins=f"{XB}/rerun/pathotype/pathotype_bins.tsv",
        other=f"{XB}/rerun/pathotype/pathotype_markers_other_bins.tsv",
        samples=f"{XB}/rerun/pathotype/pathotype_samples.tsv",
    params:
        settings=lambda wc: json.dumps(PATHOTYPE_SETTINGS, separators=(",", ":")),
    log:
        f"{PLOGS}/excluded_bins_pathotype.log",
    shell:
        "python -I {input.script} {input.contigs} {input.markers} {input.s4} '{params.settings}' {XB}/rerun/pathotype "
        "> {log} 2>&1"


# ---- the numbered tables, filtered where a filtered version exists ----------------------------------------------
XB_RERUN = ["table3_bin_taxonomy.tsv", "function_summary.tsv", "function_genera.tsv", "S5a_bin_function.tsv",
            "S5b_function_catalogue.tsv", "S5c_ko_matrix.tsv.gz", "S5d_cazy_matrix.tsv"]


def xb_numbered():
    """(numbering row, source path, version) for every numbered table of patches 6, 9 and 10."""
    out = []
    filtered = {r["table"] for r in XB_ROWS if xb_present(r)}
    for path, folder, kind in (("config/csc/post/paper_numbering.tsv", "paper/work", "p6"),
                               ("config/csc/post/paper_numbering_patch9.tsv", "pathogens_extended", "p9"),
                               (NUMBERING_P10, "", "p10")):
        with open(path, newline="") as h:
            for r in csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"):
                rel = f"{folder}/{r['source']}"
                if kind == "p10":
                    out.append((r, f"{XB}/{r['source']}", "new in patch 10"))
                elif kind == "p6" and r["source"] in XB_RERUN:
                    out.append((r, f"{XBW}/{r['source']}", "rerun on the filtered tables"))
                elif rel in filtered:
                    out.append((r, f"{XBF}/{rel}", "filtered"))
                else:
                    out.append((r, f"{O}/{rel}", "unchanged (docs/csc/post/p10_excluded_bins.md says why)"))
    return out


rule post_excluded_bins_paper:
    """Patches 6, 9 and 10's numbered tables in excluded_bins/paper/, each from its filtered version when one
    exists; captions.tsv has a `version` column."""
    input:
        numbering=["config/csc/post/paper_numbering.tsv", "config/csc/post/paper_numbering_patch9.tsv", NUMBERING_P10],
        files=lambda wc: [src for _r, src, _v in xb_numbered()],
    output:
        captions=f"{XB}/paper/captions.tsv",
    log:
        f"{PLOGS}/excluded_bins_paper.log",
    run:
        import shutil
        caps = []
        for r, src, version in xb_numbered():
            ext = ".tsv.gz" if src.endswith(".tsv.gz") else ".tsv"
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}{ext}", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}{ext}"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            shutil.copyfile(src, f"{XB}/paper/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src, "version": version})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
        print(f"{len(caps)} numbered tables -> {XB}/paper", file=open(log[0], "w"))


rule post_excluded_bins:
    """Patch 10 target: the excluded list, the filtered tables, the reruns and the numbered folder."""
    input:
        rules.post_excluded_bins_list.output,
        xb_filtered,
        rules.post_excluded_bins_coverage.output,
        rules.post_excluded_bins_table3.output,
        rules.post_excluded_bins_function_summary.output,
        rules.post_excluded_bins_function_genera.output,
        rules.post_excluded_bins_s5.output,
        rules.post_excluded_bins_pathogen_bins.output,
        rules.post_excluded_bins_pathotype.output,
        rules.post_excluded_bins_paper.output,

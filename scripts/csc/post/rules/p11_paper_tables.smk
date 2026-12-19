"""Patch 11: tables the second paper's Results and Methods cite that no earlier patch numbers (Anbu, 2026-12-14).

  post_paper_lens_11       S14g / S14h: the virulence host lens per bin and per diet group, on the analysed
                           bacterial bins (S4 analysis_set = yes and bacterial = yes) without patch 10's left-out
                           bins; fruit and nectar merged as plant (scripts/csc/post/paper_tables_11.py lens)
  post_paper_flag_11       S14i: the bin flag's genus list per lens with min_diagnostic_hits and the reference length
                           cut (virulence_lens settings of config/config.yaml)
  post_paper_methods_11    S18a-e: the studies, every run left out (batch checks D to J and config/csc/left_out_runs.tsv),
                           software (config/csc/tool_modules.tsv + config/csc/post/methods_software_11.tsv), host
                           genomes (docs/csc/host_genomes.tsv) and the species with their diet
  post_paper_tables_11     target: every row of config/csc/post/paper_numbering_patch11.tsv copied to
                           post/<set>/paper_11/<file name> with paper_11/captions.tsv. Rows whose source starts with
                           config/ are repository files; the others are under post/<set>/.

Sources that earlier patches already build and that this target only numbers: the species-to-lens table
(stage3f_virulence_lens/virulence_species_lens.tsv, patch 2: the first manuscript's table plus
config/csc/post/virulence_species_lens_review.tsv), the bin tree's call-outs (patch 10d's pruned tree) and
config/megares_curation.tsv. This file sorts before p1_ to p9_ in Snakefile_post's include, so it names their outputs
by path. New files only: nothing is rebuilt and no existing output is rewritten.
"""
P11 = f"{O}/paper_11"
P11_WORK = f"{P11}/work"
NUMBERING_P11 = "config/csc/post/paper_numbering_patch11.tsv"
P11_TABLES = f"{R}/{P['tables_dir']}/{SET}/samples.tsv"
P11_VL = config["virulence_lens"]
P11_LENS_SETTINGS = json.dumps({k: P11_VL[k] for k in ("lens_filter", "bin_flag", "min_reference_length")},
                               separators=(",", ":"))
P11_BUILT = {
    "work/lens_by_bin.tsv": "post_paper_lens_11", "work/lens_by_diet.tsv": "post_paper_lens_11",
    "work/flag_genera.tsv": "post_paper_flag_11",
    **{f"work/{n}.tsv": "post_paper_methods_11"
       for n in ("studies", "left_out_runs", "software", "host_genomes", "species_diet")},
}
# Additional files this patch shares with other numbering files on purpose (S14a-f are patch 10f's, S14k patch 14's,
# S18h-j patch 16's).
P11_SHARED_FILES = {"14": {"config/csc/post/paper_numbering_patch10f.tsv",
                           "config/csc/post/paper_numbering_patch14.tsv"},
                    "18": {"config/csc/post/paper_numbering_patch16b.tsv"}}


def p11_rows(path=NUMBERING_P11):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def p11_source(r):
    return r["source"] if r["source"].startswith("config/") or r["source"].startswith("docs/") else f"{O}/{r['source']}"


localrules: post_paper_lens_11, post_paper_flag_11, post_paper_methods_11, post_paper_tables_11


rule post_paper_lens_11:
    """S14g / S14h from patch 2's lens tables, S4 and patch 10's left-out bins."""
    input:
        by_bin=f"{O}/stage3f_virulence_lens/virulence_lens_by_bin.tsv",
        contigs=f"{O}/stage3f_virulence_lens/virulence_lens_contigs.tsv",
        s4=f"{O}/paper/work/S4_bins.tsv",
        excluded=f"{O}/excluded_bins/excluded_bins.tsv",
        samples=P11_TABLES,
        script=f"{POST}/paper_tables_11.py",
    output:
        by_bin=f"{P11_WORK}/lens_by_bin.tsv",
        by_diet=f"{P11_WORK}/lens_by_diet.tsv",
    params:
        settings=P11_LENS_SETTINGS,
    log:
        f"{PLOGS}/paper_lens_11.log",
    shell:
        "(set -e; mkdir -p {P11_WORK}; python -I {input.script} lens {input.by_bin} {input.contigs} {input.s4} "
        "{input.excluded} {input.samples} '{params.settings}' {P11_WORK}) > {log} 2>&1"


rule post_paper_flag_11:
    """S14i: the genus list of the bin flag per lens, from the virulence_lens settings."""
    input:
        script=f"{POST}/paper_tables_11.py",
    output:
        f"{P11_WORK}/flag_genera.tsv",
    params:
        settings=P11_LENS_SETTINGS,
    log:
        f"{PLOGS}/paper_flag_11.log",
    shell:
        "(set -e; mkdir -p {P11_WORK}; python -I {input.script} flag_genera '{params.settings}' {output}) > {log} 2>&1"


rule post_paper_methods_11:
    """S18a-e: studies, left-out runs, software, host genomes, species and diet."""
    input:
        sheet="config/csc/samples.tsv",
        left_out="config/csc/left_out_runs.tsv",
        dg="docs/csc/batches_DG_check/batches_DG_check.tsv",
        hosts="docs/csc/host_genomes.tsv",
        tools="config/csc/tool_modules.tsv",
        extra="config/csc/post/methods_software_11.tsv",
        script=f"{POST}/paper_tables_11.py",
    output:
        [f"{P11_WORK}/{n}.tsv" for n in ("studies", "left_out_runs", "software", "host_genomes", "species_diet")],
        post_samples=f"{P11_WORK}/post_set_samples.txt",
    params:
        runs=" ".join(SAMPLES),
    log:
        f"{PLOGS}/paper_methods_11.log",
    shell:
        "(set -e; mkdir -p {P11_WORK}; printf '%s\\n' {params.runs} > {output.post_samples}; "
        "python -I {input.script} methods {input.sheet} {input.left_out} {input.dg} {input.hosts} {input.tools} "
        "{input.extra} {output.post_samples} {P11_WORK}) > {log} 2>&1"


rule post_paper_tables_11:
    """S14g-j and S18a-g, numbered and captioned, in the numbering file's order."""
    input:
        tables=[p11_source(r) for r in p11_rows()],
        numbering=NUMBERING_P11,
    output:
        captions=f"{P11}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = p11_rows()
        mine = {r["additional_file"] for r in rows if r["additional_file"]}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P11):
                continue
            o_rows = p11_rows(other)
            taken = {r["additional_file"] for r in o_rows if r.get("additional_file")}
            clash = {a for a in mine & taken if other not in P11_SHARED_FILES.get(a, set())}
            if clash:
                raise ValueError(f"additional file {sorted(clash)} is also numbered in {other}")
            dup = {r["number"] for r in rows} & {r.get("number") for r in o_rows}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P11, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            src = p11_source(r)
            if not r["source"].startswith(("config/", "docs/")) and r["source"].startswith("paper_11/") \
                    and r["source"][len("paper_11/"):] not in P11_BUILT:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 11")
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}.tsv", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}: change a number in {NUMBERING_P11}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            if r.get("columns"):
                with open(src, newline="") as h:
                    t = list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))
                cols = r["columns"].split(",")
                miss = [c for c in cols if t and c not in t[0]]
                if miss:
                    raise ValueError(f"{r['number']}: {src} has no column {miss}")
                with open(f"{P11}/{name}", "w", newline="") as h:
                    w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
                    w.writeheader()
                    w.writerows(t)
            else:
                shutil.copyfile(src, f"{P11}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src,
                         "version": "patch 11 (Results and Methods tables)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

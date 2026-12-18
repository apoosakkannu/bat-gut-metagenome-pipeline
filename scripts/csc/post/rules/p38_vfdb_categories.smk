"""Patch 38 (Anbu, 2026-12-17; docs/csc/post/p38_vfdb_categories.md), CHECK ONLY: what the 19,779 VFDB hits of
Table S14m are, by VFDB category, and how they fall into two groups fixed in advance, colonisation (A) and core
virulence (B).

Nothing existing is rebuilt. Every rule here reads finished files (patch 2's virulence_lens_contigs.tsv, patch 12's
by_animal.tsv, patch 14's Table S14m and the VFDB sequence file the screens used) and writes only new files under
results/public_bats_csc/post/<set>/vfdb_categories_38/. No script, settings string or numbering file of another
patch is touched, so no table or figure of the paper is out of date because of this patch.

  post_vfdb_gene_categories_38  the database's own gene-name-to-category mapping from the abricate VFDB header
                                ([<VF name> (VF####) - <category> (VFC####)]) with the group of
                                config/csc/post/vfdb_category_groups.tsv -> vfdb_gene_categories.tsv
  post_vfdb_category_tables_38  S14s-S14v from the mapping and the contig lens table, with the checks against the
                                built Table S14m and Anbu's counts
  post_vfdb_categories_38       target: S14s-S14v numbered (config/csc/post/paper_numbering_patch38.tsv) in
                                vfdb_categories_38/paper_38/ with captions.tsv

Nothing is downloaded: the VFDB categories are in the sequence file already, so VFDB's VFs.xls is not needed and no
rule here reaches the network.

Sorts after p11_, p12_ and p14_ (P12, P14, P14_CONTIG_VFDB and their settings) and after p2_ (VR_DB_FASTA, the
lens tables). Inputs are read only; new files only.
"""
P38 = f"{O}/vfdb_categories_38"
P38_PAPER = f"{P38}/paper_38"
NUMBERING_P38 = "config/csc/post/paper_numbering_patch38.tsv"
P38_GROUPS = "config/csc/post/vfdb_category_groups.tsv"
# Anbu's counts of Table S14m (17 December): the hits and the animals carrying one. A difference is written into the
# check rows of S14t and printed; it is not fatal, because S14m itself is read and compared beside them.
P38_EXPECTED = {"hits": 19779, "animals_with_a_hit": 215}
# The two columns are the ones Table S14m counts (relative_14.py DEFAULTS, which patch 14 does not override); the
# test checks that these values and relative_14.py's still agree, so the hit unit here cannot drift from S14m's.
P38_SETTINGS = json.dumps({"contig_vfdb_column": "vfdb_genes_bacteria_only",
                           "contig_vfdb_check_column": "vfdb_genes",
                           "groups_tsv": P38_GROUPS, "group_b": "B", "top_group_b_genes": 10,
                           "expected": P38_EXPECTED}, separators=(",", ":"))
P38_TABLES = {"vfdb_category_genes.tsv": f"{P38}/vfdb_category_genes.tsv",
              "vfdb_category_summary.tsv": f"{P38}/vfdb_category_summary.tsv",
              "vfdb_group_summary.tsv": f"{P38}/vfdb_group_summary.tsv",
              "vfdb_category_ambiguous.tsv": f"{P38}/vfdb_category_ambiguous.tsv"}


localrules: post_vfdb_gene_categories_38, post_vfdb_category_tables_38, post_vfdb_categories_38


rule post_vfdb_gene_categories_38:
    """The VFDB category of every gene name of the sequence file the screens used; read only, no download."""
    input:
        fasta=VR_DB_FASTA["vfdb"],
        groups=P38_GROUPS,
        script=f"{POST}/vfdb_categories_38.py",
        helpers=[f"{POST}/relative_14.py", f"{POST}/pathogen_contigs_12.py"],
    output:
        f"{P38}/vfdb_gene_categories.tsv",
    params:
        settings=P38_SETTINGS,
    log:
        f"{PLOGS}/vfdb_gene_categories_38.log",
    shell:
        "python -I {input.script} genes {input.fasta} {input.groups} {params.settings:q} {P38} > {log} 2>&1"


rule post_vfdb_category_tables_38:
    """S14s-S14v: the hits of Table S14m by category and group, with the checks against S14m itself."""
    input:
        contigs=f"{O}/stage3f_virulence_lens/virulence_lens_contigs.tsv",
        categories=rules.post_vfdb_gene_categories_38.output[0],
        s14m=f"{P14}/{P14_CONTIG_VFDB}.tsv",
        groups=P38_GROUPS,
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        summaries=expand(f"{PB}/{{s}}/summary.tsv", s=SAMPLES),
        script=f"{POST}/vfdb_categories_38.py",
        helpers=[f"{POST}/relative_14.py", f"{POST}/pathogen_contigs_12.py"],
    output:
        s14s=P38_TABLES["vfdb_category_genes.tsv"],
        s14t=P38_TABLES["vfdb_category_summary.tsv"],
        s14u=P38_TABLES["vfdb_group_summary.tsv"],
        s14v=P38_TABLES["vfdb_category_ambiguous.tsv"],
    params:
        settings=P38_SETTINGS,
    log:
        f"{PLOGS}/vfdb_category_tables_38.log",
    shell:
        "python -I {input.script} tables {input.contigs} {input.categories} {input.s14m} {input.by_animal} "
        "{input.samples} {PB} {params.settings:q} {P38} > {log} 2>&1"


rule post_vfdb_categories_38:
    """S14s-S14v numbered and captioned, in the manuscript folder of this patch."""
    input:
        tables=list(P38_TABLES.values()),
        mapping=rules.post_vfdb_gene_categories_38.output[0],
        numbering=NUMBERING_P38,
    output:
        captions=f"{P38_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P38)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P38):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}: change the number in {NUMBERING_P38}")
        os.makedirs(P38_PAPER, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            if r["source"] not in P38_TABLES:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 38")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(P38_TABLES[r["source"]], f"{P38_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": P38_TABLES[r["source"]],
                         "version": "patch 38 (VFDB categories, check only)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

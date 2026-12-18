"""Patch 14: counts per animal made comparable between diets whose assemblies differ in size (Anbu, 2026-12-14).
scripts/csc/post/relative_14.py holds the method; patch 12's presence rule (presence_pct) is in
p12_pathogen_contigs.smk.

  post_relative_14_lens        the virulence lens of S14h per animal, per Mb of screened contigs (set B), per bin and
                               per Mb of assembly (comparison), per diet. Resistance version 3 per Mb: S15n / S15o
                               (scripts/csc/post/resistance_v3_tables.py, patch 14c)
  (patch 15: S14l, the diet tests of S14k, is built by post_lens_tests_15 of p15_paper_text.smk and numbered here)
  post_relative_19_contig_vfdb S14m (patch 19): VFDB hits on all screened contigs per animal (patch 2's
                               virulence_lens_contigs.tsv, vfdb_genes_bacteria_only), per Mb of screened contigs,
                               per diet, with the Kruskal-Wallis tests of S14l's animal sets (relative_14.py contig_vfdb)
  post_relative_14             target: the tables numbered with config/csc/post/paper_numbering_patch14.tsv, copied to
                               post/<set>/relative_14/paper_14/ with captions.tsv

Sorts after p11_ and p12_ (their names are used here) and before p1_ to p9_. Inputs are read only: patch 12's
by_animal.tsv (diets, animal sets, set B Mb), patch 11's lens_by_bin.tsv, patch 2's virulence_lens_contigs.tsv
(patch 19) and each sample job's summary.tsv. New
files only.
"""
P14 = f"{O}/relative_14"
P14_PAPER = f"{P14}/paper_14"
NUMBERING_P14 = "config/csc/post/paper_numbering_patch14.tsv"
# The test settings follow patch 12 (n_perm, seed, min_mb); lens_filter names S14h's diagnostic columns.
P14_SETTINGS = json.dumps({**{k: json.loads(P12_SETTINGS)[k] for k in ("min_mb", "n_perm", "seed")},
                           "lens_filter": config["virulence_lens"]["lens_filter"]}, separators=(",", ":"))
P14_LENS = ["lens_relative_by_diet"]
# Numbered here, built by patch 15 (post_lens_tests_15, p15_paper_text.smk): S14l, the diet tests of S14k.
# Patch 19 (Anbu, 14 Dec): S14m, VFDB hits on all screened contigs (the paper's contig-level virulence count).
P14_CONTIG_VFDB = "vfdb_contigs_by_diet"
P14_TABLES = [f"{P14}/{n}.tsv" for n in P14_LENS + ["lens_diet_tests", P14_CONTIG_VFDB]]


def p14_rows(path=NUMBERING_P14):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


localrules: post_relative_14_lens, post_relative_19_contig_vfdb, post_relative_14


rule post_relative_14_lens:
    """S14h per animal, per Mb of assembly and per bin."""
    input:
        by_bin=f"{P11_WORK}/lens_by_bin.tsv",
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        summaries=expand(f"{PB}/{{s}}/summary.tsv", s=SAMPLES),
        script=f"{POST}/relative_14.py",
        helper=f"{POST}/paper_tables_11.py",
    output:
        [f"{P14}/{n}.tsv" for n in P14_LENS],
    params:
        settings=P14_SETTINGS,
    log:
        f"{PLOGS}/relative_14_lens.log",
    shell:
        "python -I {input.script} lens {input.by_bin} {input.by_animal} {input.samples} {PB} "
        "'{params.settings}' {P14} > {log} 2>&1"


rule post_relative_19_contig_vfdb:
    """S14m: VFDB hits on all screened contigs per animal and per Mb, per diet, with the diet tests."""
    input:
        contigs=f"{O}/stage3f_virulence_lens/virulence_lens_contigs.tsv",
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        summaries=expand(f"{PB}/{{s}}/summary.tsv", s=SAMPLES),
        script=f"{POST}/relative_14.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        f"{P14}/{P14_CONTIG_VFDB}.tsv",
    params:
        settings=P14_SETTINGS,
    log:
        f"{PLOGS}/relative_19_contig_vfdb.log",
    shell:
        "python -I {input.script} contig_vfdb {input.contigs} {input.by_animal} {input.samples} {PB} "
        "'{params.settings}' {P14} > {log} 2>&1"


rule post_relative_14:
    """The patch 14 tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=P14_TABLES,
        numbering=NUMBERING_P14,
    output:
        captions=f"{P14_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = p14_rows()
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P14):
                continue
            dup = {r["number"] for r in rows} & {r.get("number") for r in p14_rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}: change the number in {NUMBERING_P14}")
        os.makedirs(P14_PAPER, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            src = f"{P14}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 14")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{P14_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src, "version": "patch 14 (relative counts)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

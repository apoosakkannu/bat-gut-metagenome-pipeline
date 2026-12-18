"""Patch 17: bacterial taxa per animal on contigs, phyla / genera / species by Kraken2 rank (Anbu, 2026-12-14;
docs/csc/post/p17_taxa_richness.md).

  post_taxa_richness_17_tables  taxa_richness_17.py: per animal, per phylum, summary, diet tests (patch 20, S12al)
  post_taxa_richness_17         target: the tables numbered with config/csc/post/paper_numbering_patch17.tsv, copied to
                                post/<set>/taxa_richness_17/paper_17/ with captions.tsv

Sorts after p12_ (P12 names are used) and before p1_ to p9_. Inputs are read only. New files only.
"""
P17 = f"{O}/taxa_richness_17"
P17_PAPER = f"{P17}/paper_17"
NUMBERING_P17 = "config/csc/post/paper_numbering_patch17.tsv"
P17_TABLES = ["taxa_richness_by_animal", "taxa_richness_phyla", "taxa_richness_summary", "taxa_richness_diet_tests"]
# The first denominator is the main rule (patch 20, Anbu 14 Dec: set_b, contigs >= 500 bp over bacterial and
# unclassified contigs >= 500 bp; all_labelled is the second view); presence_pct, n_perm and seed as patch 12.
P17_SETTINGS = json.dumps({**{k: json.loads(P12_SETTINGS)[k] for k in ("min_bp", "presence_pct", "n_perm", "seed")},
                           "denominators": ["set_b", "all_labelled"]}, separators=(",", ":"))


def p17_rows(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


localrules: post_taxa_richness_17_tables, post_taxa_richness_17


rule post_taxa_richness_17_tables:
    """Phyla, genera and species per animal on contigs (Kraken2 ranks P, G, S under Bacteria), per phylum, summary,
    and the Kruskal-Wallis tests of taxa per animal between the diets (S12al)."""
    input:
        by_animal=f"{P12}/by_animal.tsv",
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        script=f"{POST}/taxa_richness_17.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        [f"{P17}/{n}.tsv" for n in P17_TABLES],
    params:
        settings=P17_SETTINGS,
    log:
        f"{PLOGS}/taxa_richness_17.log",
    shell:
        "python -I {input.script} {input.by_animal} {PB} '{params.settings}' {P17} > {log} 2>&1"


rule post_taxa_richness_17:
    """The patch 17 tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P17}/{n}.tsv" for n in P17_TABLES],
        numbering=NUMBERING_P17,
    output:
        captions=f"{P17_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = p17_rows(NUMBERING_P17)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P17):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in p17_rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P17_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P17}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 17")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P17_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src, "version": "patch 17 (taxa per animal on contigs)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

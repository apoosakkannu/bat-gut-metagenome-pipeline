"""Patch 25: mobility of the acquired resistance genes (Anbu, 2026-12-15; docs/csc/post/p25_mobility.md).
scripts/csc/post/mobility_25.py holds the step.

  post_mobility_25_tables  the contigs behind every acquired gene of S15k joined to the animal's geNomad plasmid and
                           virus summaries and labelled plasmid, virus or `not listed`: per gene and contig (S15v),
                           by diet and by gene unit in the three animal sets (S15w), the diet tests of the share of
                           animals with an acquired gene on a plasmid or virus contig (S15x) and a check table
  post_mobility_25         target: the tables numbered with config/csc/post/paper_numbering_patch25.tsv, copied to
                           post/<set>/mobility_25/paper_25/ with captions.tsv

Everything is written under post/<set>/mobility_25/. Inputs are read only; no earlier output is rewritten. Sorts after
p12_ (P12's by_animal.tsv is the animal sets), and before p2_ to p9_, so S15k and the GTDB-Tk bin table of p6_ are
named by path as p21_ does.
"""
P25 = f"{O}/mobility_25"
P25_PAPER = f"{P25}/paper_25"
NUMBERING_P25 = "config/csc/post/paper_numbering_patch25.tsv"
P25_TG = f"{O}/pathogens_extended/two_groups"
P25_TABLES = ["mobility_by_gene_contig", "mobility_summary", "mobility_diet_tests", "mobility_checks"]
# The three animal sets of patch 12 (all; at least 20 Mb of screened contigs; the two studies with more than two
# diets), read from by_animal.tsv, and the permutation settings of patch 12's presence tests.
P25_SETTINGS = json.dumps({"sets": [["all", "in_all"], ["set_b_20mb", "in_set_b_20mb"],
                                    ["two_studies", "in_two_studies"]],
                           **{k: json.loads(P12_SETTINGS)[k] for k in ("n_perm", "seed")}},
                          separators=(",", ":"))


def p25_rows(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


localrules: post_mobility_25_tables, post_mobility_25


rule post_mobility_25_tables:
    """S15k's contigs joined to the geNomad plasmid and virus summaries of each animal."""
    input:
        s15k=f"{P25_TG}/resistance_v3_by_animal_gene.tsv",
        by_animal=f"{P12}/by_animal.tsv",
        bin_gtdb=f"{O}/paper/work/S3c_bin_gtdb.tsv",
        summaries=expand(f"{S3C}/runs/{{s}}/genomad/gn/{{s}}.contigs_summary/{{s}}.contigs_plasmid_summary.tsv",
                         s=SAMPLES),
        viruses=expand(f"{S3C}/runs/{{s}}/genomad/gn/{{s}}.contigs_summary/{{s}}.contigs_virus_summary.tsv",
                       s=SAMPLES),
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        script=f"{POST}/mobility_25.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        [f"{P25}/{n}.tsv" for n in P25_TABLES],
    params:
        settings=P25_SETTINGS,
    log:
        f"{PLOGS}/mobility_25.log",
    shell:
        "python -I {input.script} {input.s15k} {input.by_animal} {S3C} {PB} {input.bin_gtdb} '{params.settings}' {P25}"
        " > {log} 2>&1"


rule post_mobility_25:
    """The patch 25 tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P25}/{n}.tsv" for n in P25_TABLES],
        numbering=NUMBERING_P25,
    output:
        captions=f"{P25_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = p25_rows(NUMBERING_P25)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P25):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in p25_rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P25_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P25}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 25")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P25_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src,
                         "version": "patch 25 (mobility of the acquired resistance genes)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

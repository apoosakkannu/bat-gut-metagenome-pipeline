"""Patch 26: every bacterial taxon found on contigs screened against Bartlett et al. 2022's list of human bacterial
pathogens, matched by NCBI taxon number (Anbu, 2026-12-15; docs/csc/post/p26_human_pathogen_screen.md).

  post_human_pathogen_screen_26_tables  human_pathogen_screen_26.py: the taxa found, the matched species per diet,
                                        the per-animal diet tests and the unmatched list names
  post_human_pathogen_screen_26         target: those tables numbered with
                                        config/csc/post/paper_numbering_patch26.tsv, copied to
                                        post/<set>/human_pathogen_screen_26/paper_26/ with captions.tsv

Sorts after p12_ and p17_ (P12, P17 and P12_SETTINGS are used) and before p2_ to p9_. The screening rule is patch 17's
main rule, read out of S12ai (`contigs_needed_0.05pct_set_b`) and checked against its per-animal counts, so no second
rule is defined here. Inputs are read only, including the Kraken2 database's names.dmp and nodes.dmp. New files only.
"""
P26 = f"{O}/human_pathogen_screen_26"
P26_PAPER = f"{P26}/paper_26"
NUMBERING_P26 = "config/csc/post/paper_numbering_patch26.tsv"
P26_LIST = "config/csc/post/bartlett_2022_human_pathogens.tsv"
P26_CONVERSION = "config/csc/post/ncbi_to_gtdb_names_patch12.tsv"
P26_TABLES = ["taxa_found", "pathogen_species_diet", "pathogen_per_animal_tests", "list_names_unmatched"]
P26_SIDE = ["list_name_resolution"]


def p26_route_env(name):
    """One value of config/csc/route.env (read, never changed). p5_reads.smk's route_env sorts after this file."""
    import re
    env = {}
    for line in open("config/csc/route.env"):
        m = re.match(r"^([A-Z0-9_]+)=([^#\s]*)", line)
        if m:
            env[m.group(1)] = re.sub(r"\$\{?([A-Z0-9_]+)\}?", lambda x: env.get(x.group(1), ""), m.group(2)).strip("'\"")
    return env.get(name, "").rstrip("/")


P26_K2DB = p26_route_env("KRAKEN2_DB")
# min_bp, n_perm and seed as patch 12 / patch 17; main_rule is S12ai's column suffix; min_carriers_test is Anbu's
# "found in at least 5 animals" for the chi-square (14 Dec's bin test used the same floor).
P26_SETTINGS = json.dumps({**{k: json.loads(P12_SETTINGS)[k] for k in ("min_bp", "n_perm", "seed")},
                           "main_rule": "0.05pct_set_b", "min_carriers_test": 5,
                           "name_classes": ["scientific name", "synonym", "equivalent name"],
                           # Patch 28: the second pass for a list name the first pass does not match, over the same
                           # entries cut at the authority ("Clostridium sordellii Hall and Scott 1935").
                           "second_pass_name_classes": ["synonym", "authority", "equivalent name"],
                           "expected_list_rows": 1513}, separators=(",", ":"))


localrules: post_human_pathogen_screen_26_tables, post_human_pathogen_screen_26


rule post_human_pathogen_screen_26_tables:
    """The taxa found under S12ai's main rule, screened against the list by taxon number (names.dmp synonyms,
    nodes.dmp to lift a taxid below species), with the per-diet tables and the unmatched list names."""
    input:
        pathogens=P26_LIST,
        names=f"{P26_K2DB}/names.dmp",
        nodes=f"{P26_K2DB}/nodes.dmp",
        p12=f"{P12}/by_animal.tsv",
        p17=f"{P17}/taxa_richness_by_animal.tsv",
        conversion=P26_CONVERSION,
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        script=f"{POST}/human_pathogen_screen_26.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        [f"{P26}/{n}.tsv" for n in P26_TABLES + P26_SIDE],
    params:
        settings=P26_SETTINGS,
    log:
        f"{PLOGS}/human_pathogen_screen_26.log",
    shell:
        "python -I {input.script} {input.pathogens} {input.names} {input.nodes} {input.p12} {input.p17} {PB} "
        "{input.conversion} '{params.settings}' {P26} > {log} 2>&1"


rule post_human_pathogen_screen_26:
    """The patch 26 tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P26}/{n}.tsv" for n in P26_TABLES],
        numbering=NUMBERING_P26,
    output:
        captions=f"{P26_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P26)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P26):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P26_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P26}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 26")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P26_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src,
                         "version": "patch 26 (Bartlett et al. 2022 human pathogens on contigs)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

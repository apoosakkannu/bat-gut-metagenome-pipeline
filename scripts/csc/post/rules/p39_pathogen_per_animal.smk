"""Patch 39 (Anbu, 2026-12-17; docs/csc/post/p39_pathogen_per_animal.md), CHECK ONLY: the pathogen species of each
animal in one table, and the number of animals carrying at least one, which the Results need.

Nothing existing is rebuilt. Both rules read finished files of patch 33 (the combined human list S12bf, the animal
and plant calls S12bh, the per-diet distributions S12bg and S12bj and the Figure 2 table S12bk), patch 12's
by_animal.tsv, patch 17's richness table and the per-sample contig labels, and write only new files under
results/public_bats_csc/post/<set>/pathogen_per_animal_39/. No script, settings string or numbering file of another
patch is touched.

  post_pathogen_per_animal_39_tables  S12bl (one row per animal), S12bm (the animals with at least one species and
                                      the checks) and distribution_check.tsv
  post_pathogen_per_animal_39         target: S12bl and S12bm numbered (config/csc/post/paper_numbering_patch39.tsv)
                                      in pathogen_per_animal_39/paper_39/ with captions.tsv

The counts are pubmed_tables_27.per_animal's own and the presence rule is patch 26's
(human_pathogen_screen_26.screen), both imported rather than copied, so S12bl cannot drift from S12bg and S12bj.

Sorts after p12_, p17_, p26_, p27_ and p33_ (P12, P17, P26, P27_SETTINGS and P33 are used). Inputs are read only;
new files only.
"""
P39 = f"{O}/pathogen_per_animal_39"
P39_PAPER = f"{P39}/paper_39"
NUMBERING_P39 = "config/csc/post/paper_numbering_patch39.tsv"
# Anbu's counts from Table S12bk (17 December): the animals carrying at least one human-pathogen species of each
# call, and the animals of the post set. A difference is written into the check rows of S12bm and printed; it does
# not stop the step, because the point of those rows is to show a disagreement rather than hide it.
P39_EXPECTED = {"human_established": 267, "human_emerging": 253, "human_either": 269, "animals": 270}
P39_SETTINGS = json.dumps({**json.loads(P27_SETTINGS), "host_groups": ["human", "animal", "plant"],
                           "pathogen_calls": ["established", "emerging"], "either_label": "either",
                           "expected": P39_EXPECTED}, separators=(",", ":"))
P39_TABLES = {"pathogen_species_per_animal.tsv": f"{P39}/pathogen_species_per_animal.tsv",
              "pathogen_species_animals.tsv": f"{P39}/pathogen_species_animals.tsv"}


localrules: post_pathogen_per_animal_39_tables, post_pathogen_per_animal_39


rule post_pathogen_per_animal_39_tables:
    """S12bl and S12bm, with the checks against S12bk, S12bg and S12bj."""
    input:
        combined=f"{P33}/human_pathogens_combined.tsv",
        animal_plant=f"{P33}/pathogen_calls_animal_plant.tsv",
        s12bg=f"{P33}/human_combined_per_animal.tsv",
        s12bj=f"{P33}/pathogen_calls_per_animal_animal_plant.tsv",
        s12bk=f"{P33}/figure/figure_2_data.tsv",
        p12=f"{P12}/by_animal.tsv",
        p17=f"{P17}/taxa_richness_by_animal.tsv",
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        script=f"{POST}/pathogen_per_animal_39.py",
        p27=f"{POST}/pubmed_tables_27.py",
        p26=f"{POST}/human_pathogen_screen_26.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        s12bl=P39_TABLES["pathogen_species_per_animal.tsv"],
        s12bm=P39_TABLES["pathogen_species_animals.tsv"],
        check=f"{P39}/distribution_check.tsv",
    params:
        settings=P39_SETTINGS,
    log:
        f"{PLOGS}/pathogen_per_animal_39.log",
    benchmark:
        f"{PLOGS}/pathogen_per_animal_39.benchmark.tsv"
    shell:
        "python -I {input.script} {input.combined} {input.animal_plant} {input.s12bg} {input.s12bj} "
        "{input.s12bk} {input.p12} {input.p17} {PB} {params.settings:q} {P39} > {log} 2>&1"


rule post_pathogen_per_animal_39:
    """S12bl and S12bm numbered and captioned, in the manuscript folder of this patch."""
    input:
        tables=list(P39_TABLES.values()),
        check=rules.post_pathogen_per_animal_39_tables.output.check,
        numbering=NUMBERING_P39,
    output:
        captions=f"{P39_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P39)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P39):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}: change the number in {NUMBERING_P39}")
        os.makedirs(P39_PAPER, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            if r["source"] not in P39_TABLES:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 39")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(P39_TABLES[r["source"]], f"{P39_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": P39_TABLES[r["source"]],
                         "version": "patch 39 (pathogen species per animal, check only)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

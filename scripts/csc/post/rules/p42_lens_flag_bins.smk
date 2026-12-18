"""Patch 42 (Anbu, 2026-12-17; docs/csc/post/p42_lens_flag_bins.md), CHECK ONLY: the bins flagged for a host group
as a numbered table, so the Results can cite them instead of a count read off a working file.

Nothing existing is rebuilt. Both rules read finished files of this run - Table S14g (paper_11/work/lens_by_bin.tsv,
the analysed bacterial bins with the four flag columns), patch 29's bin-species map, the two pathogen lists S12bf
and S12bh of patch 33 and patch 12's by_animal.tsv - and write only new files under
results/public_bats_csc/post/<set>/lens_flag_bins_42/. No script, settings string, figure or numbering file of
another patch is touched, and NO FLAG IS RECOMPUTED: the flags are virulence_lens.py's own, read as they stand.

  post_lens_flag_bins_42_tables  S14ag (one row per flagged bin), S14ah (the summary per host group) and S14ai
                                 (the check rows)
  post_lens_flag_bins_42         target: S14ag-S14ai numbered (config/csc/post/paper_numbering_patch42.tsv) in
                                 lens_flag_bins_42/paper_42/ with captions.tsv

The pathogen marks are patch 30's own groups() and bins_by_taxid(), imported rather than copied, so a species is
marked a counted human or animal (veterinary) pathogen here exactly when Tables S12ax and S14ad count it.

Sorts after p11_ (lens_by_bin), p12_, p29_ (the bin-species map) and p33_ (the two pathogen lists, whose folder is
spelled out below for the same include-order reason as patches 30 and 38c). Inputs are read only; new files only.
"""
P42 = f"{O}/lens_flag_bins_42"
P42_PAPER = f"{P42}/paper_42"
NUMBERING_P42 = "config/csc/post/paper_numbering_patch42.tsv"
P42_VL = config["virulence_lens"]
# Anbu's counts of 17 December, read off s14_current/lens_by_bin.tsv, column lens_flag_bacteria_only. A difference
# is written into Table S14ai and printed; it does not stop the step, because the point of those rows is to show a
# disagreement rather than hide it.
P42_EXPECTED = {"bins_flagged_distinct": 446, "bins_flagged_animal": 406, "bins_flagged_human": 173,
                "bins_flagged_plant": 37, "bins_flagged_exactly_animal_and_human": 170,
                "bins_flagged_exactly_human": 3, "animals_with_a_flagged_bin_distinct": 190,
                "animals_with_a_flagged_bin_animal": 183, "animals_with_a_flagged_bin_human": 125,
                "animals_with_a_flagged_bin_plant": 24, "animals_in_the_set": 270}
P42_SETTINGS = json.dumps({"host_groups": ["animal", "human", "plant"],
                           "flag_columns": ["lens_flag", "lens_flag_bacteria_only",
                                            "bacterial_lens_flag", "bacterial_lens_flag_bacteria_only"],
                           # Anbu's column. The step checks the other three against it bin by bin.
                           "flag_column": "lens_flag_bacteria_only",
                           # Figure 1's band: bin_omes.py reads the unsuffixed column of the merged table.
                           "figure1_flag_column": "lens_flag",
                           "lens_filter": P42_VL["lens_filter"], "bin_flag": P42_VL["bin_flag"],
                           "combined_calls": ["established", "emerging"],
                           "pathogen_calls": ["established", "emerging"],
                           "expected": P42_EXPECTED}, separators=(",", ":"))
P42_TABLES = {"lens_flagged_bins.tsv": f"{P42}/lens_flagged_bins.tsv",
              "lens_flag_summary.tsv": f"{P42}/lens_flag_summary.tsv",
              "lens_flag_checks.tsv": f"{P42}/lens_flag_checks.tsv"}


localrules: post_lens_flag_bins_42_tables, post_lens_flag_bins_42


rule post_lens_flag_bins_42_tables:
    """S14ag, S14ah and S14ai from Table S14g, the bin-species map and the two pathogen lists."""
    input:
        lens_by_bin=f"{P11_WORK}/lens_by_bin.tsv",
        bin_map=f"{P29}/bin_species_map.tsv",
        s12bf=f"{O}/human_combined_33/human_pathogens_combined.tsv",
        s12bh=f"{O}/human_combined_33/pathogen_calls_animal_plant.tsv",
        by_animal=f"{P12}/by_animal.tsv",
        script=f"{POST}/lens_flag_bins_42.py",
        helpers=[f"{POST}/paper_tables_11.py", f"{POST}/bin_groups_30.py", f"{POST}/pathogen_contigs_12.py"],
    output:
        s14ag=P42_TABLES["lens_flagged_bins.tsv"],
        s14ah=P42_TABLES["lens_flag_summary.tsv"],
        s14ai=P42_TABLES["lens_flag_checks.tsv"],
    params:
        settings=P42_SETTINGS,
    log:
        f"{PLOGS}/lens_flag_bins_42.log",
    benchmark:
        f"{PLOGS}/lens_flag_bins_42.benchmark.tsv"
    shell:
        "python -I {input.script} {input.lens_by_bin} {input.bin_map} {input.s12bf} {input.s12bh} "
        "{input.by_animal} {params.settings:q} {P42} > {log} 2>&1"


rule post_lens_flag_bins_42:
    """S14ag-S14ai numbered and captioned, in the manuscript folder of this patch."""
    input:
        tables=list(P42_TABLES.values()),
        numbering=NUMBERING_P42,
    output:
        captions=f"{P42_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P42)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P42):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}: change the number in {NUMBERING_P42}")
        os.makedirs(P42_PAPER, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            if r["source"] not in P42_TABLES:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 42")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(P42_TABLES[r["source"]], f"{P42_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": P42_TABLES[r["source"]],
                         "version": "patch 42 (bins flagged for a host group, check only)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

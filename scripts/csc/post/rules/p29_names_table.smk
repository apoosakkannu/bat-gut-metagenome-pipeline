"""Patch 29 (request D4): both names of every taxon of the main text, and the bin-to-species map the later patches
join on (Anbu, 2026-12-16; docs/csc/post/p29_names_table.md).

  post_names_table_29_tables  names_table_29.py: taxon_names.tsv (S12aw), bin_species_map.tsv and names_check.tsv
  post_names_table_29         target: S12aw numbered with config/csc/post/paper_numbering_patch29.tsv and copied to
                              post/<set>/names_29/paper_29/ with captions.tsv

The step asserts no new biology. It puts the NCBI name and the GTDB-Tk name of a taxon in one row, and marks the
bins whose GTDB-Tk species has no NCBI equivalent; a name it cannot carry across is left empty, never guessed.
`bin_species_map.tsv` is the join key of the planned patches 30 (D2, the bin analyses on the new species lists) and
31 (D3, the plant markers): nothing else should rebuild it.

The bin set is the ANALYSED bacterial bin set of paper_11/work/lens_by_bin.tsv, not the bins of
pathogen_bins_extended.tsv: the latter holds only the bins that matched the 71-taxon list, which is a fraction of
the analysed bins and would leave the later patches blind to every bin outside that list. The 71-taxon table is
read for `label` and `primary_group` alone.

Sorts after p9_ (the 71-taxon labels), p11_ (P11_WORK, the analysed bins), p12_ (the reviewed conversion table),
p16_ (the plant list), p26_ (S12an and the Kraken2 database) and p33_ (the classification). Inputs are read only.

Patch 34 (17 December): the classification is read from patch 33's S12bf (the combined human-pathogen list) and
S12bh (the animal and plant calls) instead of S12at, which patch 33 replaced; S12aw's in_S12at column becomes
in_S12bf and in_S12bh. This file is included before p33_human_combined.smk, so the folder is spelled out in P29_P33
(checked against P33 by scripts/csc/post/tests/test_names_table_29.sh).
"""
P29 = f"{O}/names_29"
# patch 33's folder (P33 in p33_human_combined.smk, which is included after this file - see the note above)
P29_P33 = f"{O}/human_combined_33"
P29_PAPER = f"{P29}/paper_29"
NUMBERING_P29 = "config/csc/post/paper_numbering_patch29.tsv"
P29_CONVERSION = "config/csc/post/ncbi_to_gtdb_names_patch12.tsv"
P29_PLANT_LIST = "config/csc/post/plant_list_patch16.tsv"
P29_TABLES = ["taxon_names"]
P29_SIDE = ["bin_species_map", "names_check"]

# Patch 26's name classes and patch 28's second-pass classes, so a name is carried across exactly as the two screens
# carry one. strip_gtdb_genus_suffix is Anbu's decision of 16 December: a trailing _[A-Z] on a GTDB genus word is a
# GTDB split of one NCBI genus, so Pseudomonas_E coronafaciens is looked up as Pseudomonas coronafaciens and the
# stripped form is recorded; the name itself stays as GTDB-Tk writes it.
P29_SETTINGS = json.dumps({"name_classes": ["scientific name", "synonym", "equivalent name"],
                           "second_pass_name_classes": ["synonym", "authority", "equivalent name"],
                           "strip_gtdb_genus_suffix": True}, separators=(",", ":"))


localrules: post_names_table_29_tables, post_names_table_29


rule post_names_table_29_tables:
    """One row per taxon with both names, and one row per bin with the NCBI species behind its GTDB-Tk name."""
    input:
        taxa=f"{P26}/taxa_found.tsv",
        bins=f"{P11_WORK}/lens_by_bin.tsv",
        p9_bins=f"{O}/pathogens_extended/pathogen_bins_extended.tsv",
        p9_taxa=f"{O}/pathogens_extended/pathogen_taxa_extended.tsv",
        plant=P29_PLANT_LIST,
        s12bf=f"{P29_P33}/human_pathogens_combined.tsv",
        s12bh=f"{P29_P33}/pathogen_calls_animal_plant.tsv",
        conversion=P29_CONVERSION,
        names=f"{P26_K2DB}/names.dmp",
        nodes=f"{P26_K2DB}/nodes.dmp",
        script=f"{POST}/names_table_29.py",
        helpers=[f"{POST}/pathogen_contigs_12.py", f"{POST}/human_pathogen_screen_26.py"],
    output:
        [f"{P29}/{n}.tsv" for n in P29_TABLES + P29_SIDE],
    params:
        settings=P29_SETTINGS,
    log:
        f"{PLOGS}/names_table_29.log",
    shell:
        "python -I {input.script} {input.taxa} {input.bins} {input.p9_bins} {input.p9_taxa} {input.plant} "
        "{input.s12bf} {input.s12bh} {input.conversion} {input.names} {input.nodes} {params.settings:q} {P29} "
        "> {log} 2>&1"


rule post_names_table_29:
    """S12aw numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P29}/{n}.tsv" for n in P29_TABLES],
        numbering=NUMBERING_P29,
    output:
        captions=f"{P29_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P29)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P29):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P29_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P29}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 29")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P29_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src,
                         "version": "patch 29 (NCBI and GTDB-Tk names)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

"""Patch 30 (request D2): the bin, strain-sharing and virulence results on the species of the new screens instead of
the 71-taxon list of Table S12a (Anbu, 2026-12-16; docs/csc/post/p30_bin_groups.md).

  post_bin_groups_30_tables  bin_groups_30.py: species_bins, strain_clusters, strain_pairs, virulence_by_species,
                             and group_summary / bins_unmapped beside them
  post_bin_groups_30         target: S12ax-S12ba numbered with config/csc/post/paper_numbering_patch30.tsv and
                             copied to post/<set>/bin_groups_30/paper_30/ with captions.tsv

The three groups are read from the tables AS THEY STAND AFTER THE RUN. Patch 34 (17 December): the human group is
the COUNTED species of patch 33's combined human-pathogen list (S12bf, established or emerging in `combined_call`),
not the Bartlett list of S12ao, which patch 33 replaced - the Methods classify human pathogens by the combined list,
so the paper holds one human group. The animal and plant groups are the established and emerging rows of S12bh,
which is S12at without its human rows, so those two groups are unchanged. A bin reaches a species only through
patch 29's bin_species_map.tsv; this patch carries no name across itself.

NOTHING IS ALIGNED HERE. The strain clusters are the connected components of the existing skani pairs
(bin_phylogeny/work/skani.tsv) under the method of Tables S12r-S12t, with one change: "the same taxon" is the NCBI
species of the map instead of the hand-written label of the old list. The step is a localrule and runs in minutes.

S12a, S12q, S12r, S12s, S12t, S12ag, S14k and S14l are NOT touched and keep their numbers, so the old and the new
can be read side by side until you decide to drop one.

Sorts after p3_ / p10d_ (the skani table), p11_ (the analysed bins), p29_ (the map) and p33_ (the two group tables).
Snakemake includes the rule files in sorted order, so this file is read BEFORE p33_human_combined.smk and cannot use
its P33; the folder is spelled out in P30_P33 below and the two are checked against each other by
scripts/csc/post/tests/test_bin_groups_30.sh. The DAG itself is built from the file names, not the include order.
Inputs are read only. The four tables keep their numbers S12ax-S12ba (nothing is renumbered); only their human rows
change.
"""
P30 = f"{O}/bin_groups_30"
# patch 33's folder (P33 in p33_human_combined.smk, which is included after this file - see the note above)
P30_P33 = f"{O}/human_combined_33"
P30_PAPER = f"{P30}/paper_30"
NUMBERING_P30 = "config/csc/post/paper_numbering_patch30.tsv"
P30_TABLES = ["species_bins", "strain_clusters", "strain_pairs", "virulence_by_species"]
P30_SIDE = ["group_summary", "bins_unmapped"]

# The ANI thresholds and the call classes, unchanged apart from the human group, which is now the combined call
# (patch 34); the virulence columns are patch 11's.
P30_SETTINGS = json.dumps({"ani_thresholds": [99.9, 99.0],
                           "combined_calls": ["established", "emerging"],
                           "pathogen_calls": ["established", "emerging"],
                           "lens_measures": ["vfdb_hits", "victors_hits", "ecoli_vf_hits",
                                             "human_diagnostic_hits", "animal_diagnostic_hits",
                                             "bacterial_human_diagnostic_hits",
                                             "bacterial_animal_diagnostic_hits"],
                           "lens_layer": "_bacteria_only"}, separators=(",", ":"))


localrules: post_bin_groups_30_tables, post_bin_groups_30


rule post_bin_groups_30_tables:
    """The three groups' bins, strain clusters and virulence hits, joined through patch 29's map."""
    input:
        map=f"{P29}/bin_species_map.tsv",
        lens=f"{P11_WORK}/lens_by_bin.tsv",
        s4=f"{O}/paper/work/S4_bins.tsv",
        s12bf=f"{P30_P33}/human_pathogens_combined.tsv",
        s12bh=f"{P30_P33}/pathogen_calls_animal_plant.tsv",
        skani=f"{XT_BPH}/work/skani.tsv",
        samples=P12_SAMPLES_TABLE,
        script=f"{POST}/bin_groups_30.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        [f"{P30}/{n}.tsv" for n in P30_TABLES + P30_SIDE],
    params:
        settings=P30_SETTINGS,
    log:
        f"{PLOGS}/bin_groups_30.log",
    shell:
        "python -I {input.script} {input.map} {input.lens} {input.s4} {input.s12bf} {input.s12bh} "
        "{input.skani} {input.samples} {params.settings:q} {P30} > {log} 2>&1"


rule post_bin_groups_30:
    """S12ax-S12ba numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P30}/{n}.tsv" for n in P30_TABLES],
        numbering=NUMBERING_P30,
    output:
        captions=f"{P30_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P30)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P30):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P30_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P30}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 30")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P30_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src,
                         "version": "patch 30 (bins and strain sharing on the new species lists)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

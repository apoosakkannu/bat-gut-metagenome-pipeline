"""S11d: the gene-tree markers per public bat, counted from the committed tree tables.

`docs/plant_marker_gene_trees/nearest_reference.tsv` (d192f94) has one row per hit sequence; S11d counts them
per public bat, with every one of the 23 S11a samples as a row (0 when it carries no tree marker). Nothing is
searched or aligned again; the tree rule itself (`plant_marker_gene_trees.smk`) cannot run until the pinned
reference genomes of 17e0656 are deposited, so its tables are read as committed files.
"""

import csv

S11D_TREES = f"{workflow.basedir}/../docs/plant_marker_gene_trees"
S11D_OUT = f"{workflow.basedir}/../supplement/S11d_tree_markers_per_public_bat.tsv"


rule supplement_s11d_tree_markers_per_public_bat:
    """One row per public bat: tree markers carried, gene copies, contigs and bins, per marker family."""
    input:
        nearest=f"{S11D_TREES}/nearest_reference.tsv",
        markers=f"{S11D_TREES}/marker_summary.tsv",
        s11a=f"{workflow.basedir}/../supplement/S11a_public_bat_samples.tsv",
    output:
        S11D_OUT,
    run:
        def rd(path):
            with open(path, newline="") as fh:
                return list(csv.DictReader(fh, delimiter="\t"))

        markers = rd(input.markers)
        order = [m["marker"] for m in markers]
        family = {m["marker"]: m["family_id"] for m in markers}
        families = list(dict.fromkeys(family[m] for m in order))
        hits = [r for r in rd(input.nearest) if r["cohort"] == "public_bats"]
        samples = rd(input.s11a)
        names = {s["sample"] for s in samples}
        stray = sorted({r["sample"] for r in hits} - names)
        if stray:
            raise ValueError(f"S11d: tree hits for samples not in S11a: {stray}")
        diets = {r["sample"]: r["diet_group"] for r in hits}
        cols = (["sample", "project", "host_species", "diet", "diet_group", "tree_markers",
                 "tree_markers_total"] + [f"{f}_markers" for f in families]
                + ["gene_copies", "contigs", "bins", "markers", "best_copy_by_marker"])
        with open(output[0], "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(cols)
            for s in samples:
                mine = [r for r in hits if r["sample"] == s["sample"]]
                carried = [m for m in order if any(r["marker"] == m for r in mine)]
                best = {}
                for r in mine:
                    pid = float(r["nearest_reference_identity"])
                    if r["marker"] not in best or pid > best[r["marker"]][0]:
                        best[r["marker"]] = (pid, r["nearest_reference_species"])
                diet_group = diets.get(s["sample"]) or (
                    "plant_eating" if s["diet"] in config["plant_association_markers"]["plant_diets"]
                    else "insect_eating")
                w.writerow([s["sample"], s["project"], s["host_species"], s["diet"], diet_group,
                            len(carried), len(order)]
                           + [sum(family[m] == f for m in carried) for f in families]
                           + [len(mine), len({r["contig"] for r in mine}),
                              len({r["bin"] for r in mine if r["bin"] != "NA"}),
                              ";".join(carried) or "none",
                              ";".join(f"{m}:{best[m][0]:.1f}:{best[m][1]}" for m in carried) or "none"])

"""Patch 38c (Anbu, 2026-12-17; docs/csc/post/p38c_vfdb_effectors.md), CHECK ONLY: group B3, toxins and effectors.

Group B2 of patch 38b still holds the capsule and surface genes of commensal strains (Capsule 630 hits, K1 capsule
331, Ibes 210, AslA 78, LPS 72, Vi antigen 74, TraJ 58), so it cannot carry the claim "toxins and effectors". B3 is
one more group, fixed before the result was looked at: a hit is in B3 if its VFDB category is `Exotoxin`, if its
category is `Effector delivery system` and the `component` column of config/csc/post/vfdb_secretion_systems.tsv
says effector, or if its virulence factor is one of the twelve secreted toxins Anbu named among that category's
single proteins (his addition of 17 December). Nothing else, and no gene name is listed by hand: the rule is
config/csc/post/vfdb_b3_rule.tsv, with category rows read off two columns and named rows that decide one
virulence factor each, every one with its reason and checked against the secretion file by name and component.

Nothing existing is rebuilt. Patches 38 and 38b keep their tables S14s-S14y, their scripts and their settings
strings exactly as they are; this patch only reads their outputs. Every rule writes new files under
results/public_bats_csc/post/<set>/vfdb_effectors_38c/.

  post_vfdb_gene_lens_38c       the host lens of every gene name, and the genes of the seven capsule and surface
                                names Anbu asked to review, in one pass over the abricate VFDB headers. The lens is
                                the paper's own: workflow/scripts/virulence_lens.py gives a VFDB reference the lens
                                of its source species, and both the header parse and the species-to-lens lookup are
                                IMPORTED from the first manuscript's scripts, not copied, so a hit cannot get a
                                different lens here than in Tables S14k and S14l. The table is the SET's own,
                                stage3f_virulence_lens/virulence_species_lens.tsv of rule post_species_lens (the
                                first manuscript's rows plus config/csc/post/virulence_species_lens_review.tsv), the
                                one S14k and S14l read; until patch 38d it was config/virulence_species_lens.tsv,
                                the first manuscript's rows alone, which gave 976 hits of job 4090192 no lensed
                                reference. A source species no table has a row for takes the lens `unknown` and is
                                listed in Table S14af with its reference sequences and hits; the step does not stop
  post_vfdb_effectors_38c       S14z-S14af from that mapping, patch 38's categories, patch 38b's VF names, Table
                                S14t, the contig lens table, the bins of Table S4, patch 29's bin-species map and
                                the two pathogen lists S12bf and S12bh
  post_vfdb_effectors_38c_paper target: S14z-S14af numbered (config/csc/post/paper_numbering_patch38c.tsv) in
                                vfdb_effectors_38c/paper_38c/ with captions.tsv

Nothing is downloaded and nothing is aligned: every input is a finished file of this run.

Sorts after p11_ (S4_bins, lens_by_bin), p12_, p14_, p29_ (the bin-species map), p33_ (the two pathogen lists, whose
folder is spelled out below for the same include-order reason as patch 30) and p38_ / p38b_. Inputs are read only.
"""
P38C = f"{O}/vfdb_effectors_38c"
P38C_PAPER = f"{P38C}/paper_38c"
NUMBERING_P38C = "config/csc/post/paper_numbering_patch38c.tsv"
P38C_RULE = "config/csc/post/vfdb_b3_rule.tsv"
P38C_REVIEW = "config/csc/post/vfdb_surface_gene_review.tsv"
# Anbu's counts of 17 December, which patch 38b reproduced: the groups here must rebuild all five.
P38C_EXPECTED = {"hits": 19779, "a": 11922, "b2": 3828, "removed": 3973, "neither": 56}
P38C_SETTINGS = json.dumps({**json.loads(P38B_SETTINGS), "b3_rule_tsv": P38C_RULE, "review_tsv": P38C_REVIEW,
                            "top_b3_genes": 10, "max_genera": 12,
                            "review_vf_names": ["Capsule", "K1 capsule", "Ibes", "AslA", "LPS", "Vi antigen",
                                                "TraJ"],
                            "combined_calls": ["established", "emerging"],
                            "pathogen_calls": ["established", "emerging"],
                            "pathogen_host_groups": ["human", "animal"],
                            "expected": P38C_EXPECTED}, separators=(",", ":"))
P38C_TABLES = {"vfdb_b3_membership.tsv": f"{P38C}/vfdb_b3_membership.tsv",
               "vfdb_group_b3.tsv": f"{P38C}/vfdb_group_b3.tsv",
               "vfdb_b3_vf_names.tsv": f"{P38C}/vfdb_b3_vf_names.tsv",
               "vfdb_b3_by_lens.tsv": f"{P38C}/vfdb_b3_by_lens.tsv",
               "vfdb_b3_pathogen_species.tsv": f"{P38C}/vfdb_b3_pathogen_species.tsv",
               "vfdb_surface_gene_review.tsv": f"{P38C}/vfdb_surface_gene_review.tsv",
               "vfdb_species_without_lens.tsv": f"{P38C}/vfdb_species_without_lens.tsv"}


localrules: post_vfdb_gene_lens_38c, post_vfdb_effectors_38c, post_vfdb_effectors_38c_paper


rule post_vfdb_gene_lens_38c:
    """The host lens of every gene name, and the genes of the seven review names; read only, no download."""
    input:
        fasta=VR_DB_FASTA["vfdb"],
        categories=rules.post_vfdb_gene_categories_38.output[0],
        vf_names=rules.post_vfdb_vf_names_38b.output[0],
        # the set's species-to-lens table, the one Tables S14k and S14l read (patch 38d, 17 December)
        species_lens=rules.post_species_lens.output[0],
        rule_tsv=P38C_RULE,
        review=P38C_REVIEW,
        script=f"{POST}/vfdb_effectors_38c.py",
        helpers=[f"{POST}/vfdb_secretion_38b.py", f"{POST}/vfdb_categories_38.py", f"{POST}/bin_groups_30.py",
                 f"{POST}/relative_14.py", f"{POST}/pathogen_contigs_12.py"],
        lens_helpers=["workflow/scripts/virulence_lens_common.py", "workflow/scripts/virulence_source_species.py"],
    output:
        gene_lens=f"{P38C}/vfdb_gene_lens.tsv",
        surface=f"{P38C}/vfdb_surface_genes.tsv",
        species_no_lens=f"{P38C}/vfdb_species_no_lens.tsv",
    params:
        settings=P38C_SETTINGS,
    log:
        f"{PLOGS}/vfdb_gene_lens_38c.log",
    shell:
        "python -I {input.script} lens {input.fasta} {input.categories} {input.vf_names} {input.species_lens} "
        "{input.rule_tsv} {input.review} {params.settings:q} {P38C} > {log} 2>&1"


rule post_vfdb_effectors_38c:
    """S14z-S14ae: B3 and its membership, the lens split, the pathogen species and the surface-gene review."""
    input:
        contigs=f"{O}/stage3f_virulence_lens/virulence_lens_contigs.tsv",
        categories=rules.post_vfdb_gene_categories_38.output[0],
        vf_names=rules.post_vfdb_vf_names_38b.output[0],
        gene_lens=rules.post_vfdb_gene_lens_38c.output.gene_lens,
        surface=rules.post_vfdb_gene_lens_38c.output.surface,
        species_no_lens=rules.post_vfdb_gene_lens_38c.output.species_no_lens,
        rule_tsv=P38C_RULE,
        s14t=rules.post_vfdb_category_tables_38.output.s14t,
        s4=f"{O}/paper/work/S4_bins.tsv",
        bin_map=f"{P29}/bin_species_map.tsv",
        lens_by_bin=f"{P11_WORK}/lens_by_bin.tsv",
        s12bf=f"{O}/human_combined_33/human_pathogens_combined.tsv",
        s12bh=f"{O}/human_combined_33/pathogen_calls_animal_plant.tsv",
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        summaries=expand(f"{PB}/{{s}}/summary.tsv", s=SAMPLES),
        script=f"{POST}/vfdb_effectors_38c.py",
        helpers=[f"{POST}/vfdb_secretion_38b.py", f"{POST}/vfdb_categories_38.py", f"{POST}/bin_groups_30.py",
                 f"{POST}/relative_14.py", f"{POST}/pathogen_contigs_12.py"],
    output:
        s14z=P38C_TABLES["vfdb_b3_membership.tsv"],
        s14aa=P38C_TABLES["vfdb_group_b3.tsv"],
        s14ab=P38C_TABLES["vfdb_b3_vf_names.tsv"],
        s14ac=P38C_TABLES["vfdb_b3_by_lens.tsv"],
        s14ad=P38C_TABLES["vfdb_b3_pathogen_species.tsv"],
        s14ae=P38C_TABLES["vfdb_surface_gene_review.tsv"],
        s14af=P38C_TABLES["vfdb_species_without_lens.tsv"],
    params:
        settings=P38C_SETTINGS,
    log:
        f"{PLOGS}/vfdb_effectors_38c.log",
    shell:
        "python -I {input.script} tables {input.contigs} {input.categories} {input.vf_names} {input.gene_lens} "
        "{input.surface} {input.species_no_lens} {input.rule_tsv} {input.s14t} {input.s4} {input.bin_map} "
        "{input.lens_by_bin} "
        "{input.s12bf} {input.s12bh} {input.by_animal} {input.samples} {PB} {params.settings:q} {P38C} "
        "> {log} 2>&1"


rule post_vfdb_effectors_38c_paper:
    """S14z-S14af numbered and captioned, in the manuscript folder of this patch."""
    input:
        tables=list(P38C_TABLES.values()),
        mapping=rules.post_vfdb_gene_lens_38c.output.gene_lens,
        numbering=NUMBERING_P38C,
    output:
        captions=f"{P38C_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P38C)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P38C):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}: change the number in "
                                 f"{NUMBERING_P38C}")
        os.makedirs(P38C_PAPER, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            if r["source"] not in P38C_TABLES:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 38c")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(P38C_TABLES[r["source"]], f"{P38C_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": P38C_TABLES[r["source"]],
                         "version": "patch 38c (group B3, toxins and effectors, check only)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

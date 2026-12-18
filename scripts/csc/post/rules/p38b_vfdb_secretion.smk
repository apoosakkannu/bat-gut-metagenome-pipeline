"""Patch 38b (Anbu, 2026-12-17; docs/csc/post/p38b_vfdb_secretion.md), CHECK ONLY: the VFDB category `Effector
delivery system` split by secretion system, and group B2, strict core virulence.

The ten most frequent group B genes of Table S14u are type II secretion (gspM, gspJ, gspG, gspH, gspK, gspF, gspL)
and type VI secretion (hcp, hcp1, hcp2), machines that harmless gut bacteria carry too, so group B overstates core
virulence. This patch adds the virulence-factor name of every gene, reports each virulence factor of group B with
its animals and the GTDB genera of its bins (the candidate list), and builds B2 = B without the secretion systems
of config/csc/post/vfdb_secretion_systems.tsv. Group B is not changed, so both readings stand side by side.

Nothing existing is rebuilt. Patch 38's S14s-S14v and its two steps are untouched; S14w is a new table that holds
S14s's rows with the new columns. Every rule reads finished files and writes only new files under
results/public_bats_csc/post/<set>/vfdb_secretion_38b/.

  post_vfdb_vf_names_38b        the gene-name-to-virulence-factor mapping from the abricate VFDB header, with the
                                secretion-system family of config/csc/post/vfdb_secretion_systems.tsv
  post_vfdb_secretion_38b       S14w-S14y from that mapping, patch 38's gene mapping and Table S14t, the contig
                                lens table and the bins of Table S4
  post_vfdb_secretion_38b_paper target: S14w-S14y numbered (config/csc/post/paper_numbering_patch38b.tsv) in
                                vfdb_secretion_38b/paper_38b/ with captions.tsv

Nothing is downloaded: the virulence-factor name stands in the sequence file beside the category.

Sorts after p11_ (S4_bins), p12_, p14_ and p38_ (P38, its mapping and S14t). Inputs are read only; new files only.
"""
P38B = f"{O}/vfdb_secretion_38b"
P38B_PAPER = f"{P38B}/paper_38b"
NUMBERING_P38B = "config/csc/post/paper_numbering_patch38b.tsv"
P38B_SECRETION = "config/csc/post/vfdb_secretion_systems.tsv"
# Anbu's count of Table S14m (17 December); the five groups of S14y must add up to it.
P38B_EXPECTED = {"hits": 19779}
P38B_SETTINGS = json.dumps({**json.loads(P38_SETTINGS), "secretion_tsv": P38B_SECRETION,
                            "split_category": "Effector delivery system", "top_b2_genes": 10,
                            "candidate_min_animals": 100, "max_genera": 12,
                            "expected": P38B_EXPECTED}, separators=(",", ":"))
P38B_TABLES = {"vfdb_category_genes_vf.tsv": f"{P38B}/vfdb_category_genes_vf.tsv",
               "vfdb_vf_name_summary.tsv": f"{P38B}/vfdb_vf_name_summary.tsv",
               "vfdb_group_b2.tsv": f"{P38B}/vfdb_group_b2.tsv"}


localrules: post_vfdb_vf_names_38b, post_vfdb_secretion_38b, post_vfdb_secretion_38b_paper


rule post_vfdb_vf_names_38b:
    """The virulence-factor name of every gene name, and its secretion-system family; read only, no download."""
    input:
        fasta=VR_DB_FASTA["vfdb"],
        categories=rules.post_vfdb_gene_categories_38.output[0],
        secretion=P38B_SECRETION,
        script=f"{POST}/vfdb_secretion_38b.py",
        helpers=[f"{POST}/vfdb_categories_38.py", f"{POST}/relative_14.py", f"{POST}/pathogen_contigs_12.py"],
    output:
        f"{P38B}/vfdb_gene_vf_names.tsv",
    params:
        settings=P38B_SETTINGS,
    log:
        f"{PLOGS}/vfdb_vf_names_38b.log",
    shell:
        "python -I {input.script} names {input.fasta} {input.categories} {input.secretion} {params.settings:q} "
        "{P38B} > {log} 2>&1"


rule post_vfdb_secretion_38b:
    """S14w-S14y: the VF name beside every gene, the candidate list, and group B2 beside group B."""
    input:
        contigs=f"{O}/stage3f_virulence_lens/virulence_lens_contigs.tsv",
        categories=rules.post_vfdb_gene_categories_38.output[0],
        vf_names=rules.post_vfdb_vf_names_38b.output[0],
        s14t=rules.post_vfdb_category_tables_38.output.s14t,
        s4=f"{O}/paper/work/S4_bins.tsv",
        secretion=P38B_SECRETION,
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        summaries=expand(f"{PB}/{{s}}/summary.tsv", s=SAMPLES),
        script=f"{POST}/vfdb_secretion_38b.py",
        helpers=[f"{POST}/vfdb_categories_38.py", f"{POST}/relative_14.py", f"{POST}/pathogen_contigs_12.py"],
    output:
        s14w=P38B_TABLES["vfdb_category_genes_vf.tsv"],
        s14x=P38B_TABLES["vfdb_vf_name_summary.tsv"],
        s14y=P38B_TABLES["vfdb_group_b2.tsv"],
    params:
        settings=P38B_SETTINGS,
    log:
        f"{PLOGS}/vfdb_secretion_38b.log",
    shell:
        "python -I {input.script} tables {input.contigs} {input.categories} {input.vf_names} {input.s14t} "
        "{input.s4} {input.by_animal} {input.samples} {PB} {params.settings:q} {P38B} > {log} 2>&1"


rule post_vfdb_secretion_38b_paper:
    """S14w-S14y numbered and captioned, in the manuscript folder of this patch."""
    input:
        tables=list(P38B_TABLES.values()),
        mapping=rules.post_vfdb_vf_names_38b.output[0],
        numbering=NUMBERING_P38B,
    output:
        captions=f"{P38B_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P38B)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P38B):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}: change the number in "
                                 f"{NUMBERING_P38B}")
        os.makedirs(P38B_PAPER, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            if r["source"] not in P38B_TABLES:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 38b")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(P38B_TABLES[r["source"]], f"{P38B_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": P38B_TABLES[r["source"]],
                         "version": "patch 38b (secretion systems and group B2, check only)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

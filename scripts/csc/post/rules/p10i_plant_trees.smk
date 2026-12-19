"""Patch 10i: a protein gene tree per plant marker, of the bat bins and the pinned reference genomes, and
Additional file 17 (docs/csc/post/p10i_plant_trees.md).

  post_plant_trees_10i_query     the panel proteins of every marker of both panels (decoys left out), the query of
                                 the reference search
  post_plant_trees_10i_reffaa    the downloaded reference proteins in one labelled FASTA, from
                                 resources/plant_marker_gene_trees/references/ (scripts/csc/fetch_plant_tree_references.sh,
                                 run by hand after approval; NO rule here downloads anything)
  post_plant_trees_10i_refhits   DIAMOND blastp of the panel proteins against the reference proteins, identity
                                 >= 60 %, query cover >= 80 %, subject cover >= 80 %
  post_plant_trees_10i_refs      one reference copy per genome and marker: the best of those hits
  post_plant_trees_10i_collect   (checkpoint) the bat protein of every marker and bin, and markers.tsv: which
                                 markers get a tree and why the others do not
  post_plant_trees_10i_tree      per marker: MAFFT --auto, then IQ-TREE -m MFP -B 1000
  post_plant_trees_10i_tables    the nearest reference of every bat sequence, the per-marker build table and the
                                 reference genomes
  post_plant_trees_10i_figures   one drawing per marker and all of them in one PDF
  post_plant_trees_10i           target: the three tables numbered and captioned with
                                 config/csc/post/paper_numbering_patch10i.tsv (Additional file 17), copied to
                                 plant_trees_10i/paper_10i/ with captions.tsv

Contigs and bins only: the inputs are the combined plant screens of the set (tables/<set>/plant_screens, written on
the login node by plant_screens.py combine), the per-sample pyrodigal proteins and DIAMOND hit tables of the screens,
and the downloaded reference proteins. Nothing read-level is read, and this file is NOT part of the chain that waits
for the function job: no rule here reads anything under function/sets/.

The bins of the left-out taxa (patch 10's excluded_bins.tsv) are not used. That file is read by PATH, not declared as
an input, so this target never plans patch 9 or patch 10; the collect step stops with an instruction when it is
missing. Set `plant_trees_excluded: NONE` in the runtime configuration to build the trees on every bin instead.

Same contract as patches 7 to 10h: new files only, except the two module rows that `mafft` and `iqtree3` need in
config/csc/tool_modules.tsv. Nothing is rebuilt and no existing output is rewritten.
"""
PT = f"{O}/plant_trees_10i"
PT_TREES = f"{PT}/trees"
PT_PAPER = f"{PT}/paper_10i"
PT_RUNS = f"{R}/plant_screens/runs"           # scripts/csc/rules/plant_screens.smk, per sample
PT_TABLES = f"{R}/{P['tables_dir']}/{SET}/plant_screens"
NUMBERING_P10I = "config/csc/post/paper_numbering_patch10i.tsv"
PT_REFERENCES = "resources/plant_marker_gene_trees/references"

# The tier of markers_by_bin.tsv the trees are built on (the pilot's primary tier, identity >= 80 %), the smallest
# tree that is built, the columns two sequences must share before their identity is reported, the outgroup genera of
# the figure and the bootstrap replicates. Overridable in the runtime configuration (config["plant_trees_10i"]).
PT_SETTINGS = {
    "tier": "primary",
    "min_sequences": 4,
    "min_columns": 200,
    "bootstrap": 1000,
    "seed": 20261212,
    "reference_identity": 60,
    "reference_cover": 80,
    "outgroup_genera": ["Pantoea", "Duffyella"],
    "highlight": "Erwinia aphidicola",
    "excluded_bins": f"{O}/excluded_bins/excluded_bins.tsv",
}
PT_SETTINGS.update(config.get("plant_trees_10i") or {})
if config.get("plant_trees_excluded"):
    PT_SETTINGS["excluded_bins"] = config["plant_trees_excluded"]
PT_SETTINGS.update({
    "ppm_faa": "resources/plant_pathogen_markers/marker_proteins.faa",
    "ppm_reference_tsv": "resources/plant_pathogen_markers/reference_proteins.tsv",
    "pam_faa": config["plant_association_markers"]["panel_faa"],
    "pam_panel_tsv": config["plant_association_markers"]["panel_tsv"],
    "reference_dir": PT_REFERENCES,
    "markers_by_bin": f"{PT_TABLES}/markers_by_bin.tsv",
    "samples_tsv": f"{R}/{P['tables_dir']}/{SET}/samples.tsv",
    "runs_dir": PT_RUNS,
})
PT_JSON = json.dumps(PT_SETTINGS, separators=(",", ":"))


def pt_rows(path=NUMBERING_P10I):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def pt_keys(wildcards):
    """The markers that get a tree, from the checkpoint's list."""
    out = checkpoints.post_plant_trees_10i_collect.get(**wildcards).output.built
    with open(out) as h:
        return [line.strip() for line in h if line.strip()]


def pt_trees(wildcards):
    return expand(f"{PT_TREES}/{{key}}.contree", key=pt_keys(wildcards))


def pt_alignments(wildcards):
    return expand(f"{PT_TREES}/{{key}}.aln.faa", key=pt_keys(wildcards))


localrules: post_plant_trees_10i_query, post_plant_trees_10i_reffaa, post_plant_trees_10i_refs, \
            post_plant_trees_10i_tables, post_plant_trees_10i


rule post_plant_trees_10i_query:
    """The panel proteins of every marker of both panels, the query of the reference search."""
    input:
        ppm="resources/plant_pathogen_markers/marker_proteins.faa",
        ppm_tsv="resources/plant_pathogen_markers/reference_proteins.tsv",
        pam=config["plant_association_markers"]["panel_faa"],
        pam_tsv=config["plant_association_markers"]["panel_tsv"],
        script=f"{POST}/plant_trees_10i.py",
    output:
        faa=f"{PT}/panel_markers.faa",
    log:
        f"{PLOGS}/plant_trees_10i.query.log",
    shell:
        "(set -e; mkdir -p {PT}; python -I {input.script} query '{PT_JSON}' {output.faa}) > {log} 2>&1"


rule post_plant_trees_10i_reffaa:
    """The downloaded reference proteins in one labelled FASTA (<accession>|<protein>|<organism>)."""
    input:
        script=f"{POST}/plant_trees_10i.py",
    output:
        faa=f"{PT}/reference_proteins.faa",
        genomes=f"{PT}/reference_genomes_all.tsv",
    params:
        # Read by path: the folder is made by scripts/csc/fetch_plant_tree_references.sh, which the user runs after
        # approving the download. The script stops with that instruction when provenance.tsv is missing.
        provenance=f"{PT_REFERENCES}/provenance.tsv",
    log:
        f"{PLOGS}/plant_trees_10i.reffaa.log",
    shell:
        "(set -e; mkdir -p {PT}; python -I {input.script} reffaa '{PT_JSON}' {output.faa} {output.genomes}) "
        "> {log} 2>&1"


rule post_plant_trees_10i_refhits:
    """DIAMOND blastp of the panel proteins against the reference proteins, at the tree thresholds."""
    input:
        query=rules.post_plant_trees_10i_query.output.faa,
        reference=rules.post_plant_trees_10i_reffaa.output.faa,
    output:
        hits=f"{PT}/reference_hits.tsv",
    params:
        work=f"{PT}/work/diamond_refs",
        identity=PT_SETTINGS["reference_identity"],
        cover=PT_SETTINGS["reference_cover"],
    threads: 8
    log:
        f"{PLOGS}/plant_trees_10i.refhits.log",
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "diamond makedb --in {input.reference} --db {params.work}/refs.dmnd --threads {threads}; "
        "diamond blastp --query {input.query} --db {params.work}/refs.dmnd --out {output.hits} "
        "--outfmt 6 qseqid sseqid pident length qcovhsp scovhsp bitscore --more-sensitive "
        "--id {params.identity} --query-cover {params.cover} --subject-cover {params.cover} "
        "--max-target-seqs 5000 --evalue 1e-10 --threads {threads} --tmpdir {params.work}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule post_plant_trees_10i_refs:
    """One reference copy per genome and marker: the best hit of that marker's panel proteins in that genome."""
    input:
        hits=rules.post_plant_trees_10i_refhits.output.hits,
        genomes=rules.post_plant_trees_10i_reffaa.output.genomes,
        faa=rules.post_plant_trees_10i_reffaa.output.faa,
        script=f"{POST}/plant_trees_10i.py",
    output:
        copies=f"{PT}/reference_copies.tsv",
        genomes=f"{PT}/reference_genomes.tsv",
    log:
        f"{PLOGS}/plant_trees_10i.refs.log",
    shell:
        "(set -e; python -I {input.script} refs '{PT_JSON}' {input.hits} {PT}) > {log} 2>&1"


checkpoint post_plant_trees_10i_collect:
    """The bat protein of every marker and bin, and which markers reach a tree."""
    input:
        markers=f"{PT_TABLES}/markers_by_bin.tsv",
        samples=f"{R}/{P['tables_dir']}/{SET}/samples.tsv",
        copies=rules.post_plant_trees_10i_refs.output.copies,
        hits=expand(f"{PT_RUNS}/{{s}}/.sample_done", s=SAMPLES),
        script=f"{POST}/plant_trees_10i.py",
    output:
        hits=f"{PT}/bat_hits.tsv",
        markers=f"{PT}/markers.tsv",
        built=f"{PT}/trees_to_build.txt",
        missing=f"{PT}/bat_hits_without_protein.tsv",
        bat=directory(f"{PT}/bat"),
    log:
        f"{PLOGS}/plant_trees_10i.collect.log",
    shell:
        "(set -e; python -I {input.script} collect '{PT_JSON}' {PT}) > {log} 2>&1"


rule post_plant_trees_10i_tree:
    """One marker: MAFFT --auto on the bat and reference sequences, then IQ-TREE -m MFP -B 1000."""
    input:
        bat=f"{PT}/bat/{{key}}.faa",
        refs=f"{PT}/refs/{{key}}.faa",
    output:
        full=f"{PT_TREES}/{{key}}.faa",
        aln=f"{PT_TREES}/{{key}}.aln.faa",
        treefile=f"{PT_TREES}/{{key}}.treefile",
        contree=f"{PT_TREES}/{{key}}.contree",
        iqtree=f"{PT_TREES}/{{key}}.iqtree",
    wildcard_constraints:
        key=r"[A-Za-z0-9_.\-]+",
    params:
        prefix=f"{PT_TREES}/{{key}}",
        bootstrap=PT_SETTINGS["bootstrap"],
        seed=PT_SETTINGS["seed"],
    threads: 4
    resources:
        mem_mb=8000,
    log:
        f"{PLOGS}/plant_trees_10i.tree.{{key}}.log",
    shell:
        "(set -e; mkdir -p {PT_TREES}; cat {input.bat} {input.refs} > {output.full}; "
        "mafft --auto --anysymbol --thread {threads} {output.full} > {output.aln}; "
        # -keep-ident so every accepted hit is a tip, as in the first manuscript's trees.
        "iqtree3 -s {output.aln} -m MFP -B {params.bootstrap} -T {threads} -seed {params.seed} -keep-ident "
        "--prefix {params.prefix} -redo) > {log} 2>&1"


rule post_plant_trees_10i_figures:
    """One drawing per marker, bat sequences in colour and bootstrap support at the nodes, and all in one PDF."""
    input:
        trees=pt_trees,
        markers=f"{PT}/markers.tsv",
        hits=f"{PT}/bat_hits.tsv",
        copies=f"{PT}/reference_copies.tsv",
        script=f"{POST}/plant_tree_figure_10i.py",
    output:
        pdf=f"{PT}/figures/plant_marker_gene_trees_10i.pdf",
        listing=f"{PT}/figures/figures.tsv",
    params:
        settings=lambda w, input, output: json.dumps(
            {"markers": input.markers, "bat_hits": input.hits, "reference_copies": input.copies,
             "outgroup_genera": PT_SETTINGS["outgroup_genera"], "highlight": PT_SETTINGS["highlight"],
             "pdf": output.pdf, "dpi": 170, "show_support": True}, separators=(",", ":")),
    log:
        f"{PLOGS}/plant_trees_10i.figures.log",
    shell:
        "({POST_TOOLS}; mkdir -p {PT}/figures; treeplot_python -I {input.script} '{params.settings}' "
        "{PT_TREES} {PT}/figures) > {log} 2>&1"


rule post_plant_trees_10i_tables:
    """The nearest reference of every bat sequence, the per-marker build table and the reference genomes."""
    input:
        trees=pt_trees,
        alignments=pt_alignments,
        figures=rules.post_plant_trees_10i_figures.output.listing,
        hits=f"{PT}/bat_hits.tsv",
        markers=f"{PT}/markers.tsv",
        copies=f"{PT}/reference_copies.tsv",
        script=f"{POST}/plant_trees_10i.py",
    output:
        nearest=f"{PT}/nearest_reference.tsv",
        build=f"{PT}/tree_build.tsv",
        summary=f"{PT}/marker_summary.tsv",
    log:
        f"{PLOGS}/plant_trees_10i.tables.log",
    shell:
        "(set -e; python -I {input.script} tables '{PT_JSON}' {PT_TREES} {PT}) > {log} 2>&1"


rule post_plant_trees_10i:
    """Additional file 17: the tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=rules.post_plant_trees_10i_tables.output,
        figures=rules.post_plant_trees_10i_figures.output,
        genomes=f"{PT}/reference_genomes.tsv",
        hits=f"{PT}/bat_hits.tsv",
        numbering=NUMBERING_P10I,
    output:
        captions=f"{PT_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = pt_rows()
        mine = {r["additional_file"] for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P10I):
                continue
            taken = {r["additional_file"] for r in pt_rows(other) if r.get("additional_file")}
            if mine & taken:
                raise ValueError(f"additional file {sorted(mine & taken)} is also numbered in {other}")
        os.makedirs(PT_PAPER, exist_ok=True)
        made = set(input.tables) | {input.genomes, input.hits}
        seen = set()
        caps = []
        for r in rows:
            src = f"{PT}/{r['source']}"
            if src not in made:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 10i")
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}.tsv", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}: change a number in {NUMBERING_P10I}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{PT_PAPER}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src,
                         "version": "patch 10i (plant marker gene trees)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

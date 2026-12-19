"""Patch 10h: the plant marker screens compared between the five diets, and Additional file 16.

  post_plant_diet_10h_tables   scripts/csc/post/plant_diet_10h.py on the set's combined plant screens
                               (tables/<set>/plant_screens/markers_by_sample.tsv, plant_screens.py combine) with the
                               diet and study of tables/<set>/samples.tsv (combine_tables.py; the sheet's diet with
                               fruit and nectar merged as plant): per-animal table, per-diet table and Kruskal-Wallis
                               tests with Benjamini-Hochberg q, for all animals, the animals with set B >= 20 Mb and
                               the animals of the two studies with more than two diets (pd_studies(): computed
                               from the same samples table), in post/<set>/plant_diet_10h/
  post_plant_diet_10h          target: the three tables numbered and captioned with
                               config/csc/post/paper_numbering_patch10h.tsv (Additional file 16), copied to
                               post/<set>/plant_diet_10h/paper_10h/ with captions.tsv

The diet_group column of markers_by_sample.tsv has three values only (plant_eating, insect_eating, other), so the
diet is read from the samples table, not from that column. Both inputs are written on the login node by the combine
scripts; no rule here makes them, and no other rule reads anything written here.

Same contract as patches 7 to 10g: new files only; nothing is rebuilt and no existing output is rewritten.
"""
PD = f"{O}/plant_diet_10h"
PD_PAPER = f"{PD}/paper_10h"
NUMBERING_P10H = "config/csc/post/paper_numbering_patch10h.tsv"
# Second animal set: set B contigs >= 500 bp of at least this many Mb (the first manuscript's 20 Mb, low_yield_mb of
# the plant screens, counted on the same set_b_mb). Third animal set: the studies with more than PD_MIN_DIETS diets
# (fruit and nectar merged as plant) among the post set's animals, read from the samples table when the job is built;
# on the CSC set these are PRJNA1185808 and PRJNA954561 (four diets each; the next study, PRJNA415003, has two).
PD_MIN_SET_B_MB = 20
PD_MIN_DIETS = 2
PD_DIET5 = {"fruit": "plant", "nectar": "plant", "insect": "insect", "blood": "blood", "meat": "meat", "fish": "fish"}
PD_SAMPLES_TABLE = f"{R}/{P['tables_dir']}/{SET}/samples.tsv"


def pd_studies(path=PD_SAMPLES_TABLE):
    """Studies with more than PD_MIN_DIETS diets among the post set's animals (the sheet's diet, plant merged)."""
    diets = {}
    with open(path, newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            if r["sample"] in SAMPLES:
                diets.setdefault(r["study"], set()).add(PD_DIET5.get(r["diet"], r["diet"]))
    studies = sorted(st for st, d in diets.items() if len(d) > PD_MIN_DIETS)
    if not studies:
        raise ValueError(f"no study with more than {PD_MIN_DIETS} diets in {path}")
    return studies


def pd_rows(path=NUMBERING_P10H):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


localrules: post_plant_diet_10h_tables, post_plant_diet_10h


rule post_plant_diet_10h_tables:
    """Per-animal, per-diet and test tables of the plant marker screens between the five diets."""
    input:
        markers=f"{R}/{P['tables_dir']}/{SET}/plant_screens/markers_by_sample.tsv",
        samples=PD_SAMPLES_TABLE,
        script=f"{POST}/plant_diet_10h.py",
    output:
        by_animal=f"{PD}/by_animal.tsv",
        by_diet=f"{PD}/by_diet.tsv",
        tests=f"{PD}/tests.tsv",
        post_samples=f"{PD}/post_set_samples.txt",
    params:
        runs=" ".join(SAMPLES),
        min_mb=PD_MIN_SET_B_MB,
        studies=lambda wc, input: " ".join(pd_studies(input.samples)),
    log:
        f"{PLOGS}/plant_diet_10h.log",
    shell:
        "(set -e; mkdir -p {PD}; printf '%s\\n' {params.runs} > {output.post_samples}; "
        "python -I {input.script} {input.markers} {input.samples} {output.post_samples} {PD} {params.min_mb} "
        "{params.studies}) > {log} 2>&1"


rule post_plant_diet_10h:
    """Additional file 16: the three tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=rules.post_plant_diet_10h_tables.output,
        numbering=NUMBERING_P10H,
    output:
        captions=f"{PD_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = pd_rows()
        mine = {r["additional_file"] for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P10H):
                continue
            taken = {r["additional_file"] for r in pd_rows(other) if r.get("additional_file")}
            if mine & taken:
                raise ValueError(f"additional file {sorted(mine & taken)} is also numbered in {other}")
        os.makedirs(PD_PAPER, exist_ok=True)
        seen = set()
        caps = []
        for r in rows:
            src = f"{PD}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of post_plant_diet_10h_tables")
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}.tsv", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}: change a number in {NUMBERING_P10H}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{PD_PAPER}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src,
                         "version": "patch 10h (plant screens by diet)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

"""Patch 27: the animal and plant pathogen calls of the second paper from a PubMed literature screen of every taxon
found, with Anbu's checked classification (Anbu, 2026-12-15; docs/csc/post/p27_pubmed_screen.md).

  post_pubmed_screen_27_tables  pubmed_tables_27.py: the counts per species and query group, the example titles, the
                                checked classification as given, the per-diet chi-square and the per-animal tests
  post_pubmed_screen_27         target: those tables numbered with config/csc/post/paper_numbering_patch27.tsv,
                                copied to post/<set>/pubmed_screen_27/paper_27/ with captions.tsv

Two steps, and only the second one is in this file.

  Step 1, by hand on the LOGIN NODE (the compute nodes have no route to eutils.ncbi.nlm.nih.gov):
      scripts/csc/post/pubmed_screen_27.py writes pubmed_counts.tsv and pubmed_titles.tsv into
      post/<set>/pubmed_screen_27/fetch/. It is restart-safe. Asking for this target before that - a dry run is
      enough - stops with the exact command, built by p27_fetch_command() below.
  Step 2, in the job, here:
      the two files are read as they are. NO RULE OF THIS PATCH QUERIES ANYTHING.

Beside the calls, two published 16S pathogen lists (MBPD and NEMESISdb) are cross-checked into the columns in_MBPD
and in_NEMESISdb of S12at. A COMPARISON ONLY: no rule here lets a list change a call. The list files are not in this
repository (licence note in config/csc/post/external_pathogen_lists.tsv); a missing folder or file leaves its column
empty and is reported in external_lists_status.tsv, and the target still runs.

Sorts after p12_, p17_ and p26_ (P12, P17, P26 and P12_SETTINGS are used) and before p2_ to p9_. The taxa screened are
patch 26's taxa_found.tsv (S12an) and the presence rule is patch 26's screen(), imported unchanged, so the pathogen
counts sit on exactly the taxa of S12an. Inputs are read only. New files only.
"""
P27 = f"{O}/pubmed_screen_27"
P27_FETCH = f"{P27}/fetch"
P27_PAPER = f"{P27}/paper_27"
NUMBERING_P27 = "config/csc/post/paper_numbering_patch27.tsv"
P27_EXTRA = "config/csc/post/pubmed_extra_species.tsv"
P27_CALLS = "config/csc/post/pathogen_calls_animal_plant.tsv"
P27_LISTS_CFG = "config/csc/post/external_pathogen_lists.tsv"
P27_PLANT_GENERA = "config/csc/post/plant_pathogen_genera.tsv"
# The two published 16S pathogen lists are a comparison only and are NOT in this repository (licence note in
# P27_LISTS_CFG). A missing folder or file leaves its column empty and is reported in external_lists_status.tsv; the
# step does not stop, so the target runs with or without them.
P27_LISTS_DIR = P.get("external_pathogen_lists_dir", "resources/csc/post/external_pathogen_lists")
P27_COUNTS = f"{P27_FETCH}/pubmed_counts.tsv"
P27_TITLES = f"{P27_FETCH}/pubmed_titles.tsv"
P27_TABLES = ["pubmed_counts_by_species", "pubmed_titles_by_species", "pathogen_calls",
              "pathogen_calls_species_diet", "pathogen_calls_per_animal"]
P27_SIDE = ["calls_check", "pathogen_calls_with_lists", "external_lists_status",
            "pathogen_calls_human_draft", "human_call_vs_bartlett", "calls_vs_lists",
            "calls_count_mismatch"]

# min_bp, n_perm and seed as patch 12 / patch 17; main_rule and min_carriers_test as patch 26, so the presence of a
# species here is the presence of Table S12an. The call classes are Anbu's; only established and emerging count as a
# pathogen, needs_check is open and counted nowhere.
# human_list_table: the number S12ar's `source` cells give the human-pathogen list, from the numbering files
# (patch 34; the network step wrote S12ao, which patch 33 replaced with S12bf).
P27_SETTINGS = json.dumps({**{k: json.loads(P12_SETTINGS)[k] for k in ("min_bp", "n_perm", "seed")},
                           "human_list_table": p21_number("paper_numbering_patch33.tsv",
                                                          "human_pathogens_combined.tsv"),
                           "main_rule": "0.05pct_set_b", "min_carriers_test": 5,
                           "host_groups": ["animal", "plant", "human"],
                           "established_min_papers": 3, "names_dropped_shown": 5,
                           "enforce_call_from_count": True,
                           "pathogen_calls": ["established", "emerging"],
                           "calls": ["established", "emerging", "beneficial_or_commensal", "no_evidence",
                                     "needs_check"],
                           "open_calls": ["needs_check"],
                           "name_classes": ["scientific name", "synonym", "equivalent name"]},
                          separators=(",", ":"))
# The screen's own settings: the 5-animal cut-off Anbu searched on 15 December, patch 26's name classes, and the
# number of example papers per species and host group.
def p27_plant_genera(path=P27_PLANT_GENERA):
    """The genus names of config/csc/post/plant_pathogen_genera.tsv (patch 28, request D3b)."""
    with open(path, newline="") as h:
        return [r["genus"].strip() for r in csv.DictReader((line for line in h if not line.startswith("#")),
                                                           delimiter="\t") if r.get("genus", "").strip()]


# `human_list_table` is the number of the table holding the human-pathogen list, written into the `source` text of
# Table S12ar. Taken from the numbering files (patch 34, 17 December) so it follows a renumbering: it said S12ao,
# which patch 33 replaced with S12bf. A species_to_search.tsv written before patch 34 still reads correctly, since
# searched_because matches the phrase and not the number - but its `source` cells keep the old number until step 1
# is run again.
P27_FETCH_SETTINGS = json.dumps({"min_animals": 5, "include_pathogen_list_species": True,
                                 "human_list_table": p21_number("paper_numbering_patch33.tsv",
                                                                "human_pathogens_combined.tsv"),
                                 "plant_genera": p27_plant_genera(),
                                 "name_classes": ["scientific name", "synonym", "equivalent name"],
                                 "max_names_per_query": 10, "retmax_counts": 5, "retmax_titles": 8,
                                 "title_groups": ["animal", "plant", "human"]}, separators=(",", ":"))


def p27_fetch_command():
    """The login-node command of step 1, printed when its two files are missing."""
    return (f"NCBI_EMAIL=<your address> [NCBI_API_KEY=<key>] python3 -I {POST}/pubmed_screen_27.py "
            f"{P26}/taxa_found.tsv {P27_EXTRA} {P26_K2DB}/names.dmp {P26_K2DB}/nodes.dmp "
            f"'{P27_FETCH_SETTINGS}' {P27_FETCH}")


def p27_list_files(_wildcards=None):
    """The list files of P27_LISTS_CFG that are in P27_LISTS_DIR, as tracked inputs of the tables rule.

    They are untracked resources that may or may not be there, so only the files that exist are returned: putting a
    list into the folder then changes the rule's input set and the tables are written again, instead of the step
    silently keeping the run that had no list (patch 28). A missing file still leaves its column empty."""
    if P27_LISTS_DIR == "-" or not os.path.isdir(P27_LISTS_DIR):
        return []
    out = []
    with open(P27_LISTS_CFG, newline="") as h:
        for r in csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"):
            path = os.path.join(P27_LISTS_DIR, (r.get("file") or "").strip())
            if os.path.exists(path) and path not in out:
                out.append(path)
    return sorted(out)


def p27_fetched(_wildcards=None):
    """pubmed_counts.tsv and pubmed_titles.tsv of step 1, or a WorkflowError naming the command that writes them."""
    missing = [p for p in (P27_COUNTS, P27_TITLES) if not os.path.exists(p)]
    if missing:
        raise WorkflowError(
            "patch 27: the PubMed screen has not been run yet, " + ", ".join(missing) + " is missing.\n"
            "Step 1 needs the internet and runs on the CSC LOGIN NODE, not in this job:\n\n  "
            + p27_fetch_command() + "\n\n"
            "It is safe to stop and start again. Then submit this target as usual.")
    return [P27_COUNTS, P27_TITLES]


localrules: post_pubmed_screen_27_tables, post_pubmed_screen_27


rule post_pubmed_screen_27_tables:
    """The numbered tables of the screen: the counts and titles of step 1, Anbu's classification read as given, and
    the per-diet and per-animal tests on the taxa of Table S12an."""
    input:
        fetched=p27_fetched,
        calls=P27_CALLS,
        lists_cfg=P27_LISTS_CFG,
        lists=p27_list_files,
        genera=P27_PLANT_GENERA,
        taxa=f"{P26}/taxa_found.tsv",
        names=f"{P26_K2DB}/names.dmp",
        nodes=f"{P26_K2DB}/nodes.dmp",
        p12=f"{P12}/by_animal.tsv",
        p17=f"{P17}/taxa_richness_by_animal.tsv",
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        script=f"{POST}/pubmed_tables_27.py",
        screen=f"{POST}/pubmed_screen_27.py",
        helper=f"{POST}/pathogen_contigs_12.py",
        p26=f"{POST}/human_pathogen_screen_26.py",
    output:
        [f"{P27}/{n}.tsv" for n in P27_TABLES + P27_SIDE],
    params:
        settings=P27_SETTINGS,
    log:
        f"{PLOGS}/pubmed_screen_27.log",
    shell:
        "python -I {input.script} {P27_COUNTS} {P27_TITLES} {input.calls} {input.taxa} {input.names} "
        "{input.nodes} {input.lists_cfg} {P27_LISTS_DIR} {input.p12} {input.p17} {PB} '{params.settings}' "
        "{P27} > {log} 2>&1"


rule post_pubmed_screen_27:
    """The patch 27 tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P27}/{n}.tsv" for n in P27_TABLES],
        numbering=NUMBERING_P27,
    output:
        captions=f"{P27_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P27)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P27):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P27_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P27}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 27")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P27_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src,
                         "version": "patch 27 (PubMed animal and plant pathogen screen)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

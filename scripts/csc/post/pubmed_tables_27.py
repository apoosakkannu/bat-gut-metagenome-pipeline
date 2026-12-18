"""Patch 27, step 2 of 2: the numbered tables of the animal and plant pathogen screen (Anbu, 2026-12-15;
docs/csc/post/p27_pubmed_screen.md).

usage: python3 -I pubmed_tables_27.py COUNTS TITLES CALLS TAXA_ALL NAMES_DMP NODES_DMP LISTS_CONFIG LISTS_DIR \
                                      P12_BY_ANIMAL P17_BY_ANIMAL SAMPLES_DIR SETTINGS_JSON OUT_DIR

COUNTS and TITLES are pubmed_counts.tsv and pubmed_titles.tsv of step 1 (pubmed_screen_27.py, run by hand on the
login node). Nothing here touches the network.

CALLS is config/csc/post/pathogen_calls_animal_plant.tsv, Anbu's checked classification. IT IS READ AS GIVEN. No call
is recomputed, and `n_supporting_papers` and `supporting_PMIDs` are his, not the PubMed counts of step 1: the counts
are the search result, the call is the reading of the titles. The step only checks the table's shape (known columns,
known calls, one row per species and host group, every species searched in step 1) and stops on a mismatch, so a hand
edit that drifts from the screen is caught instead of being carried into a table.

Patch 28 puts HUMANS on the same screen as animals and plants: `human` is a third host group everywhere, under the
same call rule. The pipeline still writes no call. Two unnumbered side files are the starting point for the reading:
pathogen_calls_human_draft.tsv applies the rule to the PubMed `human` record count and is ready to be pasted under
the config file, and human_call_vs_bartlett.tsv puts that draft beside patch 26's Bartlett et al. 2022 status and
marks the three groups to check by hand - on the list as established with fewer than three human papers, on the list
as putative with three or more, and not on the list with three or more. A record count is not a report of disease,
which is exactly why the draft is a draft.

  established              at least 3 independent reports of disease in that host group
  emerging                 1 or 2 such reports
  beneficial_or_commensal  biocontrol, plant-growth-promoting, symbiont and gut-commensal papers only; these do not
                           count as reports of disease
  no_evidence              no report of disease in that host group
  needs_check              open, still to be read; counted in no table of this patch (the five needs_check_no_title
                           rows of the 15 December draft)

Two published 16S pathogen lists are cross-checked beside the calls, A COMPARISON ONLY: nothing here changes a call.
LISTS_CONFIG is config/csc/post/external_pathogen_lists.tsv, which names the lists, their citation and the column
each one fills; LISTS_DIR is the folder holding the list files themselves, which are NOT in this repository (see the
licence note in LISTS_CONFIG). Pass `-` for LISTS_DIR, or leave a file out of it, and that column stays empty and the
step says so in external_lists_status.tsv instead of stopping.

  in_MBPD         the host type of MBPD (Animal, Zoonotic, Plant; several joined with ";"), empty when not listed
  in_NEMESISdb    Human, Fish and/or Crustacean, empty when not listed

A list name is matched to a species taxon number with PATCH 26'S RULE (names.dmp scientific names, synonyms and
equivalent names, lifted to the species through nodes.dmp), not by exact name, so Mycoplasma synoviae reaches
Mycoplasmopsis synoviae and Haemophilus parasuis reaches Glaesserella parasuis. Both lists hold harmless species
(Bacillus subtilis, Lactococcus lactis, Enterococcus hirae), which is why they are a comparison and not a call.

The animals, the diets and the presence of a species in an animal are patch 26's, imported unchanged from
human_pathogen_screen_26.py, which reads them with patch 17's rule out of S12ai and stops on a mismatch. So the
pathogen counts of this patch sit on exactly the same taxa as S12an.

Tables (numbered in config/csc/post/paper_numbering_patch27.tsv)
  pubmed_counts_by_species.tsv       S12ar  PubMed counts per species and query group, with the exact query text and
                                            the search date, and the GTDB-Tk name beside the NCBI name
  pubmed_titles_by_species.tsv       S12as  the example papers of the animal and plant searches: PMID, year, journal
                                            and full title
  pathogen_calls.tsv                 S12at  the checked classification as given, with the taxon number, the GTDB-Tk
                                            name, the animals the species was found in and the counts of S12ar
  pathogen_calls_species_diet.tsv    S12au  the established and emerging species per diet, with the Pearson
                                            chi-square of the share of carrier animals and q_bh_asymptotic
  pathogen_calls_per_animal.tsv      S12av  established and emerging animal and plant pathogens per animal, compared
                                            between the diets in the three animal sets of patch 12
  pathogen_calls_with_lists.tsv             not numbered: config/csc/post/pathogen_calls_animal_plant.tsv exactly as
                                            given plus in_MBPD and in_NEMESISdb, ready to be copied back over it
  calls_check.tsv                           not numbered: what the loaded table holds, per call class and host group
  calls_count_mismatch.tsv                  not numbered: rows whose call the number of supporting papers does not
                                            give; the step stops on them (patch 28)
  external_lists_status.tsv                 not numbered: each list's file, whether it was read, how many of its
                                            names resolved, and how its entries fall over the call classes
  pathogen_calls_human_draft.tsv            not numbered: the draft human rows to check and paste (patch 28)
  human_call_vs_bartlett.tsv                not numbered: the draft beside the Bartlett status, with the groups to
                                            check by hand (patch 28)
  calls_vs_lists.tsv                        not numbered: how the species of Bartlett et al. 2022, MBPD and
                                            NEMESISdb fall over the calls, per host group (patch 28)

Standard library only. Reads only; writes into OUT_DIR.
"""
import csv
import importlib.util
import json
import re
import os
import sys

# names_dropped of a species such as Salmonella enterica is 301,542 characters, far over the csv module's default
# field limit. Set before any table is read (the limit is a property of the csv module, not of a reader).
csv.field_size_limit(10 ** 9)

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = _load("pathogen_contigs_12")
P26 = _load("human_pathogen_screen_26")
read, write, fmt = P12.read, P12.write, P12.fmt
DIET_ORDER = P12.DIET_ORDER

HOST_GROUPS = ["animal", "plant", "human"]        # patch 28: humans on the same screen as animals and plants
PATHOGEN_CALLS = ["established", "emerging"]
LIST_SOURCE = re.compile(r"(on the human pathogen list of Table )S12[a-z]+")
DEFAULTS = {"human_list_table": "S12bf", "min_bp": 500, "main_rule": "0.05pct_set_b", "min_carriers_test": 5, "n_perm": 10000, "seed": 7,
            "host_groups": HOST_GROUPS, "pathogen_calls": PATHOGEN_CALLS,
            "established_min_papers": 3, "names_dropped_shown": 5, "enforce_call_from_count": True,
            "calls": ["established", "emerging", "beneficial_or_commensal", "no_evidence", "needs_check"],
            "open_calls": ["needs_check"],
            "name_classes": ["scientific name", "synonym", "equivalent name"],
            "second_pass_name_classes": ["synonym", "authority", "equivalent name"]}
CALL_COLS = ["species", "taxid", "host_group", "call", "n_supporting_papers", "supporting_PMIDs", "note"]
# Patch 28: the papers read that were NOT judged to describe disease in that host group. Optional in the file so an
# older copy still loads; always written into S12at.
OTHER_COL = "other_papers_read"
LIST_COLS = ["in_MBPD", "in_NEMESISdb"]          # comparison only; never part of a call


def die(msg):
    sys.exit(f"pubmed_tables_27: {msg}")


def clean(s):
    return " ".join((s or "").replace("\u00a0", " ").split())


# ---- the inputs ------------------------------------------------------------------------------------------------------
def load_counts(path):
    rows = read(path)
    if not rows:
        die(f"{path} has no row (run step 1 on the login node first)")
    for c in ("ncbi_name", "taxid", "search_date"):
        if c not in rows[0]:
            die(f"{path} has no column {c}")
    groups = [c[:-2] for c in rows[0] if c.endswith("_n") and f"{c[:-2]}_query" in rows[0]]
    if not groups:
        die(f"{path} has no <group>_n / <group>_query pair")
    by_taxid = {}
    for r in rows:
        if r["taxid"] in by_taxid:
            die(f"{path} has two rows for taxon {r['taxid']} ({r['ncbi_name']}); "
                f"delete the file and run step 1 again")
        by_taxid[r["taxid"]] = r
    return by_taxid, groups


def call_from_count(n, st, call):
    """The call the number of supporting papers allows (patch 28, D5).

    established at least `established_min_papers` (3) independent reports of disease in that host group, emerging 1
    or 2, and no report at all leaves the three calls that are not a pathogen call. `n_supporting_papers` and
    `supporting_PMIDs` hold ONLY the papers judged to describe disease in that host group; everything else read goes
    into `other_papers_read`, which is why the call can be checked against the count at all."""
    if n >= st["established_min_papers"]:
        return "established"
    if n >= 1:
        return "emerging"
    return call if call not in PATHOGEN_CALLS else "a call that is not established or emerging"


def load_calls(path, counts, st, out_dir):
    rows = read(path)
    if not rows:
        die(f"{path} has no row")
    miss = [c for c in CALL_COLS if c not in rows[0]]
    if miss:
        die(f"{path} has no column {miss}; the columns are {CALL_COLS}")
    by_name = {}
    for t, r in counts.items():
        by_name.setdefault(clean(r["ncbi_name"]).lower(), []).append(t)
    out, seen = [], {}
    for i, r in enumerate(rows, 1):
        sp, hg, call = clean(r["species"]), clean(r["host_group"]), clean(r["call"])
        if hg not in st["host_groups"]:
            die(f"row {i} ({sp}): host_group {hg!r} is none of {st['host_groups']}")
        if call not in st["calls"]:
            die(f"row {i} ({sp}): call {call!r} is none of {st['calls']}")
        if (sp.lower(), hg) in seen:
            die(f"{sp} has two {hg} rows in {path} (rows {seen[(sp.lower(), hg)]} and {i})")
        seen[(sp.lower(), hg)] = i
        taxid = clean(r["taxid"])
        if not taxid:
            cand = by_name.get(sp.lower(), [])
            if len(cand) != 1:
                die(f"row {i} ({sp}, {hg}): no taxid in the table and the name matches "
                    f"{len(cand)} species of the screen; write the taxon number into {path}")
            taxid = cand[0]
        if taxid not in counts:
            die(f"row {i} ({sp}, {hg}): taxon {taxid} was not searched in step 1; "
                f"either it is not in the screen or the two files are from different runs")
        out.append({**r, "species": sp, "host_group": hg, "call": call, "taxid": taxid, "row_in_table": i,
                    OTHER_COL: clean(r.get(OTHER_COL, ""))})
    bad = []
    for r in out:
        n = num(r.get("n_supporting_papers"))
        want = call_from_count(n, st, r["call"])
        if want != r["call"]:
            bad.append({"row_in_table": r["row_in_table"], "species": r["species"], "host_group": r["host_group"],
                        "call": r["call"], "n_supporting_papers": n,
                        "call_the_count_gives": want,
                        "supporting_PMIDs_n": len([x for x in (r.get("supporting_PMIDs") or "")
                                                   .replace(";", ",").split(",") if x.strip()]),
                        "other_papers_read_n": len([x for x in (r.get(OTHER_COL) or "")
                                                    .replace(";", ",").split(",") if x.strip()])})
    write(f"{out_dir}/calls_count_mismatch.tsv",
          ["row_in_table", "species", "host_group", "call", "n_supporting_papers", "call_the_count_gives",
           "supporting_PMIDs_n", "other_papers_read_n"], bad)
    if bad and st["enforce_call_from_count"]:
        die(f"{len(bad)} rows of {path} have a call the number of supporting papers does not give "
            f"({st['established_min_papers']} or more reports of disease = established, 1 or 2 = emerging). "
            f"They are in {out_dir}/calls_count_mismatch.tsv. Keep in n_supporting_papers and supporting_PMIDs only "
            f"the papers that describe disease in that host group, put the rest in {OTHER_COL}, and set the call "
            f"from what is left.")
    if bad:
        print(f"WARNING: {len(bad)} rows have a call the paper count does not give "
              f"(calls_count_mismatch.tsv); enforce_call_from_count is off")
    return out


# ---- the two published 16S pathogen lists (a comparison, never a call) -----------------------------------------------
def load_list_config(path):
    rows = read(path)
    if not rows:
        die(f"{path} has no row")
    miss = [c for c in ("column", "file", "format", "value", "name_column", "value_column") if c not in rows[0]]
    if miss:
        die(f"{path} has no column {miss}")
    for r in rows:
        if clean(r["column"]) not in LIST_COLS:
            die(f"{path}: column {r['column']!r} is none of {LIST_COLS}")
        if clean(r["format"]) not in ("tsv", "lines"):
            die(f"{path}: format {r['format']!r} is neither tsv nor lines")
    return rows


def list_entries(cfg_row, lists_dir):
    """[(name, value)] of one list file, or None when the file is not there."""
    path = os.path.join(lists_dir, clean(cfg_row["file"]))
    if lists_dir == "-" or not os.path.exists(path):
        return None, path
    out = []
    if clean(cfg_row["format"]) == "tsv":
        for r in read(path):
            for c in (cfg_row["name_column"], cfg_row["value_column"]):
                if c not in r:
                    die(f"{path} has no column {c}")
            name, value = clean(r[cfg_row["name_column"]]), clean(r[cfg_row["value_column"]])
            if name:
                out.append((name, value))
    else:
        value = clean(cfg_row["value"])
        with open(path, encoding="utf-8", errors="replace") as h:
            for line in h:
                line = line.strip()
                if not line or line.startswith("#") or line.startswith(">"):
                    continue
                name = clean(line.replace(",", "\t").split("\t")[0])
                if name and name.lower() not in ("species", "name", "scientific_name"):
                    out.append((name, value))
    return out, path


def external_lists(cfg_path, lists_dir, names_path, nodes_path, calls, st, out):
    """taxid -> {column: "value;value"} for the species of the classification, plus external_lists_status.tsv.

    A list name is resolved with patch 26's rule: names.dmp over the name classes, lifted to the species through
    nodes.dmp. Only the species of the classification table are looked up in the result, so no list is reproduced."""
    cfg = load_list_config(cfg_path)
    mine = {r["taxid"] for r in calls}
    by_taxid, status = {}, []
    by_name = sci = nodes = by_short = None
    for r in cfg:
        col, entries, path = clean(r["column"]), *list_entries(r, lists_dir)
        if entries is None:
            status.append({"column": col, "list": clean(r.get("list", "")), "file": path, "read": "no",
                           "reason": "the file is not there (the lists are not in this repository)",
                           "entries": "NA", "names_resolved": "NA", "names_resolved_pass1": "NA",
                           "names_resolved_pass2": "NA", "names_unresolved": "NA",
                           "species_of_the_classification_listed": "NA",
                           **{f"listed_and_{c}": "NA" for c in st["calls"]}})
            continue
        if by_name is None:                                       # loaded once, and only when a list is really read
            by_name, sci, by_short = P26.load_names(names_path, st["name_classes"],
                                                    st["second_pass_name_classes"])
            nodes = P26.load_nodes(nodes_path)
        hit, unresolved, by_pass = {}, 0, {"1": 0, "2": 0}
        for name, value in entries:
            # Patch 28: the same two passes as patch 26's list. Pass 2 only runs when pass 1 resolves nothing, and
            # these columns are a comparison, so a wider match here can never move a call.
            taxids = []
            for t in by_name.get(P26.key(name), []):
                sp = P26.to_species(t, nodes)
                if sp and sp not in taxids:
                    taxids.append(sp)
            which = "1"
            if not taxids:
                for t in by_short.get(P26.key(name), []):
                    sp = P26.to_species(t, nodes)
                    if sp and sp not in taxids:
                        taxids.append(sp)
                which = "2"
            if not taxids:
                unresolved += 1
                continue
            by_pass[which] += 1
            for t in taxids:
                if value:
                    hit.setdefault(t, set()).add(value)
                else:
                    hit.setdefault(t, set())
        for t, values in hit.items():
            if t in mine:
                by_taxid.setdefault(t, {})[col] = ";".join(sorted(values))
        listed = {t for t in mine if t in hit}
        status.append({"column": col, "list": clean(r.get("list", "")), "file": path, "read": "yes", "reason": "",
                       "entries": len(entries), "names_resolved": len(entries) - unresolved,
                       "names_resolved_pass1": by_pass["1"], "names_resolved_pass2": by_pass["2"],
                       "names_unresolved": unresolved,
                       "species_of_the_classification_listed": len(listed),
                       **{f"listed_and_{c}": len({r2["taxid"] for r2 in calls
                                                  if r2["call"] == c and r2["taxid"] in listed})
                          for c in st["calls"]}})
    write(f"{out}/external_lists_status.tsv",
          ["column", "list", "file", "read", "reason", "entries", "names_resolved", "names_resolved_pass1",
           "names_resolved_pass2", "names_unresolved",
           "species_of_the_classification_listed"] + [f"listed_and_{c}" for c in st["calls"]], status)
    for r in status:
        if r["read"] == "yes":
            print(f"{r['column']}: {r['species_of_the_classification_listed']} of the classification's species are "
                  "listed (" + ", ".join(f"{c} {r[f'listed_and_{c}']}" for c in st["calls"]) + "); "
                  f"{r['names_unresolved']} of {r['entries']} list names resolve to no species taxon number "
                  f"({r['names_resolved_pass1']} matched on the full name, {r['names_resolved_pass2']} on the name "
                  f"before the authority)")
        else:
            print(f"{r['column']}: not read, {r['reason']} ({r['file']}); the column stays empty")
    return by_taxid


# ---- the tables ------------------------------------------------------------------------------------------------------
def main(counts_path, titles_path, calls_path, taxa_path, names_path, nodes_path, lists_cfg, lists_dir,
         p12_path, p17_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    os.makedirs(out, exist_ok=True)
    counts, groups = load_counts(counts_path)
    calls = load_calls(calls_path, counts, st, out)
    lists = external_lists(lists_cfg, lists_dir, names_path, nodes_path, calls, st, out)

    taxa = {r["taxid"]: r for r in read(taxa_path) if r.get("rank") == "species"}
    gtdb = {t: clean(r.get("gtdb_tk_name", "")) for t, r in taxa.items()}
    # Patch 26's screen against Bartlett et al. 2022, carried beside the calls AS A COMPARISON ONLY.
    bartlett = {t: {"on_pathogen_list": clean(r.get("on_pathogen_list", "")),
                    "pathogen_status": clean(r.get("pathogen_status", ""))} for t, r in taxa.items()}

    # the animals, the diets and the presence of a taxon: patch 26's, unchanged
    p12 = {r["sample"]: r for r in read(p12_path)}
    p17 = read(p17_path)
    if not p17:
        die(f"{p17_path} has no animal")
    need_col = f"contigs_needed_{st['main_rule']}"
    if need_col not in p17[0]:
        die(f"{p17_path} has no column {need_col} (patch 17 S12ai under rule {st['main_rule']})")
    animals = []
    for r in p17:
        m = p12.get(r["sample"])
        if m is None:
            die(f"{r['sample']} of {p17_path} is not in {p12_path}")
        animals.append({**m, **r})
    diet_of = {a["sample"]: a["diet"] for a in animals}
    diets = [d for d in DIET_ORDER if d in diet_of.values()]
    present, names, _parent = P26.screen(animals, sdir, st)
    animals_of = {}
    for s, got in present.items():
        for k in got:
            if k[0] == "S":
                animals_of.setdefault(k[1], []).append(s)

    because = {t: searched_because(r.get("source", "")) for t, r in counts.items()}
    counts_table(counts, groups, gtdb, animals_of, calls, bartlett, st, out)
    titles_table(titles_path, counts, gtdb, because, out)
    calls_table(calls, counts, groups, gtdb, animals_of, lists, bartlett, because, st, out)
    calls_with_lists(calls_path, calls, lists, out)
    species_diet(calls, counts, gtdb, because, present, animals, diet_of, diets, st, out)
    per_animal(calls, present, animals, diet_of, st, out)
    check_table(calls, st, out)
    human_draft(counts, calls, gtdb, bartlett, st, out)
    calls_vs_lists(counts, calls, lists, bartlett, st, out)

    n = {c: sum(1 for r in calls if r["call"] == c) for c in st["calls"]}
    print(f"species searched in step 1: {len(counts)}; rows of the checked table loaded: {len(calls)} "
          f"({len({r['species'] for r in calls})} species)")
    print("calls: " + ", ".join(f"{c} {n[c]}" for c in st["calls"]))
    for hg in st["host_groups"]:
        print(f"  {hg}: " + ", ".join(f"{c} {sum(1 for r in calls if r['host_group'] == hg and r['call'] == c)}"
                                      for c in st["calls"]))
    print(f"open calls ({', '.join(st['open_calls'])}) are in no count of S12au or S12av")


def searched_because(source):
    """The reasons a species is in the screen, read off step 1's `source` (patch 28, request D3b).

    at_least_5_animals, bartlett_list, plant_genus, extra_list; joined with ";" when more than one applies."""
    src, why = clean(source), []
    if "animals" in src and src.startswith("taxa_all_ncbi"):
        why.append("at_least_5_animals")
    # the PHRASE, not the table number: patch 34 (17 December) made the number a setting of step 1, so a
    # species_to_search.tsv written before it (which says Table S12ao) and one written after (S12bf) both read here
    if "on the human pathogen list of Table" in src:
        why.append("bartlett_list")
    if "plant-pathogen genus" in src:
        why.append("plant_genus")
    if src.startswith("pubmed_extra_species"):
        why.append("extra_list")
    return ";".join(why) or "unknown"


def dropped_cell(value, show):
    """The count and the first `show` of the names step 1 did not put into the query.

    The whole list belongs in pubmed_names.tsv, one row per name: for Salmonella enterica it is 301,542 characters,
    and an Excel cell holds 32,767 (patch 28)."""
    names = [n.strip() for n in (value or "").split(";") if n.strip()]
    shown = "; ".join(names[:show]) + (f"; ... ({len(names) - show} more)" if len(names) > show else "")
    return str(len(names)), shown


def counts_table(counts, groups, gtdb, animals_of, calls, bartlett, st, out):
    """S12ar: the PubMed counts per species and query group, with the exact query text and the search date."""
    call_of = {}
    for r in calls:
        call_of.setdefault(r["taxid"], {})[r["host_group"]] = r["call"]
    rows = []
    for t, r in counts.items():
        n_dropped, shown = dropped_cell(r.get("names_dropped", ""), st["names_dropped_shown"])
        rows.append({"ncbi_name": r["ncbi_name"], "gtdb_tk_name": gtdb.get(t, ""), "taxid": t,
                     "rank": r.get("rank", "species"), "animals": r.get("animals", len(animals_of.get(t, []))),
                     "found_on_contigs": r.get("found_on_contigs", ""),
                     # patch 34: step 1's `source` names the table number current when the network step ran (S12ao
                     # in a species_to_search.tsv of 15-16 December); S12ar writes the CURRENT one, so the
                     # network step does not have to run again after a renumbering
                     "source": LIST_SOURCE.sub(lambda m: m.group(1) + st["human_list_table"], r.get("source", "")),
                     "searched_because": searched_because(r.get("source", "")),
                     "on_bartlett_list": bartlett.get(t, {}).get("on_pathogen_list", ""),
                     "bartlett_status": bartlett.get(t, {}).get("pathogen_status", ""),
                     "search_date": r["search_date"], "names_in_query_n": r.get("names_in_query_n", ""),
                     "names_in_query": r.get("names_in_query", ""),
                     "names_dropped_n": n_dropped, "names_dropped_first": shown,
                     **{c: r.get(c, "") for g in groups for c in (f"{g}_n", f"{g}_pmids", f"{g}_query")},
                     **{f"call_{hg}": call_of.get(t, {}).get(hg, "") for hg in HOST_GROUPS}})
    rows.sort(key=lambda r: (-int(r["animals"] or 0), r["ncbi_name"]))
    cols = ["ncbi_name", "gtdb_tk_name", "taxid", "rank", "animals", "found_on_contigs", "source",
            "searched_because", "on_bartlett_list", "bartlett_status", "search_date",
            "names_in_query_n", "names_in_query", "names_dropped_n", "names_dropped_first"] \
        + [c for g in groups for c in (f"{g}_n", f"{g}_pmids", f"{g}_query")] \
        + [f"call_{hg}" for hg in HOST_GROUPS]
    write(f"{out}/pubmed_counts_by_species.tsv", cols, rows)


def titles_table(titles_path, counts, gtdb, because, out):
    """S12as: the example papers of the animal and plant searches, full titles."""
    rows = []
    for r in read(titles_path):
        t = r["taxid"]
        if t not in counts:
            die(f"{titles_path}: taxon {t} ({r['ncbi_name']}) is in no row of the counts table")
        rows.append({"ncbi_name": r["ncbi_name"], "gtdb_tk_name": gtdb.get(t, ""), "taxid": t,
                     "searched_because": because.get(t, ""),
                     "host_group": r["host_group"], "rank_in_result": r["rank_in_result"], "pmid": r["pmid"],
                     "year": r.get("year", ""), "journal": r.get("journal", ""), "title": r["title"],
                     "search_date": r.get("search_date", "")})
    rows.sort(key=lambda r: (r["ncbi_name"], r["host_group"], int(r["rank_in_result"] or 0)))
    write(f"{out}/pubmed_titles_by_species.tsv",
          ["ncbi_name", "gtdb_tk_name", "taxid", "searched_because", "host_group", "rank_in_result", "pmid", "year",
           "journal", "title", "search_date"], rows)


def calls_table(calls, counts, groups, gtdb, animals_of, lists, bartlett, because, st, out):
    """S12at: the checked classification exactly as given, with the screen's numbers beside it."""
    rows = []
    for r in calls:
        t = r["taxid"]
        c = counts[t]
        pm = [p for p in (r.get("supporting_PMIDs") or "").replace(";", ",").split(",") if p.strip()]
        op = [p.strip() for p in (r.get(OTHER_COL) or "").replace(";", ",").split(",") if p.strip()]
        rows.append({"species": r["species"], "gtdb_tk_name": gtdb.get(t, ""), "taxid": t,
                     "searched_because": because.get(t, ""),
                     "host_group": r["host_group"], "call": r["call"],
                     "counts_as_pathogen": "yes" if r["call"] in st["pathogen_calls"] else "no",
                     "open": "yes" if r["call"] in st["open_calls"] else "no",
                     "n_supporting_papers": clean(r.get("n_supporting_papers", "")),
                     "supporting_PMIDs": ",".join(p.strip() for p in pm),
                     "supporting_PMIDs_n": len(pm),
                     "other_papers_read": ",".join(op),
                     "other_papers_read_n": len(op),
                     "note": clean(r.get("note", "")),
                     "on_bartlett_list": bartlett.get(t, {}).get("on_pathogen_list", ""),
                     "bartlett_status": bartlett.get(t, {}).get("pathogen_status", ""),
                     **{c: lists.get(t, {}).get(c, "") for c in LIST_COLS},
                     "animals": len(animals_of.get(t, [])),
                     "found_on_contigs": c.get("found_on_contigs", ""),
                     **{f"pubmed_{g}_n": c.get(f"{g}_n", "") for g in groups},
                     "search_date": c["search_date"], "row_in_table": r["row_in_table"]})
    rows.sort(key=lambda r: (HOST_GROUPS.index(r["host_group"]) if r["host_group"] in HOST_GROUPS else 9,
                             st["calls"].index(r["call"]), -r["animals"], r["species"]))
    write(f"{out}/pathogen_calls.tsv", list(rows[0]), rows)


def calls_with_lists(calls_path, calls, lists, out):
    """config/csc/post/pathogen_calls_animal_plant.tsv exactly as given plus the two comparison columns, so the two
    can be copied back over it without the step ever writing a call."""
    given = read(calls_path)
    cols = list(given[0]) + [c for c in LIST_COLS if c not in given[0]]
    taxid_of = {r["row_in_table"]: r["taxid"] for r in calls}
    rows = []
    for i, r in enumerate(given, 1):
        t = taxid_of[i]
        rows.append({**r, "taxid": r.get("taxid") or t, **{c: lists.get(t, {}).get(c, "") for c in LIST_COLS}})
    write(f"{out}/pathogen_calls_with_lists.tsv", cols, rows)


def species_diet(calls, counts, gtdb, because, present, animals, diet_of, diets, st, out):
    """S12au: the established and emerging species per diet, chi-square of the carrier share between the diets."""
    members = [a["sample"] for a in animals]
    mine = [r for r in calls if r["call"] in st["pathogen_calls"]]
    carriers = {(r["taxid"], r["host_group"]): {s for s in members if ("S", r["taxid"]) in present[s]} for r in mine}
    res = P12.diet_tests(members, diet_of, [((r["taxid"], r["host_group"]), carriers[(r["taxid"], r["host_group"])])
                                            for r in mine],
                         st["n_perm"], st["seed"], min_carriers=lambda _k: st["min_carriers_test"])
    rows = []
    for r in mine:
        k = (r["taxid"], r["host_group"])
        t = res[k]
        car = carriers[k]
        rows.append({"species": r["species"], "gtdb_tk_name": gtdb.get(r["taxid"], ""), "taxid": r["taxid"],
                     "searched_because": because.get(r["taxid"], ""),
                     "host_group": r["host_group"], "call": r["call"],
                     "animals": len(car), "animals_total": len(members),
                     **{f"{d}_animals": sum(1 for s in car if diet_of[s] == d) for d in diets},
                     **{f"{d}_share": fmt(sum(1 for s in car if diet_of[s] == d)
                                          / sum(1 for s in members if diet_of[s] == d)) for d in diets},
                     "tested": "yes" if t["statistic"] is not None else "no",
                     "min_animals_tested": st["min_carriers_test"], "diets": t["diets"],
                     "chi_square": fmt(t["statistic"]), "df": t["df"] if t["statistic"] is not None else "NA",
                     "p_asymptotic": fmt(t["p_asym"]), "p_permutation": fmt(t["p_perm"]), "n_perm": st["n_perm"],
                     "_p": t["p_asym"]})
    for r, q in zip(rows, P12.bh([x["_p"] for x in rows])):
        r["q_bh_asymptotic"] = fmt(q)
    rows.sort(key=lambda r: (r["_p"] if r["_p"] is not None else 2.0, -r["animals"], r["species"]))
    cols = ["species", "gtdb_tk_name", "taxid", "searched_because", "host_group", "call", "animals",
            "animals_total"] \
        + [f"{d}_animals" for d in diets] + [f"{d}_share" for d in diets] \
        + ["tested", "min_animals_tested", "diets", "chi_square", "df", "p_asymptotic", "q_bh_asymptotic",
           "p_permutation", "n_perm"]
    write(f"{out}/pathogen_calls_species_diet.tsv", cols, rows)


def per_animal(calls, present, animals, diet_of, st, out):
    """S12av: established and emerging animal and plant pathogens per animal, between the diets, in the three sets."""
    quantities = [(hg, call) for hg in st["host_groups"] for call in st["pathogen_calls"]]
    taxids = {(hg, call): {r["taxid"] for r in calls if r["host_group"] == hg and r["call"] == call}
              for hg, call in quantities}
    n_of = {(a["sample"], q): sum(1 for k in present[a["sample"]] if k[0] == "S" and k[1] in taxids[q])
            for a in animals for q in quantities}
    set_cols = [c for c in animals[0] if c.startswith("in_")]
    sets = [(c[3:], [a["sample"] for a in animals if a[c] == "yes"]) for c in set_cols] or \
        [("all", [a["sample"] for a in animals])]
    rows, tests = [], []
    for set_name, members in sets:
        if not members:
            continue
        res = P12.kw_tests(members, diet_of,
                           [(q, {s: float(n_of[(s, q)]) for s in members}) for q in quantities],
                           st["n_perm"], st["seed"])
        block = []
        for q in quantities:
            hg, call = q
            for d in DIET_ORDER + ["all"]:
                dm = [s for s in members if d == "all" or diet_of[s] == d]
                if dm:
                    rows.append({"row_type": "diet", "animal_set": set_name, "host_group": hg, "call": call,
                                 "diet": d, "animals": len(dm), **summary([n_of[(s, q)] for s in dm])})
            t = res[q]
            block.append({"row_type": "test", "animal_set": set_name, "host_group": hg, "call": call,
                          "diet": t["diets"], "animals": t["animals"],
                          **summary([n_of[(s, q)] for s in members]),
                          "animals_per_diet": ";".join(f"{d}={sum(1 for s in members if diet_of[s] == d)}"
                                                       for d in t["diets"].split(";") if d),
                          "H": fmt(t["H"]), "df": t["df"] if t["H"] is not None else "NA",
                          "p_asymptotic": fmt(t["p_asym"]), "p_permutation": fmt(t["p_perm"]),
                          "n_perm": st["n_perm"], "_p": t["p_asym"]})
        for r, q_ in zip(block, P12.bh([x["_p"] for x in block])):
            r["q_bh_asymptotic_within_set"] = fmt(q_)
        tests += block
    for r, q_ in zip(tests, P12.bh([x["_p"] for x in tests])):
        r["q_bh_asymptotic"] = fmt(q_)
    cols = ["row_type", "animal_set", "host_group", "call", "diet", "animals", "median", "q1", "q3", "min", "max",
            "animals_per_diet", "H", "df", "p_asymptotic", "q_bh_asymptotic", "q_bh_asymptotic_within_set",
            "p_permutation", "n_perm"]
    order = {(r["animal_set"], r["host_group"], r["call"]): i for i, r in enumerate(tests)}
    allrows = sorted(rows + tests,
                     key=lambda r: (order[(r["animal_set"], r["host_group"], r["call"])], r["row_type"] == "test"))
    for r in allrows:
        for c in cols:
            r.setdefault(c, "NA")
    write(f"{out}/pathogen_calls_per_animal.tsv", cols, allrows)


def check_table(calls, st, out):
    """Not numbered: what the loaded table holds, so a hand edit is visible without opening the big tables."""
    rows = []
    for hg in st["host_groups"] + ["all"]:
        for call in st["calls"] + ["all"]:
            mine = [r for r in calls
                    if (hg == "all" or r["host_group"] == hg) and (call == "all" or r["call"] == call)]
            rows.append({"host_group": hg, "call": call, "rows": len(mine),
                         "species": len({r["species"] for r in mine}),
                         "counts_as_pathogen": "yes" if call in st["pathogen_calls"] else
                                               ("open" if call in st["open_calls"] else "no")})
    write(f"{out}/calls_check.tsv", ["host_group", "call", "rows", "species", "counts_as_pathogen"], rows)


def human_draft(counts, calls, gtdb, bartlett, st, out):
    """Not numbered: a DRAFT human row per searched species, and where the count and Bartlett disagree (patch 28).

    The pipeline writes no call. This is the starting point Anbu reads the titles of S12as against: the draft applies
    the call rule to the PubMed `human` RECORD count, which is not the same thing as independent reports of disease,
    so every row of it is to be checked. A species that already has a human row in
    config/csc/post/pathogen_calls_animal_plant.tsv keeps that row and is not drafted again.

      pathogen_calls_human_draft.tsv   the config file's own columns, ready to be pasted under it
      human_call_vs_bartlett.tsv       the draft beside patch 26's Bartlett status, with the three groups Anbu named
    """
    lo, has = st["established_min_papers"], {r["taxid"] for r in calls if r["host_group"] == "human"}
    call_in_table = {r["taxid"]: r["call"] for r in calls if r["host_group"] == "human"}
    draft, cmp_rows = [], []
    for t, c in sorted(counts.items(), key=lambda x: (-num(x[1].get("human_n")), x[1]["ncbi_name"])):
        n = num(c.get("human_n"))
        call = "established" if n >= lo else ("emerging" if n >= 1 else "no_evidence")
        status = bartlett.get(t, {}).get("pathogen_status", "")
        listed = bartlett.get(t, {}).get("on_pathogen_list", "") == "yes"
        if listed and status == "established" and n < lo:
            group = f"on the list as established, fewer than {lo} human papers"
        elif listed and status == "putative" and n >= lo:
            group = f"on the list as putative, {lo} or more human papers"
        elif not listed and n >= lo:
            group = f"not on the list, {lo} or more human papers"
        else:
            group = "agrees"
        cmp_rows.append({"species": c["ncbi_name"], "gtdb_tk_name": gtdb.get(t, ""), "taxid": t, "human_n": n,
                         "draft_call": call, "call_in_table": call_in_table.get(t, ""),
                         "on_bartlett_list": "yes" if listed else "no", "bartlett_status": status,
                         "comparison": group, "to_check": "no" if group == "agrees" else "yes",
                         "search_date": c["search_date"]})
        if t not in has:
            draft.append({"species": c["ncbi_name"], "taxid": t, "host_group": "human", "call": call,
                          "n_supporting_papers": "", "supporting_PMIDs": "", OTHER_COL: "",
                          "note": f"DRAFT from the PubMed human count {n} of {c['search_date']} - "
                                  f"check the titles of S12as and write the papers you count"})
    write(f"{out}/pathogen_calls_human_draft.tsv", CALL_COLS + [OTHER_COL], draft)
    write(f"{out}/human_call_vs_bartlett.tsv",
          ["species", "gtdb_tk_name", "taxid", "human_n", "draft_call", "call_in_table", "on_bartlett_list",
           "bartlett_status", "comparison", "to_check", "search_date"], cmp_rows)
    n_check = {g: sum(1 for r in cmp_rows if r["comparison"] == g)
               for g in dict.fromkeys(r["comparison"] for r in cmp_rows)}
    print(f"human draft rows written (not calls): {len(draft)}; "
          f"species with a human row already in the table: {len(has)}")
    for g, n in sorted(n_check.items()):
        print(f"  {g}: {n}")


def calls_vs_lists(counts, calls, lists, bartlett, st, out):
    """Not numbered: how the species of each published list fall over the calls, per host group (patch 28).

    Bartlett et al. 2022 is patch 26's screen, MBPD and NEMESISdb are the two comparison columns. A list never
    changes a call; this only counts what the calls say about the species a list holds."""
    members = {
        "Bartlett et al. 2022": {t for t in counts if bartlett.get(t, {}).get("on_pathogen_list") == "yes"},
        "MBPD": {t for t in counts if lists.get(t, {}).get("in_MBPD")},
        "NEMESISdb": {t for t in counts if lists.get(t, {}).get("in_NEMESISdb")},
    }
    call_of = {}
    for r in calls:
        call_of.setdefault(r["host_group"], {})[r["taxid"]] = r["call"]
    rows = []
    for name, mine in members.items():
        for hg in st["host_groups"]:
            seen = call_of.get(hg, {})
            for call in st["calls"] + ["no_row_in_the_table"]:
                n = sum(1 for t in mine if (seen.get(t, "no_row_in_the_table") == call))
                rows.append({"list": name, "list_species_searched": len(mine), "host_group": hg, "call": call,
                             "species": n,
                             "share_of_list_species": fmt(n / len(mine)) if mine else "NA"})
    write(f"{out}/calls_vs_lists.tsv",
          ["list", "list_species_searched", "host_group", "call", "species", "share_of_list_species"], rows)
    for name in members:
        for hg in st["host_groups"]:
            mine = [r for r in rows if r["list"] == name and r["host_group"] == hg and r["species"]]
            print(f"{name} ({members[name] and len(members[name]) or 0} species searched), {hg}: "
                  + (", ".join(f"{r['call']} {r['species']}" for r in mine) or "no row"))


def num(v):
    try:
        return int(str(v).strip())
    except (TypeError, ValueError):
        return 0


def summary(v):
    return {"median": fmt(P12.median(v), "{:g}"), "q1": fmt(P12.quantile(v, 0.25), "{:g}"),
            "q3": fmt(P12.quantile(v, 0.75), "{:g}"), "min": min(v), "max": max(v)}


if __name__ == "__main__":
    if len(sys.argv) != 14:
        die(__doc__)
    main(*sys.argv[1:])

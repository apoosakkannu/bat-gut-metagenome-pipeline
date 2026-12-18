"""Patch 27, step 1 of 2: the PubMed literature screen that gives the animal and plant pathogen calls of the second
paper (Anbu, 2026-12-15; docs/csc/post/p27_pubmed_screen.md). Anbu's own pubmed_screen.py, put into the pipeline.

usage: python3 -I pubmed_screen_27.py TAXA_ALL EXTRA NAMES_DMP NODES_DMP SETTINGS_JSON OUT_DIR \
                                      [--dry-run] [--limit N] [--redo-changed]

THIS STEP NEEDS THE INTERNET AND IS RUN BY HAND ON THE LOGIN NODE. The CSC compute nodes have no route to
eutils.ncbi.nlm.nih.gov, so the Snakemake target of patch 27 (p27_pubmed_screen.smk) reads the two files written here
and never queries anything itself. The step is safe to stop and start again: a species whose row is already in
OUT_DIR/pubmed_counts.tsv is skipped, and the titles of a species are written before its counts row, so the counts row
is the commit marker of that species.

What is searched
  TAXA_ALL is patch 26's taxa_found.tsv (S12an): every bacterial taxon found on contigs. Searched are its species
  rows found in at least `min_animals` (5) animals - the cut-off Anbu screened on 15 December - and, when
  `include_pathogen_list_species` is on (patch 28), EVERY species row with on_pathogen_list `yes`, that is the whole
  of Table S12bf (`human_list_table`; S12ao until patch 33 replaced it), whatever its number of animals, and every
species row whose genus is one of `plant_genera`
  (config/csc/post/plant_pathogen_genera.tsv), again whatever its number of animals. EXTRA is config/csc/post/pubmed_extra_species.tsv, the species
  below the cut-off that stand on the second paper's own pathogen lists; they are searched whether or not they were
  found on contigs, and carry `found_on_contigs`. A name that is not a two-word binomial, or that holds
  sp./cf./Candidatus/uncultured/symbiont or a bracket, is not searched and is counted as skipped, as in Anbu's
  script. `source` says which of the three reasons put a species into the screen.

The names in a query (the same taxid rule as patch 26)
  NAMES_DMP and NODES_DMP are names.dmp and nodes.dmp of the Kraken2 database that named the contigs, so the names are
  the ones behind the taxon numbers. Every name of the classes in `name_classes` (scientific name, synonym, equivalent
  name) whose taxid lifts to the species taxid through nodes.dmp belongs to that species - the rule of patch 26, read
  the other way round. This is what puts Clostridium sordellii into the query of Paraclostridium sordellii.

  PATCH 28, Anbu's rule of 16 December: a name beside the scientific name is kept only when, after the leading and
  trailing quote marks are stripped, it is a genus word (capital letter, then lowercase letters) plus a lowercase
  species word of at least three letters, letters only - `plain_binomial()`. names.dmp reaches the species taxid with
  a good deal besides proper binomials, and on 15 December 29 of 852 species carried such a name into their query:
  `environmental samples` (in the query of Xylella fastidiosa, human count 1,876), `78 group`, `CNW group`,
  `group EF-9`, `Organism LC`, `Mycobacterium w`, `bacillus Calmette-Guerin`, `Clostridium novyi-NT`, `EAEC 042`,
  `Escherichia O24:H4`, `Escherichia/Shigella flexneri` and the rest. A name that only carries quote marks
  (`'Vibrio eltor'`, `"Flavobacterium farinofermentans"`, the unbalanced `'Acinetobacter variabilis`) is kept and
  goes into the query WITHOUT them, so the quote marks no longer break the [tiab] phrase.

  The strain and serovar names that also lift to the species fall under the same rule (Escherichia coli K-12 never
  reaches a query); at most `max_names_per_query` (10) names are used, the scientific name always first, and every
  name that is not used is recorded in pubmed_names.tsv with its reason. The names are OR-ed inside the query, so a
  count is the count for the species, not for one name.

The five queries per species (Anbu's, unchanged)
  mentions     the names alone
  disease_any  and a disease word
  human        and humans[mh]
  animal       and animals[mh], without humans[mh] and without the laboratory model terms
  plant        and plants[mh] or plant diseases[mh]
  The exact query text of every group is written into pubmed_counts.tsv beside its count, with the search date.

The titles
  For the groups in `title_groups` (patch 28: animal, plant AND human) the first `retmax_titles` (8) PMIDs of the
  search are looked up with esummary, and PMID, year, journal and the full title go to pubmed_titles.tsv. Nothing
  else is downloaded.

Searching a species again (--redo-changed, patch 28)
  The restart skips every species whose counts row is already there, so a species searched under the old rule would
  keep its old query for ever. Every run therefore compares the stored `names_in_query` with the names the current
  rule gives, and looks for a title group that has records but no titles, and reports what differs in
  pubmed_redo.tsv. With --redo-changed those species are searched again: their old counts, titles and name rows are
  MOVED (not deleted) into OUT_DIR/redone_<date>/, the three files are rewritten without them, and the normal restart
  then searches them. Without the switch nothing is touched and the run only says how many species differ.

Set NCBI_EMAIL, and NCBI_API_KEY if there is one (it raises the rate from 3 to 10 requests a second). Standard
library only. Reads only; writes into OUT_DIR.
"""
import csv
csv.field_size_limit(10**9)
import datetime
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

# names_dropped of a species such as Salmonella enterica is far over the csv module's default field limit
# (301,542 characters on 15 December), and reading the counts file back is what the restart and --redo-changed do.
csv.field_size_limit(10 ** 9)

ESEARCH ="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
TOOL = "resistomap_second_paper_patch27"

DISEASE = ('(infection[tiab] OR infections[tiab] OR disease[tiab] OR diseases[tiab] OR outbreak[tiab] '
           'OR pathogenic[tiab] OR pathogen[tiab] OR virulence[tiab])')
GROUPS = (
    ("mentions", ""),
    ("disease_any", DISEASE),
    ("human", DISEASE + ' AND humans[mh]'),
    ("animal", DISEASE + ' AND animals[mh] NOT humans[mh] NOT "disease models, animal"[mh] NOT mice[mh] NOT rats[mh]'),
    ("plant", DISEASE + ' AND (plants[mh] OR "plant diseases"[mh])'),
)
BAD = re.compile(r"\b(sp|cf|bacterium|Candidatus|uncultured|symbiont)\b|[\[\]()]")
# A genus word plus a lowercase species word of at least three letters, letters only (patch 28, Anbu 16 Dec).
PLAIN = re.compile(r"^[A-Z][a-z]+ [a-z]{3,}$")
QUOTES = "\"'`‘’“”«»"
# `human_list_table` is the NUMBER of the table that holds the human-pathogen list, written into the `source` text
# of Table S12ar. Patch 34 (17 December) made it a setting: it said S12ao, which patch 33 replaced with S12bf, and
# the rule now takes it from the numbering files so it follows a renumbering. searched_because reads the PHRASE,
# not the number, so a species_to_search.tsv written before patch 34 is still read correctly.
LIST_PHRASE = "on the human pathogen list of Table"
DEFAULTS = {"min_animals": 5, "include_pathogen_list_species": True, "plant_genera": [],
            "human_list_table": "S12bf",
            "name_classes": ["scientific name", "synonym", "equivalent name"],
            "max_names_per_query": 10, "retmax_counts": 5, "retmax_titles": 8,
            "title_groups": ["animal", "plant", "human"], "tries": 5, "timeout_s": 60}

COUNT_COLS = ["ncbi_name", "taxid", "rank", "animals", "found_on_contigs", "source", "search_date",
              "names_in_query_n", "names_in_query", "names_dropped"] \
    + [c for g, _e in GROUPS for c in (f"{g}_n", f"{g}_pmids", f"{g}_query")]
TITLE_COLS = ["ncbi_name", "taxid", "host_group", "rank_in_result", "pmid", "year", "journal", "title", "search_date"]
NAME_COLS = ["ncbi_name", "taxid", "name", "name_class", "name_taxid", "used_in_query", "reason_not_used"]


def die(msg):
    sys.exit(f"pubmed_screen_27: {msg}")


def clean(s):
    return " ".join((s or "").replace("\u00a0", " ").split())


def read(path):
    with open(path, newline="", encoding="utf-8") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def binomial(name):
    """A two-word binomial with no sp./cf./Candidatus/uncultured/symbiont and no bracket, as in Anbu's script.

    This decides which SPECIES are searched (their scientific names). The names OR-ed into a query beside the
    scientific name are held to the stricter plain_binomial() below."""
    return len(name.split()) == 2 and not BAD.search(name)


def unquote(name):
    """The name without its leading and trailing quote marks.

    names.dmp writes a name of uncertain standing in quotes ('Vibrio eltor', "Flavobacterium farinofermentans") and
    sometimes leaves one unbalanced ('Acinetobacter variabilis). The quote marks are not part of the name and would
    break the [tiab] phrase they are put into."""
    return clean(name).strip(QUOTES).strip()


def plain_binomial(name):
    """A genus word plus a lowercase species word of at least three letters, letters only, after the quote marks are
    stripped (patch 28, Anbu 16 December).

    Keeps  Clostridium sordellii, 'Vibrio eltor', "Flavobacterium farinofermentans", 'Acinetobacter variabilis
    Drops  environmental samples, 78 group, CNW group, group EF-9, Organism LC, Mycobacterium w (one letter),
           bacillus Calmette-Guerin (lowercase genus word), Clostridium novyi-NT, EAEC 042, Escherichia O24:H4,
           Escherichia/Shigella flexneri, Bacillus cholerae-suis, Achromobacter gr.D.V., Escherichia coli K-12"""
    return bool(PLAIN.match(unquote(name)))


# ---- the Kraken2 database's taxonomy ---------------------------------------------------------------------------------
def load_nodes(path):
    """taxid -> (parent taxid, rank)."""
    out = {}
    with open(path, encoding="utf-8", errors="replace") as h:
        for line in h:
            f = [x.strip() for x in line.rstrip("\n").rstrip("|").split("|")]
            if len(f) >= 3:
                out[f[0]] = (f[1], f[2].lower())
    if not out:
        die(f"{path} has no node")
    return out


def to_species(taxid, nodes):
    """The taxid itself when it is a species, otherwise its species ancestor; None above the rank species.

    Identical to patch 26's rule (human_pathogen_screen_26.to_species)."""
    seen, cur = set(), taxid
    while cur in nodes and cur not in seen:
        seen.add(cur)
        parent, rank = nodes[cur]
        if rank == "species":
            return cur
        if cur == parent:
            break
        cur = parent
    return None


def load_names(path, nodes, classes):
    """species taxid -> [(name, class, the taxid the name sits on)], and name key -> sorted species taxids.

    Every name of the wanted classes is lifted to its species with to_species, so a synonym that sits on a strain or a
    subspecies reaches the species, exactly as patch 26 lifts a list name."""
    want = {c.lower() for c in classes}
    by_species, by_name, sci = {}, {}, {}
    with open(path, encoding="utf-8", errors="replace") as h:
        for line in h:
            f = [x.strip() for x in line.rstrip("\n").rstrip("|").split("|")]
            if len(f) < 4:
                continue
            taxid, name, cls = f[0], clean(f[1]), f[3].lower()
            if not name:
                continue
            if cls == "scientific name":
                sci[taxid] = name
            if cls not in want:
                continue
            sp = to_species(taxid, nodes)
            if sp is None:
                continue
            by_species.setdefault(sp, []).append((name, cls, taxid))
            by_name.setdefault(name.lower(), set()).add(sp)
    if not by_species:
        die(f"{path} has no name of the classes {sorted(want)}")
    return by_species, {k: sorted(v) for k, v in by_name.items()}, sci


NOT_PLAIN = "not a genus word plus a lowercase species word of at least three letters"


def names_for(taxid, sci_name, by_species, st):
    """(names used in the query, rows for pubmed_names.tsv). The scientific name first, then the other names.

    A used name goes into the query as unquote() leaves it; `name` of pubmed_names.tsv is always the name as
    names.dmp writes it, so the two can be compared."""
    rows, used = [], []
    sci = unquote(sci_name) or clean(sci_name)
    seen = {sci.lower()}
    used.append(sci)
    others = sorted({(n, c, t) for n, c, t in by_species.get(taxid, [])},
                    key=lambda x: (x[0].lower(), x[1]))
    for n, c, t in others:
        q = unquote(n)
        row = {"name": n, "name_class": c, "name_taxid": t}
        if q.lower() in seen:
            continue                                          # the scientific name itself, or the same name twice
        if not plain_binomial(n):
            rows.append({**row, "used_in_query": "no", "reason_not_used": NOT_PLAIN})
        elif len(used) >= st["max_names_per_query"]:
            seen.add(q.lower())
            rows.append({**row, "used_in_query": "no",
                         "reason_not_used": f"over max_names_per_query ({st['max_names_per_query']})"})
        else:
            seen.add(q.lower())
            used.append(q)
            rows.append({**row, "used_in_query": "yes", "reason_not_used": ""})
    rows.insert(0, {"name": sci_name, "name_class": "scientific name", "name_taxid": taxid, "used_in_query": "yes",
                    "reason_not_used": ""})
    return used, rows


# ---- E-utilities -----------------------------------------------------------------------------------------------------
def query_for(names, extra):
    """The exact term sent to PubMed: the names OR-ed in [tiab], and the group's filter."""
    term = " OR ".join(f'"{n}"[tiab]' for n in names)
    if len(names) > 1:
        term = f"({term})"
    return term + (" AND " + extra if extra else "")


def fetch(url_base, params, st, pause):
    p = dict(params)
    p["tool"] = TOOL
    if os.environ.get("NCBI_API_KEY"):
        p["api_key"] = os.environ["NCBI_API_KEY"]
    if os.environ.get("NCBI_EMAIL"):
        p["email"] = os.environ["NCBI_EMAIL"]
    url = url_base + "?" + urllib.parse.urlencode(p)
    last = None
    for i in range(st["tries"]):
        try:
            with urllib.request.urlopen(url, timeout=st["timeout_s"]) as r:
                return json.load(r)
        except Exception as e:                                    # network, HTTP 429/500, truncated JSON
            last = e
            time.sleep(pause * 4 * (i + 1))
    raise RuntimeError(f"{url_base} failed after {st['tries']} tries ({last}): {p.get('term', p.get('id'))!r:.120}")


def esearch(term, retmax, st, pause):
    d = fetch(ESEARCH, {"db": "pubmed", "term": term, "retmode": "json", "retmax": str(retmax)}, st, pause)
    r = d.get("esearchresult") or {}
    if "count" not in r:
        raise RuntimeError(f"no count in the answer to {term!r:.120} ({r.get('ERROR', '')})")
    return int(r["count"]), r.get("idlist", [])


def esummary(pmids, st, pause):
    """[(pmid, year, journal, title)] in the order asked, missing records left out."""
    if not pmids:
        return []
    d = fetch(ESUMMARY, {"db": "pubmed", "id": ",".join(pmids), "retmode": "json"}, st, pause).get("result", {})
    out = []
    for p in pmids:
        r = d.get(p)
        if not isinstance(r, dict):
            continue
        m = re.search(r"\d{4}", r.get("pubdate") or r.get("epubdate") or "")
        out.append((p, m.group(0) if m else "", clean(r.get("fulljournalname") or r.get("source") or ""),
                    clean(r.get("title") or "")))
    return out


# ---- the species to search -------------------------------------------------------------------------------------------
def wanted(taxa_path, extra_path, by_name, sci, st):
    """[{taxid, ncbi_name, rank, animals, found_on_contigs, source}], deduplicated by taxid; and the skipped names."""
    found, skipped, out, seen = {}, [], [], set()
    genera = {clean(g) for g in st["plant_genera"] if clean(g)}
    for r in read(taxa_path):
        if r.get("rank") != "species":
            continue
        found[r["taxid"]] = r
    for taxid, r in found.items():
        name = clean(r["ncbi_name"])
        enough = int(r["animals"] or 0) >= st["min_animals"]
        listed = st["include_pathogen_list_species"] and clean(r.get("on_pathogen_list", "")) == "yes"
        plant = name.split()[0] in genera if name else False
        if not (enough or listed or plant):
            continue
        if not binomial(name):
            skipped.append({"name": name, "taxid": taxid, "source": "taxa_all_ncbi",
                            "reason": "not a two-word binomial"})
            continue
        why = [f">= {st['min_animals']} animals"] if enough else []
        if listed:
            why.append(f"{LIST_PHRASE} {st['human_list_table']}")
        if plant:
            why.append(f"plant-pathogen genus {name.split()[0]}")
        seen.add(taxid)
        out.append({"taxid": taxid, "ncbi_name": name, "rank": "species", "animals": r["animals"],
                    "found_on_contigs": "yes", "source": f"taxa_all_ncbi ({'; '.join(why)})"})
    for r in read(extra_path):
        name = clean(r["species"])
        if not binomial(name):
            skipped.append({"name": name, "taxid": "", "source": "pubmed_extra_species",
                            "reason": "not a two-word binomial"})
            continue
        taxids = by_name.get(name.lower(), [])
        if not taxids:
            skipped.append({"name": name, "taxid": "", "source": "pubmed_extra_species",
                            "reason": "no species taxon number for this name in names.dmp"})
            continue
        for taxid in taxids:
            if taxid in seen:
                continue
            seen.add(taxid)
            f = found.get(taxid)
            out.append({"taxid": taxid, "ncbi_name": clean(f["ncbi_name"]) if f else sci.get(taxid, name),
                        "rank": "species", "animals": (f["animals"] if f else "0"),
                        "found_on_contigs": "yes" if f else "no",
                        "source": f"pubmed_extra_species ({clean(r.get('source', ''))})".replace(" ()", "")})
    out.sort(key=lambda x: (-int(x["animals"] or 0), x["ncbi_name"]))
    return out, skipped


# ---- searching a species again (--redo-changed) ----------------------------------------------------------------------
def read_table(path):
    """(header as written, rows) of a TSV written by this script, or ([], []) when it is not there."""
    if not os.path.exists(path):
        return [], []
    with open(path, newline="", encoding="utf-8") as h:
        r = csv.DictReader(h, delimiter="\t")
        rows = list(r)
        return list(r.fieldnames or []), rows


def check_header(path, cols):
    """An append must not shift the columns of a file an older version of this script wrote."""
    have, _rows = read_table(path)
    if have and have != list(cols):
        die(f"{path} was written with the columns\n  {have}\nand this script writes\n  {list(cols)}\n"
            f"Appending would shift every new row. Move the fetch folder aside and search again, or keep using the "
            f"version of the script that wrote it.")


def redo_scan(species, by_species, st, counts_path, titles_path):
    """The species already searched whose query the current rule would change, or that lack a title group.

    Two reasons, both of which the 16 December rule change creates:
      names_changed    the stored names_in_query is not what names_for() gives now (the synonym rule)
      missing_titles   a group of title_groups has records but no row in pubmed_titles.tsv (human, new in patch 28)
    """
    _h, counts = read_table(counts_path)
    if not counts:
        return []
    _th, titles = read_table(titles_path)
    have_titles = {(r["taxid"], r["host_group"]) for r in titles}
    wanted_now = {s["taxid"]: s for s in species}
    out = []
    for r in counts:
        taxid = r["taxid"]
        now = ""
        if taxid in wanted_now:
            used, _rows = names_for(taxid, wanted_now[taxid]["ncbi_name"], by_species, st)
            now = "; ".join(used)
        why = []
        if now and clean(r.get("names_in_query", "")) != now:
            why.append("names_changed")
        for g in st["title_groups"]:
            if (r.get(f"{g}_n") or "0") != "0" and (taxid, g) not in have_titles:
                why.append(f"missing_titles:{g}")
        if why:
            out.append({"taxid": taxid, "ncbi_name": r.get("ncbi_name", ""), "reason": ";".join(why),
                        "names_in_query_stored": r.get("names_in_query", ""), "names_in_query_now": now,
                        "search_date_stored": r.get("search_date", "")})
    return out


def move_out(path, taxids, keep_dir):
    """The rows of `taxids` moved out of `path` into keep_dir, the file rewritten without them. Nothing is deleted."""
    header, rows = read_table(path)
    if not header:
        return 0
    gone = [r for r in rows if r.get("taxid") in taxids]
    if not gone:
        return 0
    os.makedirs(keep_dir, exist_ok=True)
    kept_path = os.path.join(keep_dir, os.path.basename(path))
    new = not os.path.exists(kept_path)
    with open(kept_path, "a", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, header, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerows(gone)
    tmp = path + ".tmp"
    with open(tmp, "w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, header, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(r for r in rows if r.get("taxid") not in taxids)
    os.replace(tmp, path)                                     # atomic: the file is never half-written
    return len(gone)


# ---- the run ---------------------------------------------------------------------------------------------------------
def main(taxa_path, extra_path, names_path, nodes_path, settings_json, out, *flags):
    st = {**DEFAULTS, **json.loads(settings_json)}
    bad = [g for g in st["title_groups"] if g not in dict(GROUPS)]
    if bad:
        die(f"title_groups {bad} are no query group ({', '.join(g for g, _e in GROUPS)})")
    limit = int(flags[flags.index("--limit") + 1]) if "--limit" in flags else None
    os.makedirs(out, exist_ok=True)

    nodes = load_nodes(nodes_path)
    by_species, by_name, sci = load_names(names_path, nodes, st["name_classes"])
    species, skipped = wanted(taxa_path, extra_path, by_name, sci, st)
    if limit:
        species = species[:limit]
    enough_tag = ">= %d animals" % st["min_animals"]
    print(f"species to search: {len(species)} "
          f"({sum(1 for s in species if enough_tag in s['source'])} "
          f"found in at least {st['min_animals']} animals, "
          f"{sum(1 for s in species if LIST_PHRASE in s['source'])} {LIST_PHRASE} "
          f"{st['human_list_table']}, "
          f"{sum(1 for s in species if 'plant-pathogen genus' in s['source'])} in a plant-pathogen genus, "
          f"{sum(1 for s in species if s['source'].startswith('pubmed_extra_species'))} from the extra file "
          f"[{sum(1 for s in species if s['found_on_contigs'] == 'no')} of them on no contig]); "
          f"skipped (no proper species name or no taxon number): {len(skipped)}", flush=True)
    write_tsv(f"{out}/pubmed_skipped.tsv", ["name", "taxid", "source", "reason"], skipped)

    counts_path, titles_path, names_out = f"{out}/pubmed_counts.tsv", f"{out}/pubmed_titles.tsv", f"{out}/pubmed_names.tsv"
    for path, cols in ((counts_path, COUNT_COLS), (titles_path, TITLE_COLS), (names_out, NAME_COLS)):
        check_header(path, cols)
    today = datetime.date.today().isoformat()

    # What the current rule would change in what is already there (patch 28). The scan and its report cost nothing
    # and run in a dry run too; only --redo-changed in a real run moves a row.
    changed = redo_scan(species, by_species, st, counts_path, titles_path)
    write_tsv(f"{out}/pubmed_redo.tsv",
              ["taxid", "ncbi_name", "reason", "search_date_stored", "names_in_query_stored", "names_in_query_now"],
              changed)

    if "--dry-run" in flags:
        for s in species:
            used, _rows = names_for(s["taxid"], s["ncbi_name"], by_species, st)
            for g, extra in GROUPS:
                print(f"{s['ncbi_name']}\t{s['taxid']}\t{g}\t{query_for(used, extra)}")
        print(f"(dry run: {len(species)} species x {len(GROUPS)} searches "
              f"+ {len(st['title_groups'])} esummary calls each; "
              f"{len(changed)} species already searched would be searched again with --redo-changed)")
        return

    if changed and "--redo-changed" in flags:
        taxids = {r["taxid"] for r in changed}
        keep = f"{out}/redone_{today}"
        moved = {os.path.basename(p): move_out(p, taxids, keep)
                 for p in (counts_path, titles_path, names_out)}
        print(f"--redo-changed: {len(taxids)} species searched again; their old rows moved to {keep}/ ("
              + ", ".join(f"{k} {v}" for k, v in moved.items()) + "); nothing deleted", flush=True)
    elif changed:
        n_names = sum(1 for r in changed if "names_changed" in r["reason"])
        print(f"{len(changed)} species already searched differ from the current rule "
              f"({n_names} with a different query, {len(changed) - n_names} only missing titles of a group); "
              f"they are listed in {out}/pubmed_redo.tsv and are NOT searched again. "
              f"Add --redo-changed to search them again.", flush=True)

    done = {r["taxid"] for r in read(counts_path)} if os.path.exists(counts_path) else set()
    if done:
        print(f"restart: {len(done)} species already in {counts_path}", flush=True)
    pause = 0.11 if os.environ.get("NCBI_API_KEY") else 0.34
    todo = [s for s in species if s["taxid"] not in done]

    cf = open(counts_path, "a", newline="", encoding="utf-8")
    tf = open(titles_path, "a", newline="", encoding="utf-8")
    nf = open(names_out, "a", newline="", encoding="utf-8")
    cw = csv.DictWriter(cf, COUNT_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    tw = csv.DictWriter(tf, TITLE_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    nw = csv.DictWriter(nf, NAME_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    for w, f, path in ((cw, cf, counts_path), (tw, tf, titles_path), (nw, nf, names_out)):
        if f.tell() == 0:
            w.writeheader()
            f.flush()

    failed = []
    for i, s in enumerate(todo, 1):
        used, name_rows = names_for(s["taxid"], s["ncbi_name"], by_species, st)
        row = {**s, "search_date": today, "names_in_query_n": len(used), "names_in_query": "; ".join(used),
               "names_dropped": "; ".join(r["name"] for r in name_rows if r["used_in_query"] == "no")}
        titles = []
        try:
            for g, extra in GROUPS:
                term = query_for(used, extra)
                retmax = st["retmax_titles"] if g in st["title_groups"] else st["retmax_counts"]
                n, ids = esearch(term, retmax, st, pause)
                row[f"{g}_n"], row[f"{g}_pmids"], row[f"{g}_query"] = str(n), ",".join(ids), term
                time.sleep(pause)
                if g in st["title_groups"] and ids:
                    for k, (pmid, year, journal, title) in enumerate(esummary(ids, st, pause), 1):
                        titles.append({"ncbi_name": s["ncbi_name"], "taxid": s["taxid"], "host_group": g,
                                       "rank_in_result": k, "pmid": pmid, "year": year, "journal": journal,
                                       "title": title, "search_date": today})
                    time.sleep(pause)
        except RuntimeError as e:
            failed.append({"ncbi_name": s["ncbi_name"], "taxid": s["taxid"], "error": str(e)})
            print(f"  FAILED {s['ncbi_name']} ({s['taxid']}): {e}", file=sys.stderr, flush=True)
            continue
        # The titles and the names first, the counts row last: it is the marker that this species is finished.
        tw.writerows(titles)
        nw.writerows({**r, "ncbi_name": s["ncbi_name"], "taxid": s["taxid"]} for r in name_rows)
        tf.flush()
        nf.flush()
        cw.writerow(row)
        cf.flush()
        if i % 25 == 0 or i == len(todo):
            print(f"  {i}/{len(todo)} {s['ncbi_name']}", flush=True)
    for f in (cf, tf, nf):
        f.close()

    write_tsv(f"{out}/pubmed_failed.tsv", ["ncbi_name", "taxid", "error"], failed)
    print(f"searched {len(todo) - len(failed)} species ({len(done)} already done), failed {len(failed)}; "
          f"{counts_path}, {titles_path}")
    if failed:
        print("run the same command again to retry the failed species (finished ones are skipped)")


if __name__ == "__main__":
    if len(sys.argv) < 7:
        die(__doc__)
    main(*sys.argv[1:])

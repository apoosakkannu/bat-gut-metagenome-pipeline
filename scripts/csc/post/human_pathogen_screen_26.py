"""Patch 26: every bacterial taxon found on contigs screened against Bartlett et al. 2022's list of human bacterial
pathogens, matched by NCBI taxon number (Anbu, 2026-12-15; docs/csc/post/p26_human_pathogen_screen.md).

usage: python3 -I human_pathogen_screen_26.py LIST NAMES_DMP NODES_DMP P12_BY_ANIMAL P17_BY_ANIMAL SAMPLES_DIR \
                                              CONVERSION SETTINGS_JSON OUT_DIR

The taxa found
  Anbu's rule, not a new one (his read-only taxa_screen.py, 15 Dec; the main rule of patch 17 / patch 20): contigs
  >= `min_bp` (500) of samples/<sample>/contig_labels.tsv.gz that are not host and whose Kraken2 taxon lies under
  Bacteria (the sample's kraken2/report.txt tree) count for every phylum (P), genus (G) and species (S) of their
  lineage, so a contig called at a strain counts under its species. A taxon is present in an animal when its contigs
  reach that animal's `contigs_needed_<main_rule>` of S12ai (patch 17's taxa_richness_by_animal.tsv), which is read
  here, not recomputed. The per-animal phyla / genera / species counts are checked against S12ai's
  `<rank>_n_<main_rule>` columns and the step stops on a mismatch, exactly as Anbu checked his script.

The list
  LIST is config/csc/post/bartlett_2022_human_pathogens.tsv (Tab 6 of Data S1). The name matched is `genus` + " " +
  `species`, with the trailing mojibake no-break space (`¬†`, 28 names) and any other outer whitespace stripped.

Matching by taxon number, not by name (two passes since patch 28)
  NAMES_DMP and NODES_DMP are names.dmp and nodes.dmp of the Kraken2 database the screens used, so the taxonomy is
  the one that named the contigs. A list name is looked up case-insensitively among the name classes of SETTINGS
  `name_classes` (scientific name, synonym, equivalent name), which is what carries an old name such as Clostridium
  sordellii onto the taxon now called Paraclostridium sordellii. A taxid below the rank species is lifted to its
  species ancestor through nodes.dmp; a name that resolves only above species matches nothing. A name can resolve to
  more than one species taxid (homonyms) and several names can resolve to the same taxid (synonyms); both are
  recorded. A found species counts as a listed pathogen when its taxid is one of the resolved species taxids.

  PATCH 28: that first pass compares the list name with the FULL TEXT of a names.dmp entry, and an old name is
  stored there with its author and year - `Mycobacterium smegmatis (Trevisan 1889) Lehmann and Neumann 1899
  (Approved Lists 1980)`, `Lactobacillus plantarum (Orla-Jensen 1919) Bergey et al. 1923`, `Clostridium sordellii
  Hall and Scott 1935` - so all 57 names of Table S12aq failed with "no name of these classes in names.dmp". A
  SECOND PASS now runs for a list name that the first pass leaves with no species taxon number: the same comparison
  against the entries of `second_pass_name_classes` (synonym, authority, equivalent name) cut at the first " (" or
  after the two-word name, before_authority(). The first pass is untouched, pass 2 only adds, and
  list_name_resolution.tsv says in `matched_pass` which pass matched a name.

Genus (point 3 of the request)
  The list holds species only. A found genus carries `genus_holds_listed_species` and the number and names of the
  listed species found under it, and is never counted as a pathogen taxon itself: `on_pathogen_list` is `yes` only on
  species rows.

Tables (numbered in config/csc/post/paper_numbering_patch26.tsv)
  taxa_found.tsv                   S12an  every taxon found: rank, taxid, NCBI name, parent, GTDB-Tk name where the
                                          pipeline has one, animals in total and per diet, the list columns
  pathogen_species_diet.tsv        S12ao  the matched species: status, animals per diet, and the Pearson chi-square
                                          of the share of carrier animals between the diets for species found in at
                                          least `min_carriers_test` (5) animals, with q_bh_asymptotic
  pathogen_per_animal_tests.tsv    S12ap  established and putative listed species per animal between the diets
                                          (Kruskal-Wallis, tie-corrected, asymptotic p with q_bh_asymptotic) in the
                                          three animal sets of patch 12
  list_names_unmatched.tsv         S12aq  the list names that resolve to no species taxid, numbered
  list_name_resolution.tsv                not numbered: every list name with what it resolved to

Standard library only. Reads only; writes into OUT_DIR.
"""
import csv
import gzip
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("pathogen_contigs_12", os.path.join(HERE, "pathogen_contigs_12.py"))
P12 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(P12)
read, write, fmt = P12.read, P12.write, P12.fmt
DIET_ORDER = P12.DIET_ORDER
RANKS = (("P", "phylum", "phyla"), ("G", "genus", "genera"), ("S", "species", "species"))
RANK_WORD = {k: w for k, w, _p in RANKS}
PARENT_RANK = {"S": "G", "G": "P", "P": None}
DEFAULTS = {"min_bp": 500, "main_rule": "0.05pct_set_b", "min_carriers_test": 5, "n_perm": 10000, "seed": 7,
            "name_classes": ["scientific name", "synonym", "equivalent name"],
            # patch 28: the second pass, over the same names cut at the authority
            "second_pass_name_classes": ["synonym", "authority", "equivalent name"],
            "expected_list_rows": 1513, "statuses": ["established", "putative"]}
MOJIBAKE = "¬†"            # the double-encoded no-break space of 28 list names


def die(msg):
    sys.exit(f"human_pathogen_screen_26: {msg}")


def clean(s):
    """Outer whitespace and the workbook's trailing mojibake no-break space removed, inner spaces collapsed."""
    s = (s or "").replace(MOJIBAKE, " ").replace("\u00a0", " ")
    return " ".join(s.split())


def key(s):
    return clean(s).lower()


# ---- the Kraken2 database's taxonomy ---------------------------------------------------------------------------------
def before_authority(name):
    """The name without the author and year names.dmp keeps on an old name (patch 28, Anbu 16 December).

    names.dmp writes a synonym, authority or equivalent name in full:

      1772   Mycobacterium smegmatis (Trevisan 1889) Lehmann and Neumann 1899 (Approved Lists 1980)
      1590   Lactobacillus plantarum (Orla-Jensen 1919) Bergey et al. 1923
      1505   Clostridium sordellii Hall and Scott 1935

    The text is cut at the first " (" and, failing that, after the two-word name - the first author follows it - so
    all three give back the binomial the list writes. A one-word entry (a genus authority such as
    `Escherichia Castellani and Chalmers 1919`) gives back one word and matches no list name."""
    short = clean(name).split(" (")[0]
    return " ".join(short.split()[:2])


def load_names(path, classes, short_classes=()):
    """name key -> sorted taxids, over the given name classes. taxid -> scientific name beside it.

    `short_classes` (patch 28) builds a SECOND index beside the first one, over the same names cut at the authority
    by before_authority(). It is only used for list names that the first index does not match at all, so the first
    pass is exactly what it was."""
    want = {c.lower() for c in classes}
    short_want = {c.lower() for c in short_classes}
    by_name, by_short, sci = {}, {}, {}
    with open(path, encoding="utf-8", errors="replace") as h:
        for line in h:
            f = [x.strip() for x in line.rstrip("\n").rstrip("|").split("|")]
            if len(f) < 4:
                continue
            taxid, name, cls = f[0], f[1], f[3].lower()
            if cls == "scientific name":
                sci[taxid] = name
            if cls in want and name:
                by_name.setdefault(key(name), set()).add(taxid)
            if cls in short_want and name:
                short = before_authority(name)
                if short and key(short) != key(name):
                    by_short.setdefault(key(short), set()).add(taxid)
    if not by_name:
        die(f"{path} has no name of the classes {sorted(want)}")
    return {k: sorted(v) for k, v in by_name.items()}, sci, {k: sorted(v) for k, v in by_short.items()}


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
    """The taxid itself when it is a species, otherwise its species ancestor; None above the rank species."""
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


def report_tree(path):
    """taxid -> {rank letter: (name, taxid)} for D, P, G and S, from the sample's Kraken2 report."""
    info, stack = {}, []
    with open(path, encoding="utf-8", errors="replace") as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            rank, taxid, raw = f[3], f[4], f[5]
            depth = (len(raw) - len(raw.lstrip(" "))) // 2
            while stack and stack[-1][0] >= depth:
                stack.pop()
            stack.append((depth, rank, raw.strip(), taxid))
            d = {"D": None, "P": None, "G": None, "S": None}
            for _dep, r, n, t in stack:
                if r in d:
                    d[r] = (n, t)
            info[taxid] = d
    return info


# ---- the list --------------------------------------------------------------------------------------------------------
def load_list(path, st):
    rows = read(path)
    if not rows:
        die(f"{path} has no row")
    miss = [c for c in ("genus", "species", "status") if c not in rows[0]]
    if miss:
        die(f"{path} has no column {miss}")
    if st["expected_list_rows"] and len(rows) != st["expected_list_rows"]:
        die(f"{path} has {len(rows)} rows, expected {st['expected_list_rows']}")
    out, seen = [], {}
    for i, r in enumerate(rows, 1):
        name = clean(f"{r['genus']} {r['species']}")
        status = clean(r["status"]).lower()
        if status not in st["statuses"]:
            die(f"{name}: status {r['status']!r} is none of {st['statuses']}")
        if key(name) in seen:
            die(f"{name} has two rows in {path} (rows {seen[key(name)]} and {i})")
        seen[key(name)] = i
        out.append({"line": i, "list_name": name, "genus": clean(r["genus"]), "status": status,
                    "year": clean(r.get("year", ""))})
    return out


def resolve(entries, by_name, nodes, sci, by_short=None):
    """Each list entry gets `taxids` (species taxids), `candidates`, `matched_pass` and `reason` when it resolves
    to none.

    Pass 1 is the rule of patch 26, UNCHANGED: the list name against the full text of a name of `name_classes`.
    Pass 2 (patch 28) runs only for a list name that pass 1 leaves with no species taxon number, and compares it
    with the synonym, authority and equivalent-name entries cut at the authority (before_authority), which is what
    an old name such as Clostridium sordellii or Mycobacterium smegmatis is stored as."""
    for e in entries:
        cand = by_name.get(key(e["list_name"]), [])
        species = [s for s in (to_species(t, nodes) for t in cand) if s]
        species = list(dict.fromkeys(species))
        e["matched_pass"] = "1 (full name)" if species else ""
        if not species and by_short:
            extra = [t for t in by_short.get(key(e["list_name"]), []) if t not in cand]
            more = [s for s in (to_species(t, nodes) for t in extra) if s]
            more = list(dict.fromkeys(more))
            if more:
                cand = cand + extra
                species = more
                e["matched_pass"] = "2 (name before the authority)"
        e["candidates"] = cand
        e["taxids"] = species
        if species:
            e["reason"] = ""
        elif not cand:
            e["reason"] = "no name of these classes in names.dmp"
        else:
            e["reason"] = "resolves only above the rank species"
    return entries


# ---- the screen ------------------------------------------------------------------------------------------------------
def screen(animals, sdir, st):
    """present[(sample)] = {(rank letter, taxid)}; names[taxid] = (rank letter, name); parent[taxid] = parent taxid."""
    present, names, parent = {}, {}, {}
    rule = st["main_rule"]
    for a in animals:
        s = a["sample"]
        lab, rep = f"{sdir}/{s}/contig_labels.tsv.gz", f"{sdir}/{s}/kraken2/report.txt"
        if not (os.path.exists(lab) and os.path.exists(rep)):
            die(f"{s}: no {lab} or {rep}")
        info = report_tree(rep)
        need = int(a[f"contigs_needed_{rule}"])
        cnt, cache = {}, {}
        with gzip.open(lab, "rt") as h:
            for r in csv.DictReader(h, delimiter="\t"):
                tx = r.get("kraken2_taxid") or "0"
                if tx == "0" or int(r["length"]) < st["min_bp"] or r.get("host") == "yes":
                    continue
                if tx not in cache:
                    d = info.get(tx)
                    if not d or not d["D"] or d["D"][0] != "Bacteria":
                        cache[tx] = ()
                    else:
                        keys = []
                        for rank, _w, _p in RANKS:
                            if d[rank]:
                                keys.append((rank, d[rank][1]))
                                names[d[rank][1]] = (rank, d[rank][0])
                        for rank, _w, _p in RANKS:
                            up = PARENT_RANK[rank]
                            if d[rank] and up and d[up]:
                                parent[d[rank][1]] = d[up][1]
                        cache[tx] = tuple(keys)
                for k in cache[tx]:
                    cnt[k] = cnt.get(k, 0) + 1
        got = {k for k, n in cnt.items() if n >= need}
        present[s] = got
        for rank, _w, plural in RANKS:
            col = f"{plural}_n_{rule}"
            if col in a and a[col] not in ("", "NA"):
                mine = sum(1 for k in got if k[0] == rank)
                if mine != int(a[col]):
                    die(f"{s}: {mine} {plural} under rule {rule}, S12ai says {a[col]}")
    return present, names, parent


# ---- the tables ------------------------------------------------------------------------------------------------------
def main(list_path, names_path, nodes_path, p12_path, p17_path, sdir, conv_path, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    os.makedirs(out, exist_ok=True)
    by_name, sci, by_short = load_names(names_path, st["name_classes"], st["second_pass_name_classes"])
    nodes = load_nodes(nodes_path)
    entries = resolve(load_list(list_path, st), by_name, nodes, sci, by_short)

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
    present, names, parent = screen(animals, sdir, st)

    # the list's species taxids, and the status of each (established wins when two names share a taxid)
    status_of, names_of = {}, {}
    for e in entries:
        for t in e["taxids"]:
            names_of.setdefault(t, []).append(e["list_name"])
            if status_of.get(t) != "established":
                status_of[t] = e["status"]
    found_species = {k[1] for g in present.values() for k in g if k[0] == "S"}
    matched = sorted(found_species & set(status_of))

    # GTDB-Tk names the pipeline already asserts (patch 12's reviewed conversion table), by NCBI name
    conv = {clean(r["ncbi_name"]): clean(r["gtdb_name"]) for r in read(conv_path)} if conv_path != "-" else {}

    # listed species per genus (point 3): never a pathogen taxon itself
    listed_in_genus = {}
    for t in matched:
        g = parent.get(t)
        if g:
            listed_in_genus.setdefault(g, []).append(names[t][1])

    animals_of = {}
    for s, got in present.items():
        for k in got:
            animals_of.setdefault(k[1], []).append(s)

    rows = []
    for taxid, (rank, name) in sorted(names.items(), key=lambda x: (x[1][0], x[1][1])):
        mine = animals_of.get(taxid, [])
        if not mine:
            continue
        pt = parent.get(taxid, "")
        rows.append({"rank": RANK_WORD[rank], "taxid": taxid, "ncbi_name": name,
                     "parent_rank": RANK_WORD[PARENT_RANK[rank]] if PARENT_RANK[rank] else "",
                     "parent_name": names[pt][1] if pt in names else "", "parent_taxid": pt,
                     "gtdb_tk_name": conv.get(name, ""),
                     "animals": len(mine),
                     **{f"{d}_animals": sum(1 for s in mine if diet_of[s] == d) for d in diets},
                     "on_pathogen_list": ("yes" if taxid in status_of else "no") if rank == "S" else "NA",
                     "pathogen_status": status_of.get(taxid, "") if rank == "S" else "",
                     "list_names": ";".join(sorted(names_of.get(taxid, []))) if rank == "S" else "",
                     "genus_holds_listed_species": ("yes" if taxid in listed_in_genus else "no")
                     if rank == "G" else "NA",
                     "listed_species_in_genus_n": len(listed_in_genus.get(taxid, [])) if rank == "G" else "NA",
                     "listed_species_in_genus": ";".join(sorted(listed_in_genus.get(taxid, [])))
                     if rank == "G" else ""})
    rows.sort(key=lambda r: (["phylum", "genus", "species"].index(r["rank"]), -r["animals"], r["ncbi_name"]))
    write(f"{out}/taxa_found.tsv", list(rows[0]) if rows else ["rank"], rows)

    species_diet(matched, names, parent, status_of, names_of, present, animals, diet_of, diets, st, out)
    per_animal_tests(matched, status_of, present, animals, diet_of, st, out)
    resolution_tables(entries, sci, nodes, found_species, out)

    n_est = sum(1 for t in matched if status_of[t] == "established")
    print(f"taxa found under rule {st['main_rule']}: "
          + ", ".join(f"{sum(1 for r in rows if r['rank'] == w)} {p}" for _k, w, p in RANKS)
          + f" over {len(animals)} animals")
    p1 = sum(1 for e in entries if e["matched_pass"].startswith("1"))
    p2 = sum(1 for e in entries if e["matched_pass"].startswith("2"))
    print(f"list names {len(entries)}; resolved to a species taxid {sum(1 for e in entries if e['taxids'])} "
          f"({p1} in pass 1, {p2} in pass 2, the name before the authority), "
          f"unmatched {sum(1 for e in entries if not e['taxids'])}; "
          f"distinct list species taxids {len(status_of)}")
    print(f"matched species found on contigs: {len(matched)} ({n_est} established, {len(matched) - n_est} putative); "
          f"genera holding at least one listed species: {len(listed_in_genus)} (not counted as pathogen taxa)")


def species_diet(matched, names, parent, status_of, names_of, present, animals, diet_of, diets, st, out):
    """S12ao: the matched species, animals per diet, and the chi-square of the carrier share between the diets."""
    members = [a["sample"] for a in animals]
    carriers = {t: {s for s in members if ("S", t) in present[s]} for t in matched}
    res = P12.diet_tests(members, diet_of, [(t, carriers[t]) for t in matched], st["n_perm"], st["seed"],
                         min_carriers=lambda _t: st["min_carriers_test"])
    rows = []
    for t in matched:
        r = res[t]
        mine = carriers[t]
        rows.append({"taxid": t, "ncbi_name": names[t][1], "list_names": ";".join(sorted(names_of.get(t, []))),
                     "pathogen_status": status_of[t],
                     "genus": names[parent[t]][1] if parent.get(t) in names else "",
                     "animals": len(mine), "animals_total": len(members),
                     **{f"{d}_animals": sum(1 for s in mine if diet_of[s] == d) for d in diets},
                     **{f"{d}_share": fmt(sum(1 for s in mine if diet_of[s] == d)
                                          / sum(1 for s in members if diet_of[s] == d)) for d in diets},
                     "tested": "yes" if r["statistic"] is not None else "no",
                     "min_animals_tested": st["min_carriers_test"], "diets": r["diets"],
                     "chi_square": fmt(r["statistic"]), "df": r["df"] if r["statistic"] is not None else "NA",
                     "p_asymptotic": fmt(r["p_asym"]), "p_permutation": fmt(r["p_perm"]), "n_perm": st["n_perm"],
                     "_p": r["p_asym"]})
    for r, q in zip(rows, P12.bh([x["_p"] for x in rows])):
        r["q_bh_asymptotic"] = fmt(q)
    rows.sort(key=lambda r: (r["_p"] if r["_p"] is not None else 2.0, -r["animals"], r["ncbi_name"]))
    cols = ["taxid", "ncbi_name", "list_names", "pathogen_status", "genus", "animals", "animals_total"] \
        + [f"{d}_animals" for d in diets] + [f"{d}_share" for d in diets] \
        + ["tested", "min_animals_tested", "diets", "chi_square", "df", "p_asymptotic", "q_bh_asymptotic",
           "p_permutation", "n_perm"]
    write(f"{out}/pathogen_species_diet.tsv", cols, rows)


def per_animal_tests(matched, status_of, present, animals, diet_of, st, out):
    """S12ap: established and putative listed species per animal between the diets, in patch 12's animal sets."""
    by_status = {x: {t for t in matched if status_of[t] == x} for x in st["statuses"]}
    n_of = {(a["sample"], x): sum(1 for k in present[a["sample"]] if k[0] == "S" and k[1] in by_status[x])
            for a in animals for x in st["statuses"]}
    set_cols = [c for c in animals[0] if c.startswith("in_")]
    sets = [(c[3:], [a["sample"] for a in animals if a[c] == "yes"]) for c in set_cols] or \
        [("all", [a["sample"] for a in animals])]
    rows, tests = [], []
    for set_name, members in sets:
        if not members:
            continue
        res = P12.kw_tests(members, diet_of, [(x, {s: float(n_of[(s, x)]) for s in members}) for x in st["statuses"]],
                           st["n_perm"], st["seed"])
        block = []
        for x in st["statuses"]:
            for d in DIET_ORDER + ["all"]:
                dm = [s for s in members if d == "all" or diet_of[s] == d]
                if dm:
                    rows.append({"row_type": "diet", "animal_set": set_name, "pathogen_status": x, "diet": d,
                                 "animals": len(dm), **summary([n_of[(s, x)] for s in dm])})
            t = res[x]
            block.append({"row_type": "test", "animal_set": set_name, "pathogen_status": x, "diet": t["diets"],
                          "animals": t["animals"], **summary([n_of[(s, x)] for s in members]),
                          "animals_per_diet": ";".join(f"{d}={sum(1 for s in members if diet_of[s] == d)}"
                                                       for d in t["diets"].split(";") if d),
                          "H": fmt(t["H"]), "df": t["df"] if t["H"] is not None else "NA",
                          "p_asymptotic": fmt(t["p_asym"]), "p_permutation": fmt(t["p_perm"]),
                          "n_perm": st["n_perm"], "_p": t["p_asym"]})
        for r, q in zip(block, P12.bh([x["_p"] for x in block])):
            r["q_bh_asymptotic_within_set"] = fmt(q)
        tests += block
    for r, q in zip(tests, P12.bh([x["_p"] for x in tests])):
        r["q_bh_asymptotic"] = fmt(q)
    cols = ["row_type", "animal_set", "pathogen_status", "diet", "animals", "median", "q1", "q3", "min", "max",
            "animals_per_diet", "H", "df", "p_asymptotic", "q_bh_asymptotic", "q_bh_asymptotic_within_set",
            "p_permutation", "n_perm"]
    order = {(r["animal_set"], r["pathogen_status"]): i for i, r in enumerate(tests)}
    allrows = sorted(rows + tests, key=lambda r: (order[(r["animal_set"], r["pathogen_status"])],
                                                  r["row_type"] == "test"))
    for r in allrows:
        for c in cols:
            r.setdefault(c, "NA")
    write(f"{out}/pathogen_per_animal_tests.tsv", cols, allrows)


def summary(v):
    return {"median": fmt(P12.median(v), "{:g}"), "q1": fmt(P12.quantile(v, 0.25), "{:g}"),
            "q3": fmt(P12.quantile(v, 0.75), "{:g}"), "min": min(v), "max": max(v)}


def resolution_tables(entries, sci, nodes, found_species, out):
    """S12aq (the unmatched list names, numbered) and the full resolution table beside it."""
    full, bad = [], []
    for e in entries:
        r = {"line_in_list": e["line"], "list_name": e["list_name"], "genus": e["genus"], "status": e["status"],
             "year": e["year"], "matched_pass": e.get("matched_pass", ""),
             "candidate_taxids": ";".join(e["candidates"]),
             "candidate_ranks": ";".join(nodes[t][1] if t in nodes else "?" for t in e["candidates"]),
             "species_taxids": ";".join(e["taxids"]),
             "species_names": ";".join(sci.get(t, "") for t in e["taxids"]),
             "resolved": "yes" if e["taxids"] else "no",
             "found_on_contigs": "yes" if any(t in found_species for t in e["taxids"]) else "no",
             "reason_unmatched": e["reason"]}
        full.append(r)
        if not e["taxids"]:
            bad.append({"number": len(bad) + 1, **{k: v for k, v in r.items()
                                                   if k in ("list_name", "genus", "status", "year", "line_in_list",
                                                            "candidate_taxids", "candidate_ranks",
                                                            "reason_unmatched")}})
    write(f"{out}/list_name_resolution.tsv", list(full[0]), full)
    write(f"{out}/list_names_unmatched.tsv",
          ["number", "list_name", "genus", "status", "year", "line_in_list", "candidate_taxids", "candidate_ranks",
           "reason_unmatched"], bad)


if __name__ == "__main__":
    if len(sys.argv) != 10:
        die(__doc__)
    main(*sys.argv[1:])

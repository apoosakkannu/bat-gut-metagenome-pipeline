"""Patch 29 (request D4): both names of every taxon of the main text, and the bin-to-species map the later patches
join on (Anbu, 2026-12-16; docs/csc/post/p29_names_table.md).

usage: python3 -I names_table_29.py TAXA_ALL BINS P9_BINS P9_TAXA PLANT_LIST S12BF S12BH CONVERSION NAMES_DMP \
                                    NODES_DMP SETTINGS_JSON OUT_DIR

The paper reports a taxon sometimes under its NCBI name (everything that comes off the contigs through Kraken2) and
sometimes under its GTDB-Tk name (everything that comes off a bin). This step writes the two names beside each other
once, for every taxon any numbered table of the second paper names, and marks the bins whose GTDB-Tk species has no
NCBI equivalent at all. IT ASSERTS NO NEW BIOLOGY: every name here is already in one of the inputs, and a name that
cannot be carried across is left empty and said to be empty, never guessed.

Where the taxa come from (`sources` says which of them named a row, several joined with ";")
  S12an   TAXA_ALL, patch 26's taxa_found.tsv: every phylum, genus and species found on contigs, with its NCBI
          taxon number and the GTDB-Tk name the pipeline already asserts
  bins    BINS, paper_11/work/lens_by_bin.tsv: the GTDB-Tk genus and species of EVERY ANALYSED BACTERIAL BIN.
          This is the bin set the paper analyses (the 2,231), and it is the set bin_species_map.tsv covers.
          lens_by_bin.tsv has NO has_gtdb_species column: the step derives it as S4 does
          (workflow/scripts/supplement_bins.py), yes when gtdb_species is not empty, and writes it to the map.
          P9_BINS, pathogens_extended/pathogen_bins_extended.tsv, holds only the bins that matched the 71-taxon
          list, so it is read for `label` and `primary_group` ALONE and never decides which bins exist; pass `-`
          to leave those two columns empty
  S12a    P9_TAXA, pathogens_extended/pathogen_taxa_extended.tsv: the 71 pathogen-related taxa and their labels
  S12u    PLANT_LIST, config/csc/post/plant_list_patch16.tsv: the 56 plant-pathogen taxa
  S12bf   S12BF, human_combined_33/human_pathogens_combined.tsv: every species of the combined human-pathogen list
          (all its rows, counted or not, since the table names them all), by `ncbi_name` and `taxid`
  S12bh   S12BH, human_combined_33/pathogen_calls_animal_plant.tsv: the species of the animal and plant
          classification, by `species` and `taxid`
  Patch 34 (17 December): these two replace S12at (patch 27's pathogen_calls.tsv), which patch 33 replaced in the
  paper. S12at's animal and plant rows are S12bh's byte for byte and its human rows are the screen call of S12bf, so
  the in_S12at column becomes in_S12bf and in_S12bh and no source names a table the paper no longer holds.
  Pass `-` for S12BF, S12BH (or PLANT_LIST) to leave that source out; the row's `sources` then does not name it.

Carrying a GTDB-Tk name to an NCBI name, in this order (`matched_on` records which step did it)
  conversion_table         config/csc/post/ncbi_to_gtdb_names_patch12.tsv read backwards. It is the reviewed table
                           of patch 12 and it wins over everything below: Sarcina perfringens -> Clostridium
                           perfringens, Escherichia boydii -> Shigella boydii.
  names_dmp_pass1          the name itself, against the full text of a names.dmp entry of `name_classes`
  names_dmp_pass2          patch 28's second pass: the same entries cut at the authority, which is how names.dmp
                           stores an old name with its author and year
  gtdb_suffix_stripped_*   the same two passes after a trailing `_[A-Z]` is stripped from the GENUS WORD
                           (Anbu, 16 December). A suffixed GTDB genus is a GTDB split of one NCBI genus, so
                           Pseudomonas_E coronafaciens is looked up as Pseudomonas coronafaciens and
                           `gtdb_genus_suffix_stripped` says so. The name stays in the table as GTDB-Tk writes it.
  (nothing)                `gtdb_only` is yes, the NCBI columns stay EMPTY and the GTDB-Tk name is kept as written.
                           This is the placeholder case - Rosenbergiella sp012345678 and the like - and the rows
                           your request asks to be marked.
A resolved taxid must have the rank the row has: a species name that only reaches a genus is not a species match.
A name below the rank species is lifted to its species through nodes.dmp, as in patches 26 to 28.

Tables (numbered in config/csc/post/paper_numbering_patch29.tsv)
  taxon_names.tsv          S12aw  one row per taxon: rank, NCBI name and taxon number, GTDB-Tk name, how the two
                                  were joined, bins and animals where a bin carries the name, and the sources
  bin_species_map.tsv             not numbered: one row per bin, its GTDB-Tk names and the NCBI species behind them.
                                  THIS IS THE JOIN KEY of the later patches (D2, D3); nothing else should rebuild it
  names_check.tsv                 not numbered: how many rows each matched_on and each source accounts for

Every column the step reads is checked against the header of its table first, and the step stops when one is missing.
It also stops when the bin table names no bin with a GTDB-Tk species.

Standard library only. Reads only; writes into OUT_DIR.
"""
import csv
import importlib.util
import json
import os
import re
import sys

csv.field_size_limit(10 ** 9)

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = _load("pathogen_contigs_12")
P26 = _load("human_pathogen_screen_26")
read, write = P12.read, P12.write

SUFFIX = re.compile(r"^([A-Z][a-z]+)_[A-Z]+$")      # Pseudomonas_E, Klebsiella_A: a GTDB split of an NCBI genus
RANKS = ["phylum", "genus", "species"]
SOURCES = ["S12an", "bins", "S12a", "S12u", "S12bf", "S12bh"]
DEFAULTS = {"name_classes": ["scientific name", "synonym", "equivalent name"],
            "second_pass_name_classes": ["synonym", "authority", "equivalent name"],
            "strip_gtdb_genus_suffix": True}
TAXON_COLS = ["rank", "ncbi_name", "ncbi_taxid", "gtdb_tk_name", "gtdb_genus_suffix_stripped", "gtdb_only",
              "matched_on", "bins", "animals"] + [f"in_{s}" for s in SOURCES] + ["sources", "note"]
BIN_NEED = ["bin_id", "run_accession", "sample_id", "study", "gtdb_genus", "gtdb_species"]   # read from lens_by_bin.tsv
MAP_COLS = ["bin_id", "run_accession", "sample_id", "study", "gtdb_genus", "gtdb_species", "has_gtdb_species",
            "gtdb_genus_suffix_stripped", "ncbi_name", "ncbi_taxid", "ncbi_rank", "matched_on", "gtdb_only",
            "reason_unmatched", "label", "primary_group"]


def die(msg):
    sys.exit(f"names_table_29: {msg}")


def header(path):
    """The column names of a table, read from its first line that is not a # comment (as read() does)."""
    with open(path, newline="") as h:
        for line in h:
            if not line.startswith("#"):
                return line.rstrip("\r\n").split("\t")
    return []


def need(path, cols, what):
    """Stop when a column this step reads is not in the table. A missing column must never read as empty (patch 29
    once read has_gtdb_species, which lens_by_bin.tsv does not have, and named no bin at all)."""
    have = header(path)
    miss = [c for c in cols if c not in have]
    if miss:
        die(f"{path} ({what}) has no column {miss}; its columns are {have[:15]}{' ...' if len(have) > 15 else ''}")


def clean(s):
    return " ".join((s or "").replace(" ", " ").split())


def strip_suffix(name):
    """(the name with a trailing _[A-Z] off its genus word, whether anything was stripped)."""
    parts = clean(name).split()
    if not parts:
        return "", False
    m = SUFFIX.match(parts[0])
    if not m:
        return clean(name), False
    return " ".join([m.group(1)] + parts[1:]), True


# ---- carrying one name across --------------------------------------------------------------------------------------
class Lookup:
    """names.dmp with patch 28's two passes, plus the reviewed conversion table read backwards."""

    def __init__(self, names_path, nodes_path, conversion_path, st):
        self.by_name, self.sci, self.by_short = P26.load_names(names_path, st["name_classes"],
                                                               st["second_pass_name_classes"])
        self.nodes = P26.load_nodes(nodes_path)
        self.st = st
        self.gtdb_to_ncbi = {}
        if conversion_path != "-":
            for r in read(conversion_path):
                gtdb, ncbi = clean(r["gtdb_name"]), clean(r["ncbi_name"])
                if gtdb and ncbi:
                    self.gtdb_to_ncbi.setdefault(P26.key(gtdb), ncbi)

    def rank_of(self, taxid):
        return self.nodes[taxid][1] if taxid in self.nodes else ""

    def _taxids(self, name, rank, by):
        """The taxids of `name` in index `by` that really have the wanted rank."""
        out = []
        for t in by.get(P26.key(name), []):
            if self.rank_of(t) == rank:
                hit = t
            elif rank == "species":
                hit = P26.to_species(t, self.nodes)          # a strain or subspecies name reaches its species
            else:
                hit = None
            if hit and self.rank_of(hit) == rank and hit not in out:
                out.append(hit)
        return out

    def ncbi_for(self, name, rank):
        """(ncbi_name, taxid, matched_on, suffix_stripped). Empty name and taxid when nothing carries across."""
        name = clean(name)
        if not name:
            return "", "", "", "no"
        conv = self.gtdb_to_ncbi.get(P26.key(name))
        if conv:
            t = self._taxids(conv, rank, self.by_name)
            return conv, (t[0] if t else ""), "conversion_table", "no"
        tries = [(name, "", "no")]
        if self.st["strip_gtdb_genus_suffix"]:
            stripped, did = strip_suffix(name)
            if did:
                tries.append((stripped, "gtdb_suffix_stripped_", "yes"))
        for candidate, prefix, did in tries:
            for pass_name, by in (("names_dmp_pass1", self.by_name), ("names_dmp_pass2", self.by_short)):
                t = self._taxids(candidate, rank, by)
                if t:
                    return self.sci.get(t[0], candidate), t[0], prefix + pass_name, did
        return "", "", "", "no"


# ---- the taxa of the main text ---------------------------------------------------------------------------------------
class Taxa:
    """One row per taxon, keyed by the NCBI taxon number where there is one and by the name where there is not."""

    def __init__(self, look):
        self.look = look
        self.rows = {}

    def add(self, rank, source, ncbi_name="", taxid="", gtdb_name=""):
        rank, ncbi_name, gtdb_name = clean(rank), clean(ncbi_name), clean(gtdb_name)
        if rank not in RANKS or not (ncbi_name or gtdb_name):
            return None
        stripped = "no"
        matched = "given" if (ncbi_name and taxid) else ""
        if not ncbi_name and gtdb_name:
            ncbi_name, taxid, matched, stripped = self.look.ncbi_for(gtdb_name, rank)
        elif ncbi_name and not taxid:
            t = self.look._taxids(ncbi_name, rank, self.look.by_name)
            taxid, matched = (t[0] if t else ""), ("names_dmp_pass1" if t else "")
        key = ("t", taxid) if taxid else ("n", rank, P26.key(gtdb_name or ncbi_name))
        row = self.rows.get(key)
        if row is None:
            row = {"rank": rank, "ncbi_name": ncbi_name, "ncbi_taxid": taxid, "gtdb_tk_name": gtdb_name,
                   "gtdb_genus_suffix_stripped": stripped,
                   "gtdb_only": "yes" if (gtdb_name and not ncbi_name) else "no",
                   "matched_on": matched, "bins": 0, "animals": set(),
                   "sources": [], "note": ""}
            self.rows[key] = row
        if gtdb_name and not row["gtdb_tk_name"]:
            row["gtdb_tk_name"] = gtdb_name
            row["gtdb_genus_suffix_stripped"] = stripped
        if ncbi_name and not row["ncbi_name"]:
            row["ncbi_name"], row["ncbi_taxid"], row["matched_on"] = ncbi_name, taxid, matched
            row["gtdb_only"] = "no"
        if source not in row["sources"]:
            row["sources"].append(source)
        return row

    def table(self):
        out = []
        for row in self.rows.values():
            out.append({**row, "animals": len(row["animals"]),
                        **{f"in_{s}": ("yes" if s in row["sources"] else "no") for s in SOURCES},
                        "sources": ";".join(row["sources"])})
        out.sort(key=lambda r: (RANKS.index(r["rank"]), -r["bins"],
                                (r["ncbi_name"] or r["gtdb_tk_name"]).lower()))
        return out


# ---- the run ---------------------------------------------------------------------------------------------------------
def main(taxa_path, bins_path, p9_bins_path, p9_path, plant_path, s12bf_path, s12bh_path, conv_path, names_path,
         nodes_path, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    os.makedirs(out, exist_ok=True)
    # every column read below must be in its table: a missing column stops the step instead of reading as empty
    need(taxa_path, ["rank", "taxid", "ncbi_name", "gtdb_tk_name"], "S12an, taxa_found.tsv")
    need(bins_path, BIN_NEED, "the analysed bins, lens_by_bin.tsv")
    if p9_bins_path != "-":
        need(p9_bins_path, ["bin_id", "label", "primary_group"], "the 71-taxon bins, pathogen_bins_extended.tsv")
    need(p9_path, ["rank", "ncbi_name"], "S12a, pathogen_taxa_extended.tsv")
    if plant_path != "-":
        need(plant_path, ["rank", "ncbi_name"], "S12u, the plant list")
    if s12bf_path != "-":
        need(s12bf_path, ["ncbi_name", "taxid"], "S12bf, human_pathogens_combined.tsv")
    if s12bh_path != "-":
        need(s12bh_path, ["species", "taxid"], "S12bh, pathogen_calls_animal_plant.tsv")
    if conv_path != "-":
        need(conv_path, ["gtdb_name", "ncbi_name"], "the reviewed conversion table")

    look = Lookup(names_path, nodes_path, conv_path, st)
    taxa = Taxa(look)

    # S12an: the taxa found on contigs carry their own NCBI taxon number and sometimes a reviewed GTDB-Tk name
    for r in read(taxa_path):
        taxa.add(r["rank"], "S12an", ncbi_name=r["ncbi_name"], taxid=clean(r["taxid"]), gtdb_name=r["gtdb_tk_name"])

    # the bins: their GTDB-Tk genus and species, and the map the later patches join on. The bin set is the
    # ANALYSED one; the 71-taxon table only lends `label` and `primary_group` to the bins it happens to hold.
    label_of = {}
    if p9_bins_path != "-":
        for r in read(p9_bins_path):
            label_of.setdefault(r["bin_id"], r)
    bin_rows, by_bin = read(bins_path), {}
    if not bin_rows:
        die(f"{bins_path} has no bin")
    mapping = []
    for b in bin_rows:
        if b["bin_id"] in by_bin:                              # a bin matches more than one list taxon in S12a
            continue
        by_bin[b["bin_id"]] = b
        genus, species = clean(b["gtdb_genus"]), clean(b["gtdb_species"])
        named = bool(species)                                  # S4's has_gtdb_species: a GTDB-Tk species was assigned
        grow = taxa.add("genus", "bins", gtdb_name=genus) if genus else None
        srow = taxa.add("species", "bins", gtdb_name=species) if named else None
        hit = srow or grow
        for row in (grow, srow):
            if row is not None:
                row["bins"] += 1
                if clean(b["run_accession"]):
                    row["animals"].add(b["run_accession"])
        stripped = (srow or grow or {}).get("gtdb_genus_suffix_stripped", "no") if hit else "no"
        mapping.append({"bin_id": b["bin_id"], "run_accession": b["run_accession"],
                        "sample_id": b["sample_id"], "study": b["study"],
                        "gtdb_genus": genus, "gtdb_species": species,
                        "has_gtdb_species": "yes" if named else "no",
                        "gtdb_genus_suffix_stripped": stripped,
                        "ncbi_name": (srow or {}).get("ncbi_name", "") if named else "",
                        "ncbi_taxid": (srow or {}).get("ncbi_taxid", "") if named else "",
                        "ncbi_rank": "species" if (named and (srow or {}).get("ncbi_taxid")) else "",
                        "matched_on": (srow or {}).get("matched_on", "") if named else "",
                        "gtdb_only": "yes" if (named and not (srow or {}).get("ncbi_taxid")) else "no",
                        "reason_unmatched": "" if not named else
                        ("" if (srow or {}).get("ncbi_taxid") else
                         "the GTDB-Tk species name reaches no NCBI species taxon number"),
                        "label": label_of.get(b["bin_id"], {}).get("label", ""),
                        "primary_group": label_of.get(b["bin_id"], {}).get("primary_group", "")})
        if not named:
            mapping[-1]["reason_unmatched"] = "the bin has no GTDB-Tk species name"
    if not any(m["has_gtdb_species"] == "yes" for m in mapping):
        die(f"none of the {len(mapping)} bins of {bins_path} has a GTDB-Tk species in gtdb_species; "
            f"a real bin set always names some, so the bin table is not the one this step expects")

    # the three lists the text still quotes
    for r in read(p9_path):
        taxa.add(r["rank"], "S12a", ncbi_name=r["ncbi_name"])
    if plant_path != "-":
        for r in read(plant_path):
            taxa.add(r["rank"], "S12u", ncbi_name=r["ncbi_name"])
    if s12bf_path != "-":
        for r in read(s12bf_path):
            taxa.add("species", "S12bf", ncbi_name=r["ncbi_name"], taxid=clean(r["taxid"]))
    if s12bh_path != "-":
        for r in read(s12bh_path):
            taxa.add("species", "S12bh", ncbi_name=r["species"], taxid=clean(r["taxid"]))

    rows = taxa.table()
    write(f"{out}/taxon_names.tsv", TAXON_COLS, rows)
    write(f"{out}/bin_species_map.tsv", MAP_COLS, mapping)
    check(rows, mapping, out)

    only = [r for r in rows if r["gtdb_only"] == "yes"]
    print(f"taxa of the main text: {len(rows)} "
          + ", ".join(f"{sum(1 for r in rows if r['rank'] == k)} {k}" for k in RANKS))
    print(f"with both names: {sum(1 for r in rows if r['ncbi_name'] and r['gtdb_tk_name'])}; "
          f"NCBI name only: {sum(1 for r in rows if r['ncbi_name'] and not r['gtdb_tk_name'])}; "
          f"GTDB-Tk name only (gtdb_only): {len(only)}")
    named = sum(1 for m in mapping if m["has_gtdb_species"] == "yes")
    print(f"bins with a GTDB-Tk species: {named} of {len(mapping)} ({100 * named / len(mapping):.1f}%)")
    print(f"bins mapped: {sum(1 for m in mapping if m['ncbi_taxid'])} of {len(mapping)} "
          f"({sum(1 for m in mapping if m['gtdb_only'] == 'yes')} with a GTDB-Tk species that reaches no NCBI "
          f"species, {sum(1 for m in mapping if m['has_gtdb_species'] != 'yes')} without a GTDB-Tk species at all)")


def check(rows, mapping, out):
    """Not numbered: how many rows each way of joining the two names accounts for."""
    out_rows = []
    for key in sorted({r["matched_on"] for r in rows if r["matched_on"]} | {""}):
        mine = [r for r in rows if r["matched_on"] == key]
        out_rows.append({"what": "taxon rows", "value": key or "(no NCBI name)", "rows": len(mine),
                         "species": sum(1 for r in mine if r["rank"] == "species")})
    for s in SOURCES:
        mine = [r for r in rows if r[f"in_{s}"] == "yes"]
        out_rows.append({"what": "named by source", "value": s, "rows": len(mine),
                         "species": sum(1 for r in mine if r["rank"] == "species")})
    for key in sorted({m["matched_on"] for m in mapping} | {""}):
        mine = [m for m in mapping if m["matched_on"] == key]
        out_rows.append({"what": "bins", "value": key or "(no NCBI species)", "rows": len(mine), "species": "NA"})
    for v in ("yes", "no"):
        out_rows.append({"what": "bins by has_gtdb_species", "value": v,
                         "rows": sum(1 for m in mapping if m["has_gtdb_species"] == v), "species": "NA"})
    write(f"{out}/names_check.tsv", ["what", "value", "rows", "species"], out_rows)


if __name__ == "__main__":
    if len(sys.argv) != 13:
        die(__doc__)
    main(*sys.argv[1:])

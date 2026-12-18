"""The pathogen master list and its three-way bin / read-only / absent split, in one rule with one threshold.

Why this script exists: the figure "152 taxa (31 with a bin, 51 read-only, 70 absent)" could not be reproduced from
any table in the repository, because no rule ever defined a single master list. Two lists existed side by side, with
different members, different bin sets and different read denominators:

  * the vertebrate-disease list of workflow/scripts/host_disease_taxa.py, carried into S7j, and
  * the 54 groups of config/pathogen_taxa.tsv, carried into results/pathogen_profile.

This script fixes the master list to the taxa of the host-disease table (the distinct `taxon` x `rank` pairs of
supplement/S7j_host_disease_all.tsv) and applies ONE documented threshold to it:

  with a bin  a taxon to which at least one of the 508 analysis bins is assigned;
  read-only   no such bin, and the taxon's Kraken2 clade reads reach `min_read_share` of the animal's bacterial
              reads (Kraken2 clade of taxid 2 in the same report) in at least one of the 60 animals;
  absent      neither.

Both sides of the read test come from the same report, so the numerator and the denominator are always the same
kind of count. The default profile is the cleaned one (the blank-removed reads); `--version unfiltered` runs the
same test on the Stage 3d reports.

The same counts are reported for the 54 groups of config/pathogen_taxa.tsv (matched to bins exactly as
pathogen_profile.py matches them, but against the 508 set) and for the union of the two lists, and the names of
host_disease_taxa.py that never reach S7j are listed with the reason.

usage: pathogen_taxa_master.py @<settings file> <out supplement dir> <out results dir>
"""
import csv
import json
import os
import re
import sys
from statistics import median

arg = sys.argv[1]
S = json.load(open(arg[1:])) if arg.startswith("@") else json.loads(arg)
SUP, OUT = sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)

THRESHOLD = float(S["min_read_share"])          # fraction, not percent: 0.001 is 0.1%
REPORT_RE = re.compile(r"^\s*([\d.]+)\t(\d+)\t(\d+)\t(\S+)\t(\d+)\t(\s*)(.*)$")
SUFFIX = re.compile(r"_[A-Z]+$")
RANK_LETTER = {"genus": "G", "species": "S"}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def norm(name):
    """GTDB name without its alphabet suffixes, as in pathogen_profile.py."""
    return " ".join(SUFFIX.sub("", p) for p in name.replace("s__", "").replace("g__", "").split() if p)


def parse_report(path):
    """Kraken2 report -> ({(name, rank letter): clade reads}, Bacteria clade reads).

    The same parse as host_disease_table.py: the first (highest) occurrence of a name wins, and the denominator is
    the clade count of taxid 2 in this very report.
    """
    out, bacteria = {}, 0
    for line in open(path):
        m = REPORT_RE.match(line.rstrip("\n"))
        if not m:
            continue
        _pct, clade, _direct, rank, taxid, _indent, name = m.groups()
        if int(taxid) == 2:
            bacteria = int(clade)
        key = (name.strip(), rank[0])
        if key not in out:
            out[key] = int(clade)
    return out, bacteria


# ---------------------------------------------------------------------------------- the 60 animals and their reads
samples = rd(S["samples"])
blanks = set(S["blanks"])
animals = [r for r in samples if r["run_accession"] not in blanks]
if len(animals) != S["expected_animals"]:
    sys.exit(f"{len(animals)} animals in {S['samples']}, expected {S['expected_animals']}")

version = S.get("version", "cleaned")
template = S["reports"][version]
profiles = {}
for a in animals:
    path = template.format(run=a["run_accession"])
    if not os.path.exists(path):
        sys.exit(f"{a['run_accession']}: no {version} Kraken2 report at {path}")
    clade, bacteria = parse_report(path)
    if not bacteria:
        sys.exit(f"{a['run_accession']}: no Bacteria clade in {path}")
    profiles[a["run_accession"]] = (clade, bacteria, a["sample_id"])


def read_side(name, rank):
    """-> (max share, the animal of the maximum, animals at or above the threshold)."""
    letter = RANK_LETTER[rank]
    best, best_animal, over = 0.0, "", []
    for run, (clade, bacteria, sample_id) in profiles.items():
        share = clade.get((name, letter), 0) / bacteria
        if share > best:
            best, best_animal = share, sample_id
        if share >= THRESHOLD:
            over.append(sample_id)
    return best, best_animal, sorted(over)


# ------------------------------------------------------------------------------------------ the 508 analysis bins
bins508 = rd(S["bin_set_508"])
if len(bins508) != S["expected_bins"]:
    sys.exit(f"{len(bins508)} bins in {S['bin_set_508']}, expected {S['expected_bins']}")
bin_ids = {b["bin_id"] for b in bins508}


def bin_key(identifier):
    """S7j writes `SRR..._bin.3`; the 508 table writes `SRR..__bin.3`."""
    return identifier.replace("_bin.", "__bin.")


# -------------------------------------------------------------- master list: the taxa of the host-disease table
s7j = rd(S["s7j"])
if len(s7j) != S["expected_s7j_rows"]:
    sys.exit(f"{len(s7j)} rows in {S['s7j']}, expected {S['expected_s7j_rows']}")

master = {}
for r in s7j:
    key = (r["taxon"], r["rank"])
    m = master.setdefault(key, {"bins": set(), "why": r["why_on_list"]})
    for identifier in (r["bin_ids"] or "").split(";"):
        if identifier and bin_key(identifier) in bin_ids:
            m["bins"].add(bin_key(identifier))

rows = []
for (name, rank), m in sorted(master.items()):
    share, animal, over = read_side(name, rank)
    status = "with_bin" if m["bins"] else ("read_only" if over else "absent")
    rows.append({
        "taxon": name, "rank": rank, "status": status,
        "analysis_bins_508": len(m["bins"]),
        "bin_ids_508": ";".join(sorted(m["bins"])),
        "max_read_share_of_bacterial_reads": f"{share:.6g}",
        "max_read_share_animal": animal,
        "animals_at_or_above_threshold": len(over),
        "animals_at_or_above_threshold_list": "; ".join(over),
        "why_on_list": m["why"],
    })

COLS = list(rows[0])
wr(f"{SUP}/{S['table_name']}", COLS, rows)

DICT = {
    "taxon": "Scientific name of the taxon, as it appears in supplement/S7j_host_disease_all.tsv.",
    "rank": "genus or species; the rank the read test is applied at.",
    "status": "with_bin, read_only or absent, by the single rule of this table (see analysis_bins_508 and "
              "animals_at_or_above_threshold).",
    "analysis_bins_508": "Bins of the 508-bin analysis set assigned to the taxon in S7j. One or more makes the "
                         "taxon with_bin.",
    "bin_ids_508": "The bin identifiers behind analysis_bins_508, `;`-separated.",
    "max_read_share_of_bacterial_reads": "Largest value over the 60 animals of (Kraken2 clade reads of the taxon) / "
                                         "(Kraken2 clade reads of Bacteria, taxid 2), both read from the same "
                                         f"{version} report of that animal.",
    "max_read_share_animal": "The animal (sample_id) of max_read_share_of_bacterial_reads.",
    "animals_at_or_above_threshold": f"Animals whose share reaches the threshold {THRESHOLD:g} "
                                     f"({THRESHOLD * 100:g}% of bacterial reads). One or more, with no bin, makes "
                                     "the taxon read_only.",
    "animals_at_or_above_threshold_list": "Those animals, `; `-separated.",
    "why_on_list": "The literature reason the taxon is on the vertebrate-disease list, copied from S7j.",
}
wr(f"{SUP}/{S['columns_name']}", ["table", "column", "description"],
   [{"table": S["table_name"], "column": c, "description": DICT[c]} for c in COLS])


def counts(items):
    out = {"with_bin": 0, "read_only": 0, "absent": 0}
    for status in items:
        out[status] += 1
    return out


master_counts = counts(r["status"] for r in rows)

# ------------------------------------------------------- the same counts for the 54 groups of pathogen_taxa.tsv
targets = rd(S["pathogen_taxa"])
for t in targets:
    t["names"] = {norm(t["ncbi_name"])} | {norm(a) for a in (t["gtdb_aliases"] or "").split(";") if a.strip()}
group_rows = []
for t in targets:
    matched = []
    for b in bins508:
        genus, species = norm(b["gtdb_genus"]), norm(b["gtdb_species"])
        if (t["rank"] == "genus" and genus in t["names"]) or (species and species in t["names"]):
            matched.append(b["bin_id"])
    share, animal, over = read_side(t["ncbi_name"], t["rank"])
    status = "with_bin" if matched else ("read_only" if over else "absent")
    group_rows.append({
        "label": t["label"], "ncbi_name": t["ncbi_name"], "rank": t["rank"], "status": status,
        "analysis_bins_508": len(matched), "bin_ids_508": ";".join(sorted(matched)),
        "max_read_share_of_bacterial_reads": f"{share:.6g}", "max_read_share_animal": animal,
        "animals_at_or_above_threshold": len(over),
        "in_master_list": "yes" if (t["ncbi_name"], t["rank"]) in master else "no",
    })
wr(f"{OUT}/pathogen_taxa_54_groups.tsv", list(group_rows[0]), group_rows)
group_counts = counts(r["status"] for r in group_rows)

# ------------------------------------------------------------------------------------------------- the union
union = {(r["taxon"], r["rank"]): r["status"] for r in rows}
added = 0
for g in group_rows:
    key = (g["ncbi_name"], g["rank"])
    if key not in union:
        union[key] = g["status"]
        added += 1
union_counts = counts(union.values())

# -------------------------------------------------- the names of host_disease_taxa.py that never reach S7j
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from host_disease_taxa import GENERA, SPECIES                                              # noqa: E402

names = [(n, "genus") for n, _ in GENERA] + [(n, "species") for n, _ in SPECIES]
ktax_names = set()
for line in open(S["ktaxonomy"]):
    f = [c.strip() for c in line.rstrip("\n").split("\t|\t")]
    if len(f) >= 5 and f[2] in ("G", "S"):
        ktax_names.add((f[4], f[2]))
missing = []
for name, rank in names:
    if (name, rank) in master:
        continue
    in_index = (name, RANK_LETTER[rank]) in ktax_names
    missing.append({
        "taxon": name, "rank": rank,
        "in_kraken2_index_taxonomy": "yes" if in_index else "no",
        "reason": ("the name is in the Kraken2 index taxonomy but no sample has a read, contig, bin or "
                   "virulence-gene hit for it, so host_disease_table.py writes no row"
                   if in_index else
                   "the name is not in the taxonomy of the Stage 3d Kraken2 index (a synonym or a taxon the "
                   "standard 16 GB index does not carry), so it can never be hit on any route"),
    })
wr(f"{OUT}/host_disease_names_missing_from_s7j.tsv", list(missing[0]), missing)

# ----------------------------------------------------------------------------------------------- the counts
summary = []
for label, c, n in (("master list (S7j taxa)", master_counts, len(rows)),
                    ("pathogen_taxa.tsv groups", group_counts, len(group_rows)),
                    ("union", union_counts, len(union))):
    summary.append({"list": label, "version": version, "taxa": n, **c,
                    "threshold_share_of_bacterial_reads": f"{THRESHOLD:g}", "bin_set": "508 analysis bins"})
wr(f"{OUT}/pathogen_taxa_master_counts.tsv", list(summary[0]), summary)

print(f"master list {len(rows)} taxa {master_counts}")
print(f"54 groups {group_counts}; union {len(union)} ({added} added) {union_counts}")
print(f"{len(missing)} of {len(names)} host_disease_taxa.py names never reach S7j")
print(f"median max share {median(float(r['max_read_share_of_bacterial_reads']) for r in rows):.3g}")

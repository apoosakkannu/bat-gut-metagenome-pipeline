"""S7j read columns with one share definition in the cleaned and in the unfiltered file.

The defect. `reads_share_of_bacterial_reads` of supplement/S7j_host_disease_all.tsv is written by
host_disease_table.py as

    Kraken2 clade reads of the taxon / Kraken2 clade reads of Bacteria (taxid 2), same report,

both read from the Stage 3d confidence-0.1 report of the animal's host-free reads. The cleaned file written by
blank_read_removal_cleaned_tables.py overwrote that column with `share_of_bacterial_reads` of
supplement/S3e_read_profiles_cleaned.tsv, which is a different quantity entirely:

    Bracken estimated reads of the taxon / sum of the Bracken bacterial reads at that rank.

Bracken redistributes the reads Kraken2 leaves at higher clades down to the genus or species level, so its
numerator is much larger than the Kraken2 clade count that stayed in `reads_kraken2_clade_reads` next to it, and
its denominator is a rank total rather than the Bacteria clade. The two effects do not cancel. That is why the
Kraken2 read counts are identical in all 3,791 rows while 1,112 share cells moved, some of them by a factor of
several hundred: for Campylobacter jejuni in 11A_Sauvo_Mallard_shotgun the 12 Kraken2 clade reads were divided by
464,331 bacterial reads in the published table (2.58e-05) and by a Bracken species total in the cleaned one
(5.3e-04), although blank removal takes that animal from 464,331 bacterial reads to 464,198.

The fix. This script rebuilds both files with the ORIGINAL definition on both sides: the numerator is the Kraken2
clade count of the taxon and the denominator the Kraken2 Bacteria clade count, both from the same report - the
Stage 3d report for the unfiltered file, the blank-removed report of the same animal for the cleaned one. The
cleaned file therefore also gets the cleaned Kraken2 clade count in `reads_kraken2_clade_reads` and the cleaned
Bracken estimate in `bracken_species_est_reads`; in the published cleaned file those two columns still held the
unfiltered numbers.

New files only: the published tables are left in place and the rebuilt ones carry a `_v2` suffix.

usage: s7j_read_shares.py @<settings file> <out supplement dir> <out results dir>
"""
import csv
import json
import os
import re
import sys

arg = sys.argv[1]
S = json.load(open(arg[1:])) if arg.startswith("@") else json.loads(arg)
SUP, OUT = sys.argv[2], sys.argv[3]
os.makedirs(SUP, exist_ok=True)
os.makedirs(OUT, exist_ok=True)

REPORT_RE = re.compile(r"^\s*([\d.]+)\t(\d+)\t(\d+)\t(\S+)\t(\d+)\t(\s*)(.*)$")
RANK_LETTER = {"genus": "G", "species": "S"}
VERSIONS = ("unfiltered", "cleaned")


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def parse_report(path):
    """-> ({(name, rank letter): clade reads}, Bacteria clade reads); the parse of host_disease_table.py."""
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


def bracken_species(path):
    if not os.path.exists(path):
        return {}
    return {r["name"]: int(float(r["new_est_reads"])) for r in rd(path)}


# ------------------------------------------------------------------------------------- the two profile versions
runs = sorted({r["run_accession"] for r in rd(S["s7j"])})
profiles = {v: {} for v in VERSIONS}
brackens = {v: {} for v in VERSIONS}
uncleaned = []
for v in VERSIONS:
    for run in runs:
        path = S["reports"][v].format(run=run)
        if v == "cleaned" and run in S["blanks"]:
            # The two blank extraction controls are the reference of the removal, so they are never cleaned:
            # their cleaned profile is their unfiltered one, and both versions of their rows are identical.
            path = S["reports"]["unfiltered"].format(run=run)
            uncleaned.append(run)
        if not os.path.exists(path):
            sys.exit(f"{run}: no {v} Kraken2 report at {path}")
        clade, bacteria = parse_report(path)
        if not bacteria:
            sys.exit(f"{run}: no Bacteria clade in {path}")
        profiles[v][run] = (clade, bacteria)
        bpath = S["bracken"]["unfiltered" if (v == "cleaned" and run in S["blanks"]) else v].format(run=run)
        brackens[v][run] = bracken_species(bpath)

# -------------------------------------------------------------------------------------------- rebuild the files
changes = []
for source, suffix in S["tables"]:
    rows = rd(source)
    cols = list(rows[0])
    built = {}
    for v in VERSIONS:
        out_rows = []
        for r in rows:
            run, name, rank = r["run_accession"], r["taxon"], r["rank"]
            clade, bacteria = profiles[v][run]
            reads = clade.get((name, RANK_LETTER[rank]), 0)
            share = reads / bacteria
            o = dict(r)
            o["reads_kraken2_clade_reads"] = str(reads)
            o["reads_share_of_bacterial_reads"] = f"{share:.3g}" if share else "0"
            brk = brackens[v][run].get(name)
            o["bracken_species_est_reads"] = "" if (rank != "species" or brk is None) else str(brk)
            o["bacterial_reads_denominator"] = str(bacteria)
            out_rows.append(o)
        built[v] = out_rows
    new_cols = cols + ["bacterial_reads_denominator"]
    for v in VERSIONS:
        wr(f"{SUP}/{suffix.format(version=v)}", new_cols, built[v])

    # cleaned against unfiltered, on the rebuilt pair
    moved = {c: 0 for c in ("reads_kraken2_clade_reads", "reads_share_of_bacterial_reads",
                            "bracken_species_est_reads", "bacterial_reads_denominator")}
    for a, b in zip(built["unfiltered"], built["cleaned"]):
        for c in moved:
            moved[c] += int(a[c] != b[c])
    # and the rebuilt unfiltered file against the published one, which must reproduce it
    published = {c: 0 for c in ("reads_kraken2_clade_reads", "reads_share_of_bacterial_reads")}
    for a, b in zip(rows, built["unfiltered"]):
        for c in published:
            published[c] += int(a[c] != b[c])
    changes.append({
        "table": os.path.basename(source), "rows": len(rows),
        **{f"cleaned_vs_unfiltered_{c}": n for c, n in moved.items()},
        **{f"rebuilt_vs_published_unfiltered_{c}": n for c, n in published.items()},
    })

wr(f"{OUT}/s7j_read_share_changes.tsv", list(changes[0]), changes)
print("not cleaned (blank extraction controls, unfiltered profile used on both sides):", sorted(set(uncleaned)))

definition = [
    {"file": "published S7j_host_disease_all.tsv / _unfiltered.tsv", "numerator": "Kraken2 clade reads of the taxon",
     "denominator": "Kraken2 clade reads of Bacteria (taxid 2)", "profile": "Stage 3d confidence-0.1 report",
     "tool": "Kraken2"},
    {"file": "published S7j_host_disease_all_cleaned.tsv", "numerator": "Bracken estimated reads of the taxon",
     "denominator": "sum of the Bracken bacterial reads at the taxon's rank",
     "profile": "S3e_read_profiles_cleaned.tsv (blank-removed reads)", "tool": "Bracken"},
    {"file": "rebuilt _unfiltered_v2.tsv", "numerator": "Kraken2 clade reads of the taxon",
     "denominator": "Kraken2 clade reads of Bacteria (taxid 2)", "profile": "Stage 3d confidence-0.1 report",
     "tool": "Kraken2"},
    {"file": "rebuilt _cleaned_v2.tsv", "numerator": "Kraken2 clade reads of the taxon",
     "denominator": "Kraken2 clade reads of Bacteria (taxid 2)",
     "profile": "blank-removed report of the same animal", "tool": "Kraken2"},
]
wr(f"{OUT}/s7j_share_definitions.tsv", list(definition[0]), definition)

for c in changes:
    print(c["table"], "rows", c["rows"],
          "share cells cleaned vs unfiltered", c["cleaned_vs_unfiltered_reads_share_of_bacterial_reads"],
          "| rebuilt unfiltered differs from published in",
          c["rebuilt_vs_published_unfiltered_reads_share_of_bacterial_reads"], "share cells and",
          c["rebuilt_vs_published_unfiltered_reads_kraken2_clade_reads"], "read cells")

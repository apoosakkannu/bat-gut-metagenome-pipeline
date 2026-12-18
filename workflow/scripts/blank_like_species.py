"""Species-level blank-like flag for the 60 animals, target `blank_like_species`.

A species is flagged in an animal when its share in an extraction blank (Blank2 or Blank3) exceeds `flag_fraction`
(10%) of its share in the animal: Bracken species level of the Kraken2 read profile, supplement/S3a_read_profiles.tsv,
columns `share_of_bacterial_reads`, `Blank2_share`, `Blank3_share`. The flag is recomputed here and must equal the
S3a `blank_flag` column on every species row. An animal is blank-like when the flagged species together hold at least
`blank_like_share` (50%) of its bacterial reads at species level. The seven-genus rule of blank_like_animals.py is not
used; its table is read only to list the animals that change.

Read-level evidence is reported beside the flag and never enters it:
- share of the animal's host-free reads mapping to the Blank2 and the Blank3 contigs (bowtie2, primary mapped reads /
  all host-free reads), from the existing mapping tables only: mallards Blank2 (results/stage3c_assembly/
  blank2_mapping.tsv), blackbirds Blank2 and Blank3 (docs/blank_like_species/inputs/blackbird_blank_mapping.tsv).
  No mapping exists for the bats, the wood pigeons or the mallards against Blank3; those cells are empty and
  `blank_mapping_source` says so. Nothing is mapped again.
- blank reads per megabase of the animal's bins: extraction-blank reads (Blank2 + Blank3) aligned to the set B
  contigs of its bacterial analysis bins (508 set) / megabases of those contigs, summed over the bins from
  docs/blank_similar_bins_check/drop_rules_all_bins.tsv. Empty when the animal has no bin.

usage: blank_like_species.py <settings json> <out S1> <out S1 columns> <out blank-like animals> <out flagged species>
                             <out changes> <out counts>
"""
import csv
import json
import sys
from collections import defaultdict

if len(sys.argv) != 8:
    sys.exit(__doc__)
S = json.loads(sys.argv[1])
OUT_S1, OUT_S1_COLS, OUT_BL, OUT_SPECIES, OUT_CHANGES, OUT_COUNTS = sys.argv[2:8]
FRACTION, BL_SHARE, LOW = float(S["flag_fraction"]), float(S["blank_like_share"]), float(S["load_low"])
BLANKS = S["blanks"]
HOST_GROUP = {"Mallard": "mallard", "Nathusius bat": "nathusius_bat", "Black bird": "blackbird",
              "Wood pigeon": "wood_pigeon"}
HOST_ORDER = list(HOST_GROUP)


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, fields, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


s1_rows = rd(S["s1"])
s1_fields = list(s1_rows[0].keys())
animals = {r["run_accession"]: r for r in s1_rows if r["group"] == "sample"}
if len(animals) != int(S["expected_animals"]):
    sys.exit(f"{len(animals)} animals in S1, expected {S['expected_animals']}")

# ---------------- species flags, recomputed and checked against S3a blank_flag
species = defaultdict(list)
total = defaultdict(float)
mismatch = 0
for r in rd(S["s3a"]):
    if r["rank"] != "species" or r["run_accession"] not in animals:
        continue
    a = float(r["share_of_bacterial_reads"])
    total[r["run_accession"]] += a
    hit = [b for b in BLANKS if float(r[f"{b}_share"]) > FRACTION * a]
    flag = ";".join(hit) if hit else "no"
    if flag != r["blank_flag"]:
        mismatch += 1
    if hit:
        species[r["run_accession"]].append({"taxon": r["taxon"], "taxid": r["taxid"], "share": a,
                                            "Blank2_share": r["Blank2_share"], "Blank3_share": r["Blank3_share"],
                                            "flagged_in": flag})
if mismatch:
    sys.exit(f"{mismatch} species rows where the recomputed flag differs from S3a blank_flag")
missing = set(animals) - set(total)
if missing:
    sys.exit(f"no species rows in S3a for {sorted(missing)}")
bad = {k: v for k, v in total.items() if abs(v - 1) > 1e-4}
if bad:
    sys.exit(f"species shares do not sum to 1: {bad}")
share = {run: sum(s["share"] for s in species[run]) for run in animals}
blank_like = {run: share[run] >= BL_SHARE for run in animals}

# ---------------- genus rule (comparison only): its table, and the seven-genus share of every animal from S3a
genus = {r["run_accession"]: float(r["blank_genus_share"]) for r in rd(S["genus_table"])}
genus_share = defaultdict(float)
for r in rd(S["s3a"]):
    if r["rank"] == "genus" and r["taxon"] in S["genus_rule_genera"]:
        genus_share[r["run_accession"]] += float(r["share_of_bacterial_reads"])
if {r for r in animals if genus_share[r] >= BL_SHARE} != set(genus):
    sys.exit("the seven-genus shares of S3a do not reproduce the genus-rule table")

# ---------------- read-level evidence
mapping = {}
for r in rd(S["mallard_mapping"]):
    mapping[r["run_accession"]] = {"Blank2": float(r["reads_mapped_pct"]) / 100, "Blank3": None,
                                   "source": "mallard Blank2 mapping (results/stage3c_assembly/blank2_mapping.tsv); "
                                             "no Blank3 mapping"}
for r in rd(S["blackbird_mapping"]):
    mapping[r["run_accession"]] = {"Blank2": float(r["blank2_pct"]) / 100, "Blank3": float(r["blank3_pct"]) / 100,
                                   "source": "blackbird Blank2 and Blank3 mapping "
                                             "(docs/blank_like_species/inputs/blackbird_blank_mapping.tsv)"}
bins = {r["bin"]: r for r in rd(S["bin_reads"])}
bin_sum = defaultdict(lambda: [0, 0, 0])
for r in rd(S["s4"]):
    if r["analysis_set"] == "yes" and r["bacterial"] == "yes":
        b = bins[r["bin_id"]]
        acc = bin_sum[r["run_accession"]]
        acc[0] += 1
        acc[1] += int(b["blank_reads_total"])
        acc[2] += int(b["bp_set_B"])
n_bins = sum(v[0] for v in bin_sum.values())
if n_bins != int(S["expected_bins"]):
    sys.exit(f"{n_bins} bacterial analysis bins, expected {S['expected_bins']}")


def f4(x):
    return "" if x is None else f"{x:.4f}"


def f6(x):
    return "" if x is None else f"{x:.6f}"


# ---------------- new S1
new_cols = ["blank_like_species", "flagged_species_share", "flagged_species", "blank2_mapped_read_share",
            "blank3_mapped_read_share", "blank_mapping_source", "bin_blank_reads", "bin_set_b_mb",
            "bin_blank_reads_per_mb"]
out_rows = []
for r in s1_rows:
    row = dict(r)
    run = r["run_accession"]
    if run in animals:
        m = mapping.get(run)
        bs = bin_sum.get(run)
        row.update({
            "blank_like_species": "yes" if blank_like[run] else "no",
            "flagged_species_share": f4(share[run]),
            "flagged_species": len(species[run]),
            "blank2_mapped_read_share": f6(m["Blank2"]) if m else "",
            "blank3_mapped_read_share": f6(m["Blank3"]) if m else "",
            "blank_mapping_source": m["source"] if m else "not mapped (no existing animal-to-blank mapping for this "
                                                          "host group)",
            "bin_blank_reads": bs[1] if bs else "",
            "bin_set_b_mb": f"{bs[2] / 1e6:.3f}" if bs else "",
            "bin_blank_reads_per_mb": f"{bs[1] / bs[2] * 1e6:.2f}" if bs and bs[2] else "",
        })
    else:
        row.update({c: "" for c in new_cols})
    out_rows.append(row)
write(OUT_S1, s1_fields + new_cols, out_rows)

cols = [r for r in rd(S["s1_columns"])]
cols += [
    {"column": "blank_like_species", "description": f"`yes` when the species flagged against the extraction blanks "
     f"hold at least {BL_SHARE:.0%} of the animal's bacterial reads at species level (`flagged_species_share` >= "
     f"{BL_SHARE:g}); a species is flagged when its share in Blank2 or Blank3 exceeds {FRACTION:.0%} of its share in "
     "the animal. Replaces the seven-genus rule. Empty for the blanks.",
     "source": "supplement/S3a_read_profiles.tsv, rank species (`share_of_bacterial_reads`, `Blank2_share`, "
               "`Blank3_share`; flag equals `blank_flag`)"},
    {"column": "flagged_species_share", "description": "Share (0-1) of the animal's bacterial reads (Bracken, species "
     "level) in species flagged against Blank2 or Blank3.", "source": "supplement/S3a_read_profiles.tsv"},
    {"column": "flagged_species", "description": "Number of flagged species in the animal (species listed in S3a, "
     "Bracken threshold 10 reads).", "source": "supplement/S3a_read_profiles.tsv"},
    {"column": "blank2_mapped_read_share", "description": "Read-level evidence, not part of the flag: share (0-1) of "
     "the animal's host-free reads that map (bowtie2 defaults, primary alignments) to the Blank2 MEGAHIT contigs. "
     "Empty where no mapping exists (bats, wood pigeons).",
     "source": "results/stage3c_assembly/blank2_mapping.tsv (mallards); "
               "docs/blank_like_species/inputs/blackbird_blank_mapping.tsv (blackbirds)"},
    {"column": "blank3_mapped_read_share", "description": "As `blank2_mapped_read_share`, for the Blank3 contigs. "
     "Mapped for the blackbirds only.", "source": "docs/blank_like_species/inputs/blackbird_blank_mapping.tsv"},
    {"column": "blank_mapping_source", "description": "Which mapping table gives the two columns above, or why they "
     "are empty.", "source": "this table"},
    {"column": "bin_blank_reads", "description": "Read-level evidence, not part of the flag: extraction-blank reads "
     "(Blank2 + Blank3, >= 99% identity over >= 90% of the read) aligned to the set B contigs of the animal's "
     "bacterial analysis bins. Empty when the animal has no such bin.",
     "source": "docs/blank_similar_bins_check/drop_rules_all_bins.tsv `blank_reads_total`, bins of "
               "supplement/S4_bins_508.tsv (analysis_set and bacterial)"},
    {"column": "bin_set_b_mb", "description": "Megabases of set B contigs (>= 1.5 kb) in those bins.",
     "source": "docs/blank_similar_bins_check/drop_rules_all_bins.tsv `bp_set_B`"},
    {"column": "bin_blank_reads_per_mb", "description": "`bin_blank_reads` per megabase of `bin_set_b_mb`: blank "
     "reads per megabase of the animal's bins.", "source": "this table"},
]
write(OUT_S1_COLS, ["column", "description", "source"], cols)

# ---------------- blank-like animals (the format of blank_audit_part2_blank_like_animals.tsv, read by the figures)
bl_rows = []
for run, a in animals.items():
    if not blank_like[run]:
        continue
    top = sorted(species[run], key=lambda s: -s["share"])[:3]
    m = mapping.get(run)
    bs = bin_sum.get(run)
    bl_rows.append({
        "run_accession": run, "sample_id": a["sample_id"], "host_group": HOST_GROUP[a["host"]],
        "cell_equivalents": a["cell_equivalents"], "load_tier": a["load_tier"],
        "low_load": "yes" if float(a["cell_equivalents"]) < LOW else "no",
        "flagged_species_share": f4(share[run]), "flagged_species": len(species[run]),
        "top_flagged_species": "; ".join(f"{s['taxon']} {s['share']:.3f}" for s in top),
        "genus_rule_blank_like": "yes" if run in genus else "no",
        "blank2_mapped_read_share": f6(m["Blank2"]) if m else "",
        "blank3_mapped_read_share": f6(m["Blank3"]) if m else "",
        "analysis_bins": bs[0] if bs else 0,
        "bin_blank_reads_per_mb": f"{bs[1] / bs[2] * 1e6:.2f}" if bs and bs[2] else "",
    })
bl_rows.sort(key=lambda r: (r["host_group"], -float(r["flagged_species_share"]), r["run_accession"]))
write(OUT_BL, list(bl_rows[0].keys()), bl_rows)

# ---------------- flagged species per animal (long)
sp_rows = []
for run in sorted(animals, key=lambda r: (HOST_ORDER.index(animals[r]["host"]), animals[r]["sample_id"])):
    for s in sorted(species[run], key=lambda s: -s["share"]):
        sp_rows.append({"run_accession": run, "sample_id": animals[run]["sample_id"],
                        "host_group": HOST_GROUP[animals[run]["host"]],
                        "blank_like_species": "yes" if blank_like[run] else "no", "taxon": s["taxon"],
                        "taxid": s["taxid"], "share_of_bacterial_reads": f"{s['share']:.6f}",
                        "Blank2_share": s["Blank2_share"], "Blank3_share": s["Blank3_share"],
                        "flagged_in": s["flagged_in"]})
write(OUT_SPECIES, list(sp_rows[0].keys()), sp_rows)

# ---------------- every animal, genus rule against species rule
ch_rows = []
for run in sorted(animals, key=lambda r: (HOST_ORDER.index(animals[r]["host"]), -share[r])):
    a = animals[run]
    g, s = run in genus, blank_like[run]
    change = "unchanged" if g == s else ("added" if s else "removed")
    reason = ""
    if change != "unchanged":
        top = sorted(species[run], key=lambda x: -x["share"])[:3]
        reason = (f"flagged species {share[run]:.1%} of bacterial reads ({'>=' if s else '<'} {BL_SHARE:.0%}), seven "
                  f"genera {genus_share[run]:.1%} ({'>=' if g else '<'} {BL_SHARE:.0%}); largest flagged species: "
                  + ", ".join(f"{x['taxon']} {x['share']:.1%} ({x['flagged_in']})" for x in top))
    ch_rows.append({"run_accession": run, "sample_id": a["sample_id"], "host_group": HOST_GROUP[a["host"]],
                    "cell_equivalents": a["cell_equivalents"],
                    "low_load": "yes" if float(a["cell_equivalents"]) < LOW else "no",
                    "flagged_species_share": f4(share[run]), "seven_genus_share": f4(genus_share[run]),
                    "blank_like_species": "yes" if s else "no", "blank_like_genus_rule": "yes" if g else "no",
                    "change": change, "reason": reason})
write(OUT_CHANGES, list(ch_rows[0].keys()), ch_rows)

# ---------------- counts by host group and load tier
cnt_rows = []
for h in HOST_ORDER + ["all"]:
    for tier, test in (("below_80", lambda c: c < LOW), ("at_or_above_80", lambda c: c >= LOW), ("all", None)):
        runs = [r for r, a in animals.items() if (h == "all" or a["host"] == h)
                and (test is None or test(float(a["cell_equivalents"])))]
        cnt_rows.append({"host_group": "all" if h == "all" else HOST_GROUP[h], "load": tier, "animals": len(runs),
                         "blank_like_genus_rule": sum(r in genus for r in runs),
                         "blank_like_species": sum(blank_like[r] for r in runs),
                         "added": sum(blank_like[r] and r not in genus for r in runs),
                         "removed": sum(r in genus and not blank_like[r] for r in runs)})
write(OUT_COUNTS, list(cnt_rows[0].keys()), cnt_rows)

n = sum(blank_like.values())
added = [animals[r]["sample_id"] for r in animals if blank_like[r] and r not in genus]
removed = [animals[r]["sample_id"] for r in animals if r in genus and not blank_like[r]]
exp = S.get("expected_blank_like")
if exp is not None and n != int(exp):
    sys.exit(f"{n} blank-like animals, expected {exp}")
print(f"species flag matches S3a blank_flag on every row; blank-like {n} (genus rule {len(genus)}); "
      f"added {added}; removed {removed}")

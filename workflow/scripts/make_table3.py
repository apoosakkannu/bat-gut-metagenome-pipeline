#!/usr/bin/env python3
"""Table 3 of the birds-bat manuscript: taxonomy of the bacterial analysis bins by host group.

Usage: python3 make_table3.py supplement/S4_bins.tsv supplement/S3c_bin_gtdb.tsv out.tsv [expected bins, default 509]
Bins: S4 `analysis_set` yes and `bacterial` yes (509). Taxonomy is GTDB-Tk r220 from S4; the RED value comes from S3c.
A bin looks like a new taxon by RED when GTDB-Tk placed it by RED (S3c `red_value` present) and the placement falls
outside every named genus (no GTDB genus). These are split into two columns by the lowest named rank: likely new
genera (lowest rank family) and likely new families (lowest rank order).
Top genera: the five genera with most bins, ties by name; placeholder genera count as genera.
"""
import sys
import pandas as pd

s4, s3c, out = sys.argv[1:4]
EXPECTED_BINS = int(sys.argv[4]) if len(sys.argv) > 4 else 509
HOSTS = [("mallard", "Mallard"), ("nathusius_bat", "Nathusius' bat"), ("blackbird", "Blackbird"), ("wood_pigeon", "Wood pigeon")]

s = pd.read_csv(s4, sep="\t", dtype=str, keep_default_na=False)
c = pd.read_csv(s3c, sep="\t", dtype=str, keep_default_na=False)
b = s[(s.analysis_set == "yes") & (s.bacterial == "yes")].merge(c[["bin_id", "red_value"]], on="bin_id", how="left", validate="1:1")
if len(b) != EXPECTED_BINS:
    sys.exit(f"expected {EXPECTED_BINS} bacterial analysis bins, found {len(b)}")
if b.red_value.isna().any():
    sys.exit("bins missing from S3c: " + ", ".join(b.bin_id[b.red_value.isna()]))
if set(b.host_group) - {h for h, _ in HOSTS}:
    sys.exit(f"unknown host groups: {set(b.host_group) - {h for h, _ in HOSTS}}")


def novel(d):
    """Placed by RED outside every named genus."""
    return (d.gtdb_genus == "") & (d.red_value != "")


def summarise(d):
    genus = d.gtdb_genus[d.gtdb_genus != ""].value_counts()
    top = sorted(genus.items(), key=lambda kv: (-kv[1], kv[0]))[:5]
    return {
        "bins (n)": len(d),
        "bins with a species at 95% ANI (n)": int((d.species_at_95ani == "yes").sum()),
        "distinct species (n)": d.gtdb_species[d.gtdb_species != ""].nunique(),
        "distinct genera (n)": len(genus),
        "distinct families (n)": d.gtdb_family[d.gtdb_family != ""].nunique(),
        "bins with no genus (n)": int((d.gtdb_genus == "").sum()),
        "likely new genera (bins)": int((novel(d) & (d.lowest_rank == "family")).sum()),
        "likely new families (bins)": int((novel(d) & (d.lowest_rank == "order")).sum()),
        "five most frequent genera (bins)": "; ".join(f"{g} ({n})" for g, n in top),
    }


rows = {label: summarise(b[b.host_group == h]) for h, label in HOSTS}
rows["All animals"] = summarise(b)
t = pd.DataFrame(rows).T
t.index.name = "Group"
t.to_csv(out, sep="\t")
nov = b[novel(b)]
if not set(nov.lowest_rank) <= {"family", "order"}:
    sys.exit(f"new taxa with lowest rank outside family/order: {nov.lowest_rank.value_counts().to_dict()}")
print(t.T.to_string())
print()
print("new taxa by RED, lowest rank:", nov.lowest_rank.value_counts().to_dict())

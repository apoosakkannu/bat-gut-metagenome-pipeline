"""Pathogen taxa of the second paper matched against the refined bins of a CSC set (patch 8).

The bin side of workflow/scripts/pathogen_profile.py, on the second paper's own taxon list
(config/csc/post/pathogen_taxa_second_paper.tsv) and on the set's S4 bin table. The matching rule is
pathogen_profile.py's and does not change: the GTDB alphabet suffixes are removed from the bin's genus and species
(`Campylobacter_D jejuni` -> `Campylobacter jejuni`), a genus target matches on the genus, a species target on the
species, and a name in `gtdb_aliases` matches whatever the target's rank is (Shigella -> Escherichia flexneri).

What this adds over the first manuscript's list is the `grain` column of the taxon list:

  species         the target is a species and was matched on the species name
  genus           the genus is the intended grain
  genus_fallback  the genus is a fallback because GTDB gives the bins of this genus no species name; a match is a
                  genus-level call and does not say the bin is the disease-causing species

Every target gets `bins` and `species_named_bins` beside that column, so a genus_fallback target shows how many of
its bins GTDB actually named, and a genus target whose bins are all unnamed is visible as such. No read side: this
patch adds no Kraken2 or Bracken step, and the read shares of the first manuscript's table are not reproduced here.

usage: pathogen_bins.py <taxa tsv> <S4 bins tsv> <out dir>
  pathogen_bins.tsv       one row per (target, bin) of the analysis set
  pathogen_taxa_bins.tsv  one row per target, with its bins, animals and species resolution
  pathogen_bins_excluded.tsv  matches outside the analysis set (low quality or not bacterial), kept out of the two
                          tables above so the counts have one definition

Standard library only.
"""
import csv
import os
import re
import sys

SUFFIX = re.compile(r"_[A-Z]+$")


def rd(path):
    with open(path, newline="") as h:
        return [r for r in csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t")]


def write(path, cols, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def norm(name):
    """GTDB name without its alphabet suffixes, as workflow/scripts/pathogen_profile.py reads it."""
    return " ".join(SUFFIX.sub("", p) for p in (name or "").replace("s__", "").replace("g__", "").split() if p)


BIN_COLS = ["label", "rank", "grain", "bin_id", "run_accession", "sample_id", "host", "host_group", "quality",
            "gtdb_genus", "gtdb_species", "has_gtdb_species", "checkm2_completeness", "checkm2_contamination",
            "size_bp", "contigs", "gtdb_closest_reference", "gtdb_closest_ani", "matched_on"]
TAXON_COLS = ["label", "rank", "grain", "ncbi_name", "bins", "species_named_bins", "animals", "host_groups",
              "gtdb_species_seen", "genus_level_only", "note"]


def main(taxa_path, s4_path, out):
    targets = rd(taxa_path)
    if {t["rank"] for t in targets} - {"genus", "species"}:
        sys.exit("rank must be genus or species")
    if len({t["label"] for t in targets}) != len(targets):
        sys.exit("duplicate label in the taxa table")
    for t in targets:
        t["names"] = {norm(t["ncbi_name"])} | {norm(a) for a in t.get("gtdb_aliases", "").split(";") if a.strip()}

    bins = rd(s4_path)
    kept = {b["bin_id"] for b in bins if b.get("analysis_set") == "yes" and b.get("bacterial") == "yes"}
    bin_rows, excluded, per_target = [], [], {t["label"]: [] for t in targets}
    for b in bins:
        genus, species = norm(b.get("gtdb_genus", "")), norm(b.get("gtdb_species", ""))
        for t in targets:
            on = ("genus" if t["rank"] == "genus" and genus in t["names"]
                  else "species" if species and species in t["names"] else "")
            if not on:
                continue
            row = {"label": t["label"], "rank": t["rank"], "grain": t.get("grain", t["rank"]), "matched_on": on, **b}
            if b["bin_id"] in kept:
                bin_rows.append(row)
                per_target[t["label"]].append(b)
            else:
                excluded.append({**row, "reason": f"analysis_set={b.get('analysis_set')} bacterial={b.get('bacterial')}"})

    taxon_rows = []
    for t in targets:
        bs = per_target[t["label"]]
        named = [b for b in bs if norm(b.get("gtdb_species", ""))]
        taxon_rows.append({
            "label": t["label"], "rank": t["rank"], "grain": t.get("grain", t["rank"]), "ncbi_name": t["ncbi_name"],
            "bins": len(bs), "species_named_bins": len(named),
            "animals": len({b["run_accession"] for b in bs}),
            "host_groups": ";".join(sorted({b.get("host_group", "") for b in bs} - {""})),
            "gtdb_species_seen": ";".join(sorted({norm(b["gtdb_species"]) for b in named})),
            # The call is genus-level only when bins were found and GTDB named none of them to species.
            "genus_level_only": "yes" if bs and not named else "no",
            "note": t.get("note", "")})

    write(f"{out}/pathogen_bins.tsv", BIN_COLS, bin_rows)
    write(f"{out}/pathogen_taxa_bins.tsv", TAXON_COLS, taxon_rows)
    write(f"{out}/pathogen_bins_excluded.tsv", BIN_COLS + ["reason"], excluded)
    with_bins = [r for r in taxon_rows if r["bins"]]
    fallback = [r["label"] for r in with_bins if r["grain"] == "genus_fallback"]
    unnamed = [r["label"] for r in with_bins if r["genus_level_only"] == "yes"]
    print(f"{len(kept)} analysis bins, {len(targets)} targets: {len(with_bins)} with a bin, {len(bin_rows)} "
          f"(target, bin) matches, {len(excluded)} outside the analysis set; genus_fallback targets with a bin "
          f"{fallback}; targets whose bins GTDB never named to species {unnamed} -> {out}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:4])

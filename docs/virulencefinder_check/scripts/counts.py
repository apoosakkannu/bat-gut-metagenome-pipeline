"""Per diet group, per host species and per bin counts of the VirulenceFinder-database check."""
import collections, csv

W = "WORKDIR/vfcheck-1204"
REPO = "WORKDIR/birds-bat-s3b-1117/repo"

rows = list(csv.DictReader(open(f"{W}/out/genes_by_bat.tsv"), delimiter="\t"))
summ = list(csv.DictReader(open(f"{W}/out/per_bat_summary.tsv"), delimiter="\t"))
bins = list(csv.DictReader(open(f"{W}/out/genes_by_bin.tsv"), delimiter="\t"))
new = {(r["database"], r["gene"]) for r in csv.DictReader(open(f"{W}/out/gene_novelty.tsv"), delimiter="\t")
       if r["new_by_sequence"] == "yes"}

allbins = {}
for r in csv.DictReader(open(f"{REPO}/supplement/S11b_public_bat_bins.tsv"), delimiter="\t"):
    allbins[r["bin_id"]] = r

# per bat, with the gene list
by_bat = collections.defaultdict(list)
for r in rows:
    by_bat[r["sample"]].append(r["gene"])
bins_by_sample = collections.defaultdict(set)
for r in bins:
    bins_by_sample[r["sample"]].add(r["bin_id"])
nbins = collections.Counter(b["sample"] for b in allbins.values())

with open(f"{W}/out/per_bat_table.tsv", "w", newline="") as fh:
    wtr = csv.writer(fh, delimiter="\t")
    wtr.writerow(["sample", "diet", "host_species", "genes", "genes_new_vs_four_databases",
                  "bins_total", "bins_with_hits", "gene_list"])
    for s in summ:
        g = sorted(by_bat[s["sample"]])
        nnew = len({(r["database"], r["gene"]) for r in rows
                    if r["sample"] == s["sample"] and (r["database"], r["gene"]) in new})
        wtr.writerow([s["sample"], s["diet"], s["host_species"], len(g), nnew,
                      nbins.get(s["sample"], 0), len(bins_by_sample[s["sample"]]),
                      "; ".join(g) if g else ""])


def group(key):
    out = {}
    for s in summ:
        k = s[key]
        d = out.setdefault(k, {"bats": 0, "bats_with_hits": 0, "genes": set(), "new": set(),
                               "bins_total": 0, "bins_with_hits": set()})
        d["bats"] += 1
        d["bins_total"] += nbins.get(s["sample"], 0)
        gs = {(r["database"], r["gene"]) for r in rows if r["sample"] == s["sample"]}
        if gs:
            d["bats_with_hits"] += 1
        d["genes"] |= gs
        d["new"] |= gs & new
        d["bins_with_hits"] |= bins_by_sample[s["sample"]]
    return out


for key, name in (("diet", "by_diet"), ("host_species", "by_species")):
    g = group(key)
    with open(f"{W}/out/counts_{name}.tsv", "w", newline="") as fh:
        wtr = csv.writer(fh, delimiter="\t")
        wtr.writerow([key, "bats", "bats_with_hits", "distinct_genes", "genes_new_vs_four_databases",
                      "bins_total", "bins_with_hits", "genes"])
        for k in sorted(g):
            d = g[k]
            wtr.writerow([k, d["bats"], d["bats_with_hits"], len(d["genes"]), len(d["new"]),
                          d["bins_total"], len(d["bins_with_hits"]),
                          "; ".join(sorted(x[1] for x in d["genes"]))])

# bin summary
bs = collections.defaultdict(set)
for r in bins:
    bs[r["bin_id"]].add(r["gene"])
with open(f"{W}/out/bins_with_hits.tsv", "w", newline="") as fh:
    wtr = csv.writer(fh, delimiter="\t")
    wtr.writerow(["bin_id", "sample", "diet", "host_species", "in_analysis_set", "quality",
                  "gtdb_name", "genes", "gene_list"])
    diet = {s["sample"]: (s["diet"], s["host_species"]) for s in summ}
    for b in sorted(bs):
        meta = allbins.get(b, {})
        s = b.split("__")[0]
        wtr.writerow([b, s, diet[s][0], diet[s][1], meta.get("in_analysis_set", ""),
                      meta.get("quality", ""), meta.get("gtdb_name", ""),
                      len(bs[b]), "; ".join(sorted(bs[b]))])
print("bins with hits", len(bs), "of", len(allbins))

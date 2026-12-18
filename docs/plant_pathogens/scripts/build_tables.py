import csv, collections, os
W = "WORKDIR/birds-bat-plantpath-1119"
REPO = "REPO/birds-bat-amr-metagenomics"

# sample metadata
host = {}
with open(f"{REPO}/metadata/prjna1204523_biosample_metadata.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        run, name, h = row["sra_run_accession"], row["sample_name"], row["host"]
        if "Blank" in name:
            h = name.split("_")[0]          # Blank2 / Blank3
        host[run] = (h, name)

# PHI-base annotation
ann = {}
with open(f"{W}/db/phibase_ann.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        ann[row["protein_id"]] = row

# K-12 homolog set (>=70% id)
k12 = set()
with open(f"{W}/out/plant_vs_k12.tsv") as f:
    for line in f:
        k12.add(line.split("\t")[0])

# hits
cnt = collections.defaultdict(int)          # (sample, route, pid) -> n
with open(f"{W}/out/hits_counts.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        cnt[(row["sample"], row["route"], row["protein_id"])] += int(row["n_hits"])

BLANKS = {"Blank2", "Blank3"}
HOSTCANON = {"Black bird": "blackbird", "Nathusius bat": "Nathusius_bat",
             "Mallard": "mallard", "Wood pigeon": "wood_pigeon"}

# ---- per-sample x species aggregation
per = collections.defaultdict(lambda: {"hits": 0, "hits_reads": 0, "hits_contigs": 0,
                                       "pids": set(), "genes": collections.Counter(),
                                       "phen": collections.Counter(), "routes": set()})
for (s, route, pid), n in cnt.items():
    a = ann.get(pid)
    if a is None:
        continue
    h, name = host.get(s, ("unknown", s))
    rl = "contigs" if route == "genes" else "reads"
    for sp in a["species"].split("__"):
        key = (sp, HOSTCANON.get(h, h), s, name)
        d = per[key]
        d["hits"] += n
        d["hits_" + rl] += n
        d["pids"].add(pid)
        for g in a["gene"].split("__"):
            d["genes"][g] += n
        for p in a["phenotype"].split("__"):
            d["phen"][p] += n
        d["routes"].add(rl)

def routelabel(rs):
    return "both" if len(rs) == 2 else (list(rs)[0] if rs else "none")

rows = []
for (sp, h, s, name), d in sorted(per.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
    diag = sorted(p for p in d["pids"] if p not in k12)
    rows.append({
        "pathogen_species": sp.replace("_", " "),
        "host_group": h, "sample_run": s, "sample_name": name,
        "is_blank": "yes" if h in BLANKS else "no",
        "strong_hits": d["hits"],
        "strong_hits_reads": d["hits_reads"],
        "strong_hits_contigs": d["hits_contigs"],
        "distinct_phibase_proteins": len(d["pids"]),
        "distinct_phibase_genes": len(set(d["genes"])),
        "top_genes": "; ".join(f"{g}({n})" for g, n in d["genes"].most_common(5)),
        "top_phenotypes": "; ".join(f"{p}({n})" for p, n in d["phen"].most_common(3)),
        "route": routelabel(d["routes"]),
        "diagnostic_proteins_provisional": len(diag),
    })

with open(f"{W}/out/plant_pathogens_per_sample.tsv", "w", newline="") as f:
    wtr = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
    wtr.writeheader(); wtr.writerows(rows)

# ---- species summary
sp_h = collections.defaultdict(set); sp_s = collections.defaultdict(set)
sp_pid = collections.defaultdict(set); sp_gene = collections.defaultdict(set)
sp_hits = collections.Counter(); sp_blank = collections.defaultdict(set)
sp_reads = collections.Counter(); sp_contigs = collections.Counter()
sp_csamp = collections.defaultdict(set)
sp_routes = collections.defaultdict(set); sp_phen = collections.defaultdict(collections.Counter)
for (sp, h, s, name), d in per.items():
    sp = sp.replace("_", " ")
    sp_hits[sp] += d["hits"]; sp_pid[sp] |= d["pids"]
    sp_reads[sp] += d["hits_reads"]; sp_contigs[sp] += d["hits_contigs"]
    if d["hits_contigs"] and h not in BLANKS: sp_csamp[sp].add(s)
    sp_gene[sp] |= set(d["genes"]); sp_routes[sp] |= d["routes"]
    for p, n in d["phen"].items(): sp_phen[sp][p] += n
    if h in BLANKS: sp_blank[sp].add(h)
    else: sp_h[sp].add(h); sp_s[sp].add(s)

srows = []
for sp in sorted(sp_hits, key=lambda x: -sp_hits[x]):
    diag = sorted(p for p in sp_pid[sp] if p not in k12)
    diag_genes = set()
    for p in diag:
        for g in ann[p]["gene"].split("__"): diag_genes.add(g)
    srows.append({
        "pathogen_species": sp,
        "hosts": ",".join(sorted(sp_h[sp])) or "blank_only",
        "n_samples": len(sp_s[sp]),
        "strong_hits_total": sp_hits[sp],
        "strong_hits_reads": sp_reads[sp],
        "strong_hits_contigs": sp_contigs[sp],
        "n_samples_with_contig_hit": len(sp_csamp[sp]),
        "distinct_phibase_proteins": len(sp_pid[sp]),
        "distinct_phibase_genes": len(sp_gene[sp]),
        "diagnostic_proteins_provisional": len(diag),
        "diagnostic_genes_provisional": len(diag_genes),
        "blank_linked": "yes" if sp_blank[sp] else "no",
        "blanks": ",".join(sorted(sp_blank[sp])) or "",
        "route": routelabel(sp_routes[sp]),
        "top_phenotypes": "; ".join(f"{p}({n})" for p, n in sp_phen[sp].most_common(3)),
    })

with open(f"{W}/out/plant_pathogens_summary.tsv", "w", newline="") as f:
    wtr = csv.DictWriter(f, fieldnames=list(srows[0].keys()), delimiter="\t")
    wtr.writeheader(); wtr.writerows(srows)

print("species:", len(srows), "per-sample rows:", len(rows))
print("blank-linked species:", sum(1 for r in srows if r["blank_linked"] == "yes"))
print("species in non-blank samples:", sum(1 for r in srows if r["n_samples"] > 0))

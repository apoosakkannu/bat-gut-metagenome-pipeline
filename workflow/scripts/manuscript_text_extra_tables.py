"""Two tables the manuscript text quotes that no rule produced before.

1. `hunted_vs_live_caught.tsv` - the hunted (Finnish) against the live-caught (French) mallards, 6 against 7
   animals: Fisher's exact test on the carriers of an acquired resistance gene and a Mann-Whitney U test on the
   distinct acquired genes per animal, with Cliff's delta. Hunted status is the `hunted` column of S1, which for
   mallards is the same split as country (docs/bin_phylogeny/host_structure/README.md); the test is therefore the
   hunted test and the country test at once, and it is exploratory.

2. `supplementary_note_1.tsv` - every number of Supplementary Note 1, one row per quantity: the sequencing yield
   per host group, the base quality, the share of reads removed by quality filtering, the blank yield and the
   Kraken2 domain of the contigs (non-bacterial share, eukaryotic share per host group, unclassified share).

usage: manuscript_text_extra_tables.py <tables tsv> <out hunted> <out note1>
"""
import csv
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import manuscript_text_numbers_lib as L  # noqa: E402

HOSTS = ["Mallard", "Nathusius bat", "Black bird", "Wood pigeon"]
DOM_GROUP = {"Mallard": "Mallard", "Nathusius bat": "Nathusius' bat", "Black bird": "Blackbird",
             "Wood pigeon": "Wood pigeon"}


def wr(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def mannwhitney(a, b):
    """Two-sided Mann-Whitney U with the tie-corrected normal approximation, and Cliff's delta."""
    n1, n2 = len(a), len(b)
    allv = sorted(a + b)
    ranks = {}
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1] == allv[i]:
            j += 1
        r = (i + j) / 2 + 1
        ranks[allv[i]] = r
        i = j + 1
    r1 = sum(ranks[v] for v in a)
    u1 = r1 - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2
    ties = {}
    for v in allv:
        ties[v] = ties.get(v, 0) + 1
    n = n1 + n2
    tie_term = sum(t ** 3 - t for t in ties.values())
    sd = ((n1 * n2 / 12) * ((n + 1) - tie_term / (n * (n - 1)))) ** 0.5
    if sd == 0:
        return u1, 1.0, 0.0
    z = (abs(u1 - mu) - 0.5) / sd
    p = 2 * (1 - 0.5 * (1 + _erf(z / 2 ** 0.5)))
    gt = sum(1 for x in a for y in b if x > y)
    lt = sum(1 for x in a for y in b if x < y)
    return u1, min(1.0, max(0.0, p)), (gt - lt) / (n1 * n2)


def _erf(x):
    import math
    return math.erf(x)


def hunted_table(s1, s8a):
    carriers = {r["sample_id"] for r in s8a if r.get("contig_v5") == "1"}
    genes = {}
    for r in s8a:
        if r.get("contig_v5") == "1":
            genes.setdefault(r["sample_id"], set()).add(r["gene"])
    mallards = [r for r in s1 if r["host"] == "Mallard" and r["group"] == "sample"]
    grp = {"hunted": [r for r in mallards if r["hunted"] == "yes"],
           "live_caught": [r for r in mallards if r["hunted"] == "no"]}
    a = sum(1 for r in grp["hunted"] if r["sample_id"] in carriers)
    b = len(grp["hunted"]) - a
    c = sum(1 for r in grp["live_caught"] if r["sample_id"] in carriers)
    d = len(grp["live_caught"]) - c
    ha = [len(genes.get(r["sample_id"], ())) for r in grp["hunted"]]
    la = [len(genes.get(r["sample_id"], ())) for r in grp["live_caught"]]
    u, p_mw, delta = mannwhitney(ha, la)
    rows = [dict(
        comparison_id="1_acquired_v5_carriers_hunted", comparison="Mallards carrying at least one acquired "
        "resistance gene (acquired genes v5), hunted against live-caught", unit="animals",
        group1="hunted (Finland)", group2="live-caught (France)", n1=len(grp["hunted"]), n2=len(grp["live_caught"]),
        summary1=f"{a}/{len(grp['hunted'])}", summary2=f"{c}/{len(grp['live_caught'])}",
        value1=round(100 * a / len(grp["hunted"]), 1), value2=round(100 * c / len(grp["live_caught"]), 1),
        test="Fisher's exact test, two-sided", statistic="NA", p_value=round(L.fisher(a, b, c, d), 4),
        effect_measure="odds ratio (hunted vs live-caught)",
        effect=round(L.oddsratio(a + 0.5, b + 0.5, c + 0.5, d + 0.5), 3),
        note="hunted status is the same split as country for these mallards, so this is also the country test; "
             "exploratory, 6 against 7 animals"),
        dict(comparison_id="2_acquired_v5_genes_per_animal_hunted",
             comparison="Distinct acquired resistance genes per mallard (acquired genes v5), hunted against "
                        "live-caught", unit="genes per animal", group1="hunted (Finland)",
             group2="live-caught (France)", n1=len(ha), n2=len(la),
             summary1=f"{statistics.median(ha):.1f} ({min(ha):.1f}-{max(ha):.1f})",
             summary2=f"{statistics.median(la):.1f} ({min(la):.1f}-{max(la):.1f})",
             value1=statistics.median(ha), value2=statistics.median(la),
             test="Mann-Whitney U, two-sided (normal approximation, tie-corrected)", statistic=u,
             p_value=round(p_mw, 4), effect_measure="Cliff's delta (hunted vs live-caught)", effect=round(delta, 3),
             note="exploratory, 6 against 7 animals")]
    return rows, ["comparison_id", "comparison", "unit", "group1", "group2", "n1", "n2", "summary1", "summary2",
                  "value1", "value2", "test", "statistic", "p_value", "effect_measure", "effect", "note"]


def note1_table(s1, s2, dom):
    out = []

    def add(quantity, group, value, unit, source):
        out.append(dict(quantity=quantity, group=group, value=value, unit=unit, source=source))

    anim = [r for r in s1 if r["group"] == "sample"]
    gbp = [L.num(r["raw_bases_gbp"]) for r in anim]
    add("sequencing yield, minimum", "All animals", round(min(gbp), 3), "Gbp", "S1 raw_bases_gbp")
    add("sequencing yield, maximum", "All animals", round(max(gbp), 3), "Gbp", "S1 raw_bases_gbp")
    add("sequencing yield, median", "All animals", round(statistics.median(gbp), 3), "Gbp", "S1 raw_bases_gbp")
    add("sequencing yield, total", "All animals", round(sum(gbp), 3), "Gbp", "S1 raw_bases_gbp")
    blanks = [L.num(r["raw_bases_gbp"]) for r in s1 if r["group"] == "control"]
    add("sequencing yield, median", "Blanks", round(statistics.median(blanks), 3), "Gbp", "S1 raw_bases_gbp")
    q30 = [L.num(r["q30_share_before_qc"]) for r in s2 if r["host"] != "missing"]
    add("Q30 base share before QC, minimum", "All animals", round(100 * min(q30), 2), "%",
        "S2 q30_share_before_qc")
    for h in HOSTS:
        v = [L.num(r["trimming_loss_share"]) for r in s2 if r["host"] == h]
        add("reads removed by quality filtering, median", h, round(100 * statistics.median(v), 2), "%",
            "S2 trimming_loss_share")
    tot = sum(L.num(r["contigs"]) for r in dom
              if r["level"] == "host_group" and r["length_class"] == "all" and r["domain"] == "all"
              and r["name"] != "blank control")
    nonbact = sum(L.num(r["contigs"]) for r in dom
                  if r["level"] == "host_group" and r["length_class"] == "all"
                  and r["domain"] in ("eukaryota", "archaea", "viruses") and r["name"] != "blank control")
    add("contigs labelled eukaryotic, archaeal or viral", "All animals", round(100 * nonbact / tot, 3), "%",
        "S3b contigs (level host_group, length_class all)")
    for h in HOSTS:
        bases = {r["domain"]: L.num(r["bases"]) for r in dom
                 if r["level"] == "host_group" and r["name"] == h and r["length_class"] == "all"}
        add("eukaryotic bases", h, round(100 * bases["eukaryota"] / bases["all"], 2), "%", "S3b bases")
    allb = {r["domain"]: L.num(r["bases"]) for r in dom
            if r["level"] == "all" and r["length_class"] == "all"}
    add("unclassified bases", "All animals", round(100 * allb["unclassified"] / allb["all"], 2), "%", "S3b bases")
    add("bacterial bases", "All animals", round(100 * allb["bacteria"] / allb["all"], 2), "%", "S3b bases")
    return out, ["quantity", "group", "value", "unit", "source"]


if __name__ == "__main__":
    tables, out_hunted, out_note1 = sys.argv[1:4]
    L.load_aliases(tables)
    rows, fields = hunted_table(L.tab("S1"), L.tab("S8A"))
    wr(out_hunted, rows, fields)
    rows, fields = note1_table(L.tab("S1"), L.tab("S2"), L.tab("S3b"))
    wr(out_note1, rows, fields)

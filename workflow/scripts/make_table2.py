#!/usr/bin/env python3
"""Table 2 of the birds-bat manuscript: domain composition of the assemblies, from supplement/S3b_contig_domain.tsv only.

Usage: python3 make_table2.py supplement/S3b_contig_domain.tsv outdir
Writes outdir/table2_domain_composition.tsv (animals) and outdir/table2_blanks.tsv (two extraction blanks).
Shares are of assembled bases. 'All animals' pools the four host groups (blanks excluded).
"""
import sys
from pathlib import Path
import pandas as pd

s3b, outdir = sys.argv[1], Path(sys.argv[2])
outdir.mkdir(parents=True, exist_ok=True)
d = pd.read_csv(s3b, sep="\t")
d["host_group"] = d["name"].where(d["level"] == "host_group")
hg = d[d["level"] == "host_group"].copy()
hg["name"] = hg["name"].replace({"Black bird": "Blackbird"})
HOSTS = ["Mallard", "Nathusius bat", "Blackbird", "Wood pigeon"]
LABEL = {"Mallard": "Mallard", "Nathusius bat": "Nathusius' bat", "Blackbird": "Blackbird", "Wood pigeon": "Wood pigeon", "blank control": "Blank control"}
DOMAINS = ["bacteria", "unclassified", "eukaryota", "archaea", "viruses"]
LONG = ["5000-9999", ">=10000"]

def summarise(sub):
    allrows = sub[(sub.length_class == "all") & (sub.domain != "all")]
    bases = allrows.groupby("domain")["bases"].sum()
    tot = bases.sum()
    out = {f"{k} (% of bases)": 100 * bases.get(k, 0) / tot for k in DOMAINS}
    contigs = allrows.groupby("domain")["contigs"].sum()
    out["contigs (n)"] = int(contigs.sum())
    out["assembled bases (Mb)"] = tot / 1e6
    lg = sub[sub.length_class.isin(LONG) & (sub.domain != "all")]
    lt = lg["bases"].sum()
    out["unclassified, contigs of at least 5 kb (% of their bases)"] = 100 * lg[lg.domain == "unclassified"]["bases"].sum() / lt if lt else float("nan")
    out["bacterial, contigs of at least 5 kb (% of their bases)"] = 100 * lg[lg.domain == "bacteria"]["bases"].sum() / lt if lt else float("nan")
    return out

rows = {LABEL[h]: summarise(hg[hg.name == h]) for h in HOSTS}
rows["All animals"] = summarise(hg[hg.name.isin(HOSTS)])
t = pd.DataFrame(rows).T
t.index.name = "Group"
fmt = t.copy()
for c in t.columns:
    if "%" in c: fmt[c] = t[c].map(lambda v: f"{v:.1f}")
    elif c.startswith("assembled"): fmt[c] = t[c].map(lambda v: f"{v:,.1f}")
    else: fmt[c] = t[c].map(lambda v: f"{v:,.0f}")
fmt.to_csv(outdir / "table2_domain_composition.tsv", sep="\t")

b = hg[hg.name == "blank control"]
pd.DataFrame({"Group": ["Both blanks pooled"], **{k: [f"{v:.1f}" if "%" in k or k.startswith("assembled") else f"{v:,.0f}"] for k, v in summarise(b).items()}}).to_csv(outdir / "table2_blanks.tsv", sep="\t", index=False)
print(fmt.T.to_string())
print()
print(pd.read_csv(outdir / "table2_blanks.tsv", sep="\t").T.to_string())

import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = "results/public_bats_csc/post/ALL/pathogens_extended/two_groups"
def rd(n): return list(csv.DictReader(open(f"{D}/{n}.tsv"), delimiter="\t"))
COL = {"human": "#332288", "animal": "#DDAA33"}
NAME = {"human": "Human taxa", "animal": "Animal taxa"}
taxa = sorted(rd("taxa_by_group"), key=lambda r: -int(r["n_animals"]))[:12]
test = rd("group_by_diet_test"); vir = rd("virulence_by_group")
diets = ["plant", "insect", "meat", "fish", "blood"]
fig = plt.figure(figsize=(12, 7.5))
gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1], hspace=0.6, wspace=0.35)
a = fig.add_subplot(gs[:, 0]); b = fig.add_subplot(gs[0, 1]); c = fig.add_subplot(gs[1, 1])
# A
t = taxa[::-1]
a.barh([r["label"] for r in t], [int(r["n_animals"]) for r in t], color=[COL[r["category"]] for r in t])
for i, r in enumerate(t): a.text(int(r["n_animals"]) + 1, i, f'{r["n_bins"]} bins', va="center", fontsize=8)
a.set_xlabel("Animals with bins of the taxon"); a.set_title("A  Most frequent taxa", loc="left", fontweight="bold")
a.set_xlim(0, max(int(r["n_animals"]) for r in taxa) * 1.25)
from matplotlib.patches import Patch
a.legend(handles=[Patch(color=COL[k], label=NAME[k]) for k in COL], frameon=False, loc="lower right"); a.spines[["top", "right"]].set_visible(False)
# B
w = 0.35
for j, g in enumerate(["human", "animal"]):
    xs, ys, qs = [], [], []
    for i, d in enumerate(diets):
        r = [x for x in test if x["category"] == g and x["diet"] == d]
        if not r: continue
        r = r[0]; y = 100 * int(r["animals_with"]) / int(r["animals_in_diet"])
        xs.append(i + (j - .5) * w); ys.append(y); q = float(r["q_bh"])
        s = "***" if q < .001 else "**" if q < .01 else "*" if q < .05 else ""
        b.text(i + (j - .5) * w, y + 2.5, s, ha="center", fontsize=11, color=COL[g])
    b.bar(xs, ys, width=w, color=COL[g], label=NAME[g])
n = {d: next((x["animals_in_diet"] for x in test if x["diet"] == d), "") for d in diets}
b.set_xticks(range(5)); b.set_xticklabels([f"{d}\n(n={n[d]})" for d in diets], fontsize=8)
b.set_ylabel("% of animals"); b.set_ylim(0, 125); b.set_yticks(range(0, 101, 20))
b.set_title("B  Animals with taxa of each group, by diet", loc="left", fontweight="bold")
b.legend(frameon=False, fontsize=8, ncol=2, loc="upper left"); b.spines[["top", "right"]].set_visible(False)
b.text(1.0, -0.32, "* q<0.05, ** q<0.01, *** q<0.001 (Fisher, Benjamini-Hochberg)", transform=b.transAxes, ha="right", fontsize=7)
# C
db = [("phibase", "PHI-base"), ("vfdb", "VFDB"), ("victors", "Victors"), ("ecoli_vf", "E. coli set"), ("virulencefinder", "VirulenceFinder"), ("any_of_five", "Any of five")]
for j, g in enumerate(["human", "animal"]):
    r = [x for x in vir if x["group"] == g][0]; nb = int(r["n_bins"])
    c.bar([i + (j - .5) * w for i in range(len(db))], [100 * int(r[k]) / nb for k, _ in db], width=w, color=COL[g], label=f'{NAME[g]} ({nb} bins)')
c.set_xticks(range(len(db))); c.set_xticklabels([l for _, l in db], rotation=25, ha="right", fontsize=8)
c.set_ylabel("% of bins with a virulence gene"); c.set_ylim(0, 135); c.set_yticks(range(0, 101, 20))
c.set_title("C  Virulence genes in bins", loc="left", fontweight="bold")
c.legend(frameon=False, fontsize=8, loc="upper left"); c.spines[["top", "right"]].set_visible(False)
for ext in ("png", "pdf"): fig.savefig(f"{D}/figure3_pathogens.{ext}", dpi=200, bbox_inches="tight")
print("written", f"{D}/figure3_pathogens.png")

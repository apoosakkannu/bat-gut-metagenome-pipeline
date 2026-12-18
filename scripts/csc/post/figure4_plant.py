import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
P = "results/public_bats_csc/post/ALL"
D = f"{P}/pathogens_extended/two_groups"
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
s16a = [r for r in rd(f"{P}/plant_diet_10h/paper_10h/Additional_file_16_Table_S16a.tsv") if r["animal_set"] == "all" and r["tier"] == "primary" and r["marker_set"] == "all"]
s16b = [r for r in rd(f"{P}/plant_diet_10h/paper_10h/Additional_file_16_Table_S16b.tsv") if r["animal_set"] == "all" and r["tier"] == "primary" and r["marker_set"] == "all" and r["measure"] == "markers"]
diets = ["plant", "insect", "meat", "fish", "blood"]
COL = ["#4D4D4D", "#A6A6A6"]
fig, (a, b) = plt.subplots(1, 2, figsize=(14, 7.5), gridspec_kw={"width_ratios": [0.75, 1.75]})
w = 0.38
qm = float(next(r["q_bh"] for r in s16b if r["panel"] == "plant_pathogen"))
bd = [r for r in rd(f"{D}/plant_bins_by_diet.tsv") if r["animal_set"] == "all animals with analysed bins"]
qb = float(next(r["q_bh"] for r in rd(f"{D}/plant_bins_diet_test.tsv") if r["animal_set"] == "all animals with analysed bins"))
n = {x["diet"]: x["animals"] for x in s16a if x["panel"] == "plant_pathogen"}
mk = [float(next(x for x in s16a if x["panel"] == "plant_pathogen" and x["diet"] == d)["animals_with_marker_pct"]) for d in diets]
bn = [100 * int(r["animals_with_plant_pathogen_bins"]) / int(r["animals"]) for d in diets for r in bd if r["diet"] == d]
a.bar([i - w / 2 for i in range(5)], mk, width=w, color=COL[0], label=f"Markers on contigs (270 animals; q = {qm:.2g})")
a.bar([i + w / 2 for i in range(5)], bn, width=w, color=COL[1], label=f"Bins of plant-pathogen taxa (261 animals; q = {qb:.2g})")
a.set_xticks(range(5)); a.set_xticklabels([f"{d}\n(n={n[d]})" for d in diets], fontsize=8)
a.set_ylabel("% of animals"); a.set_ylim(0, 25)
a.set_title("A  Plant-pathogen markers and bins by diet", loc="left", fontweight="bold")
a.legend(frameon=False, fontsize=7, loc="upper right"); a.spines[["top", "right"]].set_visible(False)
img = plt.imread(f"{P}/plant_trees_10i/figures/plant_pathogen__amsH.png")
import numpy as np
_m = (img[..., :3] < 0.97).any(axis=2); _y, _x = np.where(_m); img = img[_y.min():_y.max()+1, _x.min():_x.max()+1]
b.imshow(img); b.axis("off"); b.set_title("B  Tree of amsH (amylovoran marker of Erwinia)", loc="left", fontweight="bold")
fig.tight_layout()
for e in ("png", "pdf"): fig.savefig(f"{D}/figure4_plant.{e}", dpi=200, bbox_inches="tight")
print("written", f"{D}/figure4_plant.png")

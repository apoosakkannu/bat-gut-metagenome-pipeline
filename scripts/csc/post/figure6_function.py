import csv, random
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = "results/public_bats_csc/post/ALL/pathogens_extended/two_groups"
rd = lambda n: list(csv.DictReader(open(f"{D}/{n}.tsv"), delimiter="\t"))
rows = rd("substrate_by_animal"); test = rd("substrate_diet_test")
diets = ["plant", "insect", "meat", "fish", "blood"]
COL = {"plant": "#18A878", "insect": "#2878D0", "meat": "#885800", "fish": "#B03060", "blood": "#E86830"}
q = {r["family_id"]: r["q_BH"] for r in test if r["scope"] == "all_animals"}
fams = sorted({r["family_id"] for r in rows})
random.seed(1)
fig, axs = plt.subplots(4, 4, figsize=(13, 11)); axs = axs.ravel()
for ax, f in zip(axs, fams):
    for i, d in enumerate(diets):
        v = sorted(float(r["genes_per_mb"]) for r in rows if r["family_id"] == f and r["diet"] == d)
        if not v: continue
        ax.scatter([i + random.uniform(-.28, .28) for _ in v], v, s=7, color=COL[d], alpha=.6, linewidths=0)
        m = v[len(v)//2] if len(v) % 2 else (v[len(v)//2 - 1] + v[len(v)//2]) / 2
        ax.hlines(m, i - .38, i + .38, color="black", lw=1.8)
    qq = q.get(f, "NA")
    try: qs = f"q = {float(qq):.2g}"
    except ValueError: qs = "q = NA"
    ax.set_title(f"{f.replace('_', ' ')}\n{qs}", fontsize=9)
    ax.set_xticks(range(5)); ax.set_xticklabels(diets, rotation=40, ha="right", fontsize=7)
    ax.tick_params(axis="y", labelsize=7); ax.spines[["top", "right"]].set_visible(False)
for ax in axs[len(fams):]: ax.axis("off")
for d in diets: axs[-1].scatter([], [], color=COL[d], label=d, s=20)
axs[-1].plot([], [], color="black", lw=1.8, label="median"); axs[-1].legend(frameon=False, loc="center", fontsize=9)
fig.supylabel("Marker genes per Mb of contigs")
fig.tight_layout()
for e in ("png", "pdf"): fig.savefig(f"{D}/figure6_function.{e}", dpi=200, bbox_inches="tight")
print("written", len(fams), "panels")

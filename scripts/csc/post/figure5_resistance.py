"""Figure 4: acquired resistance genes (version 3) per animal by diet on contigs and bins, and drug classes by diet."""
import csv, collections, random
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = 'results/public_bats_csc/post/ALL/'
OUT = R + 'pathogens_extended/two_groups/'
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t'))
s15g = rd(R + 'excluded_bins/contigs_only/paper_10g/Additional_file_15_Table_S15g.tsv')
s15k = rd(OUT + 'resistance_v3_by_animal_gene.tsv')
cls = rd(OUT + 'resistance_v3_drug_classes.tsv')
diets = ['plant', 'insect', 'meat', 'fish', 'blood']
col = {'plant': '#18A878', 'insect': '#2878D0', 'meat': '#885800', 'fish': '#B03060', 'blood': '#E86830'}
dm = lambda d: 'plant' if d in ('Fruit', 'Nectar') else d.lower()
by = collections.defaultdict(list)
for r in s15g: by[dm(r['host_group'])].append(r)
fig = plt.figure(figsize=(7.6, 4.8))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.25], hspace=0.45, wspace=0.55)
rng = random.Random(1)
for k, (key, title, lab) in enumerate((('acquired_genes_contig_n', 'Contigs', 'A'), ('acquired_genes_bin_n', 'Bins', 'B'))):
    ax = fig.add_subplot(gs[k, 0])
    for i, d in enumerate(diets):
        v = [int(r[key] or 0) for r in by[d]]
        ax.scatter([i + rng.uniform(-0.3, 0.3) for _ in v], v, s=7, color=col[d], alpha=0.7, edgecolor='none')
        ax.hlines(np.median(v), i - 0.38, i + 0.38, color='black', lw=1.6)
    ax.set_xticks(range(5)); ax.set_xticklabels([f'{d}\n(n={len(by[d])})' for d in diets], fontsize=6.5)
    ax.set_ylabel('acquired genes per animal', fontsize=7); ax.set_title(f'{lab}  {title}', loc='left', fontsize=8, fontweight='bold')
    ax.tick_params(axis='y', labelsize=7)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
top = [r['drug_class'] for r in sorted(cls, key=lambda r: -int(r['animals']))[:10]]
car = collections.defaultdict(set)
for r in s15k:
    for t in set(r['drug_class'].split(';')): car[(dm(r['host_group']), t)].add(r['run_accession'])
M = np.array([[100 * len(car[(d, c)]) / len(by[d]) for d in diets] for c in top])
ax = fig.add_subplot(gs[:, 1])
im = ax.imshow(M, aspect='auto', cmap='viridis', vmin=0, vmax=100)
ax.set_xticks(range(5)); ax.set_xticklabels(diets, fontsize=7); ax.set_yticks(range(len(top))); ax.set_yticklabels([('MLS' if x.startswith('macrolide') else x) for x in top], fontsize=7)
for i in range(M.shape[0]):
    for j in range(M.shape[1]): ax.text(j, i, f'{M[i, j]:.0f}', ha='center', va='center', fontsize=6.5, color='white' if M[i, j] < 55 else 'black')
ax.set_title('C  Animals with a gene of the drug class (%)', loc='left', fontsize=8, fontweight='bold')
fig.savefig(OUT + 'figure5_resistance.png', dpi=300, bbox_inches='tight'); fig.savefig(OUT + 'figure5_resistance.pdf', bbox_inches='tight')
print('written', OUT + 'figure5_resistance.png')

import csv, collections, math, os
R = 'results/public_bats_csc/'
P = R + 'post/ALL/pathogens_extended/'
OUT = P + 'two_groups/'
os.makedirs(OUT, exist_ok=True)
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t'))
cat = {}
for f in ('config/pathogen_categories.tsv', 'config/pathogen_categories_added.tsv'):
    for r in rd(f): cat[r['label']] = r['category']
cat = {k: v.split('_')[-1] for k, v in cat.items()}  # human / animal
taxa = rd(P + 'pathogen_taxa_extended.tsv')
bins = rd(P + 'pathogen_bins_extended.tsv')
samples = {r['sample']: r for r in rd(R + 'tables/ALL/samples.tsv')}
for r in samples.values():
    if r['diet'] in ('fruit', 'nectar'): r['diet'] = 'plant'  # fruit and nectar together
for r in samples.values():
    if r['diet'] in ('fruit', 'nectar'): r['diet'] = 'plant'  # fruit and nectar together
side = [t for t in taxa if t['group'] in ('pathogen', 'animal_human', 'human_opportunist')]
nocat = [t['label'] for t in side if t['label'] not in cat]
print('pathogen-side taxa', len(side), 'without category', nocat)
for t in taxa: t['category'] = cat.get(t['label'], '') if t in side else ''
bb = [b for b in bins if cat.get(b['label']) and b['group'] in ('pathogen', 'animal_human', 'human_opportunist')]
print('bin rows', len(bins), 'in four groups', len(bb), ' run_accession found in samples.tsv:', sum(b['run_accession'] in samples for b in bb), '/', len(bb))
# animals with analysed bins = denominator
bs = rd(R + 'tables/ALL/bins.tsv')
ok = {b['sample'] for b in bs if b['quality'] in ('high', 'medium')}
den = collections.Counter(samples[s]['diet'] for s in ok if s in samples)
print('animals with analysed bins', len(ok), dict(den))
order = ['human', 'animal']
# taxa table
tt = collections.defaultdict(lambda: [set(), set()])
for b in bb:
    tt[b['label']][0].add((b['bin_id'], b['run_accession'])); tt[b['label']][1].add(b['run_accession'])
with open(OUT + 'taxa_by_group.tsv', 'w') as f:
    f.write('label\tcategory\tn_bins\tn_animals\n')
    for l, c in sorted(((l, cat[l]) for l in {t['label'] for t in side}), key=lambda x: (order.index(x[1]), -len(tt[x[0]][0]))):
        f.write(f'{l}\t{c}\t{len(tt[l][0])}\t{len(tt[l][1])}\n')
found = [t['label'] for t in side if tt[t['label']][0]]
print('taxa found as bins', len(found), 'of', len(side))
# group summary
gs = {}
for g in order:
    labs = {t['label'] for t in side if cat.get(t['label']) == g}
    bset = {(b['bin_id'], b['run_accession']) for b in bb if cat[b['label']] == g}
    aset = {b['run_accession'] for b in bb if cat[b['label']] == g}
    gs[g] = (len(labs), len([l for l in labs if tt[l][0]]), len(bset), aset)
with open(OUT + 'group_summary.tsv', 'w') as f:
    f.write('category\tn_taxa\ttaxa_with_bins\tn_bins\tn_animals\tpct_animals\n')
    for g in order:
        n, w, nb, a = gs[g]
        f.write(f'{g}\t{n}\t{w}\t{nb}\t{len(a)}\t{100*len(a)/len(ok):.1f}\n')
        print(g, 'taxa', n, 'with bins', w, 'bins', nb, 'animals', len(a), f'{100*len(a)/len(ok):.1f}%')
# either group: taxa, bins and animals of the human and animal pathogen groups together
_labs = {t['label'] for t in side if cat.get(t['label'])}
_a = set().union(*[gs[g][3] for g in order])
_b = {(b['bin_id'], b['run_accession']) for b in bb}
with open(OUT + 'group_summary.tsv', 'a') as f:
    f.write(f"either\t{len(_labs)}\t{len([l for l in _labs if tt[l][0]])}\t{len(_b)}\t{len(_a)}\t{100*len(_a)/len(ok):.1f}\n")
print('either group taxa', len(_labs), 'bins', len(_b), 'animals', len(_a), f'{100*len(_a)/len(ok):.1f}%')
# diet test: Fisher two-sided, BH
def lc(n): return math.lgamma(n + 1)
def fisher(a, b, c, d):
    n = a + b + c + d; r1, c1 = a + b, a + c
    def lp(x): return lc(r1) + lc(n - r1) + lc(c1) + lc(n - c1) - lc(n) - lc(x) - lc(r1 - x) - lc(c1 - x) - lc(n - r1 - c1 + x)
    p0 = lp(a); lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    return min(1.0, sum(math.exp(lp(x)) for x in range(lo, hi + 1) if lp(x) <= p0 + 1e-9))
rows = []
for g in order:
    a = gs[g][3]
    for d, nd in den.items():
        k = len([s for s in a if s in samples and samples[s]['diet'] == d])
        rest_k = len([s for s in a if s in samples]) - k
        rows.append([g, d, k, nd, rest_k, len(ok) - nd, fisher(k, nd - k, rest_k, len(ok) - nd - rest_k)])
ps = sorted(range(len(rows)), key=lambda i: rows[i][6]); m = len(rows); q = [0] * m; prev = 1.0
for rank in range(m, 0, -1):
    i = ps[rank - 1]; prev = min(prev, rows[i][6] * m / rank); q[i] = prev
with open(OUT + 'group_by_diet_test.tsv', 'w') as f:
    f.write('category\tdiet\tanimals_with\tanimals_in_diet\tanimals_with_other_diets\tanimals_other_diets\tp_fisher\tq_bh\n')
    for r, qq in zip(rows, q): f.write('\t'.join(map(str, r[:6])) + f'\t{r[6]:.4g}\t{qq:.4g}\n')
print('diet tests written:', m)
for r, qq in zip(rows, q):
    if qq < 0.1: print('  q<0.1', r[0], r[1], f'{r[2]}/{r[3]} vs {r[4]}/{r[5]}', f'p={r[6]:.3g} q={qq:.3g}')
print('files in', OUT)

# ---- part 2: taxa status (bins / contigs only / not found), Rickettsia species, virulence counts ----
import glob
left = set(open('config/csc/left_out_runs.tsv').read().split())
labels = {t['label']: t['group'] for t in side}
cc, ca = collections.Counter(), collections.defaultdict(set)
nrep = 0
for f in glob.glob(R + 'samples/*/kraken2/report.txt'):
    sm = f.split('/')[-3]
    if sm in left: continue
    nrep += 1
    for line in open(f):
        c = line.rstrip('\n').split('\t')
        if len(c) < 6: continue
        n = c[5].strip()
        if n in labels and int(c[1]) > 0: cc[n] += int(c[1]); ca[n].add(sm)
rows = []
for l in labels:
    nb = len(tt[l][0]) if l in tt else 0; na = len(tt[l][1]) if l in tt else 0
    st = 'bins' if nb else ('contigs_only' if cc[l] else 'not_found')
    rows.append((l, cat[l], nb, na, cc[l], len(ca[l]), st))
with open(OUT + 'taxa_status.tsv', 'w') as f:
    f.write('label\tgroup\tn_bins\tn_animals_with_bins\tn_contigs\tn_animals_with_contigs\tstatus\n')
    for r in sorted(rows, key=lambda x: (x[1], -x[2], -x[4])): f.write('\t'.join(map(str, r)) + '\n')
print('kraken2 reports used', nrep, 'status', dict(collections.Counter(r[6] for r in rows)))
# Rickettsia species
rk = collections.defaultdict(lambda: [set(), set(), set()])
for b in bins:
    if b['label'] == 'Rickettsia':
        k = b['gtdb_species'] or 'no species name'
        rk[k][0].add(b['bin_id']); rk[k][1].add(b['run_accession']); rk[k][2].add(b['study'])
with open(OUT + 'rickettsia_species.tsv', 'w') as f:
    f.write('gtdb_species\tn_bins\tn_animals\tstudies\n')
    for k, (a, b2, c2) in sorted(rk.items(), key=lambda x: -len(x[1][0])): f.write(f'{k}\t{len(a)}\t{len(b2)}\t{";".join(sorted(c2))}\n')
print('Rickettsia', {k: len(v[0]) for k, v in rk.items()})
# virulence counts per group
S3 = R + 'post/ALL/stage3f_virulence_lens/'
vl = {(r['run_accession'], r['bin']): r for r in rd(S3 + 'virulence_lens_by_bin.tsv')}
vf = {(r['run_accession'], r['bin']): r for r in rd(S3 + 'virulencefinder_lens_by_bin.tsv')}
gb = collections.defaultdict(set)
for b in bb: gb[cat[b['label']]].add((b['run_accession'], b['bin_id'].split('__')[-1]))
pos = lambda r, k: int((r or {}).get(k) or 0) > 0
with open(OUT + 'virulence_by_group.tsv', 'w') as f:
    f.write('group\tn_bins\tphibase\tvfdb\tvictors\tecoli_vf\tvirulencefinder\tany_of_five\n')
    for g in order:
        s2 = gb[g]
        a = [sum(pos(vl.get(x), k) for x in s2) for k in ('phibase_hits', 'vfdb_hits', 'victors_hits', 'ecoli_vf_hits')]
        v2 = sum(pos(vf.get(x), 'genes') for x in s2)
        an = sum(any(pos(vl.get(x), k) for k in ('phibase_hits', 'vfdb_hits', 'victors_hits', 'ecoli_vf_hits')) or pos(vf.get(x), 'genes') for x in s2)
        f.write(f'{g}\t{len(s2)}\t' + '\t'.join(map(str, a)) + f'\t{v2}\t{an}\n')
print(open(OUT + 'virulence_by_group.tsv').read())
# animals with any taxon of the two groups
anyg = set().union(*(gs[g][3] for g in order))
print('animals with any pathogen-side taxon as bin:', len(anyg), 'of', len(ok))

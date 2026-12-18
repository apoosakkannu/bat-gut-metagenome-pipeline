"""Pathogen-list taxa found as bins in at least five animals: share of each diet group and permutation tests between diets, in three animal sets."""
import csv, collections, random
R = 'results/public_bats_csc/'
P = R + 'post/ALL/'
OUT = P + 'pathogens_extended/two_groups/'
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t'))
PG = ('pathogen', 'animal_human', 'human_opportunist')
bins = [r for r in rd(P + 'pathogens_extended/pathogen_bins_extended.tsv') if r['primary_group'] in PG]
sheet = {r['sample']: r for r in rd(R + 'tables/ALL/samples.tsv')}
ok = {r['sample'] for r in rd(R + 'tables/ALL/bins.tsv') if r['quality'] in ('high', 'medium')}
dm = lambda d: 'plant' if d in ('fruit', 'nectar') else d
diet = {s: dm(sheet[s]['diet']) for s in ok}
s16c = {r['sample']: r for r in rd(P + 'plant_diet_10h/paper_10h/Additional_file_16_Table_S16c.tsv')}
yes = lambda v: v.lower() in ('yes', '1', 'true')
sets = {'all animals with analysed bins': sorted(ok),
        'animals with at least 20 Mb of screened contigs': sorted(s for s in ok if s in s16c and yes(s16c[s]['in_set_b_20mb'])),
        'animals of the two multi-diet studies': sorted(s for s in ok if sheet[s]['study'] in ('PRJNA1185808', 'PRJNA954561'))}
car = collections.defaultdict(set)
for r in bins: car[r['label']].add(r['run_accession'])
D = ('plant', 'insect', 'meat', 'fish', 'blood')
def chi(t, c):
    tot = sum(t.values()); ct = sum(c.values()); x = 0.0
    for d in t:
        for obs, exp in ((c[d], t[d] * ct / tot), (t[d] - c[d], t[d] * (tot - ct) / tot)):
            if exp: x += (obs - exp) ** 2 / exp
    return x
rng = random.Random(7); N = 10000
rows = []
for name, an in sets.items():
    anset = set(an); labs = [diet[a] for a in an]; idx = {a: i for i, a in enumerate(an)}
    t = collections.Counter(labs)
    taxa = {l: {a for a in s if a in anset} for l, s in car.items()}
    taxa = {l: s for l, s in taxa.items() if len(s) >= 5}
    obs = {l: chi(t, collections.Counter(diet[a] for a in s)) for l, s in taxa.items()}
    ge = dict.fromkeys(taxa, 0)
    for _ in range(N):
        rng.shuffle(labs)
        for l, s in taxa.items():
            ge[l] += chi(t, collections.Counter(labs[idx[a]] for a in s)) >= obs[l] - 1e-12
    res = sorted(((ge[l] + 1) / (N + 1), l) for l in taxa)
    m = len(res); q = {}; prev = 1.0
    for i in range(m - 1, -1, -1):
        p, l = res[i]; prev = min(prev, p * m / (i + 1)); q[l] = prev
    for p, l in res:
        c = collections.Counter(diet[a] for a in taxa[l])
        rows.append([name, len(an), l, len(taxa[l])] + [f'{100 * c[d] / t[d]:.1f}' if t[d] else '' for d in D] + [f'{p:.4g}', f'{q[l]:.4g}'])
    print(name, len(an), 'animals;', len(taxa), 'taxa;', sum(q[l] < 0.05 for l in taxa), 'with q < 0.05')
with open(OUT + 'taxa_diet_test.tsv', 'w') as f:
    f.write('animal_set\tanimals_in_set\ttaxon\tcarrier_animals\tpct_plant\tpct_insect\tpct_meat\tpct_fish\tpct_blood\tp_permutation_chi_square\tq_bh\n')
    for r in rows: f.write('\t'.join(str(x) for x in r) + '\n')

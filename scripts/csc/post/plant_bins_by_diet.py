"""Bins of plant-pathogen taxa (group plant): animals, shares per diet, permutation tests, studies, species and countries."""
import csv, collections, random
R = 'results/public_bats_csc/'
P = R + 'post/ALL/'
OUT = P + 'pathogens_extended/two_groups/'
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t'))
bins = [r for r in rd(P + 'pathogens_extended/pathogen_bins_extended.tsv') if r['group'] in ('plant',)]
carriers = {r['run_accession'] for r in bins}
sheet = {r['sample']: r for r in rd(R + 'tables/ALL/samples.tsv')}
ok = {r['sample'] for r in rd(R + 'tables/ALL/bins.tsv') if r['quality'] in ('high', 'medium')}
dm = lambda d: 'plant' if d in ('fruit', 'nectar') else d
diet = {s: dm(sheet[s]['diet']) for s in ok}
s16c = {r['sample']: r for r in rd(P + 'plant_diet_10h/paper_10h/Additional_file_16_Table_S16c.tsv')}
print('S16c in_set_b_20mb values:', collections.Counter(r['in_set_b_20mb'] for r in s16c.values()), 'in_two_studies:', collections.Counter(r['in_two_studies'] for r in s16c.values()))
yes = lambda v: v.lower() in ('yes', '1', 'true')
sets = {'all animals with analysed bins': sorted(ok),
        'animals with at least 20 Mb of screened contigs': sorted(s for s in ok if s in s16c and yes(s16c[s]['in_set_b_20mb'])),
        'animals of the two multi-diet studies': sorted(s for s in ok if sheet[s]['study'] in ('PRJNA1185808', 'PRJNA954561'))}
def chi(an, lab):
    t = collections.Counter(); c = collections.Counter()
    for a in an: t[lab[a]] += 1; c[lab[a]] += a in carriers
    tot, ct = len(an), sum(c.values()); x = 0.0
    for d in t:
        for obs, exp in ((c[d], t[d] * ct / tot), (t[d] - c[d], t[d] * (tot - ct) / tot)):
            if exp: x += (obs - exp) ** 2 / exp
    return x
rng = random.Random(7); res = []
with open(OUT + 'plant_bins_by_diet.tsv', 'w') as f:
    f.write('animal_set\tdiet\tanimals\tanimals_with_plant_pathogen_bins\tpct\n')
    for name, an in sets.items():
        t = collections.Counter(diet[a] for a in an); c = collections.Counter(diet[a] for a in an if a in carriers)
        for d in ('plant', 'insect', 'meat', 'fish', 'blood'):
            if t[d]: f.write(f'{name}\t{d}\t{t[d]}\t{c[d]}\t{100 * c[d] / t[d]:.0f}\n')
        obs = chi(an, diet); labs = [diet[a] for a in an]; ge = 0; N = 20000
        for _ in range(N):
            rng.shuffle(labs); ge += chi(an, dict(zip(an, labs))) >= obs - 1e-12
        res.append((name, len(an), (ge + 1) / (N + 1)))
ps = sorted(r[2] for r in res); m = len(ps)
with open(OUT + 'plant_bins_diet_test.tsv', 'w') as f:
    f.write('animal_set\tanimals\tp_permutation_chi_square\tq_bh\n')
    for name, n, p in res:
        q = min(1.0, min(pp * m / (i + 1) for i, pp in enumerate(ps) if pp >= p)); f.write(f'{name}\t{n}\t{p:.4g}\t{q:.4g}\n')
with open(OUT + 'plant_bins_by_taxon.tsv', 'w') as f:
    f.write('label\tbins\tanimals\tstudies\tdiets\n')
    byt = collections.defaultdict(list)
    for r in bins: byt[r['label']].append(r)
    for l, rs in sorted(byt.items(), key=lambda x: -len({r['run_accession'] for r in x[1]})):
        f.write(f'{l}\t{len(rs)}\t{len({r["run_accession"] for r in rs})}\t{len({r["study"] for r in rs})}\t{";".join(sorted({dm(sheet[r["run_accession"]]["diet"]) for r in rs}))}\n')
with open(OUT + 'plant_bins_summary.tsv', 'w') as f:
    f.write('measure\tvalue\n')
    for k, v in (('animals with analysed bins', len(ok)), ('animals with plant-pathogen bins', len(carriers)), ('bins', len(bins)), ('taxa', len({r['label'] for r in bins})), ('studies', len({sheet[a]['study'] for a in carriers})), ('bat species', len({sheet[a]['species'] for a in carriers})), ('countries', len({sheet[a]['country'] for a in carriers}))):
        f.write(f'{k}\t{v}\n')
print(open(OUT + 'plant_bins_summary.tsv').read())
for t in ('plant_bins_by_diet', 'plant_bins_diet_test', 'plant_bins_by_taxon'): print(open(OUT + t + '.tsv').read())

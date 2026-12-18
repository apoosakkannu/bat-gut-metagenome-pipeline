"""Strain sharing among bins of the same pathogen-list taxon: skani ANI clusters (>= 99.9 and >= 99), between-study pairs and a summary."""
import csv, re, collections
R = 'results/public_bats_csc/'
P = R + 'post/ALL/'
OUT = P + 'pathogens_extended/two_groups/'
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t'))
sm = {r['sample']: r for r in rd(R + 'tables/ALL/samples.tsv')}
PG = ('pathogen', 'animal_human', 'human_opportunist')
bins = {x['bin_id']: x for x in rd(P + 'pathogens_extended/pathogen_bins_extended.tsv') if x['primary_group'] in PG}
rx = re.compile(r'/runs/([^/]+)/refined_bins/bin\.(\d+)\.fa')
def bid(p):
    m = rx.search(p)
    return f'{m.group(1)}__bin.{m.group(2)}' if m else None
pairs = []
for r in csv.DictReader(open(P + 'bin_phylogeny/work/skani.tsv'), delimiter='\t'):
    a, b = bid(r['Ref_file']), bid(r['Query_file'])
    if a in bins and b in bins and a != b:
        pairs.append((a, b, float(r['ANI']), min(float(r['Align_fraction_ref']), float(r['Align_fraction_query']))))
lab = {b: x['label'] for b, x in bins.items()}
run = {b: x['run_accession'] for b, x in bins.items()}
study = lambda b: sm[run[b]]['study']
na = lambda c: len({run[x] for x in c})
def comps(th):
    par = {b: b for b in bins}
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    E = []
    for a, b, ani, af in pairs:
        if ani >= th and lab[a] == lab[b] and run[a] != run[b]:
            par[f(a)] = f(b)
            E.append((a, b, ani, af))
    g = collections.defaultdict(list)
    for b in bins: g[f(b)].append(b)
    return [c for c in g.values() if na(c) >= 2], E
anim = collections.defaultdict(set)
for b in bins: anim[lab[b]].add(run[b])
summary = [('taxa with bins in at least two animals', sum(len(a) >= 2 for a in anim.values()))]
cl_rows = []
for th in (99.9, 99.0):
    cs, E = comps(th)
    multi = [c for c in cs if len({study(x) for x in c}) >= 2]
    summary += [(f'clusters of at least two animals, ANI >= {th}', len(cs)),
                (f'taxa with such clusters, ANI >= {th}', len({lab[c[0]] for c in cs})),
                (f'animals in such clusters, ANI >= {th}', len({run[x] for c in cs for x in c})),
                (f'clusters with animals of more than one study, ANI >= {th}', len(multi)),
                (f'taxa with clusters of more than one study, ANI >= {th}', len({lab[c[0]] for c in multi}))]
    for c in cs:
        sc = set(c)
        ce = [(ani, af) for a, b, ani, af in E if a in sc and b in sc and study(a) != study(b)]
        cl_rows.append([th, lab[c[0]], na(c), len(c), len({study(x) for x in c}), ';'.join(sorted({study(x) for x in c})),
                        ';'.join(sorted({sm[run[x]]['country'] for x in c})), ';'.join(sorted({sm[run[x]]['species'] for x in c})),
                        f'{max(x[0] for x in ce):.2f}' if ce else '', f'{max(x[1] for x in ce):.1f}' if ce else ''])
    if th == 99.0:
        cross = [(a, b, ani, af) for a, b, ani, af in E if study(a) != study(b)]
cl_rows.sort(key=lambda r: (-r[0], -r[2], r[1]))
with open(OUT + 'strain_clusters.tsv', 'w') as f:
    f.write('ani_threshold\ttaxon\tanimals\tbins\tstudies\tstudy_ids\tcountries\tbat_species\tbest_between_study_ani\tbest_between_study_aligned_fraction_pct\n')
    for r in cl_rows: f.write('\t'.join(str(x) for x in r) + '\n')
with open(OUT + 'strain_pairs.tsv', 'w') as f:
    f.write('taxon\tbin_a\tbin_b\tanimal_a\tanimal_b\tstudy_a\tstudy_b\tani\taligned_fraction_pct\n')
    for a, b, ani, af in sorted(cross, key=lambda x: (lab[x[0]], -x[2])):
        f.write(f'{lab[a]}\t{a}\t{b}\t{run[a]}\t{run[b]}\t{study(a)}\t{study(b)}\t{ani:.2f}\t{af:.1f}\n')
allx = [x[2] for x in pairs if lab[x[0]] == lab[x[1]] and run[x[0]] != run[x[1]] and study(x[0]) != study(x[1])]
summary += [('between-study pairs, ANI >= 99', len(cross)),
            ('between-study pairs, lowest ANI', f'{min(x[2] for x in cross):.2f}'), ('between-study pairs, highest ANI', f'{max(x[2] for x in cross):.2f}'),
            ('between-study pairs, lowest aligned fraction (%)', f'{min(x[3] for x in cross):.1f}'), ('between-study pairs, highest aligned fraction (%)', f'{max(x[3] for x in cross):.1f}'),
            ('highest ANI of any between-study pair of the same taxon', f'{max(allx):.2f}')]
with open(OUT + 'strain_summary.tsv', 'w') as f:
    f.write('measure\tvalue\n')
    for k, v in summary: f.write(f'{k}\t{v}\n')
print(open(OUT + 'strain_summary.tsv').read())

"""Taxa of the plant-pathogen list (config/plant_pathogen_taxa.tsv, without the plant-associated Erwinia taxa of S12c): found as bins, as contigs, both or neither, with animals."""
import csv, collections
R = 'results/public_bats_csc/'
P = R + 'post/ALL/'
OUT = P + 'pathogens_extended/two_groups/'
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t'))
nm = lambda g, s: (g + ' ' + s).strip()
lst = sorted({nm(x['genus'], x['species']) for x in rd('config/plant_pathogen_taxa.tsv')})
s12c = {r['label']: r for r in rd(P + 'pathogens_extended/plant_taxa_table.tsv')}
lst = [t for t in lst if s12c.get(t, {}).get('group') != 'plant_associated']
bins = [r for r in rd(P + 'pathogens_extended/pathogen_bins_extended.tsv') if r['label'] in lst]
contigs = rd(P + 'plant_taxa_contigs/plant_taxa_contig_hits.tsv')
tb = collections.defaultdict(lambda: [set(), set()])
for r in bins:
    tb[r['label']][0].add(r['bin_id']); tb[r['label']][1].add(r['run_accession'])
tc = collections.defaultdict(lambda: [0, set(), 0, set()])
for x in contigs:
    k = nm(x['best_genus'], x['best_species'])
    if k not in lst: continue
    tc[k][0] += 1; tc[k][1].add(x['run_accession'])
    if not x['bin']:
        tc[k][2] += 1; tc[k][3].add(x['run_accession'])
rows = []
for t in lst:
    nb, ba = len(tb[t][0]) if t in tb else 0, len(tb[t][1]) if t in tb else 0
    c, ca, co, coa = tc[t][0], len(tc[t][1]), tc[t][2], len(tc[t][3])
    st = 'bins and contigs' if nb and c else 'bins only' if nb else 'contigs only' if c else 'not found'
    rows.append([t, nb, ba, c, ca, co, coa, st])
rows.sort(key=lambda r: (-r[3], r[0]))
with open(OUT + 'plant_list_levels.tsv', 'w') as f:
    f.write('taxon\tbins\tbin_animals\tcontigs\tcontig_animals\tcontigs_outside_bins\tanimals_with_contigs_outside_bins\tstatus\n')
    for r in rows: f.write('\t'.join(str(x) for x in r) + '\n')
cnt = collections.Counter(r[7] for r in rows)
anim_b = {a for t in lst if t in tb for a in tb[t][1]}
anim_c = {a for t in lst for a in tc[t][1]} if tc else set()
summ = [('taxa on the plant-pathogen list', len(lst)),
        ('taxa found as bins', cnt['bins and contigs'] + cnt['bins only']),
        ('animals with bins of these taxa', len(anim_b)),
        ('taxa found as contigs', cnt['bins and contigs'] + cnt['contigs only']),
        ('animals with contigs of these taxa', len(anim_c)),
        ('taxa found as bins and as contigs', cnt['bins and contigs']),
        ('taxa found as contigs only', cnt['contigs only']),
        ('taxa found as bins only', cnt['bins only']),
        ('taxa not found', cnt['not found']),
        ('contigs of these taxa', sum(r[3] for r in rows)),
        ('contigs outside bins', sum(r[5] for r in rows))]
with open(OUT + 'plant_list_summary.tsv', 'w') as f:
    f.write('measure\tvalue\n')
    for k, v in summ: f.write(f'{k}\t{v}\n')
print(open(OUT + 'plant_list_summary.tsv').read())

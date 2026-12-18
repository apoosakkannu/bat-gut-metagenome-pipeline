"""Version 3 acquired resistance genes: per animal and gene, summary counts, drug classes, per diet, diet tests.

Anbu's script (CSC, sent 14 Dec), committed in patch 14c with the per-megabase columns: run from the repository top as
before, `python3 scripts/csc/post/resistance_v3_tables.py [SET]` (SET defaults to ALL).

Per megabase (patch 14c, one denominator for the paper): genes per Mb of screened contigs = acquired_genes_contig_n /
set_b_mb, set B contigs >= 500 bp (Kraken2 bacteria + unclassified) from S16c (patch 10h, the plant screens' value; the
same set as kept_mb_B of the function table and the set of the 20 Mb repeat, in_set_b_20mb). For comparison only,
genes per Mb of assembly = genes / (total_bp / 1e6) of samples/<sample>/summary.tsv. S15n and S15o keep their columns
and rows; the new columns are added at the end, the new rows below (animal_set / measure name them), and
resistance_v3_per_mb_by_animal.tsv lists the per-animal values.
"""
import csv, collections, math, statistics as st, os, sys
SET = sys.argv[1] if len(sys.argv) > 1 else 'ALL'
R = 'results/public_bats_csc/'
A = R + f'post/{SET}/excluded_bins/contigs_only/'
OUT = R + f'post/{SET}/pathogens_extended/two_groups/'
os.makedirs(OUT, exist_ok=True)
rd = lambda f: list(csv.DictReader(open(f), delimiter='\t'))
calls = [r for r in rd(A + 'acquired_tables/acquired_v3_animal_genes.tsv') if r['acquired_v3'] == '1']
s15g = rd(A + 'paper_10g/Additional_file_15_Table_S15g.tsv')
sheet = {r['sample']: r for r in rd(R + f'tables/{SET}/samples.tsv')}
sp = {r['sample'] + '__' + r['bin']: r['gtdb_classification'].split(';')[-1].replace('s__', '') for r in rd(R + f'tables/{SET}/bins.tsv')}
diet = lambda d: 'plant' if d.lower() in ('fruit', 'nectar') else d.lower()
# Per Mb (patch 14c): set B Mb and the 20 Mb set from S16c, total_bp from the sample job's summary.tsv.
s16c = {r['sample']: r for r in rd(R + f'post/{SET}/plant_diet_10h/paper_10h/Additional_file_16_Table_S16c.tsv')}
def animal_key(r):
    for k in (r.get('sample_id', ''), r['run_accession']):
        if k in s16c: return k
    raise SystemExit(f"resistance_v3_tables: {r['run_accession']} / {r.get('sample_id')} has no row in S16c")
def total_mb(s):
    for k in (s, s16c[s].get('run_accession', '')):
        f = R + f'samples/{k}/summary.tsv'
        if k and os.path.exists(f): return int(float(rd(f)[0]['total_bp'])) / 1e6
    raise SystemExit(f'resistance_v3_tables: no samples/<sample>/summary.tsv for {s}')
def quant(v, p):
    v = sorted(v); k = (len(v) - 1) * p; f = int(k); c = min(f + 1, len(v) - 1)
    return v[f] + (v[c] - v[f]) * (k - f)
# S15k: one row per animal and gene
with open(OUT + 'resistance_v3_by_animal_gene.tsv', 'w') as f:
    f.write('host_group\trun_accession\tgene_unit\tdrug_class\tn_contigs\tcontigs\tn_bins\tbins\tbin_species\n')
    for r in calls:
        cs = [c for c in r['contigs'].split(';') if c]; bs = [b for b in r['bins_509'].split(';') if b]
        f.write('\t'.join([r['host_group'], r['run_accession'], r['gene_unit'], r['class'], str(len(cs)), ';'.join(cs), str(len(bs)), ';'.join(bs), ';'.join(sorted({sp.get(b, '') for b in bs} - {''}))]) + '\n')
contigs = {(r['run_accession'], c) for r in calls for c in r['contigs'].split(';') if c}
bins = {b for r in calls for b in r['bins_509'].split(';') if b}
units = {r['gene_unit']: r['class'] for r in calls}
summ = [('animals analysed', len(s15g)), ('animals with an acquired gene (version 3)', len({r['run_accession'] for r in calls})),
        ('different acquired genes', len(units)), ('contigs with an acquired gene', len(contigs)),
        ('bins with an acquired gene', len(bins)), ('species of these bins (GTDB)', len({sp[b] for b in bins if sp.get(b)})),
        ('animals with an acquired gene in a bin', sum(int(r['acquired_genes_bin_n'] or 0) > 0 for r in s15g))]
with open(OUT + 'resistance_v3_summary.tsv', 'w') as f:
    f.write('measure\tvalue\n'); [f.write(f'{k}\t{v}\n') for k, v in summ]
# S15m: drug classes
cl, ca = collections.Counter(), collections.defaultdict(set)
for r in calls:
    for t in set(r['class'].split(';')): ca[t].add(r['run_accession'])
for u, c in units.items():
    for t in set(c.split(';')): cl[t] += 1
with open(OUT + 'resistance_v3_drug_classes.tsv', 'w') as f:
    f.write('drug_class\tgene_units\tpct_of_gene_units\tanimals\n')
    for t, n in cl.most_common(): f.write(f'{t}\t{n}\t{100 * n / len(units):.1f}\t{len(ca[t])}\n')
# S15n: per diet
for r in s15g:
    k = animal_key(r); r['_set_b_mb'] = float(s16c[k]['set_b_mb']); r['_total_mb'] = total_mb(k)
    r['_in_20mb'] = s16c[k]['in_set_b_20mb'].lower() in ('yes', '1', 'true'); r['_genes'] = int(r['acquired_genes_contig_n'] or 0)
    r['_per_mb'] = r['_genes'] / r['_set_b_mb']; r['_per_assembly_mb'] = r['_genes'] / r['_total_mb']
with open(OUT + 'resistance_v3_per_mb_by_animal.tsv', 'w') as f:
    f.write('host_group\trun_accession\tsample_id\tdiet\tgenes_on_contigs\tset_b_mb\tgenes_per_mb\tin_set_b_20mb\tassembly_mb\tgenes_per_assembly_mb\n')
    for r in s15g:
        f.write(f"{r['host_group']}\t{r['run_accession']}\t{r.get('sample_id', '')}\t{diet(r['host_group'])}\t{r['_genes']}\t{r['_set_b_mb']:.3f}\t"
                f"{r['_per_mb']:.6g}\t{'yes' if r['_in_20mb'] else 'no'}\t{r['_total_mb']:.3f}\t{r['_per_assembly_mb']:.6g}\n")
SETS = (('all animals', lambda r: True), ('animals with at least 20 Mb of screened contigs', lambda r: r['_in_20mb']))
with open(OUT + 'resistance_v3_by_diet.tsv', 'w') as f:
    f.write('diet\tanimals\tanimals_with_acquired_gene\tmedian_genes_on_contigs\tmin\tmax'
            '\tmedian_genes_per_mb\tq1_genes_per_mb\tq3_genes_per_mb\tmin_genes_per_mb\tmax_genes_per_mb'
            '\tmedian_genes_per_assembly_mb\tanimal_set\n')
    for set_name, keep in SETS:
        by = collections.defaultdict(list)
        for r in s15g:
            if keep(r): by[diet(r['host_group'])].append(r)
        for d in ('plant', 'insect', 'meat', 'fish', 'blood'):
            if not by[d]: continue
            c = [r['_genes'] for r in by[d]]; m = [r['_per_mb'] for r in by[d]]
            f.write(f'{d}\t{len(c)}\t{sum(r["carrier_v3"] == "1" for r in by[d])}\t{st.median(c)}\t{min(c)}\t{max(c)}'
                    f'\t{quant(m, .5):.4g}\t{quant(m, .25):.4g}\t{quant(m, .75):.4g}\t{min(m):.4g}\t{max(m):.4g}'
                    f'\t{quant([r["_per_assembly_mb"] for r in by[d]], .5):.4g}\t{set_name}\n')
# S15o: Kruskal-Wallis
def sf(x, k):
    a_, x2 = k / 2, x / 2; t = 1.0 / a_; s = t
    for n in range(1, 400):
        t *= x2 / (a_ + n); s += t
        if t < 1e-15: break
    return max(0.0, 1 - math.exp(-x2 + a_ * math.log(x2) - math.lgamma(a_)) * s)
def kw(groups):
    vals = sorted((v, i) for i, gv in enumerate(groups) for v in gv); n = len(vals); ranks = [0.0] * n; i = 0; ties = 0
    while i < n:
        j = i
        while j + 1 < n and vals[j + 1][0] == vals[i][0]: j += 1
        for k in range(i, j + 1): ranks[k] = (i + j) / 2 + 1
        ties += (j - i + 1) ** 3 - (j - i + 1); i = j + 1
    sums = collections.defaultdict(float)
    for (v, gi), r in zip(vals, ranks): sums[gi] += r
    h = 12 / (n * (n + 1)) * sum(sums[i] ** 2 / len(groups[i]) for i in range(len(groups))) - 3 * (n + 1)
    h /= 1 - ties / (n ** 3 - n)
    return h, sf(h, len(groups) - 1)
def bh(ps):
    n = len(ps); o = sorted(range(n), key=lambda i: ps[i]); q = [None] * n; m = 1.0
    for rank in range(n, 0, -1):
        i = o[rank - 1]; m = min(m, ps[i] * n / rank); q[i] = m
    return q
# Rows: the original four comparisons on raw genes first (unchanged), then genes per Mb of screened contigs for the same
# four, then both measures for the animals with at least 20 Mb. q_bh: Benjamini-Hochberg over the two measures of a
# comparison (raw and per Mb), on the asymptotic p.
COMPARISONS = (('all animals', lambda r: True), ('PRJNA1185808', lambda r: sheet[r['sample_id']]['study'] == 'PRJNA1185808'),
               ('PRJNA954561', lambda r: sheet[r['sample_id']]['study'] == 'PRJNA954561'),
               ('both multi-diet studies', lambda r: sheet[r['sample_id']]['study'] in ('PRJNA1185808', 'PRJNA954561')),
               ('animals with at least 20 Mb of screened contigs', lambda r: r['_in_20mb']))
MEASURES = (('genes_on_contigs', '_genes'), ('genes_per_mb', '_per_mb'))
res = {}
for label, keep in COMPARISONS:
    for mname, col in MEASURES:
        g = collections.defaultdict(list)
        for r in s15g:
            if keep(r): g[diet(r['host_group'])].append(r[col])
        ds = sorted(g); h, p = kw([g[d] for d in ds])
        res[(label, mname)] = (sum(len(v) for v in g.values()), ", ".join(d + "=" + str(len(g[d])) for d in ds), h, p, len(ds) - 1)
for label, _ in COMPARISONS:
    qs = bh([res[(label, m)][3] for m, _ in MEASURES])
    for (m, _), q in zip(MEASURES, qs): res[(label, m)] += (q,)
order = [(l, 'genes_on_contigs') for l, _ in COMPARISONS[:4]] + [(l, 'genes_per_mb') for l, _ in COMPARISONS[:4]] \
    + [(COMPARISONS[4][0], m) for m, _ in MEASURES]
with open(OUT + 'resistance_v3_diet_test.tsv', 'w') as f:
    f.write('comparison\tanimals\tdiets\tH\tp_kruskal_wallis\tmeasure\tdf\tq_bh\n')
    for label, m in order:
        n, ds, h, p, df, q = res[(label, m)]
        f.write(f'{label}\t{n}\t{ds}\t{h:.2f}\t{p:.4g}\t{m}\t{df}\t{q:.4g}\n')
for t in ('summary', 'drug_classes', 'by_diet', 'diet_test'): print(open(OUT + f'resistance_v3_{t}.tsv').read())

"""Select fruit/nectar test samples and same-study diet controls from the bat diet inventory.

Metadata only. Inputs are the ENA/BioSample snapshots in this folder (fetched 2026-11-20).
Run from the repository root:  python3 -I docs/bat_diet_selection/select.py
Writes docs/bat_diet_selection.tsv and docs/bat_diet_selection/{study_counts,candidates,summary}.tsv.
Revision 2 (2026-11-20): controls are insect-eating bats only, at most 6 per study; .sra sizes from NCBI SRA
(sra_run_files.tsv, Traces sra-db-be run_new) because all downloads use prefetch + fasterq-dump.
"""
import collections
import csv
import statistics

D = 'docs/bat_diet_selection/'
MIN_PAIRS = 15_000_000
MAX_TEST_PER_STUDY = 12
MAX_CTRL_PER_STUDY = 6
CTRL_DIET = 'insectivory'
# Species never used as controls: blood, fish or vertebrate prey, and no plant matter in the published diet.
EXCLUDED = {
    'Desmodus rotundus': 'blood-feeding (obligate sanguivore; Greenhall et al. 1983, Mammalian Species 202)',
    'Myotis ricketti': 'eats fish (= M. pilosus; Ma et al. 2003, J. Zool. 261:245; PRJNA954561 BioProject: '
                       '"bats that feed on both insects and fish")',
    'Ia io': 'eats birds as well as insects (Thabah et al. 2007, J. Mammal. 88:728); no plant matter reported',
    'Megaderma lyra': 'eats frogs, fish, rodents, birds and other bats as well as insects (Audet et al. 1991, '
                      'Biotropica 23:63); no plant matter reported',
    'Macroderma gigas': 'eats vertebrates (Hudson & Wilson 1986, Mammalian Species 260); no plant matter reported',
}
# fasterq-dump scratch: its own size check tests the same estimate against the temp folder, so peak while
# dumping = .sra + FASTQ output + temp of the same size (upper bound; --temp on the same disk)
FQD_TEMP_FACTOR = 1.0

FRUIT = {'Rousettus aegyptiacus': 'frugivory', 'Rousettus leschenaultii': 'frugivory', 'Cynopterus sphinx': 'frugivory',
         'Eonycteris spelaea': 'nectarivory'}
# Neotropical phyllostomids in the shallow studies (diet as in docs/bat_diet_inventory.md)
NECTAR = {'Glossophaga soricina', 'Anoura cultrata', 'Choeroniscus minor'}
OTHER = {'Desmodus rotundus': 'sanguivory', 'Macroderma gigas': 'carnivory', 'Ia io': 'carnivory',
         'Megaderma lyra': 'carnivory',
         'Myotis ricketti': 'piscivory'}
FAMILY = {'Rhinolophus': 'Rhinolophidae', 'Hipposideros': 'Hipposideridae', 'Miniopterus': 'Miniopteridae',
          'Megaderma': 'Megadermatidae', 'Lyroderma': 'Megadermatidae', 'Macroderma': 'Megadermatidae',
          'Rousettus': 'Pteropodidae', 'Cynopterus': 'Pteropodidae', 'Eonycteris': 'Pteropodidae',
          'Desmodus': 'Phyllostomidae'}  # everything else here is Vespertilionidae

STUDY = {
    'PRJNA1185808': dict(wild='wild', sample_type='feces',
                         note='host from ENA sample_title (host field = "Bat"); isolation_source is the roost (Cave/forest), '
                              'BioProject: "fecal samples from six bat species in China"; Huang et al. 2025'),
    'PRJNA415003': dict(wild='wild', sample_type='feces',
                        note='Rousettus aegyptiacus arm captive (Copenhagen Zoo); aliases *_EB / EB_* are extraction blanks; '
                             'DESRrectSwb* are rectal swabs'),
    'PRJNA954561': dict(wild='wild (not stated in record)', sample_type='feces',
                        note='host from BioSample (12 ENA runs carry no host); geo_loc_name "not applicable", '
                             'lat_lon 23.19 N 114.81 E for every sample = Guangdong, China'),
}


def rows(fn):
    return list(csv.DictReader(open(fn), delimiter='\t'))


CANON = {'Megaderma lyr': 'Megaderma lyra', 'Lyroderma lyra': 'Megaderma lyra',
         'Myotis pilosus': 'Myotis ricketti', 'Rousettus leschenaulti': 'Rousettus leschenaultii',
         'Cnephaeus serotinus': 'Eptesicus serotinus', 'Murina feae': 'Murina aurata/feae'}


def genus(h):
    return h.split()[0]


def family(h):
    return FAMILY.get(genus(h), 'Vespertilionidae')


def diet(h):
    return FRUIT.get(h) or OTHER.get(h) or 'insectivory'


def load_deep():
    """Sample-grain records for the three paired studies with >= 15 M pair samples."""
    bs = {r['sample_accession']: r for r in rows(D + 'biosample_PRJNA954561.tsv')}
    out = []
    for st in STUDY:
        g = collections.OrderedDict()
        for r in rows(D + f'ena_{st}.tsv'):
            g.setdefault(r['sample_accession'], []).append(r)
        for s, rs in g.items():
            r = rs[0]
            alias = r['sample_alias']
            if st == 'PRJNA1185808':
                host = r['sample_title']
            elif st == 'PRJNA954561':
                host = bs[s]['host']
            else:
                host = r['host_scientific_name']
            if st == 'PRJNA954561':
                country = 'China (Guangdong, from lat_lon)'
            else:
                country = r['country'] or 'not given'
            host = CANON.get(host, host)
            blank = alias.endswith('_EB') or alias.startswith('EB_')
            stype = 'rectal swab' if 'rectswb' in alias.lower() else STUDY[st]['sample_type']
            wild = STUDY[st]['wild']
            if st == 'PRJNA415003' and host == 'Rousettus aegyptiacus':
                wild = 'captive (Copenhagen Zoo)'
            assert all(x['library_layout'] == 'PAIRED' for x in rs)
            # SRR runs: ENA read_count = spots = read pairs
            pairs = sum(int(x['read_count']) for x in rs)
            gz = sum(sum(int(b) for b in x['fastq_bytes'].split(';') if b) for x in rs)
            bases = sum(int(x['base_count']) for x in rs)
            out.append(dict(study=st, sample=s, runs=','.join(x['run_accession'] for x in rs), alias=alias,
                            host=host, host_record=(bs[s]['host'] if st == 'PRJNA954561' else r['host_scientific_name'] or r['sample_title']),
                            diet='extraction blank' if blank else diet(host), blank=blank, wild=wild,
                            country=country, sample_type=stype,
                            instrument=','.join(sorted({x['instrument_model'] for x in rs})),
                            pairs=pairs, gz=gz, bases=bases))
    return out


def pick(pool, n, ref, keys):
    """Greedy spread: most new (keys...) levels first, then fewest already-chosen with the same levels, then depth closest to ref."""
    chosen, seen = [], {k: set() for k in keys}
    pool = list(pool)
    while pool and len(chosen) < n:
        def score(x):
            new = tuple(-(x[k] not in seen[k]) for k in keys)
            balance = tuple(sum(c[k] == x[k] for c in chosen) for k in keys)
            return (new, balance, abs(x['pairs'] - ref), x['sample'])
        best = min(pool, key=score)
        pool.remove(best)
        chosen.append(best)
        for k in keys:
            seen[k].add(best[k])
    return chosen


def shallow_counts():
    """Fruit/nectar samples in the single-end / shallow studies (sample grain)."""
    out = collections.defaultdict(lambda: collections.Counter())
    meta = {}
    for r in rows(D + 'ena_shallow_fruit_studies.tsv'):
        if r['library_strategy'] not in ('WGS', 'WGA', 'OTHER'):
            continue
        h = r['host_scientific_name'].strip()
        parts = [p.strip() for p in h.split(';') if p.strip()]
        fr = [p for p in parts if p in INV_FRUIT]
        if not fr or len(fr) != len(parts):
            continue  # not a fruit/nectar host, or a mixed label including a non-fruit host
        st = r['study_accession']
        pairs = int(r['read_count'] or 0) // (2 if r['run_accession'].startswith('ERR') else 1) \
            if r['library_layout'] == 'PAIRED' else 0
        key = (st, r['sample_accession'])
        if key in meta:
            meta[key]['pairs'] += pairs
            continue
        meta[key] = dict(study=st, host=h, layout=r['library_layout'], instrument=r['instrument_model'],
                         country=(r['country'] or 'not given').split(':')[0], pairs=pairs)
    return list(meta.values())


INV_FRUIT = {'Artibeus lituratus', 'Artibeus planirostris', 'Artibeus jamaicensis', 'Artibeus intermedius',
             'Artibeus glaucus', 'Artibeus phaeotis', 'Dermanura phaeotis', 'Dermanura watsoni',
             'Artibeus glaucus watsoni', 'Carollia perspicillata', 'Carollia castanea', 'Carollia sowelli',
             'Carollia brevicauda', 'Carollia sp.', 'Glossophaga soricina', 'Sturnira lilium', 'Sturnira erythromos',
             'Platyrrhinus lineatus', 'Vampyressa thyone', 'Anoura cultrata', 'Choeroniscus minor', 'Artibeus sp.'}
SHALLOW = {'PRJEB14818': ('wild', 'feces', 'single-end HiSeq, Qiita 2338'),
           'PRJNA1011525': ('wild', 'feces', 'paired NextSeq, max 10.9 M pairs'),
           'PRJNA1205703': ('wild (urban)', 'gut', 'single-read MinION'),
           'PRJEB14489': ('wild', 'feces', 'single-end HiSeq, Qiita 1734')}


def main():
    deep = load_deep()
    with open(D + 'candidates.tsv', 'w') as o:
        cols = ['study', 'sample', 'runs', 'alias', 'host', 'host_record', 'diet', 'wild', 'country', 'sample_type',
                'instrument', 'pairs', 'gz', 'bases']
        o.write('\t'.join(cols) + '\n')
        for x in deep:
            o.write('\t'.join(str(x[c]) for c in cols) + '\n')

    # Part 1: per-study fruit/nectar counts
    lines = []
    for x in shallow_counts():
        d = 'nectarivory' if genus(x['host']) in {'Glossophaga', 'Anoura', 'Choeroniscus'} else 'frugivory'
        w, t, n = SHALLOW[x['study']]
        lines.append((x['study'], x['host'], d, w, x['country'], t, x['pairs'] >= MIN_PAIRS, n))
    for x in deep:
        if x['diet'] in ('frugivory', 'nectarivory'):
            lines.append((x['study'], x['host'], x['diet'], x['wild'], x['country'].split(':')[0].split(' (')[0],
                          x['sample_type'], x['pairs'] >= MIN_PAIRS, ''))
    agg = collections.defaultdict(lambda: [0, 0])
    for st, h, d, w, c, t, ok, n in lines:
        agg[(st, h, d, w, c, t)][0 if ok else 1] += 1
    with open(D + 'study_counts.tsv', 'w') as o:
        o.write('study\thost_species\tdiet\twild_captive\tcountry\tsample_type\tn_ge_15M_pairs\tn_below_15M_pairs\n')
        for k in sorted(agg):
            o.write('\t'.join(k) + f'\t{agg[k][0]}\t{agg[k][1]}\n')

    # Part 2: test group
    test_pool = [x for x in deep if x['diet'] in ('frugivory', 'nectarivory') and x['pairs'] >= MIN_PAIRS]
    ref = statistics.median(x['pairs'] for x in test_pool)
    test = []
    for st in STUDY:
        p = [x for x in test_pool if x['study'] == st]
        test += p if len(p) <= MAX_TEST_PER_STUDY else pick(p, MAX_TEST_PER_STUDY, ref, ['host', 'country'])
    test_studies = {x['study'] for x in test}

    # Part 3: controls = insect-eating bats from the test studies, feces only, no blanks, <= 6 per study
    ctrl, ctrl_note = [], {}
    for st in STUDY:
        if st not in test_studies:
            continue
        elig = [x for x in deep if x['study'] == st and x['diet'] == CTRL_DIET and x['host'] not in EXCLUDED
                and x['pairs'] >= MIN_PAIRS]
        pool = [x for x in elig if x['sample_type'] == 'feces']
        for x in pool:
            x['family'], x['genus'] = family(x['host']), genus(x['host'])
        got = pick(pool, MAX_CTRL_PER_STUDY, ref, ['family', 'genus', 'host', 'country'])
        ctrl += got
        ctrl_note[(st, CTRL_DIET)] = (len(elig), len(pool), len(got))
    assert not any(x['host'] in EXCLUDED for x in ctrl)

    # Part 4: table; download sizes from NCBI SRA (prefetch fetches the SRA Normalized file)
    sra = {r['run']: r for r in rows(D + 'sra_run_files.tsv')}
    fqd = {r['run']: r for r in rows(D + 'fasterq_size_check.tsv')}
    for x in test + ctrl:
        rr = [sra[a] for a in x['runs'].split(',')]
        assert sum(int(r['total_spots']) for r in rr) == x['pairs'], x['runs']
        x['sra'] = sum(int(r['sra_normalized_bytes']) for r in rr)
        x['sra_lite'] = sum(int(r['sra_lite_bytes']) for r in rr)
        # uncompressed FASTQ: fasterq-dump 3.1.1 '--size-check only' estimate (reads SRA metadata, no reads)
        x['fastq'] = sum(int(fqd[a]['fasterq_est_output_bytes']) for a in x['runs'].split(','))
    rates = {}
    for r in rows(D + 'megahit_rates_stage3c.tsv'):
        rates[r['run']] = r
    r8 = [float(r['wall_h_per_M_pairs']) for r in rates.values() if r['threads'] == '8' and int(r['hostfree_pairs']) >= 10e6]
    h_med, h_lo, h_hi = statistics.median(r8), min(r8), max(r8)
    big = sorted(rates.values(), key=lambda r: -int(r['hostfree_pairs']))[:2]
    gb_per_m = max(float(r['peak_rss_gb']) / (int(r['hostfree_pairs']) / 1e6) for r in big)

    cols = ['group', 'run_accession', 'project', 'biosample', 'sample_alias', 'host_species', 'diet', 'wild_captive',
            'country', 'sample_type', 'instrument', 'read_pairs', 'compressed_gb', 'gbp', 'megahit_8t_h_est',
            'megahit_peak_gb_est', 'over_100M_pairs', 'sra_gb', 'sra_lite_gb', 'fastq_uncompressed_gb_est',
            'fasterq_dump_peak_gb_est', 'selection_rule']
    out = []
    for grp, xs in (('test', test), ('control', ctrl)):
        for x in xs:
            if grp == 'test':
                rule = 'all fruit/nectar samples >= 15 M pairs (study has <= 12)'
            else:
                e, f, g = ctrl_note[(x['study'], x['diet'])]
                rule = 'all eligible insect-eaters' if g == e else \
                    f'{g} of {e} eligible insect-eaters: greedy family>genus>species>country spread, ties by depth closest to test median'
            out.append([grp, x['runs'], x['study'], x['sample'], x['alias'], x['host'], x['diet'], x['wild'], x['country'],
                        x['sample_type'], x['instrument'], x['pairs'], f"{x['gz']/1e9:.2f}", f"{x['bases']/1e9:.2f}",
                        f"{x['pairs']/1e6*h_med:.1f}", f"{x['pairs']/1e6*gb_per_m:.1f}",
                        'yes' if x['pairs'] > 100e6 else 'no', f"{x['sra']/1e9:.2f}", f"{x['sra_lite']/1e9:.2f}",
                        f"{x['fastq']/1e9:.1f}", f"{(x['sra'] + x['fastq'] * (1 + FQD_TEMP_FACTOR))/1e9:.1f}", rule])
    with open('docs/bat_diet_selection.tsv', 'w') as o:
        o.write('\t'.join(cols) + '\n')
        for r in out:
            o.write('\t'.join(map(str, r)) + '\n')

    # summary
    allx = test + ctrl
    tot_gz = sum(x['gz'] for x in allx) / 1e9
    mx = max(allx, key=lambda x: x['sra'])
    S = [('test_median_pairs', int(ref)),
         ('n_test', len(test)), ('n_control', len(ctrl)), ('n_total', len(allx)),
         ('total_compressed_gb', f'{tot_gz:.1f}'),
         ('total_sra_gb', f"{sum(x['sra'] for x in allx)/1e9:.1f}"),
         ('total_sra_gb_test', f"{sum(x['sra'] for x in test)/1e9:.1f}"),
         ('total_sra_gb_control', f"{sum(x['sra'] for x in ctrl)/1e9:.1f}"),
         ('largest_sample_sra_fastq_temp_gb', f"{mx['sra']/1e9:.1f} + {mx['fastq']/1e9:.1f} + "
                                              f"{mx['fastq']*FQD_TEMP_FACTOR/1e9:.1f} = "
                                              f"{(mx['sra'] + mx['fastq']*(1+FQD_TEMP_FACTOR))/1e9:.1f}"), ('total_gbp', f"{sum(x['bases'] for x in allx)/1e9:.1f}"),
         ('total_pairs_M', f"{sum(x['pairs'] for x in allx)/1e6:.1f}"),
         ('largest_sample', f"{mx['runs']} sra {mx['sra']/1e9:.2f} GB, gz {mx['gz']/1e9:.2f} GB, {mx['pairs']/1e6:.1f} M pairs"),
         ('megahit_8t_wall_h_per_M_pairs_median', f'{h_med:.4f}'),
         ('megahit_8t_wall_h_per_M_pairs_range', f'{h_lo:.4f}-{h_hi:.4f}'),
         ('megahit_8t_n_runs', len(r8)),
         ('megahit_total_h_median', f"{sum(x['pairs'] for x in allx)/1e6*h_med:.0f}"),
         ('megahit_total_h_range', f"{sum(x['pairs'] for x in allx)/1e6*h_lo:.0f}-{sum(x['pairs'] for x in allx)/1e6*h_hi:.0f}"),
         ('megahit_peak_gb_per_M_pairs', f'{gb_per_m:.3f}'),
         ('over_100M_selected', ','.join(x['runs'] for x in allx if x['pairs'] > 100e6) or 'none'),
         ('over_100M_in_studies_not_selected',
          ','.join(f"{x['runs']} ({x['pairs']/1e6:.0f} M pairs, ~{x['pairs']/1e6*gb_per_m:.0f} GB)" for x in deep
                   if x['pairs'] > 100e6 and x not in allx) or 'none')]
    for (st, d), v in ctrl_note.items():
        S.append((f'controls_{st}_{d}', 'eligible %d, feces %d, chosen %d' % v))
    S.append(('studies_without_control', ','.join(st for (st, d), v in ctrl_note.items() if v[2] == 0) or 'none'))
    S.append(('excluded_species', '; '.join(f'{k}: {v}' for k, v in EXCLUDED.items())))
    with open(D + 'summary.tsv', 'w') as o:
        for k, v in S:
            o.write(f'{k}\t{v}\n')
    for k, v in S:
        print(k, v, sep='\t')


if __name__ == '__main__':
    main()

"""D-009 equivalence against the pairwise TSV normalizer on synthetic autosomes."""

import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from exp_heatmap import component_background as bg
from exp_heatmap.component_store import build_arm, build_counts, freeze_grid
from exp_heatmap.normalize import ASC, DESC, ZSCORE, normalize
from exp_heatmap.plot import create_plot_input
from exp_heatmap.vnext_io import InputError
from exp_heatmap.vnext_stats import compute_pair, count_population


def assert_bits(observed, expected):
    a, b = np.asarray(observed, dtype='f8'), np.asarray(expected, dtype='f8')
    np.testing.assert_array_equal(np.isnan(a), np.isnan(b))
    ok = ~np.isnan(b)
    np.testing.assert_array_equal(a[ok].view('u8'), b[ok].view('u8'))


@pytest.fixture(scope='module')
def autosomes(tmp_path_factory):
    root = tmp_path_factory.mktemp('synthetic-autosomes')
    refs, data = [], {}
    for number in range(1, 23):
        chrom = str(number) if number % 2 == 0 else f'chr{number}'
        rng = np.random.default_rng(number % 7)  # genuine ties across different chromosomes
        h = {p: rng.integers(0, 2, (32, 8), dtype='i1') for p in ('A', 'B')}
        pos = np.arange(1, 33, dtype='i4') * 10
        pos[7] = pos[6]
        ref, alt = np.full(32, b'A', dtype='S1'), np.full(32, b'C', dtype='S1')
        alt[7] = b'G'
        h['A'][4], h['B'][4] = 0, 0
        h['A'][9], h['B'][9] = -1, 1
        h['A'][13], h['B'][13] = 0, 1
        sample = SimpleNamespace(group=SimpleNamespace(attrs={'assembly': 'GRCh37'}), positions=pos, refs=ref, alts=alt, chromosome=chrom,
                                 panel=pd.DataFrame({'sample': [f's{i}' for i in range(8)], 'pop': ['A'] * 4 + ['B'] * 4}),
                                 counts={p: count_population(x) for p, x in h.items()},
                                 manifest_checksum='e' * 64, genotype_checksum=hashlib.sha256(h['A'].tobytes() + h['B'].tobytes()).hexdigest(),
                                 haplotypes=lambda p, idx, h=h: h[p][idx])
        keep = np.arange(len(pos)) % 10 != 3
        grid, store = root / chrom / 'grid', root / chrom / 'store'
        pin = freeze_grid(sample, 'GRCh37', keep, grid, selection={'rule': 'synthetic-fixed'})
        counts = root / chrom / 'counts'
        meta = build_counts(sample, 'GRCh37', counts)
        build_arm(sample, 'GRCh37', grid, pin, store, counts_path=counts, arm='synthetic-fixed', workers=1, include_edges=True)
        refs.append(bg.StoreRef(chrom, store, pin, counts, meta['count_grid_checksum']))
        data[str(number)] = sample, np.flatnonzero(keep)
    return refs, data


@pytest.mark.parametrize('stat,fst_grid', [('hudson_fst', 'all'), ('hudson_fst', 'arm'), ('xpehh', 'all'), ('xpnsl', 'all')])
def test_22_autosomes_match_independent_tsv_normalizer(autosomes, tmp_path, stat, fst_grid):
    refs, data = autosomes
    background = bg.fit_background(reversed(refs), stat, 'A', 'B', fst_grid=fst_grid)
    assert tuple(background.metadata['chromosomes']) == bg.AUTOSOMES
    if stat == 'hudson_fst':
        assert background.metadata['rank_index']['representation'] == 'distinct_float64_and_offsets'
    expected_n = 0
    raw = tmp_path / 'raw'
    for ref in refs:
        d, arm = data[ref.chromosome]
        i = np.arange(len(d.positions)) if stat == 'hudson_fst' and fst_grid == 'all' else arm
        opts = {} if stat == 'hudson_fst' else dict(haplotypes_a=d.haplotypes('A', i), haplotypes_b=d.haplotypes('B', i))
        direct = compute_pair(stat, d.positions[i], d.counts['A'].subset(i), d.counts['B'].subset(i),
                              include_edges=True, use_threads=False, **opts)
        frame = pd.DataFrame({'CHROM': d.chromosome, 'variant_pos': d.positions[i], 'REF': d.refs[i].astype(str),
                              'ALT': d.alts[i].astype(str), 'population_a': 'A', 'population_b': 'B',
                              stat: direct.values, 'status_code': direct.status_code})
        path = raw / ref.chromosome / 'pair.tsv'
        path.parent.mkdir(parents=True)
        frame.to_csv(path, sep='\t', index=False)
        path.with_suffix('.json').write_text(json.dumps({'chromosome': d.chromosome, 'population_a': 'A',
            'population_b': 'B', 'statistic': stat, 'assembly': 'GRCh37', 'scientific_config_hash': 'fixture',
            'grid_checksum': ref.count_grid_checksum if stat == 'hudson_fst' and fst_grid == 'all' else ref.grid_checksum}))
        expected_n += np.count_nonzero((direct.status_code == 0) & np.isfinite(direct.values))
    assert background.metadata['ranking_denominator'] == expected_n
    out = normalize(raw, tmp_path / 'normalized')
    for ref in refs:
        expected = pd.read_csv(out / f'chr{ref.chromosome}' / 'pair.tsv', sep='\t', dtype={'CHROM': str}, float_precision='round_trip')
        actual = background.region(ref.chromosome)
        for field in [stat, ASC, DESC, ZSCORE]:
            assert_bits(actual[field], expected[field])
        pd.testing.assert_frame_equal(actual[expected.columns.difference([stat, ASC, DESC, ZSCORE])],
                                      expected[expected.columns.difference([stat, ASC, DESC, ZSCORE])], check_dtype=False)
    region = background.region('chr2', 70, 70)
    assert region.ALT.tolist() == ['C', 'G']
    original = background.region('2').query('variant_pos == 70').reset_index(drop=True)
    pd.testing.assert_frame_equal(region, original)
    assert background.region('2', 1000, 2000).empty


def test_catalog_coverage_configuration_and_regional_pins(autosomes, monkeypatch):
    refs, _ = autosomes
    with pytest.raises(InputError, match='missing'):
        bg.fit_background(refs[:-1], 'xpehh', 'A', 'B')
    with pytest.raises(InputError, match='Duplicate'):
        bg.fit_background([*refs, bg.StoreRef('chr2', refs[1].path, refs[1].grid_checksum)], 'xpehh', 'A', 'B')
    original_open = bg.StoreRef.open
    touched = []
    def open_store(ref):
        touched.append(ref.chromosome)
        store = original_open(ref)
        if ref.chromosome == '2':
            store.meta['integration'] = dict(store.meta['integration'], min_ehh=0.1)
            store.meta['frozen_grid'] = dict(store.meta['frozen_grid'], selection={'rule': 'other'})
        return store
    monkeypatch.setattr(bg.StoreRef, 'open', open_store)
    with pytest.raises(InputError, match='Incompatible'):
        bg.fit_background(refs[:2], 'xpehh', 'A', 'B', chromosomes=['chr1', 'chr2'])
    with pytest.raises(InputError, match='selection'):
        bg.fit_background(refs[:2], 'hudson_fst', 'A', 'B', chromosomes=['chr1', 'chr2'], fst_grid='arm')
    model = bg.fit_background(refs[:2], 'hudson_fst', 'A', 'B', chromosomes=['chr1', '2'])
    touched.clear()
    model.region('2', 30, 30)
    assert touched == ['2']
    monkeypatch.setattr(bg.StoreRef, 'open', original_open)
    with pytest.raises(InputError, match='changed'):
        model.region('2', 10, 10)
    with pytest.raises(InputError, match='outside'):
        model.region('3')
    with pytest.raises(InputError, match='exceeds'):
        model.region('1', 70, 10)
    with pytest.raises(InputError, match='chromosome disagrees'):
        bg.StoreRef('2', refs[0].path, refs[0].grid_checksum, refs[0].counts_path).open()


@pytest.mark.parametrize('raw,status', [([2., 2., np.nan], [0, 0, 7]), ([np.inf, np.nan, 3.], [0, 7, 1])])
def test_constant_and_empty_fits(raw, status, monkeypatch):
    ref = bg.StoreRef('1', Path('.'), '1' * 64)
    result = SimpleNamespace(values=np.array(raw), status_code=np.array(status, dtype='u1'))
    meta = {'assembly': 'test', 'chromosome': '1', 'software': {}, 'manifest_checksum': 'a' * 64,
            'genotype_checksum': 'b' * 64, 'count_grid_checksum': 'c' * 64}
    monkeypatch.setattr(bg.StoreRef, 'open', lambda self: SimpleNamespace(
        meta=meta, pair=lambda *a, **k: result, sample_count=lambda pop: 15))
    background = bg.fit_background([ref], 'hudson_fst', 'A', 'B', chromosomes=['1'])
    lower, upper, z = background.score(raw, status)
    ok = (result.status_code == 0) & np.isfinite(raw)
    assert background.metadata['ranking_denominator'] == ok.sum() and np.isnan(z).all()
    for tail in (lower, upper):
        assert np.isnan(tail[~ok]).all()
        if ok.any():
            assert_bits(tail[ok], [-np.log10(1 / ok.sum())] * ok.sum())


@pytest.mark.parametrize('stat', ['xpehh', 'xpnsl', 'hudson_fst'])
def test_exported_regions_plot_with_their_pooled_scores(autosomes, tmp_path, stat):
    refs, _ = autosomes
    catalog, out = tmp_path / 'catalog.json', tmp_path / 'regions'
    catalog.write_text(json.dumps({'chromosomes': [
        {'chromosome': r.chromosome, 'path': str(r.path), 'counts_path': str(r.counts_path),
         'grid_checksum': r.grid_checksum, 'count_grid_checksum': r.count_grid_checksum}
        for r in refs[:2]
    ]}))
    bg.main([str(catalog), str(out), '--statistic', stat, '--population-a', 'A', '--population-b', 'B',
             '--chromosomes', '1', '2', '--region', '1', '10', '120', '--region', '1', '170', '230'])
    fitted = bg.fit_background(refs[:2], stat, 'A', 'B', chromosomes=['1', '2'])
    for i, (start, end) in enumerate([(10, 120), (170, 230)], 1):
        frame = create_plot_input(out, start, end, chrom='chr1')
        expected = fitted.region('1', start, end)
        assert frame.columns.tolist() == expected.variant_pos.tolist()
        assert_bits(frame.loc['A_B'], expected[DESC])
        assert_bits(frame.loc['B_A'], expected[DESC if stat == 'hudson_fst' else ASC])
        meta = json.loads((out / f'region-{i:04d}.json').read_text())
        assert meta['ranking_background']['grid_checksums'] == fitted.metadata['grid_checksums']
        assert meta['ranking_denominator'] == fitted.metadata['ranking_denominator'] > len(expected)
        assert meta['population_sizes'] == {'A': 4, 'B': 4}
        assert meta['populations_n_10_to_14'] == []


@pytest.mark.parametrize('sizes,flagged', [((10, 14), ['A', 'B']), ((15, 10), ['B']), ((15, 16), [])])
def test_pair_reports_flag_population_sizes_from_shared_counts(tmp_path, sizes, flagged):
    # B can be absent from the haplotype pilot and still contribute to FST.
    h = {p: np.tile([0, 1], (8, n)).astype('i1') for p, n in zip(('A', 'B'), sizes)}
    h['B'][0, 2:] = -1  # missing copies at one site do not change the sample size
    panel = pd.DataFrame({'sample': [f's{i}' for i in range(sum(sizes))], 'pop': np.repeat(['A', 'B'], sizes)})
    data = SimpleNamespace(group=SimpleNamespace(attrs={'assembly': 'GRCh37'}), chromosome='2', panel=panel,
                           positions=np.arange(1, 9, dtype='i4'), refs=np.full(8, b'A'), alts=np.full(8, b'C'),
                           counts={p: count_population(x) for p, x in h.items()}, haplotypes=lambda p, idx: h[p][idx],
                           manifest_checksum='e' * 64, genotype_checksum='a' * 64)
    counts, grid, arm = (tmp_path / name for name in ('counts', 'grid', 'arm'))
    meta = build_counts(data, 'GRCh37', counts)
    pin = freeze_grid(data, 'GRCh37', np.ones(8, dtype=bool), grid, selection={'rule': 'fixed'})
    build_arm(data, 'GRCh37', grid, pin, arm, counts_path=counts, arm='primary', populations=['A'], workers=1)
    catalog = tmp_path / 'catalog.json'
    row = {'chromosome': '2', 'counts_path': 'counts', 'count_grid_checksum': meta['count_grid_checksum']}
    for kind in ('counts', 'arm'):
        if kind == 'arm':
            row.update(path='arm', grid_checksum=pin)
        catalog.write_text(json.dumps({'chromosomes': [row]}))
        out = tmp_path / f'report-{kind}'
        bg.main([str(catalog), str(out), '--statistic', 'hudson_fst', '--population-a', 'A', '--population-b', 'B',
                 '--chromosomes', '2'])
        for name in ('background.json', 'chr2.json'):
            report = json.loads((out / name).read_text())
            assert report['population_sizes'] == dict(zip(('A', 'B'), sizes))
            assert report['populations_n_10_to_14'] == flagged


def test_cli_with_relative_catalog_and_failure_records(autosomes, tmp_path, monkeypatch):
    refs, _ = autosomes
    catalog = tmp_path / 'catalog.json'
    catalog.write_text('broken')
    with pytest.raises(InputError, match='Invalid input'):
        bg.read_catalog(catalog)
    catalog.write_text(json.dumps({'chromosomes': [{'chromosome': 'chr1', 'path': 'place', 'grid_checksum': 'bad'}]}))
    with pytest.raises(InputError, match='SHA-256'):
        bg.read_catalog(catalog)
    link = tmp_path / 'first-chromosome'
    link.symlink_to(refs[0].path, target_is_directory=True)
    catalog.write_text(json.dumps({'chromosomes': [{'chromosome': '1', 'path': link.name, 'grid_checksum': refs[0].grid_checksum,
                                                  'count_grid_checksum': refs[0].count_grid_checksum, 'counts_path': str(refs[0].counts_path)}]}))
    out = tmp_path / 'regions'
    args = [str(catalog), str(out), '--statistic', 'hudson_fst', '--population-a', 'A', '--population-b', 'B',
            '--chromosomes', 'chr1', '--region', '1', '70', '70']
    bg.main(args)
    report = json.loads((out / 'background.json').read_text())
    assert report['outputs'] == [{'file': 'region-0001.tsv', 'chromosome': '1', 'start': 70, 'end': 70, 'rows': 2}]
    result = pd.read_csv(out / 'region-0001.tsv', sep='\t')
    assert set((ASC, DESC, ZSCORE)) <= set(result.columns)
    assert report['ranking_denominator'] > len(result)
    def fail(*args, **kwargs):
        raise RuntimeError('unexpected component error')
    monkeypatch.setattr(bg, 'fit_background', fail)
    args[1] = str(tmp_path / 'failed')
    with pytest.raises(RuntimeError, match='unexpected'):
        bg.main(args)
    assert not (tmp_path / 'failed').exists()
    failure = json.loads((tmp_path / 'failed.failure.json').read_text())
    assert failure['stage'] == 'component-normalize' and failure['pair'] == ['A', 'B']


@pytest.mark.parametrize('on_arm', [False, True])
def test_counts_only_catalog_matches_fst_before_haplotype_build(autosomes, tmp_path, on_arm):
    refs, data = autosomes
    rows = []
    for r in refs[:2]:
        sample, indexes = data[r.chromosome]
        counts = tmp_path / r.chromosome / 'counts'
        build_counts(sample, 'GRCh37', counts)
        row = {'chromosome': sample.chromosome, 'counts_path': counts.relative_to(tmp_path).as_posix(),
               'count_grid_checksum': r.count_grid_checksum}
        if on_arm:
            keep = np.zeros(len(sample.positions), dtype=bool)
            keep[indexes] = True
            grid = counts.parent / 'grid'
            pin = freeze_grid(sample, 'GRCh37', keep, grid, selection={'rule': 'synthetic-fixed'})
            row.update(frozen_grid=grid.relative_to(tmp_path).as_posix(), grid_checksum=pin, arm='synthetic-fixed')
        rows.append(row)
    catalog = tmp_path / 'count-catalog.json'
    catalog.write_text(json.dumps({'chromosomes': rows}))
    sources = bg.read_catalog(catalog)
    assert all(isinstance(s, bg.CountRef) for s in sources)
    opts = dict(chromosomes=['1', 'chr2'], fst_grid='arm' if on_arm else 'all')
    direct = bg.fit_background(sources, 'hudson_fst', 'A', 'B', **opts)
    through_arm = bg.fit_background(refs[:2], 'hudson_fst', 'A', 'B', **opts)
    assert direct.metadata['eligible_per_chromosome'] == through_arm.metadata['eligible_per_chromosome']
    assert direct.metadata['grid_checksums'] == through_arm.metadata['grid_checksums']
    for chrom in ('chr1', '2'):
        left, right = direct.region(chrom, 30, 200), through_arm.region(chrom, 30, 200)
        pd.testing.assert_frame_equal(left, right)
        for field in ('hudson_fst', ASC, DESC, ZSCORE):
            assert_bits(left[field], right[field])
    assert not list(tmp_path.rglob('*haplotypes.npz'))
    with pytest.raises(InputError, match='Hudson FST only'):
        bg.fit_background(sources, 'xpehh', 'A', 'B', **opts)
    if not on_arm:
        with pytest.raises(InputError, match='requires a frozen grid'):
            bg.fit_background(sources, 'hudson_fst', 'A', 'B', chromosomes=['1', '2'], fst_grid='arm')


def test_declared_dataset_release_must_agree_across_chromosomes(autosomes, monkeypatch):
    refs, _ = autosomes
    original_open = bg.StoreRef.open
    def open_store(ref):
        store = original_open(ref)
        store.meta.update(dataset='fixture', dataset_release='r' + ref.chromosome)
        return store
    monkeypatch.setattr(bg.StoreRef, 'open', open_store)
    with pytest.raises(InputError, match='dataset_release'):
        bg.fit_background(refs[:2], 'hudson_fst', 'A', 'B', chromosomes=['1', '2'])


def test_report_rejects_mixed_sample_sizes(autosomes, monkeypatch):
    refs, _ = autosomes
    original_open = bg.StoreRef.open

    def open_store(ref):
        store = original_open(ref)
        if ref.chromosome == '2':
            store.sample_count = lambda population: 14
        return store

    monkeypatch.setattr(bg.StoreRef, 'open', open_store)
    with pytest.raises(InputError, match='population sizes on chromosome 2'):
        bg.fit_background(refs[:2], 'hudson_fst', 'A', 'B', chromosomes=['1', '2'])

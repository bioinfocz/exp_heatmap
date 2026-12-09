import json
from importlib import import_module

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from exp_heatmap.normalize import ASC, DESC, RANK, ZSCORE, normalize


normalizer = import_module('exp_heatmap.normalize')


def observations(chrom, raw, codes=None, a='NA', b='C_D', stat='xpehh'):
    n = len(raw)
    return pd.DataFrame({'CHROM': [str(chrom)] * n, 'variant_pos': np.arange(1, n + 1),
                         'REF': ['A'] * n, 'ALT': ['C'] * n, 'population_a': [a] * n,
                         'population_b': [b] * n, stat: raw, 'status_code': [0] * n if codes is None else codes})


def write_raw(directory, frame, name='pair', a='NA', b='C_D', stat='xpehh', **fields):
    directory.mkdir(exist_ok=True, parents=True)
    path = directory / (name + '.tsv')
    frame.to_csv(path, sep='\t', index=False, na_rep='NaN')
    meta = dict(population_a=a, population_b=b, statistic=stat, assembly='GRCh37', dataset='1000G',
                scientific_config_hash='config', grid_rule='union_mac', output_stage='raw', row_count=len(frame))
    chroms = frame['CHROM'].unique()
    if len(chroms) == 1:
        meta.update(chromosome=chroms[0], grid_checksum=f'grid-{chroms[0]}')
    else:
        meta['grid_checksums'] = {c: f'grid-{c}' for c in chroms}
    meta.update(fields)
    path.with_suffix('.json').write_text(json.dumps(meta))
    return path


def normalized_files(path):
    return sorted(f for f in path.rglob('*.tsv') if f.name != 'inventory.tsv')


def read_result(path, stat='xpehh'):
    return pd.read_csv(path, sep='\t', keep_default_na=False, dtype={'CHROM': str},
                       na_values={c: ['NaN'] for c in [ASC, DESC, ZSCORE, stat]}, float_precision='round_trip')


def test_gate_2c_hand_calculated_split_and_combined(tmp_path, monkeypatch):
    monkeypatch.setattr(normalizer, 'CHUNK_ROWS', 2)
    chr1 = observations(1, [-2., 0., 2., np.nan, np.inf])
    chr2 = observations(2, [0., 5., -np.inf, 99.], [0, 0, 0, 1])
    p1 = write_raw(tmp_path / 'raw' / '1', chr1)
    p2 = write_raw(tmp_path / 'raw' / '2', chr2)
    (p1.parent / 'inventory.tsv').write_text('file\n' + p1.name + '\n')
    staging = p1.parent / '.unfinished-run'
    staging.mkdir()
    (staging / 'incomplete.tsv').write_text('partial unpublished output')
    combined = write_raw(tmp_path / 'combined', pd.concat([chr1, chr2], ignore_index=True))
    by_file = normalize([p2.parent, p1.parent], tmp_path / 'split')
    together = normalize(combined, tmp_path / 'together')
    # CLI supplied in either order; the reference distribution is independent of shard order.
    in_order = normalize([p1, p2], tmp_path / 'in-order')
    files = normalized_files(by_file)
    assert [f.relative_to(by_file).as_posix() for f in files] == ['chr1/pair.tsv', 'chr2/pair.tsv']
    for f in files:
        assert f.read_bytes() == (together / f.relative_to(by_file)).read_bytes()
        assert f.read_bytes() == (in_order / f.relative_to(by_file)).read_bytes()
        meta = json.loads(f.with_suffix('.json').read_text())
        assert meta['ranking_denominator'] == 5
        assert meta['ranking_background']['eligible_per_chromosome'] == {'1': 3, '2': 2}
        assert meta['ranking_background']['grid_checksums'] == {'1': 'grid-1', '2': 'grid-2'}
        assert meta['output_stage'] == 'normalized'
        assert meta['normalization_run']['software_versions']['python']
        assert sum(meta['status_counts'].values()) == meta['row_count']
        assert meta['normalization_methods'] == [RANK, ZSCORE]
        assert meta['grid_checksum'] == 'grid-' + meta['chromosome']
    frame = pd.concat([read_result(f) for f in files], ignore_index=True)
    assert_array_equal(frame['xpehh'], [-2, 0, 2, np.nan, np.inf, 0, 5, -np.inf, 99])
    assert_array_equal(frame['population_a'], ['NA'] * 9)
    assert_array_equal(frame['status_code'], [0, 0, 0, 0, 0, 0, 0, 0, 1])
    eligible = [0, 1, 2, 5, 6]
    noneligible = [3, 4, 7, 8]
    assert frame.loc[noneligible, [ASC, DESC, ZSCORE]].isna().all().all()
    assert_allclose(frame.loc[eligible, ASC], -np.log10(np.array([1., 2., 4., 2., 5.]) / 5), atol=1e-14)
    assert_allclose(frame.loc[eligible, DESC], -np.log10(np.array([5., 3., 2., 3., 1.]) / 5), atol=1e-14)
    assert_allclose(frame.loc[eligible, ZSCORE], np.array([-3., -1., 1., -1., 4.]) / np.sqrt(28 / 5))
    untied = frame.loc[[0, 2, 6]]
    assert_allclose(10. ** -untied[ASC] + 10. ** -untied[DESC], 6 / 5)
    assert abs(frame.loc[0, ASC] - np.log10(5)) < 1e-14
    index = pd.read_csv(by_file / 'inventory.tsv', sep='\t')
    assert set(index['file']) == {'chr1/pair.tsv', 'chr2/pair.tsv'}
    assert set(index['ranking_denominator']) == {5}


@pytest.mark.parametrize('raw,status,n', [([0.1] * 11, [0] * 11, 11),
                                          ([44.], [0], 1), ([np.nan, np.inf, -np.inf, 4.], [0, 0, 0, 7], 0)])
def test_constant_and_empty_reference(tmp_path, raw, status, n):
    path = write_raw(tmp_path / 'raw', observations('1', raw, status))
    out = normalize(path.parent, tmp_path / 'out')
    frame = read_result(out / path.name)
    assert frame[ZSCORE].isna().all()
    if n:
        assert_allclose(frame[ASC], np.log10(n))
        assert_allclose(frame[DESC], np.log10(n))
    else:
        assert frame[[ASC, DESC]].isna().all().all()
    assert json.loads((out / 'pair.json').read_text())['ranking_denominator'] == n


def test_empty_grid_records_declared_chromosome(tmp_path):
    path = write_raw(tmp_path / 'raw', observations('2', []), chromosome='2', grid_checksum='empty', grid_checksums=None)
    out = normalize(path.parent, tmp_path / 'out')
    assert read_result(out / path.name).empty
    assert json.loads((out / 'pair.json').read_text())['ranking_background']['eligible_per_chromosome'] == {'2': 0}


def test_excludes_other_pairs_and_statistics_and_selects_transform(tmp_path):
    paths = [write_raw(tmp_path / 'a', observations(1, [1., 3.])),
             write_raw(tmp_path / 'b', observations(1, [100., 200.], a='C_D', b='NA'), a='C_D', b='NA'),
             write_raw(tmp_path / 'c', observations(1, [1., 3., 7.], stat='hudson_fst'), stat='hudson_fst')]
    out = normalize(paths, tmp_path / 'out', methods=ZSCORE)
    files = normalized_files(out)
    assert len(files) == 3
    for f in files:
        meta = json.loads(f.with_suffix('.json').read_text())
        frame = read_result(f, meta['statistic'])
        assert ZSCORE in frame and ASC not in frame and DESC not in frame
        raw = frame[meta['statistic']].to_numpy()
        assert_allclose(frame[ZSCORE], (raw - raw.mean()) / raw.std(ddof=0))
        assert meta['normalization_denominator'] == len(frame) and meta['ranking_denominator'] is None


@pytest.mark.parametrize('changes,match', [({'assembly': 'GRCh38'}, 'assembly'),
                                          ({'scientific_config_hash': 'other'}, 'scientific_config_hash'),
                                          ({'grid_rule': 'uniform_maf'}, 'grid_rule'),
                                          ({'dataset': 'HGDP'}, 'dataset')])
def test_rejects_mismatched_scientific_settings(tmp_path, changes, match):
    first = write_raw(tmp_path / 'one', observations(1, [2.]))
    second = write_raw(tmp_path / 'two', observations(2, [1.]), **changes)
    with pytest.raises(ValueError, match=match):
        normalize([first, second], tmp_path / 'out')
    assert not (tmp_path / 'out').exists()


def test_duplicate_chromosome_or_incomplete_background(tmp_path):
    first = write_raw(tmp_path / 'one', observations(1, [2.]))
    dup = write_raw(tmp_path / 'second', observations(1, [1.]))
    with pytest.raises(ValueError, match='Duplicate chromosome'):
        normalize([first, dup], tmp_path / 'out')
    with pytest.raises(ValueError, match='Duplicate normalization input'):
        normalize([first, first.parent], tmp_path / 'out')
    other = write_raw(tmp_path / 'other', observations(2, [2.], a='EUR'), a='EUR')
    with pytest.raises(ValueError, match='Missing chromosome'):
        normalize([first, other], tmp_path / 'out')


def test_identities_with_same_position_and_chunk_boundaries(tmp_path, monkeypatch):
    monkeypatch.setattr(normalizer, 'CHUNK_ROWS', 2)
    frame = observations(1, [2., 3., 4., 1.])
    frame['variant_pos'] = [1, 2, 2, 3]
    frame.loc[2, 'ALT'] = 'G'
    path = write_raw(tmp_path / 'raw', frame)
    out = normalize(path, tmp_path / 'ok', methods=RANK)
    assert ZSCORE not in read_result(out / path.name)
    frame.loc[2, 'ALT'] = 'C'
    write_raw(tmp_path / 'raw', frame)
    with pytest.raises(ValueError, match='Duplicate marker'):
        normalize(path, tmp_path / 'bad')
    assert not (tmp_path / 'bad').exists()


def test_rerank_wrong_file_or_malformed_status_rejected(tmp_path):
    path = write_raw(tmp_path / 'raw', observations(1, [1.]))
    out = normalize(path.parent, tmp_path / 'out')
    with pytest.raises(ValueError, match='expects raw'):
        normalize(out, tmp_path / 'twice')
    wrong = write_raw(tmp_path / 'wrong', observations(1, [1.], [8]))
    with pytest.raises(ValueError, match='Unknown status_code'):
        normalize(wrong, tmp_path / 'bad')


def test_copies_shared_population_counts_once(tmp_path):
    shared = {'path': 'population-counts.npz', 'grid_checksum': 'grid-1'}
    path = write_raw(tmp_path / 'raw', observations(1, [1.]), population_counts=shared)
    write_raw(path.parent, observations(1, [2.], a='C_D', b='NA'), name='reversed', a='C_D', b='NA', population_counts=shared)
    np.savez(path.parent / shared['path'], allele_counts=np.array([9]))
    out = normalize(path.parent, tmp_path / 'out')
    assert len(list(out.glob('*.npz'))) == 1
    for filename in ['pair.json', 'reversed.json']:
        meta = json.loads((out / filename).read_text())
        assert meta['population_counts'] == shared
        with np.load(out / meta['population_counts']['path']) as counts:
            assert_array_equal(counts['allele_counts'], [9])


def test_zscore_handles_neighboring_large_values_and_extreme_range(tmp_path):
    numbers = [np.finfo(float).max, -np.finfo(float).max]
    for i, raw in enumerate([numbers, [2. ** 1000, np.nextafter(2. ** 1000, np.inf)]]):
        path = write_raw(tmp_path / f'in{i}', observations(1, raw))
        out = normalize(path, tmp_path / f'out{i}', methods=ZSCORE)
        assert_allclose(read_result(out / path.name)[ZSCORE], [1., -1.] if i == 0 else [-1., 1.])


def test_normalize_rejects_mixed_compute_versions(tmp_path):
    first = write_raw(tmp_path / '1', observations(1, [1.]), software_versions={'exp_heatmap': '1.4.0'})
    second = write_raw(tmp_path / '2', observations(2, [2.]), software_versions={'exp_heatmap': '1.5.0'})
    with pytest.raises(ValueError, match='Incompatible exp_heatmap versions'):
        normalize([first, second], tmp_path / 'normalized')


def test_inventory_counts_one_pair_statistic_observation_once_across_the_run(tmp_path):
    paths = []
    for chrom in ['1', '2']:
        for a, code in [('A', 1), ('B', 5)]:
            part = observations(chrom, [1., np.nan], [0, code], a=a)
            paths.append(write_raw(tmp_path / 'raw' / chrom, part, name=a, a=a))
    out = normalize(paths, tmp_path / 'normalized')
    for scope, count in [(out, 2), (out / 'chr1', 1), (out / 'chr2', 1)]:
        rows = pd.read_csv(scope / 'inventory.tsv', sep='\t')
        assert len(rows) == 2 * count and rows['file'].is_unique
        assert rows['run_status_counts'].nunique() == 1
        totals = json.loads(rows['run_status_counts'].iloc[0])
        assert len(totals) == 8 and sum(totals.values()) == 4 * count
        assert totals['ok'] == 2 * count and totals['insufficient_haplotypes'] == totals['masked'] == count
        assert rows['run_status_count_unit'].eq('one pair/statistic site or window row across all listed files').all()


@pytest.mark.parametrize('change,match', [({'grid_checksum': 'different-markers'}, 'grid checksum'),
                                          ({'scientific_config_hash': 'other-filter'}, 'scientific_config_hash')])
def test_rejects_mixed_grids_or_filters_across_different_pairs(tmp_path, change, match):
    p = write_raw(tmp_path / 'raw', observations('1', [4., 7.]))
    q = write_raw(tmp_path / 'raw', observations('1', [1., 3.], a='B'), name='second', a='B', **change)
    with pytest.raises(ValueError, match=match):
        normalize([p, q], tmp_path / 'bad')
    assert not (tmp_path / 'bad').exists()


@pytest.mark.parametrize('stat,alter,wrong', [('xpnsl', 'ALT', 'CC'), ('delta_tajima_d', 'window_end', 12)])
def test_vnext_marker_keys_and_window_ends_align_to_full_count_grid(tmp_path, stat, alter, wrong):
    from exp_heatmap.vnext_io import grid_checksum, sha256_file
    src = tmp_path / 'raw'
    src.mkdir()
    pos = np.arange(1, 27, dtype=np.int32)
    ref, alt = np.full(len(pos), b'A'), np.full(len(pos), b'C')
    digest = grid_checksum('GRCh37', '1', pos, ref, alt)
    archive = src / 'counts.npz'
    np.savez(archive, CHROM='1', variant_pos=pos, REF=ref, ALT=alt, grid_checksum=digest)
    companion = {'grid_checksum': digest, 'sha256': sha256_file(archive), 'path': archive.name}
    if stat == 'delta_tajima_d':
        frame = observations('1', [2., 4.], stat=stat)
        frame['variant_pos'] = frame['window_start'] = [1, 14]
        frame['window_end'] = [13, 26]
    else:
        frame = observations('1', pos.astype(float), stat=stat)
    path = write_raw(src, frame, stat=stat, schema_version='2', settings={'window_size': 13},
                     population_counts=companion, grid_checksum=digest)
    assert (normalize(path, tmp_path / 'ok') / path.name).is_file()
    frame.loc[0, alter] = wrong
    frame.to_csv(path, sep='\t', index=False)
    with pytest.raises(ValueError, match=alter):
        normalize(path, tmp_path / 'bad')
    assert not (tmp_path / 'bad').exists()


def test_standalone_normalize_logs_the_failing_shard_and_preserves_a_foreign_receipt(tmp_path, monkeypatch):
    from click.testing import CliRunner
    from exp_heatmap.cli import cli

    monkeypatch.chdir(tmp_path)
    raw = tmp_path / 'raw'
    write_raw(raw / '1', observations(1, [1., 2.]))
    second = write_raw(raw / '2', observations(2, [3., 4.]))
    dest = tmp_path / 'scores'
    latest = tmp_path / 'scores.failure.json'
    latest.write_text('belongs to another application')
    transform = normalizer._transform
    def fail_chr2(frame, *args):
        if frame.CHROM.iloc[0] == '2':
            raise ValueError('unexpected scoring error')
        return transform(frame, *args)
    monkeypatch.setattr(normalizer, '_transform', fail_chr2)

    result = CliRunner().invoke(cli, ['normalize', str(raw), '-o', str(dest)])
    assert result.exit_code != 0 and 'unexpected scoring error' in result.output
    assert latest.read_text() == 'belongs to another application'
    archived, = tmp_path.glob('scores.*.failure.json')
    report = json.loads(archived.read_text())
    assert report['exception_type'] == 'ValueError' and 'fail_chr2' in report['traceback']
    assert report['pair'] == ['NA', 'C_D'] and report['chromosome'] == '2'
    assert report['input_shard'] == str(second) and report['statistic'] == 'xpehh'
    log_file, = (tmp_path / 'logs').glob('exp_heatmap_normalize_*.log')
    assert report['log_file'] == str(log_file) and 'ValueError: unexpected scoring error' in log_file.read_text()
    assert not dest.exists() and not list(tmp_path.glob('.scores-*'))

    monkeypatch.setattr(normalizer, '_transform', transform)
    retry = CliRunner().invoke(cli, ['normalize', str(raw), '-o', str(dest)])
    assert retry.exit_code == 0 and 'Log file: ' in retry.output
    assert len(normalized_files(dest)) == 2


@pytest.mark.parametrize('bad_input', ['sidecar', 'status', 'duplicate_grid'])
def test_malformed_normalization_inputs_are_validation_errors(tmp_path, bad_input):
    p = write_raw(tmp_path / 'raw', observations(1, [1., 2.]))
    if bad_input == 'sidecar':
        p.with_suffix('.json').write_text('{')
    elif bad_input == 'status':
        frame = observations(1, [1., 2.], codes=['invalid', '0'])
        frame.to_csv(p, sep='\t', index=False)
    else:
        write_raw(p.parent, observations(1, [1., 2.]), name='duplicate')
    dest = tmp_path / 'out'
    with pytest.raises(ValueError):
        normalize(p.parent, dest)
    assert not dest.exists() and not list(tmp_path.glob('*.failure.json'))


def test_shard_read_error_preserves_context_from_the_sidecar(tmp_path, monkeypatch):
    path = write_raw(tmp_path / 'raw', observations('7', [1., 2.]))
    def interrupted(*args, **kwargs):
        raise OSError('input device error')
    monkeypatch.setattr(pd, 'read_csv', interrupted)
    with pytest.raises(OSError, match='input device error'):
        normalize(path, tmp_path / 'out')
    report = json.loads((tmp_path / 'out.failure.json').read_text())
    assert (report['chromosome'], report['statistic'], report['pair']) == ('7', 'xpehh', ['NA', 'C_D'])
    assert report['input_shard'] == str(path)

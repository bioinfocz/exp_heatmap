"""Exercise the shared count catalog and per-arm haplotype stores on real Zarr calls."""

from collections import Counter
from dataclasses import replace
import json
from pathlib import Path
import threading

import numpy as np
import pytest
import zarr

from exp_heatmap import component_store as cs
from exp_heatmap.vnext_inputs import read_chromosome
from exp_heatmap.vnext_io import InputError, sha256_file
from exp_heatmap.vnext_stats import compute_pair, select_grid
from test_component_store import assert_bits, source  # reuse the phased three-population fixture


@pytest.fixture
def layout(source, tmp_path):
    data, _ = source
    counts = tmp_path / 'counts'
    cs.build_counts(data, 'test', counts)
    grid = tmp_path / 'pooled-grid'
    pin = cs.freeze_count_grid(counts, 'test', 'uniform_maf', grid, threshold=.05)
    return data, counts, grid, pin


def _build(layout, dest, **kwargs):
    data, counts, grid, pin = layout
    cs.build_arm(data, 'test', grid, pin, dest, counts_path=counts, arm='pooled-maf', **kwargs)
    return cs.ComponentStore(dest, pin, counts_path=counts)


@pytest.mark.parametrize('rule', ['uniform_maf', 'union_maf'])
def test_grid_commands_agree_on_exact_five_percent(tmp_path, capsys, rule):
    zpath, panel = tmp_path / 'input.zarr', tmp_path / 'panel.tsv'
    group = zarr.open_group(str(zpath), mode='w')
    names = [f'{pop}{i}' for pop in 'AB' for i in range(10)]
    panel.write_text('sample\tpop\n' + ''.join(f'{name}\t{name[0]}\n' for name in names))
    # The last site is exactly 5% in A and only 2.5% in the pooled sample.
    ac = np.array([[1, 1], [2, 2], [19, 19], [1, 0]])
    gt = (np.arange(20) < ac[:, :, None]).astype('i1').reshape(4, 20, 2)
    for k, v in [('variants/POS', np.array([10, 20, 30, 40])), ('variants/CHROM', np.array([b'2'] * 4)),
                 ('variants/REF', np.array([b'A'] * 4)), ('variants/ALT', np.array([b'G'] * 4)),
                 ('calldata/GT', gt), ('samples', np.array(names, dtype='S2'))]:
        group.create_dataset(k, data=v)
    counts = tmp_path / 'counts'
    cs.build_counts(read_chromosome(zpath, panel), 'test', counts)
    inclusive = [10, 20, 30, 40] if rule == 'union_maf' else [10, 20, 30]
    for flags, expected in [([], [20]), (['--inclusive-maf'], inclusive)]:
        pins = []
        for cmd, inputs in [('freeze-grid', [zpath, panel]), ('freeze-count-grid', [counts])]:
            path = tmp_path / f'{cmd}-{len(expected)}'
            cs.main(list(map(str, [cmd, *inputs, path, '--assembly', 'test', '--rule', rule, *flags])))
            descriptor = json.loads((path / 'grid.json').read_text())
            assert descriptor['selection'].get('maf_operator', '>') == ('>=' if flags else '>')
            assert capsys.readouterr().out.strip() == descriptor['grid_checksum']
            pins.append(descriptor['grid_checksum'])
            with np.load(path / 'markers.npz') as data:
                assert data['pos'].tolist() == expected
        assert pins[0] == pins[1]
    with pytest.raises(SystemExit) as exc:
        cs.main(['freeze-count-grid', str(counts), str(tmp_path / 'invalid'), '--assembly', 'test',
                 '--rule', 'union_mac', '--inclusive-maf'])
    assert exc.value.code == 2 and 'Only MAF' in capsys.readouterr().err


def test_two_arm_files_and_fst_with_count_only_population(layout, tmp_path):
    data, counts, grid, pin = layout
    digests = {f.name: sha256_file(f) for f in counts.iterdir() if f.is_file()}
    mac_grid = tmp_path / 'mac-grid'
    mac_pin = cs.freeze_count_grid(counts, 'test', 'union_mac', mac_grid, mac=3)
    assert mac_pin != pin
    for name, grid_path, grid_pin, rule, kwargs in (
            ('maf', grid, pin, 'uniform_maf', {'threshold': .05}),
            ('mac', mac_grid, mac_pin, 'union_mac', {'mac': 3})):
        dest = tmp_path / name
        cs.build_arm(data, 'test', grid_path, grid_pin, dest, counts_path=counts,
                     arm=name, populations=['A', 'B'], workers=1)
        store = cs.ComponentStore(dest, grid_pin, counts_path=counts)
        keep = select_grid(data.counts, rule, **kwargs).keep
        assert np.any(~keep)
        assert len(list(dest.rglob('*-haplotypes.npz'))) == 2
        assert not list(dest.rglob('*-counts.npz'))
        assert not (dest / 'markers.npz').exists()
        for scope, indexes in [('all', np.arange(len(keep))), ('arm', np.flatnonzero(keep))]:
            markers = store.markers('hudson_fst', fst_grid=scope)
            for actual, source_array in zip(markers, (data.positions, data.refs, data.alts), strict=True):
                np.testing.assert_array_equal(actual, source_array[indexes])
            mask = np.zeros(len(indexes), dtype=bool)
            mask[0] = True
            expected = compute_pair('hudson_fst', data.positions[indexes], data.counts['A'].subset(indexes),
                                    data.counts['C'].subset(indexes), masked_sites=mask)
            observed = store.pair('hudson_fst', 'A', 'C', fst_grid=scope, masked_sites=mask)
            np.testing.assert_array_equal(observed.status_code, expected.status_code)
            assert_bits(observed.values, expected.values)
        with pytest.raises(InputError):
            store.pair('xpehh', 'A', 'C')  # C has counts, but no integration in this arm
    assert digests == {f.name: sha256_file(f) for f in counts.iterdir() if f.is_file()}
    with np.load(counts / 'markers.npz', allow_pickle=False) as archive:
        assert 'hap_index' not in archive.files


def test_shared_pair_cache_reuses_counts_across_arms_with_bounded_eviction(layout, tmp_path):
    _, counts, _, pin = layout
    with pytest.raises(InputError):
        cs.CountStore(counts, cache_populations=-1)
    shared = cs.CountStore(counts, cache_populations=2)
    paths = [tmp_path / 'arm-a', tmp_path / 'arm-b']
    for path in paths:
        _build(layout, path)
    left, right = [cs.ComponentStore(path, pin, counts_path=shared, cache_populations=2) for path in paths]
    original = left.counts_for('A')
    assert right.counts_for('A') is original and not original.ac.flags.writeable
    left.pair('xpehh', 'A', 'B')
    right.pair('hudson_fst', 'A', 'B')
    assert right.counts_for('A') is original
    left.counts_for('B')
    right.counts_for('C')
    assert shared.counts_for('A') is not original
    saved = left.counts_for('B')
    right.clear_cache()
    assert left.counts_for('B') is not saved


def test_count_store_fst_on_an_external_grid_before_any_haplotype_build(layout, tmp_path):
    data, counts, _, _ = layout
    store = cs.CountStore(counts)
    # This independent marker selection keeps the second allele at a split position.
    keep = np.arange(len(data.positions)) % 2 == 0
    assert data.positions[11] == data.positions[12] and keep[12] and not keep[11]
    grid = tmp_path / 'external-panel-grid'
    pin = cs.freeze_grid(data, 'test', keep, grid)
    for indexes, options in [(slice(None), {}), (keep, dict(frozen_grid=grid, expected_grid_checksum=pin))]:
        direct = compute_pair('hudson_fst', data.positions[indexes], data.counts['B'].subset(indexes),
                              data.counts['C'].subset(indexes))
        result = store.fst('B', 'C', **options)
        assert_bits(result.values, direct.values)
        np.testing.assert_array_equal(result.status_code, direct.status_code)
    with pytest.raises(InputError):
        store.fst('B', 'C', frozen_grid=grid)
    with pytest.raises(InputError):
        store.fst('B', 'C', frozen_grid=grid, expected_grid_checksum='0' * 64)


def test_old_appledouble_payload_index_is_readable(layout, tmp_path):
    data, _, grid, pin = layout
    dest = tmp_path / 'old'
    cs.build_store(data, 'test', grid, pin, dest)
    path = dest / 'store.json'
    metadata = json.loads(path.read_text())
    # The original writer enumerated *.npz. exFAT can add a metadata side file while staging.
    sidefile = dest / '._markers.npz'
    sidefile.write_bytes(b'filesystem metadata')
    metadata['files'][sidefile.name] = sha256_file(sidefile)
    path.write_text(json.dumps(metadata))
    expected = compute_pair('hudson_fst', data.positions, data.counts['A'], data.counts['B'])
    result = cs.ComponentStore(dest, pin).pair('hudson_fst', 'A', 'B')
    assert_bits(result.values, expected.values)
    np.testing.assert_array_equal(result.status_code, expected.status_code)


def test_parallel_scans_overlap_and_preserve_every_component_bit(layout, tmp_path, monkeypatch):
    serial = _build(layout, tmp_path / 'serial', workers=1, include_edges=True)
    lock = threading.Lock()
    barrier = threading.Barrier(2, timeout=5)
    started = 0

    def synchronized(scan):
        def wrapper(*args, **kwargs):
            nonlocal started
            with lock:
                started += 1
                first_two = started <= 2
            if first_two:
                barrier.wait()  # a serial implementation cannot pass this rendezvous
            return scan(*args, **kwargs)
        return wrapper

    for function in ('ihh_scan', 'nsl_scan'):
        monkeypatch.setattr(cs, function, synchronized(getattr(cs, function)))
    threaded = _build(layout, tmp_path / 'parallel', workers=4, include_edges=True)
    assert started > 2
    for static in sorted((tmp_path / 'serial').glob('*-haplotypes.npz')):
        with np.load(static) as first, np.load(tmp_path / 'parallel' / static.name) as second:
            for stat in cs.HAP_STATS:
                np.testing.assert_array_equal(first[stat].view(np.uint64), second[stat].view(np.uint64))
    for a, b in [('A', 'B'), ('B', 'A'), ('C', 'A')]:
        for stat in cs.HAP_STATS:
            a1, a2 = serial.pair(stat, a, b), threaded.pair(stat, a, b)
            assert_bits(a1.values, a2.values)
            np.testing.assert_array_equal(a1.status_code, a2.status_code)


@pytest.mark.parametrize('workers', [1, 4])
def test_scanner_failure_precedence(layout, tmp_path, monkeypatch, workers):
    def fail(*args, **kwargs):
        raise ArithmeticError('simulated arithmetic failure')
    monkeypatch.setattr(cs, 'ihh_scan', fail)
    store = _build(layout, tmp_path / 'arm', workers=workers)
    mask = np.zeros(len(store.index), dtype=bool)
    mask[0] = True
    result = store.pair('xpehh', 'A', 'B', masked_sites=mask)
    data = layout[0]
    needed = np.full(len(mask), cs.STATUS_CODES['computation_failed'], dtype=np.uint8)
    too_few = np.minimum(data.counts['A'].usable_haps, data.counts['B'].usable_haps)[store.index] < 2
    needed[too_few] = cs.STATUS_CODES['insufficient_haplotypes']
    needed[mask] = cs.STATUS_CODES['masked']
    assert set(needed) == {1, 5, 6}
    np.testing.assert_array_equal(result.status_code, needed)
    assert np.isnan(result.values).all()
    assert (store.pair('xpnsl', 'A', 'B').status_code == 0).any()


def test_verified_population_cache_eviction_clear_and_immutability(layout, tmp_path, monkeypatch):
    _, counts, _, pin = layout
    path = tmp_path / 'arm'
    uncached = _build(layout, path)
    cached = cs.ComponentStore(path, pin, counts_path=counts, cache_populations=2)
    reads = Counter()
    read_verified = cs._read_verified

    def count_reads(path, digest, fields):
        filename = Path(path).name
        if filename.startswith('pop-'):
            reads[filename] += 1
        return read_verified(path, digest, fields)

    monkeypatch.setattr(cs, '_read_verified', count_reads)
    for method in ('hudson_fst', 'xpehh', 'xpnsl', 'hudson_fst', 'xpnsl', 'xpehh'):
        cached.pair(method, 'A', 'B')
    assert sorted(reads.values()) == [1, 1, 1, 1]  # 2 count archives plus 2 haplotype archives
    counts_a = cached.counts_for('A')
    for array in (counts_a.ac, counts_a.an, counts_a.usable_haps):
        assert not array.flags.writeable
        with pytest.raises(ValueError):
            array[0] = 0
    cached.counts_for('C')  # B is least recently used
    payloads = {p: counts / f'pop-{n:04}-counts.npz' for n, p in enumerate('ABC', start=1)}
    for name in ('A', 'B'):
        with payloads[name].open('ab') as stream:
            stream.write(b'changed after the successful validation')
    # The resident A entry remains a verified in-memory snapshot. Newly opened files must pass verification again.
    assert len(cached.counts_for('A').ac) == len(layout[0].positions)
    with pytest.raises(InputError):
        cached.counts_for('B')
    with pytest.raises(InputError):
        uncached.counts_for('A')
    cached.clear_cache()
    with pytest.raises(InputError):
        cached.counts_for('A')


@pytest.mark.parametrize('legacy', [False, True])
def test_arm_checks_sample_ids_in_genotype_order(layout, tmp_path, legacy):
    original, counts, grid, pin = layout
    descriptor = counts / 'counts.json'
    if legacy:
        record = json.loads(descriptor.read_text())
        record.pop('sample_order_checksum', None)
        descriptor.write_text(json.dumps(record))

    zarr_dir, panel = tmp_path / 'input.zarr', tmp_path / 'panel-9.tsv'
    lines = panel.read_text().splitlines()
    panel.write_text('\n'.join([lines[0], *reversed(lines[1:])]) + '\n')
    aligned = read_chromosome(zarr_dir, panel, count_alleles=False)
    cs.build_arm(aligned, 'test', grid, pin, tmp_path / 'aligned', counts_path=counts, arm='primary')

    # Changing only the sample header preserves raw GT bytes and the sorted manifest.
    group = zarr.open_group(str(zarr_dir), mode='a')
    samples = group['samples'][:]
    samples[[0, 4]] = samples[[4, 0]]
    group['samples'][:] = samples
    swapped = read_chromosome(zarr_dir, panel, count_alleles=False)
    assert swapped.manifest_checksum == original.manifest_checksum
    assert swapped.genotype_checksum == original.genotype_checksum
    dest = tmp_path / 'swapped'
    with pytest.raises(InputError, match='sample order|allele counts'):
        cs.build_arm(swapped, 'test', grid, pin, dest, counts_path=counts,
                     arm='primary', reuse_arm=tmp_path / 'aligned')
    assert not dest.exists()


def test_wrong_counts_same_grid_and_changed_phasing_rejected(layout, source, tmp_path):
    data, counts, grid, pin = layout
    dest = tmp_path / 'arm'
    _build(layout, dest, populations=['A', 'B'], workers=1)
    wrong = tmp_path / 'different-samples'
    cs.build_counts(source[1], 'test', wrong)
    with pytest.raises(InputError):
        cs.ComponentStore(dest, pin, counts_path=wrong)
    with pytest.raises(InputError):
        cs.ComponentStore(dest, '0' * 64, counts_path=counts)
    alleles = data.alts.copy()
    alleles[8] = b'C'  # chr2 row 8 is absent from the pooled MAF integration grid
    assert 8 not in np.flatnonzero(select_grid(data.counts, 'uniform_maf').keep)
    changed_marker = replace(data, alts=alleles)
    with pytest.raises(InputError):
        cs.build_arm(changed_marker, 'test', grid, pin, tmp_path / 'wrong-markers', counts_path=counts, arm='p')
    group = zarr.open_group(str(tmp_path / 'input.zarr'), mode='a')
    gt = group['calldata/GT'][:]
    row, sample = np.argwhere((gt[:, :, 0] == 0) & (gt[:, :, 1] == 1))[0]
    group['calldata/GT'][int(row), int(sample), :] = [1, 0]
    changed_phase = read_chromosome(tmp_path / 'input.zarr', tmp_path / 'panel-9.tsv')
    for pop in data.counts:
        np.testing.assert_array_equal(data.counts[pop].ac, changed_phase.counts[pop].ac)
    assert changed_phase.genotype_checksum != data.genotype_checksum
    with pytest.raises(InputError):
        cs.build_arm(changed_phase, 'test', grid, pin, tmp_path / 'wrong-phase', counts_path=counts, arm='p')


@pytest.mark.parametrize(('kind', 'corruption'), [
    ('old_store', 'invalid_json'), ('old_store', 'bad_type'), ('new_store', 'missing'),
    ('new_store', 'bad_type'), ('new_store', 'missing_key'), ('new_store', 'nonobject'),
    ('counts', 'invalid_json'), ('counts', 'bad_type'),
    ('grid', 'missing'), ('grid', 'bad_type'), ('grid', 'missing_key'),
])
def test_invalid_descriptors_raise_input_error(layout, tmp_path, kind, corruption):
    data, counts, grid, pin = layout
    store = tmp_path / 'arm'
    if kind == 'old_store':
        cs.build_store(data, 'test', grid, pin, store)
    if kind == 'new_store':
        _build(layout, store, workers=1)
    paths = {'old_store': store / 'store.json', 'new_store': store / 'store.json',
             'counts': counts / 'counts.json', 'grid': grid / 'grid.json'}
    path = paths[kind]
    if corruption == 'missing':
        path.unlink()
    elif corruption == 'invalid_json':
        path.write_text('{')
    elif corruption == 'nonobject':
        path.write_text('[]')
    else:
        record = json.loads(path.read_text())
        key = 'rows' if kind == 'grid' else 'populations'
        if corruption == 'missing_key':
            del record[key]
        else:
            record[key] = ['malformed']
        path.write_text(json.dumps(record))
    with pytest.raises(InputError):
        if kind == 'grid':
            _build(layout, store, workers=1)
        elif kind == 'counts':
            cs.CountStore(counts)
        else:
            reader = cs.ComponentStore(store, pin, counts_path=counts if kind == 'new_store' else None)
            reader.pair('xpehh', 'A', 'B')


def test_unexpected_cli_failure_atomic_receipt_and_retry(layout, tmp_path, monkeypatch):
    _, counts, grid, pin = layout
    dest = tmp_path / 'cli-arm'
    def run(checksum):
        return cs.main([
            'build-arm', str(tmp_path / 'input.zarr'), str(tmp_path / 'panel-9.tsv'),
            str(dest), '--assembly', 'test', '--counts', str(counts), '--grid', str(grid),
            '--grid-sha256', checksum, '--arm', 'pooled-maf', '--workers', '4',
        ])

    with pytest.raises(SystemExit) as error:
        run('0' * 64)
    assert error.value.code == 2
    assert not list(tmp_path.glob('cli-arm*.failure.json'))
    assert not dest.exists()
    def fail(*args, **kwargs):
        raise RuntimeError('simulated unexpected scanner exception')
    with monkeypatch.context() as patch:
        patch.setattr(cs, 'ihh_scan', fail)
        with pytest.raises(RuntimeError, match='simulated unexpected'):
            run(pin)
    attempts = list(tmp_path.glob('cli-arm.*.failure.json'))
    assert len(attempts) == 1
    report = json.loads(attempts[0].read_text())
    assert report['stage'] == 'build-arm' and report['chromosome'] == '2'
    assert report['exception_type'] == 'RuntimeError' and 'simulated unexpected' in report['exception_message']
    assert report == json.loads((tmp_path / 'cli-arm.failure.json').read_text())
    assert not dest.exists()
    assert not list(tmp_path.glob('.cli-arm-*'))
    run(pin)
    assert (cs.ComponentStore(dest, pin, counts_path=counts).pair('xpehh', 'A', 'B').status_code == 0).any()
    assert list(tmp_path.glob('cli-arm.*.failure.json')) == attempts


def test_pilot_integrations_are_reused_without_scanning_and_all_four_arms_share_counts(source, tmp_path, monkeypatch):
    data, _ = source
    counts = tmp_path / 'counts'
    cs.build_counts(data, 'test', counts, dataset='fixture', dataset_release='1')
    pins = set()
    for number, (rule, threshold) in enumerate((('uniform_maf', .05), ('uniform_maf', .01),
                                                ('union_maf', .05), ('union_mac', .05))):
        grid = tmp_path / f'grid-{number}'
        pin = cs.freeze_count_grid(counts, 'test', rule, grid, threshold=threshold)
        arm = tmp_path / f'arm-{number}'
        meta = cs.build_arm(data, 'test', grid, pin, arm, counts_path=counts, arm=f'arm-{number}',
                            populations=('A', 'B'), workers=1)
        assert meta['dataset_release'] == '1' and meta['dataset'] == 'fixture'
        pins.add(meta['counts_sha256'])
        assert not list(arm.glob('*counts.npz'))
    assert len(pins) == 1
    scanned = []
    original = data.haplotypes
    def track(population, indexes):
        scanned.append(population)
        return original(population, indexes)
    monkeypatch.setattr(data, 'haplotypes', track)
    expanded = tmp_path / 'expanded'
    cs.build_arm(data, 'test', grid, pin, expanded, counts_path=counts, arm='arm-3', reuse_arm=arm)
    assert scanned == ['C']
    for file in arm.glob('pop-*.npz'):
        assert sha256_file(file) == sha256_file(expanded / file.name)
    new = cs.ComponentStore(expanded, pin, counts_path=counts)
    assert tuple(sorted(new.meta['populations'])) == ('A', 'B', 'C')
    with pytest.raises(InputError, match='different configuration'):
        cs.build_arm(data, 'test', grid, pin, tmp_path / 'bad-extension', counts_path=counts,
                     arm='arm-3', include_edges=True, reuse_arm=arm)
    assert not (tmp_path / 'bad-extension').exists()


def test_split_arm_cli_reads_genotypes_without_recounting(layout, tmp_path, monkeypatch):
    from exp_heatmap import vnext_inputs

    _, counts, grid, pin = layout
    def no_recount(*args):
        pytest.fail('building a split arm repeated allele counting')
    monkeypatch.setattr(vnext_inputs, 'count_population', no_recount)
    store = tmp_path / 'cli-arm'
    cs.main(list(map(str, ['build-arm', tmp_path / 'input.zarr', tmp_path / 'panel-9.tsv', store,
                           '--counts', counts, '--grid', grid, '--grid-sha256', pin, '--assembly', 'test',
                           '--arm', 'arm', '--population', 'B', '--workers', '2'])))
    assert list(cs.ComponentStore(store, pin, counts_path=counts).meta['populations']) == ['B']


def test_concurrent_reader_verifies_each_resident_population_payload_once(layout, tmp_path, monkeypatch):
    from collections import Counter
    from concurrent.futures import ThreadPoolExecutor

    _, counts, _, pin = layout
    arm = tmp_path / 'arm'
    uncached = _build(layout, arm)
    requests = [('xpehh', 'A', 'B'), ('xpnsl', 'B', 'C'), ('hudson_fst', 'C', 'A')] * 4
    expected = [uncached.pair(*args) for args in requests]
    cached = cs.ComponentStore(arm, pin, counts_path=counts, cache_populations=3)
    reads = Counter()
    original = cs._read_verified
    def counted(path, checksum, fields):
        reads[path.name] += 1
        return original(path, checksum, fields)
    monkeypatch.setattr(cs, '_read_verified', counted)
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(cached.pair, *args) for args in requests]
        actual = [future.result() for future in futures]
    for pair, reference in zip(actual, expected):
        assert_bits(pair.values, reference.values)
        np.testing.assert_array_equal(pair.status_code, reference.status_code)
    assert len(reads) == 6 and all(n == 1 for n in reads.values())

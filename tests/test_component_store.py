"""Fixed-grid portability, population reuse and exact vNext pair reconstruction."""

from itertools import combinations

import numpy as np
import pytest
import pandas as pd
import zarr

from exp_heatmap import component_store as cs
from exp_heatmap.vnext_inputs import read_chromosome
from exp_heatmap.vnext_io import InputError
from exp_heatmap.vnext_stats import compute_pair, select_grid


@pytest.fixture
def source(tmp_path):
    g = np.random.default_rng(42).integers(0, 2, (58, 9, 2), dtype='i1')
    pos = np.arange(1, len(g) + 1, dtype='i4') * 50
    pos[12] = pos[11]
    pos[38:] += 300000
    ref, alt = np.full(len(g), b'A', dtype='S1'), np.full(len(g), b'G', dtype='S1')
    alt[12] = b'T'
    g[[5, 12], :6] = 0
    g[[5, 12], 6:] = 1  # private to C, on the full grid but absent from an A/B-derived grid
    g[6, :3], g[6, 3:6] = 0, 1
    g[8] = 0
    g[9, :3] = -1
    g[17] = g[16]
    group = zarr.open_group(str(tmp_path / 'input.zarr'), mode='w')
    for key, values in [('variants/POS', pos), ('variants/CHROM', np.full(len(g), b'2', dtype='S1')),
                        ('variants/REF', ref), ('variants/ALT', alt), ('calldata/GT', g),
                        ('samples', np.array([f's{i}' for i in range(9)], dtype='S2'))]:
        group.create_dataset(key, data=values)
    def panel(n):
        path = tmp_path / f'panel-{n}.tsv'
        path.write_text('sample\tpop\n' + ''.join(f's{i}\t{"ABC"[i // 3]}\n' for i in range(n)))
        return read_chromosome(tmp_path / 'input.zarr', path)
    return panel(9), panel(6)


def assert_bits(left, right):
    np.testing.assert_array_equal(np.isnan(left), np.isnan(right))
    valid = ~np.isnan(right)
    np.testing.assert_array_equal(left[valid].view(np.uint64), right[valid].view(np.uint64))


def check_pair(data, store, statistic, a, b, indexes, **extra):
    if statistic == 'hudson_fst':
        i = np.arange(len(data.positions))
        haps = {}
    else:
        i = indexes
        haps = dict(haplotypes_a=data.haplotypes(a, i), haplotypes_b=data.haplotypes(b, i))
    mask = np.zeros(len(i), dtype=bool)
    mask[0] = True
    direct = compute_pair(statistic, data.positions[i], data.counts[a].subset(i), data.counts[b].subset(i),
                          masked_sites=mask, use_threads=False, **haps, **extra)
    actual = store.pair(statistic, a, b, masked_sites=mask)
    assert_bits(actual.values, direct.values)
    np.testing.assert_array_equal(actual.status_code, direct.status_code)
    ok = direct.status_code == 0
    values = direct.values[ok]
    lower, upper = cs.chromosome_rank_tails(actual)
    for tail, x in ((lower, values), (upper, -values)):
        assert np.isnan(tail[~ok]).all()
        assert_bits(tail[ok], -np.log10(pd.Series(x).rank(method='min').to_numpy() / len(x)))
    return actual


def test_frozen_full_panel_grid_is_reused_on_subset_and_split_markers(source, tmp_path):
    full, subset = source
    keep = select_grid(full.counts, 'uniform_maf').keep
    own = select_grid(subset.counts, 'uniform_maf').keep
    assert keep[5] and keep[12] and not own[5] and not own[12]
    grid = tmp_path / 'full-panel-grid'
    pin = cs.freeze_grid(full, 'test', keep, grid)
    meta = cs.build_store(subset, 'test', grid, pin, tmp_path / 'subset-store')
    assert meta['manifest_checksum'] == subset.manifest_checksum != full.manifest_checksum
    assert meta['frozen_grid']['source_manifest_checksum'] == full.manifest_checksum
    assert meta['frozen_grid']['source_genotype_checksum'] == full.genotype_checksum
    store = cs.ComponentStore(tmp_path / 'subset-store', pin)
    np.testing.assert_array_equal(store.index, np.flatnonzero(keep))
    for stat in (*cs.HAP_STATS, 'hudson_fst'):
        check_pair(subset, store, stat, 'A', 'B', store.index)
    fst = store.pair('hudson_fst', 'A', 'B')
    assert fst.values[6] == 1 and fst.status_code[8] == 3 and fst.status_code[9] == 1
    assert (fst.values < 0).any()
    assert store.pair('hudson_fst', 'A', 'B', negative_fst='clip').values[6] == 1


def test_multiple_pairs_both_orders_reuse_binary64_components(source, tmp_path):
    full, _ = source
    grid, dest = tmp_path / 'grid', tmp_path / 'store'
    pin = cs.freeze_grid(full, 'test', np.ones(len(full.positions), dtype=bool), grid)
    meta = cs.build_store(full, 'test', grid, pin, dest, include_edges=True)
    assert len(meta['files']) == 1 + 2 * len(full.counts)
    for pop, record in meta['populations'].items():
        with np.load(dest / (record['prefix'] + '-counts.npz')) as arrays:
            for k in ('ac', 'an', 'usable_haps'):
                assert arrays[k].dtype.kind in 'iu'
                np.testing.assert_array_equal(arrays[k], getattr(full.counts[pop], k))
        with np.load(dest / (record['prefix'] + '-haplotypes.npz')) as arrays:
            assert all(arrays[k].dtype == np.float64 for k in cs.HAP_STATS)
    store = cs.ComponentStore(dest, pin)
    for a, b in [*combinations('ABC', 2), ('B', 'A')]:
        for stat in (*cs.HAP_STATS, 'hudson_fst'):
            check_pair(full, store, stat, a, b, store.index, include_edges=True)
    with pytest.raises(InputError, match='distinct populations'):
        store.pair('xpehh', 'A', 'A')


def test_grid_pins_and_data_integrity_fail_closed(source, tmp_path):
    full, subset = source
    grid, dest = tmp_path / 'grid', tmp_path / 'output'
    keep = np.ones(len(full.positions), dtype=bool)
    pin = cs.freeze_grid(full, 'test', keep, grid)
    with pytest.raises(InputError, match='pinned'):
        cs.build_store(subset, 'test', grid, '0' * 64, dest)
    with pytest.raises(InputError, match='assembly'):
        cs.build_store(subset, 'wrong-build', grid, pin, dest)
    subset.alts[12] = b'C'
    with pytest.raises(InputError, match='allele mismatch'):
        cs.build_store(subset, 'test', grid, pin, dest)
    assert not dest.exists()
    meta = cs.build_store(full, 'test', grid, pin, dest)
    with pytest.raises(InputError, match='pinned'):
        cs.ComponentStore(dest, '0' * 64)
    with pytest.raises(InputError, match='full-grid'):
        cs.ComponentStore(dest, pin, expected_count_grid_checksum='0' * 64)
    store = cs.ComponentStore(dest, pin, expected_count_grid_checksum=meta['count_grid_checksum'])
    payload = dest / (meta['populations']['A']['prefix'] + '-haplotypes.npz')
    with payload.open('ab') as stream:
        stream.write(b'corrupt')
    with pytest.raises(InputError, match='File SHA-256'):
        store.pair('xpehh', 'A', 'B')
    with (grid / 'markers.npz').open('ab') as stream:
        stream.write(b'corrupt')
    with pytest.raises(InputError, match='File SHA-256'):
        cs.build_store(full, 'test', grid, pin, tmp_path / 'corrupt')


def test_failed_scan_preserves_mask_and_floor_precedence(source, tmp_path, monkeypatch):
    full, _ = source
    def fail(*args, **kwargs):
        raise ArithmeticError('integration failed')
    monkeypatch.setattr(cs, 'ihh_scan', fail)
    grid, dest = tmp_path / 'grid', tmp_path / 'store'
    pin = cs.freeze_grid(full, 'test', np.ones(len(full.positions), dtype=bool), grid)
    cs.build_store(full, 'test', grid, pin, dest)
    store = cs.ComponentStore(dest, pin)
    mask = np.zeros(len(full.positions), dtype=bool)
    mask[0] = True
    failed = store.pair('xpehh', 'A', 'B', masked_sites=mask)
    np.testing.assert_array_equal(np.unique(failed.status_code), [1, 5, 6])
    assert failed.status_code[0] == 5 and failed.status_code[9] == 1
    assert np.isnan(failed.values).all()
    assert all(np.isnan(x).all() for x in cs.chromosome_rank_tails(failed))
    assert (store.pair('xpnsl', 'A', 'B').status_code == 0).any()


def test_component_ratio_zero_infinity_and_missing(source, tmp_path, monkeypatch):
    full, _ = source
    original = cs._population_components
    call = 0
    def zeros(h, *args):
        nonlocal call
        totals, failures = original(h, *args)
        totals['xpehh'][:4] = ([0., 1., 0., np.nan] if call == 0 else [1., 0., 0., 1.])
        call += 1
        return totals, failures
    monkeypatch.setattr(cs, '_population_components', zeros)
    grid, dest = tmp_path / 'grid', tmp_path / 'store'
    pin = cs.freeze_grid(full, 'test', np.ones(len(full.positions), dtype=bool), grid)
    cs.build_store(full, 'test', grid, pin, dest)
    result = cs.ComponentStore(dest, pin).pair('xpehh', 'A', 'B')
    np.testing.assert_array_equal(result.status_code[:4], [4, 4, 7, 7])
    assert np.isnan(result.values[:4]).all()

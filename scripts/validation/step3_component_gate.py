"""Compare a freshly opened component store with the digest-pinned chr2 pairwise release outputs."""

import argparse
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd

from exp_heatmap.component_background import StoreRef, fit_background
from exp_heatmap.component_store import ComponentStore
from exp_heatmap.normalize import ASC, DESC, ZSCORE, _fit_zscore
from exp_heatmap.vnext_io import sha256_file, write_json


REFERENCE = Path(__file__).resolve().parents[2] / 'docs/validation/step2-audit-rerun.json'


def float_mismatches(actual, expected):
    """The TSV encodes missingness, but does not encode the underlying NaN payload."""
    missing = np.isnan(expected)
    different = (np.isnan(actual) != missing) | (~missing & (actual.view(np.uint64) != expected.view(np.uint64)))
    return int(np.count_nonzero(different))


def check_table(path, stat, store, pair, expected_raw, expected_status, scores=None):
    pos, ref, alt = store.markers(stat)
    columns = ['CHROM', 'variant_pos', 'REF', 'ALT', 'population_a', 'population_b', stat, 'status_code']
    if scores is not None:
        columns += [ASC, DESC, ZSCORE]
    counts = dict.fromkeys(('marker_or_pair', 'raw_bits_or_missing', 'missing_mask', 'status', 'eligibility'), 0)
    if scores is not None:
        counts.update(lower_tail_bits_or_missing=0, upper_tail_bits_or_missing=0, zscore_bits_or_missing=0)
    size = 0
    floats = {name: np.float64 for name in (stat, ASC, DESC, ZSCORE) if name in columns}
    for block in pd.read_csv(path, sep='\t', usecols=columns, dtype={'CHROM': str, **floats},
                             float_precision='round_trip', chunksize=150_000):
        part = slice(size, size + len(block))
        size += len(block)
        if size > len(pair.values):
            raise ValueError(f'{path} has extra rows')
        correct = ((block.CHROM == store.meta['chromosome']) & (block.population_a == 'CEU') & (block.population_b == 'YRI')
                   & (block.variant_pos == pos[part]) & (block.REF.to_numpy(dtype='S1') == ref[part])
                   & (block.ALT.to_numpy(dtype='S1') == alt[part]))
        counts['marker_or_pair'] += int((~correct).sum())
        observed, reference = pair.values[part], block[stat].to_numpy()
        status = block.status_code.to_numpy()
        counts['raw_bits_or_missing'] += float_mismatches(observed, reference)
        counts['missing_mask'] += int(np.count_nonzero(np.isnan(observed) != np.isnan(reference)))
        counts['status'] += int(np.count_nonzero(pair.status_code[part] != status))
        actual_ok, expected_ok = (pair.status_code[part] == 0) & np.isfinite(observed), (status == 0) & np.isfinite(reference)
        counts['eligibility'] += int(np.count_nonzero(actual_ok != expected_ok))
        if scores is None:
            expected_raw[part] = reference
            expected_status[part] = status
        else:
            counts['lower_tail_bits_or_missing'] += float_mismatches(scores[0][part], block[ASC].to_numpy())
            counts['upper_tail_bits_or_missing'] += float_mismatches(scores[1][part], block[DESC].to_numpy())
            counts['zscore_bits_or_missing'] += float_mismatches(scores[2][part], block[ZSCORE].to_numpy())
    if size != len(pair.values):
        raise ValueError(f'{path} has {size} rows, expected {len(pair.values)}')
    return counts


def check_ordinal_ties(pair, expected):
    # Independently derive exact integer competition ranks and tie memberships from archived raw values.
    eligible = (pair.status_code == 0) & np.isfinite(pair.values)
    if not np.array_equal(eligible, np.isfinite(expected)):
        raise ValueError('Eligibility mismatch, ordinal comparison is undefined')
    unique, inverse, counts = np.unique(expected[eligible], return_inverse=True, return_counts=True)
    end = np.cumsum(counts)
    lower = (end - counts + 1)[inverse]
    upper = (len(inverse) - end + 1)[inverse]
    x = pair.values[eligible]
    ordered = np.sort(x)
    left = np.searchsorted(ordered, x, side='left')
    right = np.searchsorted(ordered, x, side='right')
    mismatches = {'lower_integer_rank': int(np.count_nonzero(left + 1 != lower)),
                  'upper_integer_rank': int(np.count_nonzero(len(x) + 1 - right != upper)),
                  'tie_multiplicity_at_site': int(np.count_nonzero(right - left != counts[inverse]))}
    return {'distinct_values': len(unique), 'tied_groups': int(np.count_nonzero(counts > 1)),
            'sites_in_ties': int(counts[counts > 1].sum()), 'mismatches': mismatches}


def check_population_counts(store, root):
    directory = root / 'vnext-raw' / 'hudson_fst'
    meta = json.loads((directory / 'pair-0001.json').read_text())['population_counts']
    reference = directory / 'population-counts.npz'
    if (sha256_file(reference) != meta['sha256'] or meta['grid_checksum'] != store.meta['count_grid_checksum']
            or meta['AC_allele'] != 'ALT' or meta['axes'] != ['site', 'population']):
        raise ValueError('Invalid archived allele-count reference')
    mismatch = {}
    with np.load(reference, allow_pickle=False) as expected:
        names = expected['populations'].tolist()
        if sorted(names) != sorted(store.meta['populations']) or len(set(names)) != len(names):
            raise ValueError('Population identities differ in count reference')
        stored_counts = {pop: store.counts_for(pop) for pop in names}
        for field in ('AC', 'AN', 'usable_haps'):
            columns = expected[field]
            if columns.shape != (len(store.pos), len(names)) or columns.dtype.kind not in 'iu':
                raise ValueError(f'Invalid reference {field} matrix')
            mismatch[field] = {}
            for j, name in enumerate(names):
                x = getattr(stored_counts[name], field.lower())
                if x.ndim != 1 or len(x) != len(columns) or x.dtype.kind not in 'iu':
                    raise ValueError(f'Invalid stored {name} {field} array')
                mismatch[field][name] = int(np.count_nonzero(x != columns[:, j]))
    return {'passed': not any(n for field in mismatch.values() for n in field.values()),
            'reference_archive_sha256': meta['sha256'], 'rows_per_population': len(store.pos),
            'populations': names, 'integer_mismatches': mismatch}


def check_arm_fst(store, ref, expected_raw, expected_status):
    """Derive a fresh arm-specific background from the archived unfiltered pair."""
    grid = store.index
    raw, status = expected_raw[grid], expected_status[grid]
    eligible = (status == 0) & np.isfinite(raw)
    pair = store.pair('hudson_fst', 'CEU', 'YRI', fst_grid='arm')
    positions = store.markers('hudson_fst', fst_grid='arm')
    marker_mismatches = np.zeros(len(grid), dtype=bool)
    for seen, full in zip(positions, store.markers('hudson_fst'), strict=True):
        marker_mismatches |= seen != full[grid]
    # The unfiltered rank and z columns have a different background. Construct the
    # expected competition ordinals and score them on the archived subset alone.
    _, inverse, counts = np.unique(raw[eligible], return_inverse=True, return_counts=True)
    ends = np.cumsum(counts)
    n = len(inverse)
    lower = np.full(len(grid), np.nan)
    upper = np.full(len(grid), np.nan)
    z = np.full(len(grid), np.nan)
    if n:
        lower[eligible] = -np.log10((ends - counts + 1)[inverse] / n)
        upper[eligible] = -np.log10((n - ends + 1)[inverse] / n)
        z[eligible], = _fit_zscore(np.sort(raw[eligible]))(raw[eligible])
    fitted = fit_background([ref], 'hudson_fst', 'CEU', 'YRI', chromosomes=('2',), fst_grid='arm')
    actual_lower, actual_upper, actual_z = fitted.score(pair.values, pair.status_code)
    differences = {'markers': int(marker_mismatches.sum()), 'raw_bits_or_missing': float_mismatches(pair.values, raw),
                   'status': int(np.count_nonzero(pair.status_code != status)),
                   'lower_tail_bits_or_missing': float_mismatches(actual_lower, lower),
                   'upper_tail_bits_or_missing': float_mismatches(actual_upper, upper),
                   'zscore_bits_or_missing': float_mismatches(actual_z, z)}
    return {'passed': not any(differences.values()), 'grid_checksum': ref.grid_checksum, 'rows': len(grid),
            'ranking_denominator': n, 'mismatches': differences}


def gate_stat(store, ref, root, stat, pins):
    raw_dir, normalized_dir = (root / f'vnext-{stage}' / stat for stage in ('raw', 'normalized'))
    raw, normalized = (d / 'pair-0001.tsv' for d in (raw_dir, normalized_dir))
    raw_meta = json.loads((raw_dir / 'pair-0001.json').read_text())
    normalized_meta = json.loads((normalized_dir / 'pair-0001.json').read_text())
    digests = {'raw_sha256': sha256_file(raw), 'normalized_sha256': sha256_file(normalized)}
    if any(digests[key] != pins[key] for key in digests):
        raise ValueError(f'Pairwise {stat} TSV differs from the committed vNext receipt')
    for meta in (raw_meta, normalized_meta):
        if ((meta['assembly'], meta['chromosome'], meta['population_a'], meta['population_b'], meta['statistic'])
                != ('GRCh37', '2', 'CEU', 'YRI', stat) or meta['grid_checksum'] != pins['grid_checksum']
                or meta['manifest_checksum'] != store.meta['manifest_checksum']
                or meta['input_checksums']['selected_genotypes'] != store.meta['genotype_checksum']):
            raise ValueError(f'Unexpected marker, panel or genotype provenance for {stat}')
    expected_grid = store.meta['count_grid_checksum'] if stat == 'hudson_fst' else store.meta['frozen_grid']['grid_checksum']
    if expected_grid != pins['grid_checksum']:
        raise ValueError(f'Unexpected store grid for {stat}')
    pair = store.pair(stat, 'CEU', 'YRI')
    expected = np.empty_like(pair.values)
    expected_status = np.empty_like(pair.status_code)
    raw_mismatches = check_table(raw, stat, store, pair, expected, expected_status)
    fitted = fit_background([ref], stat, 'CEU', 'YRI', chromosomes=('2',))
    scores = fitted.score(pair.values, pair.status_code)
    norm_mismatches = check_table(normalized, stat, store, pair, expected, expected_status, scores)
    ordinal = check_ordinal_ties(pair, expected)
    codes, frequencies = np.unique(pair.status_code, return_counts=True)
    finite = int(np.count_nonzero((pair.status_code == 0) & np.isfinite(pair.values)))
    if finite != normalized_meta['ranking_denominator']:
        raise ValueError(f'{stat} ranking denominator is not the validated denominator')
    passed = not any([*raw_mismatches.values(), *norm_mismatches.values(), *ordinal['mismatches'].values()])
    result = {'passed': passed, 'rows': len(pair.values), 'ranking_denominator': finite, 'grid_checksum': expected_grid,
              'status_counts': {str(key): int(n) for key, n in zip(codes, frequencies)}, 'reference_digests': digests,
              'reference_raw_bytes': raw.stat().st_size, 'reference_normalized_bytes': normalized.stat().st_size,
              'raw_mismatches': raw_mismatches, 'normalized_mismatches': norm_mismatches, 'ties': ordinal}
    if stat == 'hudson_fst':
        result['arm_subset'] = check_arm_fst(store, ref, expected, expected_status)
        result['passed'] = passed and result['arm_subset']['passed']
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('store', type=Path)
    parser.add_argument('reference_root', type=Path, help='chr2 directory containing vnext-raw and vnext-normalized')
    parser.add_argument('receipt', type=Path)
    parser.add_argument('--counts', type=Path, help='shared chromosome count store for a split-layout arm')
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error('choose a new receipt path')
    refs = json.loads(REFERENCE.read_text())['statistics']
    start = time.perf_counter()
    audit = {'passed': False, 'reference': 'vNext 972de36, docs/validation/step2-audit-rerun.json',
             'reference_sha256': sha256_file(REFERENCE), 'gate_script_sha256': sha256_file(__file__),
             'prototype_sha256': sha256_file(REFERENCE.parents[2] / 'src/exp_heatmap/component_store.py'),
             'background_module_sha256': sha256_file(REFERENCE.parents[2] / 'src/exp_heatmap/component_background.py'),
             'background_chromosomes': ['2'], 'population_a': 'CEU', 'population_b': 'YRI', 'statistics': {}}
    try:
        ref = StoreRef('2', args.store, refs['xpehh']['grid_checksum'], counts_path=args.counts,
                       count_grid_checksum=refs['hudson_fst']['grid_checksum'])
        store = ComponentStore(args.store, ref.grid_checksum, counts_path=args.counts,
                               expected_count_grid_checksum=ref.count_grid_checksum)
        if args.counts is not None:
            audit['count_store_index_sha256'] = sha256_file(args.counts / 'counts.json')
        audit['store_index_sha256'] = sha256_file(args.store / 'store.json')
        audit['genotype_checksum'] = store.meta['genotype_checksum']
        audit['manifest_checksum'] = store.meta['manifest_checksum']
        audit['population_counts'] = check_population_counts(store, args.reference_root)
        for stat in ('xpehh', 'xpnsl', 'hudson_fst'):
            result = gate_stat(store, ref, args.reference_root, stat, refs[stat])
            audit['statistics'][stat] = result
            print(f"{stat}: {'PASS' if result['passed'] else 'FAIL'}, {result['rows']:,} rows", flush=True)
        audit['passed'] = audit['population_counts']['passed'] and all(r['passed'] for r in audit['statistics'].values())
    except Exception as exc:
        audit['error'] = str(exc)
        raise
    finally:
        audit['wall_seconds'] = time.perf_counter() - start
        write_json(args.receipt, audit)
    if not audit['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()

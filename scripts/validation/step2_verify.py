#!/usr/bin/env python3
"""Validate the CEU/YRI chr2 Step 2 release against the tag and independent numerical oracles.

Run after scripts/validation/step2_benchmark.py and the vNext compute, normalize and
repeat invocations described in docs/validation/step2-gates.md. Inputs are read-only.
"""

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import time

import allel
import numpy as np
import pandas as pd
import zarr


STATS = ('xpehh', 'xpnsl', 'hudson_fst', 'delta_tajima_d')
POPS = ('CEU', 'YRI')
ASC, DESC = ('-log10_rank_score_ascending', '-log10_rank_score_descending')
Z = 'genome_wide_zscore'
CHUNK = 65_536
STATUS = ('ok', 'insufficient_haplotypes', 'monomorphic', 'undefined_denominator',
          'infinite_score', 'masked', 'computation_failed', 'nan_unattributed')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def equal_arrays(actual, expected, label):
    if not np.array_equal(actual, expected):
        raise ValueError(f'{label}: array shape or marker values differ')


def compare_floats(actual, expected, label, rtol=0., atol=0.):
    actual, expected = np.asarray(actual), np.asarray(expected)
    require(actual.shape == expected.shape, f'{label}: shape mismatch')
    for mask in (np.isnan, np.isposinf, np.isneginf):
        equal_arrays(mask(actual), mask(expected), f'{label}: {mask.__name__} positions')
    finite = np.isfinite(expected)
    av, ev = actual[finite], expected[finite]
    if not finite.any():
        return 0.
    require(np.allclose(av, ev, rtol=rtol, atol=atol), f'{label}: finite values exceed atol={atol}, rtol={rtol}')
    return float(np.max(np.abs(av - ev)))


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def table_chunks(path, columns=None):
    return pd.read_csv(path, sep='\t', chunksize=CHUNK, usecols=columns, float_precision='round_trip',
                       dtype={'CHROM': str, 'REF': str, 'ALT': str, 'population_a': str, 'population_b': str})


def pair_file(directory, stat):
    files = []
    for path in directory.glob('*.json'):
        if path.name.startswith('.') or not path.with_suffix('.tsv').is_file():
            continue
        meta = read_json(path)
        if (meta.get('population_a'), meta.get('population_b'), meta.get('statistic')) == (*POPS, stat):
            files.append(path.with_suffix('.tsv'))
    require(len(files) == 1, f'Expected exactly one CEU/YRI {stat} pair TSV in {directory}')
    return files[0]


class Reference:
    """Derive sample counts, marker IDs and grids from the source Zarr without importing vNext compute."""

    def __init__(self, path, panel_path):
        self.group = zarr.open_group(str(path), mode='r')
        panel = pd.read_csv(panel_path, sep='\t')
        equal_arrays(panel['sample'].to_numpy(), self.group['samples'][:].astype(str), 'panel sample order')
        self.indices = [np.flatnonzero(panel['pop'] == pop) for pop in POPS]
        equal_arrays([len(v) for v in self.indices], [99, 108], 'benchmark sample sizes')
        n = len(self.group['variants/POS'])
        self.pos = self.group['variants/POS'][:]
        self.ref = np.empty(n, dtype='S1')
        self.alt = np.empty_like(self.ref)
        self.counts = [np.empty((n, 2), dtype=np.int32) for _ in POPS]
        self.legacy = np.empty(n, dtype=bool)
        for start in range(0, n, CHUNK):
            sl = slice(start, min(start + CHUNK, n))
            gt = allel.GenotypeArray(self.group['calldata/GT'][sl])
            for i, subpop in enumerate(self.indices):
                self.counts[i][sl] = gt.count_alleles(subpop=subpop, max_allele=1).values
            self.ref[sl] = self.group['variants/REF'][sl]
            self.alt[sl] = self.group['variants/ALT'][sl, 0]
            self.legacy[sl] = np.nansum(self.group['variants/AF'][sl].astype(float), axis=1) > .05
        pooled = self.counts[0] + self.counts[1]
        # Fold the observed counts before applying strict MAF > 1/20.
        self.masks = {'uniform_maf': 20 * pooled.min(axis=1) > pooled.sum(axis=1),
                      'none': np.ones(n, dtype=bool), 'legacy_alt_af': self.legacy}
        self.digests = {}
        self.haplotypes = None

    def checksum(self, rule):
        if rule not in self.digests:
            h = hashlib.sha256(b'ExP-grid-v1\tGRCh37\n')
            keep = self.masks[rule]
            for pos, ref, alt in zip(self.pos[keep], self.ref[keep], self.alt[keep], strict=True):
                h.update(b'2\t%d\t%s\t%s\n' % (pos, ref, alt))
            self.digests[rule] = h.hexdigest()
        return self.digests[rule]

    def phased_arrays(self):
        if self.haplotypes is None:
            keep = self.masks['uniform_maf']
            self.haplotypes = [np.empty((keep.sum(), 2 * len(idx)), dtype='i1') for idx in self.indices]
            offset = 0
            for start in range(0, len(keep), CHUNK):
                sl = slice(start, start + CHUNK)
                block = self.group['calldata/GT'][sl][keep[sl]]
                if not len(block):
                    continue
                end = offset + len(block)
                for i, idx in enumerate(self.indices):
                    self.haplotypes[i][offset:end] = allel.GenotypeArray(block[:, idx, :]).to_haplotypes().values
                offset = end
        return self.haplotypes

    def direct(self, stat):
        rule = 'uniform_maf' if stat in ('xpehh', 'xpnsl') else 'none'
        idx = np.flatnonzero(self.masks[rule])
        a, b = [v[idx] for v in self.counts]
        first = last = idx
        low = (a.sum(axis=1) < 2) | (b.sum(axis=1) < 2)
        with np.errstate(divide='ignore', invalid='ignore'):
            if stat == 'xpehh':
                x = allel.xpehh(*self.phased_arrays(), self.pos[idx], map_pos=None, is_accessible=None,
                                min_ehh=.05, gap_scale=20000, max_gap=200000, include_edges=False, use_threads=False)
            elif stat == 'xpnsl':
                x = allel.xpnsl(*self.phased_arrays(), use_threads=False)
            elif stat == 'hudson_fst':
                num, den = allel.hudson_fst(a, b)
                x = np.where(den != 0, num / den, np.nan)
            else:
                x = allel.moving_tajima_d(a, size=13, step=13) - allel.moving_tajima_d(b, size=13, step=13)
                first, last = idx[:13 * len(x):13], idx[12:13 * len(x):13]
                low = low[:13 * len(x)].reshape(-1, 13).any(axis=1)
        status = np.zeros(len(x), dtype='uint8')
        status[np.isnan(x)] = 7
        status[np.isinf(x)] = 4
        if stat == 'hudson_fst':
            status[den == 0] = 3
        elif stat == 'delta_tajima_d':
            seg = [(ac.min(axis=1) > 0)[:13 * len(x)].reshape(-1, 13).sum(axis=1) for ac in (a, b)]
            least = np.minimum(*seg)
            status[least < 3] = 5
            status[least == 0] = 2
        status[low] = 1
        x[status != 0] = np.nan
        return rule, first, last, x, status


def verify_counts(ref, pair, rule):
    meta = read_json(pair.with_suffix('.json'))
    digest = ref.checksum(rule)
    require(meta['grid_checksum'] == digest, 'sidecar grid checksum differs from source markers')
    info = meta['population_counts']
    counts_file = pair.parent / info['path']
    require(info['sha256'] == sha(counts_file), 'population counts archive file hash differs')
    mask = ref.masks[rule]
    with np.load(counts_file, allow_pickle=False) as archive:
        require(str(archive['grid_checksum']) == digest and info['grid_checksum'] == digest, 'counts grid checksum differs')
        equal_arrays(archive['variant_pos'], ref.pos[mask], 'count-archive positions')
        equal_arrays(archive['REF'].astype('S1'), ref.ref[mask], 'count-archive REF')
        equal_arrays(archive['ALT'].astype('S1'), ref.alt[mask], 'count-archive ALT')
        pops = archive['populations'].astype(str).tolist()
        require(set(pops) == set(POPS), 'count-archive populations differ from manifest')
        for name in ('AC', 'AN', 'usable_haps'):
            observed = archive[name]
            require(observed.shape == (int(mask.sum()), 2), f'{name} shape differs')
            for i, pop in enumerate(POPS):
                counts = ref.counts[i][mask]
                expected = counts[:, 1] if name == 'AC' else counts.sum(axis=1)
                equal_arrays(observed[:, pops.index(pop)], expected, name)
    return digest


def verify_ids(ref, meta, table, i, first, last):
    n = len(table)
    key = first[i:i + n]
    for name in ['population_a', 'population_b', 'CHROM']:
        expected = '2' if name == 'CHROM' else meta[name]
        require(table[name].eq(expected).all(), f'pair or chromosome identifier mismatch: {name}')
    equal_arrays(table['variant_pos'].to_numpy(), ref.pos[key], 'output marker positions')
    equal_arrays(table['REF'].to_numpy(dtype='S1'), ref.ref[key], 'output REF')
    equal_arrays(table['ALT'].to_numpy(dtype='S1'), ref.alt[key], 'output ALT')
    if meta['statistic'] == 'delta_tajima_d':
        equal_arrays(table['window_start'].to_numpy(), ref.pos[key], 'Tajima window starts')
        equal_arrays(table['window_end'].to_numpy(), ref.pos[last[i:i+n]], 'Tajima window ends')


def check_legacy(ref, stat, tagged, pair, tag_record):
    meta = read_json(pair.with_suffix('.json'))
    digest = verify_counts(ref, pair, 'legacy_alt_af')
    idx = np.flatnonzero(ref.legacy)
    first = last = idx
    if stat == 'delta_tajima_d':
        size = len(idx) // 13 * 13
        first, last = idx[:size:13], idx[12:size:13]
    rows = finite = nan = posinf = neginf = 0
    max_error = 0.
    with table_chunks(tagged) as ref_tables, table_chunks(pair) as new_tables:
        for old, new in zip(ref_tables, new_tables, strict=True):
            verify_ids(ref, meta, new, rows, first, last)
            equal_arrays(old['variant_pos'], new['variant_pos'], 'tagged position order')
            values = old[stat].to_numpy()
            expected_status = np.zeros(len(values), dtype='uint8')
            expected_status[np.isnan(values)] = 7
            expected_status[np.isinf(values)] = 4
            equal_arrays(new['status_code'].to_numpy(), expected_status, 'tagged status attribution')
            max_error = max(max_error, compare_floats(new[stat], values, 'tagged raw statistic'))
            for direction, col in [('ascending', ASC), ('descending', DESC)]:
                compare_floats(new[col], old[f'-log10_p_value_{direction}'], f'tagged {direction} tail')
            finite += int(np.isfinite(values).sum())
            nan += int(np.isnan(values).sum())
            posinf += int(np.isposinf(values).sum())
            neginf += int(np.isneginf(values).sum())
            rows += len(new)
    require(rows == len(first) == tag_record['rows'] == meta['row_count'], 'tagged row count differs')
    require(meta['ranking_denominator'] == rows - nan, 'tagged denominator differs')
    require(tag_record['exit_code'] == 0 and sha(tagged) == tag_record['tsv_sha256'], 'tag benchmark receipt/hash mismatch')
    return {'passed': True, 'rows': rows, 'finite': finite, 'nan': nan, 'posinf': posinf, 'neginf': neginf,
            'grid_checksum': digest, 'max_abs_raw_difference': max_error, 'both_stored_rank_columns_exact': True,
            'historical_tsv_sha256': tag_record['tsv_sha256'], 'compatibility_tsv_sha256': sha(pair)}


def rank_oracle(raw, status):
    keep = (status == 0) & np.isfinite(raw)
    n = int(keep.sum())
    good = pd.Series(raw[keep])
    arrays = {}
    for col, asc in ((ASC, True), (DESC, False)):
        v = np.full(len(raw), np.nan)
        if n:
            v[keep] = -np.log10(good.rank(method='min', ascending=asc).to_numpy() / n)
        arrays[col] = v
    arrays[Z] = np.full(len(raw), np.nan)
    if n and good.min() != good.max():
        arrays[Z][keep] = (good - good.mean()) / good.std(ddof=0)
    return arrays, n


def check_corrected(ref, stat, raw_path, norm_path, reference=None):
    meta = read_json(raw_path.with_suffix('.json'))
    norm_meta = read_json(norm_path.with_suffix('.json'))
    rule, first, last, direct, status = ref.direct(stat) if reference is None else reference
    digest = verify_counts(ref, raw_path, rule)
    require(meta['assembly'] == 'GRCh37' and meta['output_stage'] == 'raw', 'raw provenance mismatch')
    require(norm_meta['output_stage'] == 'normalized' and norm_meta['grid_checksum'] == digest, 'normalized provenance mismatch')
    require(norm_meta['ranking_background']['grid_checksums'] == {'2': digest}, 'normalization background mismatch')
    transforms, n = rank_oracle(direct, status)
    require(n == norm_meta['ranking_denominator'], 'normalized denominator mismatch')
    rows = 0
    error = {col: 0. for col in (stat, ASC, DESC, Z)}
    with table_chunks(raw_path) as source, table_chunks(norm_path) as scored:
        for raw, norm in zip(source, scored, strict=True):
            require(len(raw) == len(norm), 'raw and normalized tables differ in length')
            sl = slice(rows, rows + len(raw))
            verify_ids(ref, meta, raw, rows, first, last)
            for col in raw:
                if col == stat:
                    continue
                equal_arrays(norm[col].to_numpy(), raw[col].to_numpy(), f'normalized {col}')
            equal_arrays(raw['status_code'].to_numpy(), status[sl], 'status vs direct oracle')
            error[stat] = max(error[stat], compare_floats(raw[stat], direct[sl], 'direct backend', rtol=1e-12, atol=1e-14))
            compare_floats(norm[stat], raw[stat], 'unchanged raw column in normalized output')
            for col, expected in transforms.items():
                error[col] = max(error[col], compare_floats(norm[col], expected[sl], col, rtol=1e-12, atol=1e-14))
            rows += len(raw)
    require(rows == len(direct) == meta['row_count'] == norm_meta['row_count'], 'corrected row counts differ')
    status_counts = {name: int(np.count_nonzero(status == i)) for i, name in enumerate(STATUS)}
    require(meta['status_counts'] == norm_meta['status_counts'] == status_counts, 'status counts mismatch')
    return {'passed': True, 'grid_rule': rule, 'grid_checksum': digest, 'markers': int(ref.masks[rule].sum()),
            'rows': rows, 'ranking_denominator': n, 'status_counts': status_counts, 'max_abs_errors': error,
            'negative_finite_values': int(np.count_nonzero(direct < 0)), 'rank_and_z_scope': 'one chromosome (2)',
            'raw_tsv_sha256': sha(raw_path), 'normalized_tsv_sha256': sha(norm_path)}


def check_repeat(stat, raw, norm, repeat, scratch):
    from exp_heatmap.normalize import normalize
    left, right = read_json(raw.with_suffix('.json')), read_json(repeat.with_suffix('.json'))
    for key in ('scientific_config_hash', 'grid_checksum', 'status_counts', 'row_count', 'manifest_checksum'):
        require(left[key] == right[key], f'repeated raw sidecar mismatch: {key}')
    raw_digest = sha(raw)
    require(sha(repeat) == raw_digest, 'repeated raw scientific TSV differs')
    original_counts = raw.parent / left['population_counts']['path']
    repeated_counts = repeat.parent / right['population_counts']['path']
    original_digest, repeat_digest = sha(original_counts), sha(repeated_counts)
    require(original_digest == left['population_counts']['sha256'] and repeat_digest == right['population_counts']['sha256'],
            'population-counts SHA-256 disagrees with the stored archive')
    if original_digest != repeat_digest:
        # The ZIP container can vary across environments while the scientific arrays agree.
        with np.load(original_counts, allow_pickle=False) as one, np.load(repeated_counts, allow_pickle=False) as two:
            require(set(one.files) == set(two.files), 'repeated count archive members differ')
            for k in one.files:
                equal_arrays(one[k], two[k], f'repeated count archive {k}')
    with tempfile.TemporaryDirectory(dir=scratch) as root:
        norm_again = normalize([repeat], Path(root) / 'normalized')
        repeated = pair_file(norm_again, stat)
        norm_digest = sha(norm)
        require(sha(repeated) == norm_digest, 'repeated normalized TSV differs')
        before, after = read_json(norm.with_suffix('.json')), read_json(repeated.with_suffix('.json'))
        for key in ('grid_checksum', 'scientific_config_hash', 'ranking_background', 'ranking_denominator', 'status_counts'):
            require(before[key] == after[key], f'repeated normalized sidecar mismatch: {key}')
    return {'passed': True, 'raw_tsv_sha256': raw_digest, 'normalized_tsv_sha256': norm_digest,
            'count_archive_bytes_equal': original_digest == repeat_digest, 'count_arrays_equal': True,
            'scientific_hashes_equal_across_directories': True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zarr', required=True, type=Path)
    parser.add_argument('--panel', required=True, type=Path)
    parser.add_argument('--results', required=True, type=Path, help='Root of tag-v1.3.2 and vnext-* result directories')
    parser.add_argument('--out', required=True, type=Path, help='Directory for JSON gate receipts')
    parser.add_argument('--scratch', type=Path, help='Scratch for one repeated normalized result at a time')
    parser.add_argument('--legacy-only', action='store_true', help='Run Gate 2a before the corrected runs are available')
    parser.add_argument('--stat', action='append', choices=STATS, help='Check one or more statistics; defaults to all')
    args = parser.parse_args()
    stats = args.stat or STATS
    if args.legacy_only:
        ref = Reference(args.zarr, args.panel)
        verdicts = {}
        tags = args.results / 'tag-v1.3.2'
        for stat in stats:
            try:
                tagged = tags / stat / 'CEU_YRI.tsv'
                legacy = pair_file(args.results / 'vnext-legacy' / stat, stat)
                verdicts[stat] = check_legacy(ref, stat, tagged, legacy, read_json(tags / f'{stat}.json'))
            except (ValueError, KeyError, OSError) as exc:
                verdicts[stat] = {'passed': False, 'error': str(exc)}
        passed = all(row['passed'] for row in verdicts.values())
        args.out.mkdir(exist_ok=True, parents=True)
        target = args.out / 'gate2a.json'
        tmp = target.with_suffix('.json.tmp')
        tmp.write_text(json.dumps({'passed': passed, 'statistics': verdicts}, indent=2, sort_keys=True) + '\n')
        tmp.replace(target)
        print(f"Gate 2a: {'PASS' if passed else 'FAIL'} ({len(verdicts)} statistics)")
        return int(not passed)
    sources = {stat: input_files(args.results, stat) for stat in stats}
    ref = Reference(args.zarr, args.panel)
    results = [verify_stat(args, ref, stat, sources[stat]) for stat in stats]
    return int(not all(results))


def input_files(results, stat):
    tagged = results / 'tag-v1.3.2' / stat / 'CEU_YRI.tsv'
    require(tagged.is_file(), f'Missing tagged output {tagged}')
    return [tagged, *(pair_file(results / tree / stat, stat) for tree in
                      ('vnext-legacy', 'vnext-raw', 'vnext-normalized', 'vnext-repeat'))]


def verify_stat(args, ref, stat, sources, reference=None, oracle_seconds=0.):
    t0 = time.perf_counter()
    tagged, legacy, raw, norm, repeat = sources
    record = {'statistic': stat, 'pair': list(POPS), 'assembly': 'GRCh37', 'chromosome': '2',
              'software': {'scikit_allel': allel.__version__, 'numpy': np.__version__, 'pandas': pd.__version__},
              'timestamp_utc': datetime.now(timezone.utc).isoformat(), 'panel_sha256': sha(args.panel)}
    try:
        tagged_run = read_json(args.results / 'tag-v1.3.2' / f'{stat}.json')
        record['gate_2a'] = check_legacy(ref, stat, tagged, legacy, tagged_run)
        record['corrected_direct_and_normalization'] = check_corrected(ref, stat, raw, norm, reference)
        record['repeat'] = check_repeat(stat, raw, norm, repeat, args.scratch)
        record['passed'] = True
    except (ValueError, KeyError, OSError) as exc:
        record.update(passed=False, error=str(exc))
    record['elapsed_seconds'] = time.perf_counter() - t0 + oracle_seconds
    args.out.mkdir(exist_ok=True, parents=True)
    target = args.out / f'{stat}.json'
    tmp = target.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(record, sort_keys=True, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    tmp.replace(target)
    print(f"{stat}: {'PASS' if record['passed'] else 'FAIL'} {record.get('error', '')}", flush=True)
    return record['passed']


if __name__ == '__main__':
    sys.exit(main())

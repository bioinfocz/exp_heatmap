"""Read vNext raw pair outputs and publish a single matched comparison."""

import csv
import hashlib
import re

import numpy as np

from .hit_decomposition import decompose as decompose_hits
from .hits import LEADER_LIMIT, MIN_WINDOW_SITES, PERCENTS, WINDOW_SIZE_BP, _keys, _lookup, compare, summarize
from .normalize import _chunks, _counts_path, _expected_markers, _paths, _read_shard
from .run_failure import report_failures
from .vnext_io import InputError, input_data, output_directory, run_provenance, scientific_hash, sha256_file, write_json
from .vnext_stats import STATUS_CODES

_COMMON_FIELDS = ('assembly', 'dataset', 'dataset_release', 'qc_policy', 'relatedness_policy', 'population_label_source')
_GRID_SETTINGS = {'grid_rule', 'threshold', 'mac', 'operator', 'frequency_source'}


def _chromosome(label):
    number = label.removeprefix('chr')
    if not number.isascii() or not number.isdigit() or not 1 <= int(number) <= 22:
        raise InputError(f'Expected an autosome (1-22 or chr1-chr22), got {label!r}')
    return int(number)


def _inputs(root, expected, statistic, a, b, context):
    """Match by sidecar labels, never by file number or a substring of a name."""
    shards = {}
    config = None
    for path in _paths(root):
        context.update(input_shard=str(path), chromosome=None)
        shard = _read_shard(path, context)
        m = shard.meta
        if (m['population_a'], m['population_b'], m['statistic']) != (a, b, statistic):
            continue
        if (m.get('schema_version') != '2' or m.get('output_stage') != 'raw' or len(shard.grids) != 1
                or not isinstance(m.get('chromosome'), str) or not m.get('manifest_checksum')
                or not m.get('population_counts') or not m['population_counts'].get('sha256')):
            raise InputError(f'Expected raw vNext compute output with population counts: {path}')
        chrom = _chromosome(m['chromosome'])
        if chrom in shards:
            raise InputError(f'Duplicate chromosome {chrom} for {a} / {b} in {root}')
        if not {'population_a', 'population_b', 'REF', 'ALT'}.issubset(shard.columns):
            raise InputError(f'Missing allele or population columns in {path}')
        if config is None:
            config = m
        for key in ('assembly', 'dataset', 'dataset_release', 'manifest_checksum', 'population_sizes', 'grid_rule',
                    'scientific_config_hash', 'settings', 'population_sample_checksums', 'grid_provenance'):
            if config.get(key) != m.get(key):
                raise InputError(f'Inconsistent {key} across input chromosomes in {root}')
        if config.get('software_versions', {}).get('exp_heatmap') != m.get('software_versions', {}).get('exp_heatmap'):
            raise InputError(f'Inconsistent exp_heatmap versions across input chromosomes in {root}')
        shards[chrom] = shard
    if not shards:
        raise InputError(f'No raw {statistic} results for ordered pair {a} / {b} in {root}')
    if set(shards) != expected:
        raise InputError(f'Chromosome coverage differs in {root}: missing {sorted(expected - shards.keys())}, '
                         f'unexpected {sorted(shards.keys() - expected)}')
    return config, shards


def _digest(value):
    return isinstance(value, str) and re.fullmatch('[0-9a-f]{64}', value) is not None


def _validate_source(shard):
    """Reconcile the raw TSV header, settings and grid declarations before reading data."""
    path, m = shard.path, shard.meta
    # pandas silently renames duplicate columns, potentially hiding a second score.
    with path.open(encoding='utf-8', newline='') as stream:
        header = next(csv.reader(stream, delimiter='\t'), [])
    if len(set(header)) != len(header):
        raise InputError(f'Duplicate column in {path}')
    grid = shard.grids[m['chromosome']]
    if grid != m.get('grid_checksum') or grid != m['population_counts'].get('grid_checksum'):
        raise InputError(f'Conflicting grid checksums for {path}')
    settings = m.get('settings', {})
    if settings.get('statistic') != m['statistic'] or settings.get('grid_rule') != m.get('grid_rule'):
        raise InputError(f'Inconsistent statistic or grid rule in {path}')
    # Reconstruct the vNext compute identity, independent of paths and timestamps.
    identity = {k: m.get(k) for k in ('dataset', 'dataset_release', 'individual_manifest_version',
                'manifest_checksum', 'qc_policy', 'relatedness_policy', 'population_label_source')}
    backend = m.get('software_versions', {}).get('scikit_allel')
    expected = scientific_hash(dict(identity, assembly=m['assembly'], backend=backend, settings=settings))
    if not backend or expected != m['scientific_config_hash']:
        raise InputError(f'Scientific configuration checksum mismatch in {path}')
    if m.get('status_codes') != STATUS_CODES:
        raise InputError(f'Unknown status code definitions in {path}')
    sizes = m.get('population_sizes')
    if not isinstance(sizes, dict) or any(type(sizes.get(p)) is not int or sizes[p] < 1
                                          for p in (m['population_a'], m['population_b'])):
        raise InputError(f'Missing or invalid pair population sizes in {path}')
    checksums = m.get('input_checksums')
    digest = checksums.get('selected_genotypes') if isinstance(checksums, dict) else None
    if not _digest(digest):
        raise InputError(f'Missing or invalid selected_genotypes checksum in {path}')
    samples = m.get('population_sample_checksums')
    if samples is not None and (not isinstance(samples, dict) or set(samples) != set(sizes)
                                or not all(_digest(v) for v in samples.values())):
        raise InputError(f'Invalid population_sample_checksums in {path}')
    grid = m.get('grid_provenance')
    if grid is not None:
        if not isinstance(grid, dict) or not _digest(grid.get('defining_manifest_checksum')):
            raise InputError(f'Invalid grid_provenance in {path}')
        pops = grid.get('defining_populations')
        if (not isinstance(pops, list) or not pops or not all(isinstance(p, str) and p for p in pops)
                or sorted(set(pops)) != pops):
            raise InputError(f'Expected sorted, distinct defining_populations in {path}')
        if grid['defining_manifest_checksum'] == m['manifest_checksum'] and pops != sorted(sizes):
            raise InputError(f'Grid populations disagree with the sample manifest in {path}')
    if m['statistic'] == 'delta_daf':
        ancestry = m.get('ancestral_provenance')
        if ('pair_polymorphic' not in shard.columns or not isinstance(ancestry, dict)
                or not _digest(ancestry.get('sha256')) or ancestry['sha256'] != checksums.get('ancestral_source')
                or not _digest(ancestry.get('orientation_sha256'))):
            raise InputError(f'Missing pair_polymorphic or invalid ancestral provenance in {path}')


def _check_arms(left, right, allow_panel_change, context):
    """Distinguish marker selection from a change of samples, source calls or methods."""
    a, b = left[0], right[0]
    for key in _COMMON_FIELDS:
        if a.get(key) != b.get(key):
            raise InputError(f'Incompatible {key} across comparison inputs')
    changed = a['manifest_checksum'] != b['manifest_checksum']
    if changed and not allow_panel_change:
        raise InputError('Different sample manifests. Confirm an intentional change with --allow-panel-change.')
    if not changed and a.get('population_sizes') != b.get('population_sizes'):
        raise InputError('Population sizes disagree for the same sample manifest')

    differences = set()
    for chrom, first in left[1].items():
        second = right[1][chrom]
        for shard in (first, second):
            context.update(input_shard=str(shard.path), chromosome=str(chrom))
            with input_data(shard.path):
                _validate_source(shard)
        x, y = first.meta['input_checksums'], second.meta['input_checksums']
        # compute hashes all selected genotypes before marker filtering.
        if not changed and x['selected_genotypes'] != y['selected_genotypes']:
            raise InputError(f'Different genotypes for the same panel on chromosome {chrom}. '
                             'Check the prepared input and sample order.')
        if x.get('prepared_vcf') != y.get('prepared_vcf'):
            differences.add('prepared_vcf')
        if x.get('ancestral_source') != y.get('ancestral_source'):
            differences.add('ancestral_source')
        for name in ('exp_heatmap', 'scikit_allel'):
            if first.meta['software_versions'].get(name) != second.meta['software_versions'].get(name):
                differences.add(name)
    context.update(input_shard=None, chromosome=None)
    for name in (a['settings'].keys() | b['settings'].keys()) - _GRID_SETTINGS:
        if a['settings'].get(name) != b['settings'].get(name):
            differences.add(name)
    return changed, sorted(differences)


def _grid_comparison(left, right):
    """Keep the defining population set, focal samples and actual SNPs distinct."""
    a, b = left[0], right[0]
    pair = a['population_a'], a['population_b']
    if all(m.get('population_sample_checksums') for m in (a, b)):
        focal = any(a['population_sample_checksums'][p] != b['population_sample_checksums'][p] for p in pair)
    else:
        focal = None
    if a['manifest_checksum'] == b['manifest_checksum']:
        if focal:
            raise InputError('Focal samples disagree for the same sample manifest')
        focal = False
    elif any(a['population_sizes'][p] != b['population_sizes'][p] for p in pair):
        focal = True
    ga, gb = a.get('grid_provenance'), b.get('grid_provenance')
    return dict(
        focal_samples_changed=focal,
        defining_panel_changed=ga != gb if ga and gb else None,
        grid_rule_changed=any(a['settings'].get(k) != b['settings'].get(k) for k in _GRID_SETTINGS),
        different_grid_checksums=[ch for ch in sorted(left[1])
                                  if left[1][ch].meta['grid_checksum'] != right[1][ch].meta['grid_checksum']],
    )


def _daf_expected(shard, n, checksums):
    """Reconstruct signed DAF_A minus DAF_B independently of the raw TSV."""
    m = shard.meta
    source = _counts_path(m['population_counts'], shard.path.parent, checksums)
    with np.load(source, allow_pickle=False) as archive:
        if not {'populations', 'AC', 'AN', 'ancestral_orientation'} <= set(archive.files):
            raise InputError(f'Missing allele counts or ancestral orientation in {source}')
        pops = archive['populations'].tolist()
        if (not isinstance(pops, list) or not all(isinstance(p, str) for p in pops)
                or sorted(pops) != sorted(m['population_sizes'])):
            raise InputError(f'Population labels disagree with sidecar in {source}')
        i, j = (pops.index(m[k]) for k in ('population_a', 'population_b'))
        orientation = archive['ancestral_orientation']
        if (orientation.shape != (n,) or orientation.dtype != np.int8 or not np.isin(orientation, [0, 1, -1]).all()
                or hashlib.sha256(orientation).hexdigest() != m['ancestral_provenance']['orientation_sha256']):
            raise InputError(f'Invalid ancestral orientation in {source}')
        pair = []
        for field in ('AC', 'AN'):
            values = archive[field]
            if values.shape != (n, len(pops)) or values.dtype.kind not in 'iu':
                raise InputError(f'Invalid {field} in {source}')
            pair.append(values[:, [i, j]])
            del values
    ac, an = pair
    if (an < 0).any() or (an > np.iinfo(np.int32).max).any() or (ac < 0).any() or (ac > an).any():
        raise InputError(f'Invalid allele counts in {source}')
    minimum = m['settings'].get('min_haplotypes')
    if type(minimum) is not int or minimum < 1:
        raise InputError(f'Invalid min_haplotypes in {shard.path}')
    # Subtract exact integers before dividing so equal frequencies keep their ties.
    n_a, n_b = an.T.astype(np.int64)
    numerator = (ac[:, 0].astype(np.int64) * n_b - ac[:, 1].astype(np.int64) * n_a) * orientation
    usable = (n_a >= max(2, minimum)) & (n_b >= max(2, minimum))
    expected = np.divide(numerator, n_a * n_b, where=usable, out=np.full(n, np.nan))
    poly = (ac > 0).any(axis=1) & (ac < an).any(axis=1)
    return poly, orientation, expected


def _orientation_index(pos, ref, alt, orientation):
    keys = _keys(pos, ref, alt)
    if (pos[1:] == pos[:-1]).any():
        order = np.argsort(keys, kind='stable')
        return keys[order], orientation[order]
    return keys, orientation


def _check_polarization(first, second, left, right):
    """Compare calls only at matching SNPs. Whole-array hashes depend on the grid."""
    changed = {}
    for chrom, (keys, orientation) in first.items():
        other, calls = second[chrom]
        found, index = _lookup(keys, other)
        count = int(np.count_nonzero(orientation[found] != calls[index[found]]))
        if count:
            if (left[chrom].meta['input_checksums']['ancestral_source'] ==
                    right[chrom].meta['input_checksums']['ancestral_source']):
                raise InputError(f'Conflicting ancestral orientation for the same source on chromosome {chrom}')
            changed[str(chrom)] = count
    return changed


def _read_block(shard):
    """Check each row against the counts archive before using its raw score."""
    path, meta = shard.path, shard.meta
    stat = meta['statistic']
    checksums = {}
    markers = _expected_markers(shard, {}, checksums)
    pos, ref, alt = (markers[k] for k in ('variant_pos', 'REF', 'ALT'))
    n = len(pos)
    if stat == 'delta_daf':
        poly, orientation, expected_daf = _daf_expected(shard, n, checksums)
        markers['pair_polymorphic'] = poly
    if n != meta.get('row_count') or n != meta.get('grid_marker_count'):
        raise InputError(f'Marker count disagrees with sidecar in {path}')
    scores, status = np.empty(n, dtype='f8'), np.empty(n, dtype='u1')
    start = 0
    with _chunks(shard) as chunks:
        for frame in chunks:
            stop = start + len(frame)
            for col in ('CHROM', 'population_a', 'population_b'):
                expected = meta['chromosome' if col == 'CHROM' else col]
                if not frame[col].eq(expected).all():
                    raise InputError(f'{col} disagrees with sidecar in {path}')
            for col, values in markers.items():
                if col == 'pair_polymorphic':
                    if not frame[col].isin([0, 1, '0', '1']).all():
                        raise InputError(f'Invalid pair_polymorphic in {path}')
                    frame[col] = frame[col].astype('u1')
                observed = frame[col].to_numpy(dtype='S' if col in ('REF', 'ALT') else None)
                if not np.array_equal(observed, values[start:stop]):
                    raise InputError(f'{col} disagrees with marker grid in {path}')
            codes = frame['status_code'].to_numpy()
            if len(codes) and (codes.min() < 0 or codes.max() >= len(STATUS_CODES)):
                raise InputError(f'Unknown status_code in {path}')
            values = frame[stat].to_numpy()
            if not np.where(codes == STATUS_CODES['ok'], np.isfinite(values), np.isnan(values)).all():
                raise InputError(f'Score disagrees with status_code in {path}. '
                                 'Expected finite scores for ok rows and NaN otherwise.')
            scores[start:stop] = values
            status[start:stop] = codes
            start = stop
    if start != n:
        raise InputError(f'Incomplete marker grid in {path}')
    observed = np.bincount(status, minlength=len(STATUS_CODES))
    if meta.get('status_counts') != {k: int(observed[v]) for k, v in STATUS_CODES.items()}:
        raise InputError(f'status_counts disagree with {path}')
    if stat == 'delta_daf':
        # Unknown ancestry always masks a site, but other masks are possible too.
        if ((orientation == 0) & (status != STATUS_CODES['masked'])).any():
            raise InputError(f'Ancestral masking disagrees with status_code in {path}')
        ok = status == STATUS_CODES['ok']
        if not np.array_equal(scores[ok], expected_daf[ok]):
            raise InputError(f'delta_daf disagrees with allele counts or ancestral orientation in {path}')
        return (pos, ref, alt, scores, status, poly), _orientation_index(pos, ref, alt, orientation)
    return (pos, ref, alt, scores, status), None


def _arm(config, shards, context, decompose):
    blocks, evidence, orientations = {}, {}, {}
    for chrom, shard in sorted(shards.items()):
        context.update(input_shard=str(shard.path), chromosome=str(chrom))
        with input_data(shard.path):
            blocks[chrom], calls = _read_block(shard)
            if calls is not None:
                orientations[chrom] = calls
        checksums = shard.meta['input_checksums']
        evidence[str(chrom)] = dict(grid_checksum=shard.meta['grid_checksum'],
                                    input_checksums={k: checksums[k] for k in ('selected_genotypes', 'prepared_vcf', 'ancestral_source')
                                                     if k in checksums},
                                    counts_sha256=shard.meta['population_counts']['sha256'],
                                    software_versions=shard.meta['software_versions'],
                                    raw_sha256=sha256_file(shard.path),
                                    sidecar_sha256=sha256_file(shard.path.with_suffix('.json')),
                                    status_counts=shard.meta['status_counts'])
        if config['statistic'] == 'delta_daf':
            evidence[str(chrom)]['ancestral_provenance'] = shard.meta['ancestral_provenance']
    context.update(input_shard=None, chromosome=None)
    record = {k: config.get(k) for k in (*_COMMON_FIELDS, 'individual_manifest_version', 'manifest_checksum',
                                        'scientific_config_hash', 'settings', 'population_sizes')}
    record['inputs'] = evidence
    if decompose:
        record['grid_provenance'] = config.get('grid_provenance')
        samples = config.get('population_sample_checksums')
        pair = config['population_a'], config['population_b']
        record['focal_sample_checksums'] = {p: samples[p] for p in pair} if samples else None
        return blocks, record, orientations
    summary = summarize(blocks, config['statistic'], assembly=config['assembly'],
                        population_a=config['population_a'], population_b=config['population_b'])
    return summary, record, orientations


def _table(path, rows, columns=None):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns or list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def comparison_report(primary, sensitivity, output, *, statistic, population_a, population_b,
                      chromosomes=None, allow_panel_change=False, decompose=False, command=None):
    """Compare one ordered pair in two vNext raw outputs and atomically publish the results."""
    with report_failures(output, 'compare-hits', command, statistic=statistic) as context, output_directory(output) as stage:
        requested = list(range(1, 23)) if chromosomes is None else list(chromosomes)
        expected = {_chromosome(str(label)) for label in requested}
        if not expected or len(expected) != len(requested):
            raise InputError('Supply distinct background chromosomes')
        pair = population_a, population_b
        left, right = [_inputs(path, expected, statistic, *pair, context) for path in (primary, sensitivity)]
        context.update(input_shard=None, chromosome=None, pair=pair, statistic=statistic)
        changed, differences = _check_arms(left, right, allow_panel_change, context)

        labels = dict(population_a=population_a, population_b=population_b)
        grid = _grid_comparison(left, right) if decompose else None
        ref, ref_meta, first = _arm(*left, context, decompose)
        alt, alt_meta, second = _arm(*right, context, decompose)
        changed_calls = _check_polarization(first, second, left[1], right[1])
        if changed_calls:
            differences = sorted(set(differences) | {'ancestral_orientation'})
        del first, second
        if decompose:
            detail = decompose_hits(ref, alt, statistic, assembly=left[0]['assembly'], **labels)
            ref, alt, results = detail.primary, detail.sensitivity, detail.comparison
        else:
            results = compare(ref, alt)
        for summary, meta in [(ref, ref_meta), (alt, alt_meta)]:
            meta.update(eligible_sites=summary.eligible_sites, eligible_windows=summary.eligible_windows,
                        preview_splits_tie={t: any(r['tie_truncated'] for r in summary.leaders if r['tail'] == t)
                                            for t in summary.tails})
        _table(stage / 'comparison.tsv', [dict(labels, **row) for row in results])
        for table in ('cutoffs', 'leaders'):
            rows = [dict(labels, arm=arm, **row) for arm, summary in [('primary', ref), ('sensitivity', alt)]
                    for row in getattr(summary, table)]
            if decompose and table == 'cutoffs':
                rows.extend(dict(labels, **row) for row in detail.cutoffs)
            # With no eligible sites there are still cutoff and comparison rows, but no leaders.
            columns = None if rows else ('population_a', 'population_b', 'arm', 'statistic', 'tail', 'order',
                                         'rank', 'tie_count', 'tie_truncated', 'chromosome', 'pos', 'ref', 'alt',
                                         'raw_value', 'rank_score', 'z_score', 'raw_gap', 'z_gap', 'in_top_1_pct', 'in_top_5_pct')
            _table(stage / f'{table}.tsv', rows, columns)
        report = dict(labels, statistic=statistic, assembly=ref.assembly, chromosomes=ref.chromosomes,
                      primary=ref_meta, sensitivity=alt_meta, panel_changed=changed, percents=PERCENTS,
                      non_grid_differences=differences,
                      window_size_bp=WINDOW_SIZE_BP, min_window_sites=MIN_WINDOW_SITES,
                      leader_limit_per_tail=LEADER_LIMIT, files={f.name: sha256_file(f) for f in stage.glob('*.tsv')},
                      software_versions=run_provenance(command)['software_versions'])
        if statistic == 'delta_daf':
            report['changed_ancestral_calls'] = changed_calls
        if decompose:
            reduced = sorted({r['unit'] for r in results if r['chromosome'] == 'all'
                              and r['shared_eligible'] < r['primary_eligible']})
            report.update(decomposition_version=1, grid_comparison=grid, restricted_primary_support=reduced,
                          site_stages=['primary', 'A0', 'B', 'K', 'sensitivity'],
                          window_stages=['primary', 'A0', 'B', 'B2', 'sensitivity'])
        write_json(stage / 'report.json', report)
        return report

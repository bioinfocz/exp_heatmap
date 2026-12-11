"""Measure shared counts, threaded scans and verified read caching on the validated CEU/YRI chr2 grid."""

import argparse
from collections import Counter
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import time
from unittest.mock import patch

import allel
import numpy as np

from exp_heatmap.component_store import ComponentStore
from exp_heatmap.vnext_io import sha256_file, write_json
from step3_component_benchmark import INTERVAL, REFERENCE, STATS, disk_usage, measure_phase


def payloads(directory):
    """List portable numeric files only. Volumes on macOS may add AppleDouble entries."""
    return {str(p.relative_to(directory)): p for p in sorted(directory.rglob('*.npz'))
            if p.is_file() and not any(part.startswith('.') for part in p.relative_to(directory).parts)}


def check_shared_payloads(directory):
    catalog, populations = [], []
    for key, path in payloads(directory).items():
        with np.load(path, allow_pickle=False) as archive:
            names = {field.lower() for field in archive.files}
        if {'ac', 'an'} <= names:
            populations.append(key)
        if {'pos', 'ref', 'alt'} <= names:
            catalog.append(key)
        if {'xpehh', 'xpnsl'} & names:
            raise ValueError(f'Unexpected integration in the shared count store: {key}')
    if len(catalog) != 1 or len(populations) != 2:
        raise ValueError('Expected one shared marker catalog and one count archive for each of CEU and YRI')
    return {'marker_catalog': catalog[0], 'population_counts': populations}


def compare_arm_payloads(serial, parallel):
    left, right = payloads(serial), payloads(parallel)
    if left.keys() != right.keys() or not left:
        raise ValueError('Serial and parallel builds have different or empty payload inventories')
    audit = {}
    for key in left:
        file_hashes = [sha256_file(p) for p in (left[key], right[key])]
        members = {}
        with np.load(left[key], allow_pickle=False) as one, np.load(right[key], allow_pickle=False) as many:
            if set(one.files) != set(many.files):
                raise ValueError(f'Archive members differ in {key}')
            arm_fields = {field.lower() for field in one.files}
            if {'ac', 'an', 'usable_haps'} & arm_fields or {'pos', 'ref', 'alt'} <= arm_fields:
                raise ValueError(f'The arm contains a copy of the shared count or marker catalog: {key}')
            for field in sorted(one.files):
                a = np.ascontiguousarray(one[field])
                b = np.ascontiguousarray(many[field])
                if a.shape != b.shape or a.dtype != b.dtype or not np.array_equal(a.view(np.uint8), b.view(np.uint8)):
                    raise ValueError(f'Serial/parallel array mismatch: {key}/{field}')
                members[field] = {'shape': list(a.shape), 'dtype': a.dtype.str, 'sha256': hashlib.sha256(a).hexdigest()}
        audit[key] = {'serial_file_sha256': file_hashes[0], 'parallel_file_sha256': file_hashes[1],
                      'identical_zip_bytes': file_hashes[0] == file_hashes[1], 'matching_members': members}
    return audit


@contextmanager
def count_archive_opens():
    """Count calls that open NPZ payloads, excluding the initial catalog/index open."""
    counts = Counter()
    from exp_heatmap import component_store
    read = component_store._read_verified

    def counted(path, expected, fields):
        counts[path.name] += 1
        return read(path, expected, fields)

    with patch.object(component_store, '_read_verified', counted):
        yield counts


def read_sweep(arm, counts, grid_pin, count_pin, capacity, repeats):
    start = time.perf_counter()
    store = ComponentStore(arm, grid_pin, counts_path=counts, expected_count_grid_checksum=count_pin,
                           cache_populations=capacity)
    open_seconds = time.perf_counter() - start
    sweeps = []
    for run in range(repeats):
        stats = {}
        for stat in STATS:
            with count_archive_opens() as opens:
                start = time.perf_counter()
                pair = store.pair(stat, 'CEU', 'YRI')
                elapsed = time.perf_counter() - start
            # Time just the verified read and reconstruction. Hash every output afterward.
            digest = hashlib.sha256(np.ascontiguousarray(pair.values))
            digest.update(np.ascontiguousarray(pair.status_code))
            stats[stat] = {'seconds': elapsed, 'npz_opens': dict(opens), 'rows': len(pair.values),
                           'ok_rows': int(np.count_nonzero(pair.status_code == 0)),
                           'values_and_status_sha256': digest.hexdigest()}
            del pair
        sweeps.append({'sweep': run + 1, 'seconds': sum(s['seconds'] for s in stats.values()),
                       'opens': sum(sum(s['npz_opens'].values()) for s in stats.values()), 'statistics': stats})
    return {'cache_populations': capacity, 'catalog_open_verify_seconds': open_seconds, 'sweeps': sweeps}


def check_read_results(disabled, enabled):
    expected = disabled['sweeps'][0]['statistics']
    for mode in (disabled, enabled):
        for sweep in mode['sweeps']:
            for stat, entry in sweep['statistics'].items():
                if entry['values_and_status_sha256'] != expected[stat]['values_and_status_sha256']:
                    raise ValueError(f'Cached or repeated read produced different {stat} output')
    if any(s['opens'] for s in enabled['sweeps'][1:]):
        raise ValueError('Warmed two-population cache reopened a population archive')
    if not all(s['opens'] for s in disabled['sweeps']) or not enabled['sweeps'][0]['opens']:
        raise ValueError('Archive-open instrumentation did not observe the expected reads')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('zarr', type=Path)
    parser.add_argument('panel', type=Path)
    parser.add_argument('frozen_grid', type=Path, help='external, validated chr2 haplotype grid directory')
    parser.add_argument('work', type=Path, help='new or empty directory for the three builds')
    parser.add_argument('receipt', type=Path, help='fresh receipt outside the measured workspace')
    parser.add_argument('--workers', type=int, choices=(2, 3, 4), default=4, help='parallel worker count to compare to one worker')
    parser.add_argument('--read-runs', type=int, default=3, help='complete CEU/YRI sweeps per cache mode')
    args = parser.parse_args()
    if args.read_runs < 2:
        parser.error('need at least two sweeps to measure a warm reader')
    work, receipt = args.work.resolve(), args.receipt.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()) or receipt.is_relative_to(work) or receipt.exists():
        parser.error('supply an empty work directory and a fresh receipt outside it')
    refs = json.loads(REFERENCE.read_text())['statistics']
    hap_pin, count_pin = refs['xpehh']['grid_checksum'], refs['hudson_fst']['grid_checksum']
    if hap_pin != refs['xpnsl']['grid_checksum']:
        raise ValueError('XP-EHH and XP-nSL reference grids differ')
    prefix = [sys.executable, '-m', 'exp_heatmap.component_store']
    counts, serial, parallel = (work / name for name in ('counts', 'serial', 'parallel'))
    report = {'passed': False, 'grid_checksum': hap_pin, 'full_marker_checksum': count_pin,
              'frozen_descriptor_sha256': sha256_file(args.frozen_grid / 'grid.json'),
              'panel_sha256': sha256_file(args.panel), 'reference_sha256': sha256_file(REFERENCE),
              'benchmark_script_sha256': sha256_file(__file__),
              'component_store_module_sha256': sha256_file(REFERENCE.parents[2] / 'src/exp_heatmap/component_store.py'),
              'runtime': {'platform': platform.platform(), 'python': platform.python_version(),
                          'numpy': np.__version__, 'scikit_allel': allel.__version__},
              'parallel_workers': args.workers, 'disk_sample_interval_seconds': INTERVAL,
              'method': 'Build shared counts, independently reproduce the external frozen grid, then build each arm, serial first. '
                        'Build timings include separate Python process startup, input verification and compression. '
                        'Filesystem cache was left in place. Peak disk samples include every earlier build retained in '
                        'the work directory. The supplied reference grid, source genotypes and receipt are outside it. '
                        'Sweep one starts with an empty reader cache. Each subsequent sweep reuses the same reader. '
                        'NPZ opens count application-level archive reads, independent of OS page-cache residency.',
              'phases': {}}
    start = time.perf_counter()
    try:
        def build(name, cmd):
            measured, _ = measure_phase(work, lambda: subprocess.run([*prefix, *cmd], check=True))
            report['phases'][name] = measured
            print(f"{name} completed in {measured['wall_seconds']:.2f} s", flush=True)
        build('shared_counts', ['build-counts', args.zarr, args.panel, counts, '--assembly', 'GRCh37',
                                '--dataset', '1000 Genomes Project Phase 3', '--dataset-release', '20130502, integrated v5b'])
        frozen = work / 'frozen-from-counts'
        build('grid_from_counts', ['freeze-count-grid', counts, frozen, '--assembly', 'GRCh37',
                                   '--rule', 'uniform_maf', '--threshold', '0.05'])
        descriptor = json.loads((frozen / 'grid.json').read_text())
        external = json.loads((args.frozen_grid / 'grid.json').read_text())
        if descriptor != external or descriptor['grid_checksum'] != hap_pin:
            raise ValueError('Grid reproduced from shared counts differs from the external validation grid')
        if sha256_file(frozen / 'markers.npz') != sha256_file(args.frozen_grid / 'markers.npz'):
            raise ValueError('Rebuilt frozen marker archive differs from the external validation grid')
        report['grid_from_counts_sha256'] = hap_pin
        for dest, workers in ((serial, 1), (parallel, args.workers)):
            build(dest.name, ['build-arm', args.zarr, args.panel, dest, '--counts', counts, '--grid', args.frozen_grid,
                              '--grid-sha256', hap_pin, '--arm', 'uniform-maf-005', '--assembly', 'GRCh37',
                              '--workers', str(workers)])
        report['source_sha256'] = {name: sha256_file(REFERENCE.parents[2] / name) for name in (
            'src/exp_heatmap/component_store.py', 'src/exp_heatmap/component_records.py',
            'src/exp_heatmap/vnext_inputs.py', 'scripts/validation/step3_layout_benchmark.py')}
        report['shared_payloads'] = check_shared_payloads(counts)
        report['arm_payloads'] = compare_arm_payloads(serial, parallel)
        report['serial_over_parallel_wall_time'] = (report['phases']['serial']['wall_seconds'] /
                                                    report['phases']['parallel']['wall_seconds'])
        report['storage'] = {p.name: disk_usage(p) for p in (counts, serial, parallel)}
        report['one_arm_with_shared_counts'] = {
            field: report['storage']['counts'][field] + report['storage']['parallel'][field]
            for field in report['storage']['counts']}
        report['file_checksums'] = {'counts_index': sha256_file(counts / 'counts.json'),
                                    'serial_arm_index': sha256_file(serial / 'store.json'),
                                    'parallel_arm_index': sha256_file(parallel / 'store.json')}
        report['reads'] = {name: read_sweep(parallel, counts, hap_pin, count_pin, capacity, args.read_runs)
                           for name, capacity in (('uncached', 0), ('cached', 2))}
        check_read_results(report['reads']['uncached'], report['reads']['cached'])
        report['passed'] = True
    except Exception as exc:
        report['error'] = str(exc)
        raise
    finally:
        report['wall_seconds'] = time.perf_counter() - start
        write_json(receipt, report)
    print(f'Benchmark passed. Receipt saved to {receipt}', flush=True)


if __name__ == '__main__':
    main()

"""Measure the local chr2 fixed-grid prototype. Run with PYTHONPATH=src."""

import argparse
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import threading
import time

import allel
import numpy as np
import zarr

from exp_heatmap.component_store import ComponentStore, chromosome_rank_tails
from exp_heatmap.vnext_io import sha256_file, write_json


REFERENCE = Path(__file__).resolve().parents[2] / 'docs/validation/step2-audit-rerun.json'
STATS = ('xpehh', 'xpnsl', 'hudson_fst')
INTERVAL = 0.02


def disk_usage(root):
    logical = allocated = directory_blocks = 0
    for directory, _, filenames in os.walk(root):
        try:
            directory_blocks += os.stat(directory).st_blocks * 512
        except FileNotFoundError:  # an atomic publish moved the staging directory
            continue
        for name in filenames:
            try:
                info = (Path(directory) / name).stat()
            except FileNotFoundError:
                continue
            logical += info.st_size
            allocated += info.st_blocks * 512
    return {'file_bytes': logical, 'allocated_file_bytes': allocated, 'allocated_directory_bytes': directory_blocks,
            'total_allocated_bytes': allocated + directory_blocks}


def measure_phase(root, action):
    stop = threading.Event()
    peak = disk_usage(root)
    samples = 1

    def sample():
        nonlocal samples
        current = disk_usage(root)
        for field in peak:
            peak[field] = max(peak[field], current[field])
        samples += 1

    def monitor():
        while not stop.wait(INTERVAL):
            sample()

    thread = threading.Thread(target=monitor)
    thread.start()
    start = time.perf_counter()
    try:
        result = action()
        elapsed = time.perf_counter() - start
    finally:
        stop.set()
        thread.join()
    sample()
    return {'wall_seconds': elapsed, 'peak_observed': peak, 'disk_samples': samples,
            'ending': disk_usage(root)}, result


def read_pairs(store_path, pinned, repeats):
    records = []
    for number in range(1, repeats + 1):
        start = time.perf_counter()
        store = ComponentStore(store_path, pinned)
        entry = {'run': number, 'open_verify_catalog_seconds': time.perf_counter() - start, 'statistics': {}}
        for stat in STATS:
            start = time.perf_counter()
            pair = store.pair(stat, 'CEU', 'YRI')
            after_read = time.perf_counter()
            tails = chromosome_rank_tails(pair)
            after_ranks = time.perf_counter()
            entry['statistics'][stat] = {'read_verify_reconstruct_seconds': after_read - start,
                                         'fit_and_score_both_tails_seconds': after_ranks - after_read,
                                         'rows': len(pair.values), 'ok_rows': int((pair.status_code == 0).sum())}
            del pair, tails
        records.append(entry)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('zarr', type=Path)
    parser.add_argument('panel', type=Path)
    parser.add_argument('work', type=Path, help='new or empty folder on the measured filesystem')
    parser.add_argument('receipt', type=Path, help='outside the measured workspace')
    parser.add_argument('--read-runs', type=int, default=3)
    args = parser.parse_args()
    if args.read_runs < 1:
        parser.error('need at least one read')
    root = args.work.absolute()
    root.mkdir(exist_ok=True, parents=True)
    if any(root.iterdir()) or args.receipt.resolve().is_relative_to(root.resolve()) or args.receipt.exists():
        parser.error('give an empty working directory and a fresh receipt outside it')
    refs = json.loads(REFERENCE.read_text())['statistics']
    grid_pin = refs['xpehh']['grid_checksum']
    if grid_pin != refs['xpnsl']['grid_checksum']:
        raise ValueError('Expected a common haplotype grid in the pairwise reference')
    prefix = [sys.executable, '-m', 'exp_heatmap.component_store']
    common = [args.zarr, args.panel]
    grid, dest = root / 'frozen-grid', root / 'store'
    phases = {}
    def run(*cmd):
        return subprocess.run([*prefix, *cmd], check=True, stdout=subprocess.PIPE, text=True).stdout.strip()
    phases['freeze_grid'], actual = measure_phase(root, lambda: run('freeze-grid', *common, grid, '--assembly', 'GRCh37'))
    if actual != grid_pin:
        raise ValueError('Frozen grid differs from the validated pairwise reference')
    print(f"Frozen grid verified in {phases['freeze_grid']['wall_seconds']:.2f} s", flush=True)
    phases['build_store'], _ = measure_phase(root, lambda: run('build', *common, dest, '--assembly', 'GRCh37',
                                                                '--grid', grid, '--grid-sha256', grid_pin))
    print(f"Component store built in {phases['build_store']['wall_seconds']:.2f} s", flush=True)
    phases['read_pairs'], reads = measure_phase(root, lambda: read_pairs(dest, grid_pin, args.read_runs))
    index = json.loads((dest / 'store.json').read_text())
    if index['count_grid_checksum'] != refs['hudson_fst']['grid_checksum']:
        raise ValueError('Full count grid differs from the validated FST reference')
    files = {str(f.relative_to(root)): {'bytes': f.stat().st_size, 'allocated_bytes': f.stat().st_blocks * 512,
                                        'sha256': sha256_file(f)} for f in sorted(root.glob('*/*')) if f.is_file()}
    write_json(args.receipt, {
        'description': '1000 Genomes Phase 3 chr2, GRCh37, CEU/YRI. Separate processes for freeze and build.',
        'runtime': {'platform': platform.platform(), 'machine': platform.machine(), 'python': platform.python_version(),
                    'numpy': np.__version__, 'scikit_allel': allel.__version__, 'zarr': zarr.__version__,
                    'logical_cpus': os.cpu_count(), 'scanner': 'one population and direction at a time'},
        'disk_method': 'Sampled the entire initially empty work directory including hidden atomic staging folders. '
                       'Logical bytes sum file lengths. Allocated bytes use st_blocks * 512 for files and directories. '
                       'The frozen grid stays on disk during build and reads. Existing input files and reference tables '
                       'reside outside this workspace. The gate reads its references separately. OS cache was not flushed.',
        'sample_interval_seconds': INTERVAL, 'compression': 'NumPy NPZ, ZIP DEFLATE, float64 and source integer counts',
        'benchmark_script_sha256': sha256_file(__file__),
        'prototype_sha256': sha256_file(REFERENCE.parents[2] / 'src/exp_heatmap/component_store.py'),
        'filesystem_block_bytes': os.statvfs(root).f_frsize,
        'reference_receipt_sha256': sha256_file(REFERENCE), 'external_panel_sha256': sha256_file(args.panel),
        'prepared_genotype_sha256': index['genotype_checksum'], 'selected_manifest_sha256': index['manifest_checksum'],
        'frozen_grid_sha256': grid_pin, 'full_marker_sha256': index['count_grid_checksum'],
        'store': disk_usage(dest), 'external_frozen_grid': disk_usage(grid), 'work_total': disk_usage(root),
        'files': files, 'phases': phases, 'reads': reads,
    })
    print(f'Benchmark receipt written to {args.receipt}', flush=True)


if __name__ == '__main__':
    main()

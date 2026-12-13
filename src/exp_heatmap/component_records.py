"""Read versioned component-store metadata and its checksummed, lossless arrays."""

import hashlib
from io import BytesIO
import json
from pathlib import Path
import re

import numpy as np

from .vnext_io import InputError, input_data, validate_label
from .vnext_stats import STATUS_CODES


GRID_FORMAT = 'ExP-frozen-grid-v1'
STORE_FORMAT = 'ExP-components-v1'
COUNT_FORMAT = 'ExP-population-counts-v1'
ARM_FORMAT = 'ExP-haplotype-arm-v2'
HAP_STATS = ('xpehh', 'xpnsl')


def _hash(value):
    if not isinstance(value, str) or not re.fullmatch('[a-f0-9]{64}', value):
        raise ValueError('expected a SHA-256 digest')


def _positive(value):
    if type(value) is not int or value < 1:
        raise ValueError('expected a positive integer')


def _grid(record):
    if record['format'] != GRID_FORMAT:
        raise ValueError('unknown frozen grid format')
    for key in ('assembly', 'chromosome'):
        validate_label(record[key], key)
    for key in ('grid_checksum', 'markers_sha256', 'source_manifest_checksum'):
        _hash(record[key])
    if 'source_genotype_checksum' in record:
        _hash(record['source_genotype_checksum'])
    _positive(record['rows'])
    if record['selection'] is not None and not isinstance(record['selection'], dict):
        raise ValueError('expected a grid selection object')


def _catalog(record):
    kind = record['format']
    if 'dataset' in record or 'dataset_release' in record:
        validate_label(record['dataset'], 'dataset')
        validate_label(record['dataset_release'], 'dataset_release')
    for key in ('assembly', 'chromosome'):
        validate_label(record[key], key)
    for key in ('manifest_checksum', 'genotype_checksum', 'count_grid_checksum'):
        _hash(record[key])
    if 'sample_order_checksum' in record:
        _hash(record['sample_order_checksum'])
    _positive(record['count_rows'])
    if not isinstance(record['populations'], dict) or not record['populations']:
        raise ValueError('expected a nonempty population index')
    files = {'index.npz'} if kind == ARM_FORMAT else {'markers.npz'}
    prefixes = set()
    for name, pop in record['populations'].items():
        validate_label(name, 'population')
        prefix = pop['prefix']
        if not isinstance(prefix, str) or not re.fullmatch(r'pop-[0-9]{4,}', prefix) or prefix in prefixes:
            raise ValueError('invalid or duplicate population file prefix')
        prefixes.add(prefix)
        _positive(pop['sample_count'])
        if kind != ARM_FORMAT:
            files.add(prefix + '-counts.npz')
        if kind != COUNT_FORMAT:
            files.add(prefix + '-haplotypes.npz')
            if not isinstance(pop['failed_scans'], list) or set(pop['failed_scans']) - set(HAP_STATS):
                raise ValueError('invalid failed integration list')
    if not isinstance(record['files'], dict):
        raise ValueError('expected a file index')
    found = set(record['files'])
    # The original writer on exFAT sometimes inventoried macOS AppleDouble companions.
    legacy_extras = {f'._{name}' for name in files} if kind == STORE_FORMAT else set()
    if not files <= found or found - files - legacy_extras:
        raise ValueError('file index disagrees with the declared population payloads')
    for digest in record['files'].values():
        _hash(digest)
    for key in ('numpy', 'scikit_allel'):
        validate_label(record['software'][key], key)
    if kind == COUNT_FORMAT:
        return
    if record['status_codes'] != STATUS_CODES:
        raise ValueError('unsupported status codes')
    _positive(record['haplotype_rows'])
    grid = record['frozen_grid']
    _grid(grid)
    if ((grid['assembly'], grid['chromosome'], grid['rows']) !=
            (record['assembly'], record['chromosome'], record['haplotype_rows'])):
        raise ValueError('frozen grid disagrees with the arm catalog')
    opts = record['integration']
    if (type(opts['min_ehh']) not in (int, float) or not 0 <= opts['min_ehh'] <= 1
            or type(opts['include_edges']) is not bool):
        raise ValueError('invalid integration settings')
    for key in ('gap_scale', 'max_gap'):
        if opts[key] is not None and (type(opts[key]) is not int or opts[key] < 0):
            raise ValueError(f'invalid {key}')
    for key in ('map_sha256', 'accessibility_sha256'):
        if opts[key] is not None:
            _hash(opts[key])
    if kind == ARM_FORMAT:
        validate_label(record['arm'], 'arm')
        _hash(record['counts_sha256'])


def _invalid_constant(value):
    raise ValueError(f'non-finite JSON number: {value}')


def read_record(path, *formats):
    """Return the validated descriptor and SHA-256 of exactly the bytes parsed."""
    path = Path(path)
    with input_data(path):
        raw = path.read_bytes()
        try:
            record = json.loads(raw, parse_constant=_invalid_constant)
            if not isinstance(record, dict) or record.get('format') not in formats:
                raise ValueError('missing or unsupported record format')
            if record['format'] == GRID_FORMAT:
                _grid(record)
            else:
                _catalog(record)
        except (KeyError, TypeError, ValueError) as exc:
            raise InputError(f'Invalid input {path}: {exc}') from exc
    return record, hashlib.sha256(raw).hexdigest()


def read_verified(path, expected, fields):
    with input_data(path):
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected:
            raise InputError(f'File SHA-256 mismatch: {path.name}')
        try:
            with np.load(BytesIO(raw), allow_pickle=False) as archive:
                return tuple(archive[field] for field in fields)
        except (KeyError, TypeError) as exc:
            raise InputError(f'Invalid array archive {path}: {exc}') from exc

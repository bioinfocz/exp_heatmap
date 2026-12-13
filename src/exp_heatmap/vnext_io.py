"""Portable provenance and atomic publication of one ExP result directory."""

import csv
import gzip
import hashlib
import json
import logging
import os
import shutil
import tempfile
import sys
import zlib
from contextlib import contextmanager, suppress
from zipfile import BadZipFile
from pathlib import Path


class InputError(ValueError):
    """An expected input or configuration validation failure."""


@contextmanager
def input_data(source):
    """Classify decoding and missing-file errors only while reading an input."""
    try:
        yield
    except InputError:
        raise
    except (ValueError, FileNotFoundError, IsADirectoryError, EOFError, BadZipFile, gzip.BadGzipFile, zlib.error) as exc:
        raise InputError(f'Invalid input {source}: {exc}') from exc


@contextmanager
def output_directory(destination):
    """Publish the complete run together without mixing it with existing results."""
    destination = Path(destination).absolute()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_symlink() or (destination.exists() and
            (not destination.is_dir() or any(destination.iterdir()))):
        raise InputError(f'Choose a new or empty output directory: {destination}')
    stage = Path(tempfile.mkdtemp(prefix=f'.{destination.name}-', dir=destination.parent))
    try:
        yield stage
        os.rename(stage, destination)
    except BaseException:
        try:
            if sys.version_info >= (3, 12):
                shutil.rmtree(stage, onexc=_cleanup_error)
            else:
                shutil.rmtree(stage, onerror=lambda fn, name, info: _cleanup_error(fn, name, info[1]))
        except Exception:
            with suppress(Exception):
                logging.getLogger(__name__).warning('Could not clean staging directory %s', stage, exc_info=True)
        raise


def _cleanup_error(function, path, error):
    # Removing a data fork on macOS/exFAT can remove its AppleDouble entry too.
    if not isinstance(error, FileNotFoundError):
        raise error


def write_json(path, record):
    Path(path).write_text(json.dumps(record, sort_keys=True, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def scientific_hash(settings):
    data = json.dumps(settings, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(data.encode('utf-8')).hexdigest()


def _allele_bytes(allele):
    return allele.encode('ascii') if isinstance(allele, str) else bytes(allele)


def grid_checksum(assembly, chromosome, positions, refs, alts):
    """SHA-256 of a versioned assembly header and ordered CHROM/POS/REF/ALT TSV rows."""
    validate_label(assembly, 'assembly')
    validate_label(chromosome, 'chromosome')
    digest = hashlib.sha256(f'ExP-grid-v1\t{assembly}\n'.encode('utf-8'))
    prefix = chromosome.encode('utf-8') + b'\t'
    for pos, ref, alt in zip(positions, refs, alts, strict=True):
        digest.update(b''.join((prefix, str(int(pos)).encode('ascii'), b'\t', _allele_bytes(ref), b'\t', _allele_bytes(alt), b'\n')))
    return digest.hexdigest()


def validate_label(value, field):
    if not isinstance(value, str) or not value.strip() or any(c in value for c in '\t\r\n\x00'):
        raise InputError(f'{field} must be a nonempty string without control delimiters')


def write_inventory(directory):
    """Derive the index from the adjacent authoritative JSON records."""
    directory = Path(directory)
    fields = ['file', 'sidecar', 'output_stage', 'dataset', 'assembly', 'chromosome',
              'population_a', 'population_b', 'statistic', 'grid_checksum', 'row_count',
              'ranking_denominator', 'persisted_representation']
    from .vnext_stats import STATUS_CODES

    rows = []
    totals = dict.fromkeys(STATUS_CODES, 0)
    all_counted = True
    for metadata_path in sorted(directory.rglob('*.json')):
        if any(part.startswith('.') for part in metadata_path.relative_to(directory).parts):
            continue
        tsv = metadata_path.with_suffix('.tsv')
        if not tsv.is_file():
            continue
        record = json.loads(metadata_path.read_text(encoding='utf-8'))
        row = {key: record.get(key) for key in fields}
        rows.append(dict(row, file=tsv.relative_to(directory), sidecar=metadata_path.relative_to(directory)))
        counts = record.get('status_counts')
        if counts is None:
            all_counted = False
            continue
        if (not isinstance(counts, dict) or set(counts) - set(STATUS_CODES) or
                any(type(n) is not int or n < 0 for n in counts.values()) or
                sum(counts.values()) != record.get('row_count')):
            raise ValueError(f'Invalid status counts in {metadata_path}')
        for status, n in counts.items():
            totals[status] += n

    # Keep one row per data file. The same run-wide total is repeated for easy
    # retrieval on a filtered inventory; each pair/statistic observation contributes once.
    fields.extend(['run_status_counts', 'run_status_count_unit'])
    summary = json.dumps(totals, sort_keys=True, separators=(',', ':')) if all_counted else None
    unit = 'one pair/statistic site or window row across all listed files'
    with (directory / 'inventory.tsv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow(dict(row, run_status_counts=summary, run_status_count_unit=unit))


def run_provenance(command=None):
    import getpass
    import platform
    import subprocess
    from datetime import datetime, timezone
    from importlib.metadata import PackageNotFoundError, distribution, version
    from . import __version__

    commit = None
    package = Path(__file__).resolve().parent
    if (package.parent.parent / '.git').exists():
        try:
            commit = subprocess.check_output(['git', '-C', str(package), 'rev-parse', 'HEAD'], text=True, stderr=subprocess.DEVNULL).strip()
        except (OSError, subprocess.CalledProcessError):
            pass
    if commit is None:
        try:
            direct_url = distribution('exp_heatmap').read_text('direct_url.json')
            if direct_url:
                commit = json.loads(direct_url).get('vcs_info', {}).get('commit_id')
        except (PackageNotFoundError, ValueError):
            pass
    return {'timestamp_utc': datetime.now(timezone.utc).isoformat(), 'operator': getpass.getuser(),
            'command_line': command, 'software_versions': {'exp_heatmap': __version__, 'commit': commit,
            'python': platform.python_version(), 'numpy': version('numpy'), 'scikit_allel': version('scikit-allel')}}

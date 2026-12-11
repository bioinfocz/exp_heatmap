"""Lossless, single-chromosome population components for a fixed haplotype grid."""

import argparse
import json
import logging
from pathlib import Path

import allel
from allel.stats.selection import compute_ihh_gaps, ihh_scan, nsl_scan
import numpy as np

from .normalize import _fit_ranks
from .vnext_inputs import accessible_bases, map_positions, read_chromosome
from .vnext_io import InputError, grid_checksum, output_directory, sha256_file, write_json
from .vnext_stats import (GRID_RULES, STATUS_CODES, PairResult, PopulationCounts,
                          _integration_options, _positive_integer, compute_pair, select_grid)


HAP_STATS = ('xpehh', 'xpnsl')
STORE_FORMAT = 'ExP-components-v1'
GRID_FORMAT = 'ExP-frozen-grid-v1'
logger = logging.getLogger(__name__)


def freeze_grid(data, assembly, keep, destination, *, selection=None):
    """Publish ordered marker identities, portable between panels on the same assembly."""
    keep = np.asarray(keep)
    if keep.dtype != bool or keep.shape != data.positions.shape or not keep.any():
        raise InputError('Expected a nonempty selection mask aligned to the source catalog')
    positions, refs, alts = (x[keep] for x in (data.positions, data.refs, data.alts))
    digest = grid_checksum(assembly, data.chromosome, positions, refs, alts)
    with output_directory(destination) as out:
        np.savez_compressed(out / 'markers.npz', pos=positions, ref=refs, alt=alts)
        write_json(out / 'grid.json', {
            'format': GRID_FORMAT, 'assembly': assembly, 'chromosome': data.chromosome,
            'rows': len(positions), 'grid_checksum': digest, 'markers_sha256': sha256_file(out / 'markers.npz'),
            'source_manifest_checksum': data.manifest_checksum, 'source_genotype_checksum': data.genotype_checksum,
            'selection': selection,
        })
    return digest


def _read_verified(path, expected, fields):
    if sha256_file(path) != expected:
        raise InputError(f'File SHA-256 mismatch: {path.name}')
    with np.load(path, allow_pickle=False) as archive:
        return tuple(archive[field] for field in fields)


def _locate_grid(data, grid, assembly, expected):
    descriptor = json.loads((grid / 'grid.json').read_text())
    if (descriptor['format'], descriptor['assembly'], descriptor['chromosome']) != (
            GRID_FORMAT, assembly, data.chromosome):
        raise InputError('Frozen grid format, assembly or chromosome mismatch')
    pos, ref, alt = _read_verified(grid / 'markers.npz', descriptor['markers_sha256'], ('pos', 'ref', 'alt'))
    if (not len(pos) or len(pos) != descriptor['rows'] or pos.ndim != 1 or pos.dtype.kind not in 'iu'
            or ref.shape != pos.shape or alt.shape != pos.shape):
        raise InputError('Invalid frozen marker table')
    actual = grid_checksum(assembly, data.chromosome, pos, ref, alt)
    if actual != expected or actual != descriptor['grid_checksum']:
        raise InputError('Frozen marker identities do not match the pinned grid SHA-256')
    indexes = np.searchsorted(data.positions, pos)
    if np.any(indexes == len(data.positions)) or not np.array_equal(data.positions[indexes], pos):
        raise InputError('Frozen marker position absent from input')
    # Split records can have the same CHROM/POS and different REF/ALT keys.
    for i in np.flatnonzero((data.refs[indexes] != ref) | (data.alts[indexes] != alt)):
        start = indexes[i]
        stop = np.searchsorted(data.positions, pos[i], side='right')
        match = np.flatnonzero((data.refs[start:stop] == ref[i]) & (data.alts[start:stop] == alt[i]))
        if len(match) != 1:
            raise InputError(f'Frozen marker allele mismatch at {data.chromosome}:{pos[i]}')
        indexes[i] = start + match[0]
    if np.any(indexes[1:] <= indexes[:-1]):
        raise InputError('Frozen markers must occur once, in source order')
    return indexes, descriptor


def _population_components(h, gaps, min_ehh, include_edges):
    totals, failures = {}, []
    for statistic in HAP_STATS:
        try:
            if statistic == 'xpehh':
                forward = ihh_scan(h, gaps, min_ehh=min_ehh, include_edges=include_edges)
                reverse = ihh_scan(h[::-1], gaps[::-1], min_ehh=min_ehh, include_edges=include_edges)
            else:
                forward = nsl_scan(h)
                reverse = nsl_scan(h[::-1])
            # Keep scikit-allel's addition order and binary64 precision.
            totals[statistic] = forward + reverse[::-1]
        except ArithmeticError:
            logger.exception('Population integration failed for %s', statistic)
            totals[statistic] = np.full(len(h), np.nan)
            failures.append(statistic)
    return totals, failures


def build_store(data, assembly, frozen_grid, expected_grid_checksum, destination, *,
                map_path=None, accessible_path=None, min_ehh=0.05, gap_scale=20000,
                max_gap=200000, include_edges=False):
    """Store integer counts on all sites and two integrations per population on the pinned grid."""
    indexes, grid = _locate_grid(data, Path(frozen_grid), assembly, expected_grid_checksum)
    positions = data.positions[indexes]
    genetic = map_positions(map_path, data.chromosome, positions) if map_path else None
    accessible = accessible_bases(accessible_path, data.chromosome, data.positions[-1]) if accessible_path else None
    genetic, accessible, effective_scale = _integration_options(positions, genetic, accessible, min_ehh, gap_scale, max_gap)
    gaps = compute_ihh_gaps(positions, genetic, effective_scale, max_gap, accessible)
    manifest = {
        'format': STORE_FORMAT, 'persisted_representation': 'population_components', 'status_codes': STATUS_CODES,
        'assembly': assembly, 'chromosome': data.chromosome,
        'count_rows': len(data.positions), 'haplotype_rows': len(indexes),
        'count_grid_checksum': grid_checksum(assembly, data.chromosome, data.positions, data.refs, data.alts),
        'frozen_grid': grid, 'manifest_checksum': data.manifest_checksum, 'genotype_checksum': data.genotype_checksum,
        'software': {'numpy': np.__version__, 'scikit_allel': allel.__version__},
        'integration': {'min_ehh': min_ehh, 'gap_scale': gap_scale, 'max_gap': max_gap, 'include_edges': include_edges,
                        'map_sha256': sha256_file(map_path) if map_path else None,
                        'accessibility_sha256': sha256_file(accessible_path) if accessible_path else None},
        'populations': {}, 'files': {},
    }
    with output_directory(destination) as out:
        np.savez_compressed(out / 'markers.npz', pos=data.positions, ref=data.refs, alt=data.alts, hap_index=indexes)
        for number, (population, counts) in enumerate(sorted(data.counts.items()), start=1):
            prefix = f'pop-{number:04d}'
            np.savez_compressed(out / f'{prefix}-counts.npz', ac=counts.ac, an=counts.an, usable_haps=counts.usable_haps)
            haplotypes = data.haplotypes(population, indexes)
            if haplotypes.shape[1] >= 2:
                totals, failures = _population_components(haplotypes, gaps, min_ehh, include_edges)
            else:
                totals, failures = {s: np.full(len(indexes), np.nan) for s in HAP_STATS}, []
            if any(values.dtype != np.float64 for values in totals.values()):
                raise InputError('Unexpected integration backend precision')
            np.savez_compressed(out / f'{prefix}-haplotypes.npz', **totals)
            manifest['populations'][population] = {'prefix': prefix, 'failed_scans': failures,
                                                   'sample_count': int((data.panel['pop'] == population).sum())}
            del haplotypes, totals
        manifest['files'] = {p.name: sha256_file(p) for p in sorted(out.glob('*.npz'))}
        write_json(out / 'store.json', manifest)
    return manifest


class ComponentStore:
    """Read and verify a stand-alone store. Pair values are reconstructed on demand."""

    def __init__(self, path, expected_grid_checksum, *, expected_count_grid_checksum=None):
        self.path = Path(path)
        self.meta = json.loads((self.path / 'store.json').read_text())
        if self.meta['format'] != STORE_FORMAT:
            raise InputError('Unknown component-store format')
        self.pos, self.ref, self.alt, self.index = self._read('markers.npz', ('pos', 'ref', 'alt', 'hap_index'))
        if (self.pos.ndim != 1 or self.pos.shape != self.ref.shape or self.pos.shape != self.alt.shape
                or len(self.pos) != self.meta['count_rows'] or len(self.index) != self.meta['haplotype_rows']):
            raise InputError('Invalid stored marker catalog')
        if expected_count_grid_checksum is not None:
            full = grid_checksum(self.meta['assembly'], self.meta['chromosome'], self.pos, self.ref, self.alt)
            if full != expected_count_grid_checksum or full != self.meta['count_grid_checksum']:
                raise InputError('Stored count catalog does not match the pinned full-grid SHA-256')
        idx = self.index
        if (idx.ndim != 1 or idx.dtype.kind not in 'iu' or not len(idx) or idx[0] < 0
                or idx[-1] >= len(self.pos) or np.any(idx[1:] <= idx[:-1])):
            raise InputError('Invalid stored haplotype index')
        grid = grid_checksum(self.meta['assembly'], self.meta['chromosome'], self.pos[idx], self.ref[idx], self.alt[idx])
        if grid != expected_grid_checksum or grid != self.meta['frozen_grid']['grid_checksum']:
            raise InputError('Stored markers do not match the pinned grid SHA-256')

    def _read(self, name, fields):
        if Path(name).name != name:
            raise InputError('Expected a payload within the component store')
        return _read_verified(self.path / name, self.meta['files'][name], fields)

    def markers(self, statistic):
        if statistic == 'hudson_fst':
            return self.pos, self.ref, self.alt
        if statistic not in HAP_STATS:
            raise InputError('Unsupported component statistic')
        return self.pos[self.index], self.ref[self.index], self.alt[self.index]

    def pair(self, statistic, a, b, *, min_haplotypes=2, negative_fst='keep', masked_sites=None):
        """Reconstruct one ordered pair using vNext's calling floor and status precedence."""
        _positive_integer(min_haplotypes, 'min_haplotypes')
        if a == b or a not in self.meta['populations'] or b not in self.meta['populations']:
            raise InputError('Expected two distinct populations present in the store')
        records = [self.meta['populations'][p] for p in (a, b)]
        if statistic == 'hudson_fst':
            counts = [PopulationCounts(*self._read(record['prefix'] + '-counts.npz', ('ac', 'an', 'usable_haps')))
                      for record in records]
            return compute_pair(statistic, self.pos, *counts, min_haplotypes=min_haplotypes,
                                negative_fst=negative_fst, masked_sites=masked_sites, pair=(a, b))
        if statistic not in HAP_STATS:
            raise InputError('Unsupported component statistic')
        n = len(self.index)
        mask = np.zeros(n, dtype=bool) if masked_sites is None else np.asarray(masked_sites)
        if mask.shape != (n,) or mask.dtype != bool:
            raise InputError('Expected a reporting mask aligned to the frozen grid')
        insufficient = np.zeros(n, dtype=bool)
        components = []
        for record in records:
            prefix = record['prefix']
            usable, = self._read(prefix + '-counts.npz', ('usable_haps',))
            if usable.shape != self.pos.shape or usable.dtype.kind not in 'iu':
                raise InputError('Invalid usable haplotype counts')
            insufficient |= usable[self.index] < max(2, min_haplotypes)
            total, = self._read(prefix + '-haplotypes.npz', (statistic,))
            if total.shape != (n,) or total.dtype != np.float64:
                raise InputError('Invalid binary64 haplotype component')
            components.append(total)
        status = np.zeros(n, dtype=np.uint8)
        if any(statistic in record['failed_scans'] for record in records):
            values = np.full(n, np.nan)
            status[:] = STATUS_CODES['computation_failed']
        else:
            with np.errstate(divide='ignore', invalid='ignore'):
                values = np.log(components[0] / components[1])
            status[np.isinf(values)] = STATUS_CODES['infinite_score']
            status[np.isnan(values)] = STATUS_CODES['nan_unattributed']
        status[insufficient] = STATUS_CODES['insufficient_haplotypes']
        status[mask] = STATUS_CODES['masked']
        values[status != 0] = np.nan
        sites = np.arange(n)
        return PairResult(values, status, sites, sites)


def chromosome_rank_tails(pair):
    """Both vNext rank tails on the eligible sites of this single-chromosome pair."""
    ok = (pair.status_code == 0) & np.isfinite(pair.values)
    x = pair.values[ok]
    lower, upper = np.full(len(ok), np.nan), np.full(len(ok), np.nan)
    lower[ok], upper[ok] = _fit_ranks(np.sort(x))(x)
    return lower, upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    freeze = commands.add_parser('freeze-grid', help='write marker identities for the selected panel')
    freeze.add_argument('--rule', choices=GRID_RULES, default='uniform_maf')
    freeze.add_argument('--threshold', type=float, default=0.05)
    freeze.add_argument('--mac', type=int, default=2)
    build = commands.add_parser('build', help='build population components using an external frozen grid')
    build.add_argument('--grid', required=True)
    build.add_argument('--grid-sha256', required=True, help='expected scientific marker-identity checksum')
    for command in (freeze, build):
        command.add_argument('zarr')
        command.add_argument('panel')
        command.add_argument('output')
        command.add_argument('--assembly', required=True)
    args = parser.parse_args()
    data = read_chromosome(args.zarr, args.panel)
    if args.command == 'freeze-grid':
        info_af = data.legacy_af() if args.rule == 'legacy_alt_af' else None
        keep = select_grid(data.counts, args.rule, threshold=args.threshold, mac=args.mac, info_af=info_af).keep
        digest = freeze_grid(data, args.assembly, keep, args.output, selection={
            'rule': args.rule, 'threshold': args.threshold, 'mac': args.mac, 'min_haplotypes': 2})
        print(digest)
    else:
        build_store(data, args.assembly, args.grid, args.grid_sha256, args.output)


if __name__ == '__main__':
    main()

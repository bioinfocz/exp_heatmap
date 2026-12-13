"""Lossless, single-chromosome population components for a fixed haplotype grid."""

import argparse
import logging
import sys
from collections import OrderedDict
from collections.abc import Mapping
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, nullcontext
from functools import lru_cache, partial
from pathlib import Path
from threading import RLock

import allel
from allel.stats.selection import compute_ihh_gaps, ihh_scan, nsl_scan
import numpy as np

from .component_records import (ARM_FORMAT, COUNT_FORMAT, GRID_FORMAT, HAP_STATS, STORE_FORMAT,
                                read_record, read_verified as _read_verified)
from .normalize import _fit_ranks
from .run_failure import report_failures
from .vnext_inputs import accessible_bases, map_positions, read_chromosome
from .vnext_io import InputError, grid_checksum, output_directory, scientific_hash, sha256_file, validate_label, write_json
from .vnext_stats import (GRID_RULES, STATUS_CODES, PairResult, PopulationCounts,
                          _integration_options, _positive_integer, compute_pair, count_population, select_grid)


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


def _locate_grid(data, grid, assembly, expected):
    descriptor, _ = read_record(grid / 'grid.json', GRID_FORMAT)
    if (descriptor['format'], descriptor['assembly'], descriptor['chromosome']) != (
            GRID_FORMAT, assembly, data.chromosome):
        raise InputError('Frozen grid format, assembly or chromosome mismatch')
    pos, ref, alt = _read_verified(grid / 'markers.npz', descriptor['markers_sha256'], ('pos', 'ref', 'alt'))
    if (not len(pos) or len(pos) != descriptor['rows'] or pos.ndim != 1 or pos.dtype.kind not in 'iu'
            or ref.shape != pos.shape or alt.shape != pos.shape or ref.dtype != 'S1' or alt.dtype != 'S1'):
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


def _match_assembly(data, assembly):
    validate_label(assembly, 'assembly')
    declared = data.group.attrs.get('assembly')
    if declared and assembly != declared:
        raise InputError('Assembly conflicts with the prepared Zarr')


def _base_metadata(data, assembly, catalog_digest):
    # read_panel aligns rows to the GT columns. The cross-chromosome manifest is sorted by ID.
    sample_order = data.panel[['sample', 'pop']].values.tolist()
    return {'assembly': assembly, 'chromosome': data.chromosome, 'count_rows': len(data.positions),
            'count_grid_checksum': catalog_digest, 'manifest_checksum': data.manifest_checksum,
            'sample_order_checksum': scientific_hash(sample_order),
            'genotype_checksum': data.genotype_checksum, 'software': {'numpy': np.__version__, 'scikit_allel': allel.__version__},
            'populations': {}, 'files': {}}


def _save_counts(out, prefix, counts):
    np.savez_compressed(out / f'{prefix}-counts.npz', ac=counts.ac, an=counts.an, usable_haps=counts.usable_haps)


def _publish_index(out, filename, meta):
    meta['files'] = {p.name: sha256_file(p) for p in sorted(out.glob('*.npz')) if not p.name.startswith('._')}
    write_json(out / filename, meta)


def build_counts(data, assembly, destination, *, dataset=None, dataset_release=None):
    """Publish the single full chromosome catalog and exact counts shared by every arm."""
    _match_assembly(data, assembly)
    if (dataset is None) != (dataset_release is None):
        raise InputError('Supply the dataset and dataset release together')
    if dataset is not None:
        validate_label(dataset, 'dataset')
        validate_label(dataset_release, 'dataset_release')
    sizes = data.panel['pop'].value_counts().to_dict()
    if set(data.counts) != set(sizes):
        raise InputError('The count store requires counts for the complete input panel')
    digest = grid_checksum(assembly, data.chromosome, data.positions, data.refs, data.alts)
    meta = dict(_base_metadata(data, assembly, digest), format=COUNT_FORMAT)
    if dataset is not None:
        meta.update(dataset=dataset, dataset_release=dataset_release)
    with output_directory(destination) as out:
        np.savez_compressed(out / 'markers.npz', pos=data.positions, ref=data.refs, alt=data.alts)
        for number, name in enumerate(sorted(sizes), 1):
            prefix = f'pop-{number:04d}'
            _save_counts(out, prefix, data.counts[name])
            meta['populations'][name] = {'prefix': prefix, 'sample_count': int(sizes[name])}
        _publish_index(out, 'counts.json', meta)
    return meta


def _check_markers(meta, pos, ref, alt, pin):
    if (pos.shape != (meta['count_rows'],) or pos.dtype.kind not in 'iu' or pos[0] < 1
            or np.any(pos[1:] < pos[:-1]) or ref.shape != pos.shape or alt.shape != pos.shape
            or ref.dtype != 'S1' or alt.dtype != 'S1'):
        raise InputError('Invalid stored marker catalog')
    if pin is not None:
        actual = grid_checksum(meta['assembly'], meta['chromosome'], pos, ref, alt)
        if actual != pin or actual != meta['count_grid_checksum']:
            raise InputError('Stored count catalog does not match the pinned full-grid SHA-256')
    for arr in (pos, ref, alt):
        arr.flags.writeable = False


def _counts_payload(path, meta, population, fields):
    if population not in meta['populations']:
        raise InputError(f'Population absent from count store: {population}')
    name = meta['populations'][population]['prefix'] + '-counts.npz'
    arrays = _read_verified(path / name, meta['files'][name], fields)
    for value in arrays:
        if value.shape != (meta['count_rows'],) or value.dtype.kind not in 'iu':
            raise InputError(f'Invalid integer count array for {population}')
        value.flags.writeable = False
    return arrays


def _population_counts(path, meta, population):
    arrays = _counts_payload(path, meta, population, ('ac', 'an', 'usable_haps'))
    counts = PopulationCounts(*arrays)
    # PopulationCounts may convert unsigned integer arrays to a signed representation.
    for arr in (counts.ac, counts.an, counts.usable_haps):
        arr.flags.writeable = False
    return counts


class _StoredCounts(Mapping):
    """Allow the grid selector to stream one population at a time."""

    def __init__(self, store):
        self.store = store

    def __iter__(self):
        return iter(self.store.meta['populations'])

    def __len__(self):
        return len(self.store.meta['populations'])

    def __getitem__(self, population):
        return self.store.counts_for(population)


class CountStore:
    """Optionally share a bounded set of immutable counts across arms on this chromosome."""
    def __init__(self, path, expected_count_grid_checksum=None, *, cache_populations=0):
        if type(cache_populations) is not int or cache_populations < 0:
            raise InputError('cache_populations must be a nonnegative population count')
        self.path = Path(path)
        self.meta, self.checksum = read_record(self.path / 'counts.json', COUNT_FORMAT)
        self.positions, self.refs, self.alts = _read_verified(self.path / 'markers.npz', self.meta['files']['markers.npz'],
                                                             ('pos', 'ref', 'alt'))
        _check_markers(self.meta, self.positions, self.refs, self.alts, expected_count_grid_checksum)
        self.chromosome = self.meta['chromosome']
        self.genotype_checksum = self.meta['genotype_checksum']
        self.manifest_checksum = self.meta['manifest_checksum']
        self.counts = _StoredCounts(self)
        self._capacity = cache_populations
        self._load = lru_cache(maxsize=cache_populations)(partial(_population_counts, self.path, self.meta))

    def counts_for(self, population):
        return self._load(population)

    def clear_cache(self):
        self._load.cache_clear()

    def fst_view(self, *, frozen_grid=None, grid_checksum=None, arm=None):
        """A counts-only reader for a chromosome or one externally pinned arm."""
        return _FrequencyView(self, frozen_grid, grid_checksum, arm)

    def fst(self, a, b, *, frozen_grid=None, expected_grid_checksum=None, min_haplotypes=2,
            negative_fst='keep', masked_sites=None):
        view = self.fst_view(frozen_grid=frozen_grid, grid_checksum=expected_grid_checksum)
        return view.pair('hudson_fst', a, b, fst_grid='arm' if frozen_grid is not None else 'all',
                         min_haplotypes=min_haplotypes, negative_fst=negative_fst, masked_sites=masked_sites)


def _grid_section(length, site_slice, mask):
    if site_slice is None:
        site_slice = slice(None)
    if not isinstance(site_slice, slice) or site_slice.step not in (None, 1):
        raise InputError('Expected a contiguous slice on the output grid')
    start, stop, _ = site_slice.indices(length)
    sites = np.arange(start, stop)
    if mask is not None:
        mask = np.asarray(mask)
        if mask.shape == (length,):
            mask = mask[site_slice]
        if mask.shape != sites.shape or mask.dtype != bool:
            raise InputError('Expected a boolean reporting mask on the selected sites')
    return site_slice, sites, mask


def _frequency_pair(pos, counts_for, a, b, index, sites, min_haplotypes, negative_fst, mask):
    if a == b:
        raise InputError('Expected two distinct populations')
    pair = compute_pair('hudson_fst', pos[index], counts_for(a).subset(index), counts_for(b).subset(index),
                        masked_sites=mask, min_haplotypes=min_haplotypes, negative_fst=negative_fst, pair=(a, b))
    return PairResult(pair.values, pair.status_code, sites, sites)


class _FrequencyView:
    def __init__(self, shared, grid, pin, arm):
        if (grid is None) != (pin is None) or (arm is not None and grid is None):
            raise InputError('An external FST grid requires both its directory and its checksum')
        if arm is not None:
            validate_label(arm, 'arm')
        self.shared = shared
        self.meta = dict(shared.meta, arm=arm)
        self.index = None
        if grid is not None:
            self.index, self.meta['frozen_grid'] = _locate_grid(shared, Path(grid), shared.meta['assembly'], pin)
            self.index.flags.writeable = False

    def sample_count(self, population):
        return self.meta['populations'][population]['sample_count']

    def _index(self, statistic, fst_grid):
        if statistic != 'hudson_fst':
            raise InputError('A counts-only background supports Hudson FST')
        if fst_grid == 'all':
            return slice(None)
        if fst_grid != 'arm' or self.index is None:
            raise InputError('An arm FST background requires a frozen grid')
        return self.index

    def markers(self, statistic, *, fst_grid='all'):
        index = self._index(statistic, fst_grid)
        return self.shared.positions[index], self.shared.refs[index], self.shared.alts[index]

    def pair(self, statistic, a, b, *, fst_grid='all', site_slice=None, min_haplotypes=2, negative_fst='keep', masked_sites=None):
        indexes = self._index(statistic, fst_grid)
        length = len(self.shared.positions) if fst_grid == 'all' else len(indexes)
        region, sites, mask = _grid_section(length, site_slice, masked_sites)
        index = region if fst_grid == 'all' else indexes[region]
        return _frequency_pair(self.shared.positions, self.shared.counts_for, a, b, index, sites,
                               min_haplotypes, negative_fst, mask)


def _select_and_freeze(data, assembly, rule, destination, *, threshold, mac, min_haplotypes,
                       maf_operator, info_af=None):
    opts = dict(threshold=threshold, mac=mac, min_haplotypes=min_haplotypes)
    # Keep existing strict selection records compatible across chromosomes.
    if maf_operator != '>':
        opts['maf_operator'] = maf_operator
    keep = select_grid(data.counts, rule, **opts, info_af=info_af).keep
    return freeze_grid(data, assembly, keep, destination, selection=dict(rule=rule, **opts))


def freeze_count_grid(counts_path, assembly, rule, destination, *, threshold=0.05, mac=2,
                      min_haplotypes=2, maf_operator='>'):
    store = CountStore(counts_path)
    if assembly != store.meta['assembly']:
        raise InputError('Frozen grid assembly differs from the count catalog')
    if rule == 'legacy_alt_af':
        raise InputError('The legacy INFO/AF rule requires the original genotype input')
    return _select_and_freeze(store, assembly, rule, destination, threshold=threshold, mac=mac,
                              min_haplotypes=min_haplotypes, maf_operator=maf_operator)


def _population_components(h, gaps, min_ehh, include_edges, executor=None):
    # Four independent scans share one haplotype matrix. The reduction order is fixed.
    scans = [('xpehh', ihh_scan, (h, gaps), dict(min_ehh=min_ehh, include_edges=include_edges)),
             ('xpehh', ihh_scan, (h[::-1], gaps[::-1]), dict(min_ehh=min_ehh, include_edges=include_edges)),
             ('xpnsl', nsl_scan, (h,), {}), ('xpnsl', nsl_scan, (h[::-1],), {})]
    futures = [executor.submit(fn, *args, **kw) for _, fn, args, kw in scans] if executor else []
    directions = {s: [] for s in HAP_STATS}
    failed = set()
    for i, (stat, fn, args, kw) in enumerate(scans):
        try:
            directions[stat].append(futures[i].result() if executor else fn(*args, **kw))
        except ArithmeticError:
            logger.exception('Population integration failed for %s', stat)
            failed.add(stat)
    totals = {}
    for stat, parts in directions.items():
        totals[stat] = np.full(len(h), np.nan) if stat in failed else parts[0] + parts[1][::-1]
        if totals[stat].dtype != np.float64:
            raise InputError('Unexpected integration backend precision')
    return totals, sorted(failed)


def _check_sample_order(data, shared, sample_order_checksum):
    if 'sample_order_checksum' in shared.meta:
        if shared.meta['sample_order_checksum'] != sample_order_checksum:
            raise InputError('Genotype sample order differs from the shared count store')
        return

    # Older stores pinned GT bytes and the sorted manifest separately. Check their
    # actual population assignments before combining them with new integrations.
    for pop in shared.meta['populations']:
        saved = shared.counts_for(pop)
        for start in range(0, len(data.positions), 32768):
            stop = min(start + 32768, len(data.positions))
            fresh = count_population(data.haplotypes(pop, np.arange(start, stop)))
            for field in ('ac', 'an', 'usable_haps'):
                if not np.array_equal(getattr(saved, field)[start:stop], getattr(fresh, field)):
                    raise InputError(f'Stored allele counts disagree with the genotype sample order for {pop}')


def _build(data, assembly, frozen_grid, expected_grid_checksum, destination, *, shared=None, arm=None,
           populations=None, workers=1, reuse_arm=None, map_path=None, accessible_path=None, min_ehh=0.05,
           gap_scale=20000, max_gap=200000, include_edges=False):
    _match_assembly(data, assembly)
    _positive_integer(workers, 'workers')
    if workers > 4:
        raise InputError('Choose one to four direction workers per population')
    sizes = data.panel['pop'].value_counts().to_dict()
    selected = list(sizes) if populations is None else list(populations)
    if not selected or len(set(selected)) != len(selected) or set(selected) - set(sizes):
        raise InputError('Choose unique populations present in the input panel')
    if shared is None:
        catalog = grid_checksum(assembly, data.chromosome, data.positions, data.refs, data.alts)
        prefixes = {p: f'pop-{i:04d}' for i, p in enumerate(sorted(sizes), 1)}
    else:
        validate_label(arm, 'arm')
        identity = (assembly, data.chromosome, data.manifest_checksum, data.genotype_checksum)
        if identity != tuple(shared.meta[k] for k in ('assembly', 'chromosome', 'manifest_checksum', 'genotype_checksum')):
            raise InputError('Arm source assembly, chromosome, manifest or phased genotypes differ from the shared count store')
        if not all(np.array_equal(a, b) for a, b in ((data.positions, shared.positions), (data.refs, shared.refs),
                                                      (data.alts, shared.alts))):
            raise InputError('Source marker catalog differs from the shared count store')
        if sizes != {p: record['sample_count'] for p, record in shared.meta['populations'].items()}:
            raise InputError('Population sizes differ from the shared count store')
        catalog = shared.meta['count_grid_checksum']
        prefixes = {p: record['prefix'] for p, record in shared.meta['populations'].items()}
    meta = _base_metadata(data, assembly, catalog)
    if shared is not None:
        _check_sample_order(data, shared, meta['sample_order_checksum'])
    idx, grid = _locate_grid(data, Path(frozen_grid), assembly, expected_grid_checksum)
    pos = data.positions[idx]
    genetic = map_positions(map_path, data.chromosome, pos) if map_path else None
    accessible = accessible_bases(accessible_path, data.chromosome, data.positions[-1]) if accessible_path else None
    genetic, accessible, effective = _integration_options(pos, genetic, accessible, min_ehh, gap_scale, max_gap)
    gaps = compute_ihh_gaps(pos, genetic, effective, max_gap, accessible)
    meta.update(format=ARM_FORMAT if shared else STORE_FORMAT, persisted_representation='population_components',
                status_codes=STATUS_CODES, haplotype_rows=len(idx), frozen_grid=grid,
                integration=dict(min_ehh=min_ehh, gap_scale=gap_scale, max_gap=max_gap, include_edges=include_edges,
                                 map_sha256=sha256_file(map_path) if map_path else None,
                                 accessibility_sha256=sha256_file(accessible_path) if accessible_path else None))
    with output_directory(destination) as out:
        if shared is None:
            np.savez_compressed(out / 'markers.npz', pos=data.positions, ref=data.refs, alt=data.alts, hap_index=idx)
        else:
            meta.update(arm=arm, counts_sha256=shared.checksum)
            if 'dataset' in shared.meta:
                meta.update(dataset=shared.meta['dataset'], dataset_release=shared.meta['dataset_release'])
            np.savez_compressed(out / 'index.npz', hap_index=idx)
        previous = None
        if reuse_arm is not None:
            if shared is None:
                raise InputError('Reusing integrations requires a split arm and its shared counts')
            previous = ComponentStore(reuse_arm, expected_grid_checksum, counts_path=shared.path)
            if any(previous.meta[k] != meta[k] for k in ('arm', 'frozen_grid', 'integration', 'software', 'counts_sha256')):
                raise InputError('Reusable arm has a different configuration, grid or count store')
            if 'sample_order_checksum' not in previous.meta:
                logger.warning('Recomputing integrations because the earlier arm lacks a sample order checksum')
                previous = None
            elif previous.meta['sample_order_checksum'] != meta['sample_order_checksum']:
                raise InputError('Reusable arm has a different genotype sample order')
        with ExitStack() as stack:
            executor = stack.enter_context(ThreadPoolExecutor(max_workers=workers)) if workers > 1 else None
            for pop in sorted(selected):
                prefix = prefixes[pop]
                if shared is None:
                    _save_counts(out, prefix, data.counts[pop])
                previous_pop = previous.meta['populations'].get(pop) if previous is not None else None
                if previous_pop is not None and not previous_pop['failed_scans']:
                    totals = dict(zip(HAP_STATS, previous._read(prefix + '-haplotypes.npz', HAP_STATS)))
                    if any(x.shape != idx.shape or x.dtype != np.float64 for x in totals.values()):
                        raise InputError(f'Invalid reusable integrations for {pop}')
                    failures = []
                else:
                    haplotypes = data.haplotypes(pop, idx)
                    if haplotypes.shape[1] >= 2:
                        totals, failures = _population_components(haplotypes, gaps, min_ehh, include_edges, executor)
                    else:
                        totals, failures = {s: np.full(len(idx), np.nan) for s in HAP_STATS}, []
                    del haplotypes
                np.savez_compressed(out / f'{prefix}-haplotypes.npz', **totals)
                meta['populations'][pop] = dict(prefix=prefix, failed_scans=failures, sample_count=int(sizes[pop]))
                del totals
        _publish_index(out, 'store.json', meta)
    return meta


def build_store(data, assembly, frozen_grid, expected_grid_checksum, destination, **options):
    """Build the original stand-alone format for existing consumers."""
    return _build(data, assembly, frozen_grid, expected_grid_checksum, destination, **options)


def build_arm(data, assembly, frozen_grid, expected_grid_checksum, destination, *, counts_path, arm,
              populations=None, workers=4, **options):
    """Build one immutable arm, optionally scanning a subset of populations in the full source panel."""
    shared = CountStore(counts_path)
    return _build(data, assembly, frozen_grid, expected_grid_checksum, destination, shared=shared, arm=arm,
                  populations=populations, workers=workers, **options)

class ComponentStore:
    """One fixed-grid arm, with optional bounded reuse of verified population arrays."""

    def __init__(self, path, expected_grid_checksum, *, counts_path=None, expected_count_grid_checksum=None,
                 cache_populations=0):
        if type(cache_populations) is not int or cache_populations < 0:
            raise InputError('cache_populations must be a nonnegative population count')
        self.path = Path(path)
        self.meta, self.checksum = read_record(self.path / 'store.json', STORE_FORMAT, ARM_FORMAT)
        self._capacity = cache_populations
        self._cache = OrderedDict()
        self._shared_cache = None
        self._cache_lock = RLock() if cache_populations else nullcontext()
        if self.meta['format'] == STORE_FORMAT:
            if counts_path is not None:
                raise InputError('A stand-alone store owns its own counts')
            self.pos, self.ref, self.alt, self.index = self._read('markers.npz', ('pos', 'ref', 'alt', 'hap_index'))
            _check_markers(self.meta, self.pos, self.ref, self.alt, expected_count_grid_checksum)
            self._counts_path, self._counts_meta = self.path, self.meta
        else:
            if counts_path is None:
                raise InputError('Opening a split arm requires counts_path for the shared chromosome counts')
            if isinstance(counts_path, CountStore):
                shared = counts_path
                if expected_count_grid_checksum and shared.meta['count_grid_checksum'] != expected_count_grid_checksum:
                    raise InputError('Shared count marker checksum mismatch')
            else:
                shared = CountStore(counts_path, expected_count_grid_checksum)
            identity = ('assembly', 'chromosome', 'count_grid_checksum', 'count_rows', 'manifest_checksum', 'genotype_checksum')
            if (shared.checksum != self.meta['counts_sha256']
                    or any(shared.meta[k] != self.meta[k] for k in identity)
                    or any(shared.meta.get(k) != self.meta.get(k) for k in ('dataset', 'dataset_release'))):
                raise InputError('Arm does not match the pinned shared count store')
            if ('sample_order_checksum' in shared.meta
                    and shared.meta['sample_order_checksum'] != self.meta.get('sample_order_checksum')):
                raise InputError('Arm sample order differs from the shared count store')
            for pop, record in self.meta['populations'].items():
                other = shared.meta['populations'].get(pop, {})
                if any(record[k] != other.get(k) for k in ('prefix', 'sample_count')):
                    raise InputError(f'Arm population {pop} differs from the shared count catalog')
            self._counts_path, self._counts_meta = shared.path, shared.meta
            if shared._capacity:
                self._shared_cache = shared
            self.pos, self.ref, self.alt = shared.positions, shared.refs, shared.alts
            self.index, = self._read('index.npz', ('hap_index',))
        idx = self.index
        if (idx.shape != (self.meta['haplotype_rows'],) or idx.dtype.kind not in 'iu' or idx[0] < 0
                or idx[-1] >= len(self.pos) or np.any(idx[1:] <= idx[:-1])):
            raise InputError('Invalid stored haplotype index')
        digest = grid_checksum(self.meta['assembly'], self.meta['chromosome'], self.pos[idx], self.ref[idx], self.alt[idx])
        if digest != expected_grid_checksum or digest != self.meta['frozen_grid']['grid_checksum']:
            raise InputError('Stored markers do not match the pinned grid SHA-256')
        idx.flags.writeable = False

    def _read(self, name, fields):
        return _read_verified(self.path / name, self.meta['files'][name], fields)

    def clear_cache(self):
        """Release this arm's resident arrays and any shared count cache for its chromosome."""
        with self._cache_lock:
            self._cache.clear()
            if self._shared_cache is not None:
                self._shared_cache.clear_cache()

    def _entry(self, pop):
        if not self._capacity:
            return {}
        if pop in self._cache:
            self._cache.move_to_end(pop)
        else:
            if len(self._cache) >= self._capacity:
                self._cache.popitem(last=False)
            self._cache[pop] = {}
        return self._cache[pop]

    def counts_for(self, population):
        if population not in self._counts_meta['populations']:
            raise InputError(f'Population absent from count store: {population}')
        if self._shared_cache is not None:
            return self._shared_cache.counts_for(population)
        with self._cache_lock:
            entry = self._entry(population)
            if 'counts' not in entry:
                entry['counts'] = _population_counts(self._counts_path, self._counts_meta, population)
            return entry['counts']

    def _hap_values(self, pop, stat):
        with self._cache_lock:
            entry = self._entry(pop)
            if stat not in entry:
                fields = HAP_STATS if self._capacity else (stat,)
                prefix = self.meta['populations'][pop]['prefix']
                totals = self._read(prefix + '-haplotypes.npz', fields)
                for x in totals:
                    if x.shape != self.index.shape or x.dtype != np.float64:
                        raise InputError(f'Invalid binary64 haplotype component for {pop}')
                    x.flags.writeable = False
                entry.update(zip(fields, totals))
            return entry[stat]


    def sample_count(self, population):
        """Return the number of individuals, including populations outside the haplotype arm."""
        return self._counts_meta['populations'][population]['sample_count']

    def _on_arm(self, statistic, fst_grid):
        if fst_grid not in ('all', 'arm') or statistic not in (*HAP_STATS, 'hudson_fst'):
            raise InputError('Choose a supported statistic and FST grid (all or arm)')
        return statistic in HAP_STATS or fst_grid == 'arm'

    def markers(self, statistic, *, fst_grid='all'):
        if self._on_arm(statistic, fst_grid):
            return self.pos[self.index], self.ref[self.index], self.alt[self.index]
        return self.pos, self.ref, self.alt

    def pair(self, statistic, a, b, *, min_haplotypes=2, negative_fst='keep', masked_sites=None,
             fst_grid='all', site_slice=None):
        """Reconstruct one ordered pair. A contiguous site_slice refers to the statistic's output grid."""
        _positive_integer(min_haplotypes, 'min_haplotypes')
        on_arm = self._on_arm(statistic, fst_grid)
        catalog = self._counts_meta if statistic == 'hudson_fst' else self.meta
        if a == b or a not in catalog['populations'] or b not in catalog['populations']:
            raise InputError('Expected two distinct populations present for the requested statistic')
        length = len(self.index) if on_arm else len(self.pos)
        site_slice, sites, mask = _grid_section(length, site_slice, masked_sites)
        selected = self.index[site_slice] if on_arm else site_slice
        if statistic == 'hudson_fst':
            return _frequency_pair(self.pos, self.counts_for, a, b, selected, sites, min_haplotypes, negative_fst, mask)
        insufficient = np.zeros(len(sites), dtype=bool)
        totals = []
        for pop in (a, b):
            if self._capacity or self._shared_cache is not None:
                usable = self.counts_for(pop).usable_haps
            else:
                usable, = _counts_payload(self._counts_path, self._counts_meta, pop, ('usable_haps',))
            insufficient |= usable[selected] < max(2, min_haplotypes)
            totals.append(self._hap_values(pop, statistic)[site_slice])
        failed = any(statistic in catalog['populations'][p]['failed_scans'] for p in (a, b))
        return _haplotype_pair(totals, sites, insufficient, failed, mask)


def _haplotype_pair(totals, sites, insufficient, failed, mask=None):
    """Apply the same orientation and status precedence to full and resampled populations."""
    status = np.zeros(len(sites), dtype=np.uint8)
    if failed:
        values = np.full(len(sites), np.nan)
        status[:] = STATUS_CODES['computation_failed']
    else:
        with np.errstate(divide='ignore', invalid='ignore'):
            values = np.log(totals[0] / totals[1])
        status[np.isinf(values)] = STATUS_CODES['infinite_score']
        status[np.isnan(values)] = STATUS_CODES['nan_unattributed']
    status[insufficient] = STATUS_CODES['insufficient_haplotypes']
    if mask is not None:
        status[mask] = STATUS_CODES['masked']
    values[status != 0] = np.nan
    return PairResult(values, status, sites, sites)


def chromosome_rank_tails(pair):
    """Both vNext rank tails on the eligible sites of this single-chromosome pair."""
    ok = (pair.status_code == 0) & np.isfinite(pair.values)
    x = pair.values[ok]
    lower, upper = np.full(len(ok), np.nan), np.full(len(ok), np.nan)
    lower[ok], upper[ok] = _fit_ranks(np.sort(x))(x)
    return lower, upper


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    freeze = commands.add_parser('freeze-grid', help='freeze a marker grid from genotypes')
    count_grid = commands.add_parser('freeze-count-grid', help='freeze a marker grid using only the shared counts')
    for sub in (freeze, count_grid):
        sub.add_argument('--rule', choices=GRID_RULES, default='uniform_maf')
        sub.add_argument('--threshold', type=float, default=0.05)
        sub.add_argument('--inclusive-maf', dest='maf_operator', action='store_const', const='>=', default='>',
                         help='Include equality for uniform_maf and union_maf. The default is strictly greater.')
        sub.add_argument('--mac', type=int, default=2)
        sub.add_argument('--min-haplotypes', type=int, default=2)
    counts = commands.add_parser('build-counts', help='write the chromosome catalog and counts once')
    counts.add_argument('--dataset')
    counts.add_argument('--dataset-release')
    legacy = commands.add_parser('build', help='write an original stand-alone component store')
    arm = commands.add_parser('build-arm', help='scan populations on a frozen grid using shared counts')
    for sub in (legacy, arm):
        sub.add_argument('--grid', required=True)
        sub.add_argument('--grid-sha256', required=True, help='expected scientific marker-identity checksum')
        sub.add_argument('--workers', type=int, default=4 if sub is arm else 1, choices=range(1, 5))
    arm.add_argument('--counts', required=True)
    arm.add_argument('--arm', required=True, help='scientific arm name shared across chromosomes')
    arm.add_argument('--reuse-arm', help='reuse verified population integrations from a compatible pilot arm')
    arm.add_argument('--population', action='append', help='population to scan, repeatable; default is the full panel')
    for sub in (freeze, count_grid, counts, legacy, arm):
        if sub is count_grid:
            sub.add_argument('counts')
        else:
            sub.add_argument('zarr')
            sub.add_argument('panel')
        sub.add_argument('output')
        sub.add_argument('--assembly', required=True)
    args = parser.parse_args(argv)
    invocation = list(sys.argv) if argv is None else list(map(str, argv))
    try:
        with report_failures(args.output, args.command, invocation) as context:
            if args.command == 'freeze-count-grid':
                context['input_shard'] = str(args.counts)
                print(freeze_count_grid(args.counts, args.assembly, args.rule, args.output, threshold=args.threshold,
                                        mac=args.mac, min_haplotypes=args.min_haplotypes, maf_operator=args.maf_operator))
                return
            context['input_shard'] = str(args.zarr)
            data = read_chromosome(args.zarr, args.panel, count_alleles=args.command != 'build-arm',
                                   on_chromosome=lambda chrom: context.update(chromosome=chrom))
            _match_assembly(data, args.assembly)
            if args.command == 'freeze-grid':
                info = data.legacy_af() if args.rule == 'legacy_alt_af' else None
                print(_select_and_freeze(data, args.assembly, args.rule, args.output, threshold=args.threshold,
                                         mac=args.mac, min_haplotypes=args.min_haplotypes,
                                         maf_operator=args.maf_operator, info_af=info))
            elif args.command == 'build-counts':
                build_counts(data, args.assembly, args.output, dataset=args.dataset, dataset_release=args.dataset_release)
            else:
                context['input_shard'] = str(args.grid)
                params = (data, args.assembly, args.grid, args.grid_sha256, args.output)
                if args.command == 'build-arm':
                    build_arm(*params, counts_path=args.counts, arm=args.arm, populations=args.population, workers=args.workers,
                              reuse_arm=args.reuse_arm)
                else:
                    build_store(*params, workers=args.workers)
    except InputError as exc:
        parser.exit(2, f'{parser.prog}: {exc}\n')


if __name__ == '__main__':
    main()

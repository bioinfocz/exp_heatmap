"""Score regions from population components using an exact per-pair autosomal background."""

import argparse
from copy import deepcopy
from dataclasses import dataclass
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from .component_store import ComponentStore, CountStore, HAP_STATS
from .normalize import ASC, DESC, RANK, ZSCORE, _fit_ranks, _fit_zscore
from .run_failure import report_failures
from .vnext_io import InputError, input_data, output_directory, scientific_hash, validate_label, write_json
from .vnext_stats import _positive_integer


AUTOSOMES = tuple(str(i) for i in range(1, 23))


def _autosome(label):
    value = str(label).removeprefix('chr')
    if value not in AUTOSOMES:
        raise InputError(f'Expected an autosome from 1 to 22, got {label!r}')
    return value


def _check_pin(value, name):
    if not isinstance(value, str) or not re.fullmatch(r'[0-9a-f]{64}', value):
        raise InputError(f'Expected a SHA-256 digest for {name}')


@dataclass(frozen=True)
class StoreRef:
    """One chromosome's immutable arm and marker pins. Paths in a catalog are relative to its file."""

    chromosome: str
    path: Path
    grid_checksum: str
    counts_path: Path | None = None
    count_grid_checksum: str | None = None

    def __post_init__(self):
        object.__setattr__(self, 'chromosome', _autosome(self.chromosome))
        _check_pin(self.grid_checksum, 'grid_checksum')
        if self.count_grid_checksum is not None:
            _check_pin(self.count_grid_checksum, 'count_grid_checksum')

    def open(self):
        store = ComponentStore(self.path, self.grid_checksum, counts_path=self.counts_path,
                               expected_count_grid_checksum=self.count_grid_checksum)
        if _autosome(store.meta['chromosome']) != self.chromosome:
            raise InputError(f'Store chromosome disagrees with catalog entry {self.chromosome}')
        return store


@dataclass(frozen=True)
class CountRef:
    """An FST chromosome can use only its shared counts and an optional independently frozen grid."""

    chromosome: str
    counts_path: Path
    count_grid_checksum: str
    frozen_grid: Path | None = None
    grid_checksum: str | None = None
    arm: str | None = None

    def __post_init__(self):
        object.__setattr__(self, 'chromosome', _autosome(self.chromosome))
        _check_pin(self.count_grid_checksum, 'count_grid_checksum')
        supplied = (self.frozen_grid is not None, self.grid_checksum is not None, self.arm is not None)
        if any(supplied):
            if not all(supplied):
                raise InputError('Supply frozen_grid, grid_checksum and arm together for a filtered count catalog')
            _check_pin(self.grid_checksum, 'grid_checksum')
            validate_label(self.arm, 'arm')

    def open(self):
        store = CountStore(self.counts_path, expected_count_grid_checksum=self.count_grid_checksum)
        if _autosome(store.chromosome) != self.chromosome:
            raise InputError(f'Count store chromosome disagrees with catalog entry {self.chromosome}')
        return store.fst_view(frozen_grid=self.frozen_grid, grid_checksum=self.grid_checksum, arm=self.arm)


def read_catalog(path):
    path = Path(path)
    with input_data(path):
        document = json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(document, dict) or not isinstance(document.get('chromosomes'), list):
        raise InputError(f'Expected a chromosomes array in {path}')
    refs = []
    for row in document['chromosomes']:
        if not isinstance(row, dict):
            raise InputError(f'Invalid chromosome specification in {path}')
        if 'path' in row:
            kind, required = StoreRef, {'chromosome', 'path', 'grid_checksum'}
            optional = {'counts_path', 'count_grid_checksum'}
        else:
            kind, required = CountRef, {'chromosome', 'counts_path', 'count_grid_checksum'}
            optional = {'frozen_grid', 'grid_checksum', 'arm'}
        if not required <= row.keys() or row.keys() - required - optional:
            raise InputError(f'Invalid chromosome specification in {path}')
        fields = dict(row)
        for key in ('path', 'counts_path', 'frozen_grid'):
            if fields.get(key) is None and key not in required:
                continue
            if not isinstance(fields[key], str) or not fields[key].strip():
                raise InputError(f'Expected a path for {key} in {path}')
            fields[key] = path.parent / fields[key]
        refs.append(kind(**fields))
    return refs


def _configuration(meta, stat, fst_grid):
    # Chromosome-specific marker and genotype digests are retained separately in the receipt.
    config = {'assembly': meta['assembly'], 'manifest_checksum': meta['manifest_checksum'], 'software': meta['software']}
    config.update(dataset=meta.get('dataset'), dataset_release=meta.get('dataset_release'))
    if stat != 'hudson_fst' or fst_grid == 'arm':
        frozen = meta['frozen_grid']
        config.update(arm=meta.get('arm'), selection=frozen['selection'], grid_source_manifest=frozen['source_manifest_checksum'])
    if stat == 'xpehh':
        config['integration'] = meta['integration']
    return config


def _eligible(values, status):
    return (status == 0) & np.isfinite(values)


def _rank_lookup(pooled, statistic):
    """FST often ties at millions of loci. Compress repeated values without changing either integer rank."""
    n = len(pooled)
    if statistic == 'hudson_fst' and n:
        starts = np.r_[0, 1 + np.flatnonzero(pooled[:-1] != pooled[1:])]
        if (2 * len(starts) + 1) * 8 < pooled.nbytes:
            values = pooled[starts]
            offsets = np.r_[starts, n]

            def score(x):
                ascending = 1 + offsets[np.searchsorted(values, x, side='left')]
                descending = 1 + n - offsets[np.searchsorted(values, x, side='right')]
                return -np.log10(ascending / n), -np.log10(descending / n)

            return score, {'representation': 'distinct_float64_and_offsets', 'bytes': values.nbytes + offsets.nbytes}
    return _fit_ranks(pooled), {'representation': 'sorted_float64', 'bytes': pooled.nbytes}


class PairBackground:
    """Fitted background for one ordered pair, statistic and configuration. Reuse for any number of regions."""

    def __init__(self, refs, snapshots, metadata, ranks, zscore):
        self._refs = refs
        self._snapshots = snapshots
        self._metadata = metadata
        self._ranks = ranks
        self._zscore = zscore

    @property
    def metadata(self):
        """Return a report without exposing the configuration used to issue regional queries."""
        return deepcopy(self._metadata)

    def score(self, values, status_codes):
        """Apply both rank tails and the z-score to eligible raw values from this pair and grid."""
        x = np.asarray(values, dtype=np.float64)
        status = np.asarray(status_codes)
        if x.ndim != 1 or status.shape != x.shape:
            raise InputError('Expected aligned one-dimensional scores and statuses')
        ok = _eligible(x, status)
        lower, upper, z = (np.full(x.shape, np.nan) for _ in range(3))
        if ok.any():
            if not self._metadata['ranking_denominator']:
                raise InputError('An empty fitted background cannot score eligible sites')
            eligible = x[ok]
            lower[ok], upper[ok] = self._ranks(eligible)
            z[ok], = self._zscore(eligible)
        return lower, upper, z

    def region(self, chromosome, start=None, end=None):
        """Return all marker identities inside a one-based inclusive interval, including split records."""
        chrom = _autosome(chromosome)
        if chrom not in self._refs:
            raise InputError(f'Chromosome {chrom} is outside this fitted background')
        if start is not None:
            _positive_integer(start, 'region start')
        if end is not None:
            _positive_integer(end, 'region end')
        if start is not None and end is not None and start > end:
            raise InputError('Region start exceeds its end')
        store = self._refs[chrom].open()
        if scientific_hash(store.meta) != self._snapshots[chrom]:
            raise InputError(f'Chromosome {chrom} store changed since this background was fitted')
        m = self._metadata
        statistic, a, b = m['statistic'], m['population_a'], m['population_b']
        pos, ref, alt = store.markers(statistic, fst_grid=m['fst_grid'])
        left = 0 if start is None else np.searchsorted(pos, start, side='left')
        right = len(pos) if end is None else np.searchsorted(pos, end, side='right')
        rows = slice(left, right)
        pair = store.pair(statistic, a, b, min_haplotypes=m['min_haplotypes'], negative_fst=m['negative_fst'],
                          fst_grid=m['fst_grid'], site_slice=rows)
        lower, upper, z = self.score(pair.values, pair.status_code)
        return pd.DataFrame({'CHROM': store.meta['chromosome'], 'variant_pos': pos[rows], 'REF': ref[rows].astype(str),
                             'ALT': alt[rows].astype(str), 'population_a': a, 'population_b': b,
                             statistic: pair.values, 'status_code': pair.status_code, ASC: lower, DESC: upper, ZSCORE: z})


def fit_background(refs, statistic, a, b, *, chromosomes=None, fst_grid='all', min_haplotypes=2, negative_fst='keep'):
    """Fit both tails and z on finite, status-zero sites; default coverage is exactly the 22 autosomes."""
    if statistic not in (*HAP_STATS, 'hudson_fst') or fst_grid not in ('all', 'arm') or negative_fst not in ('keep', 'clip'):
        raise InputError('Unsupported statistic, FST grid or negative FST policy')
    _positive_integer(min_haplotypes, 'min_haplotypes')
    source = {}
    for ref in refs:
        if isinstance(ref, CountRef):
            if statistic != 'hudson_fst':
                raise InputError('A counts-only catalog entry can supply Hudson FST only')
            if fst_grid == 'arm' and ref.frozen_grid is None:
                raise InputError('FST on the arm requires a frozen grid and its checksum')
        if ref.chromosome in source:
            raise InputError(f'Duplicate chromosome {ref.chromosome} in component catalog')
        source[ref.chromosome] = ref
    expected = AUTOSOMES if chromosomes is None else tuple(_autosome(x) for x in chromosomes)
    if not expected or len(set(expected)) != len(expected):
        raise InputError('Expected a nonempty set of distinct background chromosomes')
    if source.keys() != set(expected):
        raise InputError(f'Background chromosome coverage differs: missing {sorted(set(expected) - source.keys())}, '
                         f'unexpected {sorted(source.keys() - set(expected))}')
    ordered = sorted(source, key=int)
    counts, grids, inputs, snapshots = {}, {}, {}, {}
    sizes = None
    pieces = []
    common = None
    for chrom in ordered:
        store = source[chrom].open()
        cfg = _configuration(store.meta, statistic, fst_grid)
        if common is not None and cfg != common:
            differences = [k for k in cfg if cfg[k] != common[k]]
            raise InputError(f'Incompatible {", ".join(differences)} on chromosome {chrom} for {statistic}')
        common = cfg
        pair = store.pair(statistic, a, b, min_haplotypes=min_haplotypes, negative_fst=negative_fst, fst_grid=fst_grid)
        current_sizes = {p: store.sample_count(p) for p in (a, b)}
        if sizes is not None and current_sizes != sizes:
            raise InputError(f'Inconsistent population sizes on chromosome {chrom}')
        sizes = current_sizes
        eligible = pair.values[_eligible(pair.values, pair.status_code)]
        pieces.append(eligible)
        counts[chrom] = len(eligible)
        grids[chrom] = (store.meta['count_grid_checksum'] if statistic == 'hudson_fst' and fst_grid == 'all'
                        else store.meta['frozen_grid']['grid_checksum'])
        inputs[chrom] = store.meta['genotype_checksum']
        snapshots[chrom] = scientific_hash(store.meta)
        del store, pair, eligible
    pooled = np.concatenate(pieces)
    pieces.clear()
    pooled.sort()
    zscore = _fit_zscore(pooled)
    rank, index = _rank_lookup(pooled, statistic)
    meta = {'population_a': a, 'population_b': b, 'statistic': statistic, 'fst_grid': fst_grid,
            'population_sizes': sizes, 'populations_n_10_to_14': [p for p, n in sizes.items() if 10 <= n < 15],
            'min_haplotypes': int(min_haplotypes), 'negative_fst': negative_fst, 'configuration': common,
            'chromosomes': ordered, 'grid_checksums': grids, 'genotype_checksums': inputs, 'store_metadata_checksums': snapshots,
            'eligibility': 'finite raw value and status_code == 0', 'eligible_per_chromosome': counts,
            'ranking_denominator': len(pooled), 'normalization_denominator': len(pooled), 'rank_index': index}
    return PairBackground(source, snapshots, meta, rank, zscore)


def _export_sidecar(meta, output):
    """Keep the original scoring background when a TSV contains just one interval."""
    chrom = output['chromosome']
    background = {key: meta[key] for key in ('chromosomes', 'grid_checksums', 'eligible_per_chromosome', 'eligibility')}
    background['total_eligible'] = meta['ranking_denominator']
    settings = {key: meta[key] for key in ('configuration', 'statistic', 'min_haplotypes', 'genotype_checksums')}
    if meta['statistic'] == 'hudson_fst':
        settings.update(fst_grid=meta['fst_grid'], negative_fst=meta['negative_fst'])
    record = {key: meta[key] for key in ('population_a', 'population_b', 'population_sizes', 'populations_n_10_to_14', 'statistic',
                                         'ranking_denominator', 'normalization_denominator')}
    record.update(output_stage='normalized', chromosome=chrom, row_count=output['rows'],
                  assembly=meta['configuration']['assembly'], grid_checksum=meta['grid_checksums'][chrom],
                  scientific_config_hash=scientific_hash(settings), ranking_background=background,
                  normalization_methods=[RANK, ZSCORE], settings=settings)
    if output['start'] is not None:
        record['exported_region'] = [output['start'], output['end']]
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalog', type=Path, help='JSON object with a chromosomes array of arm or counts-only records')
    parser.add_argument('output', type=Path, help='new output directory')
    parser.add_argument('--statistic', choices=(*HAP_STATS, 'hudson_fst'), required=True)
    parser.add_argument('--population-a', required=True)
    parser.add_argument('--population-b', required=True)
    parser.add_argument('--chromosomes', nargs='+', help='explicit chromosome set for a diagnostic background (default 1–22)')
    parser.add_argument('--region', nargs=3, action='append', metavar=('CHROM', 'START', 'END'), help='inclusive interval; repeatable')
    parser.add_argument('--fst-grid', choices=('all', 'arm'), default='all')
    parser.add_argument('--min-haplotypes', type=int, default=2)
    parser.add_argument('--negative-fst', choices=('keep', 'clip'), default='keep')
    args = parser.parse_args(argv)
    try:
        with report_failures(args.output, 'component-normalize', argv, statistic=args.statistic) as context:
            context.update(pair=(args.population_a, args.population_b), input_shard=str(args.catalog))
            refs = read_catalog(args.catalog)
            with output_directory(args.output) as out:
                background = fit_background(refs, args.statistic, args.population_a, args.population_b,
                                            chromosomes=args.chromosomes, fst_grid=args.fst_grid,
                                            min_haplotypes=args.min_haplotypes, negative_fst=args.negative_fst)
                metadata = background.metadata
                with input_data('requested regions'):
                    regions = [(c, int(left), int(right)) for c, left, right in args.region] if args.region else [
                        (c, None, None) for c in metadata['chromosomes']]
                outputs = []
                for i, (chrom, left, right) in enumerate(regions, 1):
                    context['chromosome'] = _autosome(chrom)
                    frame = background.region(chrom, left, right)
                    filename = f'chr{context["chromosome"]}.tsv' if not args.region else f'region-{i:04d}.tsv'
                    path = out / filename
                    frame.to_csv(path, sep='\t', index=False)
                    output = {'file': filename, 'chromosome': context['chromosome'], 'start': left, 'end': right, 'rows': len(frame)}
                    write_json(path.with_suffix('.json'), _export_sidecar(metadata, output))
                    outputs.append(output)
                write_json(out / 'background.json', dict(metadata, outputs=outputs))
    except InputError as exc:
        parser.exit(2, f'{parser.prog}: {exc}\n')


if __name__ == '__main__':
    main()

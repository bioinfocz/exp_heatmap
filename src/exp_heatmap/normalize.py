"""Normalize raw, ordered population-pair statistics on a declared set of chromosomes."""

from collections import defaultdict
from contextlib import ExitStack
from dataclasses import dataclass
import json
from pathlib import Path
import shutil
from urllib.parse import quote

import numpy as np
import pandas as pd

from .vnext_io import output_directory, run_provenance, scientific_hash, sha256_file, write_inventory, write_json
from .vnext_stats import STATUS_CODES


RANK = "empirical_rank_score"
ZSCORE = "genome_wide_zscore"
METHODS = (RANK, ZSCORE)
ASC = "-log10_rank_score_ascending"
DESC = "-log10_rank_score_descending"
CHUNK_ROWS = 100_000


@dataclass
class _Shard:
    path: Path
    meta: dict
    grids: dict
    columns: list


def _paths(inputs):
    if isinstance(inputs, (str, Path)):
        inputs = [inputs]
    files = set()
    for item in inputs:
        path = Path(item)
        candidates = sorted(path.rglob('*.tsv')) if path.is_dir() else [path]
        for candidate in candidates:
            if candidate.name == 'inventory.tsv' or candidate.name.startswith('.'):
                continue
            if candidate.suffix != '.tsv' or not candidate.is_file():
                raise ValueError(f'Expected a raw TSV file at {candidate}')
            target = candidate.resolve()
            if target in files:
                raise ValueError(f'Duplicate normalization input: {target}')
            files.add(target)
    if not files:
        raise ValueError('No raw TSV files found for normalization')
    return sorted(files)


def _read_shard(path):
    sidecar = path.with_suffix('.json')
    if not sidecar.is_file():
        raise ValueError(f'Missing raw-output sidecar {sidecar}')
    meta = json.loads(sidecar.read_text(encoding='utf-8'))
    required = ('population_a', 'population_b', 'statistic', 'assembly', 'scientific_config_hash')
    if not isinstance(meta, dict) or any(not isinstance(meta.get(k), str) or not meta[k] for k in required):
        raise ValueError(f'Incomplete pair/configuration metadata in {sidecar}; expected {required}')
    if meta.get('output_stage', 'raw') != 'raw':
        raise ValueError(f'normalize expects raw statistic outputs: {sidecar}')
    columns = pd.read_csv(path, sep='\t', nrows=0).columns.tolist()
    missing = {'CHROM', 'variant_pos', 'status_code', meta['statistic']} - set(columns)
    if missing:
        raise ValueError(f'Missing raw statistic columns {sorted(missing)} in {path}')
    if {ASC, DESC, ZSCORE}.intersection(columns):
        raise ValueError(f'Input {path} already contains normalized scores; supply the raw output')
    if ('REF' in columns) != ('ALT' in columns):
        raise ValueError(f'Input {path} requires both REF and ALT when specifying alleles')
    grids = meta.get('grid_checksums')
    if grids is None:
        chromosome = meta.get('chromosome')
        if chromosome is None:
            seen = set()
            for block in pd.read_csv(path, sep='\t', usecols=['CHROM'], dtype=str,
                                     keep_default_na=False, chunksize=CHUNK_ROWS):
                seen.update(block['CHROM'].unique())
            if len(seen) != 1:
                raise ValueError(f'{sidecar} needs a chromosome for an empty table or grid_checksums for multiple chromosomes')
            chromosome = seen.pop()
        grids = {str(chromosome): meta.get('grid_checksum')}
    if not isinstance(grids, dict) or not grids or any(
            not k or not isinstance(v, str) or not v for k, v in grids.items()):
        raise ValueError(f'Missing chromosome-specific grid checksum(s) in {sidecar}')
    declared = meta.get('chromosome')
    if declared is not None and set(grids) != {str(declared)}:
        raise ValueError(f'Conflicting chromosome declarations in {sidecar}')
    return _Shard(path, meta, grids, columns)


def _chunks(shard, usecols=None):
    stat = shard.meta['statistic']
    # Preserve text values such as population/contig IDs named "NA" or "01".
    types = dict.fromkeys(shard.columns, str)
    types.update({stat: 'float64', 'variant_pos': 'int64', 'status_code': 'int64'})
    return pd.read_csv(shard.path, sep='\t', usecols=usecols, dtype=types, keep_default_na=False,
                       na_values={stat: ['', 'NaN', 'nan', 'NA']}, float_precision='round_trip',
                       chunksize=CHUNK_ROWS)


def _check_loci(block, last, source):
    """Check genomic ordering and unique marker identities, including at a chunk boundary."""
    positions = block['variant_pos']
    start, end = positions.iloc[0], positions.iloc[-1]
    if start < 1 or not positions.is_monotonic_increasing or (last and start < last[0]):
        raise ValueError(f'Expected positive, sorted variant positions in {source}')
    keys = ['variant_pos', 'REF', 'ALT'] if 'REF' in block else ['variant_pos']
    repeated = positions.duplicated(keep=False)
    if repeated.any() and block.loc[repeated, keys].duplicated().any():
        raise ValueError(f'Duplicate marker identity in {source}')
    if last and start == last[0]:
        first_keys = set(block.loc[positions == start, keys].itertuples(index=False, name=None))
        if first_keys.intersection(last[1]):
            raise ValueError(f'Duplicate marker identity in {source}')
    end_keys = set(block.loc[positions == end, keys].itertuples(index=False, name=None))
    if last and end == last[0]:
        end_keys.update(last[1])
    return end, end_keys


def _fit(shards, statistic):
    pieces = []
    counts = {}
    eligible = {}
    for shard in shards:
        rows = 0
        last = {}
        for chrom in shard.grids:
            counts[chrom] = np.zeros(len(STATUS_CODES), dtype=np.int64)
            eligible[chrom] = 0
        keys = {'CHROM', 'variant_pos', 'REF', 'ALT', 'population_a', 'population_b', 'status_code', statistic}
        with _chunks(shard, usecols=keys.intersection(shard.columns)) as chunks:
            for frame in chunks:
                rows += len(frame)
                for field in ('population_a', 'population_b'):
                    if field in frame and not frame[field].eq(shard.meta[field]).all():
                        raise ValueError(f'{field} disagrees with sidecar in {shard.path}')
                for chrom, block in frame.groupby('CHROM', sort=False):
                    if chrom not in shard.grids:
                        raise ValueError(f'CHROM {chrom!r} disagrees with sidecar in {shard.path}')
                    last[chrom] = _check_loci(block, last.get(chrom), shard.path)
                    status = block['status_code'].to_numpy()
                    if status.min() < 0 or status.max() >= len(STATUS_CODES):
                        raise ValueError(f'Unknown status_code in {shard.path}')
                    counts[chrom] += np.bincount(status, minlength=len(STATUS_CODES))
                    raw = block[statistic].to_numpy()
                    valid = raw[(status == 0) & np.isfinite(raw)]
                    eligible[chrom] += valid.size
                    if valid.size:
                        pieces.append(valid)
        if shard.meta.get('row_count', rows) != rows:
            raise ValueError(f'row_count disagrees with TSV in {shard.path}')
    pooled = np.concatenate(pieces) if pieces else np.empty(0, dtype=np.float64)
    pieces.clear()
    pooled.sort()
    return pooled, counts, eligible


@dataclass
class _ZScale:
    exponent: int
    anchor: float
    mean_offset: float
    sd: float

    @classmethod
    def fit(cls, pooled):
        if not len(pooled) or pooled[0] == pooled[-1]:
            return None
        # Power-of-two scaling prevents overflow. Centering at an observed value
        # retains differences between adjacent large floating-point numbers.
        exponent = int(np.frexp(max(abs(pooled[0]), abs(pooled[-1])))[1])
        anchor = np.ldexp(pooled[len(pooled) // 2], -exponent)
        def centered_chunks():
            for i in range(0, len(pooled), CHUNK_ROWS):
                yield np.ldexp(pooled[i:i + CHUNK_ROWS], -exponent) - anchor
        mean_offset = sum(float(x.sum()) for x in centered_chunks()) / len(pooled)
        squared = 0.0
        for x in centered_chunks():
            x -= mean_offset
            squared += float(np.sum(x * x))
        return cls(exponent, anchor, mean_offset, np.sqrt(squared / len(pooled)))

    def transform(self, x):
        return (np.ldexp(x, -self.exponent) - self.anchor - self.mean_offset) / self.sd


def _transform(frame, statistic, pooled, methods, zscale):
    raw = frame[statistic].to_numpy()
    mask = (frame['status_code'].to_numpy() == 0) & np.isfinite(raw)
    x = raw[mask]
    n = len(pooled)
    if RANK in methods:
        for column, side in ((ASC, 'left'), (DESC, 'right')):
            values = np.full(len(frame), np.nan)
            if n:
                boundary = np.searchsorted(pooled, x, side=side)
                ranks = boundary + 1 if side == 'left' else n - boundary + 1
                values[mask] = -np.log10(ranks / n)
            frame[column] = values
    if ZSCORE in methods:
        values = np.full(len(frame), np.nan)
        if zscale is not None:
            values[mask] = zscale.transform(x)
        frame[ZSCORE] = values
    return frame


def _copy_counts(meta, source_dir, output, copied):
    counts = meta.get('population_counts')
    if not counts:
        return
    name = Path(counts['path'])
    src = (source_dir / name).resolve()
    if name.is_absolute() or not src.is_relative_to(source_dir) or not src.is_file():
        raise ValueError(f'Invalid population counts path {name} in {source_dir}')
    key = src, output
    if key not in copied:
        target = output / src.name
        if target.exists():
            # Different source directories can use the same basename. Keep distinct
            # archives addressable even when two pairs use different sample sets.
            checksum = sha256_file(src)
            if sha256_file(target) != checksum:
                target = target.with_name(f'{src.stem}-{checksum}{src.suffix}')
        if not target.exists():
            shutil.copyfile(src, target)
        copied[key] = target.name
    meta['population_counts'] = dict(counts, path=copied[key])


def _chrom_dir(chrom):
    return quote(chrom if chrom.startswith('chr') else f'chr{chrom}', safe='')


def normalize(inputs, output_dir, methods=METHODS, *, command=None):
    """Normalize eligible scores for each ordered pair/statistic across the supplied chromosomes.

    Supply raw pair TSV files or their directories. Each pair needs one grid per
    chromosome. A combined TSV may declare `grid_checksums` keyed by CHROM in its
    sidecar. Positions within each chromosome must be in genomic order. Missing
    chromosomes, duplicate grids, conflicting settings and reused outputs are errors.
    When several statistics or chromosomes are present, results are grouped into
    per-statistic and per-chromosome plotting directories, respectively.
    """
    if isinstance(methods, str):
        methods = [methods]
    methods = tuple(methods)
    if not methods or set(methods) - set(METHODS):
        raise ValueError(f'Choose one or more normalization methods from {METHODS}')
    methods = tuple(method for method in METHODS if method in methods)
    groups = defaultdict(list)
    backgrounds = defaultdict(set)
    paths = _paths(inputs)
    execution = dict(run_provenance(command), inputs=[str(p) for p in paths],
                     output=str(Path(output_dir).resolve()), methods=list(methods))
    for path in paths:
        shard = _read_shard(path)
        a, b, stat = (shard.meta[field] for field in ('population_a', 'population_b', 'statistic'))
        groups[(a, b, stat)].append(shard)
        backgrounds[stat].update(shard.grids)
    for stat, chroms in backgrounds.items():
        if len({_chrom_dir(chrom).casefold() for chrom in chroms}) != len(chroms):
            raise ValueError(f'Ambiguous chromosome labels for {stat}: {sorted(chroms)}')

    leaves = set()
    copied = {}
    with output_directory(output_dir) as stage:
        stage = Path(stage)
        for (a, b, stat), shards in sorted(groups.items()):
            # A scientific config hash excludes paths, timestamps and chromosome-specific grids.
            fields = ('assembly', 'dataset', 'dataset_release', 'scientific_config_hash', 'grid_rule')
            reference = shards[0].meta
            grids = {}
            for shard in shards:
                for field in fields:
                    if shard.meta.get(field) != reference.get(field):
                        raise ValueError(f'Incompatible {field} for ({a}, {b}, {stat}) in {shard.path}')
                if grids.keys() & shard.grids.keys():
                    raise ValueError(f'Duplicate chromosome grid for ({a}, {b}, {stat}): {shard.path}')
                grids.update(shard.grids)
            if set(grids) != backgrounds[stat]:
                raise ValueError(f'Missing chromosome(s) {sorted(backgrounds[stat] - set(grids))} for ({a}, {b}, {stat})')
            pooled, counts, eligible = _fit(shards, stat)
            zscale = _ZScale.fit(pooled) if ZSCORE in methods else None
            background = {'chromosomes': sorted(grids), 'grid_checksums': grids, 'eligible_per_chromosome': eligible,
                          'eligibility': 'status_code == 0 and finite raw statistic', 'total_eligible': len(pooled)}
            for shard in shards:
                with ExitStack() as stack:
                    handles = {}
                    for chrom, checksum in shard.grids.items():
                        output = stage
                        if len(backgrounds) > 1:
                            output /= 'stat-' + quote(stat, safe='')
                        if len(grids) > 1:
                            output /= _chrom_dir(chrom)
                        output.mkdir(parents=True, exist_ok=True)
                        leaves.add(output)
                        destination = output / shard.path.name
                        if destination.exists():
                            # Input directories can name different population pairs identically.
                            suffix = scientific_hash([a, b, stat])
                            destination = output / f'{shard.path.stem}-{suffix}.tsv'
                        handle = stack.enter_context(destination.open('x', encoding='utf-8', newline=''))
                        headers = list(shard.columns)
                        if RANK in methods:
                            headers.extend([ASC, DESC])
                        if ZSCORE in methods:
                            headers.append(ZSCORE)
                        pd.DataFrame(columns=headers).to_csv(handle, sep='\t', index=False)
                        handles[chrom] = handle
                        meta = dict(shard.meta, output_stage='normalized', chromosome=chrom, grid_checksum=checksum,
                                    row_count=int(counts[chrom].sum()), ranking_background=background,
                                    status_counts={key: int(counts[chrom][code]) for key, code in STATUS_CODES.items()},
                                    normalization_run=execution, normalization_methods=list(methods),
                                    normalization_denominator=len(pooled),
                                    ranking_denominator=len(pooled) if RANK in methods else None)
                        meta.pop('grid_checksums', None)
                        meta['normalization'] = {
                            'methods': list(methods), 'tie_method': 'minimum competition' if RANK in methods else None,
                            'zscore_ddof': 0 if ZSCORE in methods else None,
                            'zero_variance_zscore': 'NaN' if ZSCORE in methods else None,
                            'ineligible_transforms': 'NaN',
                        }
                        _copy_counts(meta, shard.path.parent, output, copied)
                        write_json(destination.with_suffix('.json'), meta)
                    with _chunks(shard) as chunks:
                        for frame in chunks:
                            scored = _transform(frame, stat, pooled, methods, zscale)
                            for chrom, block in scored.groupby('CHROM', sort=False):
                                block.to_csv(handles[chrom], sep='\t', index=False, header=False, na_rep='NaN')
        for leaf in sorted(leaves - {stage}):
            write_inventory(leaf)
        write_inventory(stage)
    return Path(output_dir)

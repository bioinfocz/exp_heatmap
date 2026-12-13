"""Normalize raw, ordered population-pair statistics on a declared set of chromosomes."""

from collections import defaultdict
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass
import json
from pathlib import Path
import shutil
from urllib.parse import quote

import numpy as np
import pandas as pd

from .run_failure import report_failures
from .vnext_io import InputError, input_data, grid_checksum, output_directory, run_provenance, scientific_hash, sha256_file, write_inventory, write_json
from .vnext_stats import STATUS_CODES, pair_polymorphic


RANK = "empirical_rank_score"
ZSCORE = "genome_wide_zscore"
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
        directory = path.is_dir()
        candidates = sorted(path.rglob('*.tsv')) if directory else [path]
        for candidate in candidates:
            relative = candidate.relative_to(path) if directory else Path(candidate.name)
            if candidate.name == 'inventory.tsv' or any(part.startswith('.') for part in relative.parts):
                continue
            if candidate.suffix != '.tsv' or not candidate.is_file():
                raise InputError(f'Expected a raw TSV file at {candidate}')
            target = candidate.resolve()
            if target in files:
                raise InputError(f'Duplicate normalization input: {target}')
            files.add(target)
    if not files:
        raise InputError('No raw TSV files found for normalization')
    return sorted(files)


def _read_shard(path, context):
    sidecar = path.with_suffix('.json')
    if not sidecar.is_file():
        raise InputError(f'Missing raw-output sidecar {sidecar}')
    with input_data(sidecar):
        meta = json.loads(sidecar.read_text(encoding='utf-8'))
    required = ('population_a', 'population_b', 'statistic', 'assembly', 'scientific_config_hash')
    if not isinstance(meta, dict) or any(not isinstance(meta.get(k), str) or not meta[k] for k in required):
        raise InputError(f'Incomplete pair/configuration metadata in {sidecar}; expected {required}')
    chrom = meta.get('chromosome')
    context.update(pair=(meta['population_a'], meta['population_b']), statistic=meta['statistic'],
                   chromosome=str(chrom) if chrom is not None else None)
    for field in ('settings', 'status_counts', 'software_versions', 'population_counts'):
        if field in meta and not isinstance(meta[field], dict):
            if field == 'population_counts' and meta[field] is None:
                continue
            raise InputError(f'Expected an object for {field} in {sidecar}')
    if meta.get('output_stage', 'raw') != 'raw':
        raise InputError(f'normalize expects raw statistic outputs: {sidecar}')
    with input_data(path):
        columns = pd.read_csv(path, sep='\t', nrows=0).columns.tolist()
    missing = {'CHROM', 'variant_pos', 'status_code', meta['statistic']} - set(columns)
    if meta['statistic'] == 'delta_daf' and 'pair_polymorphic' not in columns:
        missing.add('pair_polymorphic')
    if missing:
        raise InputError(f'Missing raw statistic columns {sorted(missing)} in {path}')
    if {ASC, DESC, ZSCORE}.intersection(columns):
        raise InputError(f'Input {path} already contains normalized scores; supply the raw output')
    if ('REF' in columns) != ('ALT' in columns):
        raise InputError(f'Input {path} requires both REF and ALT when specifying alleles')
    grids = meta.get('grid_checksums')
    if grids is None:
        chromosome = meta.get('chromosome')
        if chromosome is None:
            seen = set()
            with input_data(path), pd.read_csv(path, sep='\t', usecols=['CHROM'], dtype=str,
                                               keep_default_na=False, chunksize=CHUNK_ROWS) as chunks:
                for block in chunks:
                    seen.update(block['CHROM'].unique())
            if len(seen) != 1:
                raise InputError(f'{sidecar} needs a chromosome for an empty table or grid_checksums for multiple chromosomes')
            chromosome = seen.pop()
        grids = {str(chromosome): meta.get('grid_checksum')}
    if not isinstance(grids, dict) or not grids or any(
            not k or not isinstance(v, str) or not v for k, v in grids.items()):
        raise InputError(f'Missing chromosome-specific grid checksum(s) in {sidecar}')
    declared = meta.get('chromosome')
    if declared is not None and set(grids) != {str(declared)}:
        raise InputError(f'Conflicting chromosome declarations in {sidecar}')
    return _Shard(path, meta, grids, columns)


@contextmanager
def _chunks(shard, usecols=None):
    stat = shard.meta['statistic']
    # Preserve text values such as population/contig IDs named "NA" or "01".
    types = dict.fromkeys(shard.columns, str)
    types.update({stat: 'float64', 'variant_pos': 'int64', 'window_start': 'int64',
                  'window_end': 'int64', 'status_code': 'int64', 'pair_polymorphic': 'int64'})
    def decoded_chunks(reader):
        with input_data(shard.path):
            yield from reader

    with input_data(shard.path):
        reader = pd.read_csv(shard.path, sep='\t', usecols=usecols, dtype=types, keep_default_na=False,
                             na_values={stat: ['', 'NaN', 'nan', 'NA']}, float_precision='round_trip',
                             chunksize=CHUNK_ROWS)
    with reader:
        yield decoded_chunks(reader)


def _check_loci(block, last, source):
    """Check genomic ordering and unique marker identities, including at a chunk boundary."""
    positions = block['variant_pos']
    start, end = positions.iloc[0], positions.iloc[-1]
    if start < 1 or not positions.is_monotonic_increasing or (last and start < last[0]):
        raise InputError(f'Expected positive, sorted variant positions in {source}')
    keys = ['variant_pos', 'REF', 'ALT'] if 'REF' in block else ['variant_pos']
    repeated = positions.duplicated(keep=False)
    if repeated.any() and block.loc[repeated, keys].duplicated().any():
        raise InputError(f'Duplicate marker identity in {source}')
    if last and start == last[0]:
        first_keys = set(block.loc[positions == start, keys].itertuples(index=False, name=None))
        if first_keys.intersection(last[1]):
            raise InputError(f'Duplicate marker identity in {source}')
    end_keys = set(block.loc[positions == end, keys].itertuples(index=False, name=None))
    if last and end == last[0]:
        end_keys.update(last[1])
    return end, end_keys


def _counts_path(counts, source_dir, checksums):
    if not isinstance(counts, dict) or not isinstance(counts.get('path'), str):
        raise InputError(f'Invalid population counts reference in {source_dir}')
    name = Path(counts['path'])
    src = (source_dir / name).resolve()
    if name.is_absolute() or not src.is_relative_to(source_dir) or not src.is_file():
        raise InputError(f'Invalid population counts path {name} in {source_dir}')
    if src not in checksums:
        checksums[src] = sha256_file(src)
    if counts.get('sha256', checksums[src]) != checksums[src]:
        raise InputError(f'Population counts SHA-256 checksum disagrees with sidecar for {src}')
    return src


def _expected_markers(shard, verified, checksums):
    """Use the full input grid to validate site rows or complete-window endpoints."""
    if str(shard.meta.get('schema_version')) != '2' or len(shard.grids) != 1:
        return None
    chromosome, declared = next(iter(shard.grids.items()))
    companion = shard.meta.get('population_counts')
    if not companion:
        raise InputError(f'Missing per-population count archive in {shard.path.with_suffix(".json")}')
    source = _counts_path(companion, shard.path.parent, checksums)
    with input_data(source), np.load(source, allow_pickle=False) as archive:
        if not {'CHROM', 'variant_pos', 'REF', 'ALT', 'grid_checksum'} <= set(archive.files):
            raise InputError(f'Marker coordinates missing in population counts archive {source}')
        if str(archive['CHROM']) != chromosome or str(archive['grid_checksum']) != declared:
            raise InputError(f'Population counts grid differs from the declared chromosome/grid in {shard.path}')
        pos, ref, alt = (archive[name] for name in ('variant_pos', 'REF', 'ALT'))
        markers = {'variant_pos': pos, 'REF': ref, 'ALT': alt}
        if shard.meta['statistic'] == 'delta_daf':
            if not {'populations', 'AC', 'AN'} <= set(archive.files):
                raise InputError(f'Missing allele counts for delta_daf in {source}')
            pops = archive['populations'].tolist()
            a, b = (pops.index(shard.meta[key]) for key in ('population_a', 'population_b'))
            ac, an = archive['AC'], archive['AN']
            markers['pair_polymorphic'] = pair_polymorphic(ac[:, a], an[:, a], ac[:, b], an[:, b])
    key = source, shard.meta['assembly'], chromosome
    if key not in verified:
        with input_data(source):
            verified[key] = grid_checksum(shard.meta['assembly'], chromosome, pos, ref, alt)
    if verified[key] != declared:
        raise InputError(f'Population counts marker identities disagree with grid checksum in {shard.path}')
    if shard.meta['statistic'] != 'delta_tajima_d':
        return markers
    k = shard.meta.get('settings', {}).get('window_size')
    if type(k) is not int or k < 1:
        raise InputError(f'Declare the SNP window size in {shard.path.with_suffix(".json")}')
    stop = len(pos) // k * k
    start, end = slice(0, stop, k), slice(k - 1, stop, k)
    return {'variant_pos': pos[start], 'REF': ref[start], 'ALT': alt[start],
            'window_start': pos[start], 'window_end': pos[end]}


def _single_chrom(chromosomes):
    return next(iter(chromosomes)) if len(chromosomes) == 1 else None


def _eligible(frame, statistic):
    raw = frame[statistic].to_numpy()
    eligible = (frame['status_code'].to_numpy() == 0) & np.isfinite(raw)
    if statistic == 'delta_daf':
        polymorphic = frame['pair_polymorphic'].to_numpy()
        if not np.isin(polymorphic, (0, 1)).all():
            raise InputError('pair_polymorphic must be 0 or 1')
        eligible &= polymorphic == 1
    return eligible


def _fit(shards, statistic, verified_grids, checksums, context):
    pieces = []
    counts = {}
    eligible = {}
    for shard in shards:
        context.update(input_shard=str(shard.path), chromosome=_single_chrom(shard.grids))
        rows = 0
        expected = _expected_markers(shard, verified_grids, checksums)
        last = {}
        for chrom in shard.grids:
            counts[chrom] = np.zeros(len(STATUS_CODES), dtype=np.int64)
            eligible[chrom] = 0
        keys = {'CHROM', 'variant_pos', 'REF', 'ALT', 'window_start', 'window_end',
                'population_a', 'population_b', 'status_code', 'pair_polymorphic', statistic}
        with _chunks(shard, usecols=keys.intersection(shard.columns)) as chunks:
            for frame in chunks:
                if expected is not None:
                    selected = slice(rows, rows + len(frame))
                    for field, column in expected.items():
                        if field not in frame:
                            raise InputError(f'Missing {field} for declared marker grid in {shard.path}')
                        observed = frame[field].to_numpy(dtype='S' if field in ('REF', 'ALT') else None)
                        if not np.array_equal(observed, column[selected]):
                            raise InputError(f'{field} disagrees with the declared marker grid in {shard.path}')
                rows += len(frame)
                for field in ('population_a', 'population_b'):
                    if field in frame and not frame[field].eq(shard.meta[field]).all():
                        raise InputError(f'{field} disagrees with sidecar in {shard.path}')
                for chrom, block in frame.groupby('CHROM', sort=False):
                    context['chromosome'] = chrom
                    if chrom not in shard.grids:
                        raise InputError(f'CHROM {chrom!r} disagrees with sidecar in {shard.path}')
                    last[chrom] = _check_loci(block, last.get(chrom), shard.path)
                    status = block['status_code'].to_numpy()
                    if status.min() < 0 or status.max() >= len(STATUS_CODES):
                        raise InputError(f'Unknown status_code in {shard.path}')
                    counts[chrom] += np.bincount(status, minlength=len(STATUS_CODES))
                    raw = block[statistic].to_numpy()
                    valid = raw[_eligible(block, statistic)]
                    eligible[chrom] += valid.size
                    if valid.size:
                        pieces.append(valid)
                context['chromosome'] = _single_chrom(shard.grids)
        if expected is not None and rows != len(expected['variant_pos']):
            raise InputError(f'Row count disagrees with the declared marker grid in {shard.path}')
        if 'status_counts' in shard.meta:
            observed = sum((counts[chrom] for chrom in shard.grids), np.zeros(len(STATUS_CODES), dtype=np.int64))
            declared = shard.meta['status_counts']
            if any(declared.get(key, 0) != observed[code] for key, code in STATUS_CODES.items()):
                raise InputError(f'status_counts disagree with TSV in {shard.path}')
        if shard.meta.get('row_count', rows) != rows:
            raise InputError(f'row_count disagrees with TSV in {shard.path}')
    context.update(input_shard=None, chromosome=_single_chrom(counts))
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


def _fit_ranks(pooled):
    n = len(pooled)

    def scores(x):
        if not n:
            return np.empty(0), np.empty(0)
        ascending = 1 + np.searchsorted(pooled, x, side='left')
        descending = 1 + n - np.searchsorted(pooled, x, side='right')
        return -np.log10(ascending / n), -np.log10(descending / n)

    return scores


def _fit_zscore(pooled):
    scale = _ZScale.fit(pooled)

    def scores(x):
        return (np.full(len(x), np.nan) if scale is None else scale.transform(x),)

    return scores


# A method declares its output columns and fits a scorer once per reference distribution.
TRANSFORMS = {RANK: ((ASC, DESC), _fit_ranks), ZSCORE: ((ZSCORE,), _fit_zscore)}
METHODS = tuple(TRANSFORMS)


def _transform(frame, statistic, scorers):
    raw = frame[statistic].to_numpy()
    eligible = _eligible(frame, statistic)
    x = raw[eligible]
    for columns, score in scorers:
        for column, scores in zip(columns, score(x), strict=True):
            values = np.full(len(frame), np.nan)
            values[eligible] = scores
            frame[column] = values
    return frame


def _copy_counts(meta, source_dir, output, copied, checksums):
    counts = meta.get('population_counts')
    if not counts:
        return
    if counts.get('grid_checksum', meta['grid_checksum']) != meta['grid_checksum']:
        raise InputError(f'Population counts grid checksum disagrees with the marker grid in {source_dir}')
    src = _counts_path(counts, source_dir, checksums)
    checksum = checksums[src]
    key = src, output
    if key not in copied:
        target = output / src.name
        if target.exists() and sha256_file(target) != checksum:
            # Different source directories can use the same basename.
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
    with ExitStack() as run:
        context = run.enter_context(report_failures(output_dir, 'normalize', command))
        if isinstance(methods, str):
            methods = [methods]
        methods = tuple(methods)
        if not methods or set(methods) - set(METHODS):
            raise InputError(f'Choose one or more normalization methods from {METHODS}')
        methods = tuple(method for method in METHODS if method in methods)
        groups = defaultdict(list)
        backgrounds = defaultdict(dict)
        config = {}
        ancestry_by_chrom = {}
        software_versions = defaultdict(dict)
        paths = _paths(inputs)
        execution = dict(run_provenance(command), output=str(Path(output_dir).resolve()), methods=list(methods))
        for path in paths:
            context.update(input_shard=str(path), pair=None, statistic=None, chromosome=None)
            shard = _read_shard(path, context)
            a, b, stat = (shard.meta[field] for field in ('population_a', 'population_b', 'statistic'))
            context['chromosome'] = _single_chrom(shard.grids)
            groups[(a, b, stat)].append(shard)
            reference = config.setdefault(stat, shard.meta)
            for field in ('assembly', 'dataset', 'dataset_release', 'scientific_config_hash', 'grid_rule'):
                if shard.meta.get(field) != reference.get(field):
                    raise InputError(f'Incompatible {field} for shared {stat} background in {shard.path}')
            for software in ('exp_heatmap', 'scikit_allel'):
                version = shard.meta.get('software_versions', {}).get(software)
                if version is not None and software_versions[stat].setdefault(software, version) != version:
                    raise InputError(f'Incompatible {software} versions for shared {stat} background')
            if stat == 'delta_daf':
                provenance = shard.meta.get('ancestral_provenance')
                if not isinstance(provenance, dict) or len(shard.grids) != 1:
                    raise InputError(f'Expected one ancestral source per chromosome in {shard.path}')
                chrom = next(iter(shard.grids))
                fingerprint = provenance.get('orientation_sha256')
                if not fingerprint or ancestry_by_chrom.setdefault(chrom, fingerprint) != fingerprint:
                    raise InputError(f'Missing or conflicting ancestral orientations on chromosome {chrom}')
            for chrom, checksum in shard.grids.items():
                if backgrounds[stat].setdefault(chrom, checksum) != checksum:
                    raise InputError(f'Incompatible {stat} grid checksum on chromosome {chrom} in {shard.path}')
        context.update(input_shard=None, pair=None, statistic=None, chromosome=None)
        for stat, chroms in backgrounds.items():
            if len({_chrom_dir(chrom).casefold() for chrom in chroms}) != len(chroms):
                raise InputError(f'Ambiguous chromosome labels for {stat}: {sorted(chroms)}')

        leaves = set()
        copied = {}
        checksums = {}
        verified_grids = {}
        stage = run.enter_context(output_directory(output_dir))
        for (a, b, stat), shards in sorted(groups.items()):
            context.update(statistic=stat, pair=(a, b), chromosome=None, input_shard=None)
            grids = {}
            for shard in shards:
                if grids.keys() & shard.grids.keys():
                    raise InputError(f'Duplicate chromosome grid for ({a}, {b}, {stat}): {shard.path}')
                grids.update(shard.grids)
            if grids.keys() != backgrounds[stat].keys():
                raise InputError(f'Missing chromosome(s) {sorted(backgrounds[stat].keys() - grids.keys())} for ({a}, {b}, {stat})')
            pooled, counts, eligible = _fit(shards, stat, verified_grids, checksums, context)
            scorers = [(columns, fit(pooled)) for columns, fit in (TRANSFORMS[m] for m in methods)]
            group_run = dict(execution, inputs=[str(s.path) for s in shards])
            background = {'chromosomes': sorted(grids), 'grid_checksums': grids, 'eligible_per_chromosome': eligible,
                          'eligibility': 'status_code == 0 and finite raw statistic', 'total_eligible': len(pooled)}
            if stat == 'delta_daf':
                background['eligibility'] += ' and pair_polymorphic == 1'
                background['ancestral_orientation_sha256'] = ancestry_by_chrom
            for shard in shards:
                context.update(input_shard=str(shard.path), chromosome=_single_chrom(shard.grids))
                with ExitStack() as stack:
                    handles = {}
                    for chrom, checksum in shard.grids.items():
                        context['chromosome'] = chrom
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
                        headers = [*shard.columns, *(name for columns, _ in scorers for name in columns)]
                        pd.DataFrame(columns=headers).to_csv(handle, sep='\t', index=False)
                        handles[chrom] = handle
                        meta = dict(shard.meta, output_stage='normalized', chromosome=chrom, grid_checksum=checksum,
                                    row_count=int(counts[chrom].sum()), ranking_background=background,
                                    status_counts={key: int(counts[chrom][code]) for key, code in STATUS_CODES.items()},
                                    normalization_run=group_run, normalization_methods=list(methods),
                                    normalization_denominator=len(pooled),
                                    ranking_denominator=len(pooled) if RANK in methods else None)
                        meta.pop('grid_checksums', None)
                        meta['normalization'] = {
                            'methods': list(methods),
                            'rank_formula': '-log10(rank / n)' if RANK in methods else None,
                            'zscore_formula': '(raw - mean) / population_sd' if ZSCORE in methods else None,
                            'tie_method': 'minimum competition' if RANK in methods else None,
                            'zscore_ddof': 0 if ZSCORE in methods else None,
                            'zero_variance_zscore': 'NaN' if ZSCORE in methods else None,
                            'ineligible_transforms': 'NaN',
                        }
                        _copy_counts(meta, shard.path.parent, output, copied, checksums)
                        write_json(destination.with_suffix('.json'), meta)
                    context['chromosome'] = _single_chrom(shard.grids)
                    with _chunks(shard) as chunks:
                        for frame in chunks:
                            context['chromosome'] = _single_chrom(frame['CHROM'].unique())
                            scored = _transform(frame, stat, scorers)
                            for chrom, block in scored.groupby('CHROM', sort=False):
                                context['chromosome'] = chrom
                                block.to_csv(handles[chrom], sep='\t', index=False, header=False, na_rep='NaN')
                            context['chromosome'] = _single_chrom(shard.grids)
        context.update(input_shard=None, chromosome=None, pair=None, statistic=None)
        for leaf in sorted(leaves - {stage}):
            write_inventory(leaf)
        write_inventory(stage)
    return Path(output_dir)

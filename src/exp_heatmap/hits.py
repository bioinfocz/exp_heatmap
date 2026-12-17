"""Compare exact SNPs and fixed windows selected from two pooled score distributions."""

from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np

from .normalize import _ZScale
from .vnext_io import InputError, validate_label
from .vnext_stats import STATUS_CODES

STATISTICS = ('xpehh', 'xpnsl', 'hudson_fst', 'delta_daf')
PERCENTS = (1, 5)
LEADER_LIMIT = 50
WINDOW_SIZE_BP = 100_000
MIN_WINDOW_SITES = 10
_KEY_DTYPE = np.dtype([('pos', '<i8'), ('ref', 'S1'), ('alt', 'S1')])


def _keys(pos, ref, alt):
    """Use one uint64 per SNP when its position and both bases fit without truncation."""
    if not len(pos) or int(pos[-1]) < 1 << 48:
        return (pos.astype('u8') << np.uint64(16) |
                ref.view('u1').astype('u8') << np.uint64(8) | alt.view('u1'))
    keys = np.empty(len(pos), dtype=_KEY_DTYPE)
    keys['pos'], keys['ref'], keys['alt'] = pos, ref, alt
    return keys


def _unpack(keys):
    if keys.dtype == _KEY_DTYPE:
        return keys
    out = np.empty(len(keys), dtype=_KEY_DTYPE)
    out['pos'] = keys >> np.uint64(16)
    out['ref'] = (keys >> np.uint64(8)).astype('u1').view('S1')
    out['alt'] = keys.astype('u1').view('S1')
    return out


@dataclass
class _Block:
    pos: np.ndarray
    ref: np.ndarray
    alt: np.ndarray
    values: np.ndarray
    eligible: np.ndarray
    keys: np.ndarray


def _parse_block(chrom, block, statistic):
    daf = statistic == 'delta_daf'
    if not isinstance(block, tuple) or len(block) != (6 if daf else 5):
        extra = ', pair_polymorphic' if daf else ''
        raise InputError(f'Expected (pos, ref, alt, values, status{extra}) for chromosome {chrom}')
    arrays = tuple(np.asarray(x) for x in block)
    pos, ref, alt, values, status = arrays[:5]
    if any(x.ndim != 1 or x.shape != pos.shape for x in arrays):
        raise InputError(f'Expected equal length 1D arrays for chromosome {chrom}')
    if pos.dtype.kind not in 'iu' or (len(pos) and int(pos.max()) > np.iinfo(np.int64).max):
        raise InputError('Expected integer positions in the signed 64-bit range')
    pos = pos.astype(np.int64, copy=False)
    if len(pos) and (pos[0] < 1 or (pos[1:] < pos[:-1]).any()):
        raise InputError('Positions must be positive and nondecreasing')
    for alleles in (ref, alt):
        if alleles.dtype != np.dtype('S1') or not np.isin(alleles, [b'A', b'C', b'G', b'T']).all():
            raise InputError('REF and ALT must be single A/C/G/T bases with dtype S1')
    if (ref == alt).any():
        raise InputError('REF and ALT must differ')
    if status.dtype.kind not in 'iu' or (len(status) and (status.min() < 0 or status.max() >= len(STATUS_CODES))):
        raise InputError('Expected integer ExP status codes')
    if values.dtype.kind not in 'fiu':
        raise InputError('Expected numeric raw statistic values')
    values = values.astype(np.float64, copy=False)
    eligible = (status == 0) & np.isfinite(values)
    if daf:
        poly = arrays[5]
        if poly.dtype.kind not in 'biu' or not np.isin(poly, (0, 1)).all():
            raise InputError('Expected a binary pair_polymorphic mask for delta_daf')
        if (eligible & ((np.abs(values) > 1) | ((poly == 0) & (values != 0)))).any():
            raise InputError('Invalid delta_daf range or nonzero pair-invariant score')
        eligible &= poly != 0
    keys = _keys(pos, ref, alt)
    # Split records may arrive in different allele orders at the same coordinate.
    if (pos[1:] == pos[:-1]).any():
        order = np.argsort(keys, kind='stable')
        keys = keys[order]
        if (keys[1:] == keys[:-1]).any():
            raise InputError(f'Duplicate (position, REF, ALT) on chromosome {chrom}')
        pos, ref, alt, values, eligible = (x[order] for x in (pos, ref, alt, values, eligible))
    return _Block(pos, ref, alt, values, eligible, keys)


def _gap(a, b):
    if a is None or b is None:
        return None
    d = abs(float(a) - float(b))
    return d if np.isfinite(d) else None


def _score(value, scale):
    if value is not None and scale is not None:
        return float(scale.transform(np.array([value]))[0])
    return None


def _rank_score(rank, n):
    return float(-np.log10(rank / n)) if rank < n else 0.0


def _cutoff(pooled, scale, statistic, unit, tail, percent, *, nominal=None):
    n = len(pooled)
    # Integer ceiling avoids accidentally selecting eight of 140 sites at 5%.
    if nominal is None:
        nominal = (n * percent + 99) // 100
    ordered = pooled[::-1] if tail == 'upper' else pooled
    value = float(ordered[nominal - 1]) if nominal else None
    rank, selected, ties = None, 0, 0
    if nominal:
        left, right = (int(np.searchsorted(pooled, value, side)) for side in ('left', 'right'))
        ties = right - left
        selected = n - left if tail == 'upper' else right
        rank = selected - ties + 1
    z = _score(value, scale)
    row = dict(statistic=statistic, unit=unit, tail=tail, percent=percent, eligible_count=n,
               nominal_count=nominal, selected_count=selected, actual_fraction=selected / n if n else None,
               boundary_tie_count=ties, extra_tied_count=selected - nominal, cutoff_rank=rank,
               cutoff_value=value, cutoff_rank_score=_rank_score(rank, n) if nominal else None, cutoff_z_score=z)
    for label, i in [('nominal', nominal), ('post_tie', selected)]:
        other = ordered[i] if i < n else None
        row[label + '_raw_gap'] = _gap(value, other)
        row[label + '_z_gap'] = _gap(z, _score(other, scale))
    return row


def _selected(values, tail, cutoff):
    if cutoff is None:
        return np.zeros(len(values), dtype=bool)
    return values >= cutoff if tail == 'upper' else values <= cutoff


def _leaders(blocks, pooled, scale, statistic, tail, cuts, export_all):
    """Bound the preview even when millions of sites are tied at the last displayed score."""
    n = len(pooled)
    total = cuts[5]['selected_count']
    limit = total if export_all else min(LEADER_LIMIT, total)
    if not limit:
        return []
    ordered = pooled[::-1] if tail == 'upper' else pooled
    boundary = ordered[limit - 1]
    chunks = []
    remaining = limit
    for chrom, block in blocks.items():
        v = block.values
        better = v > boundary if tail == 'upper' else v < boundary
        idx = np.flatnonzero(block.eligible & better)
        if remaining:
            tied = np.flatnonzero(block.eligible & (v == boundary))[:remaining]
            remaining -= len(tied)
            idx = np.concatenate((idx, tied))
        if len(idx):
            chunks.append((np.full(len(idx), chrom, dtype=np.int64), block.pos[idx],
                           block.ref[idx], block.alt[idx], v[idx]))
    ch, pos, ref, alt, raw = (np.concatenate(part) for part in zip(*chunks))
    order = np.lexsort((alt, ref, pos, ch, -raw if tail == 'upper' else raw))[:limit]
    vals = raw[order]
    left = np.searchsorted(pooled, vals, 'left')
    right = np.searchsorted(pooled, vals, 'right')
    ranks = 1 + n - right if tail == 'upper' else 1 + left
    zs = scale.transform(ordered[:limit + 1]) if scale is not None else None
    rows = []
    for i, index in enumerate(order):
        rank, tied = int(ranks[i]), int(right[i] - left[i])
        rows.append(dict(
            statistic=statistic, tail=tail, order=i + 1, rank=rank, tie_count=tied,
            tie_truncated=rank + tied - 1 > limit, chromosome=int(ch[index]), pos=int(pos[index]),
            ref=ref[index].decode('ascii'), alt=alt[index].decode('ascii'), raw_value=float(vals[i]),
            rank_score=_rank_score(rank, n), z_score=None if zs is None else float(zs[i]),
            raw_gap=_gap(vals[i], ordered[i + 1]) if i + 1 < n else None,
            z_gap=_gap(zs[i], zs[i + 1]) if zs is not None and i + 1 < n else None,
            in_top_1_pct=i < cuts[1]['selected_count'], in_top_5_pct=True))
    return rows


@dataclass
class _Selection:
    """Ordered identities, eligibility and complete selections for one chromosome and unit."""
    keys: np.ndarray
    eligible: np.ndarray
    top: dict = field(default_factory=dict)
    site_counts: np.ndarray | None = None

    def count_sites(self, keys):
        if self.site_counts is None:
            return len(keys)
        return int(self.site_counts[np.searchsorted(self.keys, keys)].sum())


def _windows(block):
    bins = (block.pos - 1) // WINDOW_SIZE_BP
    present = np.unique(bins)
    use = block.eligible
    ids, starts, counts = np.unique(bins[use], return_index=True, return_counts=True)
    sizes = np.zeros(len(present), dtype=np.int64)
    sizes[np.searchsorted(present, ids)] = counts
    good = counts >= MIN_WINDOW_SITES
    vals = block.values[use]
    extrema = {'upper': np.maximum.reduceat(vals, starts)[good],
               'lower': np.minimum.reduceat(vals, starts)[good]}
    return _Selection(present, sizes >= MIN_WINDOW_SITES, site_counts=sizes), extrema


@dataclass(frozen=True)
class HitSummary:
    """Pooled cutoffs and site leaders, plus the complete selections used by compare()."""

    statistic: str
    assembly: str
    population_a: str
    population_b: str
    chromosomes: tuple
    tails: tuple
    eligible_sites: int
    eligible_windows: int
    cutoffs: list
    leaders: list
    _selections: dict = field(repr=False, compare=False)


def summarize(blocks, statistic, *, assembly, population_a, population_b, export_all=False):
    """Select top 1% and 5% sites and 100 kb windows for one ordered population pair.

    Pass a mapping from positive integer chromosome to (pos, ref, alt, raw, status)
    arrays. Supply one-based, sorted SNP positions and byte alleles of dtype S1.
    The keys explicitly declare the ranking background. Include empty blocks for
    analysed chromosomes with zero markers. Scores must be finite with status zero.
    For delta_daf append a sixth array, the binary pair_polymorphic mask.
    Only scores with pair_polymorphic equal to one qualify for delta_daf.

    The default leaders list contains at most 50 sites per tail. Set export_all
    to include all top 5% sites with ties. Neither choice limits compare().
    """
    parsed = _parse_blocks(blocks, statistic, assembly, population_a, population_b)
    return _summarize(parsed, _background(parsed), statistic, assembly, population_a, population_b, export_all)


def _parse_blocks(blocks, statistic, assembly, population_a, population_b):
    if statistic not in STATISTICS:
        raise InputError(f'Expected one of {STATISTICS}')
    for name, value in [('assembly', assembly), ('population_a', population_a), ('population_b', population_b)]:
        validate_label(value, name)
    if population_a == population_b:
        raise InputError('Expected two distinct populations')
    if not isinstance(blocks, Mapping) or not blocks:
        raise InputError('Expected a nonempty chromosome mapping')
    if any(isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer))
           or not 1 <= int(k) <= np.iinfo(np.int64).max for k in blocks):
        raise InputError('Expected positive integer chromosome keys')
    return {int(k): _parse_block(k, blocks[k], statistic) for k in sorted(blocks)}


def _background(parsed):
    windows, extrema = {}, {}
    for k, b in parsed.items():
        windows[k], extrema[k] = _windows(b)

    # Fit once over sites on every chromosome. Window z-scores use this same
    # scale, but window ranks use the distribution of eligible window extrema.
    pooled = np.concatenate([b.values[b.eligible] for b in parsed.values()])
    pooled.sort()
    return pooled, _ZScale.fit(pooled), windows, extrema


def _summarize(parsed, background, statistic, assembly, population_a, population_b, export_all=False):
    pooled, scale, windows, extrema = background
    chroms = tuple(parsed)
    tails = ('upper',) if statistic == 'hudson_fst' else ('upper', 'lower')
    sites = {k: _Selection(b.keys, b.eligible) for k, b in parsed.items()}
    cutoffs, leaders = [], []
    for tail in tails:
        peaks = np.sort(np.concatenate([extrema[k][tail] for k in chroms]))
        for unit, values in [('site', pooled), ('window', peaks)]:
            cuts = {p: _cutoff(values, scale, statistic, unit, tail, p) for p in PERCENTS}
            cutoffs.extend(cuts.values())
            if unit == 'site':
                leaders.extend(_leaders(parsed, pooled, scale, statistic, tail, cuts, export_all))
            for k, block in parsed.items():
                for p, cut in cuts.items():
                    cutoff = cut['cutoff_value']
                    if unit == 'site':
                        mask = block.eligible & _selected(block.values, tail, cutoff)
                        sites[k].top[tail, p] = block.keys[mask]
                    else:
                        keep = _selected(extrema[k][tail], tail, cutoff)
                        windows[k].top[tail, p] = windows[k].keys[windows[k].eligible][keep]
    return HitSummary(statistic, assembly, population_a, population_b, chroms, tails, len(pooled),
                      len(peaks), cutoffs, leaders, {'site': sites, 'window': windows})


def _lookup(keys, pool):
    if keys.dtype != pool.dtype:
        keys, pool = _unpack(keys), _unpack(pool)
    idx = np.searchsorted(pool, keys)
    found = idx < len(pool)
    found[found] = pool[idx[found]] == keys[found]
    return found, idx


def _counts(primary, sensitivity, tail, percent):
    a, b = primary.top[tail, percent], sensitivity.top[tail, percent]
    present, idx = _lookup(a, sensitivity.keys)
    eligible = present.copy()
    eligible[present] = sensitivity.eligible[idx[present]]
    common, _ = _lookup(a, b)
    shared = a[common]
    return dict(primary_eligible=int(primary.eligible.sum()), sensitivity_eligible=int(sensitivity.eligible.sum()),
                primary_selected=len(a), sensitivity_selected=len(b), recovered=len(shared),
                absent=int((~present).sum()), ineligible=int((present & ~eligible).sum()),
                below_cutoff=int((eligible & ~common).sum()),
                primary_selected_sites=primary.count_sites(a), sensitivity_selected_sites=sensitivity.count_sites(b),
                recovered_sites_primary=primary.count_sites(shared), recovered_sites_sensitivity=sensitivity.count_sites(shared))


def _row(statistic, chrom, tail, percent, unit, counts):
    a, b = counts['primary_selected'], counts['sensitivity_selected']
    common = counts['recovered']
    union = a + b - common
    n, m = counts['primary_eligible'], counts['sensitivity_eligible']
    return dict(statistic=statistic, chromosome=chrom, tail=tail, percent=percent, unit=unit, **counts,
                primary_actual_fraction=a / n if n else None, sensitivity_actual_fraction=b / m if m else None,
                union=union, recovery=common / a if a else None, jaccard=common / union if union else None,
                lost_window_eligibility=counts['ineligible'] if unit == 'window' else None)


def compare(primary, sensitivity):
    """Return pooled and chromosome-level counts, directional recovery and Jaccard.

    Pair, direction, assembly, statistic and chromosome coverage must match.
    The marker sets can differ. Each missing primary hit is classified as
    absent, present but ineligible, or eligible but below the new cutoff.
    """
    if not isinstance(primary, HitSummary) or not isinstance(sensitivity, HitSummary):
        raise InputError('Expected two HitSummary objects from summarize()')
    for key in ('statistic', 'assembly', 'population_a', 'population_b', 'chromosomes'):
        if getattr(primary, key) != getattr(sensitivity, key):
            raise InputError(f'Incompatible {key} in hit comparison')
    rows = []
    for unit in ('site', 'window'):
        for tail in primary.tails:
            for percent in PERCENTS:
                parts = {k: _counts(primary._selections[unit][k], sensitivity._selections[unit][k], tail, percent)
                         for k in primary.chromosomes}
                totals = {key: sum(c[key] for c in parts.values()) for key in next(iter(parts.values()))}
                rows.append(_row(primary.statistic, 'all', tail, percent, unit, totals))
                rows.extend(_row(primary.statistic, k, tail, percent, unit, counts) for k, counts in parts.items())
    return rows

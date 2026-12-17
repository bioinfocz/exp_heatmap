"""Follow the same primary hits through rescoring, competition and list expansion."""

from collections import defaultdict
from dataclasses import dataclass, replace

import numpy as np

from .hits import (
    HitSummary, PERCENTS, _background, _cutoff, _lookup, _parse_blocks, _selected,
    _summarize, compare,
)
from .vnext_io import InputError


@dataclass(frozen=True)
class Decomposition:
    """Endpoint summaries, extended comparison rows and intermediate cutoff records."""

    primary: HitSummary
    sensitivity: HitSummary
    comparison: list
    cutoffs: list


def _shared(primary, sensitivity):
    """Align the two sets of eligible scores on exact chromosome/position/allele keys."""
    old, new = {}, {}
    for chrom, first in primary.items():
        second = sensitivity[chrom]
        present, idx = _lookup(first.keys, second.keys)
        use = present & first.eligible
        use[present] &= second.eligible[idx[present]]
        # Keep the original genomic order. Only shared scores contribute to either
        # background, including the ten-site minimum and extrema for windows.
        values = np.full(len(use), np.nan)
        values[use] = second.values[idx[use]]
        old[chrom] = replace(first, eligible=use)
        new[chrom] = replace(first, eligible=use, values=values)
    return old, new


def _controls(fixed, full, background):
    """Use C with B's site budget (K), or C's extrema in B's window set (B2)."""
    pooled, scale, windows, extrema = background
    eligible = fixed.eligible_sites
    selected, cutoffs = {}, []
    for tail in fixed.tails:
        # A window can qualify on both endpoints with fewer than ten shared SNPs.
        # Only windows qualifying on the intersection enter B2.
        peaks = {}
        for chrom, window in windows.items():
            shared = fixed._selections['window'][chrom]
            keys = shared.keys[shared.eligible]
            idx = np.searchsorted(window.keys[window.eligible], keys)
            peaks[chrom] = keys, extrema[chrom][tail][idx]
        ordered = np.sort(np.concatenate([v for _, v in peaks.values()]))
        for pct in PERCENTS:
            k = _cutoff(pooled, scale, fixed.statistic, 'site', tail, pct,
                        nominal=(eligible * pct + 99) // 100)
            b2 = _cutoff(ordered, scale, fixed.statistic, 'window', tail, pct)
            cutoffs.extend((dict(arm='K', **k), dict(arm='B2', **b2)))
            for chrom, block in full.items():
                mask = block.eligible & _selected(block.values, tail, k['cutoff_value'])
                selected['site', chrom, tail, pct] = block.keys[mask]
                keys, values = peaks[chrom]
                selected['window', chrom, tail, pct] = keys[_selected(values, tail, b2['cutoff_value'])]
    return selected, cutoffs


def _member(keys, pool):
    return _lookup(keys, pool)[0]


def _counts(a, a0, b, control, c, key, window):
    """Partition A hits by B and C membership. Unsupported hits have their own row counts."""
    original = a.top[key]
    common = b.keys[b.eligible]
    supported = _member(original, common)
    final = _member(original, c.top[key])
    rescored = _member(original, b.top[key])
    intermediate = _member(original, control)

    # Count gains in the other direction, distinguishing newly eligible from new.
    gained = c.top[key][~_member(c.top[key], original)]
    present, idx = _lookup(gained, a.keys)
    reranked = int(a.eligible[idx[present]].sum())

    counts = dict(
        shared_eligible=len(common), unsupported=int((~supported).sum()),
        recovered_unsupported=int((final & ~supported).sum()),
        a0_selected=len(a0.top[key]), b_selected=len(b.top[key]),
        a_in_a0=int(_member(original, a0.top[key]).sum()),
        a0_in_b=int(_member(a0.top[key], b.top[key]).sum()),
        kept_b=int(rescored.sum()),
        continuous=int((rescored & final).sum()),
        lost_late=int((rescored & ~final).sum()),
        returned=int((supported & ~rescored & final).sum()),
        neither=int((supported & ~rescored & ~final).sum()),
        gain_added=int((~present).sum()), gain_newly_eligible=int(present.sum()) - reranked,
        gain_reranked=reranked,
    )
    if window:
        counts.update(b2_selected=len(control), kept_b2=int(intermediate.sum()))
        paths = 4 * rescored[supported] + 2 * intermediate[supported] + final[supported]
        counts.update({f'b{i:03b}': int(n) for i, n in enumerate(np.bincount(paths, minlength=8))})
    else:
        counts.update(k_selected=len(control), kept_k=int(intermediate.sum()),
                      regained=int((final & ~intermediate).sum()))
    return counts


def _extend(rows, stages, controls):
    parts = defaultdict(dict)
    for row in rows:
        unit, chrom = row['unit'], row['chromosome']
        key = row['tail'], row['percent']
        if chrom != 'all':
            selections = [summary._selections[unit][chrom] for summary in stages]
            a, a0, b, c = selections
            control = controls[unit, chrom, row['tail'], row['percent']]
            parts[unit, key][chrom] = _counts(a, a0, b, control, c, key, unit == 'window')

    # Use the same columns for both units. A blank is different from a zero.
    for row in rows:
        unit, chrom = row['unit'], row['chromosome']
        by_chrom = parts[unit, (row['tail'], row['percent'])]
        if chrom == 'all':
            counts = {k: sum(c[k] for c in by_chrom.values()) for k in next(iter(by_chrom.values()))}
        else:
            counts = by_chrom[chrom]
        n, recovered = row['primary_selected'], row['recovered']
        row.update(exact_recovery=int(recovered == n) if n else None,
                   at_least_95pct=int(100 * recovered >= 95 * n) if n else None,
                   reverse_overlap=recovered / row['sensitivity_selected'] if row['sensitivity_selected'] else None)
        row.update(counts)
        for k in ('k_selected', 'kept_k', 'regained', 'b2_selected', 'kept_b2', *(f'b{i:03b}' for i in range(8))):
            row.setdefault(k, None)


def decompose(primary, sensitivity, statistic, *, assembly, population_a, population_b):
    """Decompose a comparison of raw chromosome blocks as specified by hits.summarize.

    A and C are the ordinary endpoints. A0 and B rank original and alternative
    scores on the same eligible SNPs. K ranks all alternative sites at the A0
    nominal budget. B2 reselects peaks within the B windows using all C sites.
    All selections are pooled before counting by chromosome.
    """
    args = statistic, assembly, population_a, population_b
    left, right = (_parse_blocks(blocks, *args) for blocks in (primary, sensitivity))
    if left.keys() != right.keys():
        raise InputError('Incompatible chromosomes in hit comparison')
    a = _summarize(left, _background(left), *args)
    old, new = _shared(left, right)
    a0 = _summarize(old, _background(old), *args)
    b = _summarize(new, _background(new), *args)
    del old, new
    background = _background(right)
    c = _summarize(right, background, *args)
    controls, cuts = _controls(b, right, background)
    rows = compare(a, c)
    _extend(rows, (a, a0, b, c), controls)
    intermediate = [dict(arm=arm, **r) for arm, summary in [('A0', a0), ('B', b)] for r in summary.cutoffs]
    return Decomposition(a, c, rows, intermediate + cuts)

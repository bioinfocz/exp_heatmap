"""Independent, small set calculations for compare-hits --decompose."""

import numpy as np
import pytest

from exp_heatmap.hit_decomposition import decompose
from exp_heatmap.hits import compare, summarize
from exp_heatmap.vnext_io import InputError


PAIR = dict(assembly='GRCh38', population_a='A', population_b='B')


def block(values, positions=None, status=None):
    n = len(values)
    pos = np.arange(1, n + 1) if positions is None else np.asarray(positions, dtype='i8')
    codes = np.zeros(n, dtype='u1') if status is None else np.asarray(status, dtype='i4')
    return pos, np.full(n, b'A'), np.full(n, b'C'), np.asarray(values, dtype=float), codes


def row(result, unit='site', tail='upper', percent=1, chrom='all'):
    return next(r for r in result.comparison if (r['unit'], r['tail'], r['percent'], r['chromosome'])
                == (unit, tail, percent, chrom))


def test_same_recovery_can_hide_replacements_and_list_growth():
    # A has sites 1,2. B keeps 1 and promotes 3. K contains new site 201
    # and 1. C admits 3 and restores 2 when the nominal list grows to four.
    a = {1: block([9, 8] + [0] * 198)}
    c = {1: block([9, 7, 8] + [0] * 197 + [10] + [0] * 199)}
    result = decompose(a, c, 'xpehh', **PAIR)
    r = row(result)
    assert (r['a_in_a0'], r['kept_b'], r['kept_k'], r['recovered']) == (2, 1, 1, 2)
    assert (r['continuous'], r['lost_late'], r['returned'], r['neither']) == (1, 0, 1, 0)
    assert (r['regained'], r['gain_added'], r['gain_newly_eligible'], r['gain_reranked']) == (1, 1, 0, 1)
    assert r['exact_recovery'] == r['at_least_95pct'] == 1
    assert r['reverse_overlap'] == .5
    assert row(result, 'window')['k_selected'] is None
    assert r['b2_selected'] is None


def test_cutoff_uses_nominal_shared_count_and_includes_full_ties():
    primary = {1: block([9] * 30 + [2] * 70)}
    other = {1: block([8, 8] + [0] * 98 + [8] + [0] * 99)}
    result = decompose(primary, other, 'hudson_fst', **PAIR)
    k = next(x for x in result.cutoffs if x['arm'] == 'K' and x['percent'] == 1)
    assert (k['nominal_count'], k['selected_count'], k['extra_tied_count']) == (1, 3, 2)
    assert k['cutoff_value'] == 8 and k['nominal_raw_gap'] == 0
    assert row(result)['kept_k'] == 2
    assert row(result)['exact_recovery'] == 0
    assert {r['tail'] for r in result.comparison} == {'upper'}


def test_restoring_places_can_look_like_a_return_even_when_scores_never_changed():
    scores = list(range(10, 0, -1)) + [0] * 990
    a = {1: block(scores)}
    c = {1: block(scores, [*range(1, 501), *range(1001, 1501)])}
    r = row(decompose(a, c, 'xpehh', **PAIR))
    assert r['primary_selected'] == r['recovered'] == r['sensitivity_selected'] == 10
    assert r['a_in_a0'] == r['a0_selected'] == r['a0_in_b'] == r['kept_k'] == 5
    assert r['returned'] == r['regained'] == 5 and not r['unsupported']


def test_one_more_nominal_place_can_recover_an_entire_tie():
    scores = [.8] * 60 + [.1] * 940
    r = row(decompose({1: block(scores)}, {1: block(scores + [1.] * 10)}, 'hudson_fst', **PAIR))
    assert r['kept_k'] == 0 and r['k_selected'] == 10
    assert r['sensitivity_selected'] == 70
    assert r['kept_b'] == r['continuous'] == r['regained'] == 60


def test_too_few_shared_sites_can_still_recover_a_window():
    a = {1: block(range(10))}
    c = {1: block(range(10), range(2, 12))}
    r = row(decompose(a, c, 'xpnsl', **PAIR), 'window')
    assert r['unsupported'] == r['recovered_unsupported'] == r['recovered'] == 1
    assert not r['absent'] and not r['ineligible']
    assert r['returned'] == r['continuous'] == r['kept_b2'] == 0


def test_opposite_alleles_empty_support_and_zero_place_control():
    pos, ref, alt, x, codes = block([1], [2**48])
    a = {1: (pos, ref, alt, x, codes), 2: block([])}
    c = {1: (pos, alt, ref, x, codes), 2: block([8])}
    result = decompose(a, c, 'xpehh', **PAIR)
    r = row(result)
    assert r['unsupported'] == r['absent'] == r['gain_added'] == 1
    assert r['shared_eligible'] == r['k_selected'] == r['returned'] == 0
    k = next(x for x in result.cutoffs if x['arm'] == 'K')
    assert k['eligible_count'] == 2 and k['nominal_count'] == 0
    assert k['cutoff_value'] is k['cutoff_rank'] is k['post_tie_raw_gap'] is None
    assert row(result, chrom=2)['exact_recovery'] is row(result, chrom=2)['at_least_95pct'] is None
    with pytest.raises(InputError, match='chromosomes'):
        decompose(a, {1: c[1]}, 'xpehh', **PAIR)


def test_delta_daf_needs_explicit_pair_polymorphism_and_keeps_variable_zeros():
    raw = block([0, 1, -1, 0, np.nan], [1, 2, 3, 4, 5], [0, 0, 0, 0, 5])
    data = {1: (*raw, [0, 1, 1, 1, 1])}
    report = decompose(data, data, 'delta_daf', **PAIR)
    assert row(report)['primary_eligible'] == 3
    assert [r['raw_value'] for r in report.primary.leaders] == [1, -1]
    assert row(report, tail='lower')['continuous'] == 1
    for bad in (raw, (*raw, [0, 2, 1, 1, 1]), (*raw, [1, 0, 1, 1, 1])):
        with pytest.raises(InputError):
            decompose(data, {1: bad}, 'delta_daf', **PAIR)


def choose(scores, n, upper):
    if not n:
        return set()
    cut = sorted(scores.values(), reverse=upper)[n - 1]
    return {i for i, v in scores.items() if (v >= cut if upper else v <= cut)}


def windows(scores, upper):
    bins = {}
    for (chrom, pos), v in scores.items():
        bins.setdefault((chrom, (pos - 1) // 100_000), []).append(v)
    return {key: (max(v) if upper else min(v)) for key, v in bins.items() if len(v) >= 10}


@pytest.mark.parametrize('seed', [123, 457, 890])
def test_paths_match_sets_ranked_before_slicing(seed):
    rng = np.random.default_rng(seed)

    def inputs():
        data, eligible = {}, {}
        for chrom in (1, 2, 22):
            p = np.arange(1600)
            p = 1 + (p // 16) * 100_000 + p % 16
            p = p[rng.random(len(p)) > .10]
            v = rng.integers(-100, 100, len(p))
            status = rng.random(len(p)) < .07
            data[chrom] = block(v, p, status)
            eligible.update({(chrom, pos): val for pos, val, bad in zip(p, v, status) if not bad})
        return data, eligible

    first, a = inputs()
    last, c = inputs()
    common = a.keys() & c.keys()
    a0, b = [{i: scores[i] for i in common} for scores in (a, c)]
    result = decompose(first, last, 'xpehh', **PAIR)
    endpoints = compare(*(summarize(d, 'xpehh', **PAIR) for d in (first, last)))
    for r, old in zip(result.comparison, endpoints, strict=True):
        assert old.items() <= r.items()
        upper, p, ch = r['tail'] == 'upper', r['percent'], r['chromosome']
        win = r['unit'] == 'window'
        sets = (a, a0, b, c)
        sa, s0, sb, sc = [windows(s, upper) for s in sets] if win else sets

        def hits(scores, n=None):
            selected = choose(scores, ((len(scores) if n is None else n) * p + 99) // 100, upper)
            return {i for i in selected if ch == 'all' or i[0] == ch}

        orig, ref, fixed, final = map(hits, (sa, s0, sb, sc))
        valid = orig & sb.keys()
        assert r['a_in_a0'] == len(orig & ref)
        assert r['a0_in_b'] == len(ref & fixed)
        assert r['unsupported'] == len(orig - valid)
        assert r['recovered_unsupported'] == len((orig - valid) & final)
        assert r['continuous'] == len(valid & fixed & final)
        assert r['lost_late'] == len((valid & fixed) - final)
        assert r['returned'] == len((valid - fixed) & final)
        assert r['neither'] == len(valid - fixed - final)
        assert r['gain_added'] + r['gain_newly_eligible'] + r['gain_reranked'] == len(final - orig)
        if win:
            b2 = hits({i: sc[i] for i in sb})
            for path in range(8):
                code = f'{path:03b}'
                assert r['b' + code] == sum(''.join(str(int(i in s)) for s in (fixed, b2, final)) == code
                                            for i in valid)
        else:
            k = hits(sc, len(sb))
            assert r['kept_k'] == len(orig & k)
            assert r['regained'] == len((orig & final) - k)

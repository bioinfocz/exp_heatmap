"""Tests for genome-wide hit selection, 100 kb windows, and sensitivity comparisons."""

import json
import numpy as np
import pytest

from exp_heatmap.hits import compare, summarize
from exp_heatmap.normalize import _ZScale
from exp_heatmap.vnext_io import InputError


def _summary(blocks, statistic, **kw):
    return summarize(blocks, statistic, assembly="GRCh38", population_a="A", population_b="B", **kw)


def _block(positions, values, status=None, ref=None, alt=None):
    pos = np.asarray(positions, dtype=np.int64)
    n = len(pos)
    r = np.full(n, b'A', dtype='S1') if ref is None else np.asarray(ref, dtype='S1')
    a = np.full(n, b'G', dtype='S1') if alt is None else np.asarray(alt, dtype='S1')
    v = np.asarray(values, dtype=np.float64)
    st = np.zeros(n, dtype=np.uint8) if status is None else np.asarray(status, dtype=np.uint8)
    return (pos, r, a, v, st)


def _index(rows, *keys):
    out = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        assert key not in out, f'Duplicate row key {key}'
        out[key] = row
    return out


def _assert_json_safe(obj):
    dumped = json.dumps(obj, allow_nan=False)
    assert isinstance(dumped, str)


def test_ranks_zscores_exact_ceil_and_global_gaps():
    # 140 eligible sites checks exact integer ceil(0.05 * 140) == 7 (float 0.05 * 140 == 7.000000000000001).
    v1 = np.arange(1, 71, dtype=np.float64)
    v2 = np.concatenate([np.arange(71, 141, dtype=np.float64), [999.0, np.nan, np.inf]])
    st2 = np.concatenate([np.zeros(70, dtype=np.uint8), np.array([5, 0, 0], dtype=np.uint8)])
    blocks = {
        1: _block(np.arange(1, 71) * 100, v1),
        2: _block(np.arange(1, 74) * 100, v2, status=st2),
    }
    summary = _summary(blocks, 'xpehh')
    _assert_json_safe(summary.leaders)
    _assert_json_safe(summary.cutoffs)

    assert summary.eligible_sites == 140
    cutoffs = _index(summary.cutoffs, 'unit', 'tail', 'percent')
    c_u1 = cutoffs[('site', 'upper', 1)]
    c_u5 = cutoffs[('site', 'upper', 5)]
    c_l1 = cutoffs[('site', 'lower', 1)]
    c_l5 = cutoffs[('site', 'lower', 5)]

    assert c_u1['nominal_count'] == 2 and c_u1['selected_count'] == 2
    assert c_u5['nominal_count'] == 7 and c_u5['selected_count'] == 7
    assert c_l1['nominal_count'] == 2 and c_l1['selected_count'] == 2
    assert c_l5['nominal_count'] == 7 and c_l5['selected_count'] == 7
    assert c_u5['cutoff_value'] == 134.0 and c_l5['cutoff_value'] == 7.0
    assert c_u5['nominal_raw_gap'] == 1.0 and c_u5['post_tie_raw_gap'] == 1.0
    assert c_l5['nominal_raw_gap'] == 1.0 and c_l5['post_tie_raw_gap'] == 1.0

    # Verify z-scores match normalize._ZScale bit-for-bit.
    pooled = np.arange(1, 141, dtype=np.float64)
    scale = _ZScale.fit(pooled)
    upper_leaders = [r for r in summary.leaders if r['tail'] == 'upper']
    lower_leaders = [r for r in summary.leaders if r['tail'] == 'lower']
    assert len(upper_leaders) == 7 and len(lower_leaders) == 7

    assert upper_leaders[0]['raw_value'] == 140.0 and upper_leaders[0]['rank'] == 1
    assert upper_leaders[0]['in_top_1_pct'] is True and upper_leaders[2]['in_top_1_pct'] is False
    # Last selected site (7th, raw=134.0) reports gap to the first unselected site (8th, raw=133.0).
    assert upper_leaders[-1]['raw_value'] == 134.0 and upper_leaders[-1]['raw_gap'] == 1.0
    expected_z = scale.transform(np.array([140.0, 139.0]))
    assert upper_leaders[0]['z_score'] == float(expected_z[0])
    assert upper_leaders[0]['z_gap'] == abs(float(expected_z[0]) - float(expected_z[1]))

    assert lower_leaders[0]['raw_value'] == 1.0 and lower_leaders[0]['rank'] == 1
    assert lower_leaders[-1]['raw_value'] == 7.0 and lower_leaders[-1]['raw_gap'] == 1.0


def test_cutoff_ties_genomic_tie_breaking_and_export_all():
    # 100 sites: 60 tied at 10.0 across chroms 1 and 2, plus 40 distinct lower values (9.0 down to 1.2).
    pos1 = [10, 10, *range(20, 48)]
    ref1 = [b'A', b'A', *([b'C'] * 28)]
    alt1 = [b'T', b'G', *([b'T'] * 28)]  # split site at pos=10 in reverse allele order (T before G)
    val1 = [10.0] * 30
    pos2 = list(range(100, 170))
    val2 = [10.0] * 30 + [9.0 - 0.2 * i for i in range(40)]
    blocks = {
        2: _block(pos2, val2),  # intentionally unsorted dict key order
        1: _block(pos1, val1, ref=ref1, alt=alt1),
    }

    concise = _summary(blocks, 'hudson_fst', export_all=False)
    full = _summary(blocks, 'hudson_fst', export_all=True)
    _assert_json_safe(concise.leaders)
    _assert_json_safe(concise.cutoffs)
    _assert_json_safe(full.leaders)

    # Hudson FST interprets upper tail only.
    assert concise.tails == ('upper',)
    assert {r['tail'] for r in concise.leaders} == {'upper'}
    assert {r['tail'] for r in concise.cutoffs} == {'upper'}

    cutoffs = _index(concise.cutoffs, 'unit', 'tail', 'percent')
    c1 = cutoffs[('site', 'upper', 1)]
    c5 = cutoffs[('site', 'upper', 5)]
    assert c1['nominal_count'] == 1 and c1['selected_count'] == 60
    assert c5['nominal_count'] == 5 and c5['selected_count'] == 60
    assert c1['boundary_tie_count'] == 60 and c1['extra_tied_count'] == 59
    assert c5['extra_tied_count'] == 55
    assert c1['actual_fraction'] == pytest.approx(0.60)
    assert c1['nominal_raw_gap'] == 0.0 and c1['nominal_z_gap'] == 0.0
    assert c1['post_tie_raw_gap'] == pytest.approx(1.0)
    assert c1['post_tie_z_gap'] > 0.0

    # Display cap is 50 for concise, all 60 for export_all=True.
    assert len(concise.leaders) == 50
    assert len(full.leaders) == 60
    assert all(r['tie_truncated'] for r in concise.leaders)
    assert not any(r['tie_truncated'] for r in full.leaders)
    assert concise.leaders == [dict(r, tie_truncated=True) for r in full.leaders[:50]]

    # Split-site genomic tie-breaking places (chr1, pos=10, A, G) before (chr1, pos=10, A, T).
    assert (full.leaders[0]['chromosome'], full.leaders[0]['pos'], full.leaders[0]['ref'], full.leaders[0]['alt']) == (1, 10, 'A', 'G')
    assert (full.leaders[1]['chromosome'], full.leaders[1]['pos'], full.leaders[1]['ref'], full.leaders[1]['alt']) == (1, 10, 'A', 'T')
    # Sites 1..59 in the tied block have 0.0 gap; site 60 (last of block) has 1.0 gap to 9.0.
    assert all(r['raw_gap'] == 0.0 and r['z_gap'] == 0.0 and r['rank'] == 1 for r in full.leaders[:59])
    assert full.leaders[59]['raw_gap'] == pytest.approx(1.0) and full.leaders[59]['z_gap'] > 0.0

    # Display limit never alters overlap sets.
    assert compare(concise, full) == compare(full, full)
    comp = _index(compare(concise, full), 'unit', 'tail', 'percent', 'chromosome')
    assert comp[('site', 'upper', 1, 'all')]['primary_selected'] == 60
    assert comp[('site', 'upper', 1, 'all')]['recovery'] == 1.0


def test_site_outcomes_split_alleles_and_chromosome_slicing():
    # Primary: 100 eligible sites (50 on chr1, 50 on chr2).
    # Top 5% upper = 5 sites (all placed on chr1 so chr2 has 0 primary upper hits -> undefined recovery on chr2).
    # Primary chr1 split site at pos=500: (A, G) is top hit, (A, T) is low.
    p_pos1 = [500, 500, *[1000 + 10 * i for i in range(48)]]
    p_ref1 = [b'A', b'A', *([b'C'] * 48)]
    p_alt1 = [b'T', b'G', *([b'T'] * 48)]
    # Make chr1 upper top 5 (values 100, 99, 98, 97, 96):
    #   idx 1: (500, A, G) val=100 -> recovered in sensitivity (even with alleles stored in opposite order!)
    #   idx 2: (1000, C, T) val=99 -> recovered in sensitivity
    #   idx 3: (1010, C, T) val=98 -> absent from sensitivity
    #   idx 4: (1020, C, T) val=97 -> present in sensitivity but status=1 (ineligible)
    #   idx 5: (1030, C, T) val=96 -> present and eligible in sensitivity, but below cutoff
    p_val1 = [-50.0, 100.0, 99.0, 98.0, 97.0, 96.0, *[float(i) for i in range(44)]]
    p_pos2 = [1000 + 10 * i for i in range(50)]
    p_val2 = [float(i) for i in range(50)]  # max is 49.0 -> none in genome-wide top 5% upper!

    # Sensitivity: chr1 reverses split-site order at pos=500, drops pos=1010, masks pos=1020, lowers pos=1030,
    # and introduces 3 new high hits on chr2 so sensitivity has 5 top-5% upper hits (2 shared + 3 new).
    s_pos1 = [500, 500, 1000, 1020, 1030, *[1000 + 10 * i for i in range(4, 48)]]
    s_ref1 = [b'A', b'A', *([b'C'] * 47)]
    s_alt1 = [b'G', b'T', *([b'T'] * 47)]
    s_val1 = [100.0, -50.0, 99.0, 97.0, 1.0, *[float(i) for i in range(44)]]
    s_st1 = [0, 0, 0, 1, 0, *([0] * 44)]
    s_pos2 = [1000 + 10 * i for i in range(52)]
    s_val2 = [float(i) for i in range(49)] + [95.0, 96.0, 97.0]

    primary = _summary({1: _block(p_pos1, p_val1, ref=p_ref1, alt=p_alt1), 2: _block(p_pos2, p_val2)}, 'xpnsl')
    sens = _summary({1: _block(s_pos1, s_val1, status=s_st1, ref=s_ref1, alt=s_alt1), 2: _block(s_pos2, s_val2)}, 'xpnsl')
    comp = compare(primary, sens)
    _assert_json_safe(comp)

    by_key = _index(comp, 'unit', 'tail', 'percent', 'chromosome')
    all_u5 = by_key[('site', 'upper', 5, 'all')]
    c1_u5 = by_key[('site', 'upper', 5, 1)]
    c2_u5 = by_key[('site', 'upper', 5, 2)]

    # Verify all four exact outcomes on chr1 and overall.
    assert c1_u5['primary_selected'] == 5
    assert c1_u5['sensitivity_selected'] == 2
    assert (c1_u5['recovered'], c1_u5['absent'], c1_u5['ineligible'], c1_u5['below_cutoff']) == (2, 1, 1, 1)
    assert c1_u5['recovery'] == pytest.approx(2 / 5)
    assert c1_u5['jaccard'] == pytest.approx(2 / 5)

    # Chr2 has 0 genome-wide primary upper hits (no per-chrom reranking!), 3 sensitivity hits.
    assert c2_u5['primary_selected'] == 0 and c2_u5['sensitivity_selected'] == 3
    assert c2_u5['recovery'] is None
    assert c2_u5['jaccard'] == 0.0

    # Overall aggregates counts before computing fractions: 2 / 5 recovery, 2 / (5 + 5 - 2) = 2/8 Jaccard.
    assert all_u5['primary_selected'] == 5 and all_u5['sensitivity_selected'] == 5
    assert (all_u5['recovered'], all_u5['absent'], all_u5['ineligible'], all_u5['below_cutoff']) == (2, 1, 1, 1)
    assert all_u5['union'] == 8
    assert all_u5['recovery'] == pytest.approx(2 / 5)
    assert all_u5['jaccard'] == pytest.approx(2 / 8)


def test_fixed_100kb_windows_peak_shift_and_lost_eligibility():
    # Build 100 windows of 10 eligible sites each across chr1 (50 windows) and chr2 (50 windows) = 100 eligible windows.
    # Base-1 boundary check: window 0 is 1..100000, window 1 is 100001..200000.
    # Also add one ineligible window on chr1 with only 9 eligible sites (must NOT count as eligible).
    def make_windows(chrom_win_specs):
        out = {}
        for chrom, specs in chrom_win_specs.items():
            pos, val, st = [], [], []
            for w_bin, site_vals, statuses in specs:
                base = w_bin * 100_000 + 1
                for j, (v, s) in enumerate(zip(site_vals, statuses)):
                    pos.append(base + j * 100)
                    val.append(v)
                    st.append(s)
            out[chrom] = _block(pos, val, status=st)
        return out

    # Primary: 100 eligible windows (50 on chr1, 50 on chr2) -> top 5% = 5 windows, top 1% = 1 window.
    # Top 5 upper windows on chr1:
    #   bin 0 (max=100 at site 0): in sensitivity, peak moves to site 5 (different SNP!) -> window RECOVERED, site NOT recovered!
    #   bin 1 (max=99): in sensitivity, bin 1 has 0 markers -> window ABSENT.
    #   bin 2 (max=98): in sensitivity, bin 2 has 10 markers but 1 masked (only 9 eligible) -> LOST WINDOW ELIGIBILITY.
    #   bin 3 (max=97): in sensitivity, bin 3 has 10 eligible markers with low scores -> window BELOW CUTOFF.
    #   bin 4 (max=96): in sensitivity, bin 4 has max=96 at same SNP -> window RECOVERED.
    p_chr1 = [
        (0, [100.0] + [1.0] * 9, [0] * 10),
        (1, [99.0] + [1.0] * 9, [0] * 10),
        (2, [98.0] + [1.0] * 9, [0] * 10),
        (3, [97.0] + [1.0] * 9, [0] * 10),
        (4, [96.0] + [1.0] * 9, [0] * 10),
        *[(b, [float(b)] + [0.0] * 9, [0] * 10) for b in range(5, 50)],
        (60, [500.0] + [1.0] * 8, [0] * 9),  # only 9 eligible sites -> ineligible window despite 500.0!
    ]
    p_chr2 = [(b, [float(b)] + [0.0] * 9, [0] * 10) for b in range(50)]

    # Sensitivity: 98 eligible windows -> ceil(0.05 * 98) = 5 top windows.
    s_chr1 = [
        (0, [1.0] * 5 + [100.0] + [1.0] * 4, [0] * 10),  # peak shifted from pos 1 to pos 501 in same 100kb bin!
        # bin 1 completely absent
        (2, [98.0] + [1.0] * 9, [0] * 9 + [5]),  # 9 eligible sites -> lost window eligibility!
        (3, [0.5] * 10, [0] * 10),  # eligible, below cutoff
        (4, [96.0] + [1.0] * 9, [0] * 10),  # recovered
        *[(b, [float(b)] + [0.0] * 9, [0] * 10) for b in range(5, 50)],
    ]
    s_chr2 = [
        (0, [95.0] + [0.0] * 9, [0] * 10),
        (1, [94.0] + [0.0] * 9, [0] * 10),
        (2, [93.0] + [0.0] * 9, [0] * 10),
        *[(b, [float(b)] + [0.0] * 9, [0] * 10) for b in range(3, 50)],
    ]

    p_sum = _summary(make_windows({1: p_chr1, 2: p_chr2}), 'xpehh')
    s_sum = _summary(make_windows({1: s_chr1, 2: s_chr2}), 'xpehh')

    assert p_sum.eligible_windows == 100
    assert s_sum.eligible_windows == 98

    comp = _index(compare(p_sum, s_sum), 'unit', 'tail', 'percent', 'chromosome')
    w_all_5 = comp[('window', 'upper', 5, 'all')]
    w_all_1 = comp[('window', 'upper', 1, 'all')]
    s_all_1 = comp[('site', 'upper', 1, 'all')]

    # Top 1% window (bin 0) is 100% recovered even though peak jumped from pos 1 to pos 501!
    assert w_all_1['primary_selected'] == 1 and w_all_1['recovered'] == 1 and w_all_1['recovery'] == 1.0
    # At exact site level, top 1% of 1009 sites = 11 sites, and bin 0's peak site (pos 1) dropped below cutoff!
    assert s_all_1['below_cutoff'] >= 1

    # Top 5% window outcomes: 2 recovered (bins 0, 4), 1 absent (bin 1), 1 lost eligibility (bin 2), 1 below cutoff (bin 3).
    assert (w_all_5['recovered'], w_all_5['absent'], w_all_5['ineligible'], w_all_5['below_cutoff']) == (2, 1, 1, 1)
    assert w_all_5['lost_window_eligibility'] == 1
    assert w_all_5['recovery'] == pytest.approx(2 / 5)
    assert w_all_5['jaccard'] == pytest.approx(2 / 8)
    assert w_all_5['primary_selected_sites'] == 50
    assert w_all_5['recovered_sites_primary'] == 20
    assert w_all_5['recovered_sites_sensitivity'] == 20


def test_boundary_base1_window_assignment():
    # Position 100_000 belongs to bin 0 (1..100_000); position 100_001 belongs to bin 1 (100_001..200_000).
    pos = [*range(99_991, 100_001), *range(100_001, 100_011)]  # 10 sites in bin 0, 10 sites in bin 1
    vals = [1.0] * 10 + [5.0] * 10
    s = _summary({1: _block(pos, vals)}, 'hudson_fst')
    assert s.eligible_windows == 2


def test_empty_single_site_and_constant_value_edge_cases():
    # 1. Zero eligible sites (all masked or NaN)
    empty = _summary({1: _block([10, 20], [np.nan, 1.0], status=[0, 5])}, 'xpehh')
    _assert_json_safe(empty.leaders)
    _assert_json_safe(empty.cutoffs)
    assert empty.eligible_sites == 0 and empty.eligible_windows == 0
    assert empty.leaders == []
    assert all(c['actual_fraction'] is None and c['cutoff_value'] is None for c in empty.cutoffs)

    # 2. Single eligible site -> +0.0 rank score, None z-score and gaps
    one = _summary({1: _block([10], [2.5])}, 'hudson_fst')
    _assert_json_safe(one.leaders)
    _assert_json_safe(one.cutoffs)
    assert len(one.leaders) == 1
    lead = one.leaders[0]
    assert lead['rank'] == 1 and lead['rank_score'] == 0.0 and not np.signbit(lead['rank_score'])
    assert lead['z_score'] is None and lead['raw_gap'] is None and lead['z_gap'] is None

    # 3. Constant values (sd == 0) across 15 sites -> all tied, z undefined, nominal gap 0.0, post-tie gap None
    const = _summary({1: _block(np.arange(1, 16) * 10, np.full(15, 3.0))}, 'hudson_fst')
    _assert_json_safe(const.leaders)
    _assert_json_safe(const.cutoffs)
    cut = _index(const.cutoffs, 'unit', 'tail', 'percent')[('site', 'upper', 1)]
    assert cut['selected_count'] == 15 and cut['actual_fraction'] == 1.0
    assert cut['cutoff_z_score'] is None and cut['nominal_raw_gap'] == 0.0
    assert cut['nominal_z_gap'] is None and cut['post_tie_raw_gap'] is None
    assert const.leaders[0]['raw_gap'] == 0.0 and const.leaders[0]['z_gap'] is None
    assert const.leaders[-1]['raw_gap'] is None

    # 4. Empty vs non-empty comparison -> recovery None, jaccard 0.0; empty vs empty -> both None
    c_ee = _index(compare(empty, empty), 'unit', 'tail', 'percent', 'chromosome')
    assert c_ee[('site', 'upper', 1, 'all')]['recovery'] is None
    assert c_ee[('site', 'upper', 1, 'all')]['jaccard'] is None

    nonempty = _summary({1: _block([10, 20], [1.0, 2.0])}, 'xpehh')
    c_en = _index(compare(empty, nonempty), 'unit', 'tail', 'percent', 'chromosome')
    assert c_en[('site', 'upper', 1, 'all')]['recovery'] is None
    assert c_en[('site', 'upper', 1, 'all')]['jaccard'] == 0.0
    # A marker that is present but has no eligible score is counted separately.
    c_ne = _index(compare(nonempty, empty), 'unit', 'tail', 'percent', 'chromosome')
    assert c_ne[('site', 'upper', 1, 1)]['ineligible'] == 1
    assert c_ne[('site', 'upper', 1, 'all')]['recovery'] == 0.0


def test_input_validation_errors():
    valid = {1: _block([10, 20], [1.0, 2.0])}
    with pytest.raises(InputError):
        _summary({}, 'xpehh')
    with pytest.raises(InputError):
        _summary(valid, 'delta_daf')
    with pytest.raises(InputError):
        _summary({True: _block([10], [1.0])}, 'xpehh')
    with pytest.raises(InputError):
        _summary({0: _block([10], [1.0])}, 'xpehh')
    with pytest.raises(InputError):
        _summary({1: _block([20, 10], [1.0, 2.0])}, 'xpehh')
    with pytest.raises(InputError):
        # Duplicate (pos, ref, alt) identity
        _summary({1: _block([10, 10], [1.0, 2.0], ref=[b'A', b'A'], alt=[b'G', b'G'])}, 'xpehh')
    with pytest.raises(InputError):
        # Identical REF and ALT
        _summary({1: _block([10], [1.0], ref=[b'A'], alt=[b'A'])}, 'xpehh')
    with pytest.raises(InputError):
        # Wrong dtype for REF
        _summary({1: (np.array([10]), np.array(['A']), np.array([b'G'], dtype='S1'),
                                  np.array([1.0]), np.array([0], dtype=np.uint8))}, 'xpehh')

    s_xp = _summary(valid, 'xpehh')
    s_fst = _summary(valid, 'hudson_fst')
    with pytest.raises(InputError):
        compare(s_xp, s_fst)


def test_large_pos_structured_key_fallback_and_mixed_compare():
    # Positions >= 2^48 exercise the structured-key fallback and mixed uint64/struct comparison.
    big = (1 << 49) + 10
    p_sum = _summary({1: _block([10, big, big], [1.0, 9.0, 2.0], ref=[b'A', b'C', b'C'], alt=[b'G', b'T', b'A'])}, 'hudson_fst')
    s_sum = _summary({1: _block([10], [1.0], ref=[b'A'], alt=[b'G'])}, 'hudson_fst')
    comp = _index(compare(p_sum, s_sum), 'unit', 'tail', 'percent', 'chromosome')
    assert comp[('site', 'upper', 1, 'all')]['absent'] == 1
    comp2 = _index(compare(s_sum, p_sum), 'unit', 'tail', 'percent', 'chromosome')
    assert comp2[('site', 'upper', 1, 'all')]['below_cutoff'] == 1


def test_window_cutoff_ties_and_empty_chromosome_block():
    # 20 eligible windows across chrom 2 (chrom 1 is intentionally an empty block).
    # Top 5% of 20 windows is nominal 1, but 3 windows tie at max=50.0 -> all 3 retained!
    pos, val = [], []
    for b in range(20):
        base = b * 100_000 + 1
        peak = 50.0 if b < 3 else float(20 - b)
        for j in range(10):
            pos.append(base + j * 100)
            val.append(peak if j == 0 else 0.0)
    blocks = {
        1: _block([], []),
        2: _block(pos, val),
    }
    s = _summary(blocks, 'hudson_fst')
    _assert_json_safe(s.leaders)
    _assert_json_safe(s.cutoffs)
    w_cut = _index(s.cutoffs, 'unit', 'tail', 'percent')[('window', 'upper', 5)]
    assert w_cut['eligible_count'] == 20
    assert w_cut['nominal_count'] == 1 and w_cut['selected_count'] == 3
    assert w_cut['boundary_tie_count'] == 3 and w_cut['extra_tied_count'] == 2
    assert w_cut['nominal_raw_gap'] == 0.0 and w_cut['nominal_z_gap'] == 0.0
    assert w_cut['post_tie_raw_gap'] == pytest.approx(33.0)  # 50.0 - 17.0
    assert w_cut['post_tie_z_gap'] > 0.0

    comp = _index(compare(s, s), 'unit', 'tail', 'percent', 'chromosome')
    assert comp[('window', 'upper', 5, 1)]['primary_selected'] == 0
    assert comp[('window', 'upper', 5, 1)]['recovery'] is None
    assert comp[('window', 'upper', 5, 2)]['primary_selected'] == 3
    assert comp[('window', 'upper', 5, 'all')]['recovery'] == 1.0


def test_exact_parity_with_normalize_ranks_and_zscore():
    from exp_heatmap.normalize import _fit_ranks, _fit_zscore

    rng = np.random.default_rng(99)
    v1 = np.round(rng.standard_normal(120), 2)  # intentional ties
    v2 = np.round(rng.standard_normal(130), 2)
    blocks = {
        1: _block(np.arange(1, 121) * 100, v1),
        2: _block(np.arange(1, 131) * 100, v2),
    }
    pooled = np.sort(np.concatenate([v1, v2]))
    rank_fn = _fit_ranks(pooled)
    z_fn = _fit_zscore(pooled)

    s = _summary(blocks, 'xpehh', export_all=True)
    for row in s.leaders:
        x = np.array([row['raw_value']], dtype=np.float64)
        asc, desc = rank_fn(x)
        z, = z_fn(x)
        expected_rank = float(desc[0] if row['tail'] == 'upper' else asc[0])
        assert row['rank_score'] == (0.0 if expected_rank == 0.0 else expected_rank)
        assert row['z_score'] == (0.0 if float(z[0]) == 0.0 else float(z[0]))


def test_all_autosomes_with_over_a_million_sites():
    # 22 autosomes x 50,000 sites = 1,100,000 sites (smoke test for memory & speed without Python objects per site).
    rng = np.random.default_rng(2026)
    blocks = {}
    for chrom in range(1, 23):
        pos = np.arange(1, 50_001, dtype=np.int64) * 500
        vals = rng.standard_normal(50_000)
        blocks[chrom] = _block(pos, vals)
    s = _summary(blocks, 'xpehh', export_all=False)
    assert s.eligible_sites == 1_100_000
    assert len(s.leaders) == 100  # 50 upper + 50 lower
    comp = compare(s, s)
    _assert_json_safe(s.leaders)
    _assert_json_safe(s.cutoffs)
    _assert_json_safe(comp)
    by_key = _index(comp, 'unit', 'tail', 'percent', 'chromosome')
    assert by_key[('site', 'upper', 1, 'all')]['recovery'] == 1.0
    assert by_key[('window', 'lower', 5, 'all')]['jaccard'] == 1.0

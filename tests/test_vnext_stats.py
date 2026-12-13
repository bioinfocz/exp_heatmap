import allel
import numpy as np
import pytest

from exp_heatmap import vnext_stats as stats


def counts(ac, an, usable=None):
    ac = np.asarray(ac)
    an = np.broadcast_to(np.asarray(an), ac.shape)
    return stats.PopulationCounts(ac, an, an if usable is None else np.asarray(usable))


def test_called_alleles_include_partial_genotypes_and_exclude_missing():
    gt = np.array([[[0, -1], [1, 1]], [[-1, -1], [-1, -1]]], dtype="i1")
    pop = stats.count_population(gt)
    np.testing.assert_array_equal(pop.ac, [2, 0])
    np.testing.assert_array_equal(pop.an, [3, 0])
    np.testing.assert_array_equal(pop.usable_haps, [3, 0])
    np.testing.assert_array_equal(pop.subset([0]).as_allele_counts(), [[1, 2]])
    gt[0, 0, 0] = 2
    with pytest.raises(ValueError, match="biallelic"):
        stats.count_population(gt)


def test_inclusive_selectors_and_legacy_boundaries():
    pop = counts([1, 19, 0, 1, 2, 1, 0, 1, 1, 1], [20, 20, 0, 21, 40, 100, 10, 1, 99, 101])
    source = {'x': pop}
    for rule in ('uniform_maf', 'union_maf'):
        assert not stats.select_grid(source, rule).keep.any()
        inclusive = stats.select_grid(source, rule, maf_operator='>=')
        assert np.flatnonzero(inclusive.keep).tolist() == [0, 1, 4]
        one_percent = stats.select_grid(source, rule, threshold=.01, maf_operator='>=')
        assert np.flatnonzero(one_percent.keep).tolist() == [0, 1, 3, 4, 5, 8]
    assert np.flatnonzero(stats.select_grid(source, 'union_mac', mac=2).keep).tolist() == [4]
    with pytest.raises(stats.InputError, match='Only MAF'):
        stats.select_grid(source, 'legacy_alt_af', maf_operator='>=')
    with pytest.raises(stats.InputError, match='precision'):
        stats.minimum_maf(pop.ac, pop.an, 1, 10**20)


def test_grid_sensitivity_handles_fixed_differences_singletons_and_boundary_values():
    # Site 5 has frequencies 19/20 and 9/10. Each population carries one minor
    # copy. Only the inclusive difference clause admits this exact 5% spread.
    pops = {
        "A": counts([1, 0, 2, 20, 0, 19, 0, 0], [20, 20, 20, 20, 20, 20, 0, 20]),
        "B": counts([0, 100, 0, 100, 2, 9, 0, 1], [100, 100, 100, 100, 100, 10, 0, 100]),
    }
    cases = [
        ("none", {}, list(range(8))),
        ("uniform_maf", {"threshold": 0.05}, [1, 5]),
        ("uniform_maf", {"threshold": 0.01}, [1, 2, 4, 5]),
        ("union_maf", {"threshold": 0.01}, [0, 2, 4, 5]),
        ("union_mac", {"mac": 2}, [2, 4]),
        ("union_mac", {"mac": 3}, []),
        ("hybrid", {}, [1, 2, 5]),
    ]
    for rule, options, expected in cases:
        selected = stats.select_grid(pops, rule, **options)
        np.testing.assert_array_equal(np.flatnonzero(selected.keep), expected)
        np.testing.assert_array_equal(np.flatnonzero(selected.opposite_fixed), [1])
        np.testing.assert_array_equal(
            np.flatnonzero(selected.difference_only), [1, 5] if rule == "hybrid" else []
        )


def test_local_eligibility_and_global_pool_use_the_declared_denominators():
    pops = {"A": counts([0], 20), "B": counts([1], 1), "C": counts([1], 1)}
    assert stats.select_grid(pops, "uniform_maf").keep[0]
    assert not stats.select_grid(pops, "hybrid").keep[0]
    assert not stats.select_grid(pops, "hybrid").opposite_fixed[0]
    assert stats.select_grid(pops, "hybrid", min_haplotypes=1).difference_only[0]


def test_pooled_counts_accept_unsigned_storage():
    pop = counts(np.array([1, 0], dtype="u8"), np.array([5, 5], dtype="u8"))
    np.testing.assert_array_equal(stats.select_grid({"A": pop}, "uniform_maf").keep, [True, False])


def test_legacy_filter_reproduces_info_first_and_tagged_genotype_fallback():
    pop = {"P": counts([1, 20, 0], 20)}
    fallback = stats.select_grid(pop, "legacy_alt_af").keep
    np.testing.assert_array_equal(fallback, 1.0 - (20 - pop["P"].ac) / 20 > 0.05)
    # The tag converts INFO/AF to float64 before applying its strict comparison.
    info = np.array([[0.05, np.nan], [np.nan, np.nan], [0.8, np.nan]], dtype="f4")
    np.testing.assert_array_equal(stats.select_grid(pop, "legacy_alt_af", info_af=info).keep,
                                  [True, False, True])
    assert not stats.select_grid(pop, "legacy_alt_af", info_af=np.array([0.05, 0, 0])).keep[0]


@pytest.mark.parametrize("statistic", ["xpehh", "xpnsl"])
def test_haplotype_statistics_match_direct_backend_on_selected_grid(statistic):
    rng = np.random.default_rng(42)
    positions = np.arange(1, 151, 3)
    a = rng.integers(0, 2, size=(len(positions), 12), dtype=np.int8)
    b = rng.integers(0, 2, size=(len(positions), 10), dtype=np.int8)
    a[5] = 0
    b[5] = 0
    a[8, :3] = -1
    ca, cb = stats.count_population(a), stats.count_population(b)
    grid = stats.select_grid({"A": ca, "B": cb}, "union_mac", mac=3).keep
    assert not grid[5]
    pos = positions[grid]
    a, b = a[grid], b[grid]
    ca, cb = ca.subset(grid), cb.subset(grid)
    options = dict(use_threads=False)
    if statistic == "xpehh":
        mask = np.arange(pos[-1]) % 3 != 0
        mapping = pos ** 1.2 / 1e4
        options.update(map_pos=mapping, min_ehh=0.1, gap_scale=1, max_gap=8,
                       is_accessible=mask, include_edges=True)
        reference_options = {**options, "is_accessible": np.append(mask, False)}
        direct = allel.xpehh(a, b, pos, **reference_options)
        # In scikit-allel 1.3.13 accessibility takes precedence over gap scaling.
        alternative = allel.xpehh(a, b, pos, **{**reference_options, "gap_scale": None})
        np.testing.assert_array_equal(direct, alternative)
    else:
        direct = allel.xpnsl(a, b, **options)
    result = stats.compute_pair(statistic, pos, ca, cb, haplotypes_a=a, haplotypes_b=b, **options)
    np.testing.assert_allclose(result.values, np.where(np.isfinite(direct), direct, np.nan))
    np.testing.assert_array_equal(result.status_code == 0, np.isfinite(direct))
    assert result.status_code.dtype == np.uint8
    np.testing.assert_array_equal(result.start_index, np.arange(len(pos)))
    np.testing.assert_array_equal(result.start_index, result.end_index)


def test_nonfinite_scan_scores_and_floors_are_distinguished():
    positions = np.arange(1, 10)
    a = np.tile([0, 1], (9, 1))
    b = np.zeros_like(a)
    for statistic in ("xpehh", "xpnsl"):
        options = {"include_edges": True} if statistic == "xpehh" else {}
        result = stats.compute_pair(statistic, positions, stats.count_population(a),
                                    stats.count_population(b), haplotypes_a=a, haplotypes_b=b,
                                    use_threads=False, **options)
        assert np.all(np.isnan(result.values))
        assert np.all(result.status_code == stats.STATUS_CODES["infinite_score"])

    a[5, 0] = -1
    result = stats.compute_pair("xpnsl", positions, stats.count_population(a),
                                stats.count_population(b), haplotypes_a=a, haplotypes_b=b,
                                use_threads=False)
    assert result.status_code[5] == stats.STATUS_CODES["insufficient_haplotypes"]
    # Fixed focal sites can have a valid flanking-haplotype score.
    result = stats.compute_pair("xpnsl", positions, stats.count_population(b),
                                stats.count_population(b), haplotypes_a=b, haplotypes_b=b,
                                use_threads=False)
    np.testing.assert_array_equal(result.values, np.zeros(len(positions)))


def test_fst_fixed_differences_negative_estimates_zero_denominators_and_masks():
    a = counts([0, 2, 0, 1, 2], [4, 4, 4, 1, 4])
    b = counts([4, 2, 0, 1, 2], 4)
    args = ("hudson_fst", np.arange(1, 6), a, b)
    result = stats.compute_pair(*args, masked_sites=np.array([0, 0, 0, 0, 1], dtype=bool))
    np.testing.assert_allclose(result.values, [1.0, -1 / 3, np.nan, np.nan, np.nan])
    np.testing.assert_array_equal(result.status_code, [0, 0, 3, 1, 5])
    clipped = stats.compute_pair(*args, negative_fst="clip")
    assert clipped.values[1] == 0
    assert clipped.status_code[1] == stats.STATUS_CODES["ok"]


@pytest.mark.parametrize("n", [0, 12, 13, 14, 25, 26, 27])
def test_delta_tajima_uses_all_complete_windows_raw_differences_and_spans(n):
    pos = np.cumsum(np.arange(1, n + 1, dtype=int))
    a = counts(1 + np.arange(n) % 4, 8)
    b = counts(1 + np.arange(n) % 2, 10)
    result = stats.compute_pair("delta_tajima_d", pos, a, b)
    direct = (allel.moving_tajima_d(a.as_allele_counts(), size=13)
              - allel.moving_tajima_d(b.as_allele_counts(), size=13))
    np.testing.assert_allclose(result.values, direct)
    np.testing.assert_array_equal(result.status_code, np.zeros(n // 13))
    start = np.arange(n // 13) * 13
    np.testing.assert_array_equal(pos[result.start_index], pos[start])
    np.testing.assert_array_equal(pos[result.end_index], pos[start + 12])


def test_one_undefined_tajima_window_does_not_change_its_neighbours():
    a_ac = np.tile([1, 2, 3, 4, 1, 2, 4, 1, 3, 2, 4, 2, 1], 5)
    b_ac = np.tile([1, 4, 1, 1, 1, 4, 1, 2, 4, 1, 1, 2, 1], 5)
    a_ac[13:26] = 0
    b_ac[26:39] = 0
    b_ac[26:28] = 1
    a_an = np.full(a_ac.shape, 8)
    a_an[39] = 1
    a = counts(a_ac, a_an)
    b = counts(b_ac, 10)
    pos = np.arange(1, 66)
    result = stats.compute_pair("delta_tajima_d", pos, a, b)
    np.testing.assert_array_equal(result.status_code, [0, 2, 5, 1, 0])
    assert np.isfinite(result.values[[0, 4]]).all()
    np.testing.assert_equal(result.values[0], result.values[4])


def test_unknown_backend_nan_is_not_attributed_to_a_specific_edge_or_gap():
    pos = np.arange(1, 15) * 50
    h = np.tile([0, 0, 1, 1], (len(pos), 1))
    c = stats.count_population(h)
    result = stats.compute_pair("xpehh", pos, c, c, haplotypes_a=h, haplotypes_b=h,
                                max_gap=1, use_threads=False)
    assert np.all(result.status_code == stats.STATUS_CODES["nan_unattributed"])


def test_configuration_errors_remain_distinct_from_an_arithmetic_failure(monkeypatch):
    pos = np.arange(1, 8)
    h = np.tile([0, 0, 1, 1], (len(pos), 1))
    c = stats.count_population(h)
    with pytest.raises(ValueError, match="genetic map"):
        stats.compute_pair("xpehh", pos, c, c, haplotypes_a=h, haplotypes_b=h,
                           map_pos=pos[::-1])
    with pytest.raises(ValueError, match="last variant"):
        stats.compute_pair("xpehh", pos, c, c, haplotypes_a=h, haplotypes_b=h,
                           is_accessible=np.ones(2, dtype=bool))

    def fail(*args, **kwargs):
        raise FloatingPointError("arithmetic failure")

    monkeypatch.setattr(allel, "xpnsl", fail)
    result = stats.compute_pair("xpnsl", pos, c, c, haplotypes_a=h, haplotypes_b=h)
    assert np.all(result.status_code == stats.STATUS_CODES["computation_failed"])
    assert np.isnan(result.values).all()


@pytest.mark.parametrize("with_genetic_map", [False, True])
@pytest.mark.parametrize("include_edges", [False, True])
def test_accessible_xpehh_keeps_distinct_records_at_one_physical_position(with_genetic_map, include_edges):
    # The 1000 Genomes chr2 SNP input contains distinct alleles at the same POS.
    pos = np.arange(2, 60, 2)
    pos = np.insert(pos, [6, 14], [pos[6], pos[14]])
    pos[pos >= 40] += 10  # One physical gap exceeds max_gap.
    rng = np.random.default_rng(59)
    a = rng.integers(0, 2, (len(pos), 12), dtype=np.int8)
    b = rng.integers(0, 2, (len(pos), 10), dtype=np.int8)
    ca, cb = stats.count_population(a), stats.count_population(b)
    mask = np.arange(pos[-1]) % 5 != 0
    map_pos = pos.astype(float) ** 1.4 / 100 if with_genetic_map else None
    scale = pos if map_pos is None else map_pos
    # Compute the accessible interval widths directly. Co-located records have
    # distance zero and still participate independently in each haplotype scan.
    widths = []
    for i, (start, end) in enumerate(zip(pos[:-1], pos[1:])):
        n_accessible = mask[start - 1:end - 1].sum()
        width = 0 if start == end else (scale[i + 1] - scale[i]) * n_accessible / (end - start)
        widths.append(width)
    equivalent_map = np.r_[0.0, np.cumsum(widths)]
    options = dict(include_edges=include_edges, min_ehh=0.12, max_gap=8, use_threads=False)
    direct = allel.xpehh(a, b, pos, map_pos=equivalent_map, gap_scale=None, **options)
    result = stats.compute_pair("xpehh", pos, ca, cb, haplotypes_a=a, haplotypes_b=b,
                                map_pos=map_pos, is_accessible=mask, gap_scale=1, **options)
    assert np.isfinite(direct).any() and np.isnan(direct).any()
    np.testing.assert_allclose(result.values, direct, rtol=1e-12, atol=1e-14)
    np.testing.assert_array_equal(result.status_code, np.where(np.isnan(direct), 7, 0))
    all_bases = stats.compute_pair("xpehh", pos, ca, cb, haplotypes_a=a, haplotypes_b=b,
                                   map_pos=map_pos, is_accessible=np.ones(pos[-1], dtype=bool),
                                   gap_scale=1, **options)
    unscaled = allel.xpehh(a, b, pos, map_pos=map_pos, gap_scale=None, **options)
    np.testing.assert_allclose(all_bases.values, unscaled, rtol=1e-12, atol=1e-14)


@pytest.mark.parametrize("bad_position", ["12.9", "0", "-1", "inf"])
def test_genetic_map_rejects_nonintegral_or_nonpositive_base_coordinates(tmp_path, bad_position):
    from exp_heatmap.vnext_inputs import map_positions

    path = tmp_path / "map.tsv"
    path.write_text(f"CHROM\tPOS\tcM\n2\t{bad_position}\t0.0\n2\t40\t1.0\n")
    with pytest.raises(ValueError, match="one-based integer"):
        map_positions(path, "2", np.array([14, 25]))

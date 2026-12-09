import numpy as np
import pandas as pd
import pytest

from exp_heatmap.rank_tools import compute_rank_scores_for_series, rank_across_genome


def test_compute_rank_scores_for_series_preserves_nan_and_competition_ranks():
    values = [5.0, np.nan, 5.0, 1.0]

    descending = compute_rank_scores_for_series(values, ascending=False)
    ascending = compute_rank_scores_for_series(values, ascending=True)

    assert np.isnan(descending.iloc[1])
    assert np.isnan(ascending.iloc[1])

    assert descending.iloc[0] == pytest.approx(0.477, abs=1e-3)
    assert descending.iloc[2] == pytest.approx(0.477, abs=1e-3)
    assert descending.iloc[3] == pytest.approx(0.0, abs=1e-9)

    assert ascending.iloc[3] == pytest.approx(0.477, abs=1e-3)
    assert ascending.iloc[0] == pytest.approx(0.176, abs=1e-3)
    assert ascending.iloc[2] == pytest.approx(0.176, abs=1e-3)


def test_compute_rank_scores_for_series_returns_all_nan_for_empty_input():
    scores = compute_rank_scores_for_series([np.nan, np.nan], ascending=True)
    assert scores.isna().all()


@pytest.mark.parametrize("ascending, expected", [(True, [1, 2, 2]), (False, [1, 1, 3])])
def test_rank_reader_selects_named_raw_statistic_and_status(ascending, expected):
    table = pd.DataFrame({
        "hudson_fst": [2.0, 2.0, 1.0, np.inf, -np.inf, np.nan, 99.0],
        "status_code": [0, 0, 0, 0, 0, 0, 5],
        "genome_wide_zscore": np.nan,
    })
    ranked = rank_across_genome(table, ascending)
    assert ranked["rank"].tolist() == expected
    np.testing.assert_array_equal(ranked["-log10_rank_score"], -np.log10(np.array(expected) / 3))
    assert rank_across_genome(table.iloc[3:], ascending).empty


def test_rank_reader_handles_legacy_and_requires_an_unambiguous_background():
    legacy = pd.DataFrame({"name": ["chr2"] * 2, "xpnsl": [1.0, 2.0],
                           "-log10_p_value_descending": [0.0, 0.3]})
    assert rank_across_genome(legacy, False).index.tolist() == [1, 0]
    custom = legacy.rename(columns={"xpnsl": "custom"})[["name", "custom"]]
    assert rank_across_genome(custom, False)["rank"].tolist() == [1, 2]
    two = legacy.assign(xpehh=[-2.0, 2.0])
    with pytest.raises(ValueError, match="Specify the statistic"):
        rank_across_genome(two, False)
    assert rank_across_genome(two, False, statistic="xpnsl").index.tolist() == [1, 0]
    mixed = legacy.assign(population_a=["A", "A"], population_b=["B", "C"])
    with pytest.raises(ValueError, match="one population pair"):
        rank_across_genome(mixed, False)

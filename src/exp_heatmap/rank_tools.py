"""
Rank-based transformation tools for genomic selection statistics.

These helpers convert raw test values into empirical genome-wide extremeness scores
for visualization. The resulting values are useful for ranking and highlighting
outliers, but they are not calibrated inferential p-values.

Statistical interpretation:
- Reference distribution: the empirical genome-wide distribution of the chosen statistic
- Transformation: rank_score = -log10(rank / total_valid_variants)
- Tie handling: equal values receive the same rank (standard competition ranking)

These scores are suitable for visualization and prioritization, not formal hypothesis
testing under an explicit null model.
"""

import numpy as np
import pandas as pd

from exp_heatmap.logging import get_logger
from exp_heatmap.vnext_stats import STATISTICS, STATUS_CODES

logger = get_logger(__name__)


def compute_ranks(values):
    """
    Compute ranks for a sorted array of values using competition ranking.
    
    Tied values receive the same rank (the minimum rank in the tie group).
    
    Args:
        values: Sorted array of numeric values
        
    Returns:
        List of ranks corresponding to each value
    """
    i = 1
    r = 1
    ranks = [1]

    while i < len(values):
        r = r + 1
        if values[i] != values[i - 1]:
            ranks.append(r)
        else:
            ranks.append(ranks[i - 1])

        i = i + 1

    if len(ranks) == len(values):
        return ranks
    else:
        raise ValueError(f"number of ranks ({len(ranks)}) does not equal number of values ({len(values)})")


def compute_empirical_rank_scores(ranks):
    """
    Convert ranks to empirical rank scores (percentile ranks).
    
    The rank score represents the fraction of variants with equal or more
    extreme values. This is NOT a classical p-value but an empirical
    genome-wide percentile.
    
    Args:
        ranks: List of integer ranks
        
    Returns:
        List of rank scores (values between 0 and 1)
    """
    ranks_size = len(ranks)
    return [rank / ranks_size for rank in ranks]


def compute_log10_rank_scores(rank_scores):
    """
    Transform rank scores to -log10 scale for visualization.
    
    Higher values indicate more extreme (potentially selected) variants.
    
    Args:
        rank_scores: List of rank scores (0-1 range)
        
    Returns:
        Numpy array of -log10 transformed scores, rounded to 3 decimals
    """
    log_scores = [np.log10(score) * -1 for score in rank_scores]
    return np.round(log_scores, 3)


def compute_rank_scores_for_series(values, ascending):
    """
    Reproduce the rounded v1.3.2 rank scores for the compatibility writer.

    Missing values are preserved as NaN so callers can keep pair-specific missingness
    in downstream outputs and plots.
    """
    series = pd.Series(values, copy=True)
    valid_values = series.dropna()
    if valid_values.empty:
        return pd.Series(np.nan, index=series.index, dtype=float)

    sorted_values = valid_values.sort_values(ascending=ascending)
    ranks = compute_ranks(sorted_values.values)
    rank_scores = compute_empirical_rank_scores(ranks)
    log_scores = compute_log10_rank_scores(rank_scores)

    output = pd.Series(np.nan, index=series.index, dtype=float)
    output.loc[sorted_values.index] = log_scores
    return output


def rank_across_genome(test_data, top_lowest, *, statistic=None):
    """Rank the eligible observations from one pair and one supplied background.

    Pass the sidecar's statistic name for an explicit choice. ExP tables with
    one known statistic are recognized by name. Older custom tables may store
    the statistic in their last column. Use normalize to pool raw files and
    record their chromosomes, configuration and ranking denominator.
    """
    if statistic is None:
        candidates = [name for name in STATISTICS if name in test_data]
        if len(candidates) == 1:
            statistic = candidates[0]
        elif not candidates and "status_code" not in test_data and len(test_data.columns):
            statistic = test_data.columns[-1]
        else:
            raise ValueError("Specify the statistic column for this table")
    if statistic not in test_data:
        raise ValueError(f"Missing statistic column: {statistic}")
    pair = ["population_a", "population_b"]
    if all(column in test_data for column in pair) and len(test_data[pair].drop_duplicates()) > 1:
        raise ValueError("Supply one population pair per ranking background")

    eligible = np.isfinite(test_data[statistic])
    if "status_code" in test_data:
        eligible &= test_data["status_code"].eq(STATUS_CODES["ok"])
    result = test_data.loc[eligible].sort_values(statistic, ascending=top_lowest, kind="stable").copy()
    ranks = result[statistic].rank(method="min", ascending=top_lowest).astype("int64")
    result["rank"] = ranks
    result["empirical_rank_score"] = ranks / len(result)
    result["-log10_rank_score"] = -np.log10(result["empirical_rank_score"])
    return result

"""Marker selection and unstandardized pairwise statistics on one biallelic contig."""

from dataclasses import dataclass
import logging
from typing import Mapping

import allel
from allel.stats.selection import compute_ihh_gaps
import numpy as np

from .vnext_io import InputError


logger = logging.getLogger(__name__)

STATUS_CODES = {
    "ok": 0,
    "insufficient_haplotypes": 1,
    "monomorphic": 2,
    "undefined_denominator": 3,
    "infinite_score": 4,
    "masked": 5,
    "computation_failed": 6,
    "nan_unattributed": 7,
}

GRID_RULES = ("none", "legacy_alt_af", "uniform_maf", "union_maf", "union_mac", "hybrid")
STATISTICS = ("xpehh", "xpnsl", "hudson_fst", "delta_tajima_d", "delta_daf")


@dataclass(frozen=True)
class PopulationCounts:
    """ALT copies, called allele copies and usable phased copies per biallelic site."""

    ac: np.ndarray
    an: np.ndarray
    usable_haps: np.ndarray

    def __post_init__(self):
        for field in ("ac", "an", "usable_haps"):
            values = np.asarray(getattr(self, field))
            if values.ndim != 1 or values.dtype.kind not in "iu":
                raise InputError(f"{field} must be a one-dimensional integer array")
            if values.dtype == np.uint64:
                if values.size and values.max() > np.iinfo(np.int64).max:
                    raise InputError(f"{field} exceeds the supported count range")
                values = values.astype(np.int64)
            object.__setattr__(self, field, values)
        if self.ac.shape != self.an.shape or self.usable_haps.shape != self.an.shape:
            raise InputError("AC, AN and usable haplotype counts must align")
        if (np.any(self.ac < 0) or np.any(self.ac > self.an)
                or np.any(self.usable_haps < 0) or np.any(self.usable_haps > self.an)):
            raise InputError("AC and usable haplotype counts must be between zero and AN")

    def subset(self, index):
        return PopulationCounts(self.ac[index], self.an[index], self.usable_haps[index])

    def as_allele_counts(self):
        return np.column_stack((self.an - self.ac, self.ac))


def count_population(haplotypes):
    """Count observed allele slots, including the called half of a partial genotype.

    For phased input, each called slot is also a usable haplotype at that site.
    The input may be sites by haplotypes or sites by samples by ploidy.
    """
    shape = haplotypes.shape
    if len(shape) not in (2, 3) or np.dtype(haplotypes.dtype).kind not in "iu":
        raise InputError("expected an integer haplotype or genotype array")
    ac = np.zeros(shape[0], dtype=np.int32)
    an = np.zeros_like(ac)
    axes = tuple(range(1, len(shape)))
    # Bound temporary boolean arrays even for a chromosome-scale population.
    for start in range(0, shape[0], 8192):
        chunk = slice(start, start + 8192)
        block = np.asarray(haplotypes[chunk])
        if block.size and (block.min() < -1 or block.max() > 1):
            raise InputError("require biallelic genotypes encoded as 0, 1 or missing (-1)")
        ac[chunk] = np.count_nonzero(block == 1, axis=axes)
        an[chunk] = np.count_nonzero(block >= 0, axis=axes)
    return PopulationCounts(ac, an, an)


@dataclass(frozen=True)
class GridSelection:
    keep: np.ndarray
    opposite_fixed: np.ndarray
    difference_only: np.ndarray


def _positive_integer(value, name):
    if (isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer))
            or value < 1):
        raise InputError(f"{name} must be a positive integer")


def _frequencies(count, number):
    return np.divide(count, number, out=np.full(number.shape, np.nan), where=number > 0)


def select_grid(
    counts_by_pop: Mapping[str, PopulationCounts], rule, *,
    threshold=0.05, mac=2, min_haplotypes=2, info_af=None,
):
    """Select the *input* grid and count fixed differences on the same manifest.

    Pooled counts include all called alleles in the selected samples. Local
    comparisons require at least min_haplotypes usable copies in a population.
    Uniform and union MAF use a strict > threshold. Union MAC uses >= mac.
    The hybrid candidate uses the fixed 5%, two-copy thresholds in the plan.
    """
    if not counts_by_pop or rule not in GRID_RULES:
        raise InputError(f"require population counts and a grid rule from {GRID_RULES}")
    _positive_integer(min_haplotypes, "min_haplotypes")
    _positive_integer(mac, "mac")
    if not np.isfinite(threshold) or not 0 <= threshold <= (1 if rule == "legacy_alt_af" else 0.5):
        raise InputError("frequency threshold is outside the range for this rule")
    if rule == "hybrid" and (threshold != 0.05 or mac != 2):
        raise InputError("the hybrid diagnostic uses a local MAF of 0.05 and MAC of 2")

    n = len(next(iter(counts_by_pop.values())).ac)
    pooled_ac = np.zeros(n, dtype=np.int64)
    pooled_an = np.zeros_like(pooled_ac)
    any_fixed_ref = np.zeros(n, dtype=bool)
    any_fixed_alt = np.zeros(n, dtype=bool)
    keep = np.zeros(n, dtype=bool)
    difference_only = np.zeros(n, dtype=bool)
    if rule == "hybrid":
        min_af = np.full(n, np.inf)
        max_af = np.full(n, -np.inf)
        min_ac = np.zeros_like(pooled_ac)
        max_ac = np.zeros_like(pooled_ac)
        min_an = np.zeros_like(pooled_an)
        max_an = np.zeros_like(pooled_an)

    for counts in counts_by_pop.values():
        if len(counts.ac) != n:
            raise InputError("population counts must use the same site grid")
        pooled_ac += counts.ac
        pooled_an += counts.an
        eligible = counts.usable_haps >= min_haplotypes
        any_fixed_ref |= eligible & (counts.ac == 0)
        any_fixed_alt |= eligible & (counts.ac == counts.an)
        if rule in ("union_maf", "union_mac", "hybrid"):
            local_mac = np.minimum(counts.ac, counts.an - counts.ac)
            if rule == "union_maf":
                keep |= eligible & (_frequencies(local_mac, counts.an) > threshold)
            elif rule == "union_mac":
                keep |= eligible & (local_mac >= mac)
            else:
                # The candidate's inclusive MAF boundary is exactly 1/20.
                keep |= eligible & (20 * local_mac.astype(np.int64) >= counts.an) & (local_mac >= 2)
                af = _frequencies(counts.ac, counts.an)
                below = eligible & (af < min_af)
                above = eligible & (af > max_af)
                min_af[below], max_af[above] = af[below], af[above]
                min_ac[below], min_an[below] = counts.ac[below], counts.an[below]
                max_ac[above], max_an[above] = counts.ac[above], counts.an[above]

    pooled_mac = np.minimum(pooled_ac, pooled_an - pooled_ac)
    if rule == "none":
        keep[:] = True
    elif rule == "legacy_alt_af":
        if info_af is None:
            # Preserve the tagged fallback expression, including its rounding at cutoffs.
            af = 1.0 - _frequencies(pooled_an - pooled_ac, pooled_an)
        else:
            af = np.asarray(info_af, dtype=float)
            if af.ndim == 2:
                af = np.nansum(af, axis=1)
            if af.shape != (n,):
                raise InputError("INFO/AF must align with the unfiltered site grid")
        keep = af > threshold
    elif rule == "uniform_maf":
        keep = _frequencies(pooled_mac, pooled_an) > threshold
    elif rule == "hybrid":
        # Cross multiplication includes 0.15 - 0.10 = 0.05 exactly.
        # A positive spread requires two different eligible populations.
        spread_num = max_ac * min_an - min_ac * max_an
        spread_den = max_an * min_an
        minimum_spread_num = spread_den // 20 + (spread_den % 20 != 0)
        differentiated = (spread_den > 0) & (spread_num >= minimum_spread_num) & (pooled_mac >= 2)
        difference_only = differentiated & ~keep
        keep |= differentiated

    return GridSelection(keep, any_fixed_ref & any_fixed_alt, difference_only)


@dataclass(frozen=True)
class PairResult:
    values: np.ndarray
    status_code: np.ndarray
    start_index: np.ndarray
    end_index: np.ndarray


def _haplotype_matrix(values, n):
    if values is None:
        raise InputError("the haplotype statistics require both phased haplotype arrays")
    h = np.asarray(values)
    if h.ndim != 2 or h.shape[0] != n or h.dtype.kind not in "iu":
        raise InputError("haplotype arrays must be integer matrices aligned to the selected grid")
    if h.size and (h.min() < -1 or h.max() > 1):
        raise InputError("haplotype arrays must be biallelic with -1 for missing calls")
    return h


def _integration_options(positions, map_pos, is_accessible, min_ehh, gap_scale, max_gap):
    if not np.isfinite(min_ehh) or not 0 <= min_ehh <= 1:
        raise InputError("min_ehh must be between zero and one")
    for value, name in ((gap_scale, "gap_scale"), (max_gap, "max_gap")):
        if value is not None and (not isinstance(value, (int, np.integer)) or value < 0):
            raise InputError(f"{name} must be a nonnegative integer or None")
    if map_pos is not None:
        map_pos = np.asarray(map_pos, dtype=float)
        if (map_pos.shape != positions.shape or not np.isfinite(map_pos).all()
                or np.any(map_pos[1:] < map_pos[:-1])):
            raise InputError("genetic map positions must be finite, aligned and nondecreasing")
        if np.any((positions[1:] == positions[:-1]) & (map_pos[1:] != map_pos[:-1])):
            raise InputError("co-located markers must have the same genetic map position")
    if is_accessible is not None:
        is_accessible = np.asarray(is_accessible)
        if is_accessible.ndim != 1 or is_accessible.dtype.kind != "b":
            raise InputError("accessibility must be a chromosome-wide boolean base mask")
        if len(positions) and len(is_accessible) < positions[-1]:
            raise InputError("accessibility mask does not cover the last variant")
        if len(positions) and len(is_accessible) == positions[-1]:
            # scikit-allel requires length > pos[-1]. Its gap slices use positions - 1.
            is_accessible = np.append(is_accessible, False)
        if np.any(positions[1:] == positions[:-1]):
            # scikit-allel scales the map distance by accessible_bp / physical_bp.
            # For split records at one base this ratio is 0/0. Space each distinct
            # position once and give its records zero intervening distance. Keep
            # every haplotype row and apply max_gap to the original physical grid.
            first = np.r_[True, positions[1:] != positions[:-1]]
            gaps = compute_ihh_gaps(positions[first], map_pos[first] if map_pos is not None else None,
                                    gap_scale=None, max_gap=None, is_accessible=is_accessible)
            map_pos = np.r_[0.0, np.cumsum(gaps)][np.cumsum(first) - 1]
            return map_pos, None, None
    return map_pos, is_accessible, gap_scale


def pair_polymorphic(ac_a, an_a, ac_b, an_b):
    """Both alleles occur somewhere in the pair, including opposite fixation."""
    return ((ac_a > 0) | (ac_b > 0)) & ((ac_a < an_a) | (ac_b < an_b))


def _delta_daf(a, b, orientation):
    # Subtract integer cross-products before division so equal fractions stay
    # exactly tied even when called sample sizes or ancestral states differ.
    if any(np.any(c.an > np.iinfo(np.int32).max) for c in (a, b)):
        raise InputError("delta_daf requires allele numbers in the int32 count range")
    an_a, an_b = a.an.astype(np.int64), b.an.astype(np.int64)
    num = a.ac.astype(np.int64) * an_b - b.ac.astype(np.int64) * an_a
    den = an_a * an_b
    return np.divide(num * orientation, den, out=np.full(len(num), np.nan), where=den > 0)


def compute_pair(
    statistic, positions, counts_a, counts_b, *, haplotypes_a=None, haplotypes_b=None,
    min_haplotypes=2, map_pos=None, is_accessible=None, min_ehh=0.05, gap_scale=20000,
    max_gap=200000, include_edges=False, use_threads=True, negative_fst="keep",
    window_size=13, masked_sites=None, pair=None, ancestral_orientation=None,
):
    """Compute one raw statistic on a preselected common marker grid.

    The pair direction is A over B (haplotypes) or A minus B (DAF or Tajima's D).
    A reporting mask or focal-site call floor leaves the common scan grid intact.
    Missing haplotype alleles use scikit-allel's scan convention. The backend
    continues shared suffixes through a missing call. Frequency statistics use
    called allele numbers. Haplotype statistics use usable haplotype counts.
    Window endpoints are inclusive indices on the input grid.
    """
    positions = np.asarray(positions)
    if (positions.ndim != 1 or positions.dtype.kind not in "iu" or np.any(positions < 1)
            or np.any(positions[1:] < positions[:-1])):
        raise InputError("variant positions must be positive, sorted integers on one chromosome")
    n = len(positions)
    if statistic not in STATISTICS or len(counts_a.ac) != n or len(counts_b.ac) != n:
        raise InputError("require a supported statistic and population counts aligned to the grid")
    _positive_integer(min_haplotypes, "min_haplotypes")
    _positive_integer(window_size, "window_size")
    if negative_fst not in ("keep", "clip"):
        raise InputError("negative_fst must be 'keep' or 'clip'")
    if masked_sites is None:
        masked_sites = np.zeros(n, dtype=bool)
    else:
        masked_sites = np.asarray(masked_sites)
        if masked_sites.dtype.kind != "b" or masked_sites.shape != (n,):
            raise InputError("masked_sites must be a boolean on the selected site grid")

    if statistic == "delta_daf":
        direction = np.asarray(ancestral_orientation)
        if (direction.shape != (n,) or direction.dtype.kind != "i"
                or not np.isin(direction, (-1, 0, 1)).all()):
            raise InputError("Expected +1 (REF ancestral), -1 (ALT ancestral) or 0 (unknown) per site")
        masked_sites = masked_sites | (direction == 0)
    elif ancestral_orientation is not None:
        raise InputError("Ancestral orientation applies only to delta_daf")

    min_copies = max(2, min_haplotypes)
    hap_stat = statistic in ("xpehh", "xpnsl")
    if hap_stat:
        h1 = _haplotype_matrix(haplotypes_a, n)
        h2 = _haplotype_matrix(haplotypes_b, n)
        if np.any(counts_a.usable_haps > h1.shape[1]) or np.any(counts_b.usable_haps > h2.shape[1]):
            raise InputError("usable haplotype count exceeds haplotype matrix width")
        insufficient = (counts_a.usable_haps < min_copies) | (counts_b.usable_haps < min_copies)
    else:
        insufficient = (counts_a.an < min_copies) | (counts_b.an < min_copies)
    if statistic == "xpehh":
        map_pos, is_accessible, gap_scale = _integration_options(
            positions, map_pos, is_accessible, min_ehh, gap_scale, max_gap
        )

    if statistic == "delta_tajima_d":
        n_complete_sites = (n // window_size) * window_size
        starts = np.arange(0, n_complete_sites, window_size)
        ends = starts + window_size - 1
        insufficient = insufficient[:n_complete_sites].reshape(-1, window_size).any(axis=1)
        masked_sites = masked_sites[:n_complete_sites].reshape(-1, window_size).any(axis=1)
    else:
        starts = ends = np.arange(n)
    status = np.zeros(len(starts), dtype=np.uint8)
    values = np.full(len(starts), np.nan)
    if np.any(~(insufficient | masked_sites)):
        try:
            with np.errstate(divide="ignore", invalid="ignore"):
                if statistic == "xpehh":
                    values = allel.xpehh(
                        h1, h2, positions, map_pos=map_pos, min_ehh=min_ehh,
                        include_edges=include_edges, gap_scale=gap_scale, max_gap=max_gap,
                        is_accessible=is_accessible, use_threads=use_threads,
                    )
                elif statistic == "xpnsl":
                    values = allel.xpnsl(h1, h2, use_threads=use_threads)
                elif statistic == "delta_daf":
                    values = _delta_daf(counts_a, counts_b, direction)
                elif statistic == "hudson_fst":
                    num, den = allel.hudson_fst(counts_a.as_allele_counts(), counts_b.as_allele_counts())
                    np.divide(num, den, out=values, where=den != 0)
                    status[den == 0] = STATUS_CODES["undefined_denominator"]
                    if negative_fst == "clip":
                        values[np.isfinite(values) & (values < 0)] = 0.0
                else:
                    d1 = allel.moving_tajima_d(counts_a.as_allele_counts(), size=window_size)
                    d2 = allel.moving_tajima_d(counts_b.as_allele_counts(), size=window_size)
                    values = d1 - d2
                    for counts in (counts_a, counts_b):
                        seg = (counts.ac > 0) & (counts.ac < counts.an)
                        per_window = seg[:n_complete_sites].reshape(-1, window_size).sum(axis=1)
                        # scikit-allel's min_sites defaults to 3 segregating sites.
                        status[(per_window < 3) & (status == 0)] = STATUS_CODES["masked"]
                        status[per_window == 0] = STATUS_CODES["monomorphic"]
        except ArithmeticError:
            logger.exception("Arithmetic failure in the %s backend for population pair %s", statistic, pair)
            values = np.full(len(starts), np.nan)
            status[:] = STATUS_CODES["computation_failed"]

    values = np.asarray(values, dtype=float)
    status[np.isinf(values)] = STATUS_CODES["infinite_score"]
    status[np.isnan(values) & (status == 0)] = STATUS_CODES["nan_unattributed"]
    status[insufficient] = STATUS_CODES["insufficient_haplotypes"]
    status[masked_sites] = STATUS_CODES["masked"]
    values[status != 0] = np.nan
    return PairResult(values, status, starts, ends)

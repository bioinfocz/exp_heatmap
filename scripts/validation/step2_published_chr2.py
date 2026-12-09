"""Compare archived CEU/YRI XP-EHH tables with tagged and historical reruns."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import zarr


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def describe_values(a, b):
    both_finite = np.isfinite(a) & np.isfinite(b)
    errors = abs(a[both_finite] - b[both_finite])
    return {
        "both_finite": int(both_finite.sum()),
        "finite_exact": int((errors == 0).sum()),
        "finite_abs_difference_le_1e-12": int((errors <= 1e-12).sum()),
        "finite_median_absolute_difference": float(np.median(errors))
        if len(errors)
        else None,
        "finite_maximum_absolute_difference": float(np.max(errors))
        if len(errors)
        else None,
        "nan_mask_disagreements": int((np.isnan(a) != np.isnan(b)).sum()),
        "posinf_mask_disagreements": int((np.isposinf(a) != np.isposinf(b)).sum()),
        "neginf_mask_disagreements": int((np.isneginf(a) != np.isneginf(b)).sum()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deposited", type=Path)
    parser.add_argument("tagged", type=Path)
    parser.add_argument(
        "source_zarr",
        type=Path,
        help="Tagged run’s input Zarr, including all biallelic SNPs",
    )
    parser.add_argument("output_json", type=Path)
    parser.add_argument(
        "--source-vcf",
        type=Path,
        help="Original phase 3 indexed VCF for archive-only site classification",
    )
    parser.add_argument(
        "--historical-pair",
        type=Path,
        help="One-pair original July implementation output",
    )
    parser.add_argument(
        "--historical-zarr",
        type=Path,
        help="VCFtools SNP store used for that one-pair execution",
    )
    args = parser.parse_args()
    if bool(args.historical_pair) != bool(args.historical_zarr):
        parser.error("Supply both historical input and historical output together")
    published, fresh = [
        pd.read_csv(p, sep="\t", float_precision="round_trip")
        for p in (args.deposited, args.tagged)
    ]
    cols = ("xpehh", "-log10_p_value_ascending", "-log10_p_value_descending")
    for frame in (published, fresh):
        if (
            not {"name", "variant_pos", *cols}.issubset(frame)
            or frame["name"].nunique() != 1
        ):
            raise ValueError(
                "Expected one named chromosome and legacy XP-EHH score columns"
            )
        if frame.variant_pos.duplicated().any():
            raise ValueError(
                "Cannot identify duplicated archive/tag positions without REF and ALT"
            )
        frame.set_index("variant_pos", inplace=True)
    src = zarr.open_group(str(args.source_zarr), mode="r")
    src_pos = src["variants/POS"][:]
    ambiguous = np.unique(src_pos[np.flatnonzero(np.diff(src_pos) == 0)])
    shared = published.index.intersection(fresh.index, sort=False)
    confirmed = shared.difference(ambiguous, sort=False)
    archive_only = published.index.difference(fresh.index, sort=False)
    tag_only = fresh.index.difference(published.index, sort=False)
    results = {
        "published_member_sha256": sha(args.deposited),
        "tagged_tsv_sha256": sha(args.tagged),
        "published_label": published.name.iloc[0],
        "tagged_label": fresh.name.iloc[0],
        "published_rows": len(published),
        "tagged_rows": len(fresh),
        "published_range": list(
            map(int, (published.index.min(), published.index.max()))
        ),
        "tagged_range": list(map(int, (fresh.index.min(), fresh.index.max()))),
        "published_only_positions": len(archive_only),
        "tagged_only_positions": len(tag_only),
        "overlapping_positions": len(shared),
        "overlap_excluded_for_ambiguous_source_pos": len(shared) - len(confirmed),
        "repeated_coordinates_in_complete_biallelic_source": list(map(int, ambiguous)),
        "tagged_only_finite_raw": int(np.isfinite(fresh.loc[tag_only, "xpehh"]).sum()),
        "tagged_only_nan_raw": int(fresh.loc[tag_only, "xpehh"].isna().sum()),
        "published_nan_raw": int(published.xpehh.isna().sum()),
        "tagged_nan_raw": int(fresh.xpehh.isna().sum()),
        "shared_position_sha256_little_endian_i64": hashlib.sha256(
            np.asarray(confirmed, dtype="<i8").tobytes()
        ).hexdigest(),
    }
    if args.source_vcf:
        import pysam

        categories = Counter()
        first_passes = 0
        all_matched_once = True
        examples = []
        with pysam.VariantFile(str(args.source_vcf), drop_samples=True) as original:
            for pos in archive_only:
                pos = int(pos)
                records = [r for r in original.fetch("2", pos - 1, pos) if r.pos == pos]
                if len(records) != 1:
                    categories[f"{len(records)} VCF records"] += 1
                    all_matched_once = False
                    continue
                rec = records[0]
                alleles = (rec.ref, *rec.alts)
                single_base = all(a in {"A", "C", "G", "T"} for a in alleles)
                categories[f"{len(alleles)} alleles, single-base={single_base}"] += 1
                first_passes += int(rec.info["AF"][0] > 0.05)
                if len(examples) < 3:
                    examples.append(
                        {
                            "position": pos,
                            "REF": rec.ref,
                            "ALT": list(rec.alts),
                            "AF": list(rec.info["AF"]),
                        }
                    )
        results["archive_only_against_original_vcf"] = {
            "all_matched_exactly_one_source_record": all_matched_once,
            "record_categories": dict(categories),
            "first_alt_af_gt_005": first_passes,
            "archive_only_present_in_biallelic_prepared_input": int(
                np.isin(archive_only.to_numpy(), src_pos).sum()
            ),
            "first_three_examples": examples,
            "vcf_sha256": sha(args.source_vcf),
        }
    measurements = {}
    for column in cols:
        measurements[column] = describe_values(
            published.loc[confirmed, column].to_numpy(),
            fresh.loc[confirmed, column].to_numpy(),
        )
    denominator_only = {}
    for direction in ("ascending", "descending"):
        ranks = fresh.xpehh.rank(
            method="min", ascending=(direction == "ascending"), na_option="keep"
        )
        expected = np.round(-np.log10(ranks / len(fresh)), 3)
        column = "-log10_p_value_" + direction
        denominator_only[column] = describe_values(
            published.loc[confirmed, column].to_numpy(),
            expected.loc[confirmed].to_numpy(),
        )
    results["stored_values_at_unambiguous_shared_positions"] = measurements
    results["historical_full_grid_denominator_prediction"] = denominator_only
    low, high = 136_108_646, 137_108_646
    region = confirmed[(confirmed >= low) & (confirmed <= high)]
    results["lct_display_region"] = {
        "bounds": [low, high],
        "published_rows": int(published.index.to_series().between(low, high).sum()),
        "tagged_rows": int(fresh.index.to_series().between(low, high).sum()),
        "unambiguous_shared": len(region),
        "raw": describe_values(
            published.loc[region, "xpehh"].to_numpy(),
            fresh.loc[region, "xpehh"].to_numpy(),
        ),
    }
    if args.historical_pair:
        hist = pd.read_csv(
            args.historical_pair, sep="\t", float_precision="round_trip"
        ).set_index("variant_pos")
        if hist.index.has_duplicates:
            raise ValueError("Historical output unexpectedly repeats a coordinate")
        pos = published.index.intersection(hist.index, sort=False)
        z = zarr.open_group(str(args.historical_zarr), mode="r")
        grid = z["variants/AF"][:, 0] > 0.05
        hist_pos = z["variants/POS"][:][grid]
        extra_pos = hist.index.difference(published.index, sort=False)
        comparison = {
            column: describe_values(
                published.loc[pos, column].to_numpy(), hist.loc[pos, column].to_numpy()
            )
            for column in cols
        }
        # Preserve numeric spelling and row order when checking identity with the original deposited file.
        archived_positions = set(map(int, published.index))
        digest = hashlib.sha256()
        with args.historical_pair.open("rb") as text:
            digest.update(next(text))
            for line in text:
                if int(line.split(b"\t", 2)[1]) in archived_positions:
                    digest.update(line)
        results["july_2025_pair_reconstruction"] = {
            "candidate_commit": "54b014f853397a118690af812dd9945374717923",
            "full_retained_grid": int(grid.sum()),
            "grid_entries_with_more_than_one_alt": int(
                np.count_nonzero(z["variants/ALT"][:, 1][grid] != "")
            ),
            "full_grid_ordered_pos_sha256_i64_le": hashlib.sha256(
                np.asarray(hist_pos, dtype="<i8").tobytes()
            ).hexdigest(),
            "historical_pair_output_rows": len(hist),
            "full_grid_minus_pair_only_saved_rows": int(grid.sum()) - len(hist),
            "archive_only_positions": len(published.index.difference(hist.index)),
            "pair_only_finite_rows_absent_from_archive": int(
                np.isfinite(hist.loc[extra_pos, "xpehh"]).sum()
            ),
            "shared_rows": len(pos),
            "stored_fields": comparison,
            "historical_pair_tsv_sha256": sha(args.historical_pair),
            "historical_tsv_restricted_to_archive_positions_sha256": digest.hexdigest(),
            "archive_bytes_equal_after_position_projection": digest.hexdigest()
            == sha(args.deposited),
        }
    args.output_json.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    if args.historical_pair:
        n = len(published)
        verified = (
            n > 0
            and len(pos) == n
            and comparison["xpehh"]["finite_abs_difference_le_1e-12"] == n
            and all(comparison[column]["finite_exact"] == n for column in cols[1:])
        )
        if not verified:
            raise SystemExit(
                "Historical reconstruction differs at one or more deposited rows; see the JSON report"
            )


if __name__ == "__main__":
    main()

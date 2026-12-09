"""Reproduce the fixed-manifest 1000 Genomes chr2 grid comparison after Step 1."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import tempfile

import allel
import numpy as np
import zarr

from exp_heatmap.vnext_stats import PopulationCounts, count_population, select_grid


RULES = (
    ("legacy_alt_af_gt_0.05", "legacy_alt_af", {"threshold": 0.05}),
    ("uniform_maf_gt_0.05", "uniform_maf", {"threshold": 0.05}),
    ("uniform_maf_gt_0.01", "uniform_maf", {"threshold": 0.01}),
    ("union_maf_gt_0.01", "union_maf", {"threshold": 0.01}),
    ("union_mac_ge_2", "union_mac", {"mac": 2}),
    ("union_mac_ge_3", "union_mac", {"mac": 3}),
    ("guarded_hybrid", "hybrid", {}),
)
DRAW = "np.random.default_rng(42).choice(sorted(ceu_ids), size=10, replace=False)"


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select_manifest(panel, samples, out):
    with panel.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    names = [row["sample"] for row in rows]
    ceu_ids = [row["sample"] for row in rows if row["pop"] == "CEU"]
    yri_ids = [row["sample"] for row in rows if row["pop"] == "YRI"]
    if (names != samples or len(set(names)) != 207
            or len(ceu_ids) != 99 or len(yri_ids) != 108):
        raise ValueError("Require the ordered 99 CEU and 108 YRI benchmark panel and Zarr")
    drawn = np.random.default_rng(42).choice(sorted(ceu_ids), size=10, replace=False)
    include = set(drawn) | set(yri_ids)
    indices = {pop: [i for i, row in enumerate(rows)
                     if row["pop"] == pop and row["sample"] in include] for pop in ("CEU", "YRI")}
    manifest = out / "manifest.tsv"
    with manifest.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["sample", "pop"], delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(row for row in rows if row["sample"] in include)
    selection = {
        "population_draw": {"CEU": 10, "YRI": 108},
        "ceu_candidate_ids": "99 distinct CEU sample IDs in the source panel",
        "seed": 42, "seed_expression": DRAW,
        "seed_expression_sha256": hashlib.sha256(DRAW.encode("ascii")).hexdigest(),
        "bit_generator": type(np.random.default_rng(42).bit_generator).__name__,
        "numpy": np.__version__, "ceu_ids_in_draw_order": drawn.tolist(),
        "output_order": "source Zarr sample order", "input_pair_panel_sha256": sha(panel),
        "manifest_sha256": sha(manifest),
        "site_eligibility": "at least two called haplotypes for within-population comparisons",
    }
    write_json(out / "selection.json", selection)
    return indices, selection


def independent_masks(counts, source_af):
    # Derive the seven masks with integer inequalities using the two independently
    # counted [REF, ALT] arrays. This also verifies exact 1% and 5% boundaries.
    ref_a, alt_a = counts["CEU"].T.astype(np.int64)
    ref_b, alt_b = counts["YRI"].T.astype(np.int64)
    an_a, an_b = ref_a + alt_a, ref_b + alt_b
    ma, mb = np.minimum(ref_a, alt_a), np.minimum(ref_b, alt_b)
    pooled = np.minimum(ref_a + ref_b, alt_a + alt_b)
    den = an_a + an_b
    a_ok, b_ok = an_a >= 2, an_b >= 2
    within = ((a_ok & (ma >= 2) & (20 * ma >= an_a))
              | (b_ok & (mb >= 2) & (20 * mb >= an_b)))
    spread = a_ok & b_ok & (20 * np.abs(alt_a * an_b - alt_b * an_a) >= an_a * an_b)
    guarded = spread & (pooled >= 2)
    opposite = a_ok & b_ok & (((alt_a == 0) & (ref_b == 0)) | ((ref_a == 0) & (alt_b == 0)))
    masks = (
        source_af.astype(np.float64) > 0.05,
        20 * pooled > den, 100 * pooled > den,
        (a_ok & (100 * ma > an_a)) | (b_ok & (100 * mb > an_b)),
        (a_ok & (ma >= 2)) | (b_ok & (mb >= 2)),
        (a_ok & (ma >= 3)) | (b_ok & (mb >= 3)),
        within | guarded,
    )
    return masks, opposite, guarded & ~within, spread & ~guarded, pooled == 1


def check_equal(label, actual, expected, start):
    if not np.array_equal(actual, expected):
        raise AssertionError(f"{label} mismatch in the chunk beginning at source row {start}")


def run(zarr_path, panel, benchmark, out):
    group = zarr.open_group(str(zarr_path), mode="r")
    env = json.loads((benchmark / "input-environment.json").read_text())
    audit = json.loads((benchmark / "input-audit.json").read_text())
    prep = json.loads((benchmark / "prepare.json").read_text())
    gt = group["calldata/GT"]
    if (gt.shape != tuple(prep["genotypes_shape"])
            or sha(panel) != prep["pair_panel_sha256"] or env["assembly"] != "GRCh37"):
        raise ValueError("The benchmark receipts must match the input panel, callset and assembly")
    indices, selection = select_manifest(panel, group["samples"][:].astype(str).tolist(), out)
    totals = {name: dict(retained=0, gained_vs_legacy=0, lost_vs_legacy=0,
                         opposite_fixed_kept=0, opposite_fixed_lost=0,
                         pooled_singletons_kept=0) for name, _, _ in RULES}
    full = dict(variant_records=int(gt.shape[0]), opposite_fixed=0, pooled_singletons=0,
                excluded_by_global_mac_guard=0, hybrid_difference_only=0, missing_allele_slots=0)
    hashes = {name: hashlib.sha256(b"ExP-grid-v1\tGRCh37\n") for name, _, _ in RULES}
    # Read each 65,536-site physical GT chunk once. Only per-chunk data stay in RAM.
    for start in range(0, gt.shape[0], gt.chunks[0]):
        slab = slice(start, min(gt.shape[0], start + gt.chunks[0]))
        calls = gt[slab]
        genotypes = allel.GenotypeArray(calls, copy=False)
        counts = {pop: count_population(calls[:, cols, :]) for pop, cols in indices.items()}
        reference = {pop: np.asarray(genotypes.count_alleles(subpop=cols, max_allele=1))
                     for pop, cols in indices.items()}
        for pop, c in counts.items():
            check_equal(f"{pop} allele counts", c.as_allele_counts(), reference[pop], start)
            full["missing_allele_slots"] += int(np.sum(len(indices[pop]) * gt.shape[2] - c.an))
        info = group["variants/AF"][slab]
        first_af = info if info.ndim == 1 else info[:, 0]
        if info.ndim == 2 and not np.isnan(info[:, 1:]).all():
            raise ValueError("Unexpected additional INFO/AF values on the biallelic grid")
        expected, opposite, diff_only, guard_excluded, singleton = independent_masks(reference, first_af)
        full["opposite_fixed"] += int(opposite.sum())
        full["pooled_singletons"] += int(singleton.sum())
        full["hybrid_difference_only"] += int(diff_only.sum())
        full["excluded_by_global_mac_guard"] += int(guard_excluded.sum())
        swapped = {pop: PopulationCounts(c.an - c.ac, c.an, c.usable_haps) for pop, c in counts.items()}
        coordinates = group["variants/POS"][slab]
        refs = group["variants/REF"][slab].astype(str)
        alts = group["variants/ALT"][slab]
        alts = (alts if alts.ndim == 1 else alts[:, 0]).astype(str)
        if not (group["variants/CHROM"][slab].astype(str) == "2").all():
            raise ValueError("Expected chromosome 2 for every input record")
        for (name, rule, options), external in zip(RULES, expected):
            selected = select_grid(counts, rule, info_af=info, min_haplotypes=2, **options)
            keep = selected.keep
            check_equal(name, keep, external, start)
            check_equal(f"{name} opposite-fixed", selected.opposite_fixed, opposite, start)
            if rule == "hybrid":
                check_equal("hybrid difference-only", selected.difference_only, diff_only, start)
                if np.any(keep & singleton):
                    raise AssertionError("The guarded hybrid admitted a pooled singleton")
            if rule != "legacy_alt_af":
                flipped = select_grid(swapped, rule, min_haplotypes=2, **options)
                check_equal(f"{name} REF/ALT swap", keep, flipped.keep, start)
            counts_row = totals[name]
            counts_row["retained"] += int(keep.sum())
            counts_row["gained_vs_legacy"] += int((keep & ~expected[0]).sum())
            counts_row["lost_vs_legacy"] += int((~keep & expected[0]).sum())
            counts_row["opposite_fixed_kept"] += int((keep & opposite).sum())
            counts_row["opposite_fixed_lost"] += int((~keep & opposite).sum())
            counts_row["pooled_singletons_kept"] += int((keep & singleton).sum())
            for pos, ref, alt in zip(coordinates[keep], refs[keep], alts[keep]):
                hashes[name].update(f"2\t{pos}\t{ref}\t{alt}\n".encode("ascii"))

    legacy_name = RULES[0][0]
    if (totals[legacy_name]["retained"] != audit["legacy_grid_markers"]
            or hashes[legacy_name].hexdigest() != audit["legacy_grid_checksum"]):
        raise AssertionError("Legacy marker identities differ from the tagged benchmark")
    table = out / "grid_counts.tsv"
    with table.open("w", encoding="utf-8", newline="") as stream:
        fields = ["rule", *totals[legacy_name], "guarded_difference_only", "grid_checksum"]
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for name, rule, _ in RULES:
            writer.writerow(dict(rule=name, **totals[name],
                                 guarded_difference_only=full["hybrid_difference_only"] if rule == "hybrid" else "",
                                 grid_checksum=hashes[name].hexdigest()))
    write_json(out / "checks.json", {
        "checks_passed": True, **full, "manifest_sha256": selection["manifest_sha256"],
        "table_sha256": sha(table), "assembly": env["assembly"], "contig": "2",
        "source_vcf": env["input_url"], "source_vcf_sha256": env["vcf_sha256"],
        "source_panel_sha256": env["panel_sha256"], "tag_commit": env["commit"],
        "source_info_population": "original 2504-sample 1000 Genomes release",
        "versions": {"numpy": np.__version__, "scikit-allel": allel.__version__, "zarr": zarr.__version__},
        "full_chromosome_checks": [
            "Both populations' REF/ALT counts against scikit-allel GenotypeArray.count_alleles",
            "Every vNext rule against independent integer count inequalities or source INFO/AF",
            "REF/ALT swap invariance for all six genotype-derived rows",
            "Opposite-fixed masks for every row, singleton exclusion and difference-only mask for the hybrid",
            "Legacy retained site count and canonical marker SHA-256 against the tagged benchmark",
        ],
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zarr", type=Path, required=True, help="chr2.zarr from step2_benchmark.py")
    parser.add_argument("--panel", type=Path, required=True, help="ordered CEU_YRI.panel.tsv")
    parser.add_argument("--benchmark", type=Path, required=True, help="tagged benchmark receipts directory")
    parser.add_argument("--out", type=Path, required=True, help="new directory for manifest, table and checks")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out must be a new directory")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        run(args.zarr, args.panel, args.benchmark, Path(tmp))
        Path(tmp).rename(args.out)

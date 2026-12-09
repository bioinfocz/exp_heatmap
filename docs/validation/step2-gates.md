# Chromosome 2 release gates

**Gate 2a passed. Gate 2c passed.** Independent scikit-allel calls reproduced all corrected finite raw values exactly. Repeating compute and normalization in different directories produced byte-identical scientific TSVs for all four statistics.

The input was the full GRCh37 chromosome 2 Phase 3 integrated v5b release, restricted to biallelic SNP records and all 99 CEU and 108 YRI individuals. CEU was the first population and YRI the second. The source contained 6,786,300 SNP records, including five pairs of records with shared coordinates and distinct alternate alleles. The acceptance sidecars record the vNext checkout at `12956dba51`. The raw inputs and their grids are identified separately by checksum. Direct checks used scikit-allel 1.3.13, NumPy 2.2.6 and pandas 2.3.3. The tagged benchmark records the source VCF and panel hashes. [Benchmark and input provenance](step2-benchmark.md)

## Gate 2a — tagged compatibility

The reference was a fresh execution of `v1.3.2` at `433c3c7c86aa8316042b2c2010a486d645a9a408` on the same Zarr and sample manifest. Its original full-panel `INFO/AF > 0.05` retained 586,958 marker records. The verifier compared the two emitted rank columns at stored precision, all raw values, marker identities and order, population direction, NaN and signed infinity masks, and the per-population count archive. No signed infinities occurred in this pair.

| Statistic | Tagged rows | Finite | NaN | Compatibility result |
| --- | ---: | ---: | ---: | --- |
| XP-EHH | 586,958 | 586,422 | 536 | Exact raw and rank values |
| XP-nSL | 586,958 | 586,958 | 0 | Exact raw and rank values |
| Hudson FST | 586,958 | 582,335 | 4,623 | Exact raw and rank values |
| ΔTajima’s D | 45,150 windows | 0 | 45,150 | All missing values reproduced |

## Corrected statistics and Gate 2c

The verifier counted alleles directly from the 207 individuals’ genotypes, including called copies. It reconstructed the haplotype grid using pooled folded MAF >0.05, then ran `allel.xpehh` and `allel.xpnsl` directly, single-threaded. On all input SNPs it evaluated per-site `allel.hudson_fst` numerator/denominator ratios and differences between per-population `allel.moving_tajima_d` values in complete 13-SNP windows. Raw values, status codes, allele counts, usable copies, window bounds and grid hashes agreed throughout.

| Statistic | Markers entering calculation | Output rows | Eligible for transforms | Largest absolute z-score difference (rounded) |
| --- | ---: | ---: | ---: | ---: |
| XP-EHH | 645,108 | 645,108 | 644,505 | 8.88 × 10⁻¹⁶ |
| XP-nSL | 645,108 | 645,108 | 645,108 | 8.88 × 10⁻¹⁶ |
| Hudson FST | 6,786,300 | 6,786,300 | 2,194,873 | 1.78 × 10⁻¹⁵ |
| ΔTajima’s D | 6,786,300 | 522,023 windows | 136,989 | 1.78 × 10⁻¹⁵ |

XP-EHH had 603 unattributed backend NaNs. FST had 4,591,427 zero denominators and retained 92,040 finite negative estimates under the `keep` policy. Of the ΔTajima’s D windows, 83,104 had a monomorphic population and 301,930 had fewer than three segregating sites in a population with at least one segregating site in each. The `masked` status (code 5) identifies those windows below the backend minimum of three segregating sites. The corrected calculation retained 136,989 finite window differences. These results validate the phased 1000 Genomes input and the stated settings.

Independent pandas minimum-competition ranks reproduced both rank columns exactly on every eligible row. Conventional z-scores used the population standard deviation (`ddof=0`). The real run declared chromosome 2 as its background. A two-chromosome fixture gave the same numerical output whether supplied as two files or as one combined table, in either input order. For the five eligible scores `[-2, 0, 2, 0, 5]`, the ascending ranks were `[1, 2, 4, 2, 5]` and descending ranks were `[5, 3, 2, 3, 1]`. Their mean was 1 and population variance was 5.6. Masked finite values, NaN and both infinity signs received missing transformed scores. A constant reference retained its empirical ranks and yielded undefined z-scores.

An earlier writer included NaN rows in ranking denominators and masked rows on export. With *n* finite distinct values and *k* NaNs placed last in both sorts, the two tail fractions at an untied locus sum to `(n + 1)/(n + k)`. The tagged helper drops NaNs before ranking, retains infinities and rounds scores to three decimals. The corrected transform uses full precision and counts finite rows with `status_code == 0`. Under minimum competition ranking, ties affect the tail sum even on a correct background. [Historical writer](https://github.com/bioinfocz/exp_heatmap/blob/cdbc8623500b8622889eb014fe7bc385113791eb/src/exp_heatmap/tests.py) · [Tagged rank helper](https://github.com/bioinfocz/exp_heatmap/blob/v1.3.2/src/exp_heatmap/rank_tools.py)

## Plot and Docker checks

The full-chromosome normalized XP-EHH reader produced 2,035 markers in the LCT interval. Both directions and all 600 displayed column bins matched the underlying scores. The tagged reader reproduced 1,935 legacy marker columns over the same interval. A separate FST region retained both G>A and G>T records at position 155,478,334, with identical descending scores in both population orientations as required by symmetry.

A Linux arm64 Docker run on the Mac processed a 200-kb chromosome 2 VCF interval end to end using a temporary Zarr on internal APFS. With `--include-edges`, 339 eligible XP-EHH values reached the normalized heatmap. The full-chromosome numerical comparison above used the default edge exclusion. Raw and normalized TSVs preserve `float64` values; use pandas `float_precision="round_trip"` when verifying equality and ties from the files. [Numerical and plotting receipts](step2-receipts.json)

## Reproduction

Run the tagged benchmark first. Set `PAIR_CACHE` to its directory containing `chr2.zarr` and `CEU_YRI.panel.tsv`, and `RESULTS_DIR` to the directory containing `tag-v1.3.2`. Use the validation metadata JSON written by the run harness. The commands below generate the vNext raw, compatibility and repeated results, then verify every row. The verification command exits with a failure if a comparison fails and writes one JSON receipt per statistic, including SHA-256 hashes for the raw and normalized tables. `--legacy-only` produces a standalone Gate 2a receipt. The repeated comparison covers numerical artifacts and scientific metadata fields. Each sidecar records its own execution time and paths.

```sh
export PYTHONPATH=src
for mode in legacy raw normalize repeat
do
  python3 scripts/validation/step2_run.py --cache "$PAIR_CACHE" --results "$RESULTS_DIR" --mode "$mode" || exit 1
done
python3 scripts/validation/step2_verify.py --zarr "$PAIR_CACHE/chr2.zarr" \
  --panel "$PAIR_CACHE/CEU_YRI.panel.tsv" --results "$RESULTS_DIR" --out "$RESULTS_DIR/gates" \
  --scratch "$PAIR_CACHE"
python3 -m pytest -q tests/test_normalize_vnext.py
```

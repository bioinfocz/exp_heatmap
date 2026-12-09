# Chromosome 2 marker-grid comparison

**The guarded hybrid retained 810,559 of 6,786,300 biallelic SNP records.** It preserved the one site fixed for opposite alleles in the selected populations. It excluded all 461,330 sites carrying a single copy of the pooled minor allele. The pooled two-copy guard excluded 80,008 sites that otherwise cleared the 5% between-population frequency difference. The guarded difference clause added 11 sites beyond the within-population clause.

The comparison uses GRCh37 chromosome 2 from the 1000 Genomes Phase 3 v5b release. The diagnostic manifest contains 10 CEU individuals drawn from 99 eligible CEU and all 108 YRI. All 20 CEU and 216 YRI allele copies were called at every analysed record. The original 2,504-sample release supplied INFO/AF for the tagged rule. All six folded rules used genotypes from the 118 selected individuals. Consequently, differences from the legacy row reflect both the frequency source and the selection rule. [Source VCF](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz) · [Tagged benchmark](step2-benchmark.md)

| Input grid rule | Retained | Gained vs. legacy | Lost vs. legacy | Opposite-fixed kept | Opposite-fixed lost | Pooled singletons kept |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Legacy INFO ALT AF > 0.05 | 586,958 | 0 | 0 | 1 | 0 | 7,925 |
| Pooled folded MAF > 0.05 | 714,361 | 214,038 | 86,635 | 1 | 0 | 0 |
| Pooled folded MAF > 0.01 | 1,221,402 | 659,547 | 25,103 | 1 | 0 | 0 |
| Within either population, folded MAF > 0.01 | 1,324,847 | 751,326 | 13,437 | 0 | 1 | 80,008 |
| Within either population, MAC ≥ 2 | 1,390,634 | 823,272 | 19,596 | 0 | 1 | 0 |
| Within either population, MAC ≥ 3 | 1,214,301 | 656,116 | 28,773 | 0 | 1 | 0 |
| Guarded hybrid candidate | 810,559 | 263,445 | 39,844 | 1 | 0 | 0 |

For the hybrid candidate, a site qualified if either population had folded MAF ≥ 0.05 and MAC ≥ 2, or if the absolute difference in ALT frequency between the two populations was ≥ 0.05 and pooled MAC was ≥ 2. A population needed at least two called haplotypes for a within-population comparison. An opposite-fixed site carried only the reference allele in one population and only the alternate allele in the other.

One private CEU copy gives a frequency of 1/20 (5%). One private YRI copy gives 1/216 (0.46%). This accounts for the 80,008 pooled singletons admitted by the within-population 1% rule in this manifest. The table measures eligible markers. Choosing the primary rule for the reconciled HGDP+1KG cohort remains an author decision.

## Reproduction and checks

After preparing the [tagged benchmark inputs](step2-benchmark.md), run the diagnostic from the repository root with the same Python environment. The output directory must be new.

```sh
PYTHONPATH=src python scripts/validation/step2_grid.py \
  --zarr "$SCRATCH/chr2.zarr" --panel "$SCRATCH/CEU_YRI.panel.tsv" \
  --benchmark "$TAG_RECEIPTS" --out "$GRID_OUTPUT"
```

The script draws samples with `np.random.default_rng(42).choice(sorted(ceu_ids), size=10, replace=False)` in NumPy 2.2.6. It writes the resulting 118-row `manifest.tsv` in original genotype sample order. The selected CEU IDs in draw order were NA12874, NA12718, NA07051, NA12348, NA12045, NA12872, NA12546, NA07056, NA11843 and NA12777. The manifest SHA-256 was `ba492f99de58ba489e86131e7e3b7c8b2064d089893af80ee6a169c5a6f092fc`. The output also includes `selection.json`, `grid_counts.tsv` and `checks.json`. [Diagnostic script](../../scripts/validation/step2_grid.py)

**Chromosome-wide checks passed.** Independent scikit-allel allele counts and integer threshold comparisons reproduced every keep/drop call. Exchanging REF and ALT preserved all six genotype-derived masks. The legacy row matched both the tag's count and its marker-identity SHA-256, `b859915e40a94f701b1385e4fc7622f2f97234b952a1508bccc9eced5ba7a013`. Each TSV row carries its own canonical grid digest. The complete TSV SHA-256 was `7ea250dc36aef800f41b632b8330d1b503c340f71f89e83e9f2060861afdb46d`.
The global MAC guard applies to copies pooled across the selected manifest. A minor allele observed once in each of two populations has pooled MAC two and can qualify, including in a three-population panel. This matches the proposed cohort-singleton exclusion. A separate local two-copy requirement at each frequency extreme would be a different scientific policy for Eda and Adam to consider. The one opposite-fixed site was measured on the 118-person manifest; its frequency in another cohort requires that cohort’s counts.

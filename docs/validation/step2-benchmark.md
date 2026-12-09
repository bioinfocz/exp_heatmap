# One-pair cost on 1000 Genomes chromosome 2

**The Mac completed all four tagged statistics in 54.71 seconds after 268.09 seconds of shared preparation. The largest observed compute peak was 5.50 GiB.** The input included all 99 CEU and 108 YRI individuals from 1000 Genomes Phase 3. Each statistic ran once, in its own native process, over the whole chromosome. The four pairwise TSVs occupied 81.23 MB.

## Measured on 9 December 2026

| Operation | Wall seconds | CPU seconds | Peak RSS (GiB) | Output (MB) | Finite rows | NaN rows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Select 207 samples and biallelic SNPs | 183.51 | 238.93 | 0.046 | 228.67 | | |
| Tagged VCF-to-Zarr preparation | 84.58 | 84.87 | 0.537 | 376.25 | | |
| XP-EHH | 32.48 | 106.51 | 5.494 | 26.58 | 586,422 | 536 |
| XP-nSL | 12.86 | 36.00 | 5.498 | 26.67 | 586,958 | 0 |
| Hudson FST | 4.41 | 4.58 | 5.495 | 27.18 | 582,335 | 4,623 |
| ΔTajima’s D, 13-SNP windows | 4.97 | 5.24 | 5.495 | 0.79 | 0 | 45,150 |

All four commands exited successfully. ΔTajima’s D returned NaN in every window under the tagged implementation. Its small TSV reflects those empty numerical fields. The three site-level statistics returned no positive or negative infinities for this population pair.

The host was a 14-core Apple M4 Pro with 48 GiB RAM, running arm64 macOS and native Python 3.12.0. Versions were scikit-allel 1.3.13, NumPy 2.2.6, pandas 2.3.3, Zarr 2.18.7 and pysam 0.23.3 (bcftools 1.21). The compressed source and results were on a USB SSD and the Zarr on internal APFS. Wall time includes process startup, tag-side filtering, rank computation and writing each TSV. CPU is user plus system time across threads. RSS comes from POSIX `wait4` and is a per-process peak. Sizes are logical bytes in decimal MB. The network download and post-run checks are outside the timed operations.

## Planning scenarios for the 22 autosomes

| Scope | Unordered pairs per statistic | Serial hours, 1 setting | CPU hours, 1 setting | Size, 1 setting | Serial hours, 3 settings | Size, 3 settings |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 populations, four statistics | 28 | 5.0 | 14.0 | 26.9 GB | 15.1 | 80.8 GB |
| 12 populations, four statistics | 66 | 11.9 | 33.1 | 63.5 GB | 35.6 | 190.5 GB |
| 50 populations, four statistics | 1,225 | 220.6 | 614.1 | 1.18 TB | 661.7 | 3.54 TB |
| 63 populations, four statistics | 1,953 | 351.6 | 979.0 | 1.88 TB | 1,054.9 | 5.64 TB |
| 50 populations for both haplotype statistics, 63 for FST | 1,225 / 1,953 | 211.1 | 603.9 | 1.40 TB | 633.3 | 4.21 TB |
| Interactive HTML for 63 populations, same region and display settings as the 50-population example | 3,906 ordered display rows | | | **106.1 MB** | | |

For each statistic, multiply its one-pair measurement by its unordered pair count and by 11.84638. This is the ratio of autosomal span to chromosome 2 span in the source header (2,881,033,286 / 243,199,373 bp). The projections assume equal retained-marker density and cost per base, CEU/YRI-sized groups, and a separate process and plain TSV per pair. Three settings mean three complete runs of each included statistic. The mixed row applies the proposed phased-cohort scope with ΔTajima’s D omitted. The last row uses the published 66.7 MB at 50 populations multiplied by the plan’s rounded ordered-row ratio of 1.59. [Published display benchmark](https://github.com/bioinfocz/exp_heatmap/blob/e5828bf68e723ca558d4a62c841c9c7deeed9f53/README.md#benchmarks)

Shared preparation, raw/normalized vNext products, richer schema columns and additional space for working files are outside these pair-TSV totals. A multi-pair invocation can amortize startup and genotype filtering. Haplotypic scan cost depends on sample size and marker spacing, and an alternative grid changes both integration and output size. The 5.50 GiB peak applies to the measured two-population process. For scale, the same 6,786,300 input positions and 3,376 diploid individuals alone would require 42.67 GiB for one dense int8 genotype array.

Docker was configured for 31.3 GiB and the external SSD had roughly 180 GiB free before the run. The Mac has ample room for one-pair validation. The tagged pair files alone fit an eight-population, single-setting pilot. The measured vNext storage requirements follow below. At 12 populations, three legacy settings alone project to 177.4 GiB of TSVs. The 50/63-population pairwise scenarios warrant server storage or a validated change of representation before launch.

## Storage with the validated vNext settings

We also measured the new files, using the same 207 individuals. Both XP statistics integrated over 645,108 markers with genotype-derived pooled MAF >0.05. FST and ΔTajima’s D used all 6,786,300 input SNP records. The FST files carry all sites, including sites where the denominator is zero. New ΔD files include finite raw window differences and both endpoints. These choices drive the storage decision for this design.

| Statistic | Raw pair TSV (MB) | Normalized pair TSV (MB) | Raw and normalized (MB) |
| --- | ---: | ---: | ---: |
| XP-EHH | 28.65 | 66.45 | 95.10 |
| XP-nSL | 28.74 | 66.57 | 95.30 |
| Hudson FST | 212.60 | 410.83 | 623.43 |
| ΔTajima’s D | 26.35 | 40.15 | 66.50 |

The four statistics occupy **880.33 MB of pair TSVs** for one pair on chr2. The per-population count archives occupied another 94.88 MB across the four raw and four normalized directories. Each archive is shared by the pairs in that run. Reproduce the byte counts with `step2_run.py --mode storage` after computing and normalizing.

Using the same 11.84638 autosomal length factor gives **292.0 GB for eight populations** and **688.3 GB for twelve** for a single four-statistic setting. The mixed 50/63-population design (two XP statistics and FST) gives **17.19 TB for one setting**. These projections cover uncompressed raw and normalized pair TSVs. They assume the observed density, sample sizes, fraction of finite scores and text precision. Future datasets, filters and storage formats will change the totals. A second full run for determinism is a validation expense and is excluded here.

**Compute placement.** Use the Mac for Step 2 and a one-chromosome pilot. Use server storage for a whole-genome pilot retaining both tables under these settings. With ΔTajima’s D omitted, an eight-population pilot still projects to 270.0 GB of pair TSVs. Unfiltered FST accounts for 14.42 TB of the 17.19 TB mixed projection. The team can revisit caching and compressed storage before a 50/63-population run. The large FST output also makes on-demand pair export worth measuring if Step 2e proceeds. In the proposed mixed design, the 106.1 MB HTML projection applies to the 63-population FST view. Keep the 50-population display baseline for the haplotype statistics.

The 1000G ΔTajima’s D result on the published tag reproduces a software defect. The recommendation to omit ΔD from the primary HGDP+1KG phased-cohort scan rests on separate evidence. All 22 upstream autosome headers record the `MAC>=2` filter, which removes release-wide singletons before ExP can recover the site-frequency spectrum. [Phased release documentation](https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/README.md)

## Inputs and checks

The reference release was `v1.3.2`, commit `433c3c7c86aa8316042b2c2010a486d645a9a408`. Biallelic SNP selection used bcftools with `--no-update` to retain the original 2,504-sample INFO/AF while subsetting individuals in VCF order. Tagged `prepare` produced a 6,786,300 × 207 × 2 genotype array. Tagged `compute` kept **586,958** sites using source INFO ALT AF > 0.05. At 17 evenly spaced Zarr row indices the harness verified original positions, REF/ALT, AF and all 207 sample genotypes against the indexed source VCF. Every sampled heterozygote was phased (16 calls). [Phase 3 chromosome 2 VCF](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz) · [Sample panel](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel)

| Object | SHA-256 |
| --- | --- |
| Source VCF, GRCh37 | `537f740d03c872933310523d8b06e896ef166b70d546b2cfeab1ceee0bc566dd` |
| Source panel | `b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858` |
| Ordered CEU/YRI manifest | `b9ce441fe92a622b182aedb82dfe7a1ef6cf106482cd110a72a0f4f36465c524` |
| Retained marker grid | `b859915e40a94f701b1385e4fc7622f2f97234b952a1508bccc9eced5ba7a013` |
| Tagged XP-EHH TSV | `67cbf1bc5358c4f9fb9e2793fda751bb8986c373918198dd1afcebf1125358fb` |
| Tagged XP-nSL TSV | `1eafb085b1f294dc625a55dfb06fcd6b62801d5d873bb9eaa6e6bf1872892913` |
| Tagged Hudson FST TSV | `1982a72de8092283eb77ef4654608e0ef6e694ce516fef2e5d92514a21203350` |
| Tagged ΔTajima’s D TSV | `7c97b19e45bf0da2d3690dbe5c6a26754e1fab785c241cd37fdfa4cbb66d6e6a` |

## Reproduce

From a checkout containing the `v1.3.2` tag, use a Python environment with the measured package versions, the ExP CLI dependencies, and pysam. Place the original VCF, its adjacent `.tbi` and the panel in `local_data/step2/inputs`. Use a fast local filesystem for `--scratch`. The output contains per-command JSON measurements and stderr, the four tagged TSVs, input verification and a machine-readable cost table with chromosome 2 and autosomal scenarios.

```sh
python3 scripts/validation/step2_benchmark.py \
  --inputs local_data/step2/inputs \
  --scratch local_data/step2/tag-cache \
  --out local_data/step2/tag-v1.3.2
```

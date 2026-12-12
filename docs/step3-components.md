# Step 3 population components

Each chromosome has one `counts` directory containing the ordered variant catalog and per-population integer AC, AN and usable haplotype counts. Each arm has a separate directory containing an index into that catalog, float64 XP-EHH and XP-nSL integrations for the selected populations, and a descriptor that pins the shared counts by SHA-256. Directories can be moved together or independently. Pass their current paths when opening them.

## Build a chromosome and an arm

The example uses a prepared chromosome and a sample panel. Choose a new output directory for each build. Use the same full source panel for arm builds. Repeat `--population` to scan a pilot subset. The arm build verifies the source genotypes without recounting alleles.

```sh
python -m exp_heatmap.component_store build-counts "$zarr" "$panel" counts \
  --assembly "$assembly" --dataset "$dataset" --dataset-release "$release"

pin=$(python -m exp_heatmap.component_store freeze-count-grid counts grids/primary \
  --assembly "$assembly" --rule uniform_maf --threshold 0.05)

python -m exp_heatmap.component_store build-arm "$zarr" "$panel" arms/primary \
  --assembly "$assembly" --counts counts --grid grids/primary --grid-sha256 "$pin" \
  --arm primary --workers 4
```

Reuse `counts` when building another arm. The grid digest covers ordered assembly, chromosome, position, REF and ALT. Four workers run the forward and reverse scans of both statistics concurrently for one population at a time. `--workers 1` runs the same arithmetic serially. To expand a pilot into a new output directory, pass `--reuse-arm` with the previous arm's directory. The builder verifies compatible settings and stored integrations, then computes populations that are missing or had failed scans. The reader also accepts original stand-alone `build` outputs.

The count and arm descriptors record a checksum of the sample IDs and populations in genotype column order. Reordering the rows of the panel file is safe because the reader aligns them by sample ID. If the genotype columns change, rebuild the counts and arms together. Existing stores are readable. When building from older counts that lack this checksum, the builder verifies the allele counts against the input genotypes. It recomputes integrations for any earlier arm without a sample order checksum.

## Read pairs

```python
from exp_heatmap.component_store import ComponentStore, CountStore

store = ComponentStore("arms/primary", pin, counts_path="counts", cache_populations=2)
xp = store.pair("xpehh", "CEU", "YRI")
fst = store.pair("hudson_fst", "CEU", "YRI", fst_grid="arm")
store.clear_cache()

counts = CountStore("counts")
all_sites = counts.fst("CEU", "YRI")
primary_sites = counts.fst("CEU", "YRI", frozen_grid="grids/primary", expected_grid_checksum=pin)
```

`fst_grid="all"` is the default for Hudson FST. A counts-only reader can use any compatible frozen grid before a haplotype arm exists. The optional cache holds verified read-only arrays for up to the specified number of populations per open store. A capacity of zero disables it. Evicted entries are read and verified again on access.

## Fit an autosomal background

A background belongs to one ordered pair, statistic and scientific configuration. Supply a JSON catalog with a `chromosomes` array. Each entry declares `chromosome`, `path` to the arm, `counts_path`, `grid_checksum` and optionally `count_grid_checksum`. Paths are relative to the catalog. For counts-only FST, supply `chromosome`, `counts_path` and `count_grid_checksum`. To restrict that FST background to an arm, also supply `arm`, `frozen_grid` and `grid_checksum` in each entry and pass `--fst-grid arm`.

```sh
python -m exp_heatmap.component_background catalog.json regions \
  --statistic xpehh --population-a CEU --population-b YRI \
  --region 2 135000000 137000000
```

The default requires chromosomes 1–22 exactly once. For a diagnostic, name its chromosome set explicitly, for example `--chromosomes 2`. The result records the chromosomes, configuration, per-chromosome eligible counts and total denominator. Finite, status-zero sites determine minimum-competition ranks in both tails and `genome_wide_zscore`. An empty or constant background has undefined z-scores.

Each exported TSV has a matching JSON sidecar identifying its population pair, statistic and full ranking background. Plot an exported interval directly with `exp_heatmap plot regions --chrom 2 -s 135000000 -e 137000000 -o region-2`. Choose an interval covered by one export per pair. For Hudson FST the default directional view shows the upper tail in both directions.

The background report and each TSV sidecar give the number of individuals in each population under `population_sizes`. The list `populations_n_10_to_14` flags either member of the pair with 10 to 14 individuals. The list is empty when neither qualifies. Missing genotypes at individual sites do not affect these counts. This annotation leaves the grid and scores unchanged.

Repeat `--region` to query additional one-based inclusive intervals in the same fit, or reuse `fit_background(...).region(...)` in Python. The exact rank index lives in memory for the active pair. Each query reopens the focal chromosome and decompresses the necessary population archives. Without `--region`, the command exports the requested pair chromosome by chromosome. Routine input errors identify the invalid input. Unexpected command failures write a diagnostic beside the output directory and leave the destination available for a clean retry.

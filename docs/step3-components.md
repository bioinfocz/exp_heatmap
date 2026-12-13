# Reusing population data across pairwise comparisons

With ten populations there are 45 distinct pairs. For XP-EHH and XP-nSL, ExP can scan each population once on a shared set of markers and reconstruct any of the 45 comparisons from those scans. Hudson FST uses the allele counts directly. Adding another population to the comparisons saves work when the markers and inputs stay fixed.

## What can I reuse?

| Stored once | Contents | When to reuse it |
|---|---|---|
| Counts for a chromosome | Ordered SNPs, integer ALT counts (AC), called allele counts (AN) and usable haplotypes for each population | Use the same counts for different marker filters on the same panel. |
| Marker grid | The ordered positions and alleles selected by a rule, with a SHA-256 checksum | Freeze the grid over the full intended panel before choosing a subset of populations to scan. |
| XP components for one grid | Two float64 arrays per scanned population, one for each XP statistic | Reuse a population when its input, grid and integration settings match. Changing the grid can change the score even at a retained site. |

Ranks depend on the pair, statistic and analysis settings. ExP reconstructs the raw values for that comparison, fits the background across the supplied chromosomes, then extracts the requested interval. This keeps the same regional scores when the plotted interval changes.

## Try it on one chromosome

From a checkout containing this feature, run `python -m pip install -e .`. Start with a phased biallelic SNP VCF for chromosome `2` and a tab-separated panel containing `sample` and `pop`. This example uses a GRCh37 panel that includes CEU and YRI. Use empty or new output directories.

```sh
exp_heatmap prepare chr2.snps.vcf.gz --assembly GRCh37 -o chr2.zarr
python -m exp_heatmap.component_store build-counts chr2.zarr panel.tsv counts \
  --assembly GRCh37

pin=$(python -m exp_heatmap.component_store freeze-count-grid counts grids/primary \
  --assembly GRCh37 --rule uniform_maf --threshold 0.05 --inclusive-maf)

python -m exp_heatmap.component_store build-arm chr2.zarr panel.tsv arms/primary \
  --assembly GRCh37 --counts counts --grid grids/primary --grid-sha256 "$pin" \
  --arm primary --population CEU --population YRI --workers 4
```

The example keeps sites with **pooled minor allele frequency ≥ 5%**. The grid command prints a digest of the assembly and ordered chromosome, position, REF and ALT values. The selection rule is recorded separately in `grid.json`. ExP checks the digest and input identities when building or reading the stored components.

Both `freeze-count-grid` and `freeze-grid` accept `--inclusive-maf`. At one minor copy in 20, this option retains the SNP at 5%. The default strict comparison excludes it. The option applies to `uniform_maf` (pooled) and `union_maf` (at least one population) only. For `union_mac`, `--mac 2` already includes two copies. These options belong to the component commands. The existing `exp_heatmap compute` defaults are unchanged.

Create a catalog pointing to the directories just built. Paths are relative to the catalog. In the same shell, run the following to rank on chromosome 2 and plot a region.

```sh
cat > catalog.json <<EOF
{"chromosomes": [
  {"chromosome": "2", "path": "arms/primary", "counts_path": "counts", "grid_checksum": "$pin"}
]}
EOF
python -m exp_heatmap.component_background catalog.json regions \
  --statistic xpehh --population-a CEU --population-b YRI \
  --chromosomes 2 --region 2 136500001 136700000
exp_heatmap plot regions --chrom 2 -s 136500001 -e 136700000 -o region-2
```

**For genome-wide scores**, build the stores separately for each autosome. Include all 22 catalog entries with their respective grid digests and omit `--chromosomes 2`. ExP requires chromosomes 1–22 by default and checks that the panel, rule and relevant settings agree. It selects the plotted interval after fitting the background. Only finite, status-zero values enter the ranks and z-scores. Ties share the smallest rank. An empty or constant background gives an undefined z-score.

Each exported TSV has a JSON file recording the pair and ranking background. The background report and per-file metadata include `population_sizes` and flag populations with 10–14 individuals under `populations_n_10_to_14`. This flag leaves the scores unchanged. Use `--region` repeatedly for multiple one-based inclusive intervals, or omit it to export the pair chromosome by chromosome. Choose one export per pair covering the plotted interval.

## Read the components from Python

```python
import json
from pathlib import Path
from exp_heatmap.component_store import ComponentStore, CountStore

pin = json.loads(Path("grids/primary/grid.json").read_text())["grid_checksum"]
counts = CountStore("counts", cache_populations=2)
store = ComponentStore("arms/primary", pin, counts_path=counts, cache_populations=2)
xp = store.pair("xpehh", "CEU", "YRI")
fst = store.pair("hudson_fst", "CEU", "YRI", fst_grid="arm")
all_sites = counts.fst("CEU", "YRI")
store.clear_cache()
```

Hudson FST defaults to all sites in the count catalog. Choose `fst_grid="arm"` in Python or `--fst-grid arm` on the command line to match the XP markers. A counts-only catalog entry needs `chromosome`, `counts_path` and `count_grid_checksum`. For a filtered counts-only analysis add `arm`, `frozen_grid` and `grid_checksum` and request the arm grid. The default FST plot shows the upper tail in both directions.

## Expand a run

- Keep the same full panel for counts and components. Repeat `--population` to scan a subset or omit it to scan the panel. To expand, build into a new directory and pass `--reuse-arm` with the previous directory. ExP checks the stored inputs and integrations, scans missing populations and retries failed scans. Four workers run the forward and reverse scans of both XP statistics concurrently for one population at a time. Use `--workers 1` for serial execution.
- Panel rows can be reordered because samples are matched by ID. If the genotype columns change, rebuild counts and components together. Older stores remain readable. For older counts without a sample-order checksum, ExP verifies counts against the genotypes and recomputes integrations that lack that checksum.
- Multiple grids on one chromosome can share the same `CountStore`. The cache holds verified read-only arrays for up to `cache_populations` populations. Zero disables it. Evicted arrays are verified again on access. Clearing a store also clears its shared count cache.
- Keep the input directories and their metadata together. If a command fails unexpectedly, look beside the destination for the diagnostic file. Correct the cause and retry with the same destination.

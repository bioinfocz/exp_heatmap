# Which selection signals survive a different marker list?

`compare-hits` answers a directional question for one population pair. Of the sites or windows in the primary top 1% (or 5%), how many also qualify in the sensitivity run? It reports both tails separately for XP-EHH and XP-nSL, and the upper tail for Hudson FST.

## Run it from the command line

Start with two directories of raw `exp_heatmap compute` results. Each contains one subdirectory per chromosome. Keep the pair TSVs, their JSON sidecars and the accompanying `population-counts.npz` together. The two directories can use different marker filters. Use the same assembly, dataset, release, statistic and ordered pair.

```sh
exp_heatmap compare-hits raw/primary raw/sensitivity \
  -t xpehh --population-a CEU --population-b YRI -o hit-report
```

The default checks for autosomes 1 through 22 in both directories. To try the command on a smaller background, repeat `--chromosome` once per chromosome in each input. For example, two single-chromosome directories work as follows.

```sh
exp_heatmap compare-hits raw/primary/chr2 raw/sensitivity/chr2 \
  -t xpehh --population-a CEU --population-b YRI \
  --chromosome 2 -o hit-report-chr2
```

A raw pair TSV can also stand in for its directory. Match the population order in the sidecars. The command checks exact population labels, including underscores. Chromosome labels such as `2`, `chr2` and `chr02` identify the same autosome. The command rejects duplicate or missing chromosomes. Normalized tables, legacy outputs and regional exports are unsuitable because the comparison needs the complete raw ranking backgrounds. The existing `exp_heatmap compare` command still displays two regions.

## Check what changed

Each run needs consistent settings across chromosomes. For multi-chromosome XP-EHH, use one combined genetic map or accessibility BED for all chromosomes whenever you supply those files. ExP checks their file hashes. Raw scores must be finite on rows marked `ok` and missing (NaN) on every other row.

- Both runs must agree on the recorded dataset, release, assembly, QC policy, relatedness policy and population label source. If optional metadata is absent on both sides, verify it independently.
- With the same sample manifest, each chromosome must have matching genotype checksums. ExP hashes the selected samples' genotypes **before** filtering markers. Use the same prepared input and sample order for both grids.
- Use `--allow-panel-change` only for an intentional change of sample manifest. With different panels the whole-panel genotype checksums cannot establish whether the focal samples stayed the same. Check those samples separately. If they change too, the comparison includes that effect.
- The command warns about differences beyond the grid, such as a different FST clipping policy, input VCF checksum or backend version. Read `non_grid_differences` in `report.json` before attributing changes to the marker filter.

## Read the report

Choose a new or empty output directory. Three tab-separated tables and a JSON record are published together.

| File | What to look for |
|---|---|
| `comparison.tsv` | Read `chromosome=all` for the whole background. The other rows partition the same discoveries by chromosome. Adding the whole-background row to the slices would count them twice. |
| `cutoffs.tsv` | For each run, tail, unit and percentage, compare eligible, nominal and selected counts. `boundary_tie_count` includes the whole tie. `extra_tied_count` counts only additions beyond the nominal target. |
| `leaders.tsv` | A preview of up to 50 top 5% sites per tail in each run, with coordinates, alleles, raw values, ranks, z-scores and gaps. `tie_truncated=True` marks a tied group split by the preview limit. |
| `report.json` | Pair, assembly, chromosome coverage, panel change, settings, eligibility totals, input and output checksums and a `preview_splits_tie` flag per tail. |

The primary list is A and the sensitivity list is B. **Recovery** divides the shared count by the size of A. **Jaccard** divides the same count by the number selected in either list. If all 60 primary sites survive and B contains 150, recovery is 100% and Jaccard is 40%. Report both list sizes. Undefined fractions are blank in the TSVs and `None` in Python.

Each primary hit has exactly one outcome.

- `recovered` means selected in the same tail in B.
- `absent` means the exact SNP or the entire window is missing from B's marker grid.
- `ineligible` means present but excluded from ranking in B.
- `below_cutoff` means still eligible but outside B's selected tail.

A SNP matches on chromosome, one-based position, REF and ALT. Fixed 100 kb windows start at base 1. Each needs ten eligible sites. A window is ranked by its highest or lowest score for the corresponding tail. The leading SNP may move within a recovered window. For windows, `recovered_sites_primary` and `recovered_sites_sensitivity` count eligible sites in the shared windows on each side.

## Try a peak shift in Python

This small example moves the highest site from position 100 to position 99 within one window. It needs no project data.

```python
import numpy as np
from exp_heatmap.hits import compare, summarize

pos = np.arange(1, 101)
ref = np.full(100, b"A", dtype="S1")
alt = np.full(100, b"G", dtype="S1")
status = np.zeros(100, dtype="u1")

def score(values):
    blocks = {2: (pos, ref, alt, values, status)}
    return summarize(blocks, "xpehh", assembly="GRCh38",
                     population_a="A", population_b="B")

raw = np.linspace(-1, 1, 100)
primary = score(raw)
shifted = raw.copy()
shifted[-2:] = raw[-2:][::-1]
sensitivity = score(shifted)
rows = compare(primary, sensitivity)
top = {r["unit"]: r for r in rows if r["chromosome"] == "all"
       and r["percent"] == 1 and r["tail"] == "upper"}
assert top["site"]["recovery"] == 0.0
assert top["site"]["below_cutoff"] == 1
assert top["window"]["recovery"] == 1.0
```

Supply one block per chromosome with equal-length arrays of sorted integer positions, single-byte uppercase A/C/G/T alleles, raw scores and integer ExP status codes. The mapping declares the complete background. Represent a chromosome that was analysed but had zero markers with five empty arrays of the same dtypes. A missing chromosome key on only one side raises an error. When both sides omit the same chromosome the Python caller is responsible for detecting the omission. Supply unrounded scores. Metadata passed to Python describes the inputs and must be accurate.

## Ranking conventions

1. Only finite scores with status zero qualify. Pool them over the supplied chromosomes for each run separately, then split the results by chromosome. A chromosome slice may contain no hits.
2. Select the ceiling of the eligible count times 1% or 5%, including everyone tied at the boundary. All ties share their smallest rank. The rank score is `-log10(rank / eligible_count)`. A percentile identifies a relative tail. It does not imply a particular sign or biological significance.
3. Window ranks use eligible window extremes. Z-scores use the pooled site mean and population standard deviation for both units. They are undefined for a constant or empty background. The nominal gap is the distance to the next value at the target count. The post-tie gap skips to the next distinct value.
4. Genomic order breaks ties for display only. For example, 75 sites tied for first can fill a 50-row preview. All 75 still enter the comparison. In Python, `summarize(..., export_all=True)` returns every selected top 5% site in `leaders` and can use substantially more memory. Selection and comparison always include the full ties.

The implementation processes one pair at a time in memory. Peak memory depends on the number of input markers and on the number of ties. No population-specific study data or scheduler is required.

# Which selection signals survive a different marker list?

`compare-hits` answers a directional question for one population pair. Of the sites or windows in the primary top 1% (or 5%), how many also qualify in the sensitivity run? It reports both tails separately for XP-EHH, XP-nSL and signed ΔDAF, and the upper tail for Hudson FST.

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

The primary list is A and the final sensitivity list is C. **Recovery** divides the shared count by the size of A. **Jaccard** divides the same count by the number selected in either list. If all 60 primary sites survive and C contains 150, recovery is 100% and Jaccard is 40%. Report both list sizes. Undefined fractions are blank in the TSVs and `None` in Python.

Each primary hit has exactly one outcome.

- `recovered` means selected in the same tail in C.
- `absent` means the exact SNP or the entire window is missing from C's marker grid.
- `ineligible` means present but excluded from ranking in C.
- `below_cutoff` means still eligible but outside C's selected tail.

A SNP matches on chromosome, one-based position, REF and ALT. Fixed 100 kb windows start at base 1. Each needs ten eligible sites. A window is ranked by its highest or lowest score for the corresponding tail. The leading SNP may move within a recovered window. For windows, `recovered_sites_primary` and `recovered_sites_sensitivity` count eligible sites in the shared windows on each side.

## Why did the list change?

A **grid rule** determines which SNPs enter a scan. The **grid** is the resulting set of SNPs for a specific input and population set. A wider grid may change the scores of the original SNPs. It also introduces competitors and can give the top 1% more places. To measure these effects in sequence, run one command.

```sh
exp_heatmap compare-hits raw/primary raw/sensitivity \
  -t xpehh --population-a CEU --population-b YRI --decompose -o breakdown
```

Look at the `chromosome=all` rows in `comparison.tsv`. Follow the same original hits throughout. For example, suppose a scan starts with 200 eligible SNPs and grows to 400. All 200 original SNPs remain eligible. The first two hits are X and Y.

| Stage in `cutoffs.tsv` | Which candidates compete? | Example top 1% in order |
|---|---|---|
| `primary` (A) | Original scores on all original eligible SNPs | X, Y |
| `A0` | Original scores on SNPs eligible in both runs | X, Y |
| `B` | Sensitivity scores on those same SNPs | X, Z |
| `K` | All eligible sensitivity SNPs with the nominal number of places from A0 | New SNP, X |
| `sensitivity` (C) | All eligible sensitivity SNPs with their own top 1% | New SNP, X, Z, Y |

Final recovery is 100%. X kept a place throughout. Y dropped out at B and returned only when the list grew to four. Z was already eligible in the original run. The new SNP entered on the wider grid.

- Check `shared_eligible`, `a0_selected` and `a_in_a0` first. If some original SNPs lose eligibility, A0 can have a smaller budget and different members. `a0_in_b` counts A0 hits selected at B. `kept_b` tracks original A hits selected at B.
- Compare `kept_b`, `kept_k` and `recovered`. At K use the ceiling of the percentage times the shared eligible count, before adding ties. Zero shared sites give zero places. `regained = recovered - kept_k` counts hits admitted from K to C, including any that had passed B but lost at K. The order of these comparisons matters.
- `continuous`, `lost_late`, `returned` and `neither` count original hits selected at both B and C, only B, only C or neither. They describe two checkpoints. A hit counted in `continuous` can still miss K. These four counts plus `unsupported` sum to `primary_selected`.
- Read gains from C in the opposite direction. `gain_added` counts identities absent from A's grid, `gain_newly_eligible` counts previously ineligible identities and `gain_reranked` counts previously eligible non-hits. Their sum is `sensitivity_selected - recovered`.
- `reverse_overlap` divides the recovered count by the final list size. `exact_recovery` and `at_least_95pct` are 0/1 indicators calculated from integer counts, blank for an empty primary list. Sum each across pairs for the same contrast, unit, tail and percentage using only the `all` rows.

**Two checks before interpreting a return**

1. If both grids have 1,000 eligible SNPs but only 500 in common, A and C each have ten nominal places at 1%. A0, B and K have five. Even with identical scores at every shared site and the same ten final hits, five hits can drop out at A0 and return at C. Check `restricted_primary_support` in the report. When eligibility shrinks, use `a0_in_b / a0_selected` for recovery after rescoring the shared set if the denominator is positive. The change from K to C measures growth relative to the shared budget.
2. One extra nominal place can bring back many hits. If ten new SNPs outrank a tie of 60 original hits, ten places at K recover none. Eleven places at C recover all 60. Compare `selected_count` with `nominal_count` before describing the size of the change.

### Windows can change twice

A0 and B use windows with at least ten **shared eligible SNPs**. B scores those SNPs on the sensitivity grid. B2 recomputes each peak using every eligible sensitivity SNP in those same windows. C then ranks all qualifying sensitivity windows. Window rows use B2 instead of K. Read `kept_b2` alongside `kept_b` and `recovered`.

The eight columns `b000` through `b111` give each supported primary window's path in B, B2, C order. For example, `b101` counts windows selected at B, displaced at B2 and selected again at C. B2 and C use identical scores on the shared windows. Moving the cutoff can add or remove shared windows, never both within one tail and percentage.

A window with ten eligible sites in each run but only nine in common is `unsupported`. It can still qualify at C. In both units, `recovered = continuous + returned + recovered_unsupported`. Unsupported SNPs cannot be recovered.

### Check the denominators and inputs

The `arm` column in `cutoffs.tsv` labels each stage. Compare `eligible_count`, `nominal_count` and `selected_count`. Every cutoff retains its complete tie. A0 and B use their respective shared-site score distributions for z-scores. K and B2 use C's full site distribution. The leader preview still covers only the endpoints. Omitting `--decompose` preserves the original tables.

In `report.json`, `grid_comparison` distinguishes changes to the grid rule, the panel that defined it, the two focal samples and the actual per-chromosome grid checksums. A different checksum can also reflect a different chromosome label or marker order. For genotype-based rules, new raw outputs record the defining populations and manifest digest. New outputs also hash the sorted sample IDs within each population. Older files may lack this detail. A JSON `null` means unknown or inapplicable. The sample manifest guard still applies. Matching sample IDs alone cannot verify genotypes across changed panels.

For `-t delta_daf`, supply signed raw ΔDAF outputs with ancestral provenance, an orientation array in the count archive and the `pair_polymorphic` column. The reader checks the mask and reconstructs each valid score from allele counts and orientation. Unknown ancestry requires status 5. Other exclusions can also mask sites. Invariant zeroes stay outside the ranking. A polymorphic zero and opposite fixation (±1) remain eligible with status zero.

The same ancestral source must agree on shared SNPs even when the grids differ. When sources differ, `changed_ancestral_calls` counts discordant orientations (including transitions to or from unknown) on shared markers by chromosome, omitting zero counts. The command flags these differences in `non_grid_differences`. These checks verify consistency with the stored annotation. They cannot establish its accuracy.

### Reproduce the example in Python

```python
import numpy as np
from exp_heatmap.hit_decomposition import decompose

def data(values):
    n = len(values)
    return {1: (np.arange(1, n + 1), np.full(n, b"A"), np.full(n, b"C"),
                np.asarray(values), np.zeros(n, dtype="u1"))}

a = data([9, 8] + [0] * 198)
c = data([9, 7, 8] + [0] * 197 + [10] + [0] * 199)
result = decompose(a, c, "xpehh", assembly="GRCh38", population_a="A", population_b="B")
r = next(x for x in result.comparison if x["chromosome"] == "all"
         and x["unit"] == "site" and x["tail"] == "upper" and x["percent"] == 1)
assert (r["primary_selected"], r["kept_b"], r["kept_k"], r["recovered"]) == (2, 1, 1, 2)
```

Supply blocks as in the example below. For signed ΔDAF, append a sixth array containing the binary pair-polymorphic mask. The Python caller supplies the input provenance and is responsible for matching samples and settings. This calculation holds both chromosome mappings in memory. Process one population pair at a time.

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

1. Scores must be finite with status zero. Signed ΔDAF also requires `pair_polymorphic=1`. The mask checks whether both alleles occur anywhere in the combined pair, even if only one population has calls. The minimum called count applies to each population separately. Pool eligible scores over the supplied chromosomes for each run, then split the results by chromosome. A chromosome slice may contain no hits.
2. Select the ceiling of the eligible count times 1% or 5%, including everyone tied at the boundary. All ties share their smallest rank. The rank score is `-log10(rank / eligible_count)`. A percentile identifies a relative tail. It does not imply a particular sign or biological significance.
3. Window ranks use eligible window extremes. Z-scores use the pooled site mean and population standard deviation for both units. They are undefined for a constant or empty background. The nominal gap is the distance to the next value at the target count. The post-tie gap skips to the next distinct value.
4. Genomic order breaks ties for display only. For example, 75 sites tied for first can fill a 50-row preview. All 75 still enter the comparison. In Python, `summarize(..., export_all=True)` returns every selected top 5% site in `leaders` and can use substantially more memory. Selection and comparison always include the full ties.

The implementation processes one pair at a time in memory. Peak memory depends on the number of input markers and on the number of ties. No population-specific study data or scheduler is required.

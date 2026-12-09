# Published chromosome 2 comparison

**The July 2025 workflow reproduces all 588,621 deposited CEU/YRI XP-EHH values to floating-point precision and both stored ranks exactly.** The current biallelic workflow gives different values on some of the same coordinates. Its schema-only compatibility run separately reproduces the fresh `v1.3.2` tag exactly. This comparison uses the same population order as the [four-statistic release regression](step2-gates.md).

| CEU/YRI comparison | Coordinates compared | Raw XP-EHH | Stored ascending and descending ranks |
| --- | ---: | --- | --- |
| Fresh tag against vNext compatibility on the same biallelic input | 586,958 | Exact, including all 536 NaN positions | Both exact |
| Zenodo against fresh tag on common coordinates | 585,894 | 212,128 exact, 228,747 within 10⁻¹², maximum absolute difference 1.228809 | 96,774 ascending and 224,876 descending exact |
| Zenodo against reconstructed July settings, on every published coordinate | 588,621 | 587,589 bit-identical, all within 4.45 × 10⁻¹⁶ (observed maximum 4.440892098500626 × 10⁻¹⁶) | Both exact at every row |

The position comparison used the deposited `CEU_YRI.tsv` and the same forward population order in both reruns. The archive labels the chromosome `chr2_recoded` and stores position without REF/ALT or an assembly declaration. All shared coordinates occur once in each score table and once among the biallelic SNP positions in the tagged input. The reconstruction supplies independent evidence for alignment to GRCh37. At LCT, the archive had 1,948 displayed markers, including all 1,935 from the fresh tag. [Comparison receipt](step2-published-chr2.json) · [Tagged inputs, assembly and environment](step2-benchmark.md)

## Why the values differ

The fresh tag retained 586,958 biallelic markers. The July workflow retained 589,688 marker records, including **2,730 multiallelic SNPs**. Its instructions removed indels with VCFtools. Its code kept sites at **first ALT allele INFO/AF > 0.05**. At the 2,727 coordinates present in the archive and absent from the fresh tag, the original v5b VCF contained precisely 2,719 triallelic and eight tetra-allelic SNPs. All passed the historical first-ALT threshold. Including these markers changes the haplotype integration grid and can change XP-EHH at neighboring shared positions. Restoring this grid recovered the archived raw values. [July preparation instructions](https://github.com/bioinfocz/exp_heatmap/blob/54b014f853397a118690af812dd9945374717923/README.md#L88-L99) · [Historical frequency filter](https://github.com/bioinfocz/exp_heatmap/blob/54b014f853397a118690af812dd9945374717923/src/exp_heatmap/preprocessing.py#L13-L15)

The July implementation ranked against **all 589,688 rows**, then removed rows undefined for any pair. CEU/YRI alone had 534 undefined positions, giving 589,154 finite rows. The deposit omitted another 533 CEU/YRI-finite rows. A separately retrieved published ACB/TSI table has the identical ordered 588,621 coordinates. The one-pair reconstruction used the deposit’s positions for the final comparison. Independently deriving that last 533-row exclusion would require the original all-pair mask or the other pair results. The fresh tag instead retained all 586,958 rows and ranked its 586,422 nonmissing values. Changing the denominator alone did not recover the archive. [July mask and ranking code](https://github.com/bioinfocz/exp_heatmap/blob/54b014f853397a118690af812dd9945374717923/src/exp_heatmap/tests.py#L151-L214) · [Tagged ranking code](https://github.com/bioinfocz/exp_heatmap/blob/433c3c7c86aa8316042b2c2010a486d645a9a408/src/exp_heatmap/rank_tools.py#L89-L110)

## Provenance and reproducibility

Zenodo lists the publication date as 22 July 2025. The tar entry for CEU/YRI is dated 21 July 2025 at 10:17:14 UTC. Commit `54b014f853397a118690af812dd9945374717923` (package 1.1.4) is the last public main-line commit before that timestamp. The tag `433c3c7` dates to 31 July 2026. The deposit describes a Phase 3 chromosome 2 VCF and supplies no exact input, sample-manifest, dependency or code identifiers. The successful reconstruction establishes numerical compatibility. Only the depositor’s run log, input hashes, software lock and original mask could authenticate those historical details. The single-pair output restricted to the deposited coordinates has different file bytes because some raw floating-point values differ at the last place. [Zenodo deposit](https://zenodo.org/records/16364351) · [File registry](https://zenodo.org/api/records/16364351/files) · [July source](https://github.com/bioinfocz/exp_heatmap/tree/54b014f853397a118690af812dd9945374717923)

| Item | Fingerprint |
| --- | --- |
| `chr2_output.tar.gz`, 2,901,220,239 compressed bytes | Registry MD5 `9fa6d795024a0cb0871f3c7fb5ed8cf9` |
| Published CEU/YRI member, 31,384,878 bytes | SHA-256 `87dfd70cb0fcf787102ce982b8eb5c2b89b6692542adae65bbc9d1d29f6df77b` |
| Published ACB/TSI control member | SHA-256 `42ce18eccb2a43df14bcadadfeb8164d47ca0592d72af3d5713fda481bb73510` |
| Ordered published positions, both pairs, little-endian 64-bit integers | SHA-256 `d919ee644eb76a716e144b61df67e4c1865f28dd684a6e8668f8d94b7c46f9e7` |
| Fresh tagged CEU/YRI member | SHA-256 `67cbf1bc5358c4f9fb9e2793fda751bb8986c373918198dd1afcebf1125358fb` |
| July one-pair output, before projection to published positions | SHA-256 `d70353b5b1bd9673aed0531390186ea8b13be6145ae1149b21452e2e75562574` |

We read the gzip stream through its 62nd tar entry to extract CEU/YRI, closing the connection after 546,832,384 compressed bytes. A separate bounded request read 9,437,184 bytes through the ACB/TSI control member. The archive-wide MD5 above comes from the registry. The member hashes come from the downloaded bytes. The local Docker smoke run and the repository’s LCT reconstruction use regional integration and ranking backgrounds. Neither substitutes for the chromosome-wide comparison. [Docker smoke and numerical checks](step2-gates.md) · [Repository LCT reconstruction](https://github.com/bioinfocz/exp_heatmap/blob/e5828bf68e723ca558d4a62c841c9c7deeed9f53/scripts/validation/run_1kg_chr2_lct_reconstruction.sh)

The reconstruction kept all 99 CEU and 108 YRI diploids in VCF order and retained the original 2,504-sample INFO/AF. A permissive preselection at first ALT AF ≥ 0.04 reduced intermediate disk use. The unchanged historical code then applied its strict > 0.05 threshold. VCFtools 0.1.16 ran in Docker. The historical package used scikit-allel 1.3.13 on the Mac. The commands below use the original v5b chromosome 2 VCF, ordered sample list and pair panel from the one-pair benchmark. The `bcftools view` operation ran via pysam’s bundled bcftools 1.21; the CLI spelling is shown here. [Complete numerical checks](../../scripts/validation/step2_published_chr2.py)

```sh
# Extract only the named archive member with macOS BSD tar.
curl -fsSL 'https://zenodo.org/api/records/16364351/files/chr2_output.tar.gz/content' |
  tar -xOqzf - chr2_output/CEU_YRI.tsv > published_CEU_YRI.tsv

mkdir -p july-source
git -C "$EXP_REPO" archive 54b014f853397a118690af812dd9945374717923 src | tar -xf - -C july-source
bcftools view --no-update -S "$PAIR_SAMPLES" -i 'INFO/AF[0] >= 0.04' --threads 3 \
  -Oz -o historical_candidates.vcf.gz "$PHASE3_VCF"
vcftools --gzvcf historical_candidates.vcf.gz --remove-indels --recode --recode-INFO-all --out chr2_recoded
PYTHONPATH="$PWD/july-source/src" python3 - "$PAIR_PANEL" <<'PY'
from exp_heatmap import prepare, compute
import sys
prepare("chr2_recoded.recode.vcf", "chr2_recoded.zarr")
compute("chr2_recoded.zarr", sys.argv[1], "july-CEU-YRI", "xpehh")
PY
python3 "$EXP_REPO/scripts/validation/step2_published_chr2.py" published_CEU_YRI.tsv "$TAGGED_TSV" \
  "$TAGGED_ZARR" comparison.json --source-vcf "$PHASE3_VCF" \
  --historical-pair july-CEU-YRI/CEU_YRI.tsv --historical-zarr chr2_recoded.zarr
```

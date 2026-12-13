# Comparing derived allele frequencies (ΔDAF)

At a site where we know the ancestral allele, which population carries the derived allele more often? For the pair A, B, ExP reports **DAF in A minus DAF in B**. For example, frequencies of 60% and 20% give +0.40, a difference of 40 percentage points. Reversing the populations changes the sign. Either REF or ALT can be ancestral.

## Run one chromosome

From a checkout containing this feature, run `python -m pip install -e .`. Use a biallelic SNP VCF, a tab-separated panel with `sample` and `pop` columns, and the assembly of the input. This example reads the VCF's `INFO/AA` field on chromosome `2`.

```sh
exp_heatmap prepare chr2.snps.vcf.gz --assembly GRCh37 -o chr2.zarr
exp_heatmap compute chr2.zarr panel.tsv -t delta_daf -o raw/chr2
exp_heatmap normalize raw/chr2 -o normalized
exp_heatmap plot normalized --chrom 2 -s 136500001 -e 136700000 -o region
```

This example ranks sites within chromosome 2. For a genome-wide background, compute each chromosome separately and pass all the raw directories to a single `normalize` call. Keep the assembly, population panel, filtering settings and ancestral source consistent. By default ΔDAF uses all input SNPs with no additional frequency filter. It is available in the corrected workflow only.

**Older Zarr inputs.** If the VCF has ambiguous annotations such as `AA=A,G`, an older conversion may have retained only the first base. Prepare the Zarr again from the original VCF before relying on `INFO/AA`, or supply an external source.

## Use a versioned external annotation

Replace the compute command above with one of these alternatives. Set `RELEASE` to the actual release identifier for the file. Use the same assembly and contig names as the VCF.

```sh
exp_heatmap compute chr2.zarr panel.tsv -t delta_daf -o raw/chr2 \
  --ancestral-fasta ancestral.fa.gz --ancestral-version "$RELEASE"
```

```sh
exp_heatmap compute chr2.zarr panel.tsv -t delta_daf -o raw/chr2 \
  --ancestral-tsv ancestral.tsv.gz --ancestral-version "$RELEASE"
```

- **FASTA.** The first word after `>` must match the contig exactly. For chromosome `2`, use `>2` or `>2 description`. The sequence must start at base 1 and extend through the last input SNP.
- **TSV.** Include a header with `CHROM`, `POS` (one-based), `REF`, `ALT` and `AA`. ExP uses all four marker fields to distinguish different alleles at the same position.
- **Provenance.** Plain text and gzip files are supported. ExP records a SHA-256 digest of the external file. Pass `--ancestral-sha256` with the expected digest to check it before use. For `INFO/AA`, the digest covers the prepared annotations in input order. The pair JSON also records orientation checksums and counts of accepted and masked calls.

An external source replaces `INFO/AA` for the whole run. Missing annotations stay missing. With `INFO/AA`, ExP reads the token before the first `|`. It accepts a single uppercase A, C, G or T matching REF or ALT. Unknown, lowercase, conflicting and mismatched calls receive status 5.

## Which sites enter the ranks?

Only finite, status-zero rows with `pair_polymorphic = 1` contribute to ranks and z-scores. ExP checks whether both alleles occur across the two populations together.

| Example | Raw ΔDAF | Ranked? |
|---|---:|---|
| Both populations fixed for the same allele | 0.0 | No |
| Both populations have derived frequency 0.40 | 0.0 | Yes |
| A fixed for the derived allele, B fixed for the ancestral allele | +1.0 | Yes |
| B fixed for the derived allele, A fixed for the ancestral allele | −1.0 | Yes |
| Ancestral allele unknown | Missing | No |

Read `population_a` and `population_b` in the output to establish direction. The default heatmap uses the upper tail for A versus B and the lower tail for B versus A. These are descriptive ranks. A frequency difference alone cannot establish why the populations differ.

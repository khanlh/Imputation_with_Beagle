# Imputation with Beagle

Imputes low-coverage samples from a high-coverage reference panel using
[Beagle 5](https://faculty.washington.edu/browning/beagle/beagle.html).

1. Normalise and merge the low-coverage VCFs (biallelic SNPs).
2. Filter the panel (MAF, missing rate) and **phase it with Beagle**.
3. Impute the low-coverage samples.
4. Measure accuracy on samples present in both sets. These are **removed from
   the panel first**, so the result is not inflated.

## Requirements

`bcftools` (with the `fill-tags` plugin), Java 8+ and a Beagle 5 jar.

## Usage

```bash
./beagle.sh --ref genome.fa --panel highcov.vcf.gz \
    --lowcov-dir lowcov_vcf/ --beagle-jar beagle.jar \
    --out beagle_out --threads 8 --mem 32
```

Use `--no-eval` for a production run that keeps every sample in the panel.
Sample names must match between the two sets for the evaluation to work.

## Output

| File | Content |
|---|---|
| `imputed.vcf.gz` | Imputed genotypes |
| `panel.phased.vcf.gz` | Phased reference panel |
| `accuracy.per_sample.tsv` | Concordance and dosage r² per held-out sample |
| `accuracy.stats.txt` | Full `bcftools stats` output, including by allele frequency |

## Limitation

Beagle 5 uses called genotypes (GT), not genotype likelihoods. At very low depth
(around 0.5X) called genotypes are unreliable; tools that use likelihoods or
reads, such as GLIMPSE2 or QUILT, are usually a better fit.

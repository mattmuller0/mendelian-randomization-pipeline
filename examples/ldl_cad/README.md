# LDL-C → Coronary Artery Disease Example

This example demonstrates running a Mendelian randomization analysis to test the causal effect of LDL cholesterol on coronary artery disease (CAD).

## Background

LDL cholesterol is a well-established causal risk factor for coronary artery disease. This analysis serves as a positive control to validate the pipeline produces expected results.

### Expected Results

Based on published MR studies (Ference et al., JACC 2017):

- **Expected effect**: Positive causal effect (β ≈ 0.5-0.7 per SD)
- **Expected p-value**: Highly significant (p < 1e-10)
- **Expected interpretation**: Each standard deviation increase in genetically-predicted LDL-C increases CAD risk by approximately 50-70%

## Data Sources

You will need GWAS-VCF files for:

1. **LDL-C exposure**: e.g., Global Lipids Genetics Consortium
2. **CAD outcome**: e.g., CARDIoGRAMplusC4D

### Obtaining Data

GWAS-VCF files can be downloaded from:

- [OpenGWAS](https://gwas.mrcieu.ac.uk/)
- [GWAS Catalog](https://www.ebi.ac.uk/gwas/)

Example OpenGWAS IDs:
- LDL-C: `ieu-a-300`
- CAD: `ieu-a-7`

## Running the Analysis

### Using Docker

```bash
docker run -v /path/to/data:/data mr-pipeline \
  --exposure /data/ldl_gwas.vcf.gz \
  --outcome /data/cad_gwas.vcf.gz \
  --exposure-trait "LDL-C" \
  --outcome-trait "CAD" \
  --output /data/results/ldl_cad/ \
  --config /data/config.yaml
```

### Using R directly

```bash
Rscript R/main.R \
  --exposure data/ldl_gwas.vcf.gz \
  --outcome data/cad_gwas.vcf.gz \
  --exposure-trait "LDL-C" \
  --outcome-trait "CAD" \
  --output results/ldl_cad/ \
  --config examples/ldl_cad/config.yaml
```

## Expected Output Files

After running the analysis, you should find:

```
results/ldl_cad/
├── results.json           # Full results in JSON format
├── results_summary.tsv    # Summary table
├── harmonised_data.tsv    # Full harmonized dataset
├── report.html            # Interactive HTML report
└── plots/
    ├── scatter.pdf        # SNP effects scatter plot
    ├── forest.pdf         # Method comparison forest plot
    ├── funnel.pdf         # Funnel plot for pleiotropy
    └── loo.pdf            # Leave-one-out analysis
```

## Interpreting Results

### Primary Result (IVW)

Look for:
- β ≈ 0.5-0.7 (positive effect)
- p < 0.05 (ideally << 0.001)

### Sensitivity Analyses

- **Heterogeneity**: Some heterogeneity expected (I² ~ 30-50%)
- **MR-Egger intercept**: Should not be significantly different from zero
- **Consistent direction**: All methods should show positive effect

### Quality Control

- **F-statistics**: All instruments should have F > 10
- **Steiger test**: Should confirm exposure → outcome direction
- **MR-PRESSO**: May identify 1-2 outlier SNPs

## Validation

Compare your results with published findings:

| Study | Method | OR per SD | 95% CI |
|-------|--------|-----------|--------|
| Ference 2017 | IVW | 1.63 | 1.54-1.73 |
| Holmes 2017 | IVW | 1.57 | 1.45-1.70 |

β ≈ ln(OR), so OR of 1.6 corresponds to β ≈ 0.47

## Troubleshooting

### No significant instruments

- Check p-value threshold (should be 5e-8)
- Verify exposure VCF contains p-values

### Low instrument count after clumping

- Check population matches your data (default: EUR)
- May need local LD reference if OpenGWAS API fails

### Unexpected results

- Verify correct exposure/outcome files
- Check allele frequency field is present for harmonisation

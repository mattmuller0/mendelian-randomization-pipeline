# Mendelian Randomization Pipeline

A Docker-based R pipeline for two-sample Mendelian randomization (MR) analysis using GWAS summary statistics. Follows best practices from the MRCIEU and adheres to STROBE-MR reporting standards.

## Features

- **GWAS-VCF input**: Standard GWAS-VCF format for exposure and outcome data
- **Multiple MR methods**: IVW, MR-Egger, weighted/simple median, weighted mode
- **Comprehensive sensitivity analyses**: Heterogeneity, pleiotropy, Steiger test, MR-PRESSO
- **Publication-ready outputs**: JSON, TSV, diagnostic plots, and interactive HTML reports
- **Reproducible**: Docker container with renv for version-locked R environment

## Quick Start

### Using Docker

```bash
# Build the container
docker build -t mr-pipeline .

# Run analysis
docker run -v /path/to/data:/data mr-pipeline \
  --exposure /data/exposure.vcf.gz \
  --outcome /data/outcome.vcf.gz \
  --exposure-trait "LDL-C" \
  --outcome-trait "CAD" \
  --output /data/results/
```

### Using R Directly

```bash
Rscript R/main.R \
  --exposure data/exposure.vcf.gz \
  --outcome data/outcome.vcf.gz \
  --exposure-trait "LDL-C" \
  --outcome-trait "CAD" \
  --output results/
```

## Installation

### Docker (Recommended)

```bash
git clone https://github.com/your-repo/mr-pipeline.git
cd mr-pipeline
docker build -t mr-pipeline .
```

### Local R Installation

Requires R 4.3+ and system dependencies:

```bash
# Ubuntu/Debian
sudo apt-get install -y \
  libcurl4-openssl-dev libssl-dev libxml2-dev \
  libfontconfig1-dev pandoc

# Install R packages
Rscript -e "install.packages('renv'); renv::restore()"
```

## Command-Line Interface

```
Usage: Rscript R/main.R [options]

Required Arguments:
  -e, --exposure         Path to exposure GWAS-VCF file
  -o, --outcome          Path to outcome GWAS-VCF file
  --exposure-trait       Exposure trait name
  --outcome-trait        Outcome trait name
  --output               Output directory

Optional Arguments:
  -c, --config           Configuration YAML file
  --pval                 P-value threshold [default: 5e-8]
  --clump-r2             LD clumping r² [default: 0.001]
  --clump-kb             LD clumping window in kb [default: 10000]
  --pop                  Population: EUR, EAS, AFR, AMR, SAS [default: EUR]
  --local-ld             Path to local LD reference (plink files)
  --verbose              Enable debug logging
  --help                 Show this help message
  --version              Print version
```

## Input Requirements

### GWAS-VCF Format

Input files must be in [GWAS-VCF format](https://github.com/MRCIEU/gwas-vcf-specification) with:

**Required fields:**
- `ES` or `BETA`: Effect size
- `SE`: Standard error
- `LP` or `P`: P-value (-log10 or raw)

**Recommended fields:**
- `AF` or `EAF`: Allele frequency (for harmonisation)
- `SS` or `N`: Sample size (for Steiger test)

Files must be bgzip compressed with tabix index (`.vcf.gz` + `.vcf.gz.tbi`).

### Creating tabix index

```bash
bgzip exposure.vcf
tabix -p vcf exposure.vcf.gz
```

## Output Files

```
output/
├── results.json           # Complete results in JSON
├── results_summary.tsv    # Summary statistics table
├── harmonised_data.tsv    # Full harmonized dataset
├── report.html            # Interactive HTML report
└── plots/
    ├── scatter.pdf        # SNP effects scatter plot
    ├── forest.pdf         # Method comparison forest plot
    ├── funnel.pdf         # Pleiotropy funnel plot
    └── loo.pdf            # Leave-one-out plot
```

## Configuration

Create a YAML configuration file to customize analysis parameters:

```yaml
instruments:
  pval_threshold: 5e-8
  clump_r2: 0.001
  clump_kb: 10000
  min_f_statistic: 10

ld_reference:
  population: "EUR"
  source: "opengwas"  # or "local"

harmonisation:
  action: 2  # 1=forward, 2=infer, 3=drop palindromes

analysis:
  primary_method: "mr_ivw"
  sensitivity_methods:
    - "mr_egger_regression"
    - "mr_weighted_median"
    - "mr_simple_median"
    - "mr_weighted_mode"
  run_mr_presso: true

output:
  format: ["json", "tsv", "html"]
  plots:
    generate: true
    format: "pdf"
```

See `config/default_config.yaml` for all options.

## MR Methods

### Primary Method

- **Inverse Variance Weighted (IVW)**: Assumes all instruments are valid; most powerful when assumptions hold

### Sensitivity Methods

| Method | Assumption | Use Case |
|--------|------------|----------|
| MR-Egger | Allows directional pleiotropy | Tests for pleiotropy via intercept |
| Weighted Median | Up to 50% invalid instruments | Robust to outliers |
| Simple Median | Majority of instruments valid | Simple robust estimator |
| Weighted Mode | Largest cluster of instruments valid | Robust to outliers |

### Quality Control

- **Cochran's Q / I²**: Heterogeneity across instruments
- **MR-Egger intercept**: Directional pleiotropy test
- **Steiger test**: Causal direction confirmation
- **MR-PRESSO**: Outlier detection and correction

## Examples

### LDL-C → CAD (Positive Control)

```bash
docker run -v $(pwd)/data:/data mr-pipeline \
  --exposure /data/ldl_gwas.vcf.gz \
  --outcome /data/cad_gwas.vcf.gz \
  --exposure-trait "LDL-C" \
  --outcome-trait "CAD" \
  --output /data/results/ldl_cad/
```

Expected: Positive effect (β ≈ 0.5-0.7, p << 0.001)

See `examples/` for more detailed workflows.

## Testing

Run unit tests:

```bash
Rscript -e "testthat::test_dir('tests/testthat')"
```

## Project Structure

```
mr-pipeline/
├── R/
│   ├── main.R                 # CLI entry point
│   ├── config.R               # Configuration handling
│   ├── io/                    # Input/output modules
│   ├── analysis/              # MR analysis modules
│   ├── visualization/         # Plotting functions
│   ├── reporting/             # HTML report generation
│   └── utils/                 # Helper utilities
├── config/
│   └── default_config.yaml    # Default parameters
├── tests/                     # Unit tests
├── examples/                  # Example workflows
├── Dockerfile                 # Container definition
└── renv.lock                  # R package versions
```

## Dependencies

### Key R Packages

- **TwoSampleMR**: Core MR methods (MRCIEU)
- **gwasvcf**: GWAS-VCF I/O (MRCIEU)
- **ieugwasr**: LD clumping via OpenGWAS API
- **MRPRESSO**: Outlier detection
- **data.table**: Efficient data handling
- **ggplot2**: Visualization
- **rmarkdown**: HTML reports

## References

### Methods

- Burgess S, et al. (2023). Guidelines for performing Mendelian randomization investigations. *Wellcome Open Research*.
- Hemani G, et al. (2018). The MR-Base platform supports systematic causal inference across the human phenome. *eLife*.
- Verbanck M, et al. (2018). Detection of widespread horizontal pleiotropy in causal relationships inferred from Mendelian randomization. *Nature Genetics*.

### Reporting Standards

- Skrivankova VW, et al. (2021). Strengthening the Reporting of Observational Studies in Epidemiology Using Mendelian Randomization: The STROBE-MR Statement. *JAMA*.

### Data Standards

- Lyon MS, et al. (2021). The variant call format provides efficient and robust storage of GWAS summary statistics. *Genome Biology*.

## License

MIT License

## Contact

For issues and feature requests, please open a GitHub issue.

## Acknowledgments

- MRCIEU for TwoSampleMR and gwasvcf packages
- Natarajan Lab at MGH/Broad Institute for methods guidance

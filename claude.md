# Mendelian Randomization Docker Pipeline

## Project Overview

This is an R-based Mendelian randomization (MR) pipeline designed as a Docker container for reproducible causal inference analyses using GWAS summary statistics. The pipeline follows best practices from Pradeep Natarajan's lab at MGH/Broad Institute and adheres to STROBE-MR reporting standards.

## Core Requirements

### Technology Stack
- **Primary Language**: R (no Python)
- **MR Package**: TwoSampleMR (MRCIEU standard, used by Natarajan Lab)
- **Input Format**: GWAS-VCF files (with .tbi index)
- **Output Formats**: JSON, TSV, HTML report
- **Environment**: Docker container with renv for package management
- **R Version**: 4.3+ recommended

### Key Dependencies
- TwoSampleMR (primary MR methods)
- gwasvcf / gwasglue (GWAS-VCF I/O)
- MRPRESSO (outlier detection)
- data.table (efficient data handling)
- yaml (configuration)
- optparse (CLI)
- logger (structured logging)
- rmarkdown / knitr (reporting)
- ggplot2 (visualization)

## Project Architecture

```
mr-pipeline/
├── Dockerfile
├── .dockerignore
├── renv.lock                     # Reproducible R environment
├── config/
│   ├── default_config.yaml       # Default parameters
│   └── schema.yaml               # Config validation schema
├── R/
│   ├── main.R                    # Entry point / CLI
│   ├── config.R                  # Configuration handling
│   ├── io/
│   │   ├── read_gwas_vcf.R       # GWAS-VCF parsing via gwasvcf
│   │   ├── validate_input.R      # Input validation
│   │   └── write_outputs.R       # JSON/TSV/plot output
│   ├── analysis/
│   │   ├── extract_instruments.R # Instrument selection + clumping
│   │   ├── harmonise.R           # Allele harmonization
│   │   ├── mr_analysis.R         # Core MR methods
│   │   ├── sensitivity.R         # MR-PRESSO, heterogeneity, Steiger
│   │   └── leave_one_out.R       # LOO analysis
│   ├── visualization/
│   │   ├── scatter_plot.R        # Effect estimate scatter
│   │   ├── forest_plot.R         # Method comparison
│   │   ├── funnel_plot.R         # Pleiotropy assessment
│   │   └── loo_plot.R            # Leave-one-out influence
│   ├── reporting/
│   │   └── generate_report.Rmd   # R Markdown template
│   └── utils/
│       ├── logging.R             # Structured logging
│       └── helpers.R             # Utility functions
├── tests/
│   ├── testthat/
│   │   ├── test-read_gwas_vcf.R
│   │   ├── test-harmonise.R
│   │   └── test-mr_analysis.R
│   └── testdata/
│       ├── exposure.vcf.gz
│       ├── exposure.vcf.gz.tbi
│       ├── outcome.vcf.gz
│       └── outcome.vcf.gz.tbi
├── examples/
│   ├── ldl_cad/
│   │   ├── config.yaml
│   │   └── README.md
│   └── bmi_t2d/
├── data/
│   └── ld_reference/             # Optional bundled 1000G EUR
└── README.md
```

## Functional Requirements

### 1. Input Handling
- **Primary Input**: GWAS-VCF files for exposure and outcome
- **Required Fields in VCF**: 
  - CHROM, POS, ID (rsID), REF, ALT
  - ES (effect size / beta)
  - SE (standard error)
  - LP (log10 p-value) or P (p-value)
  - AF (allele frequency)
  - SS (sample size)
- **Validation**: Check for required INFO fields, proper indexing (.tbi), chromosome format
- **Configuration**: YAML file for analysis parameters (overridable via CLI)

### 2. Analysis Workflow

#### Phase 1: Instrument Selection
- Extract genome-wide significant variants (p < 5e-8, configurable)
- LD clumping using 1000 Genomes reference (default: EUR, r² < 0.001, 10,000 kb window)
- Calculate F-statistics (minimum F > 10)
- Support for OpenGWAS API or local LD reference

#### Phase 2: Data Harmonization
- Align exposure and outcome alleles
- Resolve strand ambiguity (palindromic SNPs)
- Flip effect directions as needed
- Remove ambiguous variants (configurable action levels)

#### Phase 3: MR Analysis
**Primary Method**:
- Inverse-variance weighted (IVW)

**Sensitivity Methods**:
- MR-Egger regression (pleiotropy test)
- Weighted median
- Simple median
- Weighted mode
- MR-PRESSO (outlier detection, configurable 1000 simulations)

#### Phase 4: Quality Control
- Cochran's Q test for heterogeneity
- I² statistic
- MR-Egger intercept test
- Steiger filtering (directionality test)
- Leave-one-out analysis

### 3. Output Specifications

#### JSON Output (results.json)
```json
{
  "metadata": {
    "timestamp": "ISO-8601",
    "exposure_trait": "string",
    "outcome_trait": "string",
    "n_instruments": "integer"
  },
  "mr_results": [
    {
      "method": "string",
      "nsnp": "integer",
      "beta": "numeric",
      "se": "numeric",
      "pval": "numeric",
      "ci_lower": "numeric",
      "ci_upper": "numeric"
    }
  ],
  "heterogeneity": {},
  "pleiotropy": {},
  "steiger": {},
  "mr_presso": {}
}
```

#### TSV Output (results_summary.tsv)
Tab-delimited file with:
- method, nsnp, b, se, pval, ci_lower, ci_upper

#### HTML Report
- Executive summary
- Methods description
- Forest plot (method comparison)
- Scatter plot (exposure vs outcome effects)
- Funnel plot (asymmetry detection)
- Leave-one-out plot
- Data table with all results
- QC metrics and warnings

#### Additional Files
- harmonised_data.tsv (full harmonized dataset)
- plots/*.pdf (individual plots)

### 4. Command-Line Interface

```bash
Rscript R/main.R \
  --exposure <path/to/exposure.vcf.gz> \
  --outcome <path/to/outcome.vcf.gz> \
  --exposure-trait <string> \
  --outcome-trait <string> \
  --output <output_directory> \
  [--config <config.yaml>] \
  [--pval <numeric>] \
  [--clump-r2 <numeric>] \
  [--clump-kb <integer>] \
  [--pop <EUR|EAS|AFR|AMR|SAS>] \
  [--local-ld <path/to/plink_files>]
```

### 5. Configuration Schema (default_config.yaml)

```yaml
# Instrument selection
instruments:
  pval_threshold: 5e-8
  clump_r2: 0.001
  clump_kb: 10000
  min_f_statistic: 10

# LD reference
ld_reference:
  population: "EUR"
  source: "1000genomes"  # or "local"
  local_path: null       # Path to local plink files if source=local

# Harmonization
harmonisation:
  action: 2  # 1=assume forward strand, 2=infer strand, 3=drop palindromes

# MR methods
analysis:
  primary_method: "mr_ivw"
  sensitivity_methods:
    - "mr_egger_regression"
    - "mr_weighted_median"
    - "mr_simple_median"
    - "mr_weighted_mode"
  run_mr_presso: true
  mr_presso_simulations: 1000

# Reporting
output:
  format: ["json", "tsv", "html"]
  plots:
    format: "pdf"
    dpi: 300
    width: 8
    height: 6
```

## Docker Requirements

### Dockerfile Structure
```dockerfile
FROM rocker/r-ver:4.3

# System dependencies for R packages
RUN apt-get update && apt-get install -y \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    pandoc \
    && rm -rf /var/lib/apt/lists/*

# Install renv
RUN R -e "install.packages('renv')"

# Copy project files
WORKDIR /mr-pipeline
COPY . .

# Restore R environment
RUN R -e "renv::restore()"

# Set entry point
ENTRYPOINT ["Rscript", "R/main.R"]
```

### Docker Usage
```bash
# Build
docker build -t mr-pipeline .

# Run
docker run -v /path/to/data:/data mr-pipeline \
  --exposure /data/exposure.vcf.gz \
  --outcome /data/outcome.vcf.gz \
  --exposure-trait "LDL-C" \
  --outcome-trait "CAD" \
  --output /data/results/
```

## Implementation Guidelines

### Code Style
- Use tidyverse conventions where applicable
- data.table for large dataset operations
- Roxygen2 documentation for all functions
- Consistent error handling with informative messages
- Structured logging at INFO, DEBUG, WARN, ERROR levels

### Error Handling
- Validate inputs early and fail fast
- Provide clear error messages with suggested fixes
- Log errors with context (file paths, parameter values)
- Graceful degradation where possible (e.g., skip PRESSO if fails)

### Testing
- Unit tests for all core functions using testthat
- Integration tests with example GWAS data
- Test edge cases: no significant variants, palindromic SNPs, missing data
- Validate output formats and content

### Performance Considerations
- Use data.table for large harmonization operations
- Vectorize operations where possible
- Cache LD clumping results if repeated
- Progress bars for long-running operations

## Quality Assurance Checklist

- [ ] All inputs validated before analysis
- [ ] Proper handling of missing data
- [ ] Allele harmonization produces expected flips
- [ ] F-statistics correctly calculated
- [ ] All MR methods return consistent data structures
- [ ] Plots generated successfully with proper labels
- [ ] HTML report renders correctly
- [ ] Docker container builds without errors
- [ ] Example datasets run end-to-end
- [ ] Documentation complete and accurate

## Scientific Validation

### Expected Outputs for Known Associations
Test with established causal relationships:
1. **LDL-C → CAD**: Positive causal effect (β ≈ 0.5-0.7 per SD)
2. **BMI → T2D**: Positive causal effect
3. **Smoking → Lung Cancer**: Strong positive effect
4. **Negative control**: Random metabolite → unrelated outcome (β ≈ 0, p > 0.05)

### Quality Metrics
- Heterogeneity: Cochran's Q p-value, I² statistic
- Pleiotropy: MR-Egger intercept p-value > 0.05 (no directional pleiotropy)
- Weak instrument: F-statistic > 10
- Directionality: Steiger test confirms exposure → outcome direction

## References and Standards

### Key Publications
- Burgess et al. (2023) - Guidelines for performing Mendelian randomization
- STROBE-MR statement - Reporting standards
- Natarajan Lab publications - Methods reference

### Data Standards
- GWAS-VCF specification (MRCIEU)
- GWAS Catalog harmonization practices
- 1000 Genomes LD reference panels

## Development Phases

### Phase 1: Core Infrastructure (Week 1)
- Dockerfile and renv setup
- GWAS-VCF reading functions
- Configuration system
- Logging infrastructure

### Phase 2: Analysis Pipeline (Week 2)
- Instrument extraction and LD clumping
- Harmonization module
- Core MR analysis functions
- Sensitivity analyses

### Phase 3: Outputs & Visualization (Week 3)
- JSON/TSV writers
- Plotting functions
- HTML report generation
- CLI integration

### Phase 4: Testing & Documentation (Week 4)
- Unit tests
- Integration tests with example data
- README and usage documentation
- Example workflows

## Deliverables

1. **Docker Image**: `mr-pipeline:latest`
2. **Documentation**: Complete README with usage examples
3. **Example Data**: 2-3 validated example analyses
4. **Test Suite**: Comprehensive tests with >80% coverage
5. **Config Templates**: Default and example configurations

## Success Criteria

- Pipeline successfully analyzes LDL-C → CAD with expected results
- All MR methods complete without errors
- Outputs validate against known MR results
- Docker container runs on clean system without issues
- Documentation enables users to run analyses independently
- Code passes R CMD check without warnings

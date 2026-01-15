#!/usr/bin/env Rscript

#' Mendelian Randomization Pipeline - Main Entry Point
#'
#' Command-line interface for running MR analyses on GWAS-VCF files.
#'
#' Usage:
#'   Rscript R/main.R --exposure <file> --outcome <file> --exposure-trait <name>
#'                    --outcome-trait <name> --output <dir> [options]

# Suppress startup messages
suppressPackageStartupMessages({
  library(optparse)
})

# Get script directory for sourcing modules
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("--file=", args, value = TRUE)

  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("--file=", "", file_arg))))
  }

  # Fallback for RStudio or interactive use
  if (exists("ofile", envir = .GlobalEnv)) {
    return(dirname(.GlobalEnv$ofile))
  }

  "."
}

SCRIPT_DIR <- get_script_dir()

# Source all modules
source_modules <- function(script_dir) {
  modules <- c(
    "utils/logging.R",
    "utils/helpers.R",
    "config.R",
    "io/read_gwas_vcf.R",
    "io/validate_input.R",
    "io/write_outputs.R",
    "analysis/extract_instruments.R",
    "analysis/harmonise.R",
    "analysis/mr_analysis.R",
    "analysis/sensitivity.R",
    "analysis/leave_one_out.R",
    "visualization/scatter_plot.R",
    "visualization/forest_plot.R",
    "visualization/funnel_plot.R",
    "visualization/loo_plot.R"
  )

  for (module in modules) {
    module_path <- file.path(script_dir, module)
    if (file.exists(module_path)) {
      source(module_path)
    } else {
      warning("Module not found: ", module_path)
    }
  }
}

# Define CLI options
define_options <- function() {
  list(
    make_option(
      c("-e", "--exposure"),
      type = "character",
      help = "Path to exposure GWAS-VCF file [required]"
    ),
    make_option(
      c("-o", "--outcome"),
      type = "character",
      help = "Path to outcome GWAS-VCF file [required]"
    ),
    make_option(
      c("--exposure-trait"),
      type = "character",
      help = "Exposure trait name [required]"
    ),
    make_option(
      c("--outcome-trait"),
      type = "character",
      help = "Outcome trait name [required]"
    ),
    make_option(
      c("--output"),
      type = "character",
      help = "Output directory [required]"
    ),
    make_option(
      c("-c", "--config"),
      type = "character",
      default = NULL,
      help = "Path to configuration YAML file [optional]"
    ),
    make_option(
      c("--pval"),
      type = "double",
      default = NULL,
      help = "P-value threshold for instruments [default: 5e-8]"
    ),
    make_option(
      c("--clump-r2"),
      type = "double",
      default = NULL,
      help = "LD clumping r² threshold [default: 0.001]"
    ),
    make_option(
      c("--clump-kb"),
      type = "integer",
      default = NULL,
      help = "LD clumping window in kb [default: 10000]"
    ),
    make_option(
      c("--pop"),
      type = "character",
      default = NULL,
      help = "Population for LD reference: EUR, EAS, AFR, AMR, SAS [default: EUR]"
    ),
    make_option(
      c("--local-ld"),
      type = "character",
      default = NULL,
      help = "Path to local LD reference plink files (without extension)"
    ),
    make_option(
      c("--verbose"),
      action = "store_true",
      default = FALSE,
      help = "Enable verbose (DEBUG) logging"
    ),
    make_option(
      c("--version"),
      action = "store_true",
      default = FALSE,
      help = "Print version and exit"
    )
  )
}

# Validate required arguments
validate_args <- function(opt) {
  errors <- character()

  if (is.null(opt$exposure)) {
    errors <- c(errors, "--exposure is required")
  } else if (!file.exists(opt$exposure)) {
    errors <- c(errors, paste("Exposure file not found:", opt$exposure))
  }

  if (is.null(opt$outcome)) {
    errors <- c(errors, "--outcome is required")
  } else if (!file.exists(opt$outcome)) {
    errors <- c(errors, paste("Outcome file not found:", opt$outcome))
  }

  if (is.null(opt$`exposure-trait`)) {
    errors <- c(errors, "--exposure-trait is required")
  }

  if (is.null(opt$`outcome-trait`)) {
    errors <- c(errors, "--outcome-trait is required")
  }

  if (is.null(opt$output)) {
    errors <- c(errors, "--output is required")
  }

  if (length(errors) > 0) {
    stop("\nMissing required arguments:\n  - ",
         paste(errors, collapse = "\n  - "),
         "\n\nUse --help for usage information.")
  }
}

# Main pipeline function
run_pipeline <- function(opt, config) {

  # Initialize results container
  results <- list(
    exposure_trait = opt$`exposure-trait`,
    outcome_trait = opt$`outcome-trait`,
    config = config,
    timestamp = get_timestamp()
  )

  # Create output directory
  ensure_dir(opt$output)

  # Step 1: Validate input files
  log_step_start("Input Validation")

  exp_validation <- validate_gwas_vcf(opt$exposure)
  if (!exp_validation$valid) {
    stop("Exposure VCF validation failed: ",
         paste(exp_validation$errors, collapse = "; "))
  }

  out_validation <- validate_gwas_vcf(opt$outcome)
  if (!out_validation$valid) {
    stop("Outcome VCF validation failed: ",
         paste(out_validation$errors, collapse = "; "))
  }

  log_step_end("Input Validation")

  # Step 2: Read exposure data
  log_step_start("Reading Exposure Data")

  exposure_data <- read_gwas_vcf(
    opt$exposure,
    trait_name = opt$`exposure-trait`,
    type = "exposure"
  )
  log_data_summary(exposure_data, "Exposure data")
  log_step_end("Reading Exposure Data")

  # Step 3: Extract instruments
  log_step_start("Extracting Instruments")

  instruments <- extract_instruments(
    exposure_data,
    pval_threshold = config$instruments$pval_threshold,
    clump_r2 = config$instruments$clump_r2,
    clump_kb = config$instruments$clump_kb,
    pop = config$ld_reference$population,
    local_ld = config$ld_reference$local_path,
    min_f_stat = config$instruments$min_f_statistic
  )

  if (nrow(instruments) == 0) {
    stop("No valid instruments found. Check p-value threshold or data.")
  }

  results$instruments <- instruments
  results$n_instruments <- nrow(instruments)

  log_step_end("Extracting Instruments")

  # Step 4: Read outcome data for instruments
  log_step_start("Reading Outcome Data")

  outcome_data <- read_gwas_vcf(
    opt$outcome,
    trait_name = opt$`outcome-trait`,
    type = "outcome"
  )

  # Extract outcome data for instrument SNPs
  outcome_subset <- extract_outcome_data(outcome_data, instruments)

  if (nrow(outcome_subset) == 0) {
    stop("No instrument SNPs found in outcome data")
  }

  log_step_end("Reading Outcome Data")

  # Step 5: Harmonize data
  log_step_start("Harmonizing Data")

  harmonised_data <- harmonise_data(
    exposure_data = as.data.frame(instruments),
    outcome_data = outcome_subset,
    action = config$harmonisation$action
  )

  if (nrow(harmonised_data) == 0) {
    stop("No SNPs remaining after harmonisation")
  }

  results$harmonised_data <- harmonised_data

  # Validate harmonised data
  harm_validation <- validate_harmonised_data(harmonised_data)
  if (!harm_validation$valid) {
    stop("Harmonised data validation failed: ",
         paste(harm_validation$errors, collapse = "; "))
  }

  log_step_end("Harmonizing Data")

  # Step 6: Run MR analysis
  log_step_start("Running MR Analysis")

  mr_results <- run_mr_with_config(harmonised_data, config)
  results$mr <- mr_results

  log_step_end("Running MR Analysis")

  # Step 7: Run sensitivity analyses
  log_step_start("Running Sensitivity Analyses")

  sensitivity_results <- run_sensitivity_analyses(harmonised_data, mr_results, config)
  results$heterogeneity <- sensitivity_results$heterogeneity
  results$pleiotropy <- sensitivity_results$pleiotropy
  results$steiger <- sensitivity_results$steiger
  results$mr_presso <- sensitivity_results$mr_presso

  log_step_end("Running Sensitivity Analyses")

  # Step 8: Leave-one-out analysis
  if (isTRUE(config$qc$leave_one_out) && results$n_instruments >= 3) {
    log_step_start("Leave-One-Out Analysis")

    loo_results <- run_leave_one_out(harmonised_data)
    results$loo <- loo_results

    log_step_end("Leave-One-Out Analysis")
  }

  # Step 9: Generate plots
  if (isTRUE(config$output$plots$generate)) {
    log_step_start("Generating Plots")

    results$plots <- list()

    # Scatter plot
    results$plots$scatter <- tryCatch(
      create_scatter_plot(harmonised_data, mr_results,
                          opt$`exposure-trait`, opt$`outcome-trait`),
      error = function(e) {
        log_warn("Failed to create scatter plot: {conditionMessage(e)}")
        NULL
      }
    )

    # Forest plot (need single SNP results)
    single_snp <- tryCatch(
      run_single_snp_mr(harmonised_data),
      error = function(e) NULL
    )

    results$plots$forest <- tryCatch(
      create_forest_plot(mr_results, single_snp,
                         opt$`exposure-trait`, opt$`outcome-trait`),
      error = function(e) {
        log_warn("Failed to create forest plot: {conditionMessage(e)}")
        NULL
      }
    )

    # Funnel plot
    if (!is.null(single_snp)) {
      results$plots$funnel <- tryCatch(
        create_funnel_plot(single_snp, mr_results,
                           opt$`exposure-trait`, opt$`outcome-trait`),
        error = function(e) {
          log_warn("Failed to create funnel plot: {conditionMessage(e)}")
          NULL
        }
      )
    }

    # LOO plot
    if (!is.null(results$loo)) {
      results$plots$loo <- tryCatch(
        create_loo_plot(results$loo, opt$`exposure-trait`, opt$`outcome-trait`),
        error = function(e) {
          log_warn("Failed to create LOO plot: {conditionMessage(e)}")
          NULL
        }
      )
    }

    log_step_end("Generating Plots")
  }

  # Step 10: Write outputs
  log_step_start("Writing Outputs")

  write_all_outputs(results, opt$output, config)

  log_step_end("Writing Outputs")

  # Step 11: Generate HTML report
  if ("html" %in% config$output$format) {
    log_step_start("Generating HTML Report")

    report_path <- file.path(opt$output, "report.html")
    rmd_path <- file.path(SCRIPT_DIR, "reporting", "generate_report.Rmd")

    if (file.exists(rmd_path)) {
      tryCatch({
        rmarkdown::render(
          input = rmd_path,
          output_file = report_path,
          params = list(
            exposure_trait = opt$`exposure-trait`,
            outcome_trait = opt$`outcome-trait`,
            mr_results = results$mr,
            heterogeneity = results$heterogeneity,
            pleiotropy = results$pleiotropy,
            steiger = results$steiger,
            mr_presso = results$mr_presso,
            harmonised_data = results$harmonised_data,
            loo_results = results$loo,
            plots = results$plots,
            config = config,
            n_instruments = results$n_instruments
          ),
          quiet = TRUE
        )
        log_info("HTML report generated: {report_path}")
      }, error = function(e) {
        log_warn("Failed to generate HTML report: {conditionMessage(e)}")
      })
    } else {
      log_warn("Report template not found: {rmd_path}")
    }

    log_step_end("Generating HTML Report")
  }

  # Final summary
  log_info("\n=== Analysis Complete ===")
  log_info("Exposure: {opt$`exposure-trait`}")
  log_info("Outcome: {opt$`outcome-trait`}")
  log_info("Instruments: {results$n_instruments}")
  log_info("Output directory: {opt$output}")

  invisible(results)
}

# Main execution
main <- function() {

  # Parse options
  parser <- OptionParser(
    usage = "usage: %prog [options]",
    option_list = define_options(),
    description = "Mendelian Randomization Pipeline v1.0\nAnalyze causal effects using GWAS summary statistics."
  )

  opt <- parse_args(parser)

  # Handle version flag
  if (isTRUE(opt$version)) {
    cat("MR Pipeline version 1.0.0\n")
    quit(status = 0)
  }

  # Source modules
  source_modules(SCRIPT_DIR)

  # Validate required arguments
  validate_args(opt)

  # Initialize logging
  log_level <- if (isTRUE(opt$verbose)) "DEBUG" else "INFO"
  init_logging(level = log_level)

  # Log startup
  log_info("MR Pipeline v1.0.0")
  log_pipeline_info(opt$`exposure-trait`, opt$`outcome-trait`)

  # Load configuration
  config <- tryCatch({
    create_config(
      config_file = opt$config,
      cli_args = list(
        pval = opt$pval,
        clump_r2 = opt$`clump-r2`,
        clump_kb = opt$`clump-kb`,
        pop = opt$pop,
        local_ld = opt$`local-ld`
      )
    )
  }, error = function(e) {
    log_error("Configuration error: {conditionMessage(e)}")
    quit(status = 1)
  })

  # Run pipeline
  tryCatch({
    results <- run_pipeline(opt, config)
    log_success("Pipeline completed successfully!")
    quit(status = 0)
  }, error = function(e) {
    log_error("Pipeline failed: {conditionMessage(e)}")
    quit(status = 1)
  })
}

# Run if executed directly
if (!interactive()) {
  main()
}

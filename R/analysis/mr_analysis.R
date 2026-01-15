#' Core MR Analysis Module
#'
#' Functions for performing Mendelian randomization analysis
#' using TwoSampleMR methods.

suppressPackageStartupMessages({
  library(TwoSampleMR)
})

#' Run MR analysis on harmonised data
#'
#' Performs primary and sensitivity MR analyses.
#'
#' @param harmonised_data data.frame. Harmonised exposure-outcome data
#' @param methods Character vector. MR methods to run
#' @return data.frame with MR results for all methods
#' @export
run_mr <- function(harmonised_data, methods = NULL) {

  if (is.null(methods)) {
    methods <- c(
      "mr_ivw",
      "mr_egger_regression",
      "mr_weighted_median",
      "mr_simple_median",
      "mr_weighted_mode"
    )
  }

  # Filter to valid instruments
  if ("mr_keep" %in% names(harmonised_data)) {
    analysis_data <- harmonised_data[harmonised_data$mr_keep, ]
  } else {
    analysis_data <- harmonised_data
  }

  n_instruments <- nrow(analysis_data)
  message(sprintf("Running MR analysis with %d instruments", n_instruments))

  if (n_instruments < 2) {
    warning("Fewer than 2 instruments - only Wald ratio available")
    methods <- c("mr_wald_ratio")
  } else if (n_instruments < 3) {
    warning("Fewer than 3 instruments - MR-Egger not reliable")
    methods <- setdiff(methods, "mr_egger_regression")
  }

  # Run MR analysis
  mr_results <- tryCatch({
    TwoSampleMR::mr(
      dat = analysis_data,
      method_list = methods
    )
  }, error = function(e) {
    stop("MR analysis failed: ", conditionMessage(e))
  })

  if (is.null(mr_results) || nrow(mr_results) == 0) {
    warning("MR analysis returned no results")
    return(data.frame())
  }

  # Add confidence intervals
  mr_results <- add_confidence_intervals(mr_results)

  # Report results
  report_mr_results(mr_results)

  mr_results
}

#' Add 95% confidence intervals to MR results
#'
#' @param mr_results data.frame. MR results
#' @param level Numeric. Confidence level (default: 0.95)
#' @return data.frame with CI columns added
add_confidence_intervals <- function(mr_results, level = 0.95) {

  z <- qnorm((1 + level) / 2)
  mr_results$ci_lower <- mr_results$b - z * mr_results$se
  mr_results$ci_upper <- mr_results$b + z * mr_results$se

  mr_results
}

#' Report MR results to console
#'
#' @param mr_results data.frame. MR results
report_mr_results <- function(mr_results) {

  message("\nMR Results:")
  message(paste(rep("-", 60), collapse = ""))

  for (i in seq_len(nrow(mr_results))) {
    row <- mr_results[i, ]
    sig_marker <- if (row$pval < 0.05) "*" else ""

    message(sprintf("  %-25s: b=%.4f (95%% CI: %.4f, %.4f), p=%.2e %s",
                    row$method,
                    row$b,
                    row$ci_lower,
                    row$ci_upper,
                    row$pval,
                    sig_marker))
  }

  message(paste(rep("-", 60), collapse = ""))
}

#' Run single SNP MR analysis
#'
#' Performs MR for each instrument SNP individually.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @return data.frame with single SNP results
#' @export
run_single_snp_mr <- function(harmonised_data) {

  if ("mr_keep" %in% names(harmonised_data)) {
    analysis_data <- harmonised_data[harmonised_data$mr_keep, ]
  } else {
    analysis_data <- harmonised_data
  }

  message(sprintf("Running single SNP analysis for %d instruments",
                  nrow(analysis_data)))

  single_snp <- tryCatch({
    TwoSampleMR::mr_singlesnp(analysis_data)
  }, error = function(e) {
    warning("Single SNP analysis failed: ", conditionMessage(e))
    return(data.frame())
  })

  single_snp
}

#' Get available MR methods
#'
#' @return Character vector of method names
#' @export
get_mr_methods <- function() {
  c(
    "mr_wald_ratio",
    "mr_ivw",
    "mr_ivw_fe",
    "mr_ivw_mre",
    "mr_egger_regression",
    "mr_egger_regression_bootstrap",
    "mr_weighted_median",
    "mr_simple_median",
    "mr_penalised_weighted_median",
    "mr_weighted_mode",
    "mr_simple_mode"
  )
}

#' Get method descriptions
#'
#' @return Named list of method descriptions
#' @export
get_method_descriptions <- function() {
  list(
    mr_wald_ratio = "Wald ratio (single SNP)",
    mr_ivw = "Inverse variance weighted (random effects)",
    mr_ivw_fe = "Inverse variance weighted (fixed effects)",
    mr_ivw_mre = "Inverse variance weighted (multiplicative random effects)",
    mr_egger_regression = "MR-Egger regression",
    mr_egger_regression_bootstrap = "MR-Egger with bootstrap SE",
    mr_weighted_median = "Weighted median",
    mr_simple_median = "Simple median",
    mr_penalised_weighted_median = "Penalised weighted median",
    mr_weighted_mode = "Weighted mode",
    mr_simple_mode = "Simple mode"
  )
}

#' Run MR analysis with configuration
#'
#' @param harmonised_data data.frame. Harmonised data
#' @param config List. Configuration object
#' @return data.frame with MR results
#' @export
run_mr_with_config <- function(harmonised_data, config) {

  # Build methods list from config
  methods <- c(config$analysis$primary_method)

  if (!is.null(config$analysis$sensitivity_methods)) {
    methods <- c(methods, config$analysis$sensitivity_methods)
  }

  # Remove duplicates
  methods <- unique(methods)

  # Run MR
  run_mr(harmonised_data, methods)
}

#' Calculate statistical power for MR
#'
#' Estimates power based on sample sizes and instrument strength.
#'
#' @param n_outcome Integer. Outcome sample size
#' @param r2 Numeric. Variance explained by instruments
#' @param alpha Numeric. Significance level
#' @param effect_size Numeric. Expected effect size
#' @return Numeric. Estimated power
#' @export
calculate_mr_power <- function(n_outcome, r2, alpha = 0.05, effect_size = 0.1) {

  # Non-centrality parameter
  ncp <- effect_size^2 * r2 * n_outcome

  # Critical value
  crit <- qchisq(1 - alpha, df = 1)

  # Power
  1 - pchisq(crit, df = 1, ncp = ncp)
}

#' Interpret MR results
#'
#' Provides interpretation guidance for MR results.
#'
#' @param mr_results data.frame. MR results
#' @return Character. Interpretation text
#' @export
interpret_mr_results <- function(mr_results) {

  if (is.null(mr_results) || nrow(mr_results) == 0) {
    return("No MR results available for interpretation.")
  }

  # Get IVW result
  ivw_result <- mr_results[mr_results$method == "Inverse variance weighted", ]

  if (nrow(ivw_result) == 0) {
    ivw_result <- mr_results[1, ]  # Use first method
  }

  interpretation <- character()

  # Direction
  if (ivw_result$b > 0) {
    interpretation <- c(interpretation,
                        sprintf("The IVW estimate suggests a POSITIVE causal effect (b=%.3f).",
                                ivw_result$b))
  } else {
    interpretation <- c(interpretation,
                        sprintf("The IVW estimate suggests a NEGATIVE causal effect (b=%.3f).",
                                ivw_result$b))
  }

  # Significance
  if (ivw_result$pval < 0.05) {
    interpretation <- c(interpretation,
                        sprintf("This association is statistically significant (p=%.2e).",
                                ivw_result$pval))
  } else {
    interpretation <- c(interpretation,
                        sprintf("This association is NOT statistically significant (p=%.2e).",
                                ivw_result$pval))
  }

  # Check consistency across methods
  if (nrow(mr_results) > 1) {
    signs <- sign(mr_results$b)
    if (all(signs == signs[1])) {
      interpretation <- c(interpretation,
                          "Effect direction is consistent across all MR methods.")
    } else {
      interpretation <- c(interpretation,
                          "WARNING: Effect direction is inconsistent across methods.")
    }
  }

  paste(interpretation, collapse = " ")
}

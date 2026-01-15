#' Leave-One-Out Analysis Module
#'
#' Functions for performing leave-one-out MR analysis to identify
#' influential SNPs.

suppressPackageStartupMessages({
  library(TwoSampleMR)
})

#' Run leave-one-out analysis
#'
#' Performs IVW MR analysis leaving out each SNP in turn.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @param method Character. MR method to use (default: "mr_ivw")
#' @return data.frame with leave-one-out results
#' @export
run_leave_one_out <- function(harmonised_data, method = "mr_ivw") {

  # Filter to valid instruments
  if ("mr_keep" %in% names(harmonised_data)) {
    analysis_data <- harmonised_data[harmonised_data$mr_keep, ]
  } else {
    analysis_data <- harmonised_data
  }

  n_instruments <- nrow(analysis_data)
  message(sprintf("Running leave-one-out analysis with %d instruments", n_instruments))

  if (n_instruments < 3) {
    warning("Leave-one-out requires at least 3 instruments")
    return(NULL)
  }

  loo_results <- tryCatch({
    TwoSampleMR::mr_leaveoneout(analysis_data, method = get_mr_method_object(method))
  }, error = function(e) {
    warning("Leave-one-out analysis failed: ", conditionMessage(e))
    return(NULL)
  })

  if (!is.null(loo_results) && nrow(loo_results) > 0) {
    # Add confidence intervals
    loo_results$ci_lower <- loo_results$b - 1.96 * loo_results$se
    loo_results$ci_upper <- loo_results$b + 1.96 * loo_results$se

    # Identify influential SNPs
    loo_results <- identify_influential_snps(loo_results)

    # Report summary
    report_loo_results(loo_results)
  }

  loo_results
}

#' Get MR method function object
#'
#' @param method_name Character. Method name
#' @return Function. MR method function
get_mr_method_object <- function(method_name) {

  method_map <- list(
    mr_ivw = TwoSampleMR::mr_ivw,
    mr_egger_regression = TwoSampleMR::mr_egger_regression,
    mr_weighted_median = TwoSampleMR::mr_weighted_median,
    mr_simple_median = TwoSampleMR::mr_simple_median,
    mr_weighted_mode = TwoSampleMR::mr_weighted_mode
  )

  if (method_name %in% names(method_map)) {
    return(method_map[[method_name]])
  }

  TwoSampleMR::mr_ivw
}

#' Identify influential SNPs from LOO analysis
#'
#' Flags SNPs that substantially change the effect estimate when removed.
#'
#' @param loo_results data.frame. Leave-one-out results
#' @param threshold Numeric. Z-score threshold for influence (default: 2)
#' @return data.frame with influence flags added
identify_influential_snps <- function(loo_results, threshold = 2) {

  # Get the "All" result (all SNPs included)
  all_result <- loo_results[loo_results$SNP == "All", ]

  if (nrow(all_result) == 0) {
    loo_results$influential <- FALSE
    return(loo_results)
  }

  all_beta <- all_result$b[1]
  all_se <- all_result$se[1]

  # Calculate influence for each SNP
  loo_results$influential <- FALSE

  for (i in seq_len(nrow(loo_results))) {
    if (loo_results$SNP[i] != "All") {
      loo_beta <- loo_results$b[i]

      # Z-score for difference
      z_diff <- abs(loo_beta - all_beta) / sqrt(loo_results$se[i]^2 + all_se^2)

      if (z_diff > threshold) {
        loo_results$influential[i] <- TRUE
      }
    }
  }

  loo_results
}

#' Report leave-one-out results
#'
#' @param loo_results data.frame. Leave-one-out results
report_loo_results <- function(loo_results) {

  # Find influential SNPs
  influential <- loo_results[loo_results$influential, ]
  n_influential <- nrow(influential)

  if (n_influential > 0) {
    message(sprintf("  %d influential SNP(s) identified:", n_influential))
    for (i in seq_len(nrow(influential))) {
      message(sprintf("    - %s: b=%.4f when removed",
                      influential$SNP[i], influential$b[i]))
    }
  } else {
    message("  No influential SNPs identified")
  }

  # Report range of estimates
  snp_results <- loo_results[loo_results$SNP != "All", ]
  if (nrow(snp_results) > 0) {
    message(sprintf("  Effect range: %.4f to %.4f",
                    min(snp_results$b), max(snp_results$b)))
  }
}

#' Calculate Cook's distance equivalent for MR
#'
#' Measures influence of each SNP on the MR estimate.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @return data.frame with influence measures
#' @export
calculate_snp_influence <- function(harmonised_data) {

  if ("mr_keep" %in% names(harmonised_data)) {
    analysis_data <- harmonised_data[harmonised_data$mr_keep, ]
  } else {
    analysis_data <- harmonised_data
  }

  n <- nrow(analysis_data)

  if (n < 3) {
    warning("Need at least 3 SNPs for influence calculation")
    return(NULL)
  }

  # Calculate IVW weights
  weights <- 1 / analysis_data$se.outcome^2

  # Calculate residuals from IVW
  ivw_beta <- sum(weights * analysis_data$beta.outcome / analysis_data$beta.exposure) /
    sum(weights / analysis_data$beta.exposure^2)

  predicted <- ivw_beta * analysis_data$beta.exposure
  residuals <- analysis_data$beta.outcome - predicted
  standardized_residuals <- residuals * sqrt(weights)

  # Calculate leverage (hat values)
  W <- diag(weights)
  X <- analysis_data$beta.exposure
  hat_values <- diag(X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W)

  # Calculate Cook's D equivalent
  mse <- sum(weights * residuals^2) / (n - 1)
  cooks_d <- (standardized_residuals^2 * hat_values) / (1 * (1 - hat_values)^2)

  data.frame(
    SNP = analysis_data$SNP,
    residual = residuals,
    standardized_residual = standardized_residuals,
    leverage = hat_values,
    cooks_distance = cooks_d,
    influential = cooks_d > (4 / n)  # Common threshold
  )
}

#' Get leave-one-out summary statistics
#'
#' @param loo_results data.frame. Leave-one-out results
#' @return List with summary statistics
#' @export
summarize_loo <- function(loo_results) {

  if (is.null(loo_results) || nrow(loo_results) == 0) {
    return(list(
      n_snps = 0,
      n_influential = 0,
      effect_range = c(NA, NA),
      consistent_direction = NA
    ))
  }

  snp_results <- loo_results[loo_results$SNP != "All", ]
  all_result <- loo_results[loo_results$SNP == "All", ]

  list(
    n_snps = nrow(snp_results),
    n_influential = sum(snp_results$influential, na.rm = TRUE),
    effect_range = range(snp_results$b, na.rm = TRUE),
    effect_sd = sd(snp_results$b, na.rm = TRUE),
    all_estimate = if (nrow(all_result) > 0) all_result$b[1] else NA,
    consistent_direction = all(sign(snp_results$b) == sign(snp_results$b[1]))
  )
}

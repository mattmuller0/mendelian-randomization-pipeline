#' Sensitivity Analysis Module
#'
#' Functions for MR sensitivity analyses including heterogeneity tests,
#' pleiotropy assessment, Steiger filtering, and MR-PRESSO.

suppressPackageStartupMessages({
  library(TwoSampleMR)
})

#' Run all sensitivity analyses
#'
#' @param harmonised_data data.frame. Harmonised data
#' @param mr_results data.frame. MR results
#' @param config List. Configuration object
#' @return List with all sensitivity analysis results
#' @export
run_sensitivity_analyses <- function(harmonised_data, mr_results, config) {

  results <- list()

  # Filter to valid instruments
  if ("mr_keep" %in% names(harmonised_data)) {
    analysis_data <- harmonised_data[harmonised_data$mr_keep, ]
  } else {
    analysis_data <- harmonised_data
  }

  n_instruments <- nrow(analysis_data)

  # Heterogeneity test
  if (isTRUE(config$qc$heterogeneity_test) && n_instruments >= 2) {
    results$heterogeneity <- run_heterogeneity_test(analysis_data, mr_results)
  }

  # Pleiotropy test (MR-Egger intercept)
  if (isTRUE(config$qc$pleiotropy_test) && n_instruments >= 3) {
    results$pleiotropy <- run_pleiotropy_test(analysis_data)
  }

  # Steiger directionality test
  if (isTRUE(config$qc$steiger_test)) {
    results$steiger <- run_steiger_test(analysis_data)
  }

  # MR-PRESSO
  if (isTRUE(config$analysis$run_mr_presso) && n_instruments >= 4) {
    results$mr_presso <- run_mr_presso(
      analysis_data,
      n_sim = config$analysis$mr_presso_simulations
    )
  }

  results
}

#' Run heterogeneity test
#'
#' Performs Cochran's Q test and calculates I² statistic.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @param mr_results data.frame. MR results (optional)
#' @return data.frame with heterogeneity results
#' @export
run_heterogeneity_test <- function(harmonised_data, mr_results = NULL) {

  message("Running heterogeneity test...")

  het_results <- tryCatch({
    TwoSampleMR::mr_heterogeneity(harmonised_data)
  }, error = function(e) {
    warning("Heterogeneity test failed: ", conditionMessage(e))
    return(NULL)
  })

  if (!is.null(het_results) && nrow(het_results) > 0) {

    # Calculate I² statistic
    het_results$I2 <- calculate_i_squared(het_results$Q, het_results$Q_df)

    # Report results
    for (i in seq_len(nrow(het_results))) {
      row <- het_results[i, ]
      message(sprintf("  %s: Q=%.2f (df=%d), p=%.3f, I²=%.1f%%",
                      row$method, row$Q, row$Q_df, row$Q_pval, row$I2))
    }
  }

  het_results
}

#' Calculate I² statistic
#'
#' @param Q Numeric. Cochran's Q statistic
#' @param df Integer. Degrees of freedom
#' @return Numeric. I² statistic (percentage)
#' @export
calculate_i_squared <- function(Q, df) {
  I2 <- pmax(0, (Q - df) / Q * 100)
  I2
}

#' Run pleiotropy test
#'
#' Performs MR-Egger intercept test for directional pleiotropy.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @return data.frame with pleiotropy results
#' @export
run_pleiotropy_test <- function(harmonised_data) {

  message("Running MR-Egger intercept test...")

  pleio_results <- tryCatch({
    TwoSampleMR::mr_pleiotropy_test(harmonised_data)
  }, error = function(e) {
    warning("Pleiotropy test failed: ", conditionMessage(e))
    return(NULL)
  })

  if (!is.null(pleio_results) && nrow(pleio_results) > 0) {
    row <- pleio_results[1, ]
    sig_marker <- if (row$pval < 0.05) " (significant pleiotropy detected)" else ""
    message(sprintf("  MR-Egger intercept: %.4f (SE=%.4f), p=%.3f%s",
                    row$egger_intercept, row$se, row$pval, sig_marker))
  }

  pleio_results
}

#' Run Steiger directionality test
#'
#' Tests whether the causal direction is from exposure to outcome.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @return data.frame with Steiger results
#' @export
run_steiger_test <- function(harmonised_data) {

  message("Running Steiger directionality test...")

  # Check required columns
  required_cols <- c("samplesize.exposure", "samplesize.outcome")
  has_sample_sizes <- all(required_cols %in% names(harmonised_data)) &&
    !all(is.na(harmonised_data$samplesize.exposure)) &&
    !all(is.na(harmonised_data$samplesize.outcome))

  if (!has_sample_sizes) {
    warning("Steiger test requires sample sizes - skipping")
    return(NULL)
  }

  steiger_results <- tryCatch({
    TwoSampleMR::directionality_test(harmonised_data)
  }, error = function(e) {
    warning("Steiger test failed: ", conditionMessage(e))
    return(NULL)
  })

  if (!is.null(steiger_results) && nrow(steiger_results) > 0) {
    row <- steiger_results[1, ]
    direction <- if (isTRUE(row$correct_causal_direction)) {
      "CORRECT (exposure -> outcome)"
    } else {
      "INCORRECT (may be reverse causation)"
    }
    message(sprintf("  Causal direction: %s", direction))
    message(sprintf("  Steiger p-value: %.3f", row$steiger_pval))
  }

  steiger_results
}

#' Run MR-PRESSO analysis
#'
#' Performs MR-PRESSO for outlier detection and correction.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @param n_sim Integer. Number of simulations (default: 1000)
#' @param significance_threshold Numeric. P-value threshold (default: 0.05)
#' @return List with MR-PRESSO results
#' @export
run_mr_presso <- function(harmonised_data, n_sim = 1000,
                          significance_threshold = 0.05) {

  message(sprintf("Running MR-PRESSO with %d simulations...", n_sim))

  # Check if MRPRESSO is available
  if (!requireNamespace("MRPRESSO", quietly = TRUE)) {
    warning("MRPRESSO package not available - skipping outlier detection")
    return(NULL)
  }

  # Prepare data for MRPRESSO
  presso_data <- data.frame(
    beta.exposure = harmonised_data$beta.exposure,
    beta.outcome = harmonised_data$beta.outcome,
    se.exposure = harmonised_data$se.exposure,
    se.outcome = harmonised_data$se.outcome
  )

  # Remove rows with missing data
  presso_data <- presso_data[complete.cases(presso_data), ]

  if (nrow(presso_data) < 4) {
    warning("MR-PRESSO requires at least 4 instruments")
    return(NULL)
  }

  presso_results <- tryCatch({
    MRPRESSO::mr_presso(
      BetaOutcome = "beta.outcome",
      BetaExposure = "beta.exposure",
      SdOutcome = "se.outcome",
      SdExposure = "se.exposure",
      OUTLIERtest = TRUE,
      DISTORTIONtest = TRUE,
      data = presso_data,
      NbDistribution = n_sim,
      SignifThreshold = significance_threshold
    )
  }, error = function(e) {
    warning("MR-PRESSO failed: ", conditionMessage(e))
    return(NULL)
  })

  if (!is.null(presso_results)) {
    report_presso_results(presso_results)
  }

  presso_results
}

#' Report MR-PRESSO results
#'
#' @param presso_results List. MR-PRESSO output
report_presso_results <- function(presso_results) {

  if (!is.null(presso_results$`MR-PRESSO results`)) {

    main_results <- presso_results$`MR-PRESSO results`$`Global Test`

    if (!is.null(main_results)) {
      message(sprintf("  Global heterogeneity p-value: %.3f",
                      main_results$Pvalue))
    }

    # Check for outliers
    if (!is.null(presso_results$`MR-PRESSO results`$`Outlier Test`)) {
      outlier_test <- presso_results$`MR-PRESSO results`$`Outlier Test`
      n_outliers <- sum(outlier_test$Pvalue < 0.05, na.rm = TRUE)

      if (n_outliers > 0) {
        message(sprintf("  Outliers detected: %d SNP(s)", n_outliers))
      } else {
        message("  No outliers detected")
      }
    }

    # Report distortion test
    if (!is.null(presso_results$`MR-PRESSO results`$`Distortion Test`)) {
      distortion <- presso_results$`MR-PRESSO results`$`Distortion Test`
      message(sprintf("  Distortion coefficient: %.3f, p=%.3f",
                      distortion$`Outliers Coverage`,
                      distortion$Pvalue))
    }
  }
}

#' Summarize sensitivity analyses
#'
#' @param sensitivity_results List. Results from run_sensitivity_analyses
#' @return List with interpretation
#' @export
summarize_sensitivity <- function(sensitivity_results) {

  summary <- list()
  warnings <- character()

  # Heterogeneity
  if (!is.null(sensitivity_results$heterogeneity)) {
    het <- sensitivity_results$heterogeneity
    ivw_het <- het[grepl("IVW|Inverse variance", het$method), ]

    if (nrow(ivw_het) > 0 && ivw_het$Q_pval[1] < 0.05) {
      warnings <- c(warnings, "Significant heterogeneity detected (Cochran's Q)")
    }

    if (nrow(ivw_het) > 0) {
      summary$heterogeneity_p <- ivw_het$Q_pval[1]
      summary$i_squared <- ivw_het$I2[1]
    }
  }

  # Pleiotropy
  if (!is.null(sensitivity_results$pleiotropy)) {
    pleio <- sensitivity_results$pleiotropy

    if (nrow(pleio) > 0 && pleio$pval[1] < 0.05) {
      warnings <- c(warnings, "Significant directional pleiotropy detected (MR-Egger intercept)")
    }

    summary$pleiotropy_p <- pleio$pval[1]
    summary$egger_intercept <- pleio$egger_intercept[1]
  }

  # Steiger
  if (!is.null(sensitivity_results$steiger)) {
    steiger <- sensitivity_results$steiger

    if (nrow(steiger) > 0 && !isTRUE(steiger$correct_causal_direction[1])) {
      warnings <- c(warnings, "Steiger test suggests incorrect causal direction")
    }

    summary$correct_direction <- steiger$correct_causal_direction[1]
    summary$steiger_p <- steiger$steiger_pval[1]
  }

  # MR-PRESSO
  if (!is.null(sensitivity_results$mr_presso)) {
    presso <- sensitivity_results$mr_presso

    if (!is.null(presso$`MR-PRESSO results`$`Outlier Test`)) {
      n_outliers <- sum(presso$`MR-PRESSO results`$`Outlier Test`$Pvalue < 0.05,
                        na.rm = TRUE)
      summary$n_outliers <- n_outliers

      if (n_outliers > 0) {
        warnings <- c(warnings, sprintf("%d outlier SNP(s) detected by MR-PRESSO", n_outliers))
      }
    }
  }

  summary$warnings <- warnings
  summary$valid <- length(warnings) == 0

  summary
}

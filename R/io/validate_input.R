#' Input Validation Module
#'
#' Functions to validate GWAS input files and data quality.

suppressPackageStartupMessages({
  library(data.table)
})

#' Validate GWAS-VCF file
#'
#' Performs comprehensive validation of a GWAS-VCF file.
#'
#' @param vcf_path Character. Path to GWAS-VCF file
#' @param check_index Logical. Check for tabix index
#' @param min_variants Integer. Minimum number of variants expected
#' @return List with validation results and any warnings/errors
#' @export
validate_gwas_vcf <- function(vcf_path, check_index = TRUE, min_variants = 100) {

  result <- list(
    valid = TRUE,
    errors = character(),
    warnings = character(),
    info = list()
  )

  # Check file exists
  if (!file.exists(vcf_path)) {
    result$valid <- FALSE
    result$errors <- c(result$errors, paste("File not found:", vcf_path))
    return(result)
  }

  # Check file extension
  if (!grepl("\\.vcf\\.gz$", vcf_path)) {
    result$warnings <- c(result$warnings,
                         "File should have .vcf.gz extension for GWAS-VCF")
  }

  # Check for tabix index
  if (check_index) {
    tbi_path <- paste0(vcf_path, ".tbi")
    if (!file.exists(tbi_path)) {
      result$valid <- FALSE
      result$errors <- c(result$errors,
                         paste("Tabix index not found:", tbi_path))
    }
  }

  # Check file is readable and not empty
  file_info <- file.info(vcf_path)
  if (file_info$size == 0) {
    result$valid <- FALSE
    result$errors <- c(result$errors, "VCF file is empty")
    return(result)
  }

  result$info$file_size <- file_info$size

  # If we have gwasvcf available, do deeper validation
  if (requireNamespace("gwasvcf", quietly = TRUE)) {
    vcf_check <- tryCatch({
      # Check VCF header for required fields
      hdr <- VariantAnnotation::scanVcfHeader(vcf_path)
      info_fields <- rownames(VariantAnnotation::info(hdr))

      result$info$info_fields <- info_fields

      # Check for effect size
      has_effect <- any(c("ES", "BETA") %in% info_fields)
      if (!has_effect) {
        result$valid <- FALSE
        result$errors <- c(result$errors,
                           "Missing effect size field (ES or BETA)")
      }

      # Check for standard error
      if (!"SE" %in% info_fields) {
        result$valid <- FALSE
        result$errors <- c(result$errors, "Missing standard error field (SE)")
      }

      # Check for p-value
      has_pval <- any(c("LP", "P") %in% info_fields)
      if (!has_pval) {
        result$valid <- FALSE
        result$errors <- c(result$errors,
                           "Missing p-value field (LP or P)")
      }

      # Warn about optional but recommended fields
      if (!any(c("AF", "EAF", "MAF") %in% info_fields)) {
        result$warnings <- c(result$warnings,
                             "Missing allele frequency field (AF/EAF/MAF) - some analyses may be limited")
      }

      if (!any(c("SS", "N") %in% info_fields)) {
        result$warnings <- c(result$warnings,
                             "Missing sample size field (SS/N) - Steiger test may be unavailable")
      }

      TRUE
    }, error = function(e) {
      result$valid <- FALSE
      result$errors <- c(result$errors,
                         paste("Failed to parse VCF header:", conditionMessage(e)))
      FALSE
    })
  }

  result
}

#' Validate GWAS data frame
#'
#' Validates a GWAS data frame for required columns and data quality.
#'
#' @param gwas_data data.table. GWAS data
#' @param type Character. "exposure" or "outcome"
#' @param min_variants Integer. Minimum variants required
#' @return List with validation results
#' @export
validate_gwas_data <- function(gwas_data, type = "exposure", min_variants = 1) {

  result <- list(
    valid = TRUE,
    errors = character(),
    warnings = character(),
    stats = list()
  )

  if (!is.data.frame(gwas_data)) {
    result$valid <- FALSE
    result$errors <- c(result$errors, "Input must be a data frame")
    return(result)
  }

  n_variants <- nrow(gwas_data)
  result$stats$n_variants <- n_variants

  if (n_variants < min_variants) {
    result$valid <- FALSE
    result$errors <- c(result$errors,
                       sprintf("Insufficient variants: %d (minimum: %d)",
                               n_variants, min_variants))
    return(result)
  }

  # Check required columns based on type
  if (type == "exposure") {
    required_cols <- c("SNP", "beta.exposure", "se.exposure", "pval.exposure",
                       "effect_allele.exposure", "other_allele.exposure")
  } else {
    required_cols <- c("SNP", "beta.outcome", "se.outcome", "pval.outcome",
                       "effect_allele.outcome", "other_allele.outcome")
  }

  missing_cols <- setdiff(required_cols, names(gwas_data))
  if (length(missing_cols) > 0) {
    result$valid <- FALSE
    result$errors <- c(result$errors,
                       paste("Missing required columns:",
                             paste(missing_cols, collapse = ", ")))
  }

  # Data quality checks
  beta_col <- if (type == "exposure") "beta.exposure" else "beta.outcome"
  se_col <- if (type == "exposure") "se.exposure" else "se.outcome"
  pval_col <- if (type == "exposure") "pval.exposure" else "pval.outcome"

  if (beta_col %in% names(gwas_data)) {
    n_na_beta <- sum(is.na(gwas_data[[beta_col]]))
    if (n_na_beta > 0) {
      result$warnings <- c(result$warnings,
                           sprintf("%d variants have missing effect sizes", n_na_beta))
    }
    result$stats$n_na_beta <- n_na_beta
  }

  if (se_col %in% names(gwas_data)) {
    n_na_se <- sum(is.na(gwas_data[[se_col]]))
    n_zero_se <- sum(gwas_data[[se_col]] == 0, na.rm = TRUE)
    n_neg_se <- sum(gwas_data[[se_col]] < 0, na.rm = TRUE)

    if (n_na_se > 0) {
      result$warnings <- c(result$warnings,
                           sprintf("%d variants have missing standard errors", n_na_se))
    }
    if (n_zero_se > 0) {
      result$warnings <- c(result$warnings,
                           sprintf("%d variants have zero standard errors", n_zero_se))
    }
    if (n_neg_se > 0) {
      result$valid <- FALSE
      result$errors <- c(result$errors,
                         sprintf("%d variants have negative standard errors", n_neg_se))
    }

    result$stats$n_na_se <- n_na_se
    result$stats$n_zero_se <- n_zero_se
  }

  if (pval_col %in% names(gwas_data)) {
    pvals <- gwas_data[[pval_col]]
    n_invalid_pval <- sum(pvals < 0 | pvals > 1, na.rm = TRUE)
    n_na_pval <- sum(is.na(pvals))

    if (n_invalid_pval > 0) {
      result$valid <- FALSE
      result$errors <- c(result$errors,
                         sprintf("%d variants have p-values outside [0,1]", n_invalid_pval))
    }
    if (n_na_pval > 0) {
      result$warnings <- c(result$warnings,
                           sprintf("%d variants have missing p-values", n_na_pval))
    }

    result$stats$n_invalid_pval <- n_invalid_pval
    result$stats$min_pval <- min(pvals, na.rm = TRUE)
  }

  # Check for duplicate SNPs
  n_dup <- sum(duplicated(gwas_data$SNP))
  if (n_dup > 0) {
    result$warnings <- c(result$warnings,
                         sprintf("%d duplicate SNP IDs found", n_dup))
  }
  result$stats$n_duplicates <- n_dup

  result
}

#' Validate harmonized data for MR analysis
#'
#' @param harmonised_data data.table. Harmonized exposure-outcome data
#' @param min_instruments Integer. Minimum instruments required
#' @return List with validation results
#' @export
validate_harmonised_data <- function(harmonised_data, min_instruments = 3) {

  result <- list(
    valid = TRUE,
    errors = character(),
    warnings = character(),
    stats = list()
  )

  n_variants <- nrow(harmonised_data)
  result$stats$n_variants <- n_variants

  if (n_variants < min_instruments) {
    result$valid <- FALSE
    result$errors <- c(result$errors,
                       sprintf("Insufficient instruments: %d (minimum: %d)",
                               n_variants, min_instruments))
    return(result)
  }

  # Check required columns for MR
  required_cols <- c("SNP", "beta.exposure", "se.exposure",
                     "beta.outcome", "se.outcome",
                     "effect_allele.exposure", "other_allele.exposure",
                     "effect_allele.outcome", "other_allele.outcome")

  missing_cols <- setdiff(required_cols, names(harmonised_data))
  if (length(missing_cols) > 0) {
    result$valid <- FALSE
    result$errors <- c(result$errors,
                       paste("Missing required columns:",
                             paste(missing_cols, collapse = ", ")))
    return(result)
  }

  # Check mr_keep column if present
  if ("mr_keep" %in% names(harmonised_data)) {
    n_keep <- sum(harmonised_data$mr_keep, na.rm = TRUE)
    n_removed <- sum(!harmonised_data$mr_keep, na.rm = TRUE)

    result$stats$n_included <- n_keep
    result$stats$n_excluded <- n_removed

    if (n_keep < min_instruments) {
      result$valid <- FALSE
      result$errors <- c(result$errors,
                         sprintf("Only %d valid instruments after harmonisation (minimum: %d)",
                                 n_keep, min_instruments))
    }

    if (n_removed > 0) {
      result$warnings <- c(result$warnings,
                           sprintf("%d variants excluded during harmonisation", n_removed))
    }
  }

  # Check for ambiguous SNPs if palindromic column exists
  if ("palindromic" %in% names(harmonised_data)) {
    n_palindromic <- sum(harmonised_data$palindromic, na.rm = TRUE)
    if (n_palindromic > 0) {
      result$warnings <- c(result$warnings,
                           sprintf("%d palindromic SNPs present", n_palindromic))
    }
    result$stats$n_palindromic <- n_palindromic
  }

  result
}

#' Print validation summary
#'
#' @param validation List. Validation result from validate_* functions
#' @param label Character. Label for the validation
#' @export
print_validation <- function(validation, label = "Validation") {

  cat(sprintf("\n%s Results:\n", label))
  cat(paste(rep("-", 40), collapse = ""), "\n")

  if (validation$valid) {
    cat("Status: PASSED\n")
  } else {
    cat("Status: FAILED\n")
  }

  if (length(validation$errors) > 0) {
    cat("\nErrors:\n")
    for (err in validation$errors) {
      cat("  - ", err, "\n")
    }
  }

  if (length(validation$warnings) > 0) {
    cat("\nWarnings:\n")
    for (warn in validation$warnings) {
      cat("  - ", warn, "\n")
    }
  }

  if (length(validation$stats) > 0) {
    cat("\nStatistics:\n")
    for (name in names(validation$stats)) {
      cat(sprintf("  %s: %s\n", name, validation$stats[[name]]))
    }
  }

  cat(paste(rep("-", 40), collapse = ""), "\n")

  invisible(validation)
}

#' Instrument Extraction Module
#'
#' Functions for extracting genetic instruments from GWAS data,
#' including significance filtering, LD clumping, and F-statistic calculation.

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
})

#' Extract instruments from exposure GWAS data
#'
#' Selects genome-wide significant SNPs and performs LD clumping.
#'
#' @param exposure_data data.table. Exposure GWAS data
#' @param pval_threshold Numeric. P-value threshold (default: 5e-8)
#' @param clump_r2 Numeric. LD r² threshold for clumping (default: 0.001)
#' @param clump_kb Integer. Clumping window in kb (default: 10000)
#' @param pop Character. Population for LD reference (default: "EUR")
#' @param local_ld Character. Path to local LD reference (NULL for OpenGWAS API)
#' @param min_f_stat Numeric. Minimum F-statistic threshold (default: 10)
#' @return data.table with selected instruments
#' @export
extract_instruments <- function(exposure_data,
                                pval_threshold = 5e-8,
                                clump_r2 = 0.001,
                                clump_kb = 10000,
                                pop = "EUR",
                                local_ld = NULL,
                                min_f_stat = 10) {

  # Filter by p-value threshold
  sig_data <- filter_significant(exposure_data, pval_threshold)

  if (nrow(sig_data) == 0) {
    warning(sprintf("No SNPs reached significance threshold (p < %g)", pval_threshold))
    return(data.table())
  }

  message(sprintf("Found %d genome-wide significant SNPs (p < %g)",
                  nrow(sig_data), pval_threshold))

  # Perform LD clumping
  clumped_data <- clump_instruments(
    sig_data,
    clump_r2 = clump_r2,
    clump_kb = clump_kb,
    pop = pop,
    local_ld = local_ld
  )

  if (nrow(clumped_data) == 0) {
    warning("No SNPs remaining after LD clumping")
    return(data.table())
  }

  message(sprintf("%d independent instruments after LD clumping", nrow(clumped_data)))

  # Calculate F-statistics
  clumped_data <- calculate_f_statistics(clumped_data)

  # Filter by F-statistic
  strong_instruments <- filter_by_f_stat(clumped_data, min_f_stat)

  if (nrow(strong_instruments) == 0) {
    warning(sprintf("No instruments with F-statistic > %g", min_f_stat))
    return(clumped_data)  # Return all clumped data with warning
  }

  n_weak <- nrow(clumped_data) - nrow(strong_instruments)
  if (n_weak > 0) {
    message(sprintf("Removed %d weak instruments (F < %g)", n_weak, min_f_stat))
  }

  message(sprintf("Final instrument count: %d", nrow(strong_instruments)))

  strong_instruments
}

#' Filter GWAS data by p-value threshold
#'
#' @param gwas_data data.table. GWAS data
#' @param pval_threshold Numeric. P-value threshold
#' @return data.table with significant SNPs only
#' @export
filter_significant <- function(gwas_data, pval_threshold = 5e-8) {

  pval_col <- if ("pval.exposure" %in% names(gwas_data)) {
    "pval.exposure"
  } else if ("pval" %in% names(gwas_data)) {
    "pval"
  } else {
    stop("No p-value column found in data")
  }

  gwas_data[get(pval_col) < pval_threshold]
}

#' Perform LD clumping on instrument SNPs
#'
#' @param sig_data data.table. Significant SNPs
#' @param clump_r2 Numeric. r² threshold
#' @param clump_kb Integer. Window in kb
#' @param pop Character. Population
#' @param local_ld Character. Path to local LD reference
#' @return data.table with clumped SNPs
#' @export
clump_instruments <- function(sig_data, clump_r2 = 0.001, clump_kb = 10000,
                              pop = "EUR", local_ld = NULL) {

  # Prepare data for clumping
  clump_input <- data.frame(
    rsid = sig_data$SNP,
    pval = sig_data$pval.exposure
  )

  # Use local LD reference if provided
  if (!is.null(local_ld) && file.exists(paste0(local_ld, ".bed"))) {

    message("Using local LD reference for clumping")

    clumped <- tryCatch({
      ieugwasr::ld_clump(
        dat = clump_input,
        clump_r2 = clump_r2,
        clump_kb = clump_kb,
        plink_bin = genetics.binaRies::get_plink_binary(),
        bfile = local_ld
      )
    }, error = function(e) {
      warning("Local LD clumping failed: ", conditionMessage(e))
      warning("Falling back to OpenGWAS API")
      NULL
    })

  } else {

    # Use OpenGWAS API for clumping
    message("Using OpenGWAS API for LD clumping (population: ", pop, ")")

    clumped <- tryCatch({
      ieugwasr::ld_clump(
        dat = clump_input,
        clump_r2 = clump_r2,
        clump_kb = clump_kb,
        pop = pop
      )
    }, error = function(e) {
      warning("OpenGWAS LD clumping failed: ", conditionMessage(e))
      warning("Returning unclumped data - results may include LD-correlated SNPs")
      return(sig_data)
    })

  }

  if (is.null(clumped) || nrow(clumped) == 0) {
    warning("Clumping returned no results")
    return(sig_data)
  }

  # Filter original data to keep only clumped SNPs
  sig_data[SNP %in% clumped$rsid]
}

#' Calculate F-statistics for instruments
#'
#' F = beta² / se²
#'
#' @param instrument_data data.table. Instrument data
#' @return data.table with F-statistics added
#' @export
calculate_f_statistics <- function(instrument_data) {

  beta_col <- if ("beta.exposure" %in% names(instrument_data)) {
    "beta.exposure"
  } else {
    "beta"
  }

  se_col <- if ("se.exposure" %in% names(instrument_data)) {
    "se.exposure"
  } else {
    "se"
  }

  instrument_data[, f_statistic := (get(beta_col)^2) / (get(se_col)^2)]

  # Log F-statistic summary
  f_stats <- instrument_data$f_statistic
  message(sprintf("F-statistic range: %.1f - %.1f (median: %.1f)",
                  min(f_stats), max(f_stats), median(f_stats)))

  instrument_data
}

#' Filter instruments by F-statistic
#'
#' @param instrument_data data.table. Instrument data with F-statistics
#' @param min_f_stat Numeric. Minimum F-statistic
#' @return data.table with strong instruments only
#' @export
filter_by_f_stat <- function(instrument_data, min_f_stat = 10) {

  if (!"f_statistic" %in% names(instrument_data)) {
    instrument_data <- calculate_f_statistics(instrument_data)
  }

  instrument_data[f_statistic >= min_f_stat]
}

#' Extract instruments using TwoSampleMR format
#'
#' Wrapper that matches TwoSampleMR::format_data() output format.
#'
#' @param exposure_data data.frame. Exposure GWAS data
#' @param config List. Configuration object
#' @return data.frame formatted for TwoSampleMR
#' @export
extract_instruments_mr <- function(exposure_data, config) {

  # Extract instruments with config parameters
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
    return(data.frame())
  }

  # Ensure TwoSampleMR-compatible format
  required_cols <- c("SNP", "beta.exposure", "se.exposure", "pval.exposure",
                     "effect_allele.exposure", "other_allele.exposure",
                     "exposure", "id.exposure")

  for (col in required_cols) {
    if (!col %in% names(instruments)) {
      warning(sprintf("Missing column: %s", col))
    }
  }

  # Convert to data.frame for TwoSampleMR compatibility
  as.data.frame(instruments)
}

#' Summarize instrument statistics
#'
#' @param instruments data.table. Instrument data
#' @return List with summary statistics
#' @export
summarize_instruments <- function(instruments) {

  if (is.null(instruments) || nrow(instruments) == 0) {
    return(list(
      n_instruments = 0,
      f_stat_mean = NA,
      f_stat_median = NA,
      f_stat_min = NA,
      f_stat_max = NA
    ))
  }

  f_stats <- instruments$f_statistic

  list(
    n_instruments = nrow(instruments),
    f_stat_mean = mean(f_stats, na.rm = TRUE),
    f_stat_median = median(f_stats, na.rm = TRUE),
    f_stat_min = min(f_stats, na.rm = TRUE),
    f_stat_max = max(f_stats, na.rm = TRUE),
    n_weak = sum(f_stats < 10, na.rm = TRUE)
  )
}

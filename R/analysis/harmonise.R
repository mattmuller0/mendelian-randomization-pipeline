#' Harmonization Module
#'
#' Functions for harmonizing exposure and outcome GWAS data,
#' including allele alignment and handling of palindromic SNPs.

suppressPackageStartupMessages({
  library(data.table)
  library(TwoSampleMR)
})

#' Harmonize exposure and outcome data
#'
#' Aligns alleles between exposure and outcome datasets and
#' handles palindromic SNPs according to the specified action.
#'
#' @param exposure_data data.frame. Exposure instrument data
#' @param outcome_data data.frame. Outcome GWAS data
#' @param action Integer. Palindromic SNP handling:
#'   1 = assume forward strand,
#'   2 = infer strand from allele frequencies,
#'   3 = drop all palindromic SNPs
#' @return data.frame with harmonized data
#' @export
harmonise_data <- function(exposure_data, outcome_data, action = 2) {

  # Input validation
  if (is.null(exposure_data) || nrow(exposure_data) == 0) {
    stop("Exposure data is empty")
  }

  if (is.null(outcome_data) || nrow(outcome_data) == 0) {
    stop("Outcome data is empty")
  }

  message(sprintf("Harmonizing %d exposure SNPs with outcome data",
                  nrow(exposure_data)))

  # Use TwoSampleMR harmonisation function
  harmonised <- tryCatch({
    TwoSampleMR::harmonise_data(
      exposure_dat = exposure_data,
      outcome_dat = outcome_data,
      action = action
    )
  }, error = function(e) {
    stop("Harmonisation failed: ", conditionMessage(e))
  })

  # Report harmonisation results
  report_harmonisation(harmonised, action)

  harmonised
}

#' Report harmonisation statistics
#'
#' @param harmonised data.frame. Harmonised data
#' @param action Integer. Action used for palindromic SNPs
report_harmonisation <- function(harmonised, action) {

  n_total <- nrow(harmonised)

  if (n_total == 0) {
    warning("No SNPs remaining after harmonisation")
    return(invisible(NULL))
  }

  # Count kept/removed
  if ("mr_keep" %in% names(harmonised)) {
    n_keep <- sum(harmonised$mr_keep, na.rm = TRUE)
    n_removed <- n_total - n_keep
  } else {
    n_keep <- n_total
    n_removed <- 0
  }

  message(sprintf("Harmonisation complete: %d SNPs kept, %d removed",
                  n_keep, n_removed))

  # Report palindromic SNP handling
  if ("palindromic" %in% names(harmonised)) {
    n_palindromic <- sum(harmonised$palindromic, na.rm = TRUE)
    if (n_palindromic > 0) {
      action_desc <- switch(as.character(action),
                            "1" = "assumed forward strand",
                            "2" = "inferred strand from EAF",
                            "3" = "dropped")
      message(sprintf("  Palindromic SNPs: %d (%s)", n_palindromic, action_desc))
    }
  }

  # Report ambiguous SNPs
  if ("ambiguous" %in% names(harmonised)) {
    n_ambiguous <- sum(harmonised$ambiguous, na.rm = TRUE)
    if (n_ambiguous > 0) {
      message(sprintf("  Ambiguous SNPs: %d", n_ambiguous))
    }
  }

  invisible(NULL)
}

#' Extract outcome data for exposure instruments
#'
#' Extracts outcome associations for the exposure instrument SNPs.
#'
#' @param outcome_gwas data.table. Full outcome GWAS data
#' @param instruments data.frame. Exposure instruments
#' @return data.frame with outcome data for instruments
#' @export
extract_outcome_data <- function(outcome_gwas, instruments) {

  instrument_snps <- instruments$SNP

  # Filter outcome data to instrument SNPs
  if (is.data.table(outcome_gwas)) {
    outcome_subset <- outcome_gwas[SNP %in% instrument_snps]
  } else {
    outcome_subset <- outcome_gwas[outcome_gwas$SNP %in% instrument_snps, ]
  }

  n_found <- nrow(outcome_subset)
  n_missing <- length(instrument_snps) - n_found

  message(sprintf("Found %d/%d instrument SNPs in outcome data",
                  n_found, length(instrument_snps)))

  if (n_missing > 0) {
    message(sprintf("  Missing SNPs: %d", n_missing))
  }

  as.data.frame(outcome_subset)
}

#' Check for palindromic SNPs
#'
#' Identifies SNPs with palindromic alleles (A/T or C/G).
#'
#' @param data data.frame. GWAS data with allele columns
#' @param effect_col Character. Name of effect allele column
#' @param other_col Character. Name of other allele column
#' @return Logical vector indicating palindromic SNPs
#' @export
check_palindromic <- function(data, effect_col = "effect_allele.exposure",
                              other_col = "other_allele.exposure") {

  effect <- toupper(data[[effect_col]])
  other <- toupper(data[[other_col]])

  palindromic <- (effect == "A" & other == "T") |
    (effect == "T" & other == "A") |
    (effect == "C" & other == "G") |
    (effect == "G" & other == "C")

  palindromic
}

#' Flip alleles for harmonisation
#'
#' @param allele Character. Allele to flip
#' @return Character. Flipped allele
#' @export
flip_allele <- function(allele) {
  allele <- toupper(allele)
  sapply(allele, function(a) {
    switch(a,
           "A" = "T",
           "T" = "A",
           "C" = "G",
           "G" = "C",
           a)  # Return unchanged if not standard base
  })
}

#' Manual harmonisation (alternative to TwoSampleMR)
#'
#' Performs harmonisation without relying on TwoSampleMR.
#'
#' @param exposure_data data.frame. Exposure data
#' @param outcome_data data.frame. Outcome data
#' @param action Integer. Palindromic SNP handling
#' @return data.frame with harmonised data
#' @export
manual_harmonise <- function(exposure_data, outcome_data, action = 2) {

  # Merge on SNP
  merged <- merge(
    exposure_data,
    outcome_data,
    by = "SNP",
    suffixes = c("", ".y")
  )

  if (nrow(merged) == 0) {
    warning("No overlapping SNPs between exposure and outcome")
    return(data.frame())
  }

  # Initialize columns
  merged$mr_keep <- TRUE
  merged$palindromic <- FALSE
  merged$ambiguous <- FALSE

  # Check each SNP for allele compatibility
  for (i in seq_len(nrow(merged))) {

    ea_exp <- toupper(merged$effect_allele.exposure[i])
    oa_exp <- toupper(merged$other_allele.exposure[i])
    ea_out <- toupper(merged$effect_allele.outcome[i])
    oa_out <- toupper(merged$other_allele.outcome[i])

    # Check if palindromic
    is_palindrome <- (ea_exp == "A" & oa_exp == "T") |
      (ea_exp == "T" & oa_exp == "A") |
      (ea_exp == "C" & oa_exp == "G") |
      (ea_exp == "G" & oa_exp == "C")

    merged$palindromic[i] <- is_palindrome

    # Simple allele matching
    if (ea_exp == ea_out && oa_exp == oa_out) {
      # Alleles match, no action needed
      next
    } else if (ea_exp == oa_out && oa_exp == ea_out) {
      # Alleles are swapped, flip effect
      merged$beta.outcome[i] <- -merged$beta.outcome[i]
      merged$effect_allele.outcome[i] <- ea_out
      merged$other_allele.outcome[i] <- oa_out
    } else if (ea_exp == flip_allele(ea_out) && oa_exp == flip_allele(oa_out)) {
      # Strand flip needed
      next
    } else if (ea_exp == flip_allele(oa_out) && oa_exp == flip_allele(ea_out)) {
      # Strand flip + effect flip
      merged$beta.outcome[i] <- -merged$beta.outcome[i]
    } else {
      # Incompatible alleles
      merged$mr_keep[i] <- FALSE
      merged$ambiguous[i] <- TRUE
    }

    # Handle palindromic SNPs based on action
    if (is_palindrome) {
      if (action == 3) {
        merged$mr_keep[i] <- FALSE
      } else if (action == 2) {
        # Use EAF to infer strand (if available)
        eaf_exp <- merged$eaf.exposure[i]
        eaf_out <- merged$eaf.outcome[i]

        if (!is.na(eaf_exp) && !is.na(eaf_out)) {
          # Check if EAFs are compatible
          eaf_diff <- abs(eaf_exp - eaf_out)
          eaf_flip_diff <- abs(eaf_exp - (1 - eaf_out))

          if (eaf_flip_diff < eaf_diff && eaf_diff > 0.1) {
            # Need to flip
            merged$beta.outcome[i] <- -merged$beta.outcome[i]
            merged$eaf.outcome[i] <- 1 - merged$eaf.outcome[i]
          }
        } else {
          # Cannot infer, mark as ambiguous
          merged$ambiguous[i] <- TRUE
        }
      }
      # action == 1: assume forward strand, do nothing
    }
  }

  merged
}

#' Summarize harmonised data
#'
#' @param harmonised data.frame. Harmonised data
#' @return List with summary statistics
#' @export
summarize_harmonisation <- function(harmonised) {

  if (is.null(harmonised) || nrow(harmonised) == 0) {
    return(list(
      n_total = 0,
      n_kept = 0,
      n_removed = 0,
      n_palindromic = 0,
      n_ambiguous = 0
    ))
  }

  n_total <- nrow(harmonised)
  n_kept <- if ("mr_keep" %in% names(harmonised)) {
    sum(harmonised$mr_keep, na.rm = TRUE)
  } else {
    n_total
  }

  list(
    n_total = n_total,
    n_kept = n_kept,
    n_removed = n_total - n_kept,
    n_palindromic = if ("palindromic" %in% names(harmonised)) {
      sum(harmonised$palindromic, na.rm = TRUE)
    } else {
      NA
    },
    n_ambiguous = if ("ambiguous" %in% names(harmonised)) {
      sum(harmonised$ambiguous, na.rm = TRUE)
    } else {
      NA
    }
  )
}

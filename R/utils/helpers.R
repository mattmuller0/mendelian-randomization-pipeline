#' Helper Utilities for MR Pipeline
#'
#' Common utility functions used across the pipeline.

suppressPackageStartupMessages({
  library(data.table)
})

#' Ensure a directory exists, creating it if necessary
#'
#' @param path Character. Directory path
#' @return Invisible path
#' @export
ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

#' Check if a file exists and is readable
#'
#' @param path Character. File path
#' @param must_exist Logical. If TRUE, stops with error if file doesn't exist
#' @return Logical indicating if file exists
#' @export
file_exists <- function(path, must_exist = FALSE) {
  exists <- file.exists(path) && !dir.exists(path)

  if (must_exist && !exists) {
    stop("File not found: ", path)
  }

  exists
}

#' Get the base name without extension
#'
#' @param path Character. File path
#' @return Character. Base name without extension
#' @export
basename_no_ext <- function(path) {
  bn <- basename(path)
  sub("\\.[^.]+$", "", bn)
}

#' Normalize chromosome names (remove 'chr' prefix if present)
#'
#' @param chr Character vector of chromosome names
#' @return Character vector with normalized names
#' @export
normalize_chr <- function(chr) {
  gsub("^chr", "", chr, ignore.case = TRUE)
}

#' Add 'chr' prefix to chromosome names if not present
#'
#' @param chr Character vector of chromosome names
#' @return Character vector with 'chr' prefix
#' @export
add_chr_prefix <- function(chr) {
  ifelse(grepl("^chr", chr, ignore.case = TRUE), chr, paste0("chr", chr))
}

#' Calculate F-statistic for instrument strength
#'
#' F = beta^2 / se^2
#'
#' @param beta Numeric vector of effect sizes
#' @param se Numeric vector of standard errors
#' @return Numeric vector of F-statistics
#' @export
calculate_f_statistic <- function(beta, se) {
  (beta^2) / (se^2)
}

#' Check if SNP is palindromic (A/T or C/G)
#'
#' @param ref Character vector of reference alleles
#' @param alt Character vector of alternate alleles
#' @return Logical vector indicating palindromic SNPs
#' @export
is_palindromic <- function(ref, alt) {
  ref <- toupper(ref)
  alt <- toupper(alt)

  (ref == "A" & alt == "T") |
    (ref == "T" & alt == "A") |
    (ref == "C" & alt == "G") |
    (ref == "G" & alt == "C")
}

#' Convert -log10(p) to p-value
#'
#' @param lp Numeric vector of -log10(p) values
#' @return Numeric vector of p-values
#' @export
lp_to_pval <- function(lp) {
  10^(-lp)
}

#' Convert p-value to -log10(p)
#'
#' @param p Numeric vector of p-values
#' @return Numeric vector of -log10(p) values
#' @export
pval_to_lp <- function(p) {
  -log10(p)
}

#' Safe division avoiding Inf and NaN
#'
#' @param x Numeric numerator
#' @param y Numeric denominator
#' @param default Value to return when division is undefined
#' @return Numeric result
#' @export
safe_div <- function(x, y, default = NA_real_) {
  result <- x / y
  result[!is.finite(result)] <- default
  result
}

#' Calculate 95% confidence interval
#'
#' @param estimate Numeric. Point estimate
#' @param se Numeric. Standard error
#' @param level Numeric. Confidence level (default 0.95)
#' @return Named numeric vector with lower and upper bounds
#' @export
calculate_ci <- function(estimate, se, level = 0.95) {
  z <- qnorm((1 + level) / 2)
  c(
    lower = estimate - z * se,
    upper = estimate + z * se
  )
}

#' Format p-value for display
#'
#' @param p Numeric. P-value
#' @param digits Integer. Number of significant digits
#' @return Character. Formatted p-value
#' @export
format_pval <- function(p, digits = 3) {
  ifelse(
    p < 10^(-digits),
    sprintf("%.1e", p),
    sprintf(paste0("%.", digits, "f"), p)
  )
}

#' Check if value is within range
#'
#' @param x Numeric value
#' @param min Numeric minimum (inclusive)
#' @param max Numeric maximum (inclusive)
#' @return Logical
#' @export
in_range <- function(x, min, max) {
  x >= min & x <= max
}

#' Merge two lists, with second list values taking precedence
#'
#' @param base List. Base list
#' @param override List. Override list
#' @return Merged list
#' @export
merge_lists <- function(base, override) {
  if (is.null(override)) return(base)
  if (is.null(base)) return(override)

  for (name in names(override)) {
    if (is.list(override[[name]]) && is.list(base[[name]])) {
      base[[name]] <- merge_lists(base[[name]], override[[name]])
    } else {
      base[[name]] <- override[[name]]
    }
  }
  base
}

#' Get current timestamp in ISO 8601 format
#'
#' @return Character. Timestamp string
#' @export
get_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
}

#' Create a named list from vectors
#'
#' @param names Character vector of names
#' @param values Vector of values
#' @return Named list
#' @export
named_list <- function(names, values) {
  setNames(as.list(values), names)
}

#' Coalesce - return first non-NULL value
#'
#' @param ... Values to check
#' @return First non-NULL value
#' @export
coalesce <- function(...) {
  for (val in list(...)) {
    if (!is.null(val) && length(val) > 0 && !all(is.na(val))) {
      return(val)
    }
  }
  NULL
}

#' Round numeric columns in a data frame
#'
#' @param df Data frame
#' @param digits Integer. Number of decimal places
#' @param cols Character vector. Column names to round (NULL = all numeric)
#' @return Data frame with rounded values
#' @export
round_df <- function(df, digits = 4, cols = NULL) {
  if (is.null(cols)) {
    cols <- names(df)[sapply(df, is.numeric)]
  }

  for (col in cols) {
    if (col %in% names(df) && is.numeric(df[[col]])) {
      df[[col]] <- round(df[[col]], digits)
    }
  }
  df
}

#' Validate that required columns exist in data frame
#'
#' @param df Data frame
#' @param required Character vector of required column names
#' @param df_name Character. Name for error messages
#' @return Invisible TRUE if valid, otherwise stops with error
#' @export
validate_columns <- function(df, required, df_name = "data") {
  missing <- setdiff(required, names(df))

  if (length(missing) > 0) {
    stop(
      "Missing required columns in ", df_name, ": ",
      paste(missing, collapse = ", ")
    )
  }

  invisible(TRUE)
}

#' Suppress all messages and warnings from an expression
#'
#' @param expr Expression to evaluate
#' @return Result of expression
#' @export
quietly <- function(expr) {
  suppressMessages(suppressWarnings(expr))
}

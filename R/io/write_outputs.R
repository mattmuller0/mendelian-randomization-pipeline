#' Output Writing Module
#'
#' Functions for writing analysis results in various formats.

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

#' Write MR results to JSON format
#'
#' Creates a comprehensive JSON output with all analysis results.
#'
#' @param results List. Complete results object from MR analysis
#' @param output_path Character. Path to output JSON file
#' @param pretty Logical. Format JSON with indentation
#' @return Invisible path to written file
#' @export
write_json_results <- function(results, output_path, pretty = TRUE) {

  # Ensure output directory exists
  dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)

  # Structure the output
  output <- list(
    metadata = list(
      timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      pipeline_version = "1.0.0",
      exposure_trait = results$exposure_trait,
      outcome_trait = results$outcome_trait,
      n_instruments = results$n_instruments,
      config = results$config
    ),
    mr_results = format_mr_results(results$mr),
    heterogeneity = results$heterogeneity,
    pleiotropy = results$pleiotropy,
    steiger = results$steiger,
    mr_presso = results$mr_presso,
    instruments = format_instruments(results$instruments)
  )

  # Write JSON
  json_str <- jsonlite::toJSON(output, auto_unbox = TRUE, pretty = pretty,
                               na = "null", digits = 6)
  writeLines(json_str, output_path)

  invisible(output_path)
}

#' Format MR results for output
#'
#' @param mr_results Data frame from TwoSampleMR::mr()
#' @return List formatted for JSON output
format_mr_results <- function(mr_results) {

  if (is.null(mr_results) || nrow(mr_results) == 0) {
    return(list())
  }

  # Calculate confidence intervals
  mr_results$ci_lower <- mr_results$b - 1.96 * mr_results$se
  mr_results$ci_upper <- mr_results$b + 1.96 * mr_results$se

  # Convert to list of records
  results_list <- lapply(seq_len(nrow(mr_results)), function(i) {
    row <- mr_results[i, ]
    list(
      method = row$method,
      nsnp = as.integer(row$nsnp),
      beta = round(row$b, 6),
      se = round(row$se, 6),
      pval = row$pval,
      ci_lower = round(row$ci_lower, 6),
      ci_upper = round(row$ci_upper, 6)
    )
  })

  results_list
}

#' Format instruments for output
#'
#' @param instruments Data frame of instrument SNPs
#' @return List formatted for JSON output
format_instruments <- function(instruments) {

  if (is.null(instruments) || nrow(instruments) == 0) {
    return(list())
  }

  # Select key columns
  cols_to_keep <- intersect(
    names(instruments),
    c("SNP", "chr", "pos", "effect_allele.exposure", "other_allele.exposure",
      "beta.exposure", "se.exposure", "pval.exposure", "eaf.exposure",
      "f_statistic")
  )

  subset_dt <- instruments[, ..cols_to_keep]

  # Convert to list of records
  lapply(seq_len(nrow(subset_dt)), function(i) {
    as.list(subset_dt[i, ])
  })
}

#' Write MR results to TSV format
#'
#' Creates a tab-delimited summary file.
#'
#' @param results List. Complete results object
#' @param output_path Character. Path to output TSV file
#' @return Invisible path to written file
#' @export
write_tsv_results <- function(results, output_path) {

  dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)

  if (is.null(results$mr) || nrow(results$mr) == 0) {
    warning("No MR results to write")
    return(invisible(output_path))
  }

  # Prepare output data frame
  mr_df <- results$mr

  # Add confidence intervals
  mr_df$ci_lower <- mr_df$b - 1.96 * mr_df$se
  mr_df$ci_upper <- mr_df$b + 1.96 * mr_df$se

  # Select and rename columns
  output_df <- data.frame(
    exposure = mr_df$exposure,
    outcome = mr_df$outcome,
    method = mr_df$method,
    nsnp = mr_df$nsnp,
    b = round(mr_df$b, 6),
    se = round(mr_df$se, 6),
    pval = mr_df$pval,
    ci_lower = round(mr_df$ci_lower, 6),
    ci_upper = round(mr_df$ci_upper, 6)
  )

  # Write TSV
  fwrite(output_df, output_path, sep = "\t", quote = FALSE)

  invisible(output_path)
}

#' Write harmonised data to TSV
#'
#' @param harmonised_data data.table. Harmonized data
#' @param output_path Character. Path to output file
#' @return Invisible path to written file
#' @export
write_harmonised_data <- function(harmonised_data, output_path) {

  dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)

  # Select relevant columns
  cols_to_keep <- intersect(
    names(harmonised_data),
    c("SNP", "chr", "pos",
      "effect_allele.exposure", "other_allele.exposure",
      "effect_allele.outcome", "other_allele.outcome",
      "beta.exposure", "se.exposure", "pval.exposure", "eaf.exposure",
      "beta.outcome", "se.outcome", "pval.outcome", "eaf.outcome",
      "samplesize.exposure", "samplesize.outcome",
      "mr_keep", "palindromic", "ambiguous", "f_statistic")
  )

  if (is.data.table(harmonised_data)) {
    output_dt <- harmonised_data[, ..cols_to_keep]
  } else {
    output_dt <- harmonised_data[, cols_to_keep]
  }

  fwrite(output_dt, output_path, sep = "\t", quote = FALSE)

  invisible(output_path)
}

#' Save a plot to file
#'
#' @param plot ggplot object or list of plots
#' @param output_path Character. Path to output file
#' @param format Character. Output format: "pdf", "png", "svg"
#' @param width Numeric. Plot width in inches
#' @param height Numeric. Plot height in inches
#' @param dpi Integer. Resolution for raster formats
#' @return Invisible path to written file
#' @export
save_plot <- function(plot, output_path, format = "pdf",
                      width = 8, height = 6, dpi = 300) {

  dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)

  # Handle list of plots (e.g., from TwoSampleMR)
  if (is.list(plot) && !inherits(plot, "ggplot")) {
    plot <- plot[[1]]
  }

  if (inherits(plot, "ggplot")) {
    ggplot2::ggsave(
      filename = output_path,
      plot = plot,
      width = width,
      height = height,
      dpi = dpi,
      device = format
    )
  } else {
    # For base R plots
    if (format == "pdf") {
      pdf(output_path, width = width, height = height)
    } else if (format == "png") {
      png(output_path, width = width * dpi, height = height * dpi, res = dpi)
    } else if (format == "svg") {
      svg(output_path, width = width, height = height)
    }
    print(plot)
    dev.off()
  }

  invisible(output_path)
}

#' Save all diagnostic plots
#'
#' @param plots List. Named list of plot objects
#' @param output_dir Character. Output directory
#' @param format Character. Output format
#' @param width Numeric. Plot width
#' @param height Numeric. Plot height
#' @param dpi Integer. Resolution
#' @return Invisible list of output paths
#' @export
save_all_plots <- function(plots, output_dir, format = "pdf",
                           width = 8, height = 6, dpi = 300) {

  ensure_dir(output_dir)

  paths <- list()

  for (name in names(plots)) {
    if (!is.null(plots[[name]])) {
      output_path <- file.path(output_dir, paste0(name, ".", format))
      tryCatch({
        save_plot(plots[[name]], output_path, format, width, height, dpi)
        paths[[name]] <- output_path
      }, error = function(e) {
        warning(sprintf("Failed to save plot '%s': %s", name, conditionMessage(e)))
      })
    }
  }

  invisible(paths)
}

#' Write complete analysis results
#'
#' Writes all output files based on configuration.
#'
#' @param results List. Complete results object
#' @param output_dir Character. Output directory
#' @param config List. Configuration object
#' @return Invisible list of output paths
#' @export
write_all_outputs <- function(results, output_dir, config) {

  ensure_dir(output_dir)
  paths <- list()

  output_formats <- config$output$format

  # Write JSON results
  if ("json" %in% output_formats) {
    paths$json <- write_json_results(
      results,
      file.path(output_dir, "results.json")
    )
  }

  # Write TSV results
  if ("tsv" %in% output_formats) {
    paths$tsv <- write_tsv_results(
      results,
      file.path(output_dir, "results_summary.tsv")
    )
  }

  # Write harmonised data
  if (isTRUE(config$output$save_harmonised_data) &&
      !is.null(results$harmonised_data)) {
    paths$harmonised <- write_harmonised_data(
      results$harmonised_data,
      file.path(output_dir, "harmonised_data.tsv")
    )
  }

  # Save plots
  if (isTRUE(config$output$plots$generate) && !is.null(results$plots)) {
    plot_dir <- file.path(output_dir, "plots")
    paths$plots <- save_all_plots(
      results$plots,
      plot_dir,
      format = config$output$plots$format,
      width = config$output$plots$width,
      height = config$output$plots$height,
      dpi = config$output$plots$dpi
    )
  }

  invisible(paths)
}

#' Helper to ensure directory exists
#'
#' @param path Directory path
ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

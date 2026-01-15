#' Logging Utilities for MR Pipeline
#'
#' Provides structured logging with configurable levels and outputs.
#' Uses the logger package for consistent logging across the pipeline.

suppressPackageStartupMessages({
  library(logger)
})

#' Initialize the logging system
#'
#' @param level Character. Log level: "DEBUG", "INFO", "WARN", "ERROR"
#' @param log_file Character or NULL. Path to log file (NULL for stdout only)
#' @return Invisible NULL
#' @export
init_logging <- function(level = "INFO", log_file = NULL) {
  # Convert string level to logger level

log_level <- switch(toupper(level),
    "DEBUG" = logger::DEBUG,
    "INFO"  = logger::INFO,
    "WARN"  = logger::WARN,
    "ERROR" = logger::ERROR,
    logger::INFO  # default
  )

  # Set global log threshold
  logger::log_threshold(log_level)

  # Configure console appender with custom layout
  logger::log_layout(logger::layout_glue_generator(
    format = "{time} [{level}] {msg}"
  ))

  # Add file appender if specified
  if (!is.null(log_file)) {
    # Ensure directory exists
    log_dir <- dirname(log_file)
    if (!dir.exists(log_dir)) {
      dir.create(log_dir, recursive = TRUE)
    }

    logger::log_appender(logger::appender_tee(log_file))
    log_info("Logging to file: {log_file}")
  }

  log_debug("Logging initialized at level: {level}")
  invisible(NULL)
}

#' Log an informational message
#'
#' @param ... Message components (will be concatenated)
#' @param .envir Environment for glue interpolation
#' @export
log_info <- function(..., .envir = parent.frame()) {
  logger::log_info(..., .envir = .envir)
}

#' Log a debug message
#'
#' @param ... Message components
#' @param .envir Environment for glue interpolation
#' @export
log_debug <- function(..., .envir = parent.frame()) {
  logger::log_debug(..., .envir = .envir)
}

#' Log a warning message
#'
#' @param ... Message components
#' @param .envir Environment for glue interpolation
#' @export
log_warn <- function(..., .envir = parent.frame()) {
  logger::log_warn(..., .envir = .envir)
}

#' Log an error message
#'
#' @param ... Message components
#' @param .envir Environment for glue interpolation
#' @export
log_error <- function(..., .envir = parent.frame()) {
  logger::log_error(..., .envir = .envir)
}

#' Log a success message (INFO level with visual indicator)
#'
#' @param ... Message components
#' @param .envir Environment for glue interpolation
#' @export
log_success <- function(..., .envir = parent.frame()) {
  msg <- paste0("[OK] ", ...)
  logger::log_info(msg, .envir = .envir)
}

#' Log the start of a pipeline step
#'
#' @param step_name Character. Name of the step
#' @export
log_step_start <- function(step_name) {
  log_info("=== Starting: {step_name} ===")
}

#' Log the completion of a pipeline step
#'
#' @param step_name Character. Name of the step
#' @param duration Numeric. Duration in seconds (optional)
#' @export
log_step_end <- function(step_name, duration = NULL) {
  if (!is.null(duration)) {
    log_info("=== Completed: {step_name} ({round(duration, 2)}s) ===")
  } else {
    log_info("=== Completed: {step_name} ===")
  }
}

#' Log pipeline metadata
#'
#' @param exposure_trait Character. Exposure trait name
#' @param outcome_trait Character. Outcome trait name
#' @param config List. Configuration object
#' @export
log_pipeline_info <- function(exposure_trait, outcome_trait, config = NULL) {
  log_info("MR Pipeline Analysis")
  log_info("  Exposure: {exposure_trait}")
  log_info("  Outcome: {outcome_trait}")

  if (!is.null(config)) {
    log_info("  P-value threshold: {config$instruments$pval_threshold}")
    log_info("  Clumping r2: {config$instruments$clump_r2}")
    log_info("  Clumping window: {config$instruments$clump_kb} kb")
    log_info("  Population: {config$ld_reference$population}")
  }
}

#' Log data summary statistics
#'
#' @param data Data frame to summarize
#' @param label Character. Label for the data
#' @export
log_data_summary <- function(data, label = "Data") {
  n_rows <- nrow(data)
  n_cols <- ncol(data)
  log_info("{label}: {n_rows} rows x {n_cols} columns")
}

#' Wrapper to safely execute code with error logging
#'
#' @param expr Expression to evaluate
#' @param error_msg Character. Error message prefix
#' @param on_error Value to return on error (default: NULL)
#' @return Result of expression or on_error value
#' @export
with_logging <- function(expr, error_msg = "Error", on_error = NULL) {
  tryCatch(
    expr,
    error = function(e) {
      log_error("{error_msg}: {conditionMessage(e)}")
      on_error
    },
    warning = function(w) {
      log_warn("{error_msg}: {conditionMessage(w)}")
      suppressWarnings(expr)
    }
  )
}

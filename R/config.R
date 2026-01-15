#' Configuration Management for MR Pipeline
#'
#' Handles loading, validation, and merging of configuration from
#' YAML files and CLI arguments.

suppressPackageStartupMessages({
  library(yaml)
})

# Source helper utilities
source(file.path(dirname(sys.frame(1)$ofile), "utils", "helpers.R"))

#' Load configuration from YAML file
#'
#' @param config_path Character. Path to config YAML file
#' @return List. Configuration object
#' @export
load_config <- function(config_path) {
  if (!file.exists(config_path)) {
    stop("Configuration file not found: ", config_path)
  }

  tryCatch(
    yaml::read_yaml(config_path),
    error = function(e) {
      stop("Failed to parse config file: ", conditionMessage(e))
    }
  )
}

#' Get default configuration
#'
#' @return List. Default configuration object
#' @export
get_default_config <- function() {
  # Try multiple paths to find the default config
  possible_paths <- c(
    "config/default_config.yaml",
    "../config/default_config.yaml",
    file.path(getwd(), "config", "default_config.yaml")
  )

 # Also try relative to this script if available
  tryCatch({
    script_dir <- dirname(sys.frame(1)$ofile)
    if (!is.null(script_dir) && nchar(script_dir) > 0) {
      possible_paths <- c(
        file.path(script_dir, "..", "config", "default_config.yaml"),
        possible_paths
      )
    }
  }, error = function(e) NULL)

  # Find first existing path
  default_path <- NULL
  for (path in possible_paths) {
    if (file.exists(path)) {
      default_path <- path
      break
    }
  }

  if (is.null(default_path)) {
    # Return hardcoded defaults as fallback
    return(list(
      instruments = list(
        pval_threshold = 5e-8,
        clump_r2 = 0.001,
        clump_kb = 10000,
        min_f_statistic = 10
      ),
      ld_reference = list(
        population = "EUR",
        source = "opengwas",
        local_path = NULL
      ),
      harmonisation = list(
        action = 2
      ),
      analysis = list(
        primary_method = "mr_ivw",
        sensitivity_methods = c(
          "mr_egger_regression",
          "mr_weighted_median",
          "mr_simple_median",
          "mr_weighted_mode"
        ),
        run_mr_presso = TRUE,
        mr_presso_simulations = 1000
      ),
      qc = list(
        heterogeneity_test = TRUE,
        pleiotropy_test = TRUE,
        steiger_test = TRUE,
        leave_one_out = TRUE
      ),
      output = list(
        format = c("json", "tsv", "html"),
        save_harmonised_data = TRUE,
        plots = list(
          generate = TRUE,
          format = "pdf",
          dpi = 300,
          width = 8,
          height = 6
        )
      ),
      logging = list(
        level = "INFO",
        file = NULL
      )
    ))
  }

  load_config(default_path)
}

#' Merge CLI arguments into configuration
#'
#' @param config List. Base configuration
#' @param cli_args List. CLI arguments from optparse
#' @return List. Merged configuration
#' @export
merge_cli_config <- function(config, cli_args) {
  # Map CLI argument names to config paths
  cli_mapping <- list(
    pval = c("instruments", "pval_threshold"),
    clump_r2 = c("instruments", "clump_r2"),
    clump_kb = c("instruments", "clump_kb"),
    pop = c("ld_reference", "population"),
    local_ld = c("ld_reference", "local_path")
  )

  for (arg_name in names(cli_mapping)) {
    if (!is.null(cli_args[[arg_name]])) {
      path <- cli_mapping[[arg_name]]

      # Navigate to the nested location and set value
      if (length(path) == 2) {
        config[[path[1]]][[path[2]]] <- cli_args[[arg_name]]
      }
    }
  }

  # Handle special case: if local_ld is provided, set source to "local"
  if (!is.null(cli_args$local_ld) && nchar(cli_args$local_ld) > 0) {
    config$ld_reference$source <- "local"
  }

  config
}

#' Validate configuration against schema
#'
#' @param config List. Configuration to validate
#' @param schema_path Character. Path to schema YAML (optional)
#' @return Invisible TRUE if valid, otherwise stops with error
#' @export
validate_config <- function(config, schema_path = NULL) {
  errors <- character()

  # Validate instruments section
  if (!is.numeric(config$instruments$pval_threshold) ||
      config$instruments$pval_threshold <= 0 ||
      config$instruments$pval_threshold > 1) {
    errors <- c(errors, "pval_threshold must be numeric between 0 and 1")
  }

  if (!is.numeric(config$instruments$clump_r2) ||
      config$instruments$clump_r2 < 0 ||
      config$instruments$clump_r2 > 1) {
    errors <- c(errors, "clump_r2 must be numeric between 0 and 1")
  }

  if (!is.numeric(config$instruments$clump_kb) ||
      config$instruments$clump_kb < 1) {
    errors <- c(errors, "clump_kb must be a positive integer")
  }

  # Validate ld_reference section
  valid_pops <- c("EUR", "EAS", "AFR", "AMR", "SAS")
  if (!config$ld_reference$population %in% valid_pops) {
    errors <- c(errors, paste(
      "population must be one of:",
      paste(valid_pops, collapse = ", ")
    ))
  }

  if (!config$ld_reference$source %in% c("opengwas", "local")) {
    errors <- c(errors, "ld_reference source must be 'opengwas' or 'local'")
  }

  # If using local LD reference, check path exists
  if (config$ld_reference$source == "local") {
    local_path <- config$ld_reference$local_path
    if (is.null(local_path) || !dir.exists(dirname(local_path))) {
      errors <- c(errors, "local_ld path must be specified when source is 'local'")
    }
  }

  # Validate harmonisation section
  if (!config$harmonisation$action %in% c(1, 2, 3)) {
    errors <- c(errors, "harmonisation action must be 1, 2, or 3")
  }

  # Validate analysis section
  valid_methods <- c(
    "mr_ivw", "mr_ivw_fe", "mr_ivw_mre",
    "mr_egger_regression", "mr_weighted_median",
    "mr_simple_median", "mr_weighted_mode", "mr_simple_mode",
    "mr_penalised_weighted_median"
  )

  if (!config$analysis$primary_method %in% valid_methods) {
    errors <- c(errors, paste(
      "primary_method must be one of:",
      paste(valid_methods, collapse = ", ")
    ))
  }

  # Validate output section
  valid_formats <- c("json", "tsv", "html")
  invalid_formats <- setdiff(config$output$format, valid_formats)
  if (length(invalid_formats) > 0) {
    errors <- c(errors, paste(
      "Invalid output format(s):",
      paste(invalid_formats, collapse = ", ")
    ))
  }

  # Report errors
  if (length(errors) > 0) {
    stop("Configuration validation failed:\n  - ",
         paste(errors, collapse = "\n  - "))
  }

  invisible(TRUE)
}

#' Create final configuration by merging defaults, file config, and CLI args
#'
#' @param config_file Character. Path to user config file (optional)
#' @param cli_args List. CLI arguments from optparse
#' @return List. Final merged and validated configuration
#' @export
create_config <- function(config_file = NULL, cli_args = list()) {
  # Start with defaults
  config <- get_default_config()

  # Merge user config file if provided
  if (!is.null(config_file) && file.exists(config_file)) {
    user_config <- load_config(config_file)
    config <- merge_lists(config, user_config)
  }

  # Merge CLI arguments (highest priority)
  config <- merge_cli_config(config, cli_args)

  # Validate final config
  validate_config(config)

  config
}

#' Print configuration summary
#'
#' @param config List. Configuration object
#' @export
print_config <- function(config) {
  cat("MR Pipeline Configuration:\n")
  cat("-------------------------\n")
  cat("Instruments:\n")
  cat("  P-value threshold:", config$instruments$pval_threshold, "\n")
  cat("  Clumping r2:", config$instruments$clump_r2, "\n")
  cat("  Clumping window:", config$instruments$clump_kb, "kb\n")
  cat("  Min F-statistic:", config$instruments$min_f_statistic, "\n")
  cat("LD Reference:\n")
  cat("  Population:", config$ld_reference$population, "\n")
  cat("  Source:", config$ld_reference$source, "\n")
  cat("Analysis:\n")
  cat("  Primary method:", config$analysis$primary_method, "\n")
  cat("  Sensitivity methods:", paste(config$analysis$sensitivity_methods, collapse = ", "), "\n")
  cat("  MR-PRESSO:", config$analysis$run_mr_presso, "\n")
  cat("Output:\n")
  cat("  Formats:", paste(config$output$format, collapse = ", "), "\n")
  cat("-------------------------\n")
}

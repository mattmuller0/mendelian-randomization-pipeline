#' Scatter Plot Module
#'
#' Creates scatter plots showing exposure vs outcome effects
#' with regression lines for different MR methods.

suppressPackageStartupMessages({
  library(ggplot2)
  library(TwoSampleMR)
})

#' Create MR scatter plot
#'
#' Plots exposure effects against outcome effects with regression lines.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @param mr_results data.frame. MR results
#' @param exposure_name Character. Exposure trait name
#' @param outcome_name Character. Outcome trait name
#' @return ggplot object
#' @export
create_scatter_plot <- function(harmonised_data, mr_results,
                                exposure_name = NULL, outcome_name = NULL) {

  # Filter to valid instruments
  if ("mr_keep" %in% names(harmonised_data)) {
    plot_data <- harmonised_data[harmonised_data$mr_keep, ]
  } else {
    plot_data <- harmonised_data
  }

  if (nrow(plot_data) == 0) {
    warning("No data available for scatter plot")
    return(NULL)
  }

  # Get trait names if not provided
  if (is.null(exposure_name) && "exposure" %in% names(plot_data)) {
    exposure_name <- unique(plot_data$exposure)[1]
  }
  if (is.null(outcome_name) && "outcome" %in% names(plot_data)) {
    outcome_name <- unique(plot_data$outcome)[1]
  }

  # Try using TwoSampleMR plot function
  p <- tryCatch({
    plots <- TwoSampleMR::mr_scatter_plot(mr_results, harmonised_data)
    if (length(plots) > 0) {
      p <- plots[[1]]
      # Customize appearance
      p <- p +
        theme_minimal(base_size = 12) +
        theme(
          legend.position = "bottom",
          panel.grid.minor = element_blank()
        )
      p
    } else {
      NULL
    }
  }, error = function(e) {
    NULL
  })

  # Fallback to custom plot if TwoSampleMR fails
  if (is.null(p)) {
    p <- create_custom_scatter_plot(plot_data, mr_results, exposure_name, outcome_name)
  }

  p
}

#' Create custom scatter plot
#'
#' Fallback scatter plot when TwoSampleMR plotting fails.
#'
#' @param plot_data data.frame. Data to plot
#' @param mr_results data.frame. MR results
#' @param exposure_name Character. Exposure name
#' @param outcome_name Character. Outcome name
#' @return ggplot object
create_custom_scatter_plot <- function(plot_data, mr_results,
                                       exposure_name, outcome_name) {

  # Base plot
  p <- ggplot(plot_data, aes(x = beta.exposure, y = beta.outcome)) +
    geom_errorbar(
      aes(ymin = beta.outcome - 1.96 * se.outcome,
          ymax = beta.outcome + 1.96 * se.outcome),
      width = 0, alpha = 0.5, color = "grey50"
    ) +
    geom_errorbarh(
      aes(xmin = beta.exposure - 1.96 * se.exposure,
          xmax = beta.exposure + 1.96 * se.exposure),
      height = 0, alpha = 0.5, color = "grey50"
    ) +
    geom_point(size = 3, color = "black") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70")

  # Add regression lines for each MR method
  if (!is.null(mr_results) && nrow(mr_results) > 0) {

    method_colors <- c(
      "Inverse variance weighted" = "#1f77b4",
      "MR Egger" = "#ff7f0e",
      "Weighted median" = "#2ca02c",
      "Simple median" = "#d62728",
      "Weighted mode" = "#9467bd"
    )

    for (i in seq_len(nrow(mr_results))) {
      method <- mr_results$method[i]
      slope <- mr_results$b[i]

      color <- method_colors[[method]]
      if (is.null(color)) color <- "steelblue"

      # Add slope line
      p <- p + geom_abline(
        intercept = 0,
        slope = slope,
        color = color,
        linetype = "solid",
        linewidth = 0.8,
        alpha = 0.7
      )
    }
  }

  # Labels and theme
  p <- p +
    labs(
      x = paste0("SNP effect on ", exposure_name, " (beta)"),
      y = paste0("SNP effect on ", outcome_name, " (beta)"),
      title = "MR Scatter Plot",
      subtitle = sprintf("%s -> %s", exposure_name, outcome_name)
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      axis.title = element_text(face = "bold")
    )

  p
}

#' Add method legend to scatter plot
#'
#' @param p ggplot object
#' @param mr_results data.frame. MR results
#' @return ggplot object with legend
add_method_legend <- function(p, mr_results) {

  if (is.null(mr_results) || nrow(mr_results) == 0) {
    return(p)
  }

  # Create legend data
  legend_data <- data.frame(
    method = mr_results$method,
    b = mr_results$b,
    se = mr_results$se,
    pval = mr_results$pval
  )

  # Format legend labels
  legend_data$label <- sprintf(
    "%s: b=%.3f, p=%.2e",
    legend_data$method,
    legend_data$b,
    legend_data$pval
  )

  # Add annotation
  label_text <- paste(legend_data$label, collapse = "\n")

  p <- p +
    annotate(
      "text",
      x = Inf, y = Inf,
      label = label_text,
      hjust = 1.1, vjust = 1.1,
      size = 3,
      family = "mono"
    )

  p
}

#' Create multi-panel scatter plots
#'
#' Creates separate scatter plots for each MR method.
#'
#' @param harmonised_data data.frame. Harmonised data
#' @param mr_results data.frame. MR results
#' @return List of ggplot objects
#' @export
create_method_scatter_plots <- function(harmonised_data, mr_results) {

  if ("mr_keep" %in% names(harmonised_data)) {
    plot_data <- harmonised_data[harmonised_data$mr_keep, ]
  } else {
    plot_data <- harmonised_data
  }

  if (is.null(mr_results) || nrow(mr_results) == 0) {
    return(NULL)
  }

  plots <- list()

  for (i in seq_len(nrow(mr_results))) {
    method <- mr_results$method[i]
    slope <- mr_results$b[i]
    pval <- mr_results$pval[i]

    p <- ggplot(plot_data, aes(x = beta.exposure, y = beta.outcome)) +
      geom_point(size = 2) +
      geom_abline(intercept = 0, slope = slope, color = "red", linewidth = 1) +
      geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
      geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5) +
      labs(
        title = method,
        subtitle = sprintf("b = %.4f, p = %.2e", slope, pval),
        x = "Exposure effect",
        y = "Outcome effect"
      ) +
      theme_minimal()

    plots[[method]] <- p
  }

  plots
}

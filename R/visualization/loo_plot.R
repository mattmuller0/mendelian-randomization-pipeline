#' Leave-One-Out Plot Module
#'
#' Creates plots showing the effect estimate when each SNP is removed.

suppressPackageStartupMessages({
  library(ggplot2)
  library(TwoSampleMR)
})

#' Create leave-one-out plot
#'
#' Shows how the MR estimate changes when each SNP is excluded.
#'
#' @param loo_results data.frame. Leave-one-out results
#' @param exposure_name Character. Exposure trait name
#' @param outcome_name Character. Outcome trait name
#' @return ggplot object
#' @export
create_loo_plot <- function(loo_results, exposure_name = NULL,
                            outcome_name = NULL) {

  if (is.null(loo_results) || nrow(loo_results) == 0) {
    warning("No leave-one-out results available")
    return(NULL)
  }

  # Try TwoSampleMR LOO plot
  p <- tryCatch({
    plots <- TwoSampleMR::mr_leaveoneout_plot(loo_results)
    if (length(plots) > 0) {
      p <- plots[[1]]
      p <- p + theme_minimal(base_size = 12)
      p
    } else {
      NULL
    }
  }, error = function(e) {
    NULL
  })

  # Fallback to custom plot
  if (is.null(p)) {
    p <- create_custom_loo_plot(loo_results, exposure_name, outcome_name)
  }

  p
}

#' Create custom leave-one-out plot
#'
#' @param loo_results data.frame. Leave-one-out results
#' @param exposure_name Character. Exposure name
#' @param outcome_name Character. Outcome name
#' @return ggplot object
create_custom_loo_plot <- function(loo_results, exposure_name, outcome_name) {

  # Calculate confidence intervals if not present
  if (!"ci_lower" %in% names(loo_results)) {
    loo_results$ci_lower <- loo_results$b - 1.96 * loo_results$se
    loo_results$ci_upper <- loo_results$b + 1.96 * loo_results$se
  }

  # Separate "All" from individual SNPs
  all_row <- loo_results[loo_results$SNP == "All", ]
  snp_rows <- loo_results[loo_results$SNP != "All", ]

  # Order SNPs by effect size
  snp_rows <- snp_rows[order(snp_rows$b), ]

  # Combine with "All" at bottom
  plot_data <- rbind(snp_rows, all_row)
  plot_data$SNP <- factor(plot_data$SNP, levels = plot_data$SNP)

  # Mark "All" row
  plot_data$is_all <- plot_data$SNP == "All"

  # Mark influential SNPs if column exists
  if ("influential" %in% names(plot_data)) {
    plot_data$point_type <- ifelse(
      plot_data$is_all, "all",
      ifelse(plot_data$influential, "influential", "normal")
    )
  } else {
    plot_data$point_type <- ifelse(plot_data$is_all, "all", "normal")
  }

  # Create plot
  p <- ggplot(plot_data, aes(x = b, y = SNP)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    # Error bars
    geom_errorbarh(
      aes(xmin = ci_lower, xmax = ci_upper),
      height = 0.2,
      linewidth = 0.5
    ) +
    # Points
    geom_point(
      aes(color = point_type, size = point_type, shape = point_type)
    ) +
    scale_color_manual(
      values = c("normal" = "black", "influential" = "orange", "all" = "red"),
      guide = "none"
    ) +
    scale_size_manual(
      values = c("normal" = 2, "influential" = 3, "all" = 4),
      guide = "none"
    ) +
    scale_shape_manual(
      values = c("normal" = 16, "influential" = 17, "all" = 18),
      guide = "none"
    ) +
    labs(
      x = "MR effect estimate (95% CI)",
      y = "SNP removed",
      title = "Leave-One-Out Analysis"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 8)
    )

  # Add reference line at "All" estimate
  if (nrow(all_row) > 0) {
    p <- p +
      geom_vline(
        xintercept = all_row$b[1],
        linetype = "solid",
        color = "red",
        alpha = 0.5
      )
  }

  # Add subtitle
  if (!is.null(exposure_name) && !is.null(outcome_name)) {
    p <- p + labs(subtitle = sprintf("%s -> %s", exposure_name, outcome_name))
  }

  p
}

#' Create influence diagnostic plot
#'
#' Shows Cook's distance equivalent for each SNP.
#'
#' @param influence_data data.frame. Influence statistics
#' @param threshold Numeric. Influence threshold to highlight
#' @return ggplot object
#' @export
create_influence_plot <- function(influence_data, threshold = NULL) {

  if (is.null(influence_data) || nrow(influence_data) == 0) {
    return(NULL)
  }

  # Set default threshold if not provided
  if (is.null(threshold)) {
    threshold <- 4 / nrow(influence_data)
  }

  # Order by Cook's distance
  influence_data <- influence_data[order(-influence_data$cooks_distance), ]
  influence_data$SNP <- factor(influence_data$SNP, levels = influence_data$SNP)

  p <- ggplot(influence_data, aes(x = SNP, y = cooks_distance)) +
    geom_col(aes(fill = influential)) +
    geom_hline(
      yintercept = threshold,
      linetype = "dashed",
      color = "red"
    ) +
    scale_fill_manual(
      values = c("FALSE" = "steelblue", "TRUE" = "darkred"),
      labels = c("Normal", "Influential"),
      name = ""
    ) +
    labs(
      x = "SNP",
      y = "Cook's Distance",
      title = "SNP Influence Diagnostics"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      legend.position = "bottom"
    )

  p
}

#' Create residual plot for MR
#'
#' Shows standardized residuals for each SNP.
#'
#' @param influence_data data.frame. Influence statistics
#' @return ggplot object
#' @export
create_residual_plot <- function(influence_data) {

  if (is.null(influence_data) || nrow(influence_data) == 0) {
    return(NULL)
  }

  p <- ggplot(influence_data, aes(x = seq_along(SNP), y = standardized_residual)) +
    geom_hline(yintercept = 0, linetype = "solid", color = "grey50") +
    geom_hline(yintercept = c(-2, 2), linetype = "dashed", color = "red") +
    geom_point(
      aes(color = abs(standardized_residual) > 2),
      size = 3
    ) +
    geom_text(
      data = influence_data[abs(influence_data$standardized_residual) > 2, ],
      aes(label = SNP),
      vjust = -1,
      size = 3
    ) +
    scale_color_manual(
      values = c("FALSE" = "black", "TRUE" = "red"),
      guide = "none"
    ) +
    labs(
      x = "SNP Index",
      y = "Standardized Residual",
      title = "MR Residual Plot"
    ) +
    theme_minimal(base_size = 12)

  p
}

#' Create combined LOO diagnostic panel
#'
#' @param loo_results data.frame. Leave-one-out results
#' @param influence_data data.frame. Influence statistics
#' @return List of ggplot objects
#' @export
create_loo_diagnostics <- function(loo_results, influence_data = NULL) {

  plots <- list()

  # Main LOO plot
  plots$loo <- create_loo_plot(loo_results)

  # Influence plot if data available
  if (!is.null(influence_data)) {
    plots$influence <- create_influence_plot(influence_data)
    plots$residuals <- create_residual_plot(influence_data)
  }

  plots
}

#' Forest Plot Module
#'
#' Creates forest plots comparing MR effect estimates across methods.

suppressPackageStartupMessages({
  library(ggplot2)
  library(TwoSampleMR)
})

#' Create MR forest plot
#'
#' Displays effect estimates and confidence intervals for each MR method.
#'
#' @param mr_results data.frame. MR results
#' @param single_snp_results data.frame. Single SNP results (optional)
#' @param exposure_name Character. Exposure trait name
#' @param outcome_name Character. Outcome trait name
#' @return ggplot object
#' @export
create_forest_plot <- function(mr_results, single_snp_results = NULL,
                               exposure_name = NULL, outcome_name = NULL) {

  if (is.null(mr_results) || nrow(mr_results) == 0) {
    warning("No MR results available for forest plot")
    return(NULL)
  }

  # Try TwoSampleMR forest plot
  p <- tryCatch({
    if (!is.null(single_snp_results) && nrow(single_snp_results) > 0) {
      plots <- TwoSampleMR::mr_forest_plot(single_snp_results)
      if (length(plots) > 0) {
        p <- plots[[1]]
        p <- p + theme_minimal(base_size = 12)
        p
      } else {
        NULL
      }
    } else {
      NULL
    }
  }, error = function(e) {
    NULL
  })

  # Fallback to custom forest plot
  if (is.null(p)) {
    p <- create_method_forest_plot(mr_results, exposure_name, outcome_name)
  }

  p
}

#' Create forest plot comparing MR methods
#'
#' @param mr_results data.frame. MR results
#' @param exposure_name Character. Exposure name
#' @param outcome_name Character. Outcome name
#' @return ggplot object
#' @export
create_method_forest_plot <- function(mr_results, exposure_name = NULL,
                                      outcome_name = NULL) {

  if (is.null(mr_results) || nrow(mr_results) == 0) {
    return(NULL)
  }

  # Prepare data
  plot_data <- mr_results
  plot_data$ci_lower <- plot_data$b - 1.96 * plot_data$se
  plot_data$ci_upper <- plot_data$b + 1.96 * plot_data$se

  # Order by effect size
  plot_data$method <- factor(
    plot_data$method,
    levels = plot_data$method[order(plot_data$b)]
  )

  # Determine significance
  plot_data$significant <- plot_data$pval < 0.05

  # Create plot
  p <- ggplot(plot_data, aes(x = b, y = method)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(
      aes(xmin = ci_lower, xmax = ci_upper),
      height = 0.2,
      linewidth = 0.8
    ) +
    geom_point(
      aes(color = significant, shape = significant),
      size = 4
    ) +
    scale_color_manual(
      values = c("FALSE" = "grey50", "TRUE" = "darkred"),
      labels = c("p >= 0.05", "p < 0.05"),
      name = "Significance"
    ) +
    scale_shape_manual(
      values = c("FALSE" = 16, "TRUE" = 18),
      labels = c("p >= 0.05", "p < 0.05"),
      name = "Significance"
    ) +
    labs(
      x = "Effect estimate (95% CI)",
      y = "Method",
      title = "MR Method Comparison"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "bottom",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(face = "bold")
    )

  # Add subtitle if trait names provided
  if (!is.null(exposure_name) && !is.null(outcome_name)) {
    p <- p + labs(subtitle = sprintf("%s -> %s", exposure_name, outcome_name))
  }

  p
}

#' Create single SNP forest plot
#'
#' Shows effect estimates for each individual SNP.
#'
#' @param single_snp_results data.frame. Single SNP MR results
#' @param mr_results data.frame. Overall MR results
#' @return ggplot object
#' @export
create_single_snp_forest <- function(single_snp_results, mr_results = NULL) {

  if (is.null(single_snp_results) || nrow(single_snp_results) == 0) {
    return(NULL)
  }

  # Prepare data
  plot_data <- single_snp_results
  plot_data$ci_lower <- plot_data$b - 1.96 * plot_data$se
  plot_data$ci_upper <- plot_data$b + 1.96 * plot_data$se

  # Identify "All" row
  plot_data$is_all <- plot_data$SNP == "All"

  # Order by effect size, keeping "All" at bottom
  non_all <- plot_data[!plot_data$is_all, ]
  all_row <- plot_data[plot_data$is_all, ]

  non_all <- non_all[order(non_all$b), ]
  plot_data <- rbind(non_all, all_row)

  plot_data$SNP <- factor(plot_data$SNP, levels = plot_data$SNP)

  # Create plot
  p <- ggplot(plot_data, aes(x = b, y = SNP)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(
      aes(xmin = ci_lower, xmax = ci_upper),
      height = 0.2,
      linewidth = 0.5
    ) +
    geom_point(
      aes(color = is_all, size = is_all)
    ) +
    scale_color_manual(
      values = c("FALSE" = "black", "TRUE" = "red"),
      guide = "none"
    ) +
    scale_size_manual(
      values = c("FALSE" = 2, "TRUE" = 4),
      guide = "none"
    ) +
    labs(
      x = "Effect estimate (95% CI)",
      y = "SNP",
      title = "Single SNP MR Analysis"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 8)
    )

  # Highlight overall estimate
  if (nrow(all_row) > 0) {
    p <- p +
      geom_hline(
        yintercept = which(levels(plot_data$SNP) == "All"),
        linetype = "solid",
        color = "grey80"
      )
  }

  p
}

#' Format forest plot for publication
#'
#' @param p ggplot object
#' @param width Numeric. Figure width
#' @param height Numeric. Figure height
#' @return ggplot object
#' @export
format_forest_publication <- function(p, width = 8, height = 6) {

  p +
    theme(
      text = element_text(size = 11),
      plot.title = element_text(size = 14, face = "bold"),
      axis.title = element_text(size = 12),
      legend.text = element_text(size = 10),
      plot.margin = margin(10, 10, 10, 10)
    )
}

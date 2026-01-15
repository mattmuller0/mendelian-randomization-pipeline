#' Funnel Plot Module
#'
#' Creates funnel plots for assessing potential pleiotropy
#' through asymmetry detection.

suppressPackageStartupMessages({
  library(ggplot2)
  library(TwoSampleMR)
})

#' Create MR funnel plot
#'
#' Plots individual SNP MR estimates against their precision (1/SE).
#' Asymmetry may indicate directional pleiotropy.
#'
#' @param single_snp_results data.frame. Single SNP MR results
#' @param mr_results data.frame. Overall MR results
#' @param exposure_name Character. Exposure trait name
#' @param outcome_name Character. Outcome trait name
#' @return ggplot object
#' @export
create_funnel_plot <- function(single_snp_results, mr_results = NULL,
                               exposure_name = NULL, outcome_name = NULL) {

  if (is.null(single_snp_results) || nrow(single_snp_results) == 0) {
    warning("No single SNP results available for funnel plot")
    return(NULL)
  }

  # Try TwoSampleMR funnel plot
  p <- tryCatch({
    plots <- TwoSampleMR::mr_funnel_plot(single_snp_results)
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

  # Fallback to custom funnel plot
  if (is.null(p)) {
    p <- create_custom_funnel_plot(single_snp_results, mr_results,
                                   exposure_name, outcome_name)
  }

  p
}

#' Create custom funnel plot
#'
#' @param single_snp_results data.frame. Single SNP results
#' @param mr_results data.frame. Overall MR results
#' @param exposure_name Character. Exposure name
#' @param outcome_name Character. Outcome name
#' @return ggplot object
create_custom_funnel_plot <- function(single_snp_results, mr_results,
                                      exposure_name, outcome_name) {

  # Filter out "All" row and rows with missing SE
  plot_data <- single_snp_results[single_snp_results$SNP != "All", ]
  plot_data <- plot_data[!is.na(plot_data$se) & plot_data$se > 0, ]

  if (nrow(plot_data) == 0) {
    return(NULL)
  }

  # Calculate precision
  plot_data$precision <- 1 / plot_data$se

  # Get IVW estimate for reference line
  ivw_estimate <- NULL
  if (!is.null(mr_results)) {
    ivw_row <- mr_results[grepl("IVW|Inverse variance", mr_results$method), ]
    if (nrow(ivw_row) > 0) {
      ivw_estimate <- ivw_row$b[1]
    }
  }

  # Create plot
  p <- ggplot(plot_data, aes(x = b, y = precision)) +
    geom_point(size = 3, alpha = 0.7) +
    labs(
      x = "MR effect estimate",
      y = "Precision (1/SE)",
      title = "MR Funnel Plot"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank()
    )

  # Add reference line at IVW estimate
  if (!is.null(ivw_estimate)) {
    p <- p +
      geom_vline(
        xintercept = ivw_estimate,
        linetype = "dashed",
        color = "red",
        linewidth = 1
      ) +
      annotate(
        "text",
        x = ivw_estimate,
        y = max(plot_data$precision) * 1.05,
        label = "IVW",
        color = "red",
        size = 3.5,
        hjust = -0.1
      )
  }

  # Add null line
  p <- p +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey50")

  # Add subtitle
  if (!is.null(exposure_name) && !is.null(outcome_name)) {
    p <- p + labs(subtitle = sprintf("%s -> %s", exposure_name, outcome_name))
  }

  p
}

#' Create funnel plot with asymmetry test
#'
#' Includes Egger's regression line to visualize asymmetry.
#'
#' @param single_snp_results data.frame. Single SNP results
#' @param mr_results data.frame. MR results including Egger
#' @return ggplot object
#' @export
create_funnel_with_egger <- function(single_snp_results, mr_results) {

  # Get base funnel plot
  p <- create_funnel_plot(single_snp_results, mr_results)

  if (is.null(p)) {
    return(NULL)
  }

  # Get MR-Egger results
  egger_row <- mr_results[grepl("Egger", mr_results$method), ]

  if (nrow(egger_row) > 0) {
    egger_slope <- egger_row$b[1]

    p <- p +
      geom_vline(
        xintercept = egger_slope,
        linetype = "dashed",
        color = "blue",
        linewidth = 0.8
      ) +
      annotate(
        "text",
        x = egger_slope,
        y = Inf,
        label = "MR-Egger",
        color = "blue",
        size = 3,
        vjust = 2,
        hjust = -0.1
      )
  }

  p
}

#' Assess funnel plot asymmetry
#'
#' Tests for funnel plot asymmetry using Egger's test.
#'
#' @param single_snp_results data.frame. Single SNP results
#' @return List with asymmetry statistics
#' @export
assess_funnel_asymmetry <- function(single_snp_results) {

  plot_data <- single_snp_results[single_snp_results$SNP != "All", ]
  plot_data <- plot_data[!is.na(plot_data$se) & plot_data$se > 0, ]

  if (nrow(plot_data) < 3) {
    return(list(
      test_possible = FALSE,
      message = "Insufficient data points for asymmetry test"
    ))
  }

  # Calculate precision
  precision <- 1 / plot_data$se

  # Egger regression (effect vs precision)
  model <- tryCatch({
    lm(plot_data$b ~ precision)
  }, error = function(e) {
    NULL
  })

  if (is.null(model)) {
    return(list(
      test_possible = FALSE,
      message = "Regression failed"
    ))
  }

  # Extract results
  coef_summary <- summary(model)$coefficients

  list(
    test_possible = TRUE,
    intercept = coef_summary[1, 1],
    intercept_se = coef_summary[1, 2],
    intercept_p = coef_summary[1, 4],
    slope = coef_summary[2, 1],
    asymmetry_detected = coef_summary[1, 4] < 0.05,
    message = if (coef_summary[1, 4] < 0.05) {
      "Significant asymmetry detected (p < 0.05)"
    } else {
      "No significant asymmetry detected"
    }
  )
}

#' Create contour-enhanced funnel plot
#'
#' Adds significance contours to the funnel plot.
#'
#' @param single_snp_results data.frame. Single SNP results
#' @param mr_results data.frame. MR results
#' @return ggplot object
#' @export
create_contour_funnel <- function(single_snp_results, mr_results = NULL) {

  plot_data <- single_snp_results[single_snp_results$SNP != "All", ]
  plot_data <- plot_data[!is.na(plot_data$se) & plot_data$se > 0, ]

  if (nrow(plot_data) == 0) {
    return(NULL)
  }

  plot_data$precision <- 1 / plot_data$se

  # Get IVW estimate
  ivw_estimate <- 0
  if (!is.null(mr_results)) {
    ivw_row <- mr_results[grepl("IVW|Inverse variance", mr_results$method), ]
    if (nrow(ivw_row) > 0) {
      ivw_estimate <- ivw_row$b[1]
    }
  }

  # Create contour data
  se_range <- seq(min(plot_data$se), max(plot_data$se) * 1.5, length.out = 100)
  contour_data <- expand.grid(
    se = se_range,
    z = c(1.96, 2.58)  # 95% and 99% CI
  )
  contour_data$upper <- ivw_estimate + contour_data$z * contour_data$se
  contour_data$lower <- ivw_estimate - contour_data$z * contour_data$se
  contour_data$precision <- 1 / contour_data$se

  p <- ggplot(plot_data, aes(x = b, y = precision)) +
    # Add contour lines
    geom_line(
      data = contour_data,
      aes(x = upper, y = precision, group = z),
      linetype = "dashed",
      color = "grey70"
    ) +
    geom_line(
      data = contour_data,
      aes(x = lower, y = precision, group = z),
      linetype = "dashed",
      color = "grey70"
    ) +
    # Add points
    geom_point(size = 3, alpha = 0.7) +
    # Add reference line
    geom_vline(xintercept = ivw_estimate, color = "red", linewidth = 1) +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
    labs(
      x = "MR effect estimate",
      y = "Precision (1/SE)",
      title = "Contour-Enhanced Funnel Plot"
    ) +
    theme_minimal(base_size = 12)

  p
}

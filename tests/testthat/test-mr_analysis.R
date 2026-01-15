# Tests for MR analysis module

# Source the MR analysis module if TwoSampleMR is available
if (requireNamespace("TwoSampleMR", quietly = TRUE)) {
  tryCatch({
    source("R/analysis/mr_analysis.R")
  }, error = function(e) {
    # Module may already be loaded or path different in test context
  })
}

# Create mock harmonised data for testing
create_mock_harmonised_data <- function(n_snps = 10, seed = 123) {
  set.seed(seed)

  # Generate realistic MR data
  beta_exposure <- rnorm(n_snps, mean = 0.3, sd = 0.1)
  se_exposure <- abs(rnorm(n_snps, mean = 0.05, sd = 0.01))

  # Outcome effects with some causal relationship
  causal_effect <- 0.5
  beta_outcome <- causal_effect * beta_exposure + rnorm(n_snps, 0, 0.02)
  se_outcome <- abs(rnorm(n_snps, mean = 0.05, sd = 0.01))

  data.frame(
    SNP = paste0("rs", 1:n_snps),
    beta.exposure = beta_exposure,
    se.exposure = se_exposure,
    pval.exposure = 2 * pnorm(-abs(beta_exposure / se_exposure)),
    beta.outcome = beta_outcome,
    se.outcome = se_outcome,
    pval.outcome = 2 * pnorm(-abs(beta_outcome / se_outcome)),
    effect_allele.exposure = rep("A", n_snps),
    other_allele.exposure = rep("G", n_snps),
    effect_allele.outcome = rep("A", n_snps),
    other_allele.outcome = rep("G", n_snps),
    exposure = "test_exposure",
    outcome = "test_outcome",
    id.exposure = "test_exp",
    id.outcome = "test_out",
    mr_keep = TRUE,
    stringsAsFactors = FALSE
  )
}

test_that("run_mr returns results for valid data", {
  skip_if_not_installed("TwoSampleMR")

  mock_data <- create_mock_harmonised_data(n_snps = 10)

  results <- run_mr(mock_data, methods = c("mr_ivw", "mr_weighted_median"))

  expect_s3_class(results, "data.frame")
  expect_true(nrow(results) > 0)
  expect_true("b" %in% names(results))
  expect_true("se" %in% names(results))
  expect_true("pval" %in% names(results))
})

test_that("run_mr uses Wald ratio for single SNP", {
  skip_if_not_installed("TwoSampleMR")

  mock_data <- create_mock_harmonised_data(n_snps = 1)

  # Should not error, should use Wald ratio
  expect_warning(
    results <- run_mr(mock_data),
    "Fewer than 2 instruments"
  )

  if (!is.null(results) && nrow(results) > 0) {
    expect_true(any(grepl("Wald", results$method)))
  }
})

test_that("add_confidence_intervals adds CI columns", {
  skip_if_not_installed("TwoSampleMR")

  mr_results <- data.frame(
    method = "IVW",
    b = 0.5,
    se = 0.1,
    pval = 0.001
  )

  result <- add_confidence_intervals(mr_results)

  expect_true("ci_lower" %in% names(result))
  expect_true("ci_upper" %in% names(result))
  expect_equal(result$ci_lower, 0.5 - 1.96 * 0.1, tolerance = 1e-5)
  expect_equal(result$ci_upper, 0.5 + 1.96 * 0.1, tolerance = 1e-5)
})

test_that("get_mr_methods returns method names", {
  skip_if_not_installed("TwoSampleMR")

  methods <- get_mr_methods()

  expect_type(methods, "character")
  expect_true("mr_ivw" %in% methods)
  expect_true("mr_egger_regression" %in% methods)
  expect_true("mr_weighted_median" %in% methods)
})

test_that("interpret_mr_results provides interpretation", {
  skip_if_not_installed("TwoSampleMR")

  mr_results <- data.frame(
    method = c("Inverse variance weighted", "MR Egger"),
    b = c(0.5, 0.6),
    se = c(0.1, 0.15),
    pval = c(0.001, 0.01)
  )

  interpretation <- interpret_mr_results(mr_results)

  expect_type(interpretation, "character")
  expect_true(nchar(interpretation) > 0)
  expect_true(grepl("POSITIVE", interpretation))  # Positive effect
  expect_true(grepl("significant", interpretation))  # p < 0.05
})

test_that("interpret_mr_results handles negative effects", {
  skip_if_not_installed("TwoSampleMR")

  mr_results <- data.frame(
    method = "Inverse variance weighted",
    b = -0.3,
    se = 0.1,
    pval = 0.01
  )

  interpretation <- interpret_mr_results(mr_results)

  expect_true(grepl("NEGATIVE", interpretation))
})

test_that("interpret_mr_results handles non-significant results", {
  skip_if_not_installed("TwoSampleMR")

  mr_results <- data.frame(
    method = "Inverse variance weighted",
    b = 0.1,
    se = 0.2,
    pval = 0.5
  )

  interpretation <- interpret_mr_results(mr_results)

  expect_true(grepl("NOT statistically significant", interpretation))
})

test_that("calculate_mr_power returns valid power estimate", {
  skip_if_not_installed("TwoSampleMR")

  power <- calculate_mr_power(
    n_outcome = 10000,
    r2 = 0.05,
    alpha = 0.05,
    effect_size = 0.1
  )

  expect_true(power >= 0 && power <= 1)
})

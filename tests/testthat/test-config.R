# Tests for configuration module

test_that("get_default_config returns valid config", {
  config <- get_default_config()

  expect_type(config, "list")
  expect_true("instruments" %in% names(config))
  expect_true("ld_reference" %in% names(config))
  expect_true("analysis" %in% names(config))
  expect_true("output" %in% names(config))
})

test_that("default config has expected values", {
  config <- get_default_config()

  expect_equal(config$instruments$pval_threshold, 5e-8)
  expect_equal(config$instruments$clump_r2, 0.001)
  expect_equal(config$instruments$clump_kb, 10000)
  expect_equal(config$ld_reference$population, "EUR")
  expect_equal(config$harmonisation$action, 2)
})

test_that("validate_config passes for valid config", {
  config <- get_default_config()
  expect_silent(validate_config(config))
})

test_that("validate_config fails for invalid pval_threshold", {
  config <- get_default_config()
  config$instruments$pval_threshold <- 2  # Invalid: > 1

  expect_error(validate_config(config), "pval_threshold")
})

test_that("validate_config fails for invalid population", {
  config <- get_default_config()
  config$ld_reference$population <- "INVALID"

  expect_error(validate_config(config), "population")
})

test_that("merge_cli_config overrides values correctly", {
  config <- get_default_config()

  cli_args <- list(
    pval = 1e-6,
    clump_r2 = 0.01,
    pop = "EAS"
  )

  merged <- merge_cli_config(config, cli_args)

  expect_equal(merged$instruments$pval_threshold, 1e-6)
  expect_equal(merged$instruments$clump_r2, 0.01)
  expect_equal(merged$ld_reference$population, "EAS")
})

test_that("merge_cli_config sets source to local when local_ld provided", {
  config <- get_default_config()

  cli_args <- list(
    local_ld = "/path/to/ld/reference"
  )

  merged <- merge_cli_config(config, cli_args)

  expect_equal(merged$ld_reference$source, "local")
  expect_equal(merged$ld_reference$local_path, "/path/to/ld/reference")
})

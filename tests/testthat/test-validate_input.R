# Tests for input validation module

test_that("validate_gwas_data passes for valid exposure data", {
  valid_data <- data.frame(
    SNP = c("rs1", "rs2", "rs3"),
    beta.exposure = c(0.1, 0.2, 0.3),
    se.exposure = c(0.01, 0.02, 0.03),
    pval.exposure = c(1e-8, 1e-9, 1e-10),
    effect_allele.exposure = c("A", "G", "T"),
    other_allele.exposure = c("G", "A", "C")
  )

  result <- validate_gwas_data(valid_data, type = "exposure")

  expect_true(result$valid)
  expect_equal(length(result$errors), 0)
})

test_that("validate_gwas_data fails for missing columns", {
  invalid_data <- data.frame(
    SNP = c("rs1", "rs2"),
    beta.exposure = c(0.1, 0.2)
    # Missing other required columns
  )

  result <- validate_gwas_data(invalid_data, type = "exposure")

  expect_false(result$valid)
  expect_true(length(result$errors) > 0)
  expect_true(any(grepl("Missing required columns", result$errors)))
})

test_that("validate_gwas_data detects insufficient variants", {
  small_data <- data.frame(
    SNP = character(0),
    beta.exposure = numeric(0),
    se.exposure = numeric(0),
    pval.exposure = numeric(0),
    effect_allele.exposure = character(0),
    other_allele.exposure = character(0)
  )

  result <- validate_gwas_data(small_data, type = "exposure", min_variants = 1)

  expect_false(result$valid)
  expect_true(any(grepl("Insufficient variants", result$errors)))
})

test_that("validate_gwas_data detects invalid p-values", {
  data_with_invalid_pval <- data.frame(
    SNP = c("rs1", "rs2"),
    beta.exposure = c(0.1, 0.2),
    se.exposure = c(0.01, 0.02),
    pval.exposure = c(-0.1, 1.5),  # Invalid p-values
    effect_allele.exposure = c("A", "G"),
    other_allele.exposure = c("G", "A")
  )

  result <- validate_gwas_data(data_with_invalid_pval, type = "exposure")

  expect_false(result$valid)
  expect_true(any(grepl("p-values outside", result$errors)))
})

test_that("validate_gwas_data warns about missing values", {
  data_with_na <- data.frame(
    SNP = c("rs1", "rs2", "rs3"),
    beta.exposure = c(0.1, NA, 0.3),
    se.exposure = c(0.01, 0.02, 0.03),
    pval.exposure = c(1e-8, 1e-9, 1e-10),
    effect_allele.exposure = c("A", "G", "T"),
    other_allele.exposure = c("G", "A", "C")
  )

  result <- validate_gwas_data(data_with_na, type = "exposure")

  expect_true(length(result$warnings) > 0)
  expect_true(any(grepl("missing effect sizes", result$warnings)))
})

test_that("validate_gwas_data detects duplicate SNPs", {
  data_with_dups <- data.frame(
    SNP = c("rs1", "rs1", "rs2"),  # Duplicate rs1
    beta.exposure = c(0.1, 0.2, 0.3),
    se.exposure = c(0.01, 0.02, 0.03),
    pval.exposure = c(1e-8, 1e-9, 1e-10),
    effect_allele.exposure = c("A", "G", "T"),
    other_allele.exposure = c("G", "A", "C")
  )

  result <- validate_gwas_data(data_with_dups, type = "exposure")

  expect_true(any(grepl("duplicate", result$warnings)))
  expect_equal(result$stats$n_duplicates, 1)
})

test_that("validate_harmonised_data passes for valid data", {
  valid_harmonised <- data.frame(
    SNP = c("rs1", "rs2", "rs3"),
    beta.exposure = c(0.1, 0.2, 0.3),
    se.exposure = c(0.01, 0.02, 0.03),
    beta.outcome = c(0.05, 0.1, 0.15),
    se.outcome = c(0.02, 0.03, 0.04),
    effect_allele.exposure = c("A", "G", "T"),
    other_allele.exposure = c("G", "A", "C"),
    effect_allele.outcome = c("A", "G", "T"),
    other_allele.outcome = c("G", "A", "C"),
    mr_keep = c(TRUE, TRUE, TRUE)
  )

  result <- validate_harmonised_data(valid_harmonised, min_instruments = 3)

  expect_true(result$valid)
})

test_that("validate_harmonised_data fails with insufficient instruments", {
  small_harmonised <- data.frame(
    SNP = c("rs1", "rs2"),
    beta.exposure = c(0.1, 0.2),
    se.exposure = c(0.01, 0.02),
    beta.outcome = c(0.05, 0.1),
    se.outcome = c(0.02, 0.03),
    effect_allele.exposure = c("A", "G"),
    other_allele.exposure = c("G", "A"),
    effect_allele.outcome = c("A", "G"),
    other_allele.outcome = c("G", "A"),
    mr_keep = c(TRUE, TRUE)
  )

  result <- validate_harmonised_data(small_harmonised, min_instruments = 3)

  expect_false(result$valid)
  expect_true(any(grepl("Insufficient instruments", result$errors)))
})

test_that("validate_harmonised_data accounts for mr_keep column", {
  harmonised_with_excluded <- data.frame(
    SNP = c("rs1", "rs2", "rs3", "rs4"),
    beta.exposure = c(0.1, 0.2, 0.3, 0.4),
    se.exposure = c(0.01, 0.02, 0.03, 0.04),
    beta.outcome = c(0.05, 0.1, 0.15, 0.2),
    se.outcome = c(0.02, 0.03, 0.04, 0.05),
    effect_allele.exposure = c("A", "G", "T", "C"),
    other_allele.exposure = c("G", "A", "C", "T"),
    effect_allele.outcome = c("A", "G", "T", "C"),
    other_allele.outcome = c("G", "A", "C", "T"),
    mr_keep = c(TRUE, TRUE, FALSE, FALSE)  # Only 2 kept
  )

  result <- validate_harmonised_data(harmonised_with_excluded, min_instruments = 3)

  expect_false(result$valid)
  expect_equal(result$stats$n_included, 2)
  expect_equal(result$stats$n_excluded, 2)
})

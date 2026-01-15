# Tests for helper utilities

test_that("calculate_f_statistic computes correctly", {
  beta <- c(0.5, 0.3, 0.2)
  se <- c(0.1, 0.05, 0.04)

  f_stats <- calculate_f_statistic(beta, se)

  expect_equal(f_stats[1], 25)  # 0.5^2 / 0.1^2
  expect_equal(f_stats[2], 36)  # 0.3^2 / 0.05^2
  expect_equal(f_stats[3], 25)  # 0.2^2 / 0.04^2
})

test_that("is_palindromic identifies palindromic SNPs", {
  ref <- c("A", "C", "G", "T", "A", "C")
  alt <- c("T", "G", "C", "A", "G", "A")

  result <- is_palindromic(ref, alt)

  expect_equal(result, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE))
})

test_that("lp_to_pval converts correctly", {
  lp <- c(8, 10, 5)
  pval <- lp_to_pval(lp)

  expect_equal(pval[1], 1e-8)
  expect_equal(pval[2], 1e-10)
  expect_equal(pval[3], 1e-5)
})

test_that("pval_to_lp converts correctly", {
  pval <- c(1e-8, 0.05, 1e-100)
  lp <- pval_to_lp(pval)

  expect_equal(lp[1], 8)
  expect_equal(lp[2], -log10(0.05))
  expect_equal(lp[3], 100)
})

test_that("normalize_chr removes chr prefix", {
  chr <- c("chr1", "chr22", "chrX", "1", "22")
  result <- normalize_chr(chr)

  expect_equal(result, c("1", "22", "X", "1", "22"))
})

test_that("add_chr_prefix adds prefix correctly", {
  chr <- c("1", "22", "X", "chr1", "chrY")
  result <- add_chr_prefix(chr)

  expect_equal(result, c("chr1", "chr22", "chrX", "chr1", "chrY"))
})

test_that("calculate_ci returns correct bounds", {
  ci <- calculate_ci(estimate = 0.5, se = 0.1)

  expect_equal(names(ci), c("lower", "upper"))
  expect_equal(unname(ci["lower"]), 0.5 - 1.96 * 0.1, tolerance = 1e-5)
  expect_equal(unname(ci["upper"]), 0.5 + 1.96 * 0.1, tolerance = 1e-5)
})

test_that("format_pval formats correctly", {
  expect_equal(format_pval(0.05), "0.050")
  expect_match(format_pval(1e-10), "e")  # Scientific notation
  expect_equal(format_pval(0.5), "0.500")
})

test_that("merge_lists combines nested lists", {
  base <- list(
    a = 1,
    b = list(x = 10, y = 20)
  )

  override <- list(
    a = 2,
    b = list(y = 30),
    c = 3
  )

  result <- merge_lists(base, override)

  expect_equal(result$a, 2)
  expect_equal(result$b$x, 10)
  expect_equal(result$b$y, 30)
  expect_equal(result$c, 3)
})

test_that("coalesce returns first non-NULL value", {
  expect_equal(coalesce(NULL, 1, 2), 1)
  expect_equal(coalesce(NULL, NULL, "a"), "a")
  expect_null(coalesce(NULL, NULL))
  expect_equal(coalesce(5, 10), 5)
})

test_that("validate_columns catches missing columns", {
  df <- data.frame(a = 1, b = 2)

  expect_silent(validate_columns(df, c("a", "b")))
  expect_error(validate_columns(df, c("a", "c")), "Missing required columns")
})

test_that("round_df rounds numeric columns", {
  df <- data.frame(
    name = c("a", "b"),
    value = c(0.123456, 0.654321),
    count = c(1L, 2L)
  )

  result <- round_df(df, digits = 2)

  expect_equal(result$value, c(0.12, 0.65))
  expect_equal(result$count, c(1L, 2L))  # Integer unchanged
  expect_equal(result$name, c("a", "b"))  # Character unchanged
})

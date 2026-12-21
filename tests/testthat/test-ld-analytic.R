# Tests for the Tier 1 (analytic) LD functions.
# The reference tables were worked out from the formulas of Waples (2026)
# before the functions were written. They are approximations, not published
# results. Each cell is compared after rounding to the two decimals of the
# reference tables. The tests therefore check that the formulas are coded
# correctly, not that the approximations are accurate.

sizes <- c(30, 50, 100, 200)

test_that("expected r-squared is drift plus sampling noise", {
  expect_equal(ld_expected_r2(500, 50), 1 / 1500 + 1 / 49)
  expect_equal(ld_expected_r2(Inf, 50), 1 / 49)
  expect_equal(ld_expected_r2(c(100, 500), 50), 1 / c(300, 1500) + 1 / 49)
})

test_that("variance of 1/Ne follows Waples (2026)", {
  e <- 1 / 1500 + 1 / 49
  expect_equal(ld_inv_ne_var(500, 50, 12000), 18 * e^2 / 12000)
  # Twice the locus pairs halves the variance.
  expect_equal(ld_inv_ne_var(500, 50, 24000), ld_inv_ne_var(500, 50, 12000) / 2)
})

test_that("coefficients of variation match the reference values", {
  ne <- c(250, 600, 1000)
  cv <- sqrt(ld_inv_ne_var(ne, 50, 12000)) * ne
  expect_equal(round(cv, 2), c(0.21, 0.49, 0.80))
})

test_that("correct-side probabilities reproduce the reference table", {
  reference <- rbind(
    c(0.93, 0.99, 1.00, 1.00),
    c(0.64, 0.73, 0.88, 0.99),
    c(0.60, 0.66, 0.79, 0.94),
    c(0.77, 0.89, 0.99, 1.00)
  )
  true_ne <- c(250, 400, 600, 1000)
  for (i in seq_along(true_ne)) {
    expect_equal(
      round(ld_prob_correct_side(true_ne[i], sizes, n_pairs = 12000), 2),
      reference[i, ],
      label = paste("true Ne", true_ne[i])
    )
  }
})

test_that("decline power reproduces the reference table", {
  reference <- list(
    list(n = 12000, ne1 = 100,  decline = 0.25, p = c(0.48, 0.80, 1.00, 1.00)),
    list(n = 12000, ne1 = 100,  decline = 0.50, p = c(1.00, 1.00, 1.00, 1.00)),
    list(n = 12000, ne1 = 500,  decline = 0.25, p = c(0.10, 0.14, 0.30, 0.67)),
    list(n = 12000, ne1 = 500,  decline = 0.50, p = c(0.27, 0.52, 0.95, 1.00)),
    list(n = 12000, ne1 = 1000, decline = 0.25, p = c(0.07, 0.09, 0.14, 0.30)),
    list(n = 12000, ne1 = 1000, decline = 0.50, p = c(0.13, 0.22, 0.53, 0.95)),
    list(n = 12000, ne1 = 5000, decline = 0.50, p = c(0.06, 0.07, 0.10, 0.18)),
    list(n = 50000, ne1 = 500,  decline = 0.25, p = c(0.17, 0.32, 0.74, 1.00)),
    list(n = 50000, ne1 = 1000, decline = 0.50, p = c(0.28, 0.55, 0.97, 1.00)),
    list(n = 50000, ne1 = 5000, decline = 0.50, p = c(0.08, 0.10, 0.18, 0.42))
  )
  for (r in reference) {
    expect_equal(
      round(ld_decline_power(r$ne1, r$decline, sizes, n_pairs = r$n), 2),
      r$p,
      label = sprintf("n_pairs %d, Ne1 %d, decline %.2f", r$n, r$ne1, r$decline)
    )
  }
})

test_that("power behaves sensibly", {
  # With no decline, the test rejects at exactly its significance level.
  expect_equal(ld_decline_power(500, 0, 50, 12000), 0.05)
  expect_equal(ld_decline_power(500, 0, 50, 12000, alpha = 0.1), 0.1)
  # More decline, more individuals or more locus pairs all raise power.
  expect_true(all(diff(ld_decline_power(500, c(0.1, 0.25, 0.5), 50, 12000)) > 0))
  expect_true(all(diff(ld_decline_power(500, 0.25, sizes, 12000)) > 0))
  expect_gt(ld_decline_power(500, 0.25, 50, 50000), ld_decline_power(500, 0.25, 50, 12000))
  # A different design in the second round is used when given.
  expect_false(isTRUE(all.equal(
    ld_decline_power(500, 0.25, 50, 12000, s2 = 200),
    ld_decline_power(500, 0.25, 50, 12000)
  )))
})

test_that("correct-side probability is undefined at the threshold itself", {
  p <- ld_prob_correct_side(c(400, 500, 600), 50, 12000)
  expect_true(is.na(p[2]))
  expect_false(anyNA(p[-2]))
  expect_true(is.na(ld_prob_correct_side(50, 50, 12000, threshold = 50)))
})

test_that("linkage bias factor follows Waples, Larson and Waples (2016)", {
  expect_equal(linkage_bias_factor(4), 0.098 + 0.219 * log(4))
  expect_equal(round(1 - linkage_bias_factor(c(4, 13)), 2), c(0.60, 0.34))
  expect_warning(linkage_bias_factor(1), "2 to 64 chromosomes")
  expect_warning(linkage_bias_factor(100), "2 to 64 chromosomes")
  expect_error(linkage_bias_factor(0), "at least 1")
})

test_that("bad inputs give clear errors", {
  expect_error(ld_expected_r2(0, 50), "`ne` must be greater than 0")
  expect_error(ld_expected_r2(500, 1), "`s` \\(individuals sampled\\)")
  expect_error(ld_expected_r2(NA, 50), "without missing values")
  expect_error(ld_inv_ne_var(500, 50, Inf), "`n_pairs` must be greater than 0 and finite")
  expect_error(ld_prob_correct_side(500, 50, 12000, threshold = -1), "`threshold`")
  expect_error(ld_decline_power(500, 1, 50, 12000), "`decline` must be in \\[0, 1\\)")
  expect_error(ld_decline_power(500, 0.5, 50, 12000, alpha = 0.6), "`alpha`")
  expect_error(ld_expected_r2(c(100, 200, 300), c(50, 100)), "common length")
})

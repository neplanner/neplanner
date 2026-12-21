# Tests for the Tier 1 (analytic) temporal functions and the combination with
# LD. The expected values follow from the formulas on the help pages.

test_that("expected F is drift plus sampling noise (plan II)", {
  expect_equal(temporal_expected_f(500, t = 1, s0 = 50), 1 / 1000 + 1 / 50)
  expect_equal(temporal_expected_f(500, t = 1, s0 = 50, st = 100),
               1 / 1000 + 1 / 100 + 1 / 200)
  expect_equal(temporal_expected_f(Inf, t = 3, s0 = 50), 1 / 50)
})

test_that("plan I subtracts 1/N and needs the census size", {
  expect_equal(temporal_expected_f(500, 1, 50, plan = "I", n_census = 1000),
               1 / 1000 + 1 / 50 - 1 / 1000)
  expect_error(temporal_expected_f(500, 1, 50, plan = "I"), "needs `n_census`")
})

test_that("drift matches sampling noise after 2 Ne / S generations", {
  # 20 generations at Ne = 500 and S = 50; 4 generations at Ne = 100.
  for (case in list(c(ne = 500, s = 50, t = 20), c(ne = 100, s = 50, t = 4))) {
    drift <- temporal_expected_f(case[["ne"]], case[["t"]], case[["s"]]) -
      temporal_expected_f(Inf, case[["t"]], case[["s"]])
    expect_equal(drift, 1 / case[["s"]])
  }
})

test_that("variance of 1/Ne follows Waples (2026)", {
  ef <- 1 / 1000 + 1 / 50
  expect_equal(temporal_inv_ne_var(500, t = 1, s0 = 50, n_alleles = 1000),
               8 * ef^2 / 1000)
  # Longer intervals give more precise estimates of 1/Ne.
  v <- temporal_inv_ne_var(500, t = c(1, 5, 10), s0 = 50, n_alleles = 1000)
  expect_true(all(diff(v) < 0))
})

test_that("combining estimates never loses precision", {
  expect_equal(combined_inv_ne_var(2, 2), 1)
  expect_equal(combined_inv_ne_var(1, Inf), 1)
  v1 <- ld_inv_ne_var(200, 50, 12000)
  v2 <- temporal_inv_ne_var(200, 1, 50, n_alleles = 5000)
  v12 <- combined_inv_ne_var(v1, v2)
  expect_lt(v12, min(v1, v2))
})

test_that("bad inputs give clear errors", {
  expect_error(temporal_expected_f(500, t = 0, s0 = 50), "`t` must be greater than 0")
  expect_error(temporal_expected_f(500, t = 1, s0 = 1), "`s0` \\(individuals sampled\\)")
  expect_error(temporal_expected_f(500, t = 1, s0 = 50, plan = "III"), "should be one of")
  expect_error(temporal_inv_ne_var(500, 1, 50, n_alleles = 0), "`n_alleles`")
  expect_error(combined_inv_ne_var(-1, 2), "`var1`")
  expect_error(combined_inv_ne_var(c(1, 2, 3), c(1, 2)), "common length")
})

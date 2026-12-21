# Tests for the native LD estimator, ld_ne().
# The fixtures are two of the 20 reference data sets simulated for this
# project (1,000 SNPs each; 25 individuals; D01 complete, D08 with 20% missing
# genotypes). "job3" in their file names is the label of the batch of
# simulations they came from. The expected values are the printed output of
# NeEstimator 2.x (built from its commit 23f3926) for them, compared at its
# printed precision. All 20 data sets were checked in the same way during
# development (see ?ld_ne, "Agreement with NeEstimator").

read_fixture <- function(name) {
  as.matrix(utils::read.csv(test_path("fixtures", name), row.names = 1))
}

# NeEstimator's printed values: comparisons, harmonic S, r2, E(r2), Ne,
# parametric limits, jackknife limits.
reference <- list(
  D01 = data.frame(
    setting = c("0.05", "0.02", "0.01", "0+", "no singletons"),
    comparisons = c(401856, 444153, 444153, 444153, 430128),
    s_harmonic = 25.0,
    r2 = c(0.049688, 0.049459, 0.049459, 0.049459, 0.049612),
    r2_expected = 0.045184,
    ne = c(66.7, 70.3, 70.3, 70.3, 67.8),
    param_lower = c(63.5, 67.0, 67.0, 67.0, 64.7),
    param_upper = c(70.1, 73.9, 73.9, 73.9, 71.3),
    jack_lower = c(48.3, 51.4, 51.4, 51.4, 49.5),
    jack_upper = c(103.3, 107.3, 107.3, 107.3, 103.9),
    stringsAsFactors = FALSE
  ),
  D08 = data.frame(
    setting = c("0.05", "0.02", "0.01", "0+", "no singletons"),
    comparisons = c(457830, 488154, 488154, 488154, 461286),
    s_harmonic = 15.9,
    r2 = c(0.075109, 0.075105, 0.075105, 0.075105, 0.074953),
    r2_expected = c(0.072990, 0.073141, 0.073141, 0.073141, 0.072884),
    ne = c(143.6, 155.1, 155.1, 155.1, 147.2),
    param_lower = c(125.1, 134.4, 134.4, 134.4, 127.9),
    param_upper = c(168.2, 183.1, 183.1, 183.1, 172.9),
    jack_lower = c(86.3, 92.7, 92.7, 92.7, 87.3),
    jack_upper = c(394.2, 440.2, 440.2, 440.2, 428.1),
    stringsAsFactors = FALSE
  )
)

expect_matches_neestimator <- function(res, ref, jackknife_tolerance = NULL) {
  res <- res[match(ref$setting, res$setting), ]
  expect_equal(res$comparisons, ref$comparisons)
  expect_equal(round(res$s_harmonic, 1), ref$s_harmonic)
  # r2 and E(r2) are printed to 6 decimals; NeEstimator's single-precision
  # arithmetic adds differences of up to about 1e-6.
  expect_lt(max(abs(res$r2 - ref$r2)), 1.5e-6)
  expect_lt(max(abs(res$r2_expected - ref$r2_expected)), 1.5e-6)
  expect_equal(round(res$ne, 1), ref$ne)
  expect_equal(round(res$param_lower, 1), ref$param_lower)
  expect_equal(round(res$param_upper, 1), ref$param_upper)
  if (!is.null(jackknife_tolerance)) {
    expect_lt(max(abs(res$jack_lower / ref$jack_lower - 1)), jackknife_tolerance)
    expect_lt(max(abs(res$jack_upper / ref$jack_upper - 1)), jackknife_tolerance)
  }
}

test_that("complete data reproduce NeEstimator's point estimates and parametric limits", {
  res <- ld_ne(read_fixture("job3_D01.csv"), pcrit = c(0.05, 0.02, 0.01, 0),
               no_singletons = TRUE, jackknife = FALSE)
  expect_matches_neestimator(res, reference$D01)
})

test_that("missing data reproduce NeEstimator's point estimates and parametric limits", {
  res <- ld_ne(read_fixture("job3_D08.csv"), pcrit = c(0.05, 0.02, 0.01, 0),
               no_singletons = TRUE, jackknife = FALSE)
  expect_matches_neestimator(res, reference$D08)
})

test_that("jackknife limits match NeEstimator", {
  skip_on_cran()
  res1 <- ld_ne(read_fixture("job3_D01.csv"), pcrit = c(0.05, 0.02, 0.01, 0),
                no_singletons = TRUE)
  # Complete data: equal at the printed precision.
  expect_equal(round(res1$jack_lower[match(reference$D01$setting, res1$setting)], 1),
               reference$D01$jack_lower)
  expect_equal(round(res1$jack_upper[match(reference$D01$setting, res1$setting)], 1),
               reference$D01$jack_upper)
  # Missing data: NeEstimator's leave-one-out rule is not published. The rule
  # used here was chosen to reproduce its output on the reference data sets,
  # this one included, and matches its printed limits within about 0.1% here
  # (0.2% allowed).
  res8 <- ld_ne(read_fixture("job3_D08.csv"), pcrit = c(0.05, 0.02, 0.01, 0),
                no_singletons = TRUE)
  expect_matches_neestimator(res8, reference$D08, jackknife_tolerance = 0.002)
})

test_that("the fast jackknife routes give the leave-one-out values by definition", {
  # Data made to hit the special cases: identical and complementary loci
  # (r2 at its cap), a locus heterozygous in everyone (no variance), and a
  # locus whose variance comes from one individual.
  set.seed(7)
  g <- matrix(rbinom(30 * 90, 2, rep(runif(90, 0.05, 0.95), each = 30)), 30)
  g[, 2] <- g[, 1]
  g[, 3] <- 2 - g[, 1]
  g[, 5] <- g[, 4]
  g[1, 5] <- (g[1, 4] + 1) %% 3
  g[, 6] <- 1
  g[, 7] <- 0
  g[3, 7] <- 1
  gm <- g
  gm[sample(length(gm), round(0.2 * length(gm)))] <- NA
  settings <- ld_settings(c(0.05, 0), no_singletons = TRUE)
  for (chromosome in list(NULL, rep(1:3, each = 30))) {
    lok <- ld_locus_ok(g, settings)
    ref <- ld_loo_theta_reference(g, settings, chromosome, 32L, lok)
    fast <- ld_complete_pass(g, settings, chromosome, 32L, lok, jackknife = TRUE)
    expect_equal(fast$theta, ref, tolerance = 1e-10)
    expect_equal(ld_loo_theta(g, settings, chromosome, lok), ref, tolerance = 1e-10)
    tot <- ld_pair_totals(g, settings, chromosome, 32L, locus_ok = lok)
    for (k in seq_along(settings)) {
      expect_equal(fast$totals[[k]]$count, tot[[k]]$count)
      expect_equal(fast$totals[[k]]$r2sum, tot[[k]]$r2sum, tolerance = 1e-10)
    }
    lok_m <- ld_locus_ok(gm, settings)
    expect_equal(ld_loo_theta(gm, settings, chromosome, lok_m),
                 ld_loo_theta_reference(gm, settings, chromosome, 32L, lok_m), tolerance = 1e-10)
  }
})

test_that("the complete-data route works when no pair can reach the cap", {
  set.seed(9)
  g <- matrix(rbinom(50 * 60, 2, rep(runif(60, 0.3, 0.7), each = 50)), 50)
  settings <- ld_settings(0.05, FALSE)
  lok <- ld_locus_ok(g, settings)
  fast <- ld_complete_pass(g, settings, NULL, 16L, lok, jackknife = TRUE)
  expect_equal(fast$theta, ld_loo_theta_reference(g, settings, NULL, 16L, lok), tolerance = 1e-10)
})

test_that("the complete-data route hands over to the general one when its guards fail", {
  set.seed(8)
  g <- matrix(rbinom(20 * 40, 2, 0.5), 20)
  g[, 2] <- g[, 1]
  settings <- ld_settings(0.05, FALSE)
  lok <- ld_locus_ok(g, settings)
  expect_null(ld_complete_pass(g, settings, NULL, 16L, lok, TRUE, max_candidates = 0)$theta)
  expect_equal(ld_ne(g)$jack_df, {
    fits <- lapply(ld_pair_totals(g, settings, NULL, 16L, locus_ok = lok), ld_combine)
    ld_jackknife_ci(ld_loo_theta_reference(g, settings, NULL, 16L, lok), fits, 0.95)[, 3]
  }, tolerance = 1e-8)
})

test_that("results record the package version and settings", {
  res <- ld_ne(read_fixture("job3_D01.csv"), jackknife = FALSE)
  expect_identical(attr(res, "neplanner_version"), unname(getNamespaceVersion("neplanner")))
  expect_identical(attr(res, "settings")$pcrit, 0.05)
  expect_false(attr(res, "settings")$between_chromosomes_only)
})

test_that("the chromosome option keeps only pairs on different chromosomes", {
  g <- read_fixture("job3_D01.csv")[, 1:60]
  all_pairs <- ld_ne(g, jackknife = FALSE)
  own <- ld_ne(g, chromosome = seq_len(ncol(g)), jackknife = FALSE)
  expect_equal(own$r2, all_pairs$r2)
  expect_equal(own$comparisons, all_pairs$comparisons)
  two <- ld_ne(g, chromosome = rep(1:2, each = 30), jackknife = FALSE)
  kept <- sum(apply(g[, 1:30], 2, function(x) min(mean(x), 2 - mean(x)) / 2 >= 0.05)) *
    sum(apply(g[, 31:60], 2, function(x) min(mean(x), 2 - mean(x)) / 2 >= 0.05))
  expect_equal(two$comparisons, kept)
})

test_that("an estimate with r2 at or below its expectation is infinite", {
  set.seed(3)
  g <- matrix(rbinom(100 * 300, 2, 0.5), nrow = 100)
  res <- ld_ne(g, jackknife = FALSE)
  if (res$r2 <= res$r2_expected) expect_identical(res$ne, Inf) else expect_true(res$ne > 0)
})

test_that("bad input is rejected with a clear message", {
  g <- matrix(c(0, 1, 2, 1), 2)
  expect_error(ld_ne(matrix(c(0, 1, 3, 1), 2)), "only 0, 1, 2 and NA")
  expect_error(ld_ne(matrix(c(0, 1), 1)), "at least 2 individuals and 2 loci")
  expect_error(ld_ne(g, pcrit = 0.5), "below 0.5")
  expect_error(ld_ne(g, chromosome = 1), "one non-missing entry per locus")
  expect_error(ld_ne(g, level = 1), "level")
  expect_error(ld_ne(g, no_singletons = NA), "TRUE or FALSE")
  expect_error(ld_ne("a"), "numeric matrix")
})

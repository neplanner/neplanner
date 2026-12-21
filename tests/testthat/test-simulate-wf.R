# Tests of simulate_wf(), the native Wright-Fisher simulator. Seeds are fixed,
# so the tests are deterministic; the tolerances are a few standard errors
# wide.

mean_offdiag_r <- function(g) {
  r <- stats::cor(g)
  mean(r[upper.tri(r)])
}

test_that("simulate_wf() returns samples of the right shape, codes and records", {
  set.seed(1)
  sim <- simulate_wf(pop_size = 30, generations = 3, n_loci = 40, sample_size = 10,
                     n_samples = 2, sample_at = c(0, 3))
  expect_s3_class(sim, "neplanner_simulation")
  expect_length(sim$samples, 4)
  expect_identical(sim$samples_info$generation, c(0L, 0L, 3L, 3L))
  expect_identical(sim$samples_info$sample, c(1L, 2L, 1L, 2L))
  for (g in sim$samples) {
    expect_identical(dim(g), c(10L, 40L))
    expect_true(all(g %in% 0:2))
  }
  expect_length(sim$start_frequencies, 40)
  expect_identical(attr(sim, "neplanner_version"), as.character(utils::packageVersion("neplanner")))
  expect_identical(attr(sim, "settings")$start, "neutral")
  expect_identical(attr(sim, "settings")$pop_size, rep(30L, 4))
  expect_output(print(sim), "native Wright-Fisher simulation")
})

test_that("set.seed() makes a run reproducible", {
  run <- function(seed) {
    set.seed(seed)
    simulate_wf(pop_size = 25, generations = 5, n_loci = 30, sample_size = 8,
                sample_at = c(2, 5), sample_from = "offspring", track = TRUE)
  }
  expect_identical(run(42), run(42))
  expect_false(identical(run(42)$samples, run(43)$samples))
})

test_that("a census at generation 0 returns the genotypes start unchanged", {
  set.seed(2)
  g0 <- matrix(sample(0:2, 20 * 15, replace = TRUE), 20, 15)
  sim <- simulate_wf(pop_size = 20, generations = 0, n_loci = 15, sample_size = 20,
                     start = "genotypes", start_genotypes = g0, sample_at = 0)
  rows <- function(m) sort(apply(m, 1, paste, collapse = ""))
  expect_identical(rows(sim$samples[[1]]), rows(g0))
  expect_equal(sim$start_frequencies, colMeans(g0) / 2)
})

test_that("the neutral start places exactly the drawn counts, within min_maf", {
  set.seed(3)
  sim <- simulate_wf(pop_size = 50, generations = 0, n_loci = 2000, sample_size = 50,
                     sample_at = 0, min_maf = 0.05)
  counts <- sim$start_frequencies * 100
  expect_equal(counts, round(counts))
  expect_true(all(pmin(counts, 100 - counts) >= 5))
  expect_equal(colMeans(sim$samples[[1]]) / 2, sim$start_frequencies)
  i <- 5:95
  expect_equal(mean(counts), sum(i / i) / sum(1 / i), tolerance = 0.05)
})

test_that("the uniform and frequencies starts draw copies at the given frequencies", {
  set.seed(4)
  sim <- simulate_wf(pop_size = 200, generations = 0, n_loci = 500, sample_size = 10,
                     start = "uniform", start_range = c(0.2, 0.4), sample_at = 0)
  expect_equal(mean(sim$start_frequencies), 0.3, tolerance = 0.03)
  p <- rep(c(0, 1, 0.5), length.out = 30)
  sim <- simulate_wf(pop_size = 100, generations = 0, n_loci = 30, sample_size = 10,
                     start = "frequencies", start_frequencies = p, sample_at = 0)
  expect_identical(sim$start_frequencies[p == 0], rep(0, 10))
  expect_identical(sim$start_frequencies[p == 1], rep(1, 10))
})

test_that("one generation of drift has variance p(1 - p)/(2N)", {
  set.seed(5)
  n <- 50
  sim <- simulate_wf(pop_size = n, generations = 1, n_loci = 20000, sample_size = n,
                     start = "frequencies", start_frequencies = rep(0.5, 20000), sample_at = 1)
  p0 <- sim$start_frequencies
  p1 <- colMeans(sim$samples[[1]]) / 2
  expect_equal(mean((p1 - p0)^2), mean(p0 * (1 - p0)) / (2 * n), tolerance = 0.05)
})

test_that("free recombination halves the disequilibrium between loci each generation", {
  set.seed(6)
  n <- 4000
  g0 <- matrix(rep(c(0L, 2L), each = n / 2), n, 12)
  sim <- simulate_wf(pop_size = n, generations = 3, n_loci = 12, sample_size = n,
                     start = "genotypes", start_genotypes = g0, sample_at = 1:3)
  r <- vapply(sim$samples, mean_offdiag_r, numeric(1))
  # Generation 1 copies come from homozygous parents, so they keep the start's
  # complete disequilibrium; recombination in generation 1's heterozygotes then
  # halves it in each later generation.
  expect_gt(r[1], 0.99)
  expect_equal(r[2], 0.5, tolerance = 0.1)
  expect_equal(r[3], 0.25, tolerance = 0.2)
})

test_that("offspring samples are centred on their parents' allele frequencies", {
  set.seed(7)
  sim <- simulate_wf(pop_size = 20, generations = 0, n_loci = 300, sample_size = 5000,
                     start = "uniform", sample_at = 0, sample_from = "offspring")
  d <- colMeans(sim$samples[[1]]) / 2 - sim$start_frequencies
  expect_lt(max(abs(d)), 0.05)
  expect_lt(abs(mean(d)), 0.005)
})

test_that("track records heterozygosity and the gametes each individual passed on", {
  set.seed(8)
  n <- 40
  sim <- simulate_wf(pop_size = n, generations = 200, n_loci = 300, sample_size = 5,
                     start = "frequencies", start_frequencies = rep(0.5, 300), track = TRUE)
  gen <- sim$generations
  expect_identical(nrow(gen), 201L)
  expect_true(all(gen$gametes_mean[1:200] == 2))
  expect_true(is.na(gen$gametes_mean[201]))
  expect_equal(mean(gen$gametes_var[1:200]), 2 * (1 - 1 / n), tolerance = 0.05)
  expect_equal(mean(gen$realised_ne[1:200]), n, tolerance = 0.1)
  expect_equal(gen$heterozygosity[21] / gen$heterozygosity[1], (1 - 1 / (2 * n))^20, tolerance = 0.1)
})

test_that("sizes can change between generations", {
  set.seed(9)
  sim <- simulate_wf(pop_size = c(10, 20, 40), generations = 2, n_loci = 5, sample_size = 40,
                     track = TRUE)
  expect_identical(dim(sim$samples[[1]]), c(40L, 5L))
  expect_equal(sim$generations$gametes_mean, c(4, 4, NA))
  expect_error(simulate_wf(pop_size = c(10, 20, 40), generations = 2, n_loci = 5, sample_size = 41),
               "larger than its generation")
})

test_that("simulate_wf() rejects inconsistent arguments", {
  expect_error(simulate_wf(10, 2, 5, 11), "larger than its generation")
  expect_error(simulate_wf(10, 2, 5, 5, sample_at = 3), "sample_at")
  expect_error(simulate_wf(10, 2, 5, 5, start = "genotypes", start_genotypes = matrix(0L, 9, 5)),
               "nrow")
  expect_error(simulate_wf(10, 2, 5, 5, start = "frequencies", start_frequencies = rep(0.5, 4)),
               "start_frequencies")
  expect_error(simulate_wf(10, 2, 5, 5, min_maf = 0.6), "min_maf")
  expect_error(simulate_wf(c(10, 10), 2, 5, 5), "pop_size")
})

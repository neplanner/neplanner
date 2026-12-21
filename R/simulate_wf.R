#' Simulate an ideal Wright-Fisher population with unlinked loci
#'
#' neplanner's native forward simulator, version 1. A diploid, monoecious
#' population with discrete generations: each offspring draws its two parents
#' independently and uniformly, with replacement, so selfing happens with
#' probability 1/N and the population is the ideal one, with Ne = N. At each
#' locus each parent passes on either of its two copies with probability 1/2,
#' independently across loci (free recombination). There is no mutation,
#' selection or migration.
#'
#' @section Starts:
#' - `"neutral"`: each locus starts with i copies of the derived allele (coded
#'   1), with i drawn from the stationary spectrum of a neutral population of 2N
#'   genomes, with probability proportional to 1/i (i = 1, ..., 2N - 1), and
#'   restricted to minor allele frequencies of at least `min_maf`. Exactly i
#'   copies are placed at random, so the start is in Hardy-Weinberg and linkage
#'   equilibrium in expectation.
#' - `"uniform"`: starting frequencies drawn from Uniform(`start_range`), and
#'   each copy drawn independently at its locus's frequency.
#' - `"frequencies"`: as `"uniform"`, with the frequencies given in
#'   `start_frequencies`.
#' - `"genotypes"`: the genotypes given in `start_genotypes`, for example the
#'   start of `SimLD.R` (Waples 2026). A heterozygote's allele 1 is put on its
#'   first copy; with unlinked loci this does not matter.
#'
#' @section Random numbers:
#' The simulator uses R's random number generator, so [set.seed()] makes a run
#' reproducible. The order of draws is fixed for this version: the start's
#' draws (the neutral start's counts come from [sample()], the uniform start's
#' frequencies from [stats::runif()], then the compiled code's draws); then, for
#' each generation t = 0, 1, ..., `generations`, the samples taken at t, in
#' order, and then the next generation, offspring by offspring (two parent
#' indices, then the copy passed on at each locus by the first parent, then by
#' the second). Integers come from `R_unif_index()`, the source of [sample()],
#' and coin flips from `unif_rand()`.
#'
#' @param pop_size Population size: a single number for a constant size, or one
#'   size for each generation from 0 (the start) to `generations`. With the
#'   genotypes start, the size of generation 0 is the number of rows of
#'   `start_genotypes`.
#' @param generations Number of generations after the start.
#' @param n_loci Number of loci. With the genotypes start, the number of
#'   columns of `start_genotypes`.
#' @param sample_size Number of individuals in each sample.
#' @param start How the population starts: `"neutral"`, `"uniform"`,
#'   `"frequencies"` or `"genotypes"` (see Starts).
#' @param min_maf For the neutral start: the smallest minor allele frequency a
#'   locus may start with (0 for the whole spectrum).
#' @param start_range For the uniform start: the range of starting frequencies.
#' @param start_frequencies For the frequencies start: the frequency of allele 1
#'   at each locus.
#' @param start_genotypes For the genotypes start: a matrix with one row per
#'   individual and one column per locus, holding copies of allele 1 (0, 1 or 2).
#' @param sample_at Generations at which samples are taken (0 is the start).
#' @param n_samples Number of samples taken at each of those generations. They
#'   are drawn independently of each other.
#' @param sample_from `"adults"`: individuals drawn without replacement from the
#'   generation; `"offspring"`: new offspring of the generation's individuals,
#'   produced as the next generation is.
#' @param track If `TRUE`, also record for each generation the mean expected
#'   heterozygosity and the mean and variance of the number of gametes each
#'   individual passed on, with the realised Ne they imply.
#'
#' @return A list of class `"neplanner_simulation"` with:
#'   - `samples`: a list of genotype matrices (`sample_size` rows, `n_loci`
#'     columns, copies of allele 1);
#'   - `samples_info`: a data frame giving each sample's `generation` and
#'     `sample` number;
#'   - `start_frequencies`: the frequency of allele 1 at each locus in
#'     generation 0;
#'   - with `track = TRUE`, `generations`: a data frame with, for each
#'     generation, its `size`, mean expected `heterozygosity` 2p(1 - p) over
#'     loci, and, for the step to the next generation, `gametes_mean` and
#'     `gametes_var` (mean and variance, with denominator N, of the gametes each
#'     individual passed on) and `realised_ne` = (N k - 1)/(k - 1 + V/k) (Crow
#'     and Denniston 1988), which is (4N - 2)/(V + 2) at constant size.
#'
#'   Attributes `neplanner_version` and `settings` record the package version,
#'   the arguments and the random number generator's kind.
#'
#' @references
#' Crow JF, Denniston C (1988) Inbreeding and variance effective population
#' numbers. Evolution 42, 482–495.
#'
#' Waples RS (2026) Combining multiple genetic estimates of Ne. Molecular
#' Ecology Resources, doi:10.1111/1755-0998.70114.
#'
#' @examples
#' set.seed(1)
#' sim <- simulate_wf(pop_size = 100, generations = 20, n_loci = 500,
#'                    sample_size = 50)
#' dim(sim$samples[[1]])
#' ld_ne(sim$samples[[1]], pcrit = 0.05, jackknife = FALSE)$ne
#' @export
simulate_wf <- function(pop_size, generations, n_loci, sample_size,
                        start = c("neutral", "uniform", "frequencies", "genotypes"),
                        min_maf = 0, start_range = c(0.1, 0.9),
                        start_frequencies = NULL, start_genotypes = NULL,
                        sample_at = generations, n_samples = 1L,
                        sample_from = c("adults", "offspring"), track = FALSE) {
  start <- match.arg(start)
  sample_from <- match.arg(sample_from)
  whole <- function(x, lo = 0) is.numeric(x) && all(is.finite(x)) && all(x == round(x)) && all(x >= lo)
  if (!whole(generations) || length(generations) != 1) stop("`generations` must be one whole number of 0 or more.")
  generations <- as.integer(generations)
  if (start == "genotypes") {
    if (!is.matrix(start_genotypes) || !whole(start_genotypes) || any(start_genotypes > 2)) {
      stop("`start_genotypes` must be a matrix of 0, 1 and 2.")
    }
    n_loci <- ncol(start_genotypes)
    if (length(pop_size) == 1 && pop_size != nrow(start_genotypes)) {
      stop("With the genotypes start, `pop_size` of generation 0 must equal nrow(start_genotypes).")
    }
  }
  if (!whole(n_loci, 1) || length(n_loci) != 1) stop("`n_loci` must be one whole number of 1 or more.")
  sizes <- if (length(pop_size) == 1) rep(pop_size, generations + 1) else pop_size
  if (!whole(sizes, 1) || length(sizes) != generations + 1) {
    stop("`pop_size` must be one whole number of 1 or more, or one for each generation from 0 to `generations`.")
  }
  sizes <- as.integer(sizes)
  if (start == "genotypes" && sizes[1] != nrow(start_genotypes)) {
    stop("With the genotypes start, `pop_size` of generation 0 must equal nrow(start_genotypes).")
  }
  if (!whole(sample_at) || any(sample_at > generations) || anyDuplicated(sample_at)) {
    stop("`sample_at` must be distinct generations between 0 and `generations`.")
  }
  sample_at <- sort(as.integer(sample_at))
  if (!whole(n_samples, 1) || length(n_samples) != 1) stop("`n_samples` must be one whole number of 1 or more.")
  if (!whole(sample_size, 1) || length(sample_size) != 1) stop("`sample_size` must be one whole number of 1 or more.")
  if (sample_from == "adults" && length(sample_at) > 0 && any(sample_size > sizes[sample_at + 1])) {
    stop("An adults sample cannot be larger than its generation.")
  }
  if (!is.numeric(min_maf) || length(min_maf) != 1 || min_maf < 0 || min_maf > 0.5) {
    stop("`min_maf` must be between 0 and 0.5.")
  }

  n0 <- sizes[1]
  counts <- integer(0)
  p <- numeric(0)
  genotypes <- matrix(0L, 0, 0)
  mode <- switch(start, neutral = 1L, uniform = 2L, frequencies = 2L, genotypes = 3L)
  if (start == "neutral") {
    i <- seq_len(2 * n0 - 1)
    i <- i[pmin(i, 2 * n0 - i) / (2 * n0) >= min_maf]
    if (length(i) == 0) stop("No starting count meets `min_maf` for this population size.")
    counts <- if (length(i) == 1) rep(i, n_loci) else sample(i, n_loci, replace = TRUE, prob = 1 / i)
    counts <- as.integer(counts)
  } else if (start == "uniform") {
    if (!is.numeric(start_range) || length(start_range) != 2 || start_range[1] < 0 ||
        start_range[2] > 1 || start_range[1] > start_range[2]) {
      stop("`start_range` must be two frequencies, the lower first.")
    }
    p <- stats::runif(n_loci, start_range[1], start_range[2])
  } else if (start == "frequencies") {
    if (!is.numeric(start_frequencies) || length(start_frequencies) != n_loci ||
        any(!is.finite(start_frequencies)) || any(start_frequencies < 0 | start_frequencies > 1)) {
      stop("`start_frequencies` must give one frequency between 0 and 1 for each locus.")
    }
    p <- as.numeric(start_frequencies)
  } else {
    genotypes <- matrix(as.integer(start_genotypes), nrow(start_genotypes))
  }

  out <- wf_sim_cpp(sizes, as.integer(n_loci), mode, p, counts, genotypes, sample_at,
                    as.integer(sample_size), as.integer(n_samples), sample_from == "offspring",
                    isTRUE(track))
  res <- list(
    samples = out$samples,
    samples_info = data.frame(generation = out$sample_generation, sample = out$sample_number),
    start_frequencies = out$start_frequencies
  )
  if (isTRUE(track)) {
    k <- c(out$gametes_mean, NA)
    v <- c(out$gametes_var, NA)
    ne <- (sizes * k - 1) / (k - 1 + v / k)
    ne[!is.finite(ne) | (k - 1 + v / k) <= 0] <- NA_real_
    res$generations <- data.frame(generation = 0:generations, size = sizes,
                                  heterozygosity = out$heterozygosity,
                                  gametes_mean = k, gametes_var = v, realised_ne = ne)
  }
  structure(res, class = "neplanner_simulation",
            neplanner_version = as.character(utils::packageVersion("neplanner")),
            settings = list(pop_size = sizes, generations = generations, n_loci = as.integer(n_loci),
                            sample_size = as.integer(sample_size), start = start, min_maf = min_maf,
                            start_range = if (start == "uniform") start_range else NULL,
                            start_frequencies_given = start == "frequencies",
                            start_genotypes_dim = if (start == "genotypes") dim(start_genotypes) else NULL,
                            sample_at = sample_at, n_samples = as.integer(n_samples),
                            sample_from = sample_from, track = isTRUE(track),
                            rng_kind = RNGkind()))
}

#' @export
print.neplanner_simulation <- function(x, ...) {
  s <- attr(x, "settings")
  cat(sprintf("neplanner %s native Wright-Fisher simulation (unlinked loci)\n", attr(x, "neplanner_version")))
  cat(sprintf("  %d loci; start %s; %d generations; size %s\n", s$n_loci, s$start, s$generations,
              if (length(unique(s$pop_size)) == 1) s$pop_size[1] else paste(range(s$pop_size), collapse = "-")))
  cat(sprintf("  %d samples of %d %s, at generation%s %s\n", length(x$samples), s$sample_size, s$sample_from,
              if (length(s$sample_at) == 1) "" else "s", paste(s$sample_at, collapse = ", ")))
  invisible(x)
}

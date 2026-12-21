# Single-sample LD estimator of Ne for biallelic loci, reproducing the LD
# method of NeEstimator 2.x under random mating. Built from the published
# methods (Waples 2006; Waples & Do 2008; Peel et al. 2013; Jones et al.
# 2016) and checked against NeEstimator's output as a black box; no
# NeEstimator code is used. Where the publications leave a detail open, the
# rule chosen is the one that reproduces NeEstimator's output (see Details).

#' Estimate effective population size from linkage disequilibrium
#'
#' Estimates Ne from one sample of individuals typed at biallelic loci
#' (SNPs), with the linkage-disequilibrium (LD) method as NeEstimator 2.x
#' implements it under random mating. Use it on genotypes you hold; to plan a
#' design before sampling, use [ld_prob_correct_side()] and the other
#' analytic functions.
#'
#' @param genotypes A matrix or data frame with one row per individual and
#'   one column per locus, holding genotype codes 0, 1 and 2 (copies of one
#'   allele) and `NA` for missing genotypes.
#' @param pcrit Critical allele frequencies: one result row for each value. A
#'   locus is used in a pair when its minor-allele frequency is at least
#'   `pcrit`, both among the individuals typed at both loci and in the whole
#'   sample. `0` keeps every polymorphic locus (NeEstimator's "0+").
#' @param no_singletons If `TRUE`, add a result row for NeEstimator's "No S*"
#'   setting, which instead rejects a locus whose minor allele is present only
#'   once.
#' @param chromosome Optional vector, one entry per locus, naming each locus's
#'   chromosome. If given, only pairs of loci on different chromosomes are
#'   used.
#' @param jackknife If `TRUE` (the default), also compute jackknife
#'   confidence intervals. With complete data they cost about as much as the
#'   estimate itself; with missing genotypes, more (see Details).
#' @param level Confidence level of the intervals, above 0 and below 1.
#' @param block_size Number of loci processed together. It changes memory use
#'   and speed, not the results.
#'
#' @details
#' **Pairs of loci.** For each pair, r² is the squared correlation of
#' genotype codes among the individuals typed at both loci. It is multiplied
#' by (n/(n − 1))², where n is the number of those individuals (Weir 1979),
#' and capped at 1. A pair is used when both loci pass the frequency rule
#' among those n individuals and in the whole sample. A pair in which one
#' locus is heterozygous in every one of the n individuals has no defined
#' correlation; it is counted with r² = 0, as NeEstimator counts it.
#'
#' **Combining pairs.** Pairs are averaged with weights 1/(1/n + 1/(3N̂e))²,
#' an inverse-variance weight in the spirit of Peel et al. (2013), where N̂e
#' is the final estimate; the weights are iterated to a fixed point. With
#' complete data every pair has the same n and the average is unweighted. The
#' expected r² from sampling alone, E(r²), is Waples's (2006) function of n,
#' averaged with the same weights. N̂e follows from r² − E(r²) by Waples
#' (2006), with the formula for samples below or at least 30 chosen by the
#' harmonic mean of n over the pairs used (column `s_harmonic`). When
#' r² − E(r²) is 0 or less, the estimate is `Inf`.
#'
#' **Parametric intervals** treat r² as chi-square with as many degrees of
#' freedom as there are pairs used (Hill 1981; Waples 2006).
#'
#' **Jackknife intervals** follow Jones et al. (2016), as NeEstimator's
#' "JackKnife on Samples" does. Each individual is left out in turn and r² is
#' recomputed. The jackknife variance V of these values is turned into
#' effective degrees of freedom 2 m²/(0.84² V), where m is their mean and
#' 0.84 is Jones et al.'s reduction of the jackknife standard error. That
#' number of degrees of freedom is used in the same chi-square interval. Only
#' pairs used in the full sample enter. In each leave-one-out sample a pair
#' is dropped if it fails the pair-level frequency rule among the remaining
#' individuals or has a locus with no variance there; otherwise its n, its
#' (n/(n − 1))² factor and its r² come from the remaining individuals, and
#' pairs are averaged with weights n² (the weights above without the term in
#' N̂e). With complete data every pair has the same n, so only the rule on
#' loci with no variance can make a difference.
#'
#' **Computation.** The leave-one-out values are not found by re-running the
#' estimator for each individual. With complete data they follow exactly from
#' the full-sample correlations, through an identity for the correlation of
#' two loci with one individual removed; pairs whose r² could reach its cap
#' of 1 without some individual are recomputed one by one. With missing
#' genotypes, compiled code computes each pair's sums once and removes each
#' individual typed at both loci in turn. Both give the same values as
#' re-running the estimator, up to rounding (about 1e-14 relative).
#'
#' **Agreement with NeEstimator.** Checked against NeEstimator 2.x, built
#' from commit 23f3926, on 20 reference data sets (1,000 SNPs; 25–100
#' individuals; 0% or 20% missing genotypes; five frequency settings each)
#' and on one linked data set (4,096 SNPs on 8 chromosomes; 100
#' individuals; all pairs, and pairs on different chromosomes):
#' - the counts of pairs, the harmonic mean sample sizes and the infinite
#'   estimates and limits are the same;
#' - r² and E(r²) agree within 1e-6 (NeEstimator computes in single
#'   precision), and N̂e and the parametric limits within 0.15%, the
#'   rounding of NeEstimator's printed values;
#' - the jackknife's effective degrees of freedom lie in every case within
#'   the range that NeEstimator's printed limits allow. NeEstimator's
#'   leave-one-out rule for missing data is not published. The one used here
#'   was chosen to reproduce its output on these data sets, so with missing
#'   data the agreement still needs confirming on fresh data;
#' - jackknife limits agree within 0.5%, apart from upper limits above
#'   30,000. Such a limit is ill conditioned: r² at the limit exceeds E(r²)
#'   by about 0.1% or less, so a tiny change in r² or in the degrees of
#'   freedom moves it a long way. These limits differed by up to 1.6% with
#'   complete data and 2.2% with missing data.
#'
#' @return A data frame with one row per setting and these columns:
#'   `setting`; `pcrit` (`NA` for the no-singletons row); `s_harmonic`, the
#'   harmonic mean number of individuals per pair; `comparisons`, the number
#'   of pairs used; `r2`; `r2_expected`, E(r²); `ne`; `param_lower` and
#'   `param_upper`; and, with `jackknife = TRUE`, `jack_lower`, `jack_upper`
#'   and `jack_df`, the jackknife's effective degrees of freedom. Attributes
#'   `neplanner_version` and `settings` record the package version and the
#'   arguments used.
#'
#' @references
#' Hill WG (1981) Estimation of effective population size from data on
#' linkage disequilibrium. Genetical Research 38, 209–216.
#'
#' Jones AT, Ovenden JR, Wang Y-G (2016) Improved confidence intervals for
#' the linkage disequilibrium method for estimating effective population
#' size. Heredity 117, 217–223.
#'
#' Peel D, Waples RS, Macbeth GM, Do C, Ovenden JR (2013) Accounting for
#' missing data in the estimation of contemporary genetic effective population
#' size (Ne). Molecular Ecology Resources 13, 243–253.
#'
#' Waples RS (2006) A bias correction for estimates of effective population
#' size based on linkage disequilibrium at unlinked gene loci. Conservation
#' Genetics 7, 167–184.
#'
#' Weir BS (1979) Inferences about linkage disequilibrium. Biometrics 35,
#' 235–254.
#'
#' @examples
#' set.seed(1)
#' g <- matrix(rbinom(40 * 200, 2, runif(200, 0.2, 0.8)), nrow = 40,
#'             byrow = TRUE)
#' ld_ne(g, pcrit = 0.05, jackknife = FALSE)
#' @export
ld_ne <- function(genotypes, pcrit = 0.05, no_singletons = FALSE,
                  chromosome = NULL, jackknife = TRUE, level = 0.95,
                  block_size = 256L) {
  g <- ld_check_genotypes(genotypes)
  check_numeric(pcrit, "pcrit")
  if (any(pcrit < 0 | pcrit >= 0.5)) {
    stop("`pcrit` values must be at least 0 and below 0.5.", call. = FALSE)
  }
  check_flag(no_singletons, "no_singletons")
  check_flag(jackknife, "jackknife")
  if (length(level) != 1) stop("`level` must be a single number.", call. = FALSE)
  check_unit_interval(level, "level", lower_open = TRUE)
  if (!is.numeric(block_size) || length(block_size) != 1 || is.na(block_size) ||
      block_size < 1) {
    stop("`block_size` must be a single number of at least 1.", call. = FALSE)
  }
  if (!is.null(chromosome)) {
    if (length(chromosome) != ncol(g) || anyNA(chromosome)) {
      stop("`chromosome` must have one non-missing entry per locus (column).",
           call. = FALSE)
    }
    chromosome <- as.integer(factor(chromosome))
  }
  settings <- ld_settings(pcrit, no_singletons)
  block_size <- as.integer(block_size)

  locus_ok <- ld_locus_ok(g, settings)
  # Complete data take a faster exact route; ld_complete_pass() returns NULL
  # when its guards fail, and the general route is used instead.
  fast <- if (anyNA(g)) NULL else ld_complete_pass(g, settings, chromosome, block_size, locus_ok, jackknife)
  totals <- if (is.null(fast)) {
    ld_pair_totals(g, settings, chromosome, block_size, locus_ok = locus_ok)
  } else {
    fast$totals
  }
  fits <- lapply(totals, ld_combine)

  out <- data.frame(
    setting = vapply(settings, `[[`, character(1), "label"),
    pcrit = vapply(settings, function(s) if (s$singletons) NA_real_ else s$pcrit, numeric(1)),
    s_harmonic = vapply(fits, `[[`, numeric(1), "s_harmonic"),
    comparisons = vapply(fits, `[[`, numeric(1), "comparisons"),
    r2 = vapply(fits, `[[`, numeric(1), "r2"),
    r2_expected = vapply(fits, `[[`, numeric(1), "e"),
    ne = vapply(fits, `[[`, numeric(1), "ne"),
    stringsAsFactors = FALSE
  )
  param <- t(vapply(fits, function(f) ld_chisq_ci(f$r2, f$e, f$s_harmonic, f$comparisons, level),
                    numeric(2)))
  out$param_lower <- param[, 1]
  out$param_upper <- param[, 2]

  if (jackknife) {
    theta <- if (!is.null(fast$theta)) fast$theta else ld_loo_theta(g, settings, chromosome, locus_ok)
    jack <- ld_jackknife_ci(theta, fits, level)
    out$jack_lower <- jack[, 1]
    out$jack_upper <- jack[, 2]
    out$jack_df <- jack[, 3]
  }
  attr(out, "neplanner_version") <- unname(getNamespaceVersion("neplanner"))
  attr(out, "settings") <- list(
    method = "LD, random mating (NeEstimator 2.x algorithm)",
    individuals = nrow(g), loci = ncol(g), pcrit = pcrit,
    no_singletons = no_singletons, between_chromosomes_only = !is.null(chromosome),
    jackknife = jackknife, level = level
  )
  out
}

# Expected r-squared from sampling alone, Waples (2006): one formula below 30
# individuals and another from 30 up.
ld_expected_r2_sample <- function(s) {
  ifelse(s >= 30, 1 / s + 3.19 / s^2, 0.0018 + 0.907 / s + 4.44 / s^2)
}

# Waples (2006) Ne from r2' = r2 - E(r2), with the discriminant floored at 0.
# `s` (the harmonic mean sample size) chooses the formula.
ld_ne_from_r2prime <- function(r2prime, s) {
  if (!is.finite(r2prime) || r2prime <= 0) return(Inf)
  if (s >= 30) {
    (1 / 3 + sqrt(max(1 / 9 - 2.76 * r2prime, 0))) / (2 * r2prime)
  } else {
    (0.308 + sqrt(max(0.308^2 - 2.08 * r2prime, 0))) / (2 * r2prime)
  }
}

# Chi-square interval for r2 with `df` degrees of freedom, turned into Ne
# limits. The upper r2 limit gives the lower Ne limit.
ld_chisq_ci <- function(r2, e, s, df, level) {
  if (!is.finite(df) || df <= 0) return(c(NA_real_, NA_real_))
  a <- (1 - level) / 2
  r2_upper <- r2 * df / stats::qchisq(a, df)
  r2_lower <- r2 * df / stats::qchisq(1 - a, df)
  c(ld_ne_from_r2prime(r2_upper - e, s), ld_ne_from_r2prime(r2_lower - e, s))
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop(sprintf("`%s` must be TRUE or FALSE.", name), call. = FALSE)
  }
  invisible(x)
}

ld_check_genotypes <- function(genotypes) {
  if (is.data.frame(genotypes)) genotypes <- as.matrix(genotypes)
  if (!is.matrix(genotypes) || !(is.numeric(genotypes) || is.logical(genotypes))) {
    stop("`genotypes` must be a numeric matrix or data frame (individuals in rows, loci in columns).",
         call. = FALSE)
  }
  g <- genotypes
  storage.mode(g) <- "double"
  ok <- is.na(g) | g == 0 | g == 1 | g == 2
  if (!all(ok)) {
    stop("`genotypes` may contain only 0, 1, 2 and NA.", call. = FALSE)
  }
  if (nrow(g) < 2 || ncol(g) < 2) {
    stop("`genotypes` needs at least 2 individuals and 2 loci.", call. = FALSE)
  }
  dimnames(g) <- NULL
  g
}

ld_settings <- function(pcrit, no_singletons) {
  s <- lapply(pcrit, function(p) {
    list(label = if (p == 0) "0+" else format(p), pcrit = p, singletons = FALSE)
  })
  if (no_singletons) {
    s <- c(s, list(list(label = "no singletons", pcrit = 0, singletons = TRUE)))
  }
  s
}

# Which loci pass a setting's frequency rule, given allele counts `cnt` out of
# `2 * nobs` gene copies. Works element-wise on vectors or matrices.
ld_passes <- function(cnt, nobs, setting) {
  minor <- pmin(cnt, 2 * nobs - cnt)
  poly <- minor > 0
  if (setting$singletons) {
    poly & minor >= 2
  } else if (setting$pcrit > 0) {
    poly & minor / (2 * nobs) >= setting$pcrit - 1e-12
  } else {
    poly
  }
}

# Which loci pass each setting's rule in the whole sample `g`.
ld_locus_ok <- function(g, settings) {
  locus_n <- colSums(!is.na(g))
  locus_cnt <- colSums(g, na.rm = TRUE)
  lapply(settings, function(s) ld_passes(locus_cnt, locus_n, s))
}

# Totals over the pairs of loci used, by pair sample size: for each setting,
# `count[n]` pairs and `r2sum[n]` summed r2 among pairs with n individuals.
# A pair is used when both loci pass the setting's rule in `locus_ok` (the
# whole sample) and among the individuals typed at both loci. With `drop = k`
# individual k is left out, for the jackknife; `locus_ok` should then come
# from the full sample. A pair then enters only if it is used in the full
# sample, still passes the pair-level rule among the remaining individuals,
# and has a defined r2 there (no locus with zero variance); n, the
# (n/(n - 1))^2 factor and r2 come from the remaining individuals.
ld_pair_totals <- function(g, settings, chromosome, block_size, drop = NULL,
                           locus_ok = NULL) {
  s_full <- nrow(g)
  if (is.null(locus_ok)) locus_ok <- ld_locus_ok(g, settings)
  obs <- 1 * !is.na(g)
  x <- g
  x[is.na(x)] <- 0
  x2 <- x * x
  n_loci <- ncol(g)
  totals <- lapply(settings, function(s) list(count = numeric(s_full), r2sum = numeric(s_full)))
  if (!is.null(drop)) {
    ok <- obs[drop, ]
    xk <- x[drop, ]
    x2k <- x2[drop, ]
  }

  for (a in seq(1L, n_loci, by = block_size)) {
    ib <- a:min(a + block_size - 1L, n_loci)
    jj <- a:n_loci
    ob <- obs[, ib, drop = FALSE]
    oj <- obs[, jj, drop = FALSE]
    xb <- x[, ib, drop = FALSE]
    xj <- x[, jj, drop = FALSE]
    n <- crossprod(ob, oj)
    sxi <- crossprod(xb, oj)
    sxj <- crossprod(ob, xj)
    sxxi <- crossprod(x2[, ib, drop = FALSE], oj)
    sxxj <- crossprod(ob, x2[, jj, drop = FALSE])
    sxy <- crossprod(xb, xj)
    if (!is.null(drop)) {
      # Keep the full-sample counts for the full-sample pair rule; the
      # leave-one-out sums are the full ones minus individual `drop`.
      n_f <- n
      sxi_f <- sxi
      sxj_f <- sxj
      n <- n - outer(ok[ib], ok[jj])
      sxi <- sxi - outer(xk[ib], ok[jj])
      sxj <- sxj - outer(ok[ib], xk[jj])
      sxxi <- sxxi - outer(x2k[ib], ok[jj])
      sxxj <- sxxj - outer(ok[ib], x2k[jj])
      sxy <- sxy - outer(xk[ib], xk[jj])
    }

    base <- outer(ib, jj, "<") & n >= 2
    if (!is.null(chromosome)) base <- base & outer(chromosome[ib], chromosome[jj], "!=")
    if (!any(base)) next

    nn <- n[base]
    ci <- sxi[base]
    cj <- sxj[base]
    mi <- ci / nn
    mj <- cj / nn
    vi <- sxxi[base] / nn - mi^2
    vj <- sxxj[base] / nn - mj^2
    cv <- sxy[base] / nn - mi * mj
    den <- vi * vj
    raw <- ifelse(den > 1e-12, cv^2 / den, 0)
    r2 <- pmin(raw * (nn / (nn - 1))^2, 1)

    for (k in seq_along(settings)) {
      s <- settings[[k]]
      lok <- outer(locus_ok[[k]][ib], locus_ok[[k]][jj], "&")[base]
      use <- lok & ld_passes(ci, nn, s) & ld_passes(cj, nn, s)
      if (!is.null(drop)) {
        nf <- n_f[base]
        use <- use & ld_passes(sxi_f[base], nf, s) & ld_passes(sxj_f[base], nf, s) & den > 1e-12
      }
      if (!any(use)) next
      size <- nn[use]
      totals[[k]]$count <- totals[[k]]$count + tabulate(size, nbins = s_full)
      sums <- rowsum(r2[use], size)
      idx <- as.integer(rownames(sums))
      totals[[k]]$r2sum[idx] <- totals[[k]]$r2sum[idx] + sums[, 1]
    }
  }
  totals
}

# Combine pair totals into r2, E(r2) and Ne, iterating the inverse-variance
# weights 1 / (1/n + 1/(3 Ne))^2 to a fixed point.
ld_combine <- function(tot) {
  n <- seq_along(tot$count)
  use <- tot$count > 0
  comparisons <- sum(tot$count)
  if (comparisons == 0) {
    return(list(comparisons = 0, s_harmonic = NA_real_, r2 = NA_real_, e = NA_real_,
                ne = NA_real_, c = 0))
  }
  nu <- n[use]
  cnt <- tot$count[use]
  r2sum <- tot$r2sum[use]
  e_n <- ld_expected_r2_sample(nu)
  s_h <- comparisons / sum(cnt / nu)
  c0 <- 0
  for (iter in 1:500) {
    w <- 1 / (1 / nu + c0)^2
    sw <- sum(w * cnt)
    r2 <- sum(w * r2sum) / sw
    e <- sum(w * cnt * e_n) / sw
    ne <- ld_ne_from_r2prime(r2 - e, s_h)
    c1 <- if (is.finite(ne)) 1 / (3 * ne) else 0
    if (abs(c1 - c0) <= 1e-15 + 1e-12 * c0) break
    c0 <- c1
  }
  list(comparisons = comparisons, s_harmonic = s_h, r2 = r2, e = e, ne = ne, c = c0)
}

# Jackknife over individuals (Jones et al. 2016): from the leave-one-out
# values `theta` (individuals x settings), returns per setting the lower and
# upper Ne limits and the effective degrees of freedom.
ld_jackknife_ci <- function(theta, fits, level) {
  s_full <- nrow(theta)
  t(vapply(seq_along(fits), function(j) {
    th <- theta[, j]
    f <- fits[[j]]
    if (anyNA(th) || !is.finite(f$r2)) return(c(NA_real_, NA_real_, NA_real_))
    v <- (s_full - 1) / s_full * sum((th - mean(th))^2)
    df <- 2 * mean(th)^2 / (0.84^2 * v)
    c(ld_chisq_ci(f$r2, f$e, f$s_harmonic, df, level), df)
  }, numeric(3)))
}

# Leave-one-out values by definition: the estimator's pair totals with each
# individual left out in turn, weighted by n^2 without the drift term. About
# S + 1 estimator runs; kept as the reference that the faster routes below
# are tested against.
ld_loo_theta_reference <- function(g, settings, chromosome, block_size, locus_ok) {
  s_full <- nrow(g)
  n <- seq_len(s_full)
  theta <- matrix(NA_real_, s_full, length(settings))
  for (k in seq_len(s_full)) {
    tot <- ld_pair_totals(g, settings, chromosome, block_size, drop = k, locus_ok = locus_ok)
    for (j in seq_along(settings)) {
      w <- n^2
      theta[k, j] <- sum(w * tot[[j]]$r2sum) / sum(w * tot[[j]]$count)
    }
  }
  theta
}

# The same leave-one-out values for any data, from compiled code that
# computes each pair's full-sample sums once (src/ld_loo.cpp).
ld_loo_theta <- function(g, settings, chromosome, locus_ok) {
  obs <- !is.na(g)
  storage.mode(obs) <- "integer"
  x <- g
  x[is.na(x)] <- 0
  lok <- matrix(as.integer(unlist(locus_ok)), ncol = length(settings))
  pcrit <- vapply(settings, `[[`, numeric(1), "pcrit")
  singletons <- vapply(settings, `[[`, logical(1), "singletons")
  chr <- if (is.null(chromosome)) integer(0) else as.integer(chromosome)
  res <- ld_loo_sums_cpp(x, obs, lok, pcrit, singletons, chr)
  res$num / res$wsum
}

# Complete data (no missing genotypes): the pair totals of ld_pair_totals()
# and, with `jackknife = TRUE`, the leave-one-out values of
# ld_loo_theta_reference(), equal to them up to rounding, from one pass over
# the full-sample correlations. With every pair typed in every individual,
# leaving individual k out changes the correlation of loci i and j to
#   r'_ij = (r_ij - c z_ki z_kj) / sqrt((1 - c z_ki^2)(1 - c z_kj^2)),
# where c = S/(S - 1) and z are the full-sample genotypes standardized to
# unit sum of squares. Summed over pairs, with beta_ki = 1/(1 - c z_ki^2)
# (0 where locus i is not used without individual k),
#   sum_ij r'_ij^2 = beta_k' (R o R) beta_k - 2c ||Z (z_k o beta_k)||^2
#                    + c^2 (sum_i z_ki^2 beta_ki)^2,
# which costs matrix products instead of S + 1 estimator runs. Pairs whose
# r^2 could reach the cap of 1 in some leave-one-out sample are found with a
# bound on how far one individual can move a correlation, and recomputed
# exactly. Returns NULL (use the general route) if a locus has a variance too
# small for the guards below; `theta` is NULL if the leave-one-out guards fail.
ld_complete_pass <- function(g, settings, chromosome, block_size, locus_ok, jackknife,
                             max_candidates = 2e6) {
  s_full <- nrow(g)
  n_set <- length(settings)
  totals <- lapply(settings, function(s) list(count = numeric(s_full), r2sum = numeric(s_full)))
  theta <- if (jackknife) matrix(NaN, s_full, n_set) else NULL
  idx <- which(Reduce(`|`, locus_ok))
  n_loci <- length(idx)
  if (n_loci < 2) return(list(totals = totals, theta = theta))
  x <- g[, idx, drop = FALSE]
  chr <- if (is.null(chromosome)) NULL else chromosome[idx]
  lok <- lapply(locus_ok, function(v) v[idx])
  sx <- colSums(x)
  sxx <- colSums(x * x)
  xc <- x - rep(sx / s_full, each = s_full)
  ss <- colSums(xc * xc)
  # The reference treats a pair as having no correlation when the product of
  # its two variances is at most 1e-12; that matches "a variance of 0" here
  # only while every nonzero variance is well above 1e-6.
  if (any(ss > 0 & ss / s_full < 1e-6)) return(NULL)
  z <- xc / rep(ifelse(ss > 0, sqrt(ss), 1), each = s_full)
  z[, ss <= 0] <- 0
  f_full <- (s_full / (s_full - 1))^2

  loo <- jackknife && s_full >= 3
  if (loo) {
    cc <- s_full / (s_full - 1)
    nn <- s_full - 1
    fp <- (nn / (nn - 1))^2
    # Leave-one-out allele counts and variances, as the reference computes them.
    ci <- rep(sx, each = s_full) - x
    vi <- (rep(sxx, each = s_full) - x * x) / nn - (ci / nn)^2
    live <- vi > 0
    if (any(live & vi < 1e-6)) {
      loo <- FALSE
      theta <- NULL
    }
  }
  if (loo) {
    ssm <- rep(ss, each = s_full)
    beta <- ifelse(live, ssm / (ssm - cc * xc * xc), 0)
    B <- lapply(seq_len(n_set), function(k) {
      beta * (live & ld_passes(ci, nn, settings[[k]]) & rep(lok[[k]], each = s_full))
    })
    b_all <- do.call(rbind, B)
    z2 <- z * z
    lev <- apply(z2 * live, 2, max)        # largest leverage of one individual
    lev_den <- 1 - cc * lev
    bq <- matrix(0, s_full * n_set, n_loci)
    cand_i <- list()
    cand_j <- list()
  }

  for (a in seq(1L, n_loci, by = block_size)) {
    ib <- a:min(a + block_size - 1L, n_loci)
    cols <- if (loo) seq_len(n_loci) else a:n_loci
    r_blk <- crossprod(z[, ib, drop = FALSE], z[, cols, drop = FALSE])
    if (loo) {
      q <- r_blk * r_blk
      if (!is.null(chr)) q[outer(chr[ib], chr, "==")] <- 0
      bq <- bq + b_all[, ib, drop = FALSE] %*% q
    }
    upper <- outer(ib, cols, "<")
    if (!is.null(chr)) upper <- upper & outer(chr[ib], chr[cols], "!=")
    if (!any(upper)) next
    r <- r_blk[upper]
    ii <- ib[row(r_blk)[upper]]
    jj <- cols[col(r_blk)[upper]]
    r2 <- pmin(r * r * f_full, 1)
    for (k in seq_len(n_set)) {
      use <- lok[[k]][ii] & lok[[k]][jj]
      totals[[k]]$count[s_full] <- totals[[k]]$count[s_full] + sum(use)
      totals[[k]]$r2sum[s_full] <- totals[[k]]$r2sum[s_full] + sum(r2[use])
    }
    if (loo) {
      # Leave-one-out r'^2 <= (|r| + c sqrt(lev_i lev_j))^2 /
      # ((1 - c lev_i)(1 - c lev_j)); recompute the pairs that could reach 1/fp.
      usable <- Reduce(`|`, lapply(lok, function(v) v[ii] & v[jj]))
      bd <- lev_den[ii] * lev_den[jj]
      cand <- usable & (bd <= 0 | (abs(r) + cc * sqrt(lev[ii] * lev[jj]))^2 >= (1 - 1e-9) * bd / fp)
      if (any(cand)) {
        cand_i[[length(cand_i) + 1]] <- ii[cand]
        cand_j[[length(cand_j) + 1]] <- jj[cand]
      }
    }
  }
  if (!loo) return(list(totals = totals, theta = theta))

  cand_i <- unlist(cand_i)
  cand_j <- unlist(cand_j)
  if (length(cand_i) > max_candidates) return(list(totals = totals, theta = NULL))
  for (k in seq_len(n_set)) {
    rows <- (k - 1) * s_full + seq_len(s_full)
    bk <- B[[k]]
    t1 <- rowSums(bq[rows, , drop = FALSE] * bk)
    gm <- z %*% t(z * bk)
    t2 <- colSums(gm * gm)
    t3 <- rowSums(z2 * bk)
    t3 <- t3 * t3
    used <- rowSums(bk > 0)
    pairs <- used * (used - 1) / 2
    if (is.null(chr)) {
      half <- (t1 - 2 * cc * t2 + cc^2 * t3 - used) / 2
    } else {
      for (cl in unique(chr)) {
        on <- chr == cl
        zc <- z[, on, drop = FALSE]
        bc <- bk[, on, drop = FALSE]
        gc <- zc %*% t(zc * bc)
        t2 <- t2 - colSums(gc * gc)
        t3c <- rowSums(z2[, on, drop = FALSE] * bc)
        t3 <- t3 - t3c * t3c
        uc <- rowSums(bc > 0)
        pairs <- pairs - uc * (uc - 1) / 2
      }
      half <- (t1 - 2 * cc * t2 + cc^2 * t3) / 2
    }
    capped <- ld_cap_excess(x, sx, sxx, cand_i, cand_j, bk, nn, fp)
    theta[, k] <- (fp * half - capped) / pairs
  }
  list(totals = totals, theta = theta)
}

# For pairs (i[p], j[p]): per left-out individual, the summed excess of
# r^2 over its cap of 1, among the pairs used without that individual (both
# loci with b > 0). Same arithmetic as ld_pair_totals().
ld_cap_excess <- function(x, sx, sxx, i, j, b, nn, fp, chunk = 4096L) {
  s_full <- nrow(x)
  excess <- numeric(s_full)
  if (length(i) == 0) return(excess)
  for (start in seq(1L, length(i), by = chunk)) {
    p <- start:min(start + chunk - 1L, length(i))
    a <- i[p]
    d <- j[p]
    both <- b[, a, drop = FALSE] > 0 & b[, d, drop = FALSE] > 0
    if (!any(both)) next
    xa <- x[, a, drop = FALSE]
    xd <- x[, d, drop = FALSE]
    ma <- (rep(sx[a], each = s_full) - xa) / nn
    md <- (rep(sx[d], each = s_full) - xd) / nn
    va <- (rep(sxx[a], each = s_full) - xa * xa) / nn - ma^2
    vd <- (rep(sxx[d], each = s_full) - xd * xd) / nn - md^2
    cv <- (rep(colSums(xa * xd), each = s_full) - xa * xd) / nn - ma * md
    den <- va * vd
    raw <- ifelse(den > 1e-12, cv^2 / den, 0)
    over <- both & raw * fp > 1
    if (any(over)) excess <- excess + rowSums(ifelse(over, raw * fp - 1, 0))
  }
  excess
}

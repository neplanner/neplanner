# Tier 1 analytic screen for the linkage-disequilibrium (LD) method.
# Published approximations only; the Tier 2 simulations will check them.

#' Expected r-squared between unlinked loci (LD method)
#'
#' Expected squared correlation between unlinked loci in a sample of `s`
#' individuals from an ideal population of effective size `ne`. It is the sum
#' of the drift signal, 1/(3 Ne) (Hill 1981), and the sampling noise,
#' 1/(S - 1), following Waples (2026).
#'
#' @param ne Effective population size. Must be greater than 0; `Inf` is
#'   allowed and gives the sampling noise alone.
#' @param s Number of individuals sampled (at least 2).
#'
#' @return A numeric vector of expected r-squared values.
#'
#' @details Arguments are recycled to a common length; each must have length
#'   1 or that common length.
#'
#' @references
#' Hill WG (1981). Estimation of effective population size from data on
#' linkage disequilibrium. *Genetical Research* 38:209-216.
#'
#' Waples RS (2026). *Molecular Ecology Resources*. doi:10.1111/1755-0998.70114
#'
#' @seealso [ld_inv_ne_var()], which uses this expectation.
#' @examples
#' ld_expected_r2(ne = 500, s = 50)
#' ld_expected_r2(ne = c(100, 500, Inf), s = 50)
#' @export
ld_expected_r2 <- function(ne, s) {
  check_positive(ne, "ne")
  check_sample_size(s)
  check_lengths(ne = ne, s = s)
  1 / (3 * ne) + 1 / (s - 1)
}

#' Sampling variance of the inverse LD estimate of Ne
#'
#' Approximate variance of 1/N̂e from the LD method:
#' var(1/N̂e) = 18 E(r²)² / n', where E(r²) comes from [ld_expected_r2()] and
#' n' is the effective number of independent locus pairs (Waples 2026).
#'
#' @inheritParams ld_expected_r2
#' @param n_pairs Effective number of independent locus pairs, n' (greater
#'   than 0 and finite). There is no default because n' depends on the number
#'   of loci, the karyotype and Ne, and it grows only slowly beyond a few
#'   thousand loci (Waples et al. 2022). As a rough guide, the empirical
#'   confidence interval reported by Waples, Larson and Waples (2016) for
#'   4,096 SNPs on 8 chromosomes (Ne = 200, S = 100) corresponds to n' of
#'   about 11,600 under this formula.
#'
#' @return A numeric vector of variances on the 1/Ne scale.
#'
#' @references
#' Waples RS (2026). *Molecular Ecology Resources*. doi:10.1111/1755-0998.70114
#'
#' Waples RK, Larson WA, Waples RS (2016). Estimating contemporary effective
#' population size in non-model species using linkage disequilibrium across
#' thousands of loci. *Heredity* 117:233-240. doi:10.1038/hdy.2016.60
#'
#' Waples RS, Waples RK, Ward EJ (2022). *Molecular Ecology Resources*.
#' doi:10.1111/1755-0998.13482
#'
#' @examples
#' ld_inv_ne_var(ne = 500, s = 50, n_pairs = 12000)
#' @export
ld_inv_ne_var <- function(ne, s, n_pairs) {
  check_positive(n_pairs, "n_pairs", allow_inf = FALSE)
  check_lengths(ne = ne, s = s, n_pairs = n_pairs)
  18 * ld_expected_r2(ne, s)^2 / n_pairs
}

#' Probability that one LD estimate falls on the correct side of a threshold
#'
#' Probability that a single LD estimate of Ne puts a population on the
#' correct side of `threshold`: above or below it, with no indeterminate
#' zone. It uses a normal approximation on the 1/Ne scale:
#' 1/N̂e ~ Normal(1/Ne, var), with the variance from [ld_inv_ne_var()].
#'
#' @inheritParams ld_inv_ne_var
#' @param threshold The Ne threshold (greater than 0 and finite). The default,
#'   500, is the threshold of headline indicator A.4 of the Kunming-Montreal
#'   Global Biodiversity Framework.
#'
#' @return A numeric vector of probabilities. It is `NA` where `ne` equals
#'   `threshold`, because neither side is then correct.
#'
#' @details An estimate of 1/N̂e at or below zero corresponds to an infinite
#'   (or negative) N̂e and counts as above the threshold. This is a screening
#'   approximation for an ideal population with unlinked loci. It ignores the
#'   skew of real estimates and the biases from linkage, age structure,
#'   population structure and missing data.
#'
#' @seealso [ld_decline_power()], [linkage_bias_factor()].
#' @examples
#' # A population of true Ne 600, sampled with 50 individuals:
#' ld_prob_correct_side(ne = 600, s = 50, n_pairs = 12000)
#'
#' # How accuracy near the threshold improves with sample size:
#' ld_prob_correct_side(ne = 400, s = c(30, 50, 100, 200), n_pairs = 12000)
#' @export
ld_prob_correct_side <- function(ne, s, n_pairs, threshold = 500) {
  check_positive(threshold, "threshold", allow_inf = FALSE)
  n <- check_lengths(ne = ne, s = s, n_pairs = n_pairs, threshold = threshold)
  sd <- sqrt(ld_inv_ne_var(ne, s, n_pairs))
  # P(1/N̂e < 1/threshold): estimate above the threshold or infinite.
  p_above <- stats::pnorm((1 / threshold - 1 / ne) / sd)
  ne <- rep_len(ne, n)
  threshold <- rep_len(threshold, n)
  out <- ifelse(ne > threshold, p_above, 1 - p_above)
  out[ne == threshold] <- NA_real_
  out
}

#' Power to detect a decline in Ne from two LD estimates
#'
#' Power of a one-sided Wald test for an increase in 1/Ne between two
#' independent samples, one before and one after a decline:
#' power = Φ((1/Ne2 - 1/Ne1) / sqrt(v1 + v2) - z(1 - alpha)), where v1 and v2
#' come from [ld_inv_ne_var()].
#'
#' @param ne1 Effective size before the decline (greater than 0).
#' @param decline Proportional decline, at least 0 and below 1, so that
#'   Ne2 = Ne1 × (1 - decline). With no decline the power equals `alpha`.
#' @param s Number of individuals sampled in the first round (at least 2).
#' @param n_pairs Effective number of independent locus pairs in the first
#'   round; see [ld_inv_ne_var()].
#' @param alpha One-sided significance level, above 0 and at most 0.5
#'   (default 0.05).
#' @param s2,n_pairs2 The same for the second round. They default to the
#'   first-round values.
#'
#' @return A numeric vector of power values.
#'
#' @details Each estimate is assumed to reflect the Ne of the generation that
#'   produced the sample, with LD at its new equilibrium after the decline,
#'   which takes about one to five generations for unlinked loci. Like
#'   [ld_prob_correct_side()], this is a screening approximation for an ideal
#'   population with unlinked loci.
#'
#' @examples
#' # Power to detect a halving of Ne from 500, with 100 individuals per round:
#' ld_decline_power(ne1 = 500, decline = 0.5, s = 100, n_pairs = 12000)
#' @export
ld_decline_power <- function(ne1, decline, s, n_pairs, alpha = 0.05,
                             s2 = s, n_pairs2 = n_pairs) {
  check_positive(ne1, "ne1")
  check_unit_interval(decline, "decline")
  check_numeric(alpha, "alpha")
  if (any(alpha <= 0 | alpha > 0.5)) {
    stop("`alpha` must be above 0 and at most 0.5.", call. = FALSE)
  }
  check_lengths(ne1 = ne1, decline = decline, s = s, n_pairs = n_pairs,
                alpha = alpha, s2 = s2, n_pairs2 = n_pairs2)
  ne2 <- ne1 * (1 - decline)
  sd <- sqrt(ld_inv_ne_var(ne1, s, n_pairs) + ld_inv_ne_var(ne2, s2, n_pairs2))
  stats::pnorm((1 / ne2 - 1 / ne1) / sd - stats::qnorm(1 - alpha))
}

#' Downward bias of LD estimates of Ne from physical linkage
#'
#' Expected ratio of an uncorrected LD estimate to the true Ne when loci sit
#' on a limited number of chromosomes: N̂e / Ne ≈ 0.098 + 0.219 ln(Chr)
#' (Waples, Larson and Waples 2016). To correct an estimate, divide it by this
#' factor.
#'
#' @param n_chromosomes Haploid number of chromosomes (at least 1). The fit
#'   covers 2 to 64 chromosomes; values outside that range give a warning.
#'
#' @return A numeric vector of bias factors (1 means no bias).
#'
#' @references
#' Waples RK, Larson WA, Waples RS (2016). Estimating contemporary effective
#' population size in non-model species using linkage disequilibrium across
#' thousands of loci. *Heredity* 117:233-240. doi:10.1038/hdy.2016.60
#'
#' @examples
#' linkage_bias_factor(c(4, 13, 29))
#'
#' # Correct an uncorrected estimate of 320 from a species with 12 chromosomes:
#' 320 / linkage_bias_factor(12)
#' @export
linkage_bias_factor <- function(n_chromosomes) {
  check_numeric(n_chromosomes, "n_chromosomes")
  if (any(!is.finite(n_chromosomes) | n_chromosomes < 1)) {
    stop("`n_chromosomes` must be finite and at least 1.", call. = FALSE)
  }
  if (any(n_chromosomes < 2 | n_chromosomes > 64)) {
    warning("The linkage bias formula was fitted for 2 to 64 chromosomes; ",
            "values outside that range are extrapolations.", call. = FALSE)
  }
  0.098 + 0.219 * log(n_chromosomes)
}

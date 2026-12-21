# Tier 1 analytic screen for the temporal method, and the combination of
# temporal and LD estimates. Published approximations only.

#' Expected temporal F (temporal method)
#'
#' Expected standardised variance in allele frequency, F, between two samples
#' taken `t` generations apart from a population of effective size `ne`. It
#' is the drift signal, t / (2 Ne), plus sampling noise from both samples,
#' 1 / (2 S0) + 1 / (2 St) (Nei and Tajima 1981; Waples 1989). Under sampling
#' plan I (individuals sampled before reproduction and not returned), the
#' noise is reduced by 1 / N, where N is the census size (Waples 1989).
#'
#' @param ne Effective population size over the interval (greater than 0;
#'   `Inf` is allowed and gives the sampling noise alone).
#' @param t Generations between the two samples (greater than 0).
#' @param s0,st Individuals sampled at the start and at the end (at least 2).
#'   `st` defaults to `s0`.
#' @param plan Sampling plan: `"II"` (the default; sampling after
#'   reproduction, or with replacement) or `"I"` (before reproduction,
#'   without replacement).
#' @param n_census Census size, required for plan I and ignored for plan II.
#'
#' @return A numeric vector of expected F values.
#'
#' @details With equal sample sizes S under plan II this reduces to
#'   E(F) = t / (2 Ne) + 1 / S, the form used by Waples (2026). The drift
#'   signal equals the sampling noise when t = 2 Ne / S, which is why temporal
#'   estimates of large Ne need many generations between samples.
#'
#' @references
#' Nei M, Tajima F (1981). Genetic drift and estimation of effective
#' population size. *Genetics* 98:625-640.
#'
#' Waples RS (1989). A generalized approach for estimating effective
#' population size from temporal changes in allele frequency. *Genetics*
#' 121:379-391.
#'
#' Waples RS (2026). *Molecular Ecology Resources*. doi:10.1111/1755-0998.70114
#'
#' @examples
#' temporal_expected_f(ne = 500, t = 1, s0 = 50)
#'
#' # The drift signal only matches the sampling noise after 2 Ne / S generations:
#' temporal_expected_f(ne = 500, t = 20, s0 = 50)
#' @export
temporal_expected_f <- function(ne, t, s0, st = s0, plan = c("II", "I"),
                                n_census = NULL) {
  plan <- match.arg(plan)
  check_positive(ne, "ne")
  check_positive(t, "t", allow_inf = FALSE)
  check_sample_size(s0, "s0")
  check_sample_size(st, "st")
  noise <- 1 / (2 * s0) + 1 / (2 * st)
  if (plan == "I") {
    if (is.null(n_census)) {
      stop("Sampling plan I needs `n_census`, the census size.", call. = FALSE)
    }
    check_positive(n_census, "n_census", allow_inf = FALSE)
    check_lengths(ne = ne, t = t, s0 = s0, st = st, n_census = n_census)
    noise <- noise - 1 / n_census
  } else {
    check_lengths(ne = ne, t = t, s0 = s0, st = st)
  }
  t / (2 * ne) + noise
}

#' Sampling variance of the inverse temporal estimate of Ne
#'
#' Approximate variance of 1/N̂e from the temporal method:
#' var(1/N̂e) = 8 E(F)² / (t² n'), where E(F) comes from
#' [temporal_expected_f()] and n' is the effective number of independent
#' alleles (Waples 2026). For unlinked SNPs, n' is the number of loci.
#'
#' @inheritParams temporal_expected_f
#' @param n_alleles Effective number of independent alleles, n' (greater than
#'   0 and finite). For biallelic SNPs on unlinked loci this is the number of
#'   loci; linkage makes it smaller.
#'
#' @return A numeric vector of variances on the 1/Ne scale.
#'
#' @references
#' Waples RS (2026). *Molecular Ecology Resources*. doi:10.1111/1755-0998.70114
#'
#' @seealso [combined_inv_ne_var()] to combine this with an LD estimate.
#' @examples
#' temporal_inv_ne_var(ne = 200, t = 1, s0 = 50, n_alleles = 5000)
#' @export
temporal_inv_ne_var <- function(ne, t, s0, n_alleles, st = s0, plan = c("II", "I"),
                                n_census = NULL) {
  check_positive(n_alleles, "n_alleles", allow_inf = FALSE)
  check_lengths(ne = ne, t = t, s0 = s0, n_alleles = n_alleles, st = st)
  ef <- temporal_expected_f(ne, t, s0, st, plan = plan, n_census = n_census)
  8 * ef^2 / (t^2 * n_alleles)
}

#' Variance of an inverse-variance combination of two estimates of 1/Ne
#'
#' Variance of the inverse-variance weighted mean of two independent
#' estimates of 1/Ne, such as an LD estimate and a temporal estimate:
#' 1 / (1/v1 + 1/v2). The combination is never less precise than the better
#' of the two. Waples (2026) found LD and temporal estimates nearly
#' uncorrelated, which this formula assumes.
#'
#' @param var1,var2 Variances of the two estimates on the 1/Ne scale, for
#'   example from [ld_inv_ne_var()] and [temporal_inv_ne_var()] (greater than
#'   0; `Inf` is allowed and means that estimate carries no information).
#'
#' @return A numeric vector of variances of the combined estimate.
#'
#' @references
#' Waples RS (2026). *Molecular Ecology Resources*. doi:10.1111/1755-0998.70114
#'
#' @examples
#' v_ld <- ld_inv_ne_var(ne = 200, s = 50, n_pairs = 12000)
#' v_t <- temporal_inv_ne_var(ne = 200, t = 1, s0 = 50, n_alleles = 5000)
#' v_both <- combined_inv_ne_var(v_ld, v_t)
#' 1 - v_both / v_ld  # share of the LD variance removed by combining
#' @export
combined_inv_ne_var <- function(var1, var2) {
  check_positive(var1, "var1")
  check_positive(var2, "var2")
  check_lengths(var1 = var1, var2 = var2)
  1 / (1 / var1 + 1 / var2)
}

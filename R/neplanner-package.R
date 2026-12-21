#' neplanner: plan genetic monitoring designs for effective population size
#'
#' Under development. Implemented so far:
#' - an analytic screen (Tier 1) for the linkage-disequilibrium method:
#'   [ld_prob_correct_side()], [ld_decline_power()] and their building blocks;
#' - the same screen for the temporal method, [temporal_expected_f()] and
#'   [temporal_inv_ne_var()], with [combined_inv_ne_var()] to combine the two
#'   methods;
#' - [ld_ne()], which estimates Ne from one sample of genotypes with the
#'   linkage-disequilibrium method;
#' - [simulate_wf()], a forward simulator of an ideal Wright-Fisher population
#'   with unlinked loci.
#'
#' @keywords internal
#' @useDynLib neplanner, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"

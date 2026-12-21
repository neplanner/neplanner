// Leave-one-out sums for the jackknife of ld_ne(), for data with missing
// genotypes. Same pairs, rules and arithmetic as ld_pair_totals(drop = k) in
// R/ld_estimate.R, which it replaces for speed: for every pair of loci it
// computes the full-sample sums once and then leaves out, in turn, each
// individual typed at both loci. Leaving out an individual not typed at both
// loci leaves the pair as it is in the full sample, so that contribution is
// added once and replaced only where it changes.
#include <Rcpp.h>
#include <algorithm>
#include <vector>

// As ld_passes(): does a locus pass a setting's frequency rule, given allele
// count `cnt` out of 2 * `nobs` gene copies?
static inline bool ld_passes_one(double cnt, double nobs, double pcrit, bool singletons) {
  const double minor = std::min(cnt, 2 * nobs - cnt);
  const bool poly = minor > 0;
  if (singletons) return poly && minor >= 2;
  if (pcrit > 0) return poly && minor / (2 * nobs) >= pcrit - 1e-12;
  return poly;
}

// r2 of a pair from its sums, as in ld_pair_totals(); returns false when the
// pair has a locus with no variance (den <= 1e-12) or fewer than 2 individuals.
static inline bool ld_pair_r2(double n, double sxi, double sxj, double sxxi, double sxxj,
                              double sxy, double& r2) {
  if (!(n >= 2)) return false;
  const double mi = sxi / n;
  const double mj = sxj / n;
  const double vi = sxxi / n - mi * mi;
  const double vj = sxxj / n - mj * mj;
  const double cv = sxy / n - mi * mj;
  const double den = vi * vj;
  if (!(den > 1e-12)) return false;
  const double f = n / (n - 1);
  r2 = std::min(cv * cv / den * (f * f), 1.0);
  return true;
}

// [[Rcpp::export]]
Rcpp::List ld_loo_sums_cpp(Rcpp::NumericMatrix x, Rcpp::IntegerMatrix obs,
                           Rcpp::IntegerMatrix locus_ok, Rcpp::NumericVector pcrit,
                           Rcpp::LogicalVector singletons, Rcpp::IntegerVector chromosome) {
  const int s_full = x.nrow();
  const int n_loci = x.ncol();
  const int n_set = pcrit.size();
  const bool by_chr = chromosome.size() > 0;
  const double* X = REAL(x);
  const int* O = INTEGER(obs);
  const int* LOK = INTEGER(locus_ok);
  const int* CHR = by_chr ? INTEGER(chromosome) : nullptr;

  Rcpp::NumericMatrix num(s_full, n_set);
  Rcpp::NumericMatrix wsum(s_full, n_set);
  std::vector<double> all_r2(n_set, 0.0), all_w(n_set, 0.0);
  std::vector<double> pc(n_set);
  std::vector<char> single(n_set), use(n_set);
  for (int s = 0; s < n_set; ++s) {
    pc[s] = pcrit[s];
    single[s] = singletons[s] == TRUE;
  }
  std::vector<char> any_ok(n_loci, 0);
  for (int i = 0; i < n_loci; ++i) {
    for (int s = 0; s < n_set; ++s) {
      if (LOK[i + static_cast<R_xlen_t>(s) * n_loci]) any_ok[i] = 1;
    }
  }
  std::vector<int> typed(s_full);

  for (int i = 0; i + 1 < n_loci; ++i) {
    if (!any_ok[i]) continue;
    if ((i & 63) == 0) Rcpp::checkUserInterrupt();
    const double* xi = X + static_cast<R_xlen_t>(i) * s_full;
    const int* oi = O + static_cast<R_xlen_t>(i) * s_full;
    for (int j = i + 1; j < n_loci; ++j) {
      if (!any_ok[j]) continue;
      if (by_chr && CHR[i] == CHR[j]) continue;
      bool any_use = false;
      for (int s = 0; s < n_set; ++s) {
        use[s] = LOK[i + static_cast<R_xlen_t>(s) * n_loci] && LOK[j + static_cast<R_xlen_t>(s) * n_loci];
        any_use = any_use || use[s];
      }
      if (!any_use) continue;
      const double* xj = X + static_cast<R_xlen_t>(j) * s_full;
      const int* oj = O + static_cast<R_xlen_t>(j) * s_full;
      double n = 0, sxi = 0, sxj = 0, sxxi = 0, sxxj = 0, sxy = 0;
      int n_typed = 0;
      for (int a = 0; a < s_full; ++a) {
        if (oi[a] && oj[a]) {
          const double u = xi[a];
          const double v = xj[a];
          n += 1;
          sxi += u;
          sxj += v;
          sxxi += u * u;
          sxxj += v * v;
          sxy += u * v;
          typed[n_typed++] = a;
        }
      }
      // The pair must be used in the full sample (pair-level rule there).
      any_use = false;
      for (int s = 0; s < n_set; ++s) {
        use[s] = use[s] && ld_passes_one(sxi, n, pc[s], single[s]) &&
                 ld_passes_one(sxj, n, pc[s], single[s]);
        any_use = any_use || use[s];
      }
      if (!any_use) continue;
      // Contribution when the individual left out is not typed at both loci.
      double r2_full = 0;
      const bool full_ok = ld_pair_r2(n, sxi, sxj, sxxi, sxxj, sxy, r2_full);
      const double w_full = n * n;
      if (full_ok) {
        for (int s = 0; s < n_set; ++s) {
          if (use[s]) {
            all_r2[s] += w_full * r2_full;
            all_w[s] += w_full;
          }
        }
      }
      // Individuals typed at both loci: leave each out in turn.
      for (int t = 0; t < n_typed; ++t) {
        const int k = typed[t];
        const double u = xi[k];
        const double v = xj[k];
        const double nn = n - 1;
        const double ci = sxi - u;
        const double cj = sxj - v;
        double r2 = 0;
        const bool ok = ld_pair_r2(nn, ci, cj, sxxi - u * u, sxxj - v * v, sxy - u * v, r2);
        for (int s = 0; s < n_set; ++s) {
          if (!use[s]) continue;
          double add_r2 = 0, add_w = 0;
          if (ok && ld_passes_one(ci, nn, pc[s], single[s]) && ld_passes_one(cj, nn, pc[s], single[s])) {
            add_r2 = nn * nn * r2;
            add_w = nn * nn;
          }
          if (full_ok) {
            add_r2 -= w_full * r2_full;
            add_w -= w_full;
          }
          const R_xlen_t at = k + static_cast<R_xlen_t>(s) * s_full;
          num[at] += add_r2;
          wsum[at] += add_w;
        }
      }
    }
  }
  for (int s = 0; s < n_set; ++s) {
    for (int k = 0; k < s_full; ++k) {
      const R_xlen_t at = k + static_cast<R_xlen_t>(s) * s_full;
      num[at] += all_r2[s];
      wsum[at] += all_w[s];
    }
  }
  return Rcpp::List::create(Rcpp::Named("num") = num, Rcpp::Named("wsum") = wsum);
}

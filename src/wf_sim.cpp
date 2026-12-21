// wf_sim.cpp -- neplanner's native Wright-Fisher simulator for unlinked loci,
// version 1.
//
// Model: diploid, monoecious, discrete generations; each offspring draws its two
// parents independently and uniformly with replacement (selfing with probability
// 1/N); at each locus each parent passes on either of its two copies with
// probability 1/2, independently across loci (free recombination). No mutation,
// selection or migration.
//
// Random numbers come from R's generator (R_unif_index() for integers, the
// source of sample(); unif_rand() for coin flips), so set.seed() makes a run
// reproducible. The draw order is part of the design; changing it is a new
// version:
//   1. the start's draws (see below);
//   2. for each generation t = 0, 1, ..., G: the samples taken at t, in order;
//      then, if t < G, the next generation, offspring by offspring: the two
//      parent indices, then the copy passed on at each locus by the first
//      parent, then by the second.
// Start draws: counts start (the neutral start), locus by locus, a partial
// Fisher-Yates choice of the copies that carry allele 1; frequencies start, copy
// by copy and within a copy locus by locus, one uniform draw per copy and locus;
// genotypes start, none. An adults sample is a partial Fisher-Yates choice of S
// individuals; an offspring sample draws each new offspring as above.

#include <Rcpp.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {

typedef std::vector<std::uint8_t> Copies;  // copy-major: copy c, locus l at c * L + l

inline int draw_index(int n) {
  return static_cast<int>(R_unif_index(static_cast<double>(n)));
}

inline bool coin() { return unif_rand() < 0.5; }

// One gamete from individual `ind` of `pop`, written to `out`.
inline void gamete(const Copies& pop, int ind, std::size_t n_loci, std::uint8_t* out) {
  const std::uint8_t* c0 = &pop[2 * static_cast<std::size_t>(ind) * n_loci];
  const std::uint8_t* c1 = c0 + n_loci;
  for (std::size_t l = 0; l < n_loci; ++l) out[l] = coin() ? c1[l] : c0[l];
}

// Copies of allele 1 at each locus.
void allele_counts(const Copies& pop, int n, std::size_t n_loci, std::vector<int>& count) {
  std::fill(count.begin(), count.end(), 0);
  for (std::size_t c = 0; c < 2 * static_cast<std::size_t>(n); ++c) {
    const std::uint8_t* row = &pop[c * n_loci];
    for (std::size_t l = 0; l < n_loci; ++l) count[l] += row[l];
  }
}

double mean_expected_het(const std::vector<int>& count, int n) {
  const double two_n = 2.0 * n;
  double h = 0.0;
  for (std::size_t l = 0; l < count.size(); ++l) {
    const double p = count[l] / two_n;
    h += 2.0 * p * (1.0 - p);
  }
  return h / static_cast<double>(count.size());
}

}  // namespace

// Arguments are checked by simulate_wf(), which is the only caller.
// sizes: N for generations 0..G. start_mode: 1 counts, 2 frequencies, 3 genotypes.
// [[Rcpp::export]]
Rcpp::List wf_sim_cpp(Rcpp::IntegerVector sizes, int n_loci, int start_mode,
                      Rcpp::NumericVector start_p, Rcpp::IntegerVector start_counts,
                      Rcpp::IntegerMatrix start_genotypes, Rcpp::IntegerVector sample_at,
                      int sample_size, int n_samples, bool from_offspring, bool track) {
  const int G = sizes.size() - 1;
  const std::size_t L = static_cast<std::size_t>(n_loci);
  const int n_max = *std::max_element(sizes.begin(), sizes.end());
  Copies pop(2 * static_cast<std::size_t>(n_max) * L, 0);
  Copies next(2 * static_cast<std::size_t>(n_max) * L, 0);
  std::vector<int> count(L, 0);

  // ---- the start ------------------------------------------------------------
  const int n0 = sizes[0];
  const int two_n0 = 2 * n0;
  if (start_mode == 1) {
    std::vector<int> idx(two_n0);
    for (std::size_t l = 0; l < L; ++l) {
      for (int j = 0; j < two_n0; ++j) idx[j] = j;
      const int k = start_counts[l];
      for (int j = 0; j < k; ++j) {
        const int r = j + draw_index(two_n0 - j);
        std::swap(idx[j], idx[r]);
        pop[static_cast<std::size_t>(idx[j]) * L + l] = 1;
      }
    }
  } else if (start_mode == 2) {
    for (int c = 0; c < two_n0; ++c) {
      std::uint8_t* row = &pop[static_cast<std::size_t>(c) * L];
      for (std::size_t l = 0; l < L; ++l) row[l] = unif_rand() < start_p[l] ? 1 : 0;
    }
  } else {
    for (int i = 0; i < n0; ++i) {
      std::uint8_t* c0 = &pop[2 * static_cast<std::size_t>(i) * L];
      std::uint8_t* c1 = c0 + L;
      for (std::size_t l = 0; l < L; ++l) {
        const int g = start_genotypes(i, l);
        c0[l] = g >= 1 ? 1 : 0;
        c1[l] = g == 2 ? 1 : 0;
      }
    }
  }
  allele_counts(pop, n0, L, count);
  Rcpp::NumericVector start_freq(L);
  for (std::size_t l = 0; l < L; ++l) start_freq[l] = count[l] / static_cast<double>(two_n0);

  // ---- generations, with samples ----------------------------------------------
  std::vector<bool> sample_here(G + 1, false);
  for (int s = 0; s < sample_at.size(); ++s) sample_here[sample_at[s]] = true;
  Rcpp::List samples;
  std::vector<int> sample_gen, sample_num;
  Rcpp::NumericVector het(track ? G + 1 : 0), kbar(track ? G : 0), vk(track ? G : 0);
  std::vector<int> gametes;
  std::vector<std::uint8_t> g0(L), g1(L);
  std::vector<int> idx(n_max);

  for (int t = 0; t <= G; ++t) {
    const int n = sizes[t];
    if (track) {
      if (t > 0) allele_counts(pop, n, L, count);
      het[t] = mean_expected_het(count, n);
    }
    if (sample_here[t]) {
      for (int s = 0; s < n_samples; ++s) {
        Rcpp::IntegerMatrix geno(sample_size, n_loci);
        if (from_offspring) {
          for (int j = 0; j < sample_size; ++j) {
            const int a = draw_index(n);
            const int b = draw_index(n);
            gamete(pop, a, L, g0.data());
            gamete(pop, b, L, g1.data());
            for (std::size_t l = 0; l < L; ++l) geno(j, l) = g0[l] + g1[l];
          }
        } else {
          for (int j = 0; j < n; ++j) idx[j] = j;
          for (int j = 0; j < sample_size; ++j) {
            const int r = j + draw_index(n - j);
            std::swap(idx[j], idx[r]);
            const std::uint8_t* c0 = &pop[2 * static_cast<std::size_t>(idx[j]) * L];
            const std::uint8_t* c1 = c0 + L;
            for (std::size_t l = 0; l < L; ++l) geno(j, l) = c0[l] + c1[l];
          }
        }
        samples.push_back(geno);
        sample_gen.push_back(t);
        sample_num.push_back(s + 1);
      }
    }
    if (t < G) {
      const int n_next = sizes[t + 1];
      if (track) gametes.assign(n, 0);
      for (int i = 0; i < n_next; ++i) {
        const int a = draw_index(n);
        const int b = draw_index(n);
        std::uint8_t* o0 = &next[2 * static_cast<std::size_t>(i) * L];
        gamete(pop, a, L, o0);
        gamete(pop, b, L, o0 + L);
        if (track) {
          ++gametes[a];
          ++gametes[b];
        }
      }
      if (track) {
        const double m = 2.0 * n_next / n;
        double v = 0.0;
        for (int i = 0; i < n; ++i) v += (gametes[i] - m) * (gametes[i] - m);
        kbar[t] = m;
        vk[t] = v / n;
      }
      pop.swap(next);
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("samples") = samples,
      Rcpp::Named("sample_generation") = Rcpp::wrap(sample_gen),
      Rcpp::Named("sample_number") = Rcpp::wrap(sample_num),
      Rcpp::Named("start_frequencies") = start_freq,
      Rcpp::Named("heterozygosity") = het,
      Rcpp::Named("gametes_mean") = kbar,
      Rcpp::Named("gametes_var") = vk);
}

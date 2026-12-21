# neplanner 0.0.0.9007

* No function gives different results. The documentation, the comments and the tests' descriptions no longer point to files outside the package, and the package help page (`?neplanner`) now lists `ld_ne()` and `simulate_wf()`.
* The package check on GitHub Actions also runs on Windows and macOS, and with the development and the previous version of R, when the repository is public. In a private repository it still runs on Linux with the current R only.
* Entries below name scripts in `dev/`. These are the development checks behind the statements. They are kept with the project's development records, not in the public repository, and are not part of the package.

# neplanner 0.0.0.9006

* `simulate_wf()`, the native forward simulator, version 1: an ideal Wright-Fisher population (diploid, monoecious, random selfing) with unlinked biallelic loci, in compiled code using R's random number generator, so `set.seed()` makes runs reproducible. Four starts (the neutral frequency spectrum, uniform frequencies, given frequencies or given genotypes), samples of adults or of new offspring in any generations, a size for each generation, and an optional record of heterozygosity and of the gametes each individual passed on, with the realised Ne they imply.
* Its sanity checks (`dev/simulate_wf_sanity_v1.R`), with settings and tolerances fixed before they ran, all pass at N = 100: heterozygosity after 100 generations is 0.6056 of its start against the exact 0.6058; the drift part of r² between unlinked loci is 0.989 (neutral start) and 0.974 (uniform start) times 1/(3N), within ±10%; and the variance of gametes per parent is 1.984 against 1.98.

# neplanner 0.0.0.9005

* `ld_ne()`'s jackknife no longer re-runs the estimator once per individual, and gives the same results. With complete data the leave-one-out values follow from the full-sample correlations, with the pairs whose r² could reach its cap recomputed exactly; with missing genotypes, compiled code (Rcpp) computes each pair's sums once and leaves out each individual typed at both loci in turn. One estimate with its interval at S = 200 and 5,000 SNPs now takes 8 s instead of 41 minutes, and at S = 50 with 10% missing genotypes 12 s instead of 4.4 minutes (`dev/ld_ne_timing_v2.R`). The package now has compiled code and imports Rcpp.
* Checked against the previous route on the 20 reference data sets and the linked one (`dev/ld_ne_fast_jackknife_check_v1.R`): the counts of pairs are the same, and estimates, limits and degrees of freedom agree within 2e-11 relative, apart from one upper limit near infinity (758,907.266 against 758,907.267, 1.2e-9). That limit is ill conditioned: its degrees of freedom differ by 2e-12. The check's own threshold of 1e-9, set before it ran, therefore marks it as different.
* With complete data the point estimate is also computed from the full-sample correlations, in the same pass.

# neplanner 0.0.0.9004

* `ld_ne()`'s jackknife follows a new leave-one-out rule for missing data. Only pairs used in the full sample enter; in each leave-one-out sample a pair is dropped if it fails the frequency rule among the remaining individuals or has a locus with no variance there; and leave-one-out values are averaged with weights n². On the 20 reference data sets the jackknife's effective degrees of freedom now agree with NeEstimator's within its rounding in all 100 results (missing data: 45 of 45, from 36), and its limits within 0.5%, apart from upper limits near infinity. The rule was chosen on those data sets, so it still needs confirming on fresh ones. Results for complete data are unchanged.
* Leave-one-out sums are computed by subtracting the left-out individual from the full-sample sums.

# neplanner 0.0.0.9003

* `ld_ne()` estimates Ne from one sample of SNP genotypes with the linkage-disequilibrium method as NeEstimator 2.x implements it under random mating. It gives parametric and jackknife (Jones et al. 2016) intervals, handles missing genotypes, and can restrict to pairs of loci on different chromosomes. Checked against NeEstimator on 20 reference data sets and one linked data set: pair counts are the same, r² agrees within 1e-6, point estimates and parametric limits agree with NeEstimator's to its printed precision, and jackknife limits within 0.6%, apart from upper limits near infinity (see `?ld_ne`). The scripts in `dev/` document the checks.

# neplanner 0.0.0.9002

* Tier 1 functions for the temporal method: `temporal_expected_f()` (sampling plans I and II) and `temporal_inv_ne_var()`. `combined_inv_ne_var()` combines a temporal estimate with an LD estimate by inverse-variance weighting.

# neplanner 0.0.0.9001

* First analytic (Tier 1) functions for the linkage-disequilibrium method: `ld_expected_r2()`, `ld_inv_ne_var()`, `ld_prob_correct_side()`, `ld_decline_power()` and `linkage_bias_factor()`. Their tests reproduce, cell by cell, reference tables worked out from the formulas of Waples (2026) before the functions were written.

# neplanner 0.0.0.9000

* The package check on GitHub Actions can now also be started by hand from the Actions tab ("Run workflow").
* Empty package skeleton with an automatic package check on GitHub Actions (10 November 2026). No functions yet.

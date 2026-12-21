# neplanner

Plan genetic monitoring before you sample. Can your design detect a decline in effective population size (Ne)? Can it tell whether Ne is above or below 500?

> **Status: development version 0.0.0.9007, not a release.** The functions below work and are tested. The validation that the project requires before a release is only partly done (see [Validation](#validation)), and function names and arguments may still change.

## What works today

| Function | What it does |
|---|---|
| `ld_prob_correct_side()` | Probability that one linkage-disequilibrium (LD) estimate of Ne falls on the correct side of a threshold such as 500 |
| `ld_decline_power()` | Power to detect a decline in Ne from two LD estimates, one before and one after |
| `ld_expected_r2()`, `ld_inv_ne_var()` | The building blocks of those two: the expected r² between unlinked loci and the sampling variance of 1/N̂e |
| `linkage_bias_factor()` | How far physical linkage pulls LD estimates down, by chromosome number |
| `temporal_expected_f()`, `temporal_inv_ne_var()` | The same building blocks for the temporal method, under sampling plans I and II |
| `combined_inv_ne_var()` | Variance of an inverse-variance combination of two estimates of 1/Ne |
| `ld_ne()` | Estimates Ne from one sample of SNP genotypes with the LD method as NeEstimator 2.x (Do et al. 2014) implements it, with parametric and jackknife confidence intervals |
| `simulate_wf()` | Simulates an ideal Wright–Fisher population with unlinked loci and draws samples from it |

The first eight functions are an analytic screen: published approximations that answer almost instantly. Apart from `linkage_bias_factor()`, which gives the bias from physical linkage, they assume an ideal population with unlinked loci. They ignore the skew of real estimates and the biases from age structure, population structure and missing data, so treat their answers as a first screen.

## Install

neplanner is not on CRAN. Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("neplanner/neplanner")
```

The package contains C++ code, so installing it needs a compiler: Rtools on Windows, or the Xcode command-line tools on macOS.

## A first example

```r
library(neplanner)

# Before sampling. A population has a true Ne of 400. How often would one LD
# estimate put it on the correct side of 500, with 30, 50, 100 or 200
# individuals and 12,000 effectively independent pairs of loci?
round(ld_prob_correct_side(ne = 400, s = c(30, 50, 100, 200), n_pairs = 12000), 2)
#> [1] 0.64 0.73 0.88 0.99

# Power to detect a 50% decline from Ne 500 with the same designs:
round(ld_decline_power(ne1 = 500, decline = 0.5, s = c(30, 50, 100, 200),
                       n_pairs = 12000), 2)
#> [1] 0.27 0.52 0.95 1.00

# Simulate a population of 100 for 20 generations, sample 50 individuals at
# 500 loci, and estimate Ne from the sample:
set.seed(1)
sim <- simulate_wf(pop_size = 100, generations = 20, n_loci = 500,
                   sample_size = 50)
ld_ne(sim$samples[[1]], pcrit = 0.05)
```

`n_pairs` is the number of effectively independent pairs of loci, which is far smaller than the number of pairs of SNPs when loci share chromosomes. Each function's help page gives its formula, its source and its limits.

## What it will do

For a stated species and a candidate monitoring design, neplanner will answer three questions.

1. **Decline detection.** What is the probability of detecting a decline of X% in Ne within k generations? How often does the same design raise a false alarm when nothing has changed?
2. **Threshold classification.** How often does an Ne estimate put a population on the correct side of a threshold, and how often is the honest answer "indeterminate"? Example thresholds are 500 (indicator A.4 of the Kunming–Montreal Global Biodiversity Framework) and 50.
3. **Allocation.** Where does extra effort pay most: more individuals, more SNPs or another sampling round?

It will answer them in two tiers:

- **Tier 1, an analytic screen,** which exists today (the first eight functions above).
- **Tier 2, simulation.** A simulator with explicit chromosomes, with the estimators applied to simulated samples. `simulate_wf()` is its first version, for unlinked loci.

**Planned scope of version 1:**
- diploid, outcrossing species;
- discrete and overlapping generations;
- a finite karyotype (chromosome number and lengths);
- island-model population structure;
- missing data treated as a reduced sample size.

**Later:** selfing, clonality and seed banks; age-structured simulation; genotype error from low-coverage sequencing.

**Out of scope:** polyploidy, selection and mutation.

## Validation

**Checked so far:**

- **The analytic functions.** The tests compare them, cell by cell, with reference tables that were worked out from the formulas of Waples (2026) before the functions were written. This checks that the formulas are coded correctly. It does not check that the approximations are accurate.
- **`ld_ne()`.** It was checked against NeEstimator 2.x on 20 simulated reference data sets and on one data set with linked loci:
  - the counts of pairs are the same;
  - r² agrees within 1e-6 (NeEstimator computes in single precision), and the point estimates and the parametric limits agree to NeEstimator's printed precision;
  - the jackknife limits agree within 0.5%, apart from upper limits above 30,000, which are ill conditioned.

  With missing genotypes, the leave-one-out rule was chosen to reproduce NeEstimator's output on those data sets. `?ld_ne` gives the details and the limits of the agreement.
- **`simulate_wf()`.** Its sanity checks pass at N = 100: the decay of heterozygosity, the drift part of r² between unlinked loci, and the variance in the number of gametes per parent (see `NEWS.md`).

**Not done yet:**

- a comparison of `ld_ne()` with a second independent implementation;
- the reproduction of published simulation benchmarks, to tolerances fixed in advance;
- a simulator with linked loci, and estimators for the temporal method.

Before any release, the planner must pass these checks. Until then, check any number that matters to you against an established tool.

## How neplanner is developed

Louis Lax-Roseman designs neplanner and decides what goes into it. Each part starts from a written design that fixes the methods, the checks and their tolerances before the code is run. Most of the code, the tests and the documentation were written with an AI coding assistant (Claude Code, from Anthropic) working to those designs. Apart from the first empty skeleton, each change went into the package through a pull request that Louis merged. The reference data sets were simulated, and NeEstimator 2.x was run on them, in jobs that an AI research agent ran to written specifications. The reference values are NeEstimator's own output.

Versions up to 0.0.0.9007 were developed in a private repository, together with the project's planning documents and unpublished studies. This repository starts from a clean copy of the package at that version, and development continues here in the open.

## Citing neplanner

Use the "Cite this repository" button on GitHub, or run `citation("neplanner")` in R, and say which version you used. A DOI will be added at the first release.

## Contact

Louis Lax-Roseman, University of British Columbia. Please report problems and ask questions through the [issue tracker](https://github.com/neplanner/neplanner/issues). The maintainer's address is in `DESCRIPTION`.

## Licence

GPL (>= 3). See `LICENSE.md`.

## References

Do C, Waples RS, Peel D, Macbeth GM, Tillett BJ, Ovenden JR (2014) NeEstimator v2: re-implementation of software for the estimation of contemporary effective population size (Ne) from genetic data. *Molecular Ecology Resources* 14(1): 209–214. doi:10.1111/1755-0998.12157

Waples RS (2026) Combining multiple genetic estimates of Ne. *Molecular Ecology Resources*. doi:10.1111/1755-0998.70114

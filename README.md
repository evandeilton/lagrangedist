# lagrangedist

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/evandeilton/lagrangedist/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/evandeilton/lagrangedist/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/evandeilton/lagrangedist/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/evandeilton/lagrangedist/actions/workflows/pkgdown.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

**Website: <https://evandeilton.github.io/lagrangedist/>**, with the
[help pages](https://evandeilton.github.io/lagrangedist/reference/) and the [articles](https://evandeilton.github.io/lagrangedist/articles/).

Discrete distributions for counts and bounded counts described by Consul and
Famoye (2006), [doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6).

| Functions | Distribution | Support |
|---|---|---|
| `dlkd`, `plkd`, `qlkd`, `rlkd` | Lagrangian Katz (LKD) | 0, 1, 2, ..., or finite |
| `dzilkd`, `pzilkd`, `qzilkd`, `rzilkd` | Zero-inflated LKD | 0, 1, 2, ..., or finite |
| `dqbd2`, `pqbd2`, `qqbd2`, `rqbd2` | Quasi-binomial type II | 0, ..., size |
| `dqpd2`, `pqpd2`, `qqpd2`, `rqpd2` | Quasi-Polya type II | 0, ..., size |

## Installation

```r
# install.packages("remotes")
remotes::install_github("evandeilton/lagrangedist")
```

Installation from source requires a C++ compiler.

## Lagrangian Katz

The mean is `mu` and the variance is `phi * mu` when
`phi >= max(1 - beta, 1 / (1 - beta))`.

```r
library(lagrangedist)

y <- 0:500
f <- dlkd(y, mu = 3, phi = 2, beta = 0.3)
c(total = sum(f), mean = sum(y * f), variance = sum((y - 3)^2 * f))

qlkd(c(0.25, 0.5, 0.75), mu = 3, phi = 2, beta = 0.3)
set.seed(1)
rlkd(10, mu = 3, phi = 2, beta = 0.3)
```

For smaller `phi`, including underdispersion, use `truncate = TRUE`. The
truncated distribution does not in general have mean `mu` and variance
`phi * mu`.

```r
f <- dlkd(0:100, mu = 0.3, phi = 0.4, truncate = TRUE)
c(total = sum(f), mean = sum((0:100) * f))
```

## Zero-inflated Lagrangian Katz

```r
dzilkd(0:4, mu = 3, phi = 2, pi = 0.2)
pzilkd(3, mu = 3, phi = 2, pi = 0.2)
```

## Quasi-binomial and quasi-Polya type II

The mean is `size * prob` for all admissible dispersion parameters.

```r
dqbd2(0:10, size = 10, prob = 0.3, s = 0.05)
dqpd2(0:10, size = 10, prob = 0.3, s = 0.05, r = 0.02)
```

## C++ headers

Packages can call the scalar functions directly. Add to `DESCRIPTION`:

```
Imports: Rcpp
LinkingTo: Rcpp, RcppArmadillo, lagrangedist
SystemRequirements: C++17
```

to `NAMESPACE`:

```
importFrom(Rcpp, sourceCpp)
```

and, to `src/Makevars` and `src/Makevars.win`, the libraries used by the headers:

```
PKG_LIBS = $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)
```

Then include the header:

```cpp
// [[Rcpp::depends(RcppArmadillo, lagrangedist)]]
#include <RcppArmadillo.h>
#include <lagrangedist.h>

// Log mass of the Lagrangian Katz distribution and its gradient
// with respect to (mu, phi, beta)
// [[Rcpp::export]]
Rcpp::List lkd_score(int y, double mu, double phi, double beta) {
  lagrangedist::lkd::ObsDerivs d =
    lagrangedist::lkd::derivs_orth(y, mu, phi, beta, 1);
  return Rcpp::List::create(
    Rcpp::Named("logpmf") = d.ll,
    Rcpp::Named("gradient") =
      Rcpp::NumericVector::create(d.g_mu, d.g_phi, d.g_beta));
}
```

See `?lagrangedist` for the available functions.

## Vignettes

The introduction is `vignette("lagrangedist")`. `vignette("fitting-counts")` fits count data
by maximum likelihood, and `vignette("cpp-interface")` uses the C++ headers in another
package. To have them in R, install with `build_vignettes = TRUE`.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
Birkhäuser, Boston.

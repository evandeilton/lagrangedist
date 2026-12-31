# Using the C++ interface in another package

A package with a likelihood of its own, such as a regression, a mixture
or a model with random effects, evaluates a log mass function and its
derivatives many times. The headers of lagrangedist provide both as
scalar C++ functions. This vignette builds one example with them: a
regression for overdispersed counts, with its gradient and Hessian,
fitted from R. It then shows what changes when the distribution is
truncated, and how the derivatives of the bounded distributions are
used. The distributions are introduced in
[`vignette("lagrangedist")`](https://evandeilton.github.io/lagrangedist/articles/lagrangedist.md),
and
[`?lagrangedist`](https://evandeilton.github.io/lagrangedist/reference/lagrangedist-package.md)
lists the functions of the interface.

## Setting up the package

The headers are found through `LinkingTo`, so lagrangedist must be
installed when the package is compiled. They use the C++17 standard,
Rcpp and RcppArmadillo, and need the LAPACK and BLAS libraries. For a
package called `mypkg`, the file `DESCRIPTION` contains these fields.

    Imports: Rcpp
    LinkingTo: Rcpp, RcppArmadillo, lagrangedist
    SystemRequirements: C++17

The file `NAMESPACE` loads the compiled code and imports one function of
Rcpp, so that Rcpp is loaded first. Add an `export()` line for each
function that users call.

    useDynLib(mypkg, .registration = TRUE)
    importFrom(Rcpp, sourceCpp)
    export(lkd_nll)

The files `src/Makevars` and `src/Makevars.win` have the same line.

    PKG_LIBS = $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)

The C++ code goes to a file in `src`, such as `src/likelihood.cpp`, and
[`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html),
called in the package directory, writes the R functions for everything
marked `Rcpp::export`. Run it again when a signature changes.

## The C++ code

This section has all the C++ code of the vignette. The two attributes at
the top are for
[`Rcpp::sourceCpp()`](https://rdrr.io/pkg/Rcpp/man/sourceCpp.html),
which compiles the file here; in a package the fields above do their
work. The function `lkd_nll()` is the regression, explained below, and
the others pass the results of the headers to R. Each one is easier to
read together with the section that calls it.

``` cpp
// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::depends(RcppArmadillo, lagrangedist)]]
#include <RcppArmadillo.h>
#include <lagrangedist.h>

namespace lkd = lagrangedist::lkd;
namespace qpd2 = lagrangedist::qpd2;

// Symmetric matrix from its upper triangle, by rows
arma::mat symmetric(double a, double b, double c, double d, double e, double f) {
  return arma::mat{{a, b, c}, {b, d, e}, {c, e, f}};
}

// Log mass at one count
// [[Rcpp::export]]
double lkd_logmass(int y, double mu, double phi, double beta) {
  return lkd::logpmf_orth(y, mu, phi, beta);
}

// Log mass at one count with its derivatives in (mu, phi, beta)
// [[Rcpp::export]]
Rcpp::List lkd_derivs(int y, double mu, double phi, double beta) {
  const lkd::ObsDerivs d = lkd::derivs_orth(y, mu, phi, beta, 2);
  return Rcpp::List::create(
    Rcpp::Named("valid") = d.valid,
    Rcpp::Named("value") = d.ll,
    Rcpp::Named("gradient") = Rcpp::NumericVector::create(d.g_mu, d.g_phi, d.g_beta),
    Rcpp::Named("hessian") = symmetric(d.h_mumu, d.h_muphi, d.h_mubeta,
                                       d.h_phiphi, d.h_phibeta, d.h_betabeta));
}

// Negative log-likelihood of the regression at theta = (gamma, delta, beta), with
// mu = exp(X gamma) and phi = (1 + exp(delta)) / (1 - beta)
// [[Rcpp::export]]
Rcpp::List lkd_nll(const arma::vec& theta, const Rcpp::IntegerVector& y,
                   const arma::mat& X, int order) {
  const arma::uword n = X.n_rows, k = X.n_cols;
  if (theta.n_elem != k + 2 || static_cast<arma::uword>(y.size()) != n || k == 0)
    Rcpp::stop("the dimensions of 'theta', 'y' and 'X' do not agree");

  const arma::vec eta = X * theta.head(k);
  const double e = std::exp(theta[k]), beta = theta[k + 1], omb = 1.0 - beta;
  const double phi = (1.0 + e) / omb;

  // Columns of J: derivatives of mu, phi and beta with respect to theta
  arma::mat J(k + 2, 3, arma::fill::zeros);
  J(k, 1) = e / omb;
  J(k + 1, 1) = phi / omb;
  J(k + 1, 2) = 1.0;

  double value = 0.0;
  arma::vec g(k + 2, arma::fill::zeros);
  arma::mat H(k + 2, k + 2, arma::fill::zeros);
  for (arma::uword i = 0; i < n; ++i) {
    if (i % 1024 == 0) Rcpp::checkUserInterrupt();
    const double mu = std::exp(eta[i]);
    const lkd::ObsDerivs d = lkd::derivs_orth(y[i], mu, phi, beta, order);
    if (!d.valid) { // the derivative fields cannot be used
      value = R_PosInf;
      g.fill(R_NaN);
      H.fill(R_NaN);
      break;
    }
    value -= d.ll;
    if (order < 1) continue;

    J.submat(0, 0, k - 1, 0) = mu * X.row(i).t();
    g -= J * arma::vec{d.g_mu, d.g_phi, d.g_beta};
    if (order < 2) continue;

    H -= J * symmetric(d.h_mumu, d.h_muphi, d.h_mubeta,
                       d.h_phiphi, d.h_phibeta, d.h_betabeta) * J.t();
    // Second derivatives of mu and phi with respect to theta
    H.submat(0, 0, k - 1, k - 1) -= d.g_mu * mu * X.row(i).t() * X.row(i);
    H(k, k) -= d.g_phi * e / omb;
    H(k, k + 1) -= d.g_phi * e / (omb * omb);
    H(k + 1, k) -= d.g_phi * e / (omb * omb);
    H(k + 1, k + 1) -= d.g_phi * 2.0 * phi / (omb * omb);
  }
  return Rcpp::List::create(
    Rcpp::Named("value") = value,
    Rcpp::Named("gradient") = Rcpp::NumericVector(g.begin(), g.end()),
    Rcpp::Named("hessian") = H);
}

// Truncated and normalized form; a positive cap is an upper truncation point
// [[Rcpp::export]]
Rcpp::List lkd_trunc(int y, double mu, double phi, double beta, int cap = -1) {
  const lkd::TruncEval d = lkd::eval_trunc_orth(y, mu, phi, beta, 2, cap);
  return Rcpp::List::create(
    Rcpp::Named("valid") = d.valid,
    Rcpp::Named("value") = d.ll_trunc,
    Rcpp::Named("last") = d.t_used,
    Rcpp::Named("log.constant") = d.log_Kt,
    Rcpp::Named("mean") = d.mu_t,
    Rcpp::Named("variance") = d.var_t,
    Rcpp::Named("gradient") = Rcpp::NumericVector::create(d.g_mu, d.g_phi, d.g_beta),
    Rcpp::Named("hessian") = symmetric(d.h_mumu, d.h_muphi, d.h_mubeta,
                                       d.h_phiphi, d.h_phibeta, d.h_betabeta));
}

// Quasi-Polya type II: log mass with its derivatives in (p, s, r)
// [[Rcpp::export]]
Rcpp::List qpd2_derivs(int y, int size, double p, double s, double r) {
  const qpd2::QPD2Deriv d = qpd2::qpd2_deriv_scalar(y, size, p, s, r, 2);
  return Rcpp::List::create(
    Rcpp::Named("valid") = d.valid,
    Rcpp::Named("value") = d.ll,
    Rcpp::Named("gradient") = Rcpp::NumericVector::create(d.dp, d.ds, d.dr),
    Rcpp::Named("hessian") = symmetric(d.dpp, d.dps, d.dpr, d.dss, d.dsr, d.drr));
}
```

## One count

The simplest call is the log mass of the Lagrangian Katz distribution
(LKD) at one count. `logpmf_orth()` takes the count and
`(mu, phi, beta)`, and gives the value of
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md).

``` r

library(lagrangedist)
c(header = lkd_logmass(4, mu = 3, phi = 2, beta = 0.3),
  dlkd = dlkd(4, mu = 3, phi = 2, beta = 0.3, log = TRUE))
#>    header      dlkd 
#> -2.143587 -2.143587
```

`derivs_orth()` returns a structure. The field `ll` is the log mass,
`g_mu`, `g_phi` and `g_beta` are the first derivatives, and the six
fields from `h_mumu` to `h_betabeta` are the second derivatives. The
last argument is the order: 0 for the value, 1 to add the gradient and 2
to add the Hessian. The fields above the requested order are zero.

``` r

d <- lkd_derivs(4, mu = 3, phi = 2, beta = 0.3)
signif(d$gradient, 4)
#> [1]  0.2668000 -0.2666000 -0.0001667
signif(d$hessian, 4)
#>          [,1]      [,2]      [,3]
#> [1,] -0.24730 -0.017420 -0.029060
#> [2,] -0.01742  0.129000 -0.007265
#> [3,] -0.02906 -0.007265 -0.006418
```

The field `valid` must be read before the others. It is false for
parameters outside the parameter space, for a negative count, which
includes the integer `NA`, for a count after the end of a finite
support, and when a requested derivative is not a finite double. The
derivatives of an invalid result can be zero, which an optimizer would
take for a stationary point.

``` r

str(lkd_derivs(4, mu = 3, phi = 2, beta = 1.2)[c("valid", "value", "gradient")])
#> List of 3
#>  $ valid   : logi FALSE
#>  $ value   : num -Inf
#>  $ gradient: num [1:3] 0 0 0
```

A valid result is not always the logarithm of a probability. For `phi`
below `max(1 - beta, 1 / (1 - beta))` the function differentiates the
formula of the mass, which is then not normalized. A model has to keep
`phi` at or above this minimum or use the truncated form.

## From the count to the regression

The regression needs derivatives with respect to its own parameters. The
model has `mu[i] = exp(X[i, ] %*% gamma)`, one `phi` and one `beta`.
Since `beta` and `-beta / (1 - beta)` give the same distribution,
`0 <= beta < 1` is enough. There the minimum of `phi` is
`1 / (1 - beta)`, and

\phi = \frac{1 + e^{\delta}}{1 - \beta}

is above it for every real \delta. The negative binomial of type 1 is
the limit \delta \to -\infty, and `beta = 0` is the generalized Poisson.
By the chain rule, the contribution of one count with row x to the
gradient of the log-likelihood is

\frac{\partial \ell}{\partial \gamma} = \ell\_\mu\\ \mu\\ x, \qquad
\frac{\partial \ell}{\partial \delta} = \ell\_\phi \frac{e^{\delta}}{1 -
\beta}, \qquad \frac{\partial \ell}{\partial \beta} = \ell\_\beta +
\ell\_\phi \frac{\phi}{1 - \beta},

where the subscripts are the derivatives returned by the header. The
last expression has two terms because `phi` depends on `beta`. In
`lkd_nll()` these factors are the matrix `J`, and the Hessian is
`J h J'`, with `h` the Hessian returned by the header, plus the first
derivatives multiplied by the second derivatives of `mu` and `phi`. An
invalid count makes the objective infinite, so that the optimizer
rejects the step.

The data are simulated, with known parameters.

``` r

set.seed(1)
n <- 1000
X <- cbind(intercept = 1, x = runif(n, -1, 1), group = rep(0:1, length.out = n))
truth <- c(intercept = 1.2, x = 0.7, group = -0.5, delta = 0, beta = 0.7)
mu <- exp(drop(X %*% truth[1:3]))
y <- rlkd(n, mu, phi = (1 + exp(truth[["delta"]])) / (1 - 0.7), beta = 0.7)
```

[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) accepts the gradient,
the Hessian and the bounds of `beta`. A Poisson regression gives the
starting values of `gamma`. The search starts at an inner value of
`beta` for a reason. The two representations of `beta` make `g_beta`
zero at `beta = 0`, so the whole gradient vanishes at the best
generalized Poisson fit, even where a positive `beta` is better. A fit
that ends at `beta = 0` should be repeated from another start.

``` r

nll <- function(th) lkd_nll(th, y, X, 0)$value
gradient <- function(th) lkd_nll(th, y, X, 1)$gradient
hessian <- function(th) lkd_nll(th, y, X, 2)$hessian

start <- c(glm.fit(X, y, family = poisson())$coefficients, delta = 0, beta = 0.3)
fit <- nlminb(start, nll, gradient, hessian,
              lower = c(-Inf, -Inf, -Inf, -Inf, 0),
              upper = c(Inf, Inf, Inf, Inf, 0.95)) # phi is infinite at beta = 1
c(converged = fit$convergence == 0, zero.gradient = max(abs(gradient(fit$par))) < 1e-2)
#>     converged zero.gradient 
#>          TRUE          TRUE
se <- sqrt(diag(solve(hessian(fit$par))))
round(cbind(truth, estimate = fit$par, se = c(se[1:3], NA, NA)), 3)
#>           truth estimate    se
#> intercept   1.2    1.236 0.059
#> x           0.7    0.699 0.067
#> group      -0.5   -0.571 0.077
#> delta       0.0   -0.147    NA
#> beta        0.7    0.734    NA
```

The inverse Hessian gives approximate standard errors for the
coefficients in `gamma`. Those of `delta` and `beta` are left out,
because they are not reliable here. The log-likelihood is almost flat
along a curve that joins the negative binomial of type 1 to the
generalized Poisson, and is far from quadratic. A profile likelihood is
the better tool for these two parameters;
[`vignette("fitting-counts")`](https://evandeilton.github.io/lagrangedist/articles/fitting-counts.md)
gives an example and treats tests at the boundary.

## Checking the derivatives

Two checks belong in the tests of any package of this kind. The first
compares the value with an independent computation, here
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md).

``` r

th <- fit$par
mu <- exp(drop(X %*% th[1:3]))
phi <- (1 + exp(th[["delta"]])) / (1 - th[["beta"]])
all.equal(nll(th), -sum(dlkd(y, mu, phi, th[["beta"]], log = TRUE)))
#> [1] TRUE
```

The second compares the derivatives with numerical ones, at a point
other than the estimate, where an error in the gradient is not hidden by
its zeros. The Hessian is compared with the numerical derivative of the
gradient. The largest difference, relative to the largest entry, has to
be below `1e-6`.

``` r

if (requireNamespace("numDeriv", quietly = TRUE)) {
  th <- c(1, 0.5, -0.2, 0.5, 0.4)
  g <- gradient(th)
  H <- hessian(th)
  print(c(gradient = max(abs(g - numDeriv::grad(nll, th))) / max(abs(g)),
          hessian = max(abs(H - numDeriv::jacobian(gradient, th))) / max(abs(H))) < 1e-6)
}
#> gradient  hessian 
#>     TRUE     TRUE
```

## Truncated distributions

Underdispersion, `phi < 1`, and every other `phi` below the minimum lead
to a finite support. `eval_trunc_orth()` gives the normalized
distribution on it. The log mass is now `ll_trunc`, the fields of the
derivatives have the same names, and four fields describe the
distribution: the last count `t_used`, the logarithm of the normalizing
constant `log_Kt`, the mean `mu_t` and the variance `var_t`. For an
infinite support `t_used` is -1.

``` r

str(lkd_trunc(2, mu = 2, phi = 0.4, beta = 0.5)[1:6])
#> List of 6
#>  $ valid       : logi TRUE
#>  $ value       : num -0.871
#>  $ last        : int 4
#>  $ log.constant: num 0.00207
#>  $ mean        : num 2.01
#>  $ variance    : num 0.815
```

The mean is in general not `mu`, so a regression coefficient of
`log(mu)` does not act exactly on the mean of the truncated
distribution. The derivatives include those of the normalizing constant,
a sum over the support that is computed again in each call. A count
after the end of the support has `valid` false and a log mass of `-Inf`,
and the four fields above cannot be used then; `xmax_support_orth()`
gives the last count from the parameters. The likelihood of a sample is
therefore zero where any observed count is outside its support, and
starting values must avoid that region.

The support also changes with the parameters. With `0 <= beta < 1`, a
count `m` above `mu` and 1 enters when `phi` exceeds the value given in
[`?dlkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md).
At that point the log mass is continuous, but its derivatives can jump.

``` r

m <- 4:6
change <- (1 - 0.5) * ((m - 2) / (0.5 + (1 - 0.5) * m))^2
phi <- seq(0.2, 0.75, by = 0.0025)
d <- lapply(phi, function(f) lkd_trunc(2, mu = 2, phi = f, beta = 0.5))
last <- sapply(d, `[[`, "last")
value <- sapply(d, `[[`, "value")
slope <- sapply(d, function(z) z$gradient[2])

old <- par(mfrow = c(1, 2), mar = c(4, 4, 1, 1))
plot(phi, value, type = "l", lwd = 2, col = "#0072B2", ylab = "log mass at 2")
abline(v = change, lty = 3)
plot(phi, slope, type = "n", ylab = "derivative in phi")
for (k in unique(last)) lines(phi[last == k], slope[last == k], lwd = 2, col = "#D55E00")
abline(v = change, lty = 3)
```

![Log mass at 2 of the truncated LKD with mu 2 and beta 0.5, and its
derivative in phi, against phi. The log mass is continuous; the
derivative jumps at the values of phi where the counts 4, 5 and 6 enter
the support.](cpp-interface_files/figure-html/unnamed-chunk-9-1.png)

``` r

par(old)
```

The analytical derivative is that of the support in use. A numerical
derivative taken across a change of support mixes the two sides. A
disagreement there is not a sign of an error in the code.

``` r

side <- function(f) lkd_trunc(2, mu = 2, phi = f, beta = 0.5)$gradient[2]
c(below = side(change[1] - 1e-9), above = side(change[1] + 1e-9))
#>     below     above 
#> -1.222811 -1.630861
if (requireNamespace("numDeriv", quietly = TRUE)) {
  value_at <- function(f) lkd_trunc(2, mu = 2, phi = f, beta = 0.5)$value
  print(numDeriv::grad(value_at, change[1]))
}
#> [1] -1.426837
```

The derivative falls where a count enters, and it can go from positive
to negative there. The maximum of a likelihood can then be at such a
point, with a gradient that is not small. It is prudent to compare
several starting values, and not to use the Hessian for standard errors
there.

The last argument of `eval_trunc_orth()` is an upper truncation point. A
value of zero or less means none. It applies to every `phi`, and suits
counts that cannot exceed a known limit, such as days in a week.

``` r

c(header = lkd_trunc(2, mu = 3, phi = 2, beta = 0.3, cap = 7)$value,
  dlkd = dlkd(2, mu = 3, phi = 2, beta = 0.3, truncate = TRUE, t.cap = 7, log = TRUE))
#>    header      dlkd 
#> -1.602002 -1.602002
```

## Numbers of successes

The quasi-Polya distribution of type II is for a number of successes out
of `size`. The function `qpd2_deriv_scalar()` follows the same pattern,
with the fields `dp`, `ds`, `dr` and `dpp` to `drr` for the derivatives
in `(p, s, r)`. The quasi-binomial of type II has `r` equal to 0.

``` r

d <- qpd2_derivs(3, size = 10, p = 0.3, s = 0.05, r = 0.02)
c(header = d$value, dqpd2 = dqpd2(3, 10, 0.3, s = 0.05, r = 0.02, log = TRUE))
#>   header    dqpd2 
#> -1.78969 -1.78969
signif(d$gradient, 4)
#> [1]  0.7111 -6.2680 -2.9870
```

Here `valid` has another meaning at the extremes. A derivative above the
largest double is infinite with its sign, and the result stays valid,
because the value and the other derivatives are correct.

``` r

d <- qpd2_derivs(3, size = 10, p = 1e-160, s = 0.05, r = 0.02)
d$valid
#> [1] TRUE
signif(d$hessian, 4)
#>         [,1]   [,2]    [,3]
#> [1,]    -Inf -166.0  -79.82
#> [2,] -166.00 -354.1 -170.90
#> [3,]  -79.82 -170.9  -83.06
```

The second derivative in `p` is close to `-1 / p^2`, which is `-1e320`
here. With a logit link the chain rule adds `p^2` times this derivative,
about -1, and `p` times the first derivative, about 1. The exact sum is
small, but the computed one is infinite. Code that needs finite
derivatives has to test them, or to keep the linear predictor in a
moderate range.

## Notes for package authors

This section collects what the functions used here do not do. They do
not treat missing values: an `NA` count is only a negative integer for
them, so the calling code has to test for it. They expect finite and
positive `mu` and `phi`. The limits `mu = 0` and `phi = Inf`, which
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
accepts, are not supported, and
[`exp()`](https://rdrr.io/r/base/Log.html) of an extreme linear
predictor leads to them. They give no warnings and throw no exceptions:
a problem is reported by `valid`, or by `NaN` and `-Inf` in the log
mass.

They do not check for user interrupts either. A loop over observations
should call `Rcpp::checkUserInterrupt()` from time to time, as
`lkd_nll()` does. They do not call the R API, so they can be used inside
a parallel region. The calls to `Rcpp::checkUserInterrupt()` and
`Rcpp::stop()` must stay outside it, and each thread needs its own sums.

Finally, the headers do not compile with the option `-ffast-math`,
because they need IEEE arithmetic. They become part of the package that
includes them, so a new version of lagrangedist has an effect only after
that package is installed again.

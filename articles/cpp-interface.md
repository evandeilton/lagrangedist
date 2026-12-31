# Using the C++ interface in another package

How much more often does a person in poor health visit a physician, and
how sure can we be? This vignette answers with a regression whose
likelihood is written in C++. The headers of lagrangedist provide the
log mass functions and their derivatives as scalar C++ functions, for
authors of packages and for analyses that repeat a fit many times. An
analyst can start at the data. Regressions fitted from R alone are in
[`vignette("fitting-counts")`](https://evandeilton.github.io/lagrangedist/articles/fitting-counts.md),
the distributions are introduced in
[`vignette("lagrangedist")`](https://evandeilton.github.io/lagrangedist/articles/lagrangedist.md),
and
[`?lagrangedist`](https://evandeilton.github.io/lagrangedist/reference/lagrangedist-package.md)
lists the functions of the interface.

## Setting up the package

The headers are found through `LinkingTo`, so lagrangedist must be
installed when the package is compiled. They need C++17, Rcpp,
RcppArmadillo and the LAPACK and BLAS libraries. For a package called
`mypkg`, these lines go to the files named in the comments;
`src/Makevars.win` has the same line as `src/Makevars`.

    # DESCRIPTION
    Imports: Rcpp
    LinkingTo: Rcpp, RcppArmadillo, lagrangedist
    SystemRequirements: C++17

    # NAMESPACE, with one export() for each function that users call
    useDynLib(mypkg, .registration = TRUE)
    importFrom(Rcpp, sourceCpp)
    export(lkd_nll)

    # src/Makevars
    PKG_LIBS = $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)

The import from Rcpp makes sure that Rcpp is loaded first. The C++ code
goes to a file in `src`, such as `src/likelihood.cpp`, and
[`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html),
called in the package directory after each change of a signature, writes
the R functions for everything marked `Rcpp::export`.

## The C++ code

This section has all the C++ code of the vignette. The two attributes at
the top are for
[`Rcpp::sourceCpp()`](https://rdrr.io/pkg/Rcpp/man/sourceCpp.html); in a
package the fields above do their work. The function `lkd_nll()` is the
regression, and the others pass the results of the headers to R.

``` cpp
// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::depends(RcppArmadillo, lagrangedist)]]
#include <RcppArmadillo.h>
#include <lagrangedist.h>

namespace lkd = lagrangedist::lkd;
namespace qpd2 = lagrangedist::qpd2;
using Rcpp::Named;

// Symmetric matrix from its upper triangle, by rows
arma::mat symmetric(double a, double b, double c, double d, double e, double f) {
  return arma::mat{{a, b, c}, {b, d, e}, {c, e, f}};
}

// Log mass at one count with its derivatives in (mu, phi, beta)
// [[Rcpp::export]]
Rcpp::List lkd_derivs(int y, double mu, double phi, double beta) {
  const lkd::ObsDerivs d = lkd::derivs_orth(y, mu, phi, beta, 2);
  return Rcpp::List::create(
    Named("valid") = d.valid, Named("value") = d.ll,
    Named("gradient") = Rcpp::NumericVector::create(d.g_mu, d.g_phi, d.g_beta),
    Named("hessian") = symmetric(d.h_mumu, d.h_muphi, d.h_mubeta,
                                 d.h_phiphi, d.h_phibeta, d.h_betabeta));
}

// Negative log-likelihood of the regression at theta = (gamma, delta, beta), with
// mu = exp(offset + X gamma) and phi = (1 + exp(Z delta)) / (1 - beta)
// [[Rcpp::export]]
Rcpp::List lkd_nll(const arma::vec& theta, const Rcpp::IntegerVector& y,
                   const arma::mat& X, const arma::mat& Z,
                   const arma::vec& offset, int order) {
  const arma::uword n = X.n_rows, k = X.n_cols, m = Z.n_cols, q = k + m + 1;
  if (theta.n_elem != q || static_cast<arma::uword>(y.size()) != n || Z.n_rows != n ||
      offset.n_elem != n || k == 0 || m == 0)
    Rcpp::stop("the dimensions of the arguments do not agree");
  const arma::vec eta = offset + X * theta.head(k), zeta = Z * theta.subvec(k, k + m - 1);
  const double beta = theta[q - 1], omb = 1.0 - beta;
  const arma::span in_mu(0, k - 1), in_phi(k, k + m - 1);
  double value = 0.0;
  arma::vec g(q, arma::fill::zeros);
  arma::mat H(q, q, arma::fill::zeros), J(q, 3, arma::fill::zeros);
  arma::mat scores(order == 1 ? n : 0, q, arma::fill::zeros); // one row for each observation
  for (arma::uword i = 0; i < n; ++i) {
    if (i % 1024 == 0) Rcpp::checkUserInterrupt();
    const double mu = std::exp(eta[i]), e = std::exp(zeta[i]), phi = (1.0 + e) / omb;
    const lkd::ObsDerivs d = lkd::derivs_orth(y[i], mu, phi, beta, order);
    if (!d.valid) { // the derivative fields cannot be used
      value = R_PosInf;
      g.fill(R_NaN); H.fill(R_NaN); scores.fill(R_NaN);
      break;
    }
    value -= d.ll;
    if (order < 1) continue;
    // Columns of J: derivatives of mu, phi and beta with respect to theta
    const arma::vec x = X.row(i).t(), z = Z.row(i).t();
    J(in_mu, arma::span(0)) = mu * x;
    J(in_phi, arma::span(1)) = e / omb * z;
    J(q - 1, 1) = phi / omb;
    J(q - 1, 2) = 1.0;
    const arma::vec score = J * arma::vec{d.g_mu, d.g_phi, d.g_beta};
    g -= score;
    if (order == 1) scores.row(i) = score.t();
    if (order < 2) continue;
    H -= J * symmetric(d.h_mumu, d.h_muphi, d.h_mubeta,
                       d.h_phiphi, d.h_phibeta, d.h_betabeta) * J.t();
    // Second derivatives of mu and phi with respect to theta
    const arma::vec cross = d.g_phi * e / (omb * omb) * z;
    H(in_mu, in_mu) -= d.g_mu * mu * x * x.t();
    H(in_phi, in_phi) -= d.g_phi * e / omb * z * z.t();
    H(in_phi, arma::span(q - 1)) -= cross;
    H(arma::span(q - 1), in_phi) -= cross.t();
    H(q - 1, q - 1) -= d.g_phi * 2.0 * phi / (omb * omb);
  }
  return Rcpp::List::create(
    Named("value") = value, Named("gradient") = Rcpp::NumericVector(g.begin(), g.end()),
    Named("hessian") = H, Named("scores") = scores);
}

// Truncated and normalized form: last count and derivatives in (mu, phi, beta)
// [[Rcpp::export]]
Rcpp::List lkd_trunc(int y, double mu, double phi, double beta) {
  const lkd::TruncEval d = lkd::eval_trunc_orth(y, mu, phi, beta, 1);
  return Rcpp::List::create(Named("last") = d.t_used,
    Named("gradient") = Rcpp::NumericVector::create(d.g_mu, d.g_phi, d.g_beta));
}

// Quasi-Polya type II: log mass and its first derivatives in (p, s, r)
// [[Rcpp::export]]
Rcpp::NumericVector qpd2_derivs(int y, int size, double p, double s, double r) {
  const qpd2::QPD2Deriv d = qpd2::qpd2_deriv_scalar(y, size, p, s, r, 1);
  if (!d.valid) Rcpp::stop("the parameters are not admissible");
  return Rcpp::NumericVector::create(Named("value") = d.ll, Named("p") = d.dp,
                                     Named("s") = d.ds, Named("r") = d.dr);
}
```

## One count

`derivs_orth()` evaluates the Lagrangian Katz distribution (LKD) at one
count and `(mu, phi, beta)`. It returns a structure: the field `ll` is
the log mass, `g_mu`, `g_phi` and `g_beta` are the first derivatives,
and the fields from `h_mumu` to `h_betabeta` the second. The last
argument is the order: 0 for the value, 1 to add the gradient and 2 to
add the Hessian.

``` r

library(lagrangedist)
d <- lkd_derivs(4, mu = 3, phi = 2, beta = 0.3)
c(header = d$value, dlkd = dlkd(4, mu = 3, phi = 2, beta = 0.3, log = TRUE))
#>    header      dlkd 
#> -2.143587 -2.143587
signif(d$gradient, 4)
#> [1]  0.2668000 -0.2666000 -0.0001667
str(lkd_derivs(4, mu = 3, phi = 2, beta = 1.2)[c("valid", "gradient")])
#> List of 2
#>  $ valid   : logi FALSE
#>  $ gradient: num [1:3] 0 0 0
```

The field `valid` must be read before the others. It is false for
parameters outside the parameter space, as in the last call, for a
negative count, which includes the integer `NA`, for a count after the
end of a finite support, and when a requested derivative is not a finite
double. The derivatives of an invalid result can be zero, which an
optimizer would take for a stationary point. A valid result is not
always the logarithm of a probability: for `phi` below
`max(1 - beta, 1 / (1 - beta))` the formula of the mass is not
normalized. A model has to keep `phi` at or above this minimum or use
the truncated form.

Theory gives a test of derivatives without numerical differentiation.
The probabilities f(y) add to one for all parameters \vartheta = (\mu,
\phi, \beta). Differentiating the sum once and twice, with \ell = \log
f, gives

\sum_y f(y)\\ \nabla \ell(y) = 0, \qquad \sum_y f(y)\\ \nabla \ell(y)\\
\nabla \ell(y)^\top = -\sum_y f(y)\\ \nabla^2 \ell(y).

Both sides of the second identity are the Fisher information of one
count. The sums below stop at 1000, where the remaining probability is
negligible.

``` r

d <- lapply(0:1000, lkd_derivs, mu = 6, phi = 6, beta = 0.6)
f <- exp(vapply(d, `[[`, numeric(1), "value"))
score <- t(vapply(d, `[[`, numeric(3), "gradient"))
curvature <- -Reduce(`+`, Map(function(w, z) w * z$hessian, f, d))
c(total = abs(sum(f) - 1), score = max(abs(colSums(f * score))),
  information = max(abs(crossprod(sqrt(f) * score) - curvature))) < 1e-9
#>       total       score information 
#>        TRUE        TRUE        TRUE
```

## From the count to the regression

A regression needs derivatives with respect to its own parameters. Here
the mean has a log link, and the dispersion index may depend on
covariates of its own. Since `beta` and `-beta / (1 - beta)` give the
same distribution, `0 <= beta < 1` is enough. There the minimum of `phi`
is `1 / (1 - beta)`, and, for a row with offset o and covariates x and
z, the rows of `X` and `Z`,

\mu = \exp(o + x^\top \gamma), \qquad \phi = \frac{1 + e^{\zeta}}{1 -
\beta}, \qquad \zeta = z^\top \delta,

is above it for every real \zeta. The negative binomial of type 1 (NB1)
is the limit \zeta \to -\infty, and `beta = 0` is the generalized
Poisson. By the chain rule, one count contributes to the gradient of the
log-likelihood

\frac{\partial \ell}{\partial \gamma} = \ell\_\mu\\ \mu\\ x, \qquad
\frac{\partial \ell}{\partial \delta} = \ell\_\phi \frac{e^{\zeta}}{1 -
\beta}\\ z, \qquad \frac{\partial \ell}{\partial \beta} = \ell\_\beta +
\ell\_\phi \frac{\phi}{1 - \beta},

where the subscripts are the derivatives returned by the header. In
`lkd_nll()` these factors are the matrix `J`, and the Hessian is
`J h J'`, with `h` the Hessian returned by the header, plus the first
derivatives multiplied by the second derivatives of `mu` and `phi`. An
invalid count makes the objective infinite, so that the optimizer
rejects the step.

The data `NMES1988` of the package AER come from a survey of the United
States in 1987 and 1988: 4406 people aged 66 or more, all covered by
Medicare. The response is the number of visits to a physician’s office,
and the covariates are those of Zeileis, Kleiber and Jackman (2008):
hospital stays, self-perceived health (average is the reference), number
of chronic conditions, gender, years of education and private insurance.

``` r

data("NMES1988", package = "AER")
form <- visits ~ hospital + health + chronic + gender + school + insurance
X <- model.matrix(form, NMES1988)
y <- NMES1988$visits
round(c(n = length(y), mean = mean(y), index = var(y) / mean(y), zeros = mean(y == 0)), 2)
#>       n    mean   index   zeros 
#> 4406.00    5.77    7.91    0.16
```

The variance is almost eight times the mean. The function below fits the
model to counts `y` without missing values. For counts with different
exposures, pass the logarithm of the exposure as `offset`. A Poisson
regression gives the starting values of `gamma`, and several values of
`beta` are tried, because the likelihood need not have a single maximum.
The argument `fixed` holds coordinates at given values, by name.

``` r

fit_lkd <- function(y, X, Z, offset = rep(0, length(y)), fixed = NULL,
                    beta = c(0.1, 0.3, 0.6)) {
  stopifnot(y >= 0, y == round(y), !is.null(colnames(X)), !is.null(colnames(Z)))
  gamma <- glm.fit(X, y, family = poisson(), offset = offset)$coefficients
  if (anyNA(gamma)) stop("the columns of 'X' are linearly dependent")
  start <- c(gamma, setNames(rep(0, ncol(Z)), paste0("delta.", colnames(Z))), beta = 0)
  stopifnot(names(fixed) %in% names(start))
  start[names(fixed)] <- fixed
  free <- !names(start) %in% names(fixed)
  full <- function(th) replace(start, free, th)
  value <- function(th) lkd_nll(full(th), y, X, Z, offset, 0)$value
  gradient <- function(th) lkd_nll(full(th), y, X, Z, offset, 1)$gradient[free]
  hessian <- function(th) lkd_nll(full(th), y, X, Z, offset, 2)$hessian[free, free]
  last <- length(start)
  runs <- lapply(beta, function(b) {
    nlminb(replace(start, last, b)[free], value, gradient, hessian, # phi is infinite at beta = 1
           lower = c(rep(-Inf, last - 1), 0)[free], upper = c(rep(Inf, last - 1), 0.999)[free])
  })
  values <- vapply(runs, `[[`, numeric(1), "objective")
  best <- runs[[which.min(values)]]$par
  H <- hessian(best)
  root <- tryCatch(chol(H), error = function(e) NULL) # NULL unless positive definite
  newton <- if (is.null(root)) Inf else backsolve(root, gradient(best), transpose = TRUE)
  par <- full(best)
  delta <- par[ncol(X) + seq_len(ncol(Z))]
  list(par = par, logLik = -min(values), df = sum(free), hessian = H, y = y, X = X, Z = Z,
       offset = offset,
       check = c(starts.agree = diff(range(values)) < 1e-4,
                 no.gain.left = sum(newton^2) / 2 < 1e-6,
                 beta.inside = "beta" %in% names(fixed) || abs(par[["beta"]] - 0.5) < 0.49,
                 phi.inside = min(Z %*% delta) > -7))
}
constant <- cbind(all = rep(1, length(y))) # the same dispersion for everybody
fit1 <- fit_lkd(y, X, constant)
fit1$check
#> starts.agree no.gain.left  beta.inside   phi.inside 
#>         TRUE         TRUE         TRUE         TRUE
round(fit1$par, 3)
#>     (Intercept)        hospital      healthpoor healthexcellent         chronic 
#>           1.016           0.135           0.124          -0.256           0.166 
#>      gendermale          school    insuranceyes       delta.all            beta 
#>          -0.137           0.022           0.269          -0.083           0.688
```

All four checks have to be `TRUE`. If the first is not, the starts lead
to different maxima: try more values of `beta` and keep the best fit.
The second uses g^\top H^{-1} g / 2, with the gradient g and the Hessian
H, the gain in log-likelihood that another Newton step promises, which
does not depend on the units of the covariates. If only this one fails,
center and scale the covariates. The third fails if `beta` ends near 0
or 1. Near 0, fit again with `fixed = c(beta = 0)` and report the
generalized Poisson; near 1, look for a few very large counts or a
missing covariate. The last fails if `phi` is at its minimum for some
rows, and `delta` then has no standard error. The data suggest the NB1,
or, if `beta` is also near 0, a Poisson or underdispersed counts, for
which
[`vignette("fitting-counts")`](https://evandeilton.github.io/lagrangedist/articles/fitting-counts.md)
has a model.

The code itself needs two more checks, which belong in the tests of any
package of this kind. The value is compared with
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md),
and the derivatives with numerical ones, at a point other than the
estimate, where the zeros of the gradient cannot hide an error.

``` r

# mu, phi and beta of each row, as dlkd() takes them
fitted_par <- function(fit) {
  k <- ncol(fit$X)
  beta <- fit$par[["beta"]]
  zeta <- drop(fit$Z %*% fit$par[k + seq_len(ncol(fit$Z))])
  data.frame(mu = exp(fit$offset + drop(fit$X %*% fit$par[1:k])),
             phi = (1 + exp(zeta)) / (1 - beta), beta = beta)
}
p1 <- fitted_par(fit1)
all.equal(fit1$logLik, sum(dlkd(y, p1$mu, p1$phi, p1$beta, log = TRUE)))
#> [1] TRUE
Z <- cbind(constant, poor = X[, "healthpoor"])
if (requireNamespace("numDeriv", quietly = TRUE)) {
  th <- c(1, 0.1, 0.2, -0.2, 0.1, -0.1, 0.02, 0.2, 0.5, 0.3, 0.4)
  at <- function(th, order) lkd_nll(th, y, X, Z, 0 * y, order)
  d <- at(th, 2)
  g <- numDeriv::grad(function(th) at(th, 0)$value, th)
  H <- numDeriv::jacobian(function(th) at(th, 1)$gradient, th)
  print(c(gradient = max(abs(d$gradient - g)) / max(abs(g)),
          hessian = max(abs(d$hessian - H)) / max(abs(H))) < 1e-6)
}
#> gradient  hessian 
#>     TRUE     TRUE
```

The search alone does not need the Hessian: in coordinates scaled by the
Poisson information, [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)
reaches the same maximum with the gradient, or with
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
and no derivatives. The Hessian makes the scaling unnecessary and gives
the standard errors, and compiled code pays off when a fit is repeated
many times.

## Is the third parameter needed?

This section compares the fit with simpler models and tests `beta = 0`.
The NB1 has `delta` fixed at -30, and the negative binomial of type 2
(NB2), fitted by
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), has the
variance `mu + mu^2 / theta` instead of one proportional to the mean.

``` r

poisson1 <- glm(form, family = poisson, data = NMES1988)
nb2 <- MASS::glm.nb(form, data = NMES1988)
nb1 <- fit_lkd(y, X, constant, fixed = c(delta.all = -30))
gp <- fit_lkd(y, X, constant, fixed = c(beta = 0), beta = 0)
compare <- function(logLik, df) round(cbind(logLik, df, AIC = 2 * df - 2 * logLik), 1)
compare(c(poisson = logLik(poisson1), nb2 = logLik(nb2), nb1 = nb1$logLik,
          gen.poisson = gp$logLik, lkd = fit1$logLik), c(8, 9, nb1$df, gp$df, fit1$df))
#>               logLik df     AIC
#> poisson     -17971.6  8 35959.2
#> nb2         -12170.6  9 24359.1
#> nb1         -12140.7  9 24299.4
#> gen.poisson -12134.6  9 24287.3
#> lkd         -12128.9 10 24277.8
```

The three models with a variance proportional to the mean are ahead of
the NB2, so most of the gain comes from the form of the variance. A test
tells whether the advantage of the LKD over the generalized Poisson
could be chance.

At fixed `mu` and `phi`, though not at fixed `delta`, `beta` moves the
distribution from the generalized Poisson, at 0, to the NB1, at
`1 - 1 / phi`, without changing the mean or the variance. The
distribution depends on `beta` through \kappa = \beta^2 / (1 - \beta),
so that

\ell\_\beta = \frac{\beta (2 - \beta)}{(1 - \beta)^2}\\ \ell\_\kappa,

which is zero at `beta = 0` for every count, as is the information on
`beta`. Hence the best generalized Poisson fit has a zero gradient even
when a positive `beta` is better, and only a negative eigenvalue of the
Hessian of the negative log-likelihood shows that it is not a minimum. A
Wald test of `beta = 0` has no meaning, but the likelihood ratio test
does, as a test of \kappa = 0. Since \kappa cannot be negative, the
statistic is 0 about half of the time under the generalized Poisson, and
the p-value is half of that of the chi-squared distribution with one
degree of freedom, as
[`vignette("fitting-counts")`](https://evandeilton.github.io/lagrangedist/articles/fitting-counts.md)
explains. The figure shows the profile log-likelihood of `beta`, and the
parabola that the Hessian at the estimate implies.

``` r

d <- lkd_nll(gp$par, y, X, constant, 0 * y, 2)
se1 <- setNames(sqrt(diag(solve(fit1$hessian))), names(fit1$par))
k <- ncol(X)
c(zero.gradient = max(abs(d$gradient) * se1) < 1e-3, # free of the units of X
  negative.eigenvalue = min(eigen(d$hessian)$values) < 0)
#>       zero.gradient negative.eigenvalue 
#>                TRUE                TRUE
lr <- 2 * (fit1$logLik - gp$logLik)
round(c(statistic = lr, p.value = pchisq(lr, 1, lower.tail = FALSE) / 2,
        gamma.change = max(abs((gp$par - fit1$par) / se1)[1:k])), 4) # in standard errors
#>    statistic      p.value gamma.change 
#>      11.4601       0.0004       0.2353
grid <- c(seq(0, 0.6, by = 0.1), 0.65, 0.7, 0.75, 0.775, 0.8)
profile <- vapply(grid, function(b) {
  fit_lkd(y, X, constant, fixed = c(beta = b), beta = b)$logLik - fit1$logLik
}, 0)
plot(grid, profile, type = "b", pch = 16, col = "#0072B2", xlab = "beta", ylim = c(-10, 0),
     ylab = "log-likelihood - maximum")
curve(-(x - fit1$par[["beta"]])^2 / (2 * se1[["beta"]]^2), add = TRUE, lty = 2, lwd = 2,
      col = "#D55E00")
abline(h = -qchisq(0.95, 1) / 2, lty = 3)
legend("bottomleft", c("profile", "from the Hessian", "95% limit"), bty = "n",
       lty = 1:3, lwd = c(1, 2, 1), pch = c(16, NA, NA), col = c("#0072B2", "#D55E00", "black"))
```

![Profile log-likelihood of beta relative to its maximum. It is about 6
units below the maximum and flat at beta 0, rises slowly to the maximum
near 0.69 and falls quickly after 0.75. The parabola from the Hessian is
symmetric and far too narrow on the
left.](cpp-interface_files/figure-html/unnamed-chunk-7-1.png)

The data do ask for a positive `beta`: the p-value is far below the
usual levels, and the profile at 0 is far below the 95% limit. The
coefficients in `gamma` hardly notice, with changes of less than a
quarter of a standard error. An interval for `beta` should be read from
the profile, which the parabola does not follow.

## Reading the fitted model

Before the coefficients are read, the variance has to be checked, since
it decides the weight of each person in the fit. Under the model the
mean of `(y - mu)^2 / mu`, the index below, is `phi` in every group. The
table compares both by health, for the fit above (1) and for a second
one (2) that gives the people in poor health a dispersion index of their
own, by one more column in `Z`.

``` r

fit2 <- fit_lkd(y, X, Z) # Z has the intercept and the indicator of poor health
fit2$check
#> starts.agree no.gain.left  beta.inside   phi.inside 
#>         TRUE         TRUE         TRUE         TRUE
p2 <- fitted_par(fit2)
index <- function(p) (y - p$mu)^2 / p$mu
columns <- cbind(observed = y, mean.1 = p1$mu, index.1 = index(p1), phi.1 = p1$phi,
                 mean.2 = p2$mu, index.2 = index(p2), phi.2 = p2$phi)
round(apply(columns, 2, tapply, NMES1988$health, mean), 2)
#>           observed mean.1 index.1 phi.1 mean.2 index.2 phi.2
#> poor          8.90   8.04   10.91  6.15   8.85    9.91  9.19
#> average       5.51   5.61    6.20  6.15   5.49    6.34  5.65
#> excellent     3.43   3.84    5.92  6.15   3.73    6.06  5.65
compare(c(one.phi = fit1$logLik, two.phi = fit2$logLik), c(fit1$df, fit2$df))
#>           logLik df     AIC
#> one.phi -12128.9 10 24277.8
#> two.phi -12113.6 11 24249.2
```

With one dispersion index, the people in poor health vary much more than
the model allows, and their fitted mean is too low. With two, the fitted
means are closer to the observed ones, and the AIC falls by almost 30
units, a little flattered by a choice made after a look at the data.

The rate ratios are `exp(gamma)`. The inverse Hessian H^{-1} gives
standard errors that rely on the whole distribution. The sandwich H^{-1}
\left(\sum_i s_i s_i^\top\right) H^{-1}, with s_i the score of person i,
does not need the information identity, which holds only if the model is
correct.

``` r

sandwich_lkd <- function(fit) {
  scores <- lkd_nll(fit$par, fit$y, fit$X, fit$Z, fit$offset, 1)$scores
  bread <- solve(fit$hessian)
  bread %*% crossprod(scores) %*% bread # for a fit without 'fixed'
}
gamma <- fit2$par[1:k]
se <- sqrt(diag(sandwich_lkd(fit2)))[1:k]
ratios <- cbind(exp(cbind(ratio = gamma, lower = gamma - 1.96 * se, upper = gamma + 1.96 * se)),
                se.sandwich.model = se / sqrt(diag(solve(fit2$hessian)))[1:k],
                exp(cbind(one.phi = fit1$par[1:k], nb2 = coef(nb2), poisson = coef(poisson1))))
round(ratios[-1, ], 2)
#>                 ratio lower upper se.sandwich.model one.phi  nb2 poisson
#> hospital         1.15  1.11  1.19              1.39    1.14 1.24    1.18
#> healthpoor       1.26  1.14  1.40              1.03    1.13 1.36    1.28
#> healthexcellent  0.77  0.70  0.85              0.91    0.77 0.71    0.70
#> chronic          1.19  1.16  1.21              1.10    1.18 1.19    1.16
#> gendermale       0.87  0.83  0.92              1.02    0.87 0.88    0.89
#> school           1.02  1.02  1.03              1.05    1.02 1.03    1.03
#> insuranceyes     1.32  1.22  1.42              1.09    1.31 1.25    1.22
```

With the other covariates equal, people in poor health have about 26%
more visits than those in average health, with a 95% interval from 14%
to 40%. Each chronic condition goes with 19% more visits, and private
insurance with 32% more. These are associations in a survey, not effects
of an intervention. The fourth column divides the sandwich standard
errors by those of the Hessian. The ratio for hospital stays, about 1.4,
warns that the model does not describe that part of the data well.

The last columns show how much the answer depends on the model: the
ratio for poor health is 1.13 with a single dispersion index, 1.26 here,
1.28 in the Poisson and 1.36 in the NB2. The sandwich does not correct
such differences. The Poisson coefficients are consistent whenever the
mean is right, while those of the LKD can be biased if the distribution
is wrong. A large distance between the two, as with one dispersion
index, calls for another look at the variance.

The sum of the fitted probabilities of 0 over all people is the expected
number without a visit.

``` r

round(c(observed = sum(y == 0), nb2 = sum(dnbinom(0, mu = fitted(nb2), size = nb2$theta)),
        lkd = sum(dlkd(0, p2$mu, p2$phi, p2$beta))))
#> observed      nb2      lkd 
#>      683      608      617
```

Both models expect too few. A hurdle model treats the step from no visit
to the first one apart, and it fits better here: the hurdle NB2 with
these covariates, without health in the part for the zeros, has a
log-likelihood of -12090.1 with 15 parameters (Zeileis, Kleiber and
Jackman, 2008, Table 2, in the version that comes with the package
pscl), an AIC of 24210. The headers can serve for it as well: the
positive counts have the log mass \ell(y) - \log\\1 - f(0)\\, with
derivatives from two calls of `derivs_orth()`, at `y` and at 0.

## Truncated and bounded distributions

Underdispersion, `phi < 1`, and every other `phi` below the minimum lead
to a finite support. `eval_trunc_orth()` gives the distribution
normalized on it: the log mass `ll_trunc`, the last count `t_used`, the
mean `mu_t`, in general not `mu`, and the derivatives. An optional last
argument is an upper truncation point, the `t.cap` of
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md).
A count after the end of the support has a log mass of `-Inf`, so
starting values must give a support that contains all observed counts.

With `0 <= beta < 1`, a count `m` above `mu` and 1 enters the support
when `phi` exceeds the value given in
[`?dlkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md).
The log mass is continuous there, but its derivatives can jump.

``` r

phi <- seq(0.2, 0.75, by = 0.0025)
d <- lapply(phi, function(f) lkd_trunc(2, mu = 2, phi = f, beta = 0.5))
last <- vapply(d, `[[`, 1L, "last")
slope <- vapply(d, function(z) z$gradient[2], 0)
plot(phi, slope, type = "n", ylab = "derivative of the log mass at 2")
for (t in unique(last)) lines(phi[last == t], slope[last == t], lwd = 2, col = "#0072B2")
abline(v = 0.5 * ((4:6 - 2) / (0.5 + 0.5 * 4:6))^2, lty = 3) # where 4, 5 and 6 enter
```

![Derivative in phi of the log mass at 2 of the truncated LKD with mu 2
and beta 0.5, against phi. It is made of pieces that jump down at the
values of phi where the counts 4, 5 and 6 enter the
support.](cpp-interface_files/figure-html/unnamed-chunk-11-1.png)

The analytical derivative is that of the support in use, and a numerical
derivative taken across a change of support mixes the two sides. As the
derivative falls where a count enters, the maximum of a likelihood can
be at such a point, with a gradient that is not small: compare several
starting values, and do not use the Hessian for standard errors there.

For a number of successes out of `size`, `qpd2_deriv_scalar()` gives the
log mass of the quasi-Polya distribution of type II and its derivatives
in `(p, s, r)`. The quasi-binomial of type II has `r` equal to 0. A
derivative above the largest double, as for `p` near 1e-160, is infinite
with `valid` still true, so code that needs finite derivatives has to
test them.

``` r

round(qpd2_derivs(3, size = 10, p = 0.3, s = 0.05, r = 0.02), 4)
#>   value       p       s       r 
#> -1.7897  0.7111 -6.2683 -2.9874
round(dqpd2(3, 10, 0.3, s = 0.05, r = 0.02, log = TRUE), 4)
#> [1] -1.7897
```

## Notes for package authors

The functions used here expect finite and positive `mu` and `phi`: the
limits `mu = 0` and `phi = Inf`, which
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
accepts, are not supported, and
[`exp()`](https://rdrr.io/r/base/Log.html) of an extreme linear
predictor leads to them. They give no warnings and throw no exceptions:
a problem is reported by `valid`, or by `NaN` and `-Inf` in the log
mass. They do not call the R API and can be used inside a parallel
region, but calls to `Rcpp::checkUserInterrupt()` and `Rcpp::stop()`
must stay outside it, and each thread needs its own sums. The headers
need IEEE arithmetic and do not compile with `-ffast-math`. They become
part of the package that includes them, so a new version of lagrangedist
has an effect only after that package is installed again.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Zeileis, A., Kleiber, C. and Jackman, S. (2008). Regression models for
count data in R. *Journal of Statistical Software*, 27(8), 1-25.
[doi:10.18637/jss.v027.i08](https://doi.org/10.18637/jss.v027.i08)

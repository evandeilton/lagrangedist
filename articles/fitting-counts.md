# Fitting count data by maximum likelihood

This vignette fits regressions to three real data sets: publications of
doctoral students, which vary more than Poisson counts; bolls of cotton
plants, which vary less; and seeds that germinate out of a known number.
Each analysis starts from a question and ends with an interpreted and
checked answer. The code is written to be copied, and one fitting
function serves all three. The distributions are introduced in
[`vignette("lagrangedist")`](https://evandeilton.github.io/lagrangedist/articles/lagrangedist.md).

``` r

library(lagrangedist)
```

## One function for all fits

This section defines the tools of all analyses. The starting point is an
ordinary [`glm()`](https://rdrr.io/r/stats/glm.html) fit, Poisson with a
log link or binomial with a logit link. It supplies the counts, the
design matrix and the offset. Another distribution is then described by
its density `d`, its distribution function `p`, a function `par` that
turns the linear predictor `eta`, the shape parameters `s` and the sizes
`n` into arguments of both, and starting values and bounds for the shape
parameters.

``` r

count_model <- function(par, start = list(numeric(0)), lower = numeric(0), upper = Inf,
                        d = dlkd, p = plkd) {
  names(lower) <- names(start[[1]])
  list(d = d, p = p, par = par, start = start, lower = lower,
       upper = replace(lower, TRUE, upper))
}

fit_reg <- function(g, model, fixed = numeric(0)) {
  X <- model.matrix(g)
  size <- g$prior.weights           # 1 for counts, the size for numbers of successes
  y <- round(g$y * size)
  offset <- if (is.null(g$offset)) rep(0, length(y)) else g$offset
  shapes <- names(model$start[[1]])
  held <- intersect(colnames(X), names(fixed))
  free <- setdiff(colnames(X), held)
  stopifnot("remove the covariates that glm() reports as NA" = !anyNA(coef(g)),
            "the glm needs a log or logit link" = g$family$link %in% c("log", "logit"),
            "weights are not supported for counts" = g$family$link != "log" || all(size == 1),
            "the response must be whole numbers" = all(abs(y - g$y * size) < 1e-6),
            "unknown name in 'fixed'" = names(fixed) %in% c(colnames(X), shapes),
            "at least one coefficient must be free" = length(free) > 0)
  args <- function(th) {
    a <- model$par(offset + drop(X %*% th[colnames(X)]), th[shapes], size)
    stopifnot("a parameter has the wrong length" = lengths(a) %in% c(1, length(y)))
    a                               # NULL where the parameters are not admissible
  }
  nll <- function(th) {
    a <- args(th)
    value <- if (is.null(a)) NA else -sum(do.call(model$d, c(list(y), a, log = TRUE)))
    if (is.finite(value)) value else 1e10
  }
  # The glm gives starting coefficients and, through its information, the units of the search
  start <- glm.fit(X[, free, drop = FALSE], g$y, size, family = g$family,
                   offset = offset + drop(X[, held, drop = FALSE] %*% fixed[held]))
  m <- length(free)
  unit <- backsolve(qr.R(qr(sqrt(start$weights) * X[, free, drop = FALSE], tol = 0)), diag(m))
  shape <- setdiff(shapes, names(fixed))
  low <- model$lower[shape]
  high <- model$upper[shape]
  runs <- lapply(model$start, function(s) {
    th <- replace(c(coef(g), s), c(free, names(fixed)), c(start$coefficients, fixed))
    scale <- c(rep(1, m), ifelse(s == 0, 1, abs(s))[shape])
    theta <- function(z) {
      th[free] <- th[free] + drop(unit %*% z[1:m])
      replace(th, shape, (z * scale)[-(1:m)])
    }
    o <- list(par = c(rep(0.5, m), s[shape]) / scale, objective = Inf)
    for (i in 1:10) {               # repeat the search from its end until it gains nothing
      last <- o$objective
      o <- nlminb(o$par, function(z) nll(theta(z)), lower = c(rep(-Inf, m), low) / scale,
                  upper = c(rep(Inf, m), high) / scale)
      if (last - o$objective < 1e-4) break
    }
    list(par = theta(o$par), value = o$objective, gain = last - o$objective)
  })
  values <- vapply(runs, `[[`, numeric(1), "value")
  best <- runs[[which.min(values)]]
  if (best$value >= 1e10) stop("no start has a positive likelihood")
  if (best$gain >= 1e-4) warning("nlminb did not converge")
  if (diff(range(values)) > 1e-3) warning("the starts lead to different maxima")
  # A shape is at a bound if moving it there costs nothing
  at <- function(bound) Filter(function(j) {
    is.finite(bound[[j]]) && nll(replace(best$par, j, bound[[j]])) - best$value < 1e-4
  }, shape)
  if (length(at(high)) > 0) warning("at the upper bound: ", toString(at(high)))
  bounds <- union(at(low), at(high))
  near <- function(j, by) nll(replace(best$par, j, best$par[[j]] * by))
  edge <- Filter(function(j) max(near(j, 0.999), near(j, 1.001)) >= 1e10, setdiff(shape, bounds))
  if (length(edge) > 0) warning("at the edge of the admissible values: ", toString(edge))
  list(par = best$par, logLik = -best$value, df = m + length(shape), nll = nll, y = y,
       args = args(best$par), model = model, free = free, unit = unit,
       inner = setdiff(shape, bounds), at.bound = bounds)
}

compare <- function(fits) {
  tab <- vapply(fits, function(f) c(logLik = f$logLik, df = f$df, AIC = 2 * (f$df - f$logLik)),
                numeric(3))
  data.frame(round(t(tab), 1), at.bound = vapply(fits, function(f) toString(f$at.bound), ""))
}
```

A likelihood can have several maxima, so each fit has several starts and
warns when they disagree. The argument `fixed` holds parameters at given
values by name. The result names the shape parameters that end at a
bound, where the inverse Hessian gives no standard error; they are held
there when the standard errors of the coefficients are computed.

With a log link, [`exp()`](https://rdrr.io/r/base/Log.html) of a
coefficient is a ratio of means, and with a logit link an odds ratio.
The next function gives such ratios, with 95% limits, for linear
combinations of the coefficients, the rows of `L`. The variance of
L\hat\gamma is L V L^\top, where V is the inverse Hessian, and the
limits are computed on the scale of the coefficients.

``` r

covariance <- function(fit) {
  k <- length(fit$free)
  j <- c(fit$free, fit$inner)
  # Units of about one standard error; those of a shape are too short to cross a bound
  p <- fit$par[fit$inner]
  S <- diag(c(rep(1, k), pmin(ifelse(p == 0, 1, abs(p)), p - fit$model$lower[fit$inner],
                             fit$model$upper[fit$inner] - p)), length(j))
  S[1:k, 1:k] <- fit$unit
  H <- optimHess(rep(0, length(j)), function(z) {
    value <- fit$nll(replace(fit$par, j, fit$par[j] + drop(S %*% z)))
    if (value < 1e10) value else stop("no standard errors at the edge of the admissible values")
  })
  if (min(eigen(H, symmetric = TRUE)$values) <= 0)
    stop("the Hessian is not positive definite, so there are no standard errors")
  # Fixed parameters have variance zero
  V <- matrix(0, length(fit$par), length(fit$par), dimnames = rep(list(names(fit$par)), 2))
  V[j, j] <- S %*% solve(H, t(S))
  V
}
ratios <- function(fit, L) {
  est <- drop(L %*% fit$par[colnames(L)])
  se <- sqrt(diag(L %*% covariance(fit)[colnames(L), colnames(L)] %*% t(L)))
  cbind(ratio = exp(est), lower = exp(est - 1.96 * se), upper = exp(est + 1.96 * se),
        se.log = se)
}
```

The check of a fit uses randomized quantile residuals (Dunn and Smyth,
1996). For a count y with distribution function F, draw u uniformly
between F(y - 1) and F(y) and take r = \Phi^{-1}(u). The intervals for y
= 0, 1, \ldots divide (0, 1), and the one for y has length P(Y = y) and
is chosen with that probability. Hence u is uniform on (0, 1) and r is
standard normal when the model is right, whatever the distribution and
the covariates. With estimated parameters this is an approximation. The
code works with the logarithm of the smaller tail, so that extreme
counts have finite residuals.

``` r

quantile_residuals <- function(fit) {
  cdf <- function(q, lower) {
    do.call(fit$model$p, c(list(q), fit$args, lower.tail = lower, log.p = TRUE))
  }
  y <- fit$y
  v <- runif(length(y))
  # log(u) in the lower half and log(1 - u) in the upper half
  part <- function(a, b, w) a + log(w + (1 - w) * exp(b - a))
  ifelse(cdf(y - 1, TRUE) < log(0.5),
         qnorm(part(cdf(y, TRUE), cdf(y - 1, TRUE), v), log.p = TRUE),
         qnorm(part(cdf(y - 1, FALSE), cdf(y, FALSE), 1 - v), lower.tail = FALSE, log.p = TRUE))
}
qq_two <- function(first, second, names) {
  r <- list(quantile_residuals(first), quantile_residuals(second))
  z <- qnorm(ppoints(length(r[[1]])))
  plot(z, sort(r[[1]]), pch = 2, col = "#D55E00", ylim = range(r), cex = 0.7,
       xlab = "normal quantiles", ylab = "quantile residuals")
  points(z, sort(r[[2]]), pch = 16, col = "#0072B2", cex = 0.7)
  abline(0, 1)
  legend("topleft", names, pch = c(2, 16), col = c("#D55E00", "#0072B2"), bty = "n")
}
```

## Overdispersed counts: publications

The question is how the number of articles in the last three years of
the PhD depends on the student and the mentor. The data frame
`PhDPublications` of the package AER has 915 students of biochemistry
(Long, 1990), and is a standard example for Poisson, negative binomial
and zero-inflated regressions. This section selects a distribution and
corrects a problem that no distribution solves.

``` r

data("PhDPublications", package = "AER")
phd <- PhDPublications
c(mean = mean(phd$articles), index = var(phd$articles) / mean(phd$articles),
  zeros = sum(phd$articles == 0), poisson.zeros = 915 * exp(-mean(phd$articles)))
#>          mean         index         zeros poisson.zeros 
#>      1.692896      2.191358    275.000000    168.347095
g1 <- glm(articles ~ gender + married + kids + prestige + mentor, poisson, phd)
```

The variance is 2.2 times the mean, and there are 275 zeros where a
Poisson distribution with the same mean has 168. Covariates can explain
a part of both. The models below have the mean \mu_i =
\exp(x_i^\top\gamma) and differ in the variance. In the Lagrangian Katz
distribution (LKD) the variance is \phi\mu. A constant \phi makes it
proportional to the mean. The generalized Poisson (`beta = 0`) and the
negative binomial of type 1 (NB1) are the two ends of this family, and
the third parameter tells which end is closer. The negative binomial of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) (NB2) has
variance \mu + \alpha\mu^2. As `phi` accepts a vector, the generalized
Poisson can have this variance too, with \phi_i = 1 + \alpha\mu_i.

``` r

pois <- count_model(function(eta, s, n) list(lambda = exp(eta)), d = dpois, p = ppois)
nb1 <- count_model(function(eta, s, n) list(mu = exp(eta), b = 0, beta = s[["beta"]]),
                   list(c(beta = 0.2), c(beta = 0.6)), lower = 0, upper = 0.999)
gp <- count_model(function(eta, s, n) list(mu = exp(eta), phi = s[["phi"]]),
                  list(c(phi = 1.3), c(phi = 3)), lower = 1)
# Here share is the part of beta in total = b + beta: 0 is the gen. Poisson, 1 the NB1
lkd <- count_model(
  function(eta, s, n) list(mu = exp(eta), b = s[["total"]] * (1 - s[["share"]]),
                           beta = s[["total"]] * s[["share"]]),
  list(c(total = 0.3, share = 0.3), c(total = 0.5, share = 0.8)), lower = c(0, 0),
  upper = c(0.999, 1))
nb2 <- count_model(function(eta, s, n) list(mu = exp(eta), size = 1 / s[["alpha"]]),
                   list(c(alpha = 0.1), c(alpha = 1)), lower = 1e-6, d = dnbinom, p = pnbinom)
gp2 <- count_model(function(eta, s, n) list(mu = exp(eta), phi = 1 + s[["alpha"]] * exp(eta)),
                   list(c(alpha = 0.1), c(alpha = 1)), lower = 0)
# gp2 with a constant probability of an extra zero
zigp2 <- count_model(function(eta, s, n) c(gp2$par(eta, s, n), pi = s[["pi"]]),
                     list(c(alpha = 0.1, pi = 0.1), c(alpha = 0.5, pi = 0.3)),
                     lower = c(0, 0), upper = c(Inf, 0.999), d = dzilkd, p = pzilkd)
models <- list(poisson = pois, nb1 = nb1, gp = gp, lkd = lkd, nb2 = nb2, gp2 = gp2,
               zigp2 = zigp2)
```

``` r

fits <- lapply(models, fit_reg, g = g1)
compare(fits)
#>          logLik df    AIC at.bound
#> poisson -1651.1  6 3314.1         
#> nb1     -1564.7  7 3143.4         
#> gp      -1563.9  7 3141.7         
#> lkd     -1563.9  8 3143.7    share
#> nb2     -1561.0  7 3135.9         
#> gp2     -1560.2  7 3134.3         
#> zigp2   -1560.2  8 3136.3       pi
if (requireNamespace("MASS", quietly = TRUE)) logLik(MASS::glm.nb(formula(g1), phd))
#> 'log Lik.' -1560.958 (df=7)
```

The Poisson is far behind. With a constant \phi the LKD ends at the
lower bound of `share`, the generalized Poisson. The probability of
extra zeros in `zigp2` ends at 0 too: this amount of overdispersion
produces the zeros. The two models with a quadratic variance are better
by 6 to 9 units of AIC. Between these, the generalized Poisson is ahead
of the NB2 by 1.6 units, too little to prefer it. The function
`glm.nb()` confirms the likelihood of the NB2. An AIC difference
compares how well two models, nested or not, are expected to predict new
data. It does not say that the best model is adequate.

Nested models can be tested, but several of these comparisons put a
parameter on the edge of its range. The Poisson is \alpha = 0 in a model
with \alpha \ge 0. Under the Poisson the estimate is at 0 about half of
the time, so the likelihood ratio statistic converges to an equal
mixture of a point mass at 0 and a chi-squared variable with one degree
of freedom (Self and Liang, 1987). The p-value is half of the usual one,
or 1 if the statistic is 0. The same holds for \pi = 0 when \alpha \> 0.

``` r

edge_test <- function(small, large) {
  stat <- max(0, round(2 * (large$logLik - small$logLik), 3))
  c(statistic = stat, p.value = if (stat == 0) 1 else pchisq(stat, 1, lower.tail = FALSE) / 2)
}
signif(rbind(poisson.vs.gp2 = edge_test(fits$poisson, fits$gp2),
             gp.vs.lkd = edge_test(fits$gp, fits$lkd),
             no.zero.inflation = edge_test(fits$gp2, fits$zigp2)), 3)
#>                   statistic  p.value
#> poisson.vs.gp2          182 9.97e-42
#> gp.vs.lkd                 0 1.00e+00
#> no.zero.inflation         0 1.00e+00
```

The second line has a reason of its own: the distribution depends on
`beta` through `beta^2 / (1 - beta)`, so the likelihood is flat in
`beta` at 0 and a standard error there is meaningless. The mixture still
holds if `phi > 1`. For the Poisson against the full LKD two parameters
reach their limits together; use a parametric bootstrap, as in the last
analysis.

The residuals show whether the mean is right. The models are fitted
again with the logarithm of one plus the articles of the mentor. The
first two panels show the residuals of `gp2` for both means against the
mentor, and the third a normal plot of the second fit, next to the
Poisson.

``` r

g2 <- update(g1, . ~ . - mentor + log1p(mentor))
log_fits <- lapply(models, fit_reg, g = g2)
best <- log_fits$gp2
compare(log_fits)
#>          logLik df    AIC at.bound
#> poisson -1633.3  6 3278.5         
#> nb1     -1553.1  7 3120.2         
#> gp      -1552.3  7 3118.5         
#> lkd     -1552.3  8 3120.5    share
#> nb2     -1552.5  7 3118.9         
#> gp2     -1551.5  7 3117.0         
#> zigp2   -1551.5  8 3119.0       pi
set.seed(1)
old <- par(mfrow = c(1, 3), mar = c(4, 4, 2, 0.5))
for (mean in c("mentor", "log1p(mentor)")) {
  r <- quantile_residuals(if (mean == "mentor") fits$gp2 else best)
  plot(log1p(phd$mentor), r, cex = 0.6, col = "grey50", ylim = c(-3.6, 3.6), main = mean,
       xlab = "log(1 + articles of the mentor)", ylab = "quantile residuals")
  abline(h = 0, lty = 2)
  lines(lowess(log1p(phd$mentor), r), lwd = 3, col = "#D55E00")
}
qq_two(log_fits$poisson, best, c("Poisson", "gp2"))
```

![Left and center, quantile residuals of the generalized Poisson against
the logarithm of one plus the mentor's articles. With the mentor's
articles on the original scale the smooth curve is low at zero articles
and at large numbers and high between them. With their logarithm it
stays near zero. Right, normal plot: the Poisson leaves the line in both
tails, most in the upper one, and the generalized Poisson follows
it](fitting-counts_files/figure-html/unnamed-chunk-10-1.png)

``` r

par(old)
```

With the original covariate the residuals are low for mentors without
articles, where the mean is too high, and also at the other end. With
the logarithm they are not, and the AIC of every model falls by about 17
units or more. The mean matters more here than the choice among
overdispersed distributions, which are now within 4 units. The logarithm
was chosen after looking at the data, so its AIC is somewhat optimistic.
In the normal plot `gp2` leaves no clear pattern.

The rate ratios and their limits follow, next to the standard errors of
the Poisson and the NB2. In the last line the coefficient is multiplied
by `log(2)`, for a doubling of one plus the articles of the mentor.

``` r

coefs <- names(coef(g2))[-1]
L <- diag(c(1, 1, 1, 1, log(2)))
dimnames(L) <- list(c(coefs[1:4], "mentor doubled"), coefs)
round(cbind(ratios(best, L), se.nb2 = ratios(log_fits$nb2, L)[, "se.log"],
            se.poisson = ratios(log_fits$poisson, L)[, "se.log"]), 3)
#>                ratio lower upper se.log se.nb2 se.poisson
#> genderfemale   0.801 0.695 0.924  0.072  0.072      0.054
#> marriedyes     1.194 1.017 1.402  0.082  0.081      0.061
#> kids           0.842 0.759 0.934  0.053  0.053      0.040
#> prestige       0.993 0.925 1.067  0.036  0.036      0.027
#> mentor doubled 1.285 1.220 1.354  0.027  0.026      0.020
```

Women publish about 20% fewer articles than men with the same other
covariates, and each young child goes with a reduction of 16%. Doubling
the articles of the mentor goes with an increase of almost 30%, and
married students publish about 19% more. The prestige of the program has
no visible effect. These are associations, not effects of an
intervention. The generalized Poisson and the NB2 agree, while the
Poisson standard errors are about a quarter too small. An analyst who
uses `glm.nb()` here loses nothing. The generalized Poisson has the same
mean and variance functions and another shape, so the conclusions do not
depend on the shape of the negative binomial.

## Underdispersed counts: cotton bolls

The question is at which growth stages the loss of leaves reduces the
yield of cotton. In the experiment of Zeviani et al. (2014) leaves were
removed at one of five stages, at five levels from 0 to 100%, with five
replicates. The response is the number of bolls of two plants at
harvest. The data are those of `cottonbolls` in the package mpcmp. The
means are modeled as there, with a quadratic curve in the defoliation
for each stage and a common value without defoliation.

``` r

stages <- c("vegetative", "flower.bud", "blossom", "fig", "boll")
cotton <- data.frame(
  stage = factor(rep(stages, each = 25), stages),
  def = rep(rep(0:4 / 4, each = 5), 5),
  bolls = c(10, 9, 8, 8, 10, 11, 9, 10, 10, 10, 8, 8, 10, 8, 9, 9, 7, 7, 8, 9, 8, 6, 6, 5, 6,
            7, 8, 8, 9, 10, 9, 12, 7, 10, 9, 8, 9, 9, 10, 8, 11, 10, 7, 8, 8, 7, 7, 7, 7, 8,
            10, 9, 8, 12, 8, 7, 5, 5, 7, 5, 6, 5, 7, 4, 7, 8, 5, 7, 6, 4, 5, 5, 4, 4, 5,
            8, 10, 7, 8, 10, 9, 6, 6, 8, 6, 9, 7, 11, 8, 9, 6, 6, 6, 6, 7, 3, 3, 2, 4, 3,
            11, 7, 9, 12, 11, 9, 13, 8, 10, 10, 9, 7, 7, 9, 9, 8, 8, 10, 8, 10, 9, 8, 10, 8,
            10))
g3 <- glm(bolls ~ stage:def + stage:I(def^2), poisson, cotton)
index <- with(cotton, tapply(bolls, list(stage, def), function(y) var(y) / mean(y)))
c(range(index), pearson = sum(residuals(g3, "pearson")^2) / df.residual(g3))
#>                          pearson 
#> 0.02777778 0.41666667 0.24102471
```

Within the 25 treatments the variance is between 0.03 and 0.42 of the
mean, and the Pearson estimate of the dispersion is 0.24. The LKD
reaches such values only with a finite support, through
`truncate = TRUE`. The third candidate is the gamma-count distribution
used by Zeviani et al. (2014): events are separated by independent gamma
times with shape `alpha`, and `alpha` above 1 gives regular events and
underdispersion. There `exp(eta)` is the rate of events, and the mean
count is somewhat smaller. It is written with
[`pgamma()`](https://rdrr.io/r/stats/GammaDist.html), which shows how a
distribution from elsewhere enters `fit_reg()`.

``` r

trunc_lkd <- count_model(
  function(eta, s, n) list(mu = exp(eta), phi = s[["phi"]], beta = s[["beta"]],
                           truncate = TRUE),
  list(c(phi = 0.2, beta = 0.1), c(phi = 0.4, beta = 0.3), c(phi = 0.5, beta = 0.6)),
  lower = c(0.01, 0), upper = c(2, 0.95))
# P(N <= q) = P(sum of the first q + 1 times > 1)
pgc <- function(q, rate, alpha, lower.tail = TRUE, log.p = FALSE) {
  pgamma(rate, alpha * (q + 1), lower.tail = !lower.tail, log.p = log.p)
}
# Difference of two probabilities of the smaller tail, which keeps the digits
dgc <- function(x, rate, alpha, log = FALSE) {
  f <- ifelse(x * alpha > rate, pgc(x - 1, rate, alpha, FALSE) - pgc(x, rate, alpha, FALSE),
              pgc(x, rate, alpha) - pgc(x - 1, rate, alpha))
  if (log) base::log(f) else f
}
gamma_count <- count_model(
  function(eta, s, n) list(rate = s[["alpha"]] * exp(eta), alpha = s[["alpha"]]),
  list(c(alpha = 2), c(alpha = 6)), lower = 0.05, d = dgc, p = pgc)
bolls <- lapply(list(poisson = pois, trunc.lkd = trunc_lkd, gamma.count = gamma_count),
                fit_reg, g = g3)
compare(bolls)
#>             logLik df   AIC at.bound
#> poisson     -255.8 11 533.6         
#> trunc.lkd   -211.4 13 448.9     beta
#> gamma.count -208.4 12 440.8
```

The estimate of `beta` is 0, so `phi` alone is enough for the LKD, whose
log-likelihood is 44 units above that of the Poisson. The gamma-count
model gains another 3 units and is the best of the three. The LKD is a
second opinion: a conclusion that both support does not depend on the
exact form of the distribution. The question is answered by a test for
each stage that both of its coefficients are 0.

``` r

bolls$trunc.lkd <- fit_reg(g3, trunc_lkd, fixed = c(beta = 0))
stage_test <- function(fit, extra = NULL) {
  vapply(stages, function(s) {
    zero <- setNames(c(0, 0), paste0("stage", s, c(":def", ":I(def^2)")))
    small <- fit_reg(g3, fit$model, fixed = c(zero, extra))
    pchisq(2 * (fit$logLik - small$logLik), 2, lower.tail = FALSE)
  }, numeric(1))
}
signif(cbind(poisson = stage_test(bolls$poisson),
             trunc.lkd = stage_test(bolls$trunc.lkd, c(beta = 0)),
             gamma.count = stage_test(bolls$gamma.count)), 2)
#>            poisson trunc.lkd gamma.count
#> vegetative 8.2e-02   1.0e-04     2.4e-05
#> flower.bud 4.4e-01   2.4e-02     2.4e-02
#> blossom    9.5e-05   1.1e-13     7.4e-15
#> fig        7.0e-06   6.1e-15     1.2e-17
#> boll       1.0e+00   8.5e-01     9.9e-01
```

At the 5% level the Poisson finds an effect at the blossom and fig
stages only. Both models that allow underdispersion add a clear effect
at the vegetative stage and some evidence at the flower bud stage, and
none finds an effect at the last stage. The Poisson assumes a variance
about four times too large, so its tests are too conservative. The
ratios of the number of bolls at 100% defoliation to that at 0% show the
size of the effects.

``` r

L <- cbind(diag(5), diag(5))  # sum of the linear and the quadratic coefficient
dimnames(L) <- list(stages, names(coef(g3))[-1])
round(cbind(ratios(bolls$trunc.lkd, L), ratios(bolls$poisson, L)[, 1:3]), 2)
#>            ratio lower upper se.log ratio lower upper
#> vegetative  0.68  0.58  0.80   0.08  0.69  0.49  0.97
#> flower.bud  0.80  0.68  0.94   0.08  0.82  0.60  1.13
#> blossom     0.56  0.46  0.69   0.10  0.57  0.39  0.83
#> fig         0.37  0.29  0.46   0.12  0.39  0.25  0.60
#> boll        0.96  0.83  1.11   0.07  0.99  0.73  1.33
```

Complete defoliation costs about 60% of the bolls at the fig stage, 45%
at the blossom stage, 30% at the vegetative stage and 20% at the flower
bud stage. The Poisson interval includes 1 at the flower bud stage and
barely excludes it at the vegetative one, where the test of the whole
curve above does not reject. In the figure the residuals of the Poisson
have a slope of about one half, the mark of underdispersion. If only
standard errors are needed, `family = quasipoisson` is a simple remedy;
probabilities need a distribution.

``` r

set.seed(1)
par(mar = c(4, 4, 0.5, 0.5))
qq_two(bolls$poisson, bolls$trunc.lkd, c("Poisson", "truncated LKD"))
```

![Normal plot of the quantile residuals of the cotton bolls: those of
the truncated LKD follow the line, except the largest, which lie above
it, and those of the Poisson are much
flatter](fitting-counts_files/figure-html/unnamed-chunk-16-1.png)

The parameter `mu` of the truncated LKD is not exactly the mean, which
has to be computed from the fitted distribution. The two agree here even
for the smallest `mu`. With a mean near 1 they do not, see
[`vignette("lagrangedist")`](https://evandeilton.github.io/lagrangedist/articles/lagrangedist.md).

``` r

a <- bolls$trunc.lkd$args
y <- 0:lkd_support_end(min(a$mu), a$phi)
round(c(mu = min(a$mu), mean = sum(y * dlkd(y, min(a$mu), a$phi, truncate = TRUE))), 3)
#>    mu  mean 
#> 3.289 3.289
```

The support ends at a count that depends on the parameters, and the
likelihood is 0 if an observed count lies beyond it. For `beta > 0` its
slope can jump where a count enters the support, as
[`vignette("cpp-interface")`](https://evandeilton.github.io/lagrangedist/articles/cpp-interface.md)
shows; then prefer likelihood ratios to standard errors.

## Numbers of successes: germinating seeds

The question is whether the effect of a root extract on germination
differs between two seed varieties. Crowder (1978) gives the numbers of
seeds, between 4 and 81, and of germinated seeds on 21 plates; the data
are `orob2` in the package aod. Plates with the same treatment can
differ more than the binomial allows.

``` r

seeds <- data.frame(
  variety = factor(rep(c("O75", "O73"), c(11, 10))),
  root = factor(rep(c("bean", "cucumber", "bean", "cucumber"), c(5, 6, 5, 5))),
  n = c(39, 62, 81, 51, 39, 6, 74, 72, 51, 79, 13, 16, 30, 28, 45, 4, 12, 41, 30, 51, 7),
  y = c(10, 23, 23, 26, 17, 5, 53, 55, 32, 46, 10, 8, 10, 8, 23, 0, 3, 22, 15, 32, 3))
g4 <- glm(cbind(y, n - y) ~ root * variety, binomial, seeds)
```

The quasi-Polya distribution of type II (QPD-II) has mean `size * prob`
and two dispersion parameters. The binomial has `s = r = 0`, the
quasi-binomial of type II (QBD-II) has `r` equal to 0, and the
beta-binomial has `s = 0`. Negative values are allowed within limits
that depend on `prob` and on the size. The conditions of
[`?dqpd2`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
must hold for every plate, so the largest plate usually sets the limit.

``` r

qbd2 <- count_model(function(eta, s, n) {
  prob <- plogis(eta)
  if (s[["s"]] >= 0 || all(n < 2 | pmin(prob, 1 - prob) + n * s[["s"]] > 0))
    list(size = n, prob = prob, s = s[["s"]])
}, list(c(s = 0.002), c(s = 0.03)), lower = -Inf, d = dqbd2, p = pqbd2)
beta_bin <- count_model(function(eta, s, n) list(size = n, prob = plogis(eta), r = s[["r"]]),
                        list(c(r = 0.005), c(r = 0.05)), lower = 0, d = dqpd2, p = pqpd2)
binomial2 <- count_model(function(eta, s, n) list(size = n, prob = plogis(eta)),
                         d = dbinom, p = pbinom)
germ <- lapply(list(binomial = binomial2, qbd2 = qbd2, beta.binomial = beta_bin), fit_reg,
               g = g4)
compare(germ)
#>               logLik df   AIC at.bound
#> binomial       -54.9  4 117.9         
#> qbd2           -53.8  5 117.5         
#> beta.binomial  -53.8  5 117.5
# Two tests of the binomial
round(c(pearson = pchisq(sum(residuals(g4, "pearson")^2), df.residual(g4), lower.tail = FALSE),
        qbd2 = pchisq(2 * (germ$qbd2$logLik - germ$binomial$logLik), 1,
                      lower.tail = FALSE)), 3)
#> pearson    qbd2 
#>   0.017   0.124
```

All AIC values are within 1 unit, and the evidence against the binomial
depends on the test: the Pearson statistic has a p-value of 0.017, and
the likelihood ratio 0.124. The latter has the usual chi-squared
distribution, since small negative `s` are admissible and 0 is no edge.
Allowing for overdispersion is prudent, since the seeds of a plate share
its conditions. In the beta-binomial the correlation between two seeds
of a plate is r/(1 + r) for any size. In the QBD-II with a constant `s`
it changes with the size, so here the beta-binomial is easier to
explain. The odds ratios of cucumber to bean are computed for each
variety; their quotient is the interaction.

``` r

L <- rbind(O73 = c(0, 1, 0, 0), O75 = c(0, 1, 0, 1), interaction = c(0, 0, 0, 1))
colnames(L) <- names(coef(g4))
lapply(germ[c("binomial", "beta.binomial")], function(f) round(ratios(f, L), 2))
#> $binomial
#>             ratio lower upper se.log
#> O73          1.72  1.05  2.80   0.25
#> O75          3.74  2.64  5.29   0.18
#> interaction  2.18  1.19  3.97   0.31
#> 
#> $beta.binomial
#>             ratio lower upper se.log
#> O73          1.69  0.94  3.02   0.30
#> O75          3.74  2.37  5.92   0.23
#> interaction  2.22  1.06  4.66   0.38
```

The cucumber extract multiplies the odds of germination by about 3.7 for
O75 and by 1.7 for O73, where the interval includes 1. The interaction
is a factor of 2.2, and the beta-binomial interval, from just above 1 to
4.7, is wider than the binomial one. With 21 plates the chi-squared
approximation deserves a check. A parametric bootstrap simulates from
the fit without interaction and repeats both fits.

``` r

none <- setNames(0, names(coef(g4))[4])
lr_stat <- function(g, model) {
  2 * (fit_reg(g, model)$logLik - fit_reg(g, model, fixed = none)$logLik)
}
stat <- lr_stat(g4, beta_bin)
null_args <- fit_reg(g4, beta_bin, fixed = none)$args
one_start <- replace(beta_bin, "start", list(list(c(r = 0.02))))
set.seed(1)
simulated <- replicate(199, {
  g <- g4
  g$y <- do.call(rqpd2, c(list(nrow(seeds)), null_args)) / seeds$n
  lr_stat(g, one_start)
})
round(c(binomial = pchisq(lr_stat(g4, binomial2), 1, lower.tail = FALSE),
        beta.binomial = pchisq(stat, 1, lower.tail = FALSE),
        bootstrap = (1 + sum(simulated >= stat)) / 200), 3)
#>      binomial beta.binomial     bootstrap 
#>         0.011         0.042         0.075
```

The p-value goes from 0.011 for the binomial to 0.042 for the
beta-binomial and to 0.075 with the bootstrap, which has a Monte Carlo
error of about 0.02; use 1000 or more samples for a report. The effect
of the extract on O75 is clear, and the evidence for a difference
between the varieties is only moderate. A binomial analysis would
overstate it.

## Your own data, and when a fit fails

This section tells what to change and what to try. For new data, fit a
[`glm()`](https://rdrr.io/r/stats/glm.html) with your formula, including
`offset(log(exposure))` if the exposures differ, and pass it to
`fit_reg()` with one of the models above. The covariates can have any
scale. If the `par` of a model uses a covariate directly, remove
incomplete rows first, since [`glm()`](https://rdrr.io/r/stats/glm.html)
drops them. Frequencies as `weights` are not supported.

If no start has a positive likelihood, a count is outside the support or
a size makes the dispersion inadmissible: start from a larger `phi`, or
from an `s` and `r` nearer to 0. If the starts disagree, add more and
keep the best. If a dispersion parameter ends at its lower bound, report
the simpler model. A warning about an upper bound means that the bound
has to be raised, unless it is a limit of the model, as `share = 1` is.
At the edge of the admissible values, as with a very negative `s`, there
are no standard errors; compare likelihoods instead. With sizes of 1 the
dispersion cannot be estimated. If the residuals bend against a
covariate, change the mean before the distribution. If observations come
in groups, such as repeated counts of one person, none of these models
is enough, since they all assume independent counts.

For large data or many fits, a package can call the C++ headers, which
give the gradient and the Hessian of the log mass functions, including
the truncated LKD; see
[`vignette("cpp-interface")`](https://evandeilton.github.io/lagrangedist/articles/cpp-interface.md).

## References

These are the sources of the data and the methods.

Crowder, M. J. (1978). Beta-binomial anova for proportions. *Applied
Statistics*, 27(1), 34-37. <https://doi.org/10.2307/2346223>

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, 5(3), 236-244.
<https://doi.org/10.1080/10618600.1996.10474708>

Long, J. S. (1990). The origins of sex differences in science. *Social
Forces*, 68(4), 1297-1315. <https://doi.org/10.2307/2579146>

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610. <https://doi.org/10.1080/01621459.1987.10478472>

Zeviani, W. M., Ribeiro, P. J., Bonat, W. H., Shimakura, S. E. and
Muniz, J. A. (2014). The gamma-count distribution in the analysis of
experimental underdispersed data. *Journal of Applied Statistics*,
41(12), 2616-2626. <https://doi.org/10.1080/02664763.2014.922168>

# Fitting count data by maximum likelihood

This vignette fits the distributions of the package to three real data
sets: counts that vary more than a Poisson variable, counts that vary
less, and numbers of successes. Each analysis looks at the data, fits a
few candidates, compares them and checks the chosen one against the
observed frequencies. The distributions themselves are introduced in
[`vignette("lagrangedist")`](https://evandeilton.github.io/lagrangedist/articles/lagrangedist.md).

``` r

library(lagrangedist)
```

## Overdispersed counts

The first data set is the number of pregnancies of 532 women of Pima
heritage, at least 21 years old, from the data frames `Pima.tr` and
`Pima.te` of the package MASS. The frequencies of the counts are typed
here. The mean, the dispersion index (variance over mean) and the share
of zeros are the first things to look at.

``` r

# table(c(MASS::Pima.tr$npreg, MASS::Pima.te$npreg))
preg <- data.frame(y = 0:17, freq = c(77, 116, 79, 57, 41, 31, 28, 29, 20, 19, 12, 7, 8,
                                      4, 2, 1, 0, 1))
describe <- function(y, freq) {
  n <- sum(freq)
  m <- sum(freq * y) / n
  c(n = n, mean = m, index = sum(freq * (y - m)^2) / (n - 1) / m,
    zeros = sum(freq[y == 0]) / n, poisson.zeros = exp(-m))
}
round(describe(preg$y, preg$freq), 3)
#>             n          mean         index         zeros poisson.zeros 
#>       532.000         3.517         3.119         0.145         0.030
```

The variance is about three times the mean, and there are almost five
times as many zeros as in a Poisson distribution with the same mean.
This does not yet show that zeros need a separate mechanism, because an
overdispersed distribution has more zeros too.

The candidates are nested in the Lagrangian Katz distribution (LKD). In
its Lagrangian parameters `b >= 0` and `0 <= beta < 1`, with
`b + beta < 1`, the Poisson has `b = beta = 0`, the generalized Poisson
has `beta = 0` and the negative binomial of type 1 (NB1) has `b = 0`.
Good coordinates for an optimizer are the logarithm of `mu`, the logit
of the sum `b + beta`, and the share of `beta` in that sum, which lies
between 0 and 1. All constraints are then simple bounds. A share of 0
gives the generalized Poisson and a share of 1 the NB1. The function
below works with frequencies, has an optional zero inflation probability
`pi`, and holds any coordinate at a given value.

``` r

to_par <- function(th) {
  # phi follows from b and beta as in ?dlkd: (1 - beta) / (1 - b - beta)^2
  total <- plogis(th[["lsum"]])
  beta <- total * th[["share"]]
  c(mu = exp(th[["lmu"]]), phi = (1 - beta) / (1 - total)^2,
    b = total * (1 - th[["share"]]), beta = beta, pi = th[["pi"]])
}

fit_lkd <- function(y, freq, fixed) {
  start <- c(lmu = log(sum(freq * y) / sum(freq)), lsum = 0, share = 0.5, pi = 0.05)
  lower <- c(lmu = -10, lsum = -10, share = 0, pi = 0)
  upper <- c(lmu = 10, lsum = 6, share = 1, pi = 0.95)
  free <- setdiff(names(start), names(fixed))
  nll <- function(th) {
    p <- to_par(c(th, fixed))
    -sum(freq * dzilkd(y, p[["mu"]], b = p[["b"]], beta = p[["beta"]], pi = p[["pi"]],
                       log = TRUE))
  }
  # Three starting points for the dispersion; the best result is kept
  runs <- lapply(c(-1, 0, 1), function(l) {
    start["lsum"] <- l
    optim(start[free], nll, method = "L-BFGS-B", lower = lower[free], upper = upper[free])
  })
  best <- runs[[which.min(vapply(runs, `[[`, numeric(1), "value"))]]
  if (best$convergence != 0) warning("optim: ", best$message)
  list(par = to_par(c(best$par, fixed)), logLik = -best$value, df = length(free))
}
```

The Poisson estimate is the sample mean. The other fits differ only in
what is held fixed.

``` r

fits <- list(gen.poisson = fit_lkd(preg$y, preg$freq, c(share = 0, pi = 0)),
             nb1 = fit_lkd(preg$y, preg$freq, c(share = 1, pi = 0)),
             lkd = fit_lkd(preg$y, preg$freq, c(pi = 0)),
             zero.infl.nb1 = fit_lkd(preg$y, preg$freq, c(share = 1)))
m <- sum(preg$freq * preg$y) / sum(preg$freq)
pois <- list(par = c(mu = m, phi = 1, b = 0, beta = 0, pi = 0), df = 1,
             logLik = sum(preg$freq * dpois(preg$y, m, log = TRUE)))
compare <- function(fits) {
  t(sapply(fits, function(f) c(f$par, logLik = f$logLik, AIC = 2 * f$df - 2 * f$logLik)))
}
round(compare(c(list(poisson = pois), fits)), 3)
#>                  mu   phi     b  beta pi    logLik      AIC
#> poisson       3.517 1.000 0.000 0.000  0 -1506.098 3014.196
#> gen.poisson   3.517 3.508 0.466 0.000  0 -1260.816 2525.633
#> nb1           3.517 3.299 0.000 0.697  0 -1259.571 2523.141
#> lkd           3.517 3.299 0.000 0.697  0 -1259.571 2525.141
#> zero.infl.nb1 3.517 3.299 0.000 0.697  0 -1259.571 2525.141
```

The Poisson is far behind. The full LKD ends at `b = 0`, which is the
NB1, and the zero inflation probability is estimated as 0. The extra
parameters gain nothing here, and the NB1 has the smallest AIC. The
zeros that looked excessive next to a Poisson are what this amount of
overdispersion produces. In the example of
[`?dzilkd`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)
the estimate of `pi` is not 0.

The advantage of the NB1 over the generalized Poisson is small, about
2.5 units of AIC.

### Tests at a boundary

Several of these comparisons place a parameter on the edge of its range,
where the usual chi-squared distribution of the likelihood ratio
statistic does not hold. The Poisson is the point `b = 0` of the
generalized Poisson with `b >= 0`, so under the Poisson the estimate
sits at 0 about half of the time. The limiting distribution is an equal
mixture of a point mass at 0 and a chi-squared with one degree of
freedom (Self and Liang, 1987), and the p-value is half of the usual
one. The same holds for the Poisson in the NB1.

The generalized Poisson is the edge `beta = 0` of the LKD, with one
difference. As `beta` and `-beta / (1 - beta)` give the same
distribution at fixed `mu` and `phi`, the log-likelihood has zero slope
in `beta` at 0 for any data, and a standard error for `beta` from the
Hessian there is meaningless. The distribution depends on `beta` through
`beta^2 / (1 - beta)`, which is the same for both values. This quantity
is nonnegative and has the value 0 at the edge, so the equal mixture
applies again when `phi > 1`.

``` r

stat <- 2 * c(poisson.vs.nb1 = fits$nb1$logLik - pois$logLik,
              gen.poisson.vs.lkd = fits$lkd$logLik - fits$gen.poisson$logLik)
signif(cbind(statistic = stat, p.value = pchisq(stat, 1, lower.tail = FALSE) / 2), 3)
#>                    statistic   p.value
#> poisson.vs.nb1        493.00 1.54e-109
#> gen.poisson.vs.lkd      2.49  5.72e-02
```

The Poisson is rejected, and the generalized Poisson is not at the 5%
level. The mixture does not apply to the Poisson against the full LKD,
since the Poisson is a corner where `b` and `beta` are both 0 and act on
the likelihood in the same way to first order. A parametric bootstrap is
a safe choice there.

### Checking the fit

A hanging rootogram shows where a distribution fails. The bars hang from
the square root of the expected frequency and have the square root of
the observed frequency as their length. A bar that ends above the zero
line means fewer observations than expected, and a bar that crosses it
means more.

``` r

rootogram <- function(y, freq, expected, main, ylim) {
  plot(y, sqrt(expected), type = "n", ylim = ylim, xlab = "y", ylab = "sqrt(frequency)",
       main = main)
  rect(y - 0.4, sqrt(expected) - sqrt(freq), y + 0.4, sqrt(expected),
       col = "#0072B2", border = "white")
  lines(y, sqrt(expected), type = "b", pch = 16, col = "#D55E00")
  abline(h = 0)
}
n <- sum(preg$freq)
nb1 <- fits$nb1$par
expected <- cbind(poisson = n * dpois(preg$y, m),
                  nb1 = n * dlkd(preg$y, nb1[["mu"]], b = 0, beta = nb1[["beta"]]))
old <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 0.5))
rootogram(preg$y, preg$freq, expected[, "poisson"], "Poisson", c(-8.5, 12))
rootogram(preg$y, preg$freq, expected[, "nb1"], "NB1", c(-8.5, 12))
```

![Hanging rootograms of the numbers of pregnancies for the Poisson,
which expects too few at 0, 1 and from 7 on and too many from 2 to 6,
and for the NB1, whose bars end near zero except at count 1 and at the
empty count 16](fitting-counts_files/figure-html/unnamed-chunk-6-1.png)

``` r

par(old)
round(cbind(preg, expected)[1:8, ], 1)
#>   y freq poisson  nb1
#> 1 0   77    15.8 85.7
#> 2 1  116    55.6 91.3
#> 3 2   79    97.7 80.5
#> 4 3   57   114.5 66.0
#> 5 4   41   100.7 52.1
#> 6 5   31    70.8 40.2
#> 7 6   28    41.5 30.5
#> 8 7   29    20.9 22.8
```

The NB1 follows the general shape of the data, but it expects more zeros
and fewer ones than were observed. A Pearson statistic, with rare counts
at the ends pooled, tells whether such differences are larger than
chance would give.

``` r

pearson <- function(y, freq, expected, first, last, estimated) {
  # Counts up to first and from last on form one class each
  class <- pmin(pmax(y, first), last)
  observed <- tapply(freq, class, sum)
  e <- tapply(expected, class, sum)
  k <- length(e)
  e[k] <- sum(freq) - sum(e[-k])  # includes counts above the largest in y
  x2 <- sum((observed - e)^2 / e)
  df <- k - 1 - estimated
  signif(c(statistic = x2, df = df, p.value = pchisq(x2, df, lower.tail = FALSE)), 3)
}
pearson(preg$y, preg$freq, expected[, "nb1"], first = 0, last = 13, estimated = 2)
#> statistic        df   p.value 
#>   23.6000   11.0000    0.0146
```

The NB1 is the best of the candidates and still does not describe these
data fully: the test rejects it at the 5% level. An information
criterion ranks distributions and does not say that the first one is
adequate. The women differ in age, and a regression on age is a natural
next step.

### Intervals

A profile likelihood interval contains the values of a parameter that
are not rejected by the likelihood ratio test. It follows from the
function above by holding one coordinate fixed and maximizing over the
other. For the NB1, `phi = 1 / (1 - beta)`, so an interval for `beta`
gives one for `phi`.

``` r

profile_interval <- function(name, estimate, width) {
  excess <- function(value) {
    fixed <- c(setNames(value, name), share = 1, pi = 0)
    2 * (fits$nb1$logLik - fit_lkd(preg$y, preg$freq, fixed)$logLik) - qchisq(0.95, 1)
  }
  c(uniroot(excess, c(estimate - width, estimate), tol = 1e-6)$root,
    uniroot(excess, c(estimate, estimate + width), tol = 1e-6)$root)
}
ci_mu <- exp(profile_interval("lmu", log(nb1[["mu"]]), 0.5))
ci_phi <- 1 / (1 - plogis(profile_interval("lsum", qlogis(nb1[["beta"]]), 1)))
round(rbind(mu = c(estimate = nb1[["mu"]], lower = ci_mu[1], upper = ci_mu[2]),
            phi = c(nb1[["phi"]], ci_phi)), 2)
#>     estimate lower upper
#> mu      3.52  3.24  3.82
#> phi     3.30  2.88  3.81
```

The interval for `phi` is far from 1, so the usual chi-squared cutoff is
appropriate. The intervals assume the NB1, so its lack of fit applies to
them too. For an interval that reaches the boundary, the mixture
described above applies to the boundary value itself.

## Underdispersed counts

Events that recur regularly give counts with less variation than a
Poisson variable. The data frame `geyser` of the package MASS has the
waiting times and durations of 299 eruptions of the Old Faithful geyser,
recorded continuously from August 1 to August 15, 1985. The sum of the
waiting times gives the time of each eruption, and the counts are the
numbers of eruptions longer than three minutes in consecutive windows of
six hours. Some durations at night were recorded only as short, medium
or long and coded as 2, 3 or 4 minutes, so the medium ones are not
counted.

``` r

hours <- cumsum(MASS::geyser$waiting) / 60
long <- MASS::geyser$duration > 3
count_windows <- function(width) {
  n <- floor(max(hours) / width)  # complete windows only
  tabulate(floor(hours[long] / width) + 1, nbins = n)
}
six <- count_windows(6)
table(six)
#> six
#>  2  3  4  5 
#> 12 27 18  3
round(cor(six[-1], six[-length(six)]), 2)
#> [1] -0.14
table(two = count_windows(2))
#> two
#>   0   1   2 
#>  17 134  29
```

Neighboring windows are weakly correlated and are treated as
independent. The windows of two hours are used at the end of the
section. The frequencies are typed again, so that the rest does not
depend on MASS.

``` r

geyser6 <- data.frame(y = 2:5, freq = c(12, 27, 18, 3))
round(describe(geyser6$y, geyser6$freq), 3)
#>             n          mean         index         zeros poisson.zeros 
#>        60.000         3.200         0.210         0.000         0.041
```

The LKD on all counts has an index of at least 1, and 0.21 is far below
it, so the fit needs `truncate = TRUE`, which normalizes the
distribution on a finite support. The support depends on the parameters,
and this matters to an optimizer in two ways. First, parameters whose
support ends before the largest observed count have likelihood zero, and
a search cannot start there. Second, a count enters the support with
probability zero, through a factor of the mass function that vanishes.
The likelihood is continuous at that point, but its slope can change
abruptly, as a figure in
[`vignette("cpp-interface")`](https://evandeilton.github.io/lagrangedist/articles/cpp-interface.md)
shows. A derivative-free method such as Nelder-Mead, run from several
points, does not rely on the slope.

``` r

fit_trunc <- function(y, freq, beta = NULL) {
  nll <- function(th) {
    if (!is.null(beta)) th[3] <- beta
    if (th[3] < 0 || th[3] > 0.99) return(Inf)
    value <- -sum(freq * dlkd(y, exp(th[1]), exp(th[2]), th[3], truncate = TRUE, log = TRUE))
    if (is.finite(value)) value else Inf
  }
  starts <- expand.grid(lmu = log(sum(freq * y) / sum(freq) * c(0.9, 1.1)),
                        lphi = log(c(0.1, 0.3, 0.6)), beta = c(0.1, 0.5))
  if (!is.null(beta)) starts <- unique(starts[1:2])
  usable <- apply(starts, 1, function(s) is.finite(nll(s)))
  if (!any(usable)) stop("no starting point has a support that contains all counts")
  runs <- apply(starts[usable, ], 1, function(s) {
    # The second run restarts the simplex at the end of the first
    first <- optim(s, nll, control = list(maxit = 2000))
    optim(first$par, nll, control = list(maxit = 2000, reltol = 1e-12))
  })
  values <- vapply(runs, `[[`, numeric(1), "value")
  best <- runs[[which.min(values)]]
  if (best$convergence != 0) warning("optim did not converge")
  list(par = c(mu = exp(best$par[[1]]), phi = exp(best$par[[2]]),
               beta = if (is.null(beta)) best$par[[3]] else beta),
       logLik = -best$value, starts = c(all = nrow(starts), usable = sum(usable)),
       spread = diff(range(values)))
}
fit6 <- fit_trunc(geyser6$y, geyser6$freq)
round(fit6$par, 3)
#>    mu   phi  beta 
#> 3.201 0.233 0.000
fit6$starts
#>    all usable 
#>     12      9
fit6$spread < 1e-6
#> [1] TRUE
m6 <- sum(geyser6$freq * geyser6$y) / sum(geyser6$freq)
c(lkd = fit6$logLik, poisson = sum(geyser6$freq * dpois(geyser6$y, m6, log = TRUE)))
#>       lkd   poisson 
#> -73.58954 -96.93776
```

Three starting points are unusable, and the others lead to the same
maximum. The estimate of `beta` is 0 again, so two parameters are
enough, and the log-likelihood is about 23 units above that of the
Poisson.

In the truncated distribution `mu` and `phi` are parameters, not the
mean and the dispersion index. These are computed from the fitted mass
function. The second row repeats the fit for windows of two hours, whose
mean is near 1, where the truncation acts more. There `beta` is fixed at
0, because three frequencies cannot determine three parameters.

``` r

geyser2 <- data.frame(y = 0:2, freq = c(17, 134, 29))
fit2 <- fit_trunc(geyser2$y, geyser2$freq, beta = 0)
fitted_moments <- function(par) {
  end <- lkd_support_end(par[["mu"]], par[["phi"]], par[["beta"]])
  f <- dlkd(0:end, par[["mu"]], par[["phi"]], par[["beta"]], truncate = TRUE)
  m <- sum(0:end * f)
  c(par[c("mu", "phi")], mean = m, index = sum((0:end - m)^2 * f) / m,
    last.count = end)
}
round(rbind(six.hours = fitted_moments(fit6$par), two.hours = fitted_moments(fit2$par)), 3)
#>              mu   phi  mean index last.count
#> six.hours 3.201 0.233 3.200 0.232          6
#> two.hours 1.138 0.214 1.067 0.235          2
```

For six hours the two pairs nearly agree. For two hours the fitted mean
is 1.067, which is the sample mean, while `mu` is 1.138. A report should
give the computed mean and index. The fit for six hours is close to the
observed frequencies, unlike the Poisson.

``` r

y <- 0:9
observed <- replace(numeric(10), geyser6$y + 1, geyser6$freq)
f6 <- 60 * dlkd(y, fit6$par[["mu"]], fit6$par[["phi"]], fit6$par[["beta"]], truncate = TRUE)
plot(y, observed, type = "h", lwd = 8, lend = 1, col = "grey70", ylim = c(0, 30),
     xlab = "long eruptions in six hours", ylab = "number of windows")
lines(y, f6, type = "b", pch = 16, col = "#0072B2")
lines(y, 60 * dpois(y, m6), type = "b", pch = 17, lty = 2, col = "#D55E00")
legend("topright", c("observed", "truncated LKD", "Poisson"), bty = "n",
       lty = c(1, 1, 2), lwd = c(8, 1, 1), pch = c(NA, 16, 17),
       col = c("grey70", "#0072B2", "#D55E00"))
```

![Observed numbers of six-hour windows with 0 to 9 long eruptions, close
to the truncated LKD and far from the wider
Poisson](fitting-counts_files/figure-html/unnamed-chunk-13-1.png)

## Numbers of successes

When each count has an upper bound known in advance, the quasi-Polya
distribution of type II (QPD-II) contains the usual candidates. The data
are the numbers of boys among 12 children in 6115 families of
nineteenth-century Saxony, collected by Geissler and available as the
data set `Saxony` of the package vcd. The binomial has `s = r = 0`, the
beta-binomial has `s = 0`, and the quasi-binomial of type II (QBD-II)
has `r` equal to 0.

``` r

boys <- data.frame(y = 0:12, freq = c(3, 24, 104, 286, 670, 1033, 1343, 1112, 829, 478,
                                      181, 45, 7))
n <- sum(boys$freq)
p <- sum(boys$freq * boys$y) / (12 * n)
c(prob = p, variance = sum(boys$freq * (boys$y - 12 * p)^2) / (n - 1),
  binomial.variance = 12 * p * (1 - p))
#>              prob          variance binomial.variance 
#>          0.519215          3.489840          2.995569
```

The variance is somewhat larger than that of the binomial. The
dispersion parameters may be negative within limits that depend on
`prob` and on the size, so the admissible space is not a box. The
function `admissible()` states the conditions of
[`?dqpd2`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
for a size of at least 2, and the search treats all other points as
having likelihood zero. For data with several sizes the conditions must
hold for each of them. The pairs `(s, r)` and `(s + r, -r)` give the
same distribution, and a nonnegative `r` selects one of them.

``` r

admissible <- function(size, prob, s, r) {
  m <- min(prob, 1 - prob)
  ends <- size * s + c(1, size - 1) * r
  all(1 + ends > 0) &&
    ((s >= 0 && r >= 0) || (all(m + ends > 0) && m + 2 * s + r > 0))
}

fit_qpd2 <- function(y, freq, size, free) {
  par_of <- function(th) {
    # s and r are of the order of 1 / size
    c(prob = plogis(th[[1]]), replace(c(s = 0, r = 0), free, th[-1] / size))
  }
  nll <- function(th) {
    p <- par_of(th)
    if (p[["r"]] < 0 || !admissible(size, p[["prob"]], p[["s"]], p[["r"]])) return(Inf)
    -sum(freq * dqpd2(y, size, p[["prob"]], p[["s"]], p[["r"]], log = TRUE))
  }
  runs <- lapply(c(0.05, 0.5, 2), function(d) {
    first <- optim(c(0, rep(d, length(free))), nll, control = list(maxit = 2000))
    optim(first$par, nll, control = list(maxit = 2000, reltol = 1e-14))
  })
  best <- runs[[which.min(vapply(runs, `[[`, numeric(1), "value"))]]
  if (best$convergence != 0) warning("optim did not converge")
  list(par = par_of(best$par), logLik = -best$value, df = 1 + length(free))
}
sax <- list(binomial = list(par = c(prob = p, s = 0, r = 0), df = 1,
                            logLik = sum(boys$freq * dbinom(boys$y, 12, p, log = TRUE))),
            qbd2 = fit_qpd2(boys$y, boys$freq, 12, "s"),
            beta.binomial = fit_qpd2(boys$y, boys$freq, 12, "r"),
            qpd2 = fit_qpd2(boys$y, boys$freq, 12, c("s", "r")))
round(compare(sax), 4)
#>                 prob       s      r    logLik      AIC
#> binomial      0.5192  0.0000 0.0000 -12534.17 25070.34
#> qbd2          0.5192  0.0073 0.0000 -12492.88 24989.76
#> beta.binomial 0.5192  0.0000 0.0152 -12492.87 24989.74
#> qpd2          0.5193 -0.0351 0.1111 -12492.62 24991.24
```

One dispersion parameter raises the log-likelihood by about 41 units,
and it hardly matters which one. The QBD-II and the beta-binomial differ
by less than 0.02 units, and the second dispersion parameter of the
QPD-II does not pay for itself in AIC. In the QPD-II the estimate of `s`
is negative, which is admissible because `r` is positive. The choice
between the two simpler distributions can rest on convenience; the
beta-binomial has the familiar reading of a probability that varies
between families.

The boundary question has a different answer here. The value `s = 0` of
the QBD-II is inside its range, as small negative values are admissible,
so the binomial can be tested against the QBD-II with the usual
chi-squared distribution. The same is true of the beta-binomial,
`s = 0`, inside the QPD-II when `r` is positive. The QBD-II is
different: by the symmetry in `(s, r)` the QPD-II depends on `r` through
its square once `s + r / 2` is given, so `r` equal to 0 is an edge, and
the usual chi-squared distribution does not apply there.

``` r

stat <- 2 * c(binomial.vs.qbd2 = sax$qbd2$logLik - sax$binomial$logLik,
              beta.binomial.vs.qpd2 = sax$qpd2$logLik - sax$beta.binomial$logLik)
signif(cbind(statistic = stat, p.value = pchisq(stat, 1, lower.tail = FALSE)), 3)
#>                       statistic  p.value
#> binomial.vs.qbd2         82.600 1.01e-19
#> beta.binomial.vs.qpd2     0.503 4.78e-01
```

The rootograms of the binomial and of the beta-binomial locate the
difference.

``` r

bb <- sax$beta.binomial$par
expected <- n * cbind(binomial = dbinom(boys$y, 12, p),
                      beta.binomial = dqpd2(boys$y, 12, bb[["prob"]], r = bb[["r"]]))
old <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 0.5))
rootogram(boys$y, boys$freq, expected[, "binomial"], "binomial", c(-5, 40))
rootogram(boys$y, boys$freq, expected[, "beta.binomial"], "beta-binomial", c(-5, 40))
```

![Hanging rootograms of the numbers of boys for the binomial, which
expects too few families at both ends, and for the beta-binomial, whose
bars end near
zero](fitting-counts_files/figure-html/unnamed-chunk-17-1.png)

``` r

par(old)
round(cbind(boys, expected))
#>     y freq binomial beta.binomial
#> 1   0    3        1             2
#> 2   1   24       12            23
#> 3   2  104       72           105
#> 4   3  286      258           311
#> 5   4  670      628           656
#> 6   5 1033     1085          1036
#> 7   6 1343     1367          1258
#> 8   7 1112     1266          1182
#> 9   8  829      854           854
#> 10  9  478      410           462
#> 11 10  181      133           178
#> 12 11   45       26            44
#> 13 12    7        2             5
pearson(boys$y, boys$freq, expected[, "beta.binomial"], first = 1, last = 11, estimated = 2)
#> statistic        df   p.value 
#>   13.9000    8.0000    0.0842
```

The binomial expects too few families with very few or very many boys.
The beta-binomial corrects this. It expects fewer families with six boys
than the 1343 observed, but the Pearson test, with each end pooled with
its neighbor, does not reject it at the 5% level.

## Regression and derivatives

The functions of the package accept a vector for each parameter, so a
regression replaces `mu` or `prob` in the log-likelihoods above by a
function of covariates. For a larger model, a package can call the C++
headers directly, which also give the gradient and the Hessian of the
log mass functions, including those of the truncated LKD. See
[`vignette("cpp-interface")`](https://evandeilton.github.io/lagrangedist/articles/cpp-interface.md).

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

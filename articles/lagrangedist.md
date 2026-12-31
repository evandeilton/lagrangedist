# Lagrangian and quasi-probability distributions with lagrangedist

Counts rarely follow the Poisson or the binomial distribution closely.
This vignette shows how to choose among the distributions of the package
for a given set of counts, what their parameters mean and where the
distributions come from. Four real data sets are described and compared
with candidate distributions. Regression models are the subject of
[`vignette("fitting-counts")`](https://evandeilton.github.io/lagrangedist/articles/fitting-counts.md),
and calls from C++ that of
[`vignette("cpp-interface")`](https://evandeilton.github.io/lagrangedist/articles/cpp-interface.md).

``` r

library(lagrangedist)
```

## Which family suits the data

Two features of the data decide most of the choice: whether each count
has an upper bound known in advance, and how the variance compares with
that of the Poisson or the binomial. For counts without a bound, the
function below gives the mean, the dispersion index (variance over mean,
1 for a Poisson variable) and the share of zeros, next to the share in a
Poisson distribution with the same mean.

``` r

describe <- function(y) {
  m <- mean(y)
  round(c(n = length(y), mean = m, index = var(y) / m, zeros = mean(y == 0),
          poisson.zeros = exp(-m)), 3)
}
```

The first two examples come from the package AER: the numbers of
articles published by 915 doctoral students of biochemistry in the last
three years of the PhD, and the numbers of boating trips to Lake
Somerville, Texas, in 1980, reported by 659 registered boat owners. The
third is computed from the data frame `geyser` of the package MASS,
which records the eruptions of Old Faithful from August 1 to August 15,
1985. It is the number of eruptions longer than three minutes in
consecutive windows of six hours. Some durations at night were recorded
only as short, medium or long and coded as 2, 3 or 4 minutes, so the
medium ones are not counted.

``` r

data("PhDPublications", package = "AER")
data("RecreationDemand", package = "AER")
articles <- PhDPublications$articles
trips <- RecreationDemand$trips
rbind(articles = describe(articles), trips = describe(trips))
#>            n  mean  index zeros poisson.zeros
#> articles 915 1.693  2.191 0.301         0.184
#> trips    659 2.244 17.643 0.633         0.106
```

``` r

# Time of each eruption in hours, and counts in complete windows only
hours <- cumsum(MASS::geyser$waiting) / 60
long <- hours[MASS::geyser$duration > 3]
eruptions <- tabulate(floor(long / 6) + 1, nbins = floor(max(hours) / 6))
describe(eruptions)
#>             n          mean         index         zeros poisson.zeros 
#>        60.000         3.200         0.210         0.000         0.041
```

The articles and the trips are overdispersed, the trips strongly, and
the eruptions are underdispersed. The table gives the family to try
first. The last column names the usual distributions that the family
contains.

| Counts | Feature | Functions | Parameters | Contains |
|:---|:---|:---|:---|:---|
| no bound | index about 1 or more | [`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md) | `mu`, `phi`, `beta` | Poisson, generalized Poisson, negative binomial |
| no bound | index below 1 | `dlkd(truncate = TRUE)` | `mu`, `phi`, `beta` | binomial, see [`?dlkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md) |
| no bound | more zeros than the fitted [`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md) | [`dzilkd()`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md) | the same and `pi` | zero-inflated Poisson and negative binomial |
| successes out of `size` | more or less varied than the binomial | [`dqbd2()`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md) | `prob`, `s` | binomial |
| successes out of `size` | as above, with a second parameter for the shape | [`dqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md) | `prob`, `s`, `r` | binomial, beta-binomial, [`dqbd2()`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md) |

The index refers to counts with a common mean. If the mean depends on
covariates, part of the variation in the raw counts is due to them, and
what matters is the index around the regression. Raw counts with an
index near 1 can then be underdispersed given the covariates.

## Mean, dispersion and shape

This section fits the counts of articles and explains the parameters of
the Lagrangian Katz distribution (LKD). Its mean is `mu`, its variance
is `phi * mu`, and `beta` changes the shape while both stay fixed. This
holds when `phi` is at least `max(1 - beta, 1 / (1 - beta))`. Values
`0 <= beta < 1` are enough, as shown in the next section, and for a
given `phi` above 1 they run from one familiar distribution to another:
`beta = 0` is the generalized Poisson, and the largest value,
`beta = 1 - 1 / phi`, is the negative binomial. The Poisson has
`phi = 1` and `beta = 0`.

The function below maximizes the likelihood. Its coordinates are the
logarithm of `mu`, the logit of `b + beta`, where `b` is the second
dispersion parameter of
[`?dlkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md),
and the share of `beta` in that sum. A share of 0 is the generalized
Poisson and a share of 1 the negative binomial. The probability `pi` of
an extra zero is used later. The starting values, the bounds and the
unit of `log(mu)` follow the size and the dispersion of the counts.

``` r

fit_lkd <- function(y, fixed = NULL) {
  m <- mean(y)
  index <- max(var(y) / m, 1.05)
  unit <- sqrt(index / (m * length(y)))  # standard error of log(mean(y))
  par_of <- function(th) {
    total <- plogis(th[["lsum"]])
    beta <- total * th[["share"]]
    c(mu = m * exp(unit * th[["lmu"]]), phi = (1 - beta) / (1 - total)^2, beta = beta,
      b = total * (1 - th[["share"]]), pi = th[["pi"]])
  }
  # Rounding in optim() can put a coordinate just outside its bounds
  inside <- function(th) pmin(pmax(th, lower[free]), upper[free])
  nll <- function(th) {
    p <- par_of(c(inside(th), fixed))
    value <- -sum(dzilkd(y, p[["mu"]], beta = p[["beta"]], b = p[["b"]], pi = p[["pi"]], log = TRUE))
    if (is.finite(value)) value else 1e10
  }
  zeros <- max(mean(y == 0), 0.01)  # no estimate of pi is above the share of zeros
  # b + beta at the sample index, from the generalized Poisson to the negative binomial
  lsum <- qlogis(1 - index^-c(0.5, 0.75, 1))
  # The last start has little dispersion and most zeros from pi
  start <- cbind(lmu = c(0, 0, 0, -log(1 - 0.9 * zeros) / unit), lsum = c(lsum, -1),
                 share = c(0.1, 0.5, 0.9, 0.5), pi = c(0.1, 0.1, 0.1, 0.9) * zeros)
  lower <- c(lmu = -5 / unit, lsum = -10, share = 0, pi = 0)
  upper <- c(lmu = (5 - log(1 - 0.9 * zeros)) / unit, lsum = lsum[3] + 3, share = 1, pi = zeros)
  free <- setdiff(colnames(start), names(fixed))
  runs <- lapply(1:4, function(i) {
    optim(start[i, free], nll, method = "L-BFGS-B", lower = lower[free], upper = upper[free])
  })
  best <- runs[[which.min(vapply(runs, `[[`, numeric(1), "value"))]]
  if (best$convergence != 0) warning("optim: ", best$message)
  par <- par_of(c(inside(best$par), fixed))
  # The bounds of share and pi are natural limits; those of mu and phi only limit the search
  at <- best$par[c("lmu", "lsum")]
  if (any(at[1] < lower[1] + 0.01, at > upper[1:2] - 0.01)) warning("mu or phi is at a bound")
  if (par[["phi"]] < 1.001) warning("phi is at its minimum, as in a Poisson")
  c(par, logLik = -best$value, AIC = 2 * length(free) + 2 * best$value)
}
candidates <- function(y) {
  if (var(y) < mean(y)) stop("the index is below 1: use the truncated form")
  l <- sum(dpois(y, mean(y), log = TRUE))
  rbind(poisson = c(mean(y), 1, 0, 0, 0, l, 2 - 2 * l),
        gen.poisson = fit_lkd(y, c(share = 0, pi = 0)),
        neg.binomial = fit_lkd(y, c(share = 1, pi = 0)),
        lkd = fit_lkd(y, c(pi = 0)),
        zero.infl.gp = fit_lkd(y, c(share = 0)),
        zero.infl.nb = fit_lkd(y, c(share = 1)))
}
```

``` r

fit_articles <- candidates(articles)
round(fit_articles, 2)
#>                mu  phi beta   b pi   logLik     AIC
#> poisson      1.69 1.00  0.0 0.0  0 -1742.57 3487.15
#> gen.poisson  1.69 2.04  0.0 0.3  0 -1608.27 3220.54
#> neg.binomial 1.69 1.99  0.5 0.0  0 -1609.94 3223.87
#> lkd          1.69 2.04  0.0 0.3  0 -1608.27 3222.54
#> zero.infl.gp 1.69 2.04  0.0 0.3  0 -1608.27 3222.54
#> zero.infl.nb 1.69 1.99  0.5 0.0  0 -1609.94 3225.87
```

The students published 1.69 articles on average, with a variance about
twice the mean. The Poisson is more than 130 log-likelihood units
behind. The full LKD ends at `beta = 0`, so the generalized Poisson is
enough, and it is about 1.7 units ahead of the negative binomial, a
small difference. No extra zeros are needed: the 30% of zeros that look
excessive next to a Poisson follow from the overdispersion.

The negative binomial can be checked against
[`MASS::fitdistr()`](https://rdrr.io/pkg/MASS/man/fitdistr.html).
Without covariates its types 1 and 2 are the same distribution. In a
regression they differ, and the order of the models can change, as
[`vignette("fitting-counts")`](https://evandeilton.github.io/lagrangedist/articles/fitting-counts.md)
shows for these data.

``` r

reference <- as.numeric(logLik(MASS::fitdistr(articles, "negative binomial")))
all.equal(reference, fit_articles[["neg.binomial", "logLik"]], tolerance = 1e-6)
#> [1] TRUE
```

The right panel shows the upper tail on the log scale, where the
distributions separate.

``` r

gp <- fit_articles["gen.poisson", ]
nb <- fit_articles["neg.binomial", ]
colors <- c("#0072B2", "black", "#D55E00")
old <- par(mfrow = c(1, 2), mar = c(4, 4, 1, 0.5))
y <- 0:10
plot(y, tabulate(articles + 1)[y + 1] / length(articles), type = "h", lwd = 7, lend = 1,
     col = "grey75", ylim = c(0, 0.35), xlab = "articles", ylab = "probability")
matlines(y, cbind(dlkd(y, gp[["mu"]], gp[["phi"]]), dpois(y, mean(articles))), type = "b",
         pch = c(16, 17), lty = c(1, 3), col = colors[c(1, 3)])
y <- 0:18
tails <- cbind(plkd(y, gp[["mu"]], gp[["phi"]], lower.tail = FALSE),
               plkd(y, nb[["mu"]], b = 0, beta = nb[["beta"]], lower.tail = FALSE),
               ppois(y, mean(articles), lower.tail = FALSE))
plot(y, 1 - ecdf(articles)(y), log = "y", pch = 1, cex = 1.3, ylim = c(1e-6, 1),
     xlab = "y", ylab = "P(more than y)")
matlines(y, tails, lty = 1:3, lwd = 2, col = colors)
legend("bottomleft", c("observed", "gen. Poisson", "neg. binomial", "Poisson"),
       pch = c(1, NA, NA, NA), lty = c(NA, 1:3), lwd = 2, col = c("black", colors),
       bty = "n", cex = 0.8)
```

![Left: observed shares of students by number of articles, close to the
generalized Poisson while the Poisson has too few zeros and too many
counts from 1 to 3. Right: upper tail probabilities on a log scale; the
Poisson falls far below the data, and the generalized Poisson lies
slightly above the negative
binomial](lagrangedist_files/figure-html/unnamed-chunk-8-1.png)

``` r

par(old)
round(length(articles) * c(observed = mean(articles > 10), gen.poisson = tails[11, 1],
              neg.binomial = tails[11, 2], poisson = tails[11, 3]), 2)
#>     observed  gen.poisson neg.binomial      poisson 
#>         5.00         2.30         1.75         0.00
```

Five students published more than ten articles. The two overdispersed
distributions expect about two, and the Poisson practically none.
Covariates may explain some of these large counts.

## Where the distributions come from

This section derives the LKD, which explains its variance, its special
cases and the role of `beta`. Let f and g be probability generating
functions with g(0) \> 0, and let z(u) be the solution of z = u\\g(z)
with z(0) = 0. Lagrange’s expansion of f(z(u)) in powers of u has the
coefficients P(Y = 0) = f(0), \qquad P(Y = y) = \frac{1}{y!}
\left\[\frac{d^{\\y-1}}{dz^{\\y-1}} \left\\g(z)^y
f'(z)\right\\\right\]\_{z = 0}, \quad y \ge 1 . They add to one when the
mean g'(1) is at most 1, and define the Lagrangian distributions (Consul
and Famoye, 2006).

The equation has a direct reading. Let a population start with a random
number of individuals with generating function f, and let each
individual have a number of children with generating function g,
independently. The total size of the family tree of one individual,
counting that individual, has a generating function that satisfies z =
u\\g(z): one factor u for the individual and one z for each child. The
number of individuals ever born then has generating function f(z(u)). In
a queue with a single server, the children of a customer are those who
arrive during the service of that customer. If f describes the customers
waiting at the start, Y is the number served until the server is idle.
The mean g'(1) must be below 1 for the mean of Y to be finite.

The LKD takes both generating functions from the same family (Katz),
with 0 \< \beta \< 1, a \> 0 and b \ge 0, f(z) = \left(\frac{1 -
\beta}{1 - \beta z}\right)^{a/\beta}, \qquad g(z) = \left(\frac{1 -
\beta}{1 - \beta z}\right)^{b/\beta}, which are negative binomials of
sizes a/\beta and b/\beta with probability 1 - \beta. In the limit \beta
\to 0 they are Poisson with means a and b. Since g^y f' = a (1 -
\beta)^{k} (1 - \beta z)^{-k - 1} with k = (a + b y)/\beta, the
derivatives at 0 give P(Y = y) = \frac{a}{y!} \prod\_{j=1}^{y-1} (a + b
y + \beta j)\\ (1 - \beta)^{(a + b y)/\beta}, \quad y \ge 1, the mass
function of
[`?dlkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md).
Without children, b = 0, only the negative binomial f is left. With
\beta = 0 the initial number and the numbers of children are Poisson,
and Y is generalized Poisson. In a queue with Poisson arrivals this
corresponds to a constant service time, while \beta \> 0 corresponds to
service times with a gamma distribution.

A simulation of the population confirms the correspondence. The
parameters are related by w = \sqrt{(1 - \beta)/\phi}, a = \mu w and b =
1 - \beta - w. The mean and the dispersion index are close to those of
the articles.

``` r

total_born <- function(n, a, b, beta) {
  alive <- rnbinom(n, size = a / beta, prob = 1 - beta)
  total <- alive
  while (any(alive > 0)) {
    # The children of k individuals together are negative binomial of size k * b / beta
    k <- which(alive > 0)
    alive[k] <- rnbinom(length(k), size = alive[k] * b / beta, prob = 1 - beta)
    total[k] <- total[k] + alive[k]
  }
  total
}
mu <- 1.7; phi <- 2; beta <- 0.3
w <- sqrt((1 - beta) / phi)
set.seed(1)
n <- 1e5
born <- total_born(n, a = mu * w, b = 1 - beta - w, beta = beta)
p <- dlkd(0:7, mu, phi, beta)
round(rbind(simulated = tabulate(born + 1)[1:8] / n, dlkd = p,
            std.error = sqrt(p * (1 - p) / n)), 4)
#>             [,1]   [,2]   [,3]   [,4]   [,5]   [,6]   [,7]   [,8]
#> simulated 0.3034 0.2668 0.1793 0.1092 0.0630 0.0342 0.0196 0.0105
#> dlkd      0.3025 0.2674 0.1790 0.1085 0.0628 0.0355 0.0198 0.0110
#> std.error 0.0015 0.0014 0.0012 0.0010 0.0008 0.0006 0.0004 0.0003
```

A good fit does not show that the counts arose in this way. The negative
binomial, for instance, is also a Poisson with a gamma distributed mean.

The equation z = u\\g(z) also gives the cumulants, and with them the
variance. Let \kappa(s) = \\\log(1 - \beta) - \log(1 - \beta
e^s)\\/\beta, so that \log f(e^s) = a\\\kappa(s) and \log g(e^s) =
b\\\kappa(s). With z = e^s and u = e^t, the cumulant generating function
K of Y is given by K(t) = a\\\kappa(s), \qquad t = s - b\\\kappa(s) .
Here \kappa'(0) = 1/(1 - \beta) and \kappa''(0) = 1/(1 - \beta)^2.
Differentiation at t = 0, for b + \beta \< 1, gives E(Y) = \frac{a}{1 -
b - \beta} = \mu, \qquad \mathrm{Var}(Y) = \frac{a(1 - \beta)}{(1 - b -
\beta)^3} = \phi\mu, with \phi = (1 - \beta)/(1 - b - \beta)^2. The
index \phi does not depend on a, and K is proportional to a, that is, to
\mu. Hence the sum of independent LKD counts with the same `phi` and
`beta` is an LKD with the sum of the means. If the counts of disjoint
periods are independent, `mu` can therefore be proportional to the
length of the observation period, with constant `phi` and `beta`. The
third cumulant shows what `beta` does, \kappa_3 = \mu\phi \left\\3\phi -
\sqrt{\phi\\\left(4 + \frac{\beta^2}{1 - \beta}\right)} \right\\ . At a
fixed mean and variance the skewness is largest for the generalized
Poisson and smallest for the negative binomial. At the dispersion of the
articles the probabilities below differ little between the three shapes,
so the data say little about `beta`.

``` r

y <- 0:500
shape <- sapply(c(gen.poisson = 0, lkd = 0.3, neg.binomial = 0.5), function(beta) {
  f <- dlkd(y, mu = 1.7, phi = 2, beta = beta)
  m <- sum(y * f)
  third <- 1.7 * 2 * (3 * 2 - sqrt(2 * (4 + beta^2 / (1 - beta))))
  c(third.cumulant = sum((y - m)^3 * f), formula = third,
    zero = f[1], above.10 = plkd(10, 1.7, 2, beta, lower.tail = FALSE))
})
round(shape, 4)
#>                gen.poisson     lkd neg.binomial
#> third.cumulant     10.7833 10.6300      10.2000
#> formula            10.7833 10.6300      10.2000
#> zero                0.3006  0.3025       0.3078
#> above.10            0.0023  0.0023       0.0020
```

The third cumulant contains `beta` only through `beta^2 / (1 - beta)`,
which is the same for `beta` and for `-beta / (1 - beta)`. The whole
distribution has this symmetry. Let z^\* = (1 - \beta) z/(1 - \beta z)
and \beta^\* = -\beta/(1 - \beta). Then (1 - \beta^\*)/(1 - \beta^\*
z^\*) = \\(1 - \beta)/(1 - \beta z)\\^{-1}, and with a^\* = a/(1 -
\beta) and b^\* = (b + \beta)/(1 - \beta) the pairs (f, g) and (f^\*,
g^\*) satisfy f^\*(z^\*) = f(z) and z^\*/g^\*(z^\*) = z/g(z) = u. Two
different expansions thus have the same f(z(u)) and the same
probabilities, and `mu` and `phi` do not change. An analysis can use
`0 <= beta < 1` only.

## Extra zeros

This section asks whether zeros need a mechanism of their own. The
zero-inflated form
[`dzilkd()`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)
is a mixture: the count is zero with probability `pi` and otherwise
follows the LKD. The trips are a natural candidate, as 63% of the boat
owners report none.

``` r

fit_trips <- candidates(trips)
round(fit_trips, 2)
#>                mu   phi beta    b  pi   logLik     AIC
#> poisson      2.24  1.00 0.00 0.00 0.0 -2801.38 5604.76
#> gen.poisson  2.24 22.56 0.00 0.79 0.0 -1066.99 2137.99
#> neg.binomial 2.24 14.08 0.93 0.00 0.0 -1064.72 2133.44
#> lkd          2.24 16.67 0.88 0.04 0.0 -1063.51 2133.02
#> zero.infl.gp 3.73 15.65 0.00 0.75 0.4 -1063.08 2132.16
#> zero.infl.nb 2.24 14.08 0.93 0.00 0.0 -1064.72 2135.44
lkd <- fit_trips["lkd", ]
count <- c(9, 10, 15)
rbind(count, observed = tabulate(trips)[count],
      expected = round(length(trips) * dlkd(count, lkd[["mu"]], lkd[["phi"]], lkd[["beta"]]), 1))
#>          [,1] [,2] [,3]
#> count     9.0 10.0 15.0
#> observed  1.0 13.0 14.0
#> expected  5.8  4.9  2.4
fit_lkd(trips[trips < max(trips)], c(share = 0, pi = 0))["phi"]  # without the largest count
#>      phi 
#> 20.02846
```

The answer depends on the distribution of the other counts. With the
generalized Poisson, extra zeros improve the log-likelihood by about 4
units, and `pi` is estimated as 0.40. With the negative binomial `pi` is
estimated as 0. The LKD without extra zeros is within half a unit of the
zero-inflated generalized Poisson, with the same number of parameters,
and the AIC values of these two and of the negative binomial differ by
less than 1.5. The shape and the extra zeros explain the same feature of
the data, so a positive `pi` under one distribution is not evidence of a
separate group. The value `pi = 0` is on the edge of its range, so the
usual chi-squared limit does not hold for its likelihood ratio test.
When `pi` is positive, the mean of the counts is `(1 - pi) * mu`. The
LKD misses the heaps at 10 and 15 trips, which look like rounded
answers. The largest answer alone, 88 trips, raises `phi` of the
generalized Poisson from 20.0 to 22.6.

## Counts that vary less than a Poisson

This section treats the eruptions, whose index is about 0.2. The
derivation above requires b \ge 0, which means `phi >= 1 / (1 - beta)`,
so with those two generating functions the index is at least 1. For a
smaller `phi` the value of `b` is negative and the factors of the mass
function are positive only up to a last count. The argument
`truncate = TRUE` divides the values by their sum over this finite
support. The process has no meaning there; the distribution is a
flexible description. The sample mean and index are used as parameters.

``` r

mu <- mean(eruptions)
phi <- var(eruptions) / mu
y <- 0:lkd_support_end(mu, phi)
f <- dlkd(y, mu, phi, truncate = TRUE)
m <- sum(y * f)
round(c(last.count = max(y), mu = mu, mean = m, phi = phi, index = sum((y - m)^2 * f) / m), 3)
#> last.count         mu       mean        phi      index 
#>      5.000      3.200      3.198      0.210      0.209
c(lkd = sum(dlkd(eruptions, mu, phi, truncate = TRUE, log = TRUE)),
  poisson = sum(dpois(eruptions, mu, log = TRUE)))
#>       lkd   poisson 
#> -73.88584 -96.93776
n <- length(eruptions)
old <- par(mar = c(4, 4, 1, 0.5))
plot(0:9, tabulate(eruptions + 1, nbins = 10), type = "h", lwd = 8, lend = 1, col = "grey75",
     ylim = c(0, 30), xlab = "long eruptions in six hours", ylab = "number of windows")
matlines(0:9, n * cbind(dlkd(0:9, mu, phi, truncate = TRUE), dpois(0:9, mu)), type = "b",
         pch = c(16, 17), lty = c(1, 3), col = c("#0072B2", "#D55E00"))
legend("topright", c("truncated LKD", "Poisson"), pch = c(16, 17), lty = c(1, 3),
       col = c("#0072B2", "#D55E00"), bty = "n")
```

![Observed numbers of six-hour windows with 0 to 9 long eruptions, close
to the truncated LKD and much narrower than the
Poisson](lagrangedist_files/figure-html/unnamed-chunk-12-1.png)

``` r

par(old)
```

Long eruptions recur too regularly for a Poisson. In the truncated
distribution `mu` and `phi` are parameters, not the exact mean and
index. The two are close here, but the difference can be large when `mu`
or `phi` is small, so the mean and the index should be computed from the
probabilities, as above. Without `truncate = TRUE` the functions return
the values of the formula, which need not add to one, and give a
warning.

## Numbers of successes

This section treats counts out of a known `size`. The quasi-Polya
distribution of type II (QPD-II) follows from the LKD by conditioning.
Let Y_1 and Y_2 be independent LKD counts with parameters (a_1, b,
\beta) and (a_2, b, \beta). Their sum is an LKD with a_1 + a_2. Dividing
the product of the two mass functions by that of the sum shows that,
given Y_1 + Y_2 = n, the count Y_1 is QPD-II with size n and p =
\frac{a_1}{a_1 + a_2} = \frac{\mu_1}{\mu_1 + \mu_2}, \qquad s =
\frac{b}{a_1 + a_2}, \qquad r = \frac{\beta}{a_1 + a_2} . Two Poisson
counts give the binomial, two generalized Poisson counts the
quasi-binomial of type II (r = 0), and two negative binomials with a
common \beta the beta-binomial (s = 0). The check below uses two counts
with means 1 and 2.

``` r

phi <- 2; beta <- 0.3
w <- sqrt((1 - beta) / phi)
split <- dlkd(0:6, 1, phi, beta) * dlkd(6:0, 2, phi, beta) / dlkd(6, 3, phi, beta)
all.equal(split, dqpd2(0:6, 6, 1 / 3, s = (1 - beta - w) / (3 * w), r = beta / (3 * w)))
#> [1] TRUE
```

The construction also explains the mean. If p is a fraction k/m, the
total n is a sum of m independent parts with equal distributions, of
which Y_1 contains k. By symmetry each part has the conditional mean
n/m, so E(Y_1 \mid n) = n k/m = n p, whatever s and r are. The mean is a
rational function of the three parameters, so the result extends to
every admissible value, negative ones included. The symmetry of `beta`
becomes that of `(s, r)` and `(s + r, -r)`, which give the same
distribution.

The data frame `bacteria` of the package MASS has up to five tests of
each of 50 children for *H. influenzae*. The count is the number of
positive tests of a child, and the size is the number of tests. Do tests
of the same child resemble each other? The children received a drug or a
placebo and were tested over 11 weeks. One probability for all tests
ignores both. The ratio below is the Pearson statistic over its degrees
of freedom, about 1 for binomial counts.

``` r

positive <- as.vector(tapply(MASS::bacteria$y == "y", MASS::bacteria$ID, sum))
tests <- as.vector(tapply(MASS::bacteria$y, MASS::bacteria$ID, length))
p <- sum(positive) / sum(tests)
c(prob = p, ratio = sum((positive - tests * p)^2 / (tests * p * (1 - p))) / (length(tests) - 1))
#>      prob     ratio 
#> 0.8045455 1.5524433

# One dispersion parameter, s or r, kept positive; near 0 the binomial is enough
fit_one <- function(density, y, size) {
  nll <- function(th) -sum(density(y, size, plogis(th[1]), exp(th[2]), log = TRUE))
  runs <- lapply(c(-4, -1), function(l) optim(c(qlogis(sum(y) / sum(size)), l), nll))
  best <- runs[[which.min(vapply(runs, `[[`, numeric(1), "value"))]]
  if (best$convergence != 0) warning("optim did not converge")
  prob <- plogis(best$par[1])
  c(prob = prob, dispersion = exp(best$par[2]), logLik = -best$value,
    all.positive = sum(density(size, size, prob, exp(best$par[2]))))
}
beta_binomial <- function(x, size, prob, r, ...) dqpd2(x, size, prob, r = r, ...)
round(rbind(binomial = c(p, 0, sum(dbinom(positive, tests, p, log = TRUE)),
                         sum(dbinom(tests, tests, p))),
            quasi.binomial = fit_one(dqbd2, positive, tests),
            beta.binomial = fit_one(beta_binomial, positive, tests)), 3)
#>                 prob dispersion  logLik all.positive
#> binomial       0.805      0.000 -65.778       19.605
#> quasi.binomial 0.806      0.097 -61.995       24.854
#> beta.binomial  0.806      0.216 -61.870       25.024
sum(positive == tests)
#> [1] 26
```

One more parameter gains almost 4 log-likelihood units, so tests of the
same child do seem to resemble each other, in part perhaps because of
the treatment. The binomial expects about 20 children with only positive
tests, both alternatives expect 25, and 26 were observed. The two
alternatives fit equally well, so the choice rests on interpretation. In
the beta-binomial two tests of a child have the correlation r/(1 + r),
whatever the number of tests. In the quasi-binomial the correlation
implied by one value of `s` depends on the size. With sizes that differ,
as here, the beta-binomial is easier to interpret.

## Using your own counts

This section collects the steps for other data. Remove missing values,
with `y[!is.na(y)]`, and run `describe()`. If the index is above 1, run
`candidates()`, which stops for a smaller index and warns when `phi` is
at its minimum or at a bound of the search. If the index is clearly
below 1, use the truncated form. The sample mean and index serve as
parameters only if all counts are within its support. The likelihood is
maximized by `fit_reg(glm(y ~ 1, poisson), trunc_lkd)`, with the
functions of
[`vignette("fitting-counts")`](https://evandeilton.github.io/lagrangedist/articles/fitting-counts.md).

If the counts have a bound known in advance, compute the Pearson ratio
and, when it is above 1, use `fit_one()`. When it is below 1, `s` has to
be negative, within the limits given in
[`?dqbd2`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md).
The section on seeds of the same vignette has the model `qbd2` for this
case, fitted with
`fit_reg(glm(cbind(y, size - y) ~ 1, binomial), qbd2)`. Look at the
frequencies and at the tail on the log scale, not only at the AIC,
because the best candidate can still be inadequate. When covariates are
available, replace the `1` in these formulas by them.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

The data sets are documented in the help pages `PhDPublications` and
`RecreationDemand` of the package AER and `geyser` and `bacteria` of the
package MASS.

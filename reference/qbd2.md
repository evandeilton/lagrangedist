# The Quasi-Binomial Distribution of Type II

Density, distribution function, quantile function and random generation
for the quasi-binomial distribution of type II (QBD-II) on \\\\0, 1,
\ldots, n\\\\, with `size` \\= n\\, mean proportion `prob` and
dispersion parameter `s`. These functions call those of
[`dqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
with `r = 0`.

## Usage

``` r
dqbd2(x, size, prob, s = 0, log = FALSE, n.threads = 1L)

pqbd2(q, size, prob, s = 0, lower.tail = TRUE, log.p = FALSE, n.threads = 1L)

qqbd2(p, size, prob, s = 0, lower.tail = TRUE, log.p = FALSE, n.threads = 1L)

rqbd2(
  n,
  size,
  prob,
  s = 0,
  method = c("auto", "inversion", "alias"),
  n.threads = 1L
)
```

## Arguments

- x, q:

  Numeric vector of quantiles. The density gives probability zero, with
  a warning, to non-integer `x`; the distribution function rounds `q`
  down, as `floor(q + 1e-7)`.

- size:

  Vector of non-negative integers, the numbers of trials. A non-integer
  value gives `NaN` with a warning, as in
  [`stats::dbinom()`](https://rdrr.io/r/stats/Binomial.html).

- prob:

  Numeric vector of mean proportions in \\\[0, 1\]\\.

- s:

  Numeric vector of dispersion parameters; positive values give
  overdispersion, negative values underdispersion and 0 the binomial.

- log, log.p:

  Logical; if `TRUE`, probabilities are given as logarithms.

- n.threads:

  Single integer, the number of OpenMP threads; values below 1 mean one
  thread, and `NA` or a fraction is an error. At most as many threads
  are used as there are processors available, or as `OMP_THREAD_LIMIT`
  allows if that is less. Threads are used only for long inputs and when
  OpenMP is available.

- lower.tail:

  Logical; if `TRUE` (default), probabilities are \\P(Y \le q)\\,
  otherwise \\P(Y \> q)\\.

- p:

  Numeric vector of probabilities.

- n:

  Number of observations. If `length(n) > 1`, the length is taken to be
  the number required.

- method:

  Sampling algorithm: `"auto"` (default), `"inversion"` or `"alias"`.

## Value

`dqbd2`, `pqbd2` and `qqbd2` return a numeric vector whose length is the
largest of the lengths of the first argument, `size`, `prob` and `s`,
which are recycled to it; it has length zero if any of them has length
zero. `dqbd2` gives the (log) mass, `pqbd2` the (log) cumulative or
upper tail probability, and `qqbd2` the quantile, between 0 and `size`.
`rqbd2` returns an integer vector of length `n`, with the parameters
recycled to length `n`; a parameter of length zero gives `NA` with a
warning, and a negative or missing `n` is an error.

An `NA` or `NaN` argument gives `NA`. Parameters outside the space
described in Details, including a non-integer `size`, a product
`size * s` above the largest double, and probabilities outside \\\[0,
1\]\\, give `NaN` with a warning (`NA` for `rqbd2`).

## Details

With \\n\\ = `size`, \\p\\ = `prob`, \\q = 1 - p\\ and \\y = 0, 1,
\ldots, n\\, \$\$P(Y = y) = {n \choose y} p^{I(y \ge 1)} q^{I(y \le n -
1)} \frac{(p + y s)^{(y - 1)\_+} \\q + (n - y) s\\^{(n - y - 1)\_+}}
{(1 + n s)^{n - 1}},\$\$ where \\(k)\_+ = \max(k, 0)\\. It is the
distribution of Consul and Famoye (2006, p. 82, Eq. 4.72) with \\p =
a/(a + b)\\ and \\s = \theta/(a + b)\\.

### Parameter space

For \\n \ge 2\\ the functions require \\s \> -\min(p, q)/n\\, which is
sufficient for a probability mass function, and return `NaN` otherwise.
For \\n = 1\\ any finite `s` gives the Bernoulli distribution. The
limits \\p = 0\\ and \\p = 1\\, with \\s \ge 0\\ for \\n \ge 2\\, are
point masses at 0 and at \\n\\, and \\n = 0\\ is a point mass at 0.

### Moments

The mean is \\E(Y) = n p\\ for all admissible \\s\\ (Consul and Famoye,
2006, p. 83, Eq. 4.78) and, for \\n \ge 2\\, \$\$\mathrm{Var}(Y) = n p q
\left\\ n - (n - 1) \sum\_{k=0}^{n-2} \frac{(n - 2)\_{(k)} s^k}{(1 + n
s)^{k+1}} \right\\\$\$ (p. 84, Eq. 4.81), with \\(n - 2)\_{(k)}\\ the
falling factorial. The variance is larger than the binomial variance for
\\s \> 0\\ and smaller for admissible \\s \< 0\\.

### Limits

\\s = 0\\ gives the binomial distribution. If \\n \to \infty\\ with \\n
p = \theta\\ and \\n s = \lambda \ge 0\\ fixed, the QBD-II tends to the
generalized Poisson distribution (Consul and Famoye, 2006, p. 85), which
is `dlkd(y, mu = theta, phi = (1 + lambda)^2)`.

Numerical evaluation and random generation are as described in
[`dqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md).

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

## See also

[`dqpd2()`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)
for the two-parameter dispersion family;
[`dbinom()`](https://rdrr.io/r/stats/Binomial.html).

Other discrete distribution families:
[`lkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md),
[`lkd_support`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md),
[`qpd2`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md),
[`zilkd`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)

## Examples

``` r
y <- 0:10
f <- dqbd2(y, size = 10, prob = 0.3, s = 0.05)
m <- sum(y * f)
c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#>    total     mean variance 
#>  1.00000  3.00000  4.06921 

# s = 0 is the binomial; s < 0 reduces the variance
all.equal(dqbd2(y, 10, 0.3), dbinom(y, 10, 0.3))
#> [1] TRUE
f <- dqbd2(y, 10, 0.3, s = -0.02)
sum((y - 3)^2 * f) < 10 * 0.3 * 0.7
#> [1] TRUE

# Generalized Poisson limit
round(cbind(qbd2 = dqbd2(0:5, 1e6, 2e-6, 0.5e-6),
            gp = dlkd(0:5, mu = 2, phi = 1.5^2)), 4)
#>        qbd2     gp
#> [1,] 0.2636 0.2636
#> [2,] 0.2518 0.2518
#> [3,] 0.1804 0.1804
#> [4,] 0.1173 0.1173
#> [5,] 0.0732 0.0732
#> [6,] 0.0448 0.0448

pqbd2(3, 10, 0.3, s = 0.05)
#> [1] 0.6305498
qqbd2(c(0.1, 0.5, 0.9), 10, 0.3, s = 0.05)
#> [1] 1 3 6

set.seed(1)
x <- rqbd2(1000, 10, 0.3, s = 0.05)
c(mean = mean(x), variance = var(x))
#>     mean variance 
#> 3.075000 4.247623 

plot(y, dqbd2(y, 10, 0.3, s = 0.05), type = "h",
     xlab = "y", ylab = "probability")


# Common prob and s fitted to the number of cancer cases among the
# subjects of each group, ignoring the covariates
size <- with(datasets::esoph, ncases + ncontrols)
cases <- datasets::esoph$ncases
par_qb <- function(th) {
  prob <- plogis(th[1])
  c(prob = prob, s = exp(th[2]) - min(prob, 1 - prob) / max(size))
}
nll <- function(th) {
  p <- par_qb(th)
  -sum(dqbd2(cases, size, p[["prob"]], p[["s"]], log = TRUE))
}
fit <- optim(c(-1, -4), nll, method = "BFGS")
par_qb(fit$par)
#>      prob         s 
#> 0.3149982 0.1741388 
c(qbd2 = -fit$value,
  binomial = sum(dbinom(cases, size, sum(cases) / sum(size), log = TRUE)))
#>      qbd2  binomial 
#> -164.1408 -241.5042 
```

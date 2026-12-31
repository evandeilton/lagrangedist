# The Zero-Inflated Lagrangian Katz Distribution

Density, distribution function, quantile function and random generation
for the zero-inflated Lagrangian Katz distribution, a mixture of a point
mass at zero with weight `pi` and the distribution of
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
with weight `1 - pi`.

## Usage

``` r
dzilkd(
  x,
  mu,
  phi = 1,
  beta = 0,
  pi = 0,
  b = NULL,
  log = FALSE,
  truncate = FALSE,
  t.cap = NULL,
  n.threads = 1L
)

pzilkd(
  q,
  mu,
  phi = 1,
  beta = 0,
  pi = 0,
  b = NULL,
  lower.tail = TRUE,
  log.p = FALSE,
  truncate = FALSE,
  t.cap = NULL,
  n.threads = 1L
)

qzilkd(
  p,
  mu,
  phi = 1,
  beta = 0,
  pi = 0,
  b = NULL,
  lower.tail = TRUE,
  log.p = FALSE,
  truncate = FALSE,
  t.cap = NULL,
  n.threads = 1L
)

rzilkd(
  n,
  mu,
  phi = 1,
  beta = 0,
  pi = 0,
  b = NULL,
  truncate = FALSE,
  t.cap = NULL,
  n.threads = 1L
)
```

## Arguments

- x, q:

  Numeric vector of quantiles. `dlkd` and `dzilkd` give probability
  zero, with a warning, to non-integer `x`; `plkd` and `pzilkd` round
  `q` down, as `floor(q + 1e-7)`.

- mu:

  Numeric vector of non-negative mean parameters.

- phi:

  Numeric vector of positive dispersion indices, \\\mathrm{Var}(Y)/\mu\\
  on the non-truncated domain; `Inf` is allowed. Ignored if `b` is
  given.

- beta:

  Numeric vector of shape parameters, `beta < 1`.

- pi:

  Numeric vector of zero-inflation probabilities in \\\[0, 1\]\\.

- b:

  Optional numeric vector of Lagrangian parameters with `b + beta < 1`,
  used instead of `phi`. It is convenient when the model is stated in
  the Lagrangian parameters; for example, `b = 0` with `0 < beta < 1`
  gives the NB1 distribution. It is recycled like the other parameters.

- log, log.p:

  Logical; if `TRUE`, probabilities are given as logarithms.

- truncate:

  Logical; if `TRUE`, the truncated and normalized distribution is used.

- t.cap:

  Upper truncation point, a single integer from 1 to
  `.Machine$integer.max`, or `NULL` for none; other values are an error.
  It has an effect only when the argument `truncate` is `TRUE`.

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

## Value

`dzilkd`, `pzilkd` and `qzilkd` return a numeric vector whose length is
the largest of the lengths of the first argument and of the parameters
(`mu`, `beta`, `pi`, and `phi` or `b`), which are recycled to it; it has
length zero if any of them has length zero. `dzilkd` gives the (log)
mass, `pzilkd` the (log) cumulative or upper tail probability, and
`qzilkd` the quantile. `rzilkd` returns an integer vector of length `n`,
with the parameters recycled to length `n`; a parameter of length zero
gives `NA` with a warning, and a negative or missing `n` is an error.

An `NA` or `NaN` argument gives `NA`. Invalid parameters (`mu < 0`,
`mu = Inf`, `phi <= 0`, `beta >= 1`, `beta = -Inf`, `pi` outside \\\[0,
1\]\\, or `b + beta >= 1` if `b` is given) and probabilities outside
\\\[0, 1\]\\ give `NaN` with a warning (`NA` for `rzilkd`).

## Details

With \\P\_{LKD}\\ the mass function described in
[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md),
\$\$P(Y = y) = \pi\\ I(y = 0) + (1 - \pi)\\ P\_{LKD}(y), \quad 0 \le \pi
\le 1.\$\$ The construction is that of zero-inflated count models
(Lambert, 1992); see Famoye and Singh (2006) for the zero-inflated
generalized Poisson case, \\\beta = 0\\. On the non-truncated domain
\\\phi \ge \phi\_{\min}(\beta)\\, \$\$E(Y) = (1 - \pi)\mu, \qquad
\mathrm{Var}(Y) = (1 - \pi)\mu(\phi + \pi\mu).\$\$ The value `pi = 0`
gives the LKD and `pi = 1` a point mass at zero, as do `mu = 0` and
`phi = Inf`. With `truncate = TRUE` the LKD component is truncated and
normalized before mixing, and the moments above do not hold in general.

The distribution and quantile functions are obtained from those of the
LKD: \\F(q) = \pi + (1 - \pi) F\_{LKD}(q)\\ for \\q \ge 0\\. `rzilkd`
returns a structural zero with probability `pi` and otherwise draws from
the LKD as `rlkd` does with `method = "auto"`. As described there, its
stream depends only on the seed and the arguments, not on the platform
or its C++ library, except for draws by inversion whose uniform number
falls within rounding error of a cumulative probability.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
[doi:10.2307/1269547](https://doi.org/10.2307/1269547)

Famoye, F. and Singh, K. P. (2006). Zero-inflated generalized Poisson
regression model with an application to domestic violence data. *Journal
of Data Science*, 4(1), 117-130.
[doi:10.6339/JDS.2006.04(1).257](https://doi.org/10.6339/JDS.2006.04%281%29.257)

## See also

[`dlkd()`](https://evandeilton.github.io/lagrangedist/reference/lkd.md)
for the distribution without zero inflation.

Other discrete distribution families:
[`lkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md),
[`lkd_support`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md),
[`qbd2`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md),
[`qpd2`](https://evandeilton.github.io/lagrangedist/reference/qpd2.md)

## Examples

``` r
y <- 0:500
f <- dzilkd(y, mu = 3, phi = 2, beta = 0.3, pi = 0.2)
m <- sum(y * f)
c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#>    total     mean variance 
#>     1.00     2.40     6.24 
c(mean = 0.8 * 3, variance = 0.8 * 3 * (2 + 0.2 * 3))
#>     mean variance 
#>     2.40     6.24 

# pi = 0 gives the LKD
all.equal(dzilkd(0:10, mu = 3, phi = 2, beta = 0.3),
          dlkd(0:10, mu = 3, phi = 2, beta = 0.3))
#> [1] TRUE

pzilkd(0:3, mu = 3, phi = 2, pi = 0.2)
#> [1] 0.2958986 0.4476793 0.6009609 0.7276981
qzilkd(c(0.1, 0.5, 0.9), mu = 3, phi = 2, pi = 0.2)
#> [1] 0 2 6

# Truncated, underdispersed LKD component
sum(dzilkd(0:100, mu = 3, phi = 0.6, pi = 0.2, truncate = TRUE))
#> [1] 1

set.seed(1)
r <- rzilkd(1000, mu = 3, phi = 2, pi = 0.2)
plot(table(r), ylab = "frequency")


# Zero-inflated generalized Poisson fit (beta = 0, phi > 1) to the number
# of physician visits during the first trimester of pregnancy
if (requireNamespace("MASS", quietly = TRUE)) {
  y <- MASS::birthwt$ftv
  par_zi <- function(th) {
    c(mu = exp(th[1]), phi = 1 + exp(th[2]), pi = plogis(th[3]))
  }
  nll <- function(th) {
    p <- par_zi(th)
    -sum(dzilkd(y, p[["mu"]], p[["phi"]], pi = p[["pi"]], log = TRUE))
  }
  fit <- optim(c(0, -1, -2), nll, method = "BFGS")
  print(par_zi(fit$par))
}
#>        mu       phi        pi 
#> 1.0761891 1.1184805 0.2625383 
```

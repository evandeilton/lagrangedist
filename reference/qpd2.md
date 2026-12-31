# The Quasi-Polya Distribution of Type II

Density, distribution function, quantile function and random generation
for the quasi-Polya distribution of type II (QPD-II) on \\\\0, 1,
\ldots, n\\\\, with `size` \\= n\\, mean proportion `prob` and
dispersion parameters `s` and `r`.

## Usage

``` r
dqpd2(x, size, prob, s = 0, r = 0, log = FALSE, n.threads = 1L)

pqpd2(
  q,
  size,
  prob,
  s = 0,
  r = 0,
  lower.tail = TRUE,
  log.p = FALSE,
  n.threads = 1L
)

qqpd2(
  p,
  size,
  prob,
  s = 0,
  r = 0,
  lower.tail = TRUE,
  log.p = FALSE,
  n.threads = 1L
)

rqpd2(
  n,
  size,
  prob,
  s = 0,
  r = 0,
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

  Numeric vector of dispersion parameters associated with the
  quasi-binomial (Abel) component; 0 removes it.

- r:

  Numeric vector of dispersion parameters associated with the urn
  (Polya) component; 0 gives the QBD-II.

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

`dqpd2`, `pqpd2` and `qqpd2` return a numeric vector whose length is the
largest of the lengths of the first argument, `size`, `prob`, `s` and
`r`, which are recycled to it; it has length zero if any of them has
length zero. `dqpd2` gives the (log) mass, `pqpd2` the (log) cumulative
or upper tail probability, and `qqpd2` the quantile, between 0 and
`size`. `rqpd2` returns an integer vector of length `n`, with the
parameters recycled to length `n`; a parameter of length zero gives `NA`
with a warning, and a negative or missing `n` is an error.

An `NA` or `NaN` argument gives `NA`. Parameters outside the space
described in Details, including a non-integer `size`, and probabilities
outside \\\[0, 1\]\\, give `NaN` with a warning (`NA` for `rqpd2`). So
do parameters for which `size * s`, `size * r` or `size * s + size * r`
is above the largest double in absolute value.

## Details

### Probability mass function

With \\n\\ = `size`, \\p\\ = `prob`, \\q = 1 - p\\ and \\y = 0, 1,
\ldots, n\\, \$\$P(Y = y) = {n \choose y} p^{I(y \ge 1)} q^{I(y \le n -
1)} \frac{\prod\_{j=1}^{y-1} (p + y s + j r) \prod\_{j=1}^{n-y-1} \\q +
(n - y) s + j r\\} {\prod\_{j=1}^{n-1} (1 + n s + j r)},\$\$ where empty
products equal 1. This is the form (4.91) of Consul and Famoye (2006, p.
87), which derives from the urn model of Consul and Mittal (1975), with
the factors common to numerator and denominator canceled. In terms of
the parameters \\(a, b, \theta, c)\\ of their Eq. 4.88, \\p = a/(a +
b)\\, \\s = \theta/(a + b)\\ and \\r = c/(a + b)\\.

### Parameter space

The parameters satisfy \\n \ge 1\\ and \\0 \< p \< 1\\, apart from the
limits given below. For \\n = 1\\ the distribution is Bernoulli for any
\\(s, r)\\. For \\n \ge 2\\, a sufficient condition for all factors
above to be positive, and hence for a probability mass function, is,
with \\m = \min(p, q)\\, \$\$1 + n s + r \> 0, \quad 1 + n s + (n - 1) r
\> 0,\$\$ and, unless \\s \ge 0\\ and \\r \ge 0\\, \$\$m + n s + r \> 0,
\quad m + n s + (n - 1) r \> 0, \quad m + 2 s + r \> 0.\$\$ The
functions accept the parameters that satisfy these conditions and return
`NaN` for all others. The limits \\p = 0\\ and \\p = 1\\, under the same
conditions with \\m = 0\\, are point masses at 0 and at \\n\\, and \\n =
0\\ is a point mass at 0, as for the binomial distribution. The
conditions on \\(s, r)\\ are strict: their boundary and infinite values
are not accepted.

### Moments

The mean is \\E(Y) = n p\\ for all admissible \\(s, r)\\ (Consul and
Famoye, 2006, p. 88, Eq. 4.95), and the variance is \$\$\mathrm{Var}(Y)
= n p q \left\\ n - (n - 1) \sum\_{k=0}^{n-2} \frac{(n - 2)\_{(k)} (s +
r)^k} {\prod\_{l=1}^{k+1} \\1 + n s + (n - l) r\\} \right\\\$\$ for \\n
\ge 2\\, where \\(n - 2)\_{(k)} = (n - 2)(n - 3) \cdots (n - k - 1)\\
(Consul and Famoye, 2006, p. 88, Eq. 4.96, with \\(n - 2)\_{(k)}\\ in
place of the printed \\(n - 1)\_{(k)}\\; the printed upper limit \\n -
1\\ of the sum then only adds a zero term).

### Special cases and symmetry

- \\s = r = 0\\: binomial \\(n, p)\\.

- \\r = 0\\: quasi-binomial distribution of type II, see
  [`dqbd2()`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md).

- \\s = 0\\, \\r \> 0\\: beta-binomial with shape parameters \\p/r\\ and
  \\q/r\\. Admissible negative values of \\r\\ give the extended
  beta-binomial of Prentice (1986).

The mass function satisfies exactly \$\$P(y \mid p, s, r) = P(y \mid p,
s + r, -r),\$\$ so that \\(s, r)\\ and \\(s + r, -r)\\ describe the same
distribution. In estimation, one representation can be selected by
restricting the sign of \\r\\.

## Numerical evaluation

*Mass function.* With \\n\\ = `size`, \\p\\ = `prob`, \\q = 1 - p\\ and
\\t = s + r\\, let \\A_1 = p + y s\\, \\A_2 = q + (n - y) s\\, \\A = 1 +
n s\\, and let \\M_1, M_2, M\\ be the same expressions with \\t\\ in the
place of \\s\\. For \\r \ge 0\\ and \\0 \< y \< n\\ the logarithm of the
mass function is evaluated as \$\$\log P(y) = \log\left\\p q
\sqrt{\frac{n M A}{2 \pi y (n - y) M_1 M_2 A_1 A_2}}\right\\ - E(y) +
R(y),\$\$ \$\$E(y) = D(y, n M_1/M) + D(n - y, n M_2/M) + \\D(A_1, A
M_1/M) + D(A_2, A M_2/M)\\/r,\$\$ where \\D(x, m) = x \log(x/m) + m - x
\ge 0\\, \\E\\ is zero at \\y = n p\\, and \\R\\ collects remainders of
Stirling's formula. The form is continuous at \\r = 0\\, and \\r \< 0\\
is replaced by the equivalent parameters \\(s + r, -r)\\. The terms \\A,
A_1, \ldots, M_2\\ are computed in extended precision, so that they keep
their accuracy next to the boundary of the parameter space. At \\y = 0\\
and \\y = n\\, and if \\A\\, \\A_1\\ or \\A_2\\ is below \\r\\, the same
expansion is applied to the products from their first factors, with
\\A + r\\, \\A_1 + r\\ and \\A_2 + r\\ in place of the three, because
the remainders contain logarithms that cancel for small factors. The
error of \\\log P(y)\\ divided by \\\max(1, \|\log P(y)\|)\\ was
measured on about 440,000 points with `size` up to 10,000, `prob` down
to the smallest positive double and `s` and `r` over the whole range of
double precision, and the maximum was 2.7e-15. The points include
factors within a few rounding units of the boundary of the parameter
space, \\A\\, \\A_1\\ or \\A_2\\ close to 0 or small relative to \\r\\,
and `size * s` and `r` of opposite signs that cancel. On 12,500 points
with `size` between 1e4 and 2.1e9 the maximum was 3.4e-15. For \\P(y) \>
0.9\\ at \\y = 0\\ or \\y = n\\ and \\r \ne 0\\, the logarithms of the
factors are added, long stretches of them by a quadrature rule. There
the largest relative error of \\\log P(y)\\, measured on about 10,000
points with `size` up to 2.1e9 and \\\|\log P(y)\|\\ above 1e-290, was
1.4e-15. Membership of the parameter space is decided by the exact sign
of each factor.

*Tail sums and quantiles.* `pqpd2` adds the probabilities of the side
whose total is at most 1/2, relative to the largest one and with
compensated summation; the other side is its complement, so that a small
upper tail is not obtained as `1 - F(q)`. `qqpd2` returns the smallest
integer \\y\\ with \\F(y) \ge p\\, up to a relative tolerance of 64 unit
roundoffs (32 machine epsilons), where \\F\\ is evaluated by `pqpd2`
with the same `lower.tail` and `log.p`; it is monotone in `p`. As in
base R, `pqpd2` uses `floor(q + 1e-7)`, so that a value just below an
integer, such as `2.9999999999`, is treated as that integer.

A sum starts at an end of the support. Terms at that end are left out
only if an upper bound of their total is below \\e^{-75}\\ of the sum.
The cost of a value is therefore proportional to its distance from the
end or, for a large `size`, to a few dozen standard deviations if that
is less. Partial sums are stored by `qqpd2`, and by `pqpd2` when
consecutive elements have the same parameters, so that further values
need few new terms; the values do not depend on this. The quantiles of
probabilities 0 and 1 need no sum. For a standard deviation comparable
to `size`, one value can still take from 5 to 20 seconds at
`size = 1e8`.

## Random generation

`rqpd2` uses uniform numbers from the R random number generator, so
results are reproducible with
[`base::set.seed()`](https://rdrr.io/r/base/Random.html) and do not
depend on `n.threads`. The stream depends only on the seed and the
arguments, not on the platform or its C++ library, unless a uniform
number falls within rounding error of a computed probability. The
numbers of the default generator of R are multiples of \\2^{-32}\\, so
this event has probability at most `size` / \\2^{32}\\ per draw by
inversion and at most \\2^{-32}\\ per draw by the alias method.
`method = "inversion"` searches the cumulative probabilities (Consul and
Famoye, 2006, pp. 317-318) with one uniform number per draw.
`method = "alias"` builds one table of Walker (1977) for each distinct
set of `size`, `prob`, `s` and `r` and uses two uniform numbers per
draw; it is efficient when each set is used for many draws. A table has
`size + 1` entries, so its memory is proportional to `size`, 16 bytes
per entry while it is built; for `size = .Machine$integer.max` it cannot
be indexed, and the draws of a law that is not a point mass are `NA`,
with a warning. `method = "auto"` selects the alias method for scalar
parameters, `n >= 100` and a smaller `size`, and inversion otherwise, so
the two cases give different random streams.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhäuser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Consul, P. C. and Mittal, S. P. (1975). A new urn model with
predetermined strategy. *Biometrische Zeitschrift*, 17(2), 67-75.
[doi:10.1002/bimj.19750170202](https://doi.org/10.1002/bimj.19750170202)

Prentice, R. L. (1986). Binary regression using an extended
beta-binomial distribution, with discussion of correlation induced by
covariate measurement errors. *Journal of the American Statistical
Association*, 81(394), 321-327.
[doi:10.1080/01621459.1986.10478275](https://doi.org/10.1080/01621459.1986.10478275)

Walker, A. J. (1977). An efficient method for generating discrete random
variables with general distributions. *ACM Transactions on Mathematical
Software*, 3(3), 253-256.
[doi:10.1145/355744.355749](https://doi.org/10.1145/355744.355749)

## See also

[`dqbd2()`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md)
for the case `r = 0`;
[`dbinom()`](https://rdrr.io/r/stats/Binomial.html).

Other discrete distribution families:
[`lkd`](https://evandeilton.github.io/lagrangedist/reference/lkd.md),
[`lkd_support`](https://evandeilton.github.io/lagrangedist/reference/lkd_support.md),
[`qbd2`](https://evandeilton.github.io/lagrangedist/reference/qbd2.md),
[`zilkd`](https://evandeilton.github.io/lagrangedist/reference/zilkd.md)

## Examples

``` r
y <- 0:10
f <- dqpd2(y, size = 10, prob = 0.3, s = 0.05, r = 0.02)
m <- sum(y * f)
c(total = sum(f), mean = m, variance = sum((y - m)^2 * f))
#>    total     mean variance 
#> 1.000000 3.000000 4.449528 

# Variance formula
n <- 10; p <- 0.3; s <- 0.05; r <- 0.02
k <- 0:(n - 2)
term <- sapply(k, function(k) {
  l <- seq_len(k + 1)
  prod(n - 2 - seq_len(k) + 1) * (s + r)^k / prod(1 + n * s + (n - l) * r)
})
n * p * (1 - p) * (n - (n - 1) * sum(term))
#> [1] 4.449528

# Binomial and beta-binomial special cases
all.equal(dqpd2(y, 10, 0.3), dbinom(y, 10, 0.3))
#> [1] TRUE
bb <- choose(10, y) * beta(y + 0.3 / 0.2, 10 - y + 0.7 / 0.2) /
  beta(0.3 / 0.2, 0.7 / 0.2)
all.equal(dqpd2(y, 10, 0.3, r = 0.2), bb)
#> [1] TRUE

# (s, r) and (s + r, -r) give the same distribution
all.equal(dqpd2(y, 10, 0.3, s = 0.05, r = 0.02),
          dqpd2(y, 10, 0.3, s = 0.07, r = -0.02))
#> [1] TRUE

pqpd2(3, 10, 0.3, s = 0.05, r = 0.02)
#> [1] 0.6295537
qqpd2(c(0.1, 0.5, 0.9), 10, 0.3, s = 0.05, r = 0.02)
#> [1] 0 3 6

set.seed(1)
x <- rqpd2(1000, 10, 0.3, s = 0.05, r = 0.02)
c(mean = mean(x), variance = var(x))
#>     mean variance 
#> 3.061000 4.669949 

plot(y, f, type = "h", xlab = "y", ylab = "probability")
points(y, dbinom(y, 10, 0.3), pch = 16)


# Common prob, s >= 0 and r >= 0 fitted to snail deaths out of 20,
# ignoring the covariates
if (requireNamespace("MASS", quietly = TRUE)) {
  y <- MASS::snails$Deaths
  size <- MASS::snails$N
  par_qp <- function(th) {
    c(prob = plogis(th[1]), s = exp(th[2]), r = exp(th[3]))
  }
  nll <- function(th) {
    p <- par_qp(th)
    -sum(dqpd2(y, size, p[["prob"]], p[["s"]], p[["r"]], log = TRUE))
  }
  fit <- optim(c(-2, -4, -4), nll, control = list(maxit = 2000))
  # s is estimated at its boundary 0 (beta-binomial)
  print(par_qp(fit$par))
  print(c(qpd2 = -fit$value,
          binomial = sum(dbinom(y, size, mean(y / size), log = TRUE))))
}
#>         prob            s            r 
#> 1.395680e-01 1.401772e-08 3.711580e-01 
#>      qpd2  binomial 
#> -203.1135 -349.2916 
```
